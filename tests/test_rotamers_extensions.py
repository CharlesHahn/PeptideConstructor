"""Tests for rotamer introspection, strict validation and modified-residue rotamers."""

import copy
import json
import math
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import calc_angle, calc_dihedral

from PeptideConstructor import (
    Geometry,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor import api as _api
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo
from PeptideConstructor.rotamers import (
    apply_rotamers,
    expected_rotamer_count,
    validate_rotamer_mapping,
)

TESTS_DIR = Path(__file__).resolve().parent

ROTAMER_COUNTS = {
    "R": 6,
    "K": 4,
    "Q": 3,
    "E": 3,
    "I": 3,
    "L": 3,
    "M": 3,
    "N": 2,
    "D": 2,
    "H": 2,
    "F": 2,
    "T": 2,
    "W": 2,
    "Y": 2,
    "V": 2,
    "S": 1,
    "C": 1,
}


@pytest.fixture
def temp_dir():
    path = Path(tempfile.mkdtemp(prefix="pc_rotamer_", dir=str(TESTS_DIR)))
    try:
        yield path
    finally:
        shutil.rmtree(str(path), ignore_errors=True)


def chain_residues(structure):
    return list(structure[0]["A"])


def atoms_by_name(residue):
    return {atom.get_name(): atom for atom in residue.get_atoms()}


def structure_signature(structure):
    return [
        (
            residue.get_resname(),
            tuple(
                (atom.get_name(), tuple(float(value) for value in atom.coord))
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain_residues(structure)
    ]


def assert_atoms_close(residue_a, residue_b, names, tolerance=1e-6):
    atoms_a = atoms_by_name(residue_a)
    atoms_b = atoms_by_name(residue_b)
    for name in names:
        assert name in atoms_a and name in atoms_b
        assert np.allclose(
            atoms_a[name].coord, atoms_b[name].coord, atol=tolerance
        ), name


def atom_spec_from_data(data):
    return AtomSpec(
        name=data["name"],
        element=data["element"],
        refs=tuple(data["refs"]),
        length=float(data["length"]),
        angle=float(data["angle"]),
        dihedral=float(data["dihedral"]),
    )


def complete_spec(key, pdb_name, parent, extra_atoms=(), chirality="L"):
    parent_atoms = residue_library.PARENT_RESIDUES[parent]["sidechain_atoms"]
    atoms = tuple(
        atom_spec_from_data(data)
        for data in list(parent_atoms) + list(extra_atoms)
    )
    return ResidueSpec(
        key=key,
        pdb_name=pdb_name,
        parent=parent,
        chirality=chirality,
        atoms=atoms,
    )


def assert_internal_geometry_preserved(
    residue, atom_spec, *, check_dihedral=True
):
    atoms = atoms_by_name(residue)
    assert atom_spec.name in atoms
    atom = atoms[atom_spec.name]
    ref_a = atoms[atom_spec.refs[0]]
    ref_b = atoms[atom_spec.refs[1]]
    ref_c = atoms[atom_spec.refs[2]]
    distance = float(np.linalg.norm(atom.coord - ref_c.coord))
    assert distance == pytest.approx(atom_spec.length, abs=1e-5)
    angle = math.degrees(
        calc_angle(
            ref_b.get_vector(), ref_c.get_vector(), atom.get_vector()
        )
    )
    assert angle == pytest.approx(atom_spec.angle, abs=1e-3)
    if not check_dihedral:
        return
    dihedral = math.degrees(
        calc_dihedral(
            ref_a.get_vector(),
            ref_b.get_vector(),
            ref_c.get_vector(),
            atom.get_vector(),
        )
    )
    difference = (dihedral - atom_spec.dihedral + 180.0) % 360.0 - 180.0
    assert abs(difference) < 1e-2


@pytest.mark.parametrize("parent,count", sorted(ROTAMER_COUNTS.items()))
def test_rotamer_count_matches_input_rotamers_for_standard_geometries(
    parent, count
):
    assert Geometry.rotamer_count(parent) == count
    assert Geometry.rotamer_count(parent.lower()) == count
    assert Geometry.geometry(parent).rotamer_count() == count
    assert Geometry.geometry(parent.lower()).rotamer_count() == count


@pytest.mark.parametrize(
    "key", ["A", "G", "P", "a", "g", "p", "ACE", "NME"]
)
def test_rotamer_count_zero_for_residues_without_rotamers(key):
    assert Geometry.rotamer_count(key) == 0
    assert Geometry.geometry(key).rotamer_count() == 0


def test_rotamer_count_rejects_non_geometry_argument():
    with pytest.raises(TypeError, match="Geo"):
        Geometry.rotamer_count(123)


def test_expected_rotamer_count_for_keys_aliases_and_products():
    assert expected_rotamer_count("K") == 4
    assert expected_rotamer_count(Geometry.geometry("k")) == 4
    assert expected_rotamer_count("A:hydroxylation") == 1
    assert expected_rotamer_count("N:deamidation") == 2
    assert expected_rotamer_count("Q:deamidation") == 3
    assert expected_rotamer_count("K:methylation") == 4
    assert expected_rotamer_count("L:hydroxylation") == 3
    assert expected_rotamer_count("Y:fluorination") == 2
    assert expected_rotamer_count("R:methylation") == 6
    assert expected_rotamer_count("S:phosphorylation") == 1
    assert expected_rotamer_count("T:phosphorylation") == 2
    assert expected_rotamer_count("k:methylation") == 4
    assert expected_rotamer_count("A:fluorination") == 0
    assert expected_rotamer_count("P:hydroxylation") == 0
    assert expected_rotamer_count("A") == 0
    assert expected_rotamer_count("ACE") == 0


def test_public_rotamer_helpers_are_reexported_from_api():
    assert _api.validate_rotamer_mapping is validate_rotamer_mapping
    assert _api.expected_rotamer_count is expected_rotamer_count


def test_validate_rotamer_mapping_normalizes_valid_mappings():
    assert validate_rotamer_mapping(
        {0: [60, -70.5], 2: (10,)}, ["V", "A", "S"]
    ) == {0: (60.0, -70.5), 2: (10.0,)}
    assert validate_rotamer_mapping(None, ["A"]) == {}
    assert validate_rotamer_mapping(
        {1: (70.0, -170.0)}, "AV"
    ) == {1: (70.0, -170.0)}
    assert validate_rotamer_mapping(
        {0: [70.0, -170.0, 60.0]}, ["L:hydroxylation"]
    ) == {0: (70.0, -170.0, 60.0)}


@pytest.mark.parametrize(
    "sequence,rotamers,key,index,expected,actual",
    [
        ("AV", {1: [70.0]}, "V", 1, 2, 1),
        ("AV", {1: [10.0, 20.0, 30.0]}, "V", 1, 2, 3),
        ("S", {0: []}, "S", 0, 1, 0),
        (["K:methylation"], {0: [70.0, -170.0]}, "K:methylation", 0, 4, 2),
        (["A:hydroxylation"], {0: [70.0, 80.0]}, "A:hydroxylation", 0, 1, 2),
        (["R:methylation"], {0: [0.0] * 5}, "R:methylation", 0, 6, 5),
    ],
)
def test_wrong_rotamer_length_is_rejected_with_context(
    sequence, rotamers, key, index, expected, actual
):
    with pytest.raises(ValueError) as excinfo:
        build_peptide(sequence, rotamers=rotamers)
    message = str(excinfo.value)
    assert key in message
    assert "rotamers[{}]".format(index) in message
    assert "expected {} rotamer angle".format(expected) in message
    assert "got {}".format(actual) in message

    with pytest.raises(ValueError) as mapping_excinfo:
        validate_rotamer_mapping(rotamers, sequence)
    assert str(mapping_excinfo.value) == message


@pytest.mark.parametrize(
    "key",
    ["A", "G", "P", "A:fluorination", "P:hydroxylation"],
)
def test_unsupported_standard_and_library_residues_are_rejected(key):
    with pytest.raises(ValueError, match="does not support rotamers") as excinfo:
        build_peptide([key], rotamers={0: [60.0]})
    assert key in str(excinfo.value)


def test_custom_residue_with_unsupported_parent_rejected():
    spec = ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
            AtomSpec("C1", "C", ("N", "CA", "CB"), 1.52, 109.5, 180.0),
        ),
    )
    catalog = ResidueCatalog(custom_specs={"MYRES": spec})
    assert expected_rotamer_count("custom:MYRES", catalog) == 0
    with pytest.raises(ValueError, match="does not support rotamers") as excinfo:
        build_peptide(
            ["custom:MYRES"], rotamers={0: (60.0,)}, catalog=catalog
        )
    assert "custom:MYRES" in str(excinfo.value)
    assert "index 0" in str(excinfo.value)


@pytest.mark.parametrize(
    "values",
    [
        ["x"],
        [True],
        [float("nan")],
        [float("inf")],
        [None],
        60.0,
        "60",
        [(1.0, 2.0), 0.0],
    ],
)
def test_invalid_rotamer_values_rejected_before_building(values):
    with pytest.raises(ValueError, match="rotamers\\[1\\]"):
        build_peptide(["A", "V"], rotamers={1: values})


def test_append_rejects_bad_rotamers_before_mutation():
    structure = build_peptide("A")
    before = structure_signature(structure)
    for rotamer_map, match in (
        ({1: [70.0]}, "expected 2 rotamer angle"),
        ({0: [70.0, -170.0]}, "does not support rotamers"),
        ({1: [float("nan"), 0.0]}, "finite number"),
    ):
        with pytest.raises(ValueError, match=match):
            append_residues(
                structure, ["A", "V"], rotamers=rotamer_map
            )
        assert structure_signature(structure) == before

    with pytest.raises(ValueError, match="expected 1 rotamer angle"):
        append_residues(
            structure,
            ["S:phosphorylation"],
            rotamers={0: [70.0, 80.0]},
        )
    assert structure_signature(structure) == before


NOVEL_PRODUCT_CASES = [
    ("K", "K:methylation", [70.0, -170.0, 60.0, -60.0], "C1", True),
    ("L", "L:hydroxylation", [60.0, -170.0, -49.9082], "O1", True),
    ("Y", "Y:fluorination", [70.0, -170.0], "F1", True),
    ("S", "S:phosphorylation", [70.0], "P1", True),
    ("T", "T:phosphorylation", [70.0, -50.3], "P1", True),
    (
        "R",
        "R:methylation",
        [70.0, -170.0, 60.0, -60.0, 120.0, -60.0],
        "C1",
        True,
    ),
    ("k", "k:methylation", [70.0, -170.0, 60.0, -60.0], "C1", True),
    ("s", "s:phosphorylation", [70.0], "P1", True),
]


@pytest.mark.parametrize(
    "parent_key,product_key,angles,extra_atom_name,extra_moves",
    NOVEL_PRODUCT_CASES,
)
def test_novel_library_product_rotamers_match_parent_and_move_extra_atoms(
    parent_key, product_key, angles, extra_atom_name, extra_moves
):
    rotated = build_peptide(
        [product_key], rotamers={0: angles}
    )
    parent = build_peptide([parent_key], rotamers={0: angles})
    default = build_peptide([product_key])

    product_residue = chain_residues(rotated)[0]
    parent_residue = chain_residues(parent)[0]
    default_residue = chain_residues(default)[0]

    shared_names = [
        name
        for name in atoms_by_name(parent_residue)
        if name in atoms_by_name(product_residue)
    ]
    assert {"N", "CA", "C", "O", "CB"}.issubset(shared_names)
    assert_atoms_close(
        product_residue, parent_residue, shared_names, tolerance=1e-6
    )
    assert structure_signature(rotated) != structure_signature(default)

    spec = residue_library.get_residue_spec(product_key)
    extra_spec = next(
        atom for atom in spec.atoms if atom.name == extra_atom_name
    )
    # L:hydroxylation O1's dihedral is referenced to C-CA-CB, so rotating the
    # CA-CB chi1 angle changes its absolute dihedral while preserving its
    # bond length and angle at CB.
    assert_internal_geometry_preserved(
        product_residue,
        extra_spec,
        check_dihedral=(product_key != "L:hydroxylation"),
    )
    if extra_moves:
        assert not np.allclose(
            atoms_by_name(product_residue)[extra_atom_name].coord,
            atoms_by_name(default_residue)[extra_atom_name].coord,
        )
    else:
        assert np.allclose(
            atoms_by_name(product_residue)[extra_atom_name].coord,
            atoms_by_name(default_residue)[extra_atom_name].coord,
        )

    report = validate_structure(rotated, sequence=[product_key])
    assert report.ok
    assert report.errors == []
    assert report.warnings == []


@pytest.mark.parametrize(
    "alias,standard,angles",
    [
        ("A:hydroxylation", "S", [70.0]),
        ("a:hydroxylation", "s", [70.0]),
        ("N:deamidation", "D", [70.0, -170.0]),
        ("Q:deamidation", "E", [70.0, -170.0, 60.0]),
    ],
)
def test_alias_rotamers_match_equivalent_standard_residue(
    alias, standard, angles
):
    alias_structure = build_peptide([alias], rotamers={0: angles})
    standard_structure = build_peptide([standard], rotamers={0: angles})
    assert structure_signature(alias_structure) == structure_signature(
        standard_structure
    )
    assert validate_structure(alias_structure, sequence=[alias]).ok


def test_alias_rotamer_length_uses_equivalent_standard_count():
    assert expected_rotamer_count("A:hydroxylation") == 1
    with pytest.raises(ValueError, match="expected 1 rotamer angle") as excinfo:
        build_peptide(
            ["A:hydroxylation"], rotamers={0: [70.0, 80.0]}
        )
    message = str(excinfo.value)
    assert "A:hydroxylation" in message
    assert "rotamers[0]" in message


def test_apply_rotamers_on_spec_geo_updates_attributes_and_reverts():
    spec = complete_spec(
        "custom:MYLYS",
        "DLK",
        "K",
        [
            {
                "name": "C1",
                "element": "C",
                "refs": ["CD", "CE", "NZ"],
                "length": 1.469,
                "angle": 106.761,
                "dihedral": 179.96,
            }
        ],
    )
    catalog = ResidueCatalog(custom_specs={"MYLYS": spec})
    geo = catalog.geometry_for_key("custom:MYLYS")
    assert isinstance(geo, SpecGeo)
    assert expected_rotamer_count(geo) == 4
    assert Geometry.rotamer_count(geo) == 4

    angles = [70.0, -170.0, 60.0, -60.0]
    apply_rotamers(geo, angles)
    assert geo.residue_name == "custom:MYLYS"
    assert geo.N_CA_CB_CG_diangle == 70.0
    assert geo.CA_CB_CG_CD_diangle == -170.0
    assert geo.CB_CG_CD_CE_diangle == 60.0
    assert geo.CG_CD_CE_NZ_diangle == -60.0
    atom_dihedrals = {atom.name: atom.dihedral for atom in geo.spec.atoms}
    expected_dihedrals = {
        "CB": 122.76,
        "CG": 70.0,
        "CD": -170.0,
        "CE": 60.0,
        "NZ": -60.0,
        "C1": 179.96,
    }
    for name, expected_value in expected_dihedrals.items():
        assert atom_dihedrals[name] == pytest.approx(
            expected_value, abs=2e-6
        ), name

    default_angles = [-64.5, -178.1, -179.6, 179.6]
    apply_rotamers(geo, default_angles)
    atom_dihedrals = {atom.name: atom.dihedral for atom in geo.spec.atoms}
    assert atom_dihedrals["CG"] == pytest.approx(-64.5)
    assert atom_dihedrals["CD"] == pytest.approx(-178.1)
    assert atom_dihedrals["CE"] == pytest.approx(-179.6)
    assert atom_dihedrals["NZ"] == pytest.approx(179.6)
    assert atom_dihedrals["C1"] == pytest.approx(179.96)

    with pytest.raises(ValueError, match="expected 4 rotamer angle"):
        apply_rotamers(geo, [70.0, -170.0])
    with pytest.raises(ValueError, match="finite number"):
        apply_rotamers(geo, [70.0, -170.0, 60.0, True])


def test_custom_delta_file_rotamers_build_append_and_validate(temp_dir):
    payload = {
        "schema_version": 1,
        "residues": {
            "MYLYS": {
                "pdb_name": "DLK",
                "parent": "K",
                "chirality": "L",
                "atoms": [
                    {
                        "name": "C1",
                        "element": "C",
                        "refs": ["CD", "CE", "NZ"],
                        "length": 1.469,
                        "angle": 106.761,
                        "dihedral": 179.96,
                    }
                ],
            }
        },
    }
    path = temp_dir / "delta.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    catalog = ResidueCatalog.from_files([path])
    spec = catalog.get_residue_spec("custom:MYLYS")
    assert [atom.name for atom in spec.atoms] == [
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    ]
    assert expected_rotamer_count("custom:MYLYS", catalog) == 4

    angles = [70.0, -170.0, 60.0, -60.0]
    built = build_peptide(
        ["A", "custom:MYLYS"], rotamers={1: angles}, catalog=catalog
    )
    standard = build_peptide(["A", "K"], rotamers={1: angles})
    default = build_peptide(["A", "custom:MYLYS"], catalog=catalog)
    custom_residue = chain_residues(built)[1]
    default_residue = chain_residues(default)[1]

    assert_atoms_close(
        custom_residue,
        chain_residues(standard)[1],
        ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"],
    )
    assert not np.allclose(
        custom_residue["C1"].coord, default_residue["C1"].coord
    )
    extra_spec = next(atom for atom in spec.atoms if atom.name == "C1")
    assert_internal_geometry_preserved(custom_residue, extra_spec)
    report = validate_structure(
        built, sequence=["A", "custom:MYLYS"], catalog=catalog
    )
    assert report.ok
    assert report.errors == []
    assert report.warnings == []

    appended = build_peptide("A")
    returned = append_residues(
        appended,
        ["custom:MYLYS"],
        rotamers={0: angles},
        catalog=catalog,
    )
    assert returned is appended
    assert structure_signature(appended) == structure_signature(built)
    assert validate_structure(
        appended, sequence=["A", "custom:MYLYS"], catalog=catalog
    ).ok


def test_custom_full_tree_rotamers_follow_parent(temp_dir):
    parent_atoms = copy.deepcopy(
        residue_library.PARENT_RESIDUES["Y"]["sidechain_atoms"]
    )
    extra = {
        "name": "F1",
        "element": "F",
        "refs": ["CG", "CD1", "CE1"],
        "length": 1.35,
        "angle": 120.0,
        "dihedral": -180.0,
    }
    payload = {
        "schema_version": 1,
        "residues": {
            "MYTYR": {
                "pdb_name": "MYT",
                "parent": "Y",
                "chirality": "L",
                "atoms": parent_atoms + [extra],
            }
        },
    }
    path = temp_dir / "full_tree.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    catalog = ResidueCatalog.from_files([path])
    spec = catalog.get_residue_spec("custom:MYTYR")
    assert [atom.name for atom in spec.atoms] == [
        atom["name"] for atom in parent_atoms
    ] + ["F1"]
    assert expected_rotamer_count("custom:MYTYR", catalog) == 2

    angles = [70.0, -170.0]
    built = build_peptide(
        ["A", "custom:MYTYR"], rotamers={1: angles}, catalog=catalog
    )
    standard = build_peptide(["A", "Y"], rotamers={1: angles})
    default = build_peptide(["A", "custom:MYTYR"], catalog=catalog)
    custom_residue = chain_residues(built)[1]
    default_residue = chain_residues(default)[1]
    parent_names = [atom["name"] for atom in parent_atoms]
    assert_atoms_close(
        custom_residue,
        chain_residues(standard)[1],
        ["N", "CA", "C", "O"] + parent_names,
    )
    assert not np.allclose(
        custom_residue["F1"].coord, default_residue["F1"].coord
    )
    extra_spec = next(atom for atom in spec.atoms if atom.name == "F1")
    assert_internal_geometry_preserved(custom_residue, extra_spec)
    report = validate_structure(
        built, sequence=["A", "custom:MYTYR"], catalog=catalog
    )
    assert report.ok
    assert report.errors == []
    assert report.warnings == []


def test_programmatic_custom_spec_rotamers_build_and_validate():
    spec = complete_spec(
        "custom:MYLYS",
        "DLK",
        "K",
        [
            {
                "name": "C1",
                "element": "C",
                "refs": ["CD", "CE", "NZ"],
                "length": 1.469,
                "angle": 106.761,
                "dihedral": 179.96,
            }
        ],
    )
    catalog = ResidueCatalog(custom_specs={"MYLYS": spec})
    angles = [70.0, -170.0, 60.0, -60.0]
    built = build_peptide(
        ["custom:MYLYS"], rotamers={0: angles}, catalog=catalog
    )
    standard = build_peptide(["K"], rotamers={0: angles})
    assert_atoms_close(
        chain_residues(built)[0],
        chain_residues(standard)[0],
        ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"],
    )
    report = validate_structure(
        built, sequence=["custom:MYLYS"], catalog=catalog
    )
    assert report.ok
    assert report.errors == []
    assert report.warnings == []


def test_custom_rotamer_mapping_failures_are_clear_and_non_mutating():
    angles = [70.0, -170.0, 60.0, -60.0]
    broken_spec = ResidueSpec(
        key="custom:BRK",
        pdb_name="BRK",
        parent="K",
        chirality="L",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.76),
            AtomSpec("C1", "C", ("N", "CA", "CB"), 1.5, 109.5, 180.0),
        ),
    )
    broken_catalog = ResidueCatalog(custom_specs={"BRK": broken_spec})
    with pytest.raises(ValueError) as excinfo:
        build_peptide(
            ["custom:BRK"], rotamers={0: angles}, catalog=broken_catalog
        )
    message = str(excinfo.value)
    assert "does not support rotamers" in message
    assert "custom:BRK" in message
    assert "CA_CB_CG_CD_diangle" in message
    assert "'CD'" in message

    with pytest.raises(ValueError, match="does not support rotamers"):
        build_peptide(
            ["custom:BRK"],
            rotamers={0: [-64.5, -178.1, -179.6, 179.6]},
            catalog=broken_catalog,
        )

    altered_atoms = []
    for parent_atom in residue_library.PARENT_RESIDUES["K"][
        "sidechain_atoms"
    ]:
        altered = dict(parent_atom)
        if altered["name"] == "CE":
            altered["refs"] = ["N", "CA", "CB"]
        altered_atoms.append(altered)
    altered_spec = ResidueSpec(
        key="custom:ALT",
        pdb_name="ALT",
        parent="K",
        chirality="L",
        atoms=tuple(
            atom_spec_from_data(atom) for atom in altered_atoms
        ),
    )
    altered_catalog = ResidueCatalog(custom_specs={"ALT": altered_spec})
    with pytest.raises(ValueError) as excinfo:
        build_peptide(
            ["custom:ALT"], rotamers={0: angles}, catalog=altered_catalog
        )
    message = str(excinfo.value)
    assert "does not support rotamers" in message
    assert "CE" in message
    assert "refs" in message

    structure = build_peptide("A")
    before = structure_signature(structure)
    with pytest.raises(ValueError, match="does not support rotamers"):
        append_residues(
            structure,
            ["A", "custom:BRK"],
            rotamers={1: angles},
            catalog=broken_catalog,
        )
    assert structure_signature(structure) == before


def test_append_library_product_rotamers_match_build():
    angles = [70.0]
    structure = build_peptide("A")
    append_residues(
        structure, ["S:phosphorylation"], rotamers={0: angles}
    )
    built = build_peptide(
        ["A", "S:phosphorylation"], rotamers={1: angles}
    )
    assert structure_signature(structure) == structure_signature(built)
    parent = build_peptide(["A", "S"], rotamers={1: angles})
    assert_atoms_close(
        chain_residues(structure)[1],
        chain_residues(parent)[1],
        ["N", "CA", "C", "O", "CB", "OG"],
    )
    assert validate_structure(
        structure, sequence=["A", "S:phosphorylation"]
    ).ok


def test_append_custom_geo_after_applying_rotamers():
    spec = complete_spec(
        "custom:MYLYS",
        "DLK",
        "K",
        [
            {
                "name": "C1",
                "element": "C",
                "refs": ["CD", "CE", "NZ"],
                "length": 1.469,
                "angle": 106.761,
                "dihedral": 179.96,
            }
        ],
    )
    catalog = ResidueCatalog(custom_specs={"MYLYS": spec})
    angles = [70.0, -170.0, 60.0, -60.0]
    geo = catalog.geometry_for_key("custom:MYLYS")
    apply_rotamers(geo, angles)

    structure = build_peptide("A")
    returned = append_residue(structure, geo, catalog=catalog)
    assert returned is structure
    built = build_peptide(
        ["A", "custom:MYLYS"], rotamers={1: angles}, catalog=catalog
    )
    assert structure_signature(structure) == structure_signature(built)
    assert validate_structure(
        structure, sequence=["A", "custom:MYLYS"], catalog=catalog
    ).ok
