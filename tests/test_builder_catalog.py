"""Tests for catalog pass-through in the lower-level builder helpers."""

import json
import math
import shutil
import tempfile
from pathlib import Path

import pytest
from Bio.PDB import PDBIO, PDBParser

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    build_peptide,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo

TESTS_DIR = Path(__file__).resolve().parent

MYRES_ATOMS = [
    {
        "name": "CB",
        "element": "C",
        "refs": ["N", "C", "CA"],
        "length": 1.52,
        "angle": 109.5,
        "dihedral": 122.686,
    },
    {
        "name": "C1",
        "element": "C",
        "refs": ["N", "CA", "CB"],
        "length": 1.52,
        "angle": 109.5,
        "dihedral": 180.0,
    },
]


@pytest.fixture
def temp_dir():
    path = Path(tempfile.mkdtemp(prefix="pc_builder_", dir=str(TESTS_DIR)))
    try:
        yield path
    finally:
        shutil.rmtree(str(path), ignore_errors=True)


def chain_residues(structure):
    return list(structure[0]["A"])


def atom_names(residue):
    return [atom.get_name() for atom in residue.get_atoms()]


def structure_signature(structure):
    return [
        (
            residue.get_id(),
            residue.get_resname(),
            tuple(
                (
                    atom.get_name(),
                    tuple(float(value) for value in atom.coord),
                )
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain_residues(structure)
    ]


def assert_structures_identical(left, right, tolerance=1e-6):
    left_signature = structure_signature(left)
    right_signature = structure_signature(right)
    assert len(left_signature) == len(right_signature)
    for left_residue, right_residue in zip(
        left_signature, right_signature
    ):
        assert left_residue[0] == right_residue[0]
        assert left_residue[1] == right_residue[1]
        assert len(left_residue[2]) == len(right_residue[2])
        for left_atom, right_atom in zip(
            left_residue[2], right_residue[2]
        ):
            assert left_atom[0] == right_atom[0]
            for left_value, right_value in zip(
                left_atom[1], right_atom[1]
            ):
                assert left_value == pytest.approx(
                    right_value, abs=tolerance
                )


def programmatic_myres_spec():
    return ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="acylation",
        site="CB",
        atoms=tuple(
            AtomSpec(
                name=data["name"],
                element=data["element"],
                refs=tuple(data["refs"]),
                length=float(data["length"]),
                angle=float(data["angle"]),
                dihedral=float(data["dihedral"]),
            )
            for data in MYRES_ATOMS
        ),
    )


def write_custom_file(temp_dir, name="myres.json"):
    payload = {
        "schema_version": 1,
        "residues": {
            "MYRES": {
                "pdb_name": "MYR",
                "parent": "A",
                "chirality": "L",
                "method": "acylation",
                "site": "CB",
                "atoms": MYRES_ATOMS,
            }
        },
    }
    path = temp_dir / name
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def custom_file_catalog(temp_dir):
    return ResidueCatalog.from_files([write_custom_file(temp_dir)])


def save_and_reload(structure, path):
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(path))
    return PDBParser(QUIET=True).get_structure("reloaded", str(path))


def test_initialize_res_custom_key_with_programmatic_and_file_catalogs(
    temp_dir,
):
    file_catalog = custom_file_catalog(temp_dir)
    programmatic_catalog = ResidueCatalog(
        custom_specs={"MYRES": programmatic_myres_spec()}
    )
    file_structure = PeptideBuilder.initialize_res(
        "custom:MYRES", catalog=file_catalog
    )
    programmatic_structure = PeptideBuilder.initialize_res(
        "custom:MYRES", catalog=programmatic_catalog
    )
    assert_structures_identical(file_structure, programmatic_structure)

    residue = chain_residues(file_structure)[0]
    assert residue.get_resname() == "MYR"
    assert atom_names(residue) == ["N", "CA", "C", "O", "CB", "C1"]
    marker = getattr(residue, "_peptideconstructor_residue_spec", None)
    assert isinstance(marker, ResidueSpec)
    assert marker.key == "custom:MYRES"
    assert (
        PeptideBuilder.getReferenceResidue(
            file_structure, 0, catalog=file_catalog
        )
        is residue
    )

    expected_spec_geo = SpecGeo(
        file_catalog.get_residue_spec("custom:MYRES"),
        Geometry.geometry("A"),
    )
    geo_structure = PeptideBuilder.initialize_res(expected_spec_geo)
    assert_structures_identical(file_structure, geo_structure)

    with pytest.raises(ValueError, match="NME is a C-terminal cap"):
        PeptideBuilder.initialize_res("NME", catalog=file_catalog)
    assert_structures_identical(
        PeptideBuilder.initialize_res("A", catalog=file_catalog),
        PeptideBuilder.initialize_res("A"),
    )
    assert_structures_identical(
        PeptideBuilder.initialize_res(
            "S:phosphorylation", catalog=file_catalog
        ),
        PeptideBuilder.initialize_res("S:phosphorylation"),
    )

    with pytest.raises(ValueError, match="catalog") as excinfo:
        PeptideBuilder.initialize_res("custom:MYRES")
    assert "custom:MYRES" in str(excinfo.value)


class FakeCcdCatalog:
    """Minimal catalog interface stub for a resolved ccd:<ID> key."""

    def __init__(self, base, spec):
        self._base = base
        self._spec = spec

    def geometry_for_key(self, key):
        if key == "ccd:TST":
            return SpecGeo(self._spec, Geometry.geometry("A"))
        return self._base.geometry_for_key(key)

    def spec_for_pdb_name(self, name):
        if isinstance(name, str) and name.strip().upper() == "TST":
            return self._spec
        return self._base.spec_for_pdb_name(name)

    def __getattr__(self, name):
        return getattr(self._base, name)


def test_initialize_res_ccd_key_uses_catalog_geometry():
    ccd_spec = ResidueSpec(
        key="ccd:TST",
        pdb_name="TST",
        parent="A",
        chirality="L",
        method="ccd",
        site="CB",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
            AtomSpec("X1", "O", ("N", "CA", "CB"), 1.43, 110.0, 60.0),
        ),
    )
    catalog = FakeCcdCatalog(ResidueCatalog(), ccd_spec)
    structure = PeptideBuilder.initialize_res(
        "ccd:TST", catalog=catalog
    )
    residue = chain_residues(structure)[0]
    assert residue.get_resname() == "TST"
    assert atom_names(residue) == ["N", "CA", "C", "O", "CB", "X1"]
    marker = getattr(residue, "_peptideconstructor_residue_spec", None)
    assert isinstance(marker, ResidueSpec)
    assert marker.key == "ccd:TST"

    extended = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(extended, "ccd:TST", catalog=catalog)
    assert [item.get_resname() for item in chain_residues(extended)] == [
        "ALA",
        "TST",
    ]
    assert atom_names(chain_residues(extended)[1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "X1",
    ]

    with pytest.raises(ValueError):
        PeptideBuilder.initialize_res("ccd:UNKNOWN", catalog=catalog)


def test_add_residue_custom_key_and_builtin_behavior(temp_dir):
    catalog = custom_file_catalog(temp_dir)
    structure = PeptideBuilder.initialize_res("A")
    returned = PeptideBuilder.add_residue(
        structure, "custom:MYRES", catalog=catalog
    )
    assert returned is structure
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "MYR",
    ]
    assert atom_names(residues[1]) == ["N", "CA", "C", "O", "CB", "C1"]
    assert "OXT" not in residues[1]

    manual = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        manual, catalog.geometry_for_key("custom:MYRES")
    )
    assert_structures_identical(structure, manual)

    with_catalog = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        with_catalog,
        "A",
        phi=-60.0,
        psi_im1=-50.0,
        omega=0.0,
        catalog=catalog,
    )
    without_catalog = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        without_catalog, "A", phi=-60.0, psi_im1=-50.0, omega=0.0
    )
    assert_structures_identical(with_catalog, without_catalog)

    builtin_with_catalog = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        builtin_with_catalog, "S:phosphorylation", catalog=catalog
    )
    builtin_without_catalog = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        builtin_without_catalog, "S:phosphorylation"
    )
    assert_structures_identical(
        builtin_with_catalog, builtin_without_catalog
    )

    untouched = PeptideBuilder.initialize_res("A")
    before = structure_signature(untouched)
    with pytest.raises(ValueError, match="catalog") as excinfo:
        PeptideBuilder.add_residue(untouched, "custom:MYRES")
    assert "custom:MYRES" in str(excinfo.value)
    assert structure_signature(untouched) == before


def test_reloaded_custom_residue_requires_catalog_in_lower_level_helpers(
    temp_dir,
):
    catalog = custom_file_catalog(temp_dir)
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(structure, "custom:MYRES", catalog=catalog)
    path = temp_dir / "reloaded_custom.pdb"
    reloaded = save_and_reload(structure, path)

    terminal = chain_residues(reloaded)[-1]
    assert terminal.get_resname() == "MYR"
    assert getattr(
        terminal, "_peptideconstructor_residue_spec", None
    ) is None

    assert (
        PeptideBuilder.getReferenceResidue(reloaded, 0).get_resname()
        == "ALA"
    )
    with pytest.raises(ValueError, match="not an amino acid") as excinfo:
        PeptideBuilder.getReferenceResidue(reloaded, -1)
    assert "catalog" in str(excinfo.value)
    with pytest.raises(ValueError, match="not an amino acid"):
        PeptideBuilder.add_residue(reloaded, "A")
    assert len(chain_residues(reloaded)) == 2
    with pytest.raises(ValueError, match="not an amino acid"):
        PeptideBuilder.add_residue_from_geo(
            reloaded, Geometry.geometry("A")
        )
    assert len(chain_residues(reloaded)) == 2
    with pytest.raises(ValueError, match="not an amino acid"):
        PeptideBuilder.add_terminal_OXT(reloaded)
    assert "OXT" not in chain_residues(reloaded)[-1]

    recognized = PeptideBuilder.getReferenceResidue(
        reloaded, -1, catalog=catalog
    )
    assert recognized.get_resname() == "MYR"
    assert atom_names(recognized) == ["N", "CA", "C", "O", "CB", "C1"]

    oxt_loaded = save_and_reload(structure, temp_dir / "oxt.pdb")
    returned = PeptideBuilder.add_terminal_OXT(oxt_loaded, catalog=catalog)
    assert returned is oxt_loaded
    oxt_terminal = chain_residues(oxt_loaded)[-1]
    assert "OXT" in oxt_terminal
    assert all(
        math.isfinite(float(value))
        for value in oxt_terminal["OXT"].coord
    )

    added = save_and_reload(structure, temp_dir / "added.pdb")
    returned = PeptideBuilder.add_residue(added, "A", catalog=catalog)
    assert returned is added
    assert [residue.get_resname() for residue in chain_residues(added)] == [
        "ALA",
        "MYR",
        "ALA",
    ]
    assert atom_names(chain_residues(added)[-1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
    ]
    assert "OXT" not in chain_residues(added)[-1]
    assert (
        PeptideBuilder.getReferenceResidue(
            added, -1, catalog=catalog
        ).get_resname()
        == "ALA"
    )
    PeptideBuilder.add_terminal_OXT(added, catalog=catalog)
    assert "OXT" in chain_residues(added)[-1]

    from_geo = save_and_reload(structure, temp_dir / "from_geo.pdb")
    PeptideBuilder.add_residue_from_geo(
        from_geo, Geometry.geometry("A"), catalog=catalog
    )
    assert [
        residue.get_resname() for residue in chain_residues(from_geo)
    ] == ["ALA", "MYR", "ALA"]

    appended_custom = save_and_reload(
        structure, temp_dir / "appended_custom.pdb"
    )
    PeptideBuilder.add_residue(
        appended_custom, "custom:MYRES", catalog=catalog
    )
    assert [
        residue.get_resname()
        for residue in chain_residues(appended_custom)
    ] == ["ALA", "MYR", "MYR"]
    assert atom_names(chain_residues(appended_custom)[-1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "C1",
    ]


def test_reloaded_builtin_library_product_works_without_catalog(temp_dir):
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(structure, "S:phosphorylation")
    path = temp_dir / "builtin_reloaded.pdb"
    reloaded = save_and_reload(structure, path)
    terminal = chain_residues(reloaded)[-1]
    assert terminal.get_resname() == "Q3W"
    assert getattr(
        terminal, "_peptideconstructor_residue_spec", None
    ) is None

    recognized = PeptideBuilder.getReferenceResidue(reloaded, -1)
    assert recognized.get_resname() == "Q3W"
    PeptideBuilder.add_terminal_OXT(reloaded)
    assert "OXT" in chain_residues(reloaded)[-1]

    added = save_and_reload(structure, temp_dir / "builtin_added.pdb")
    PeptideBuilder.add_residue(added, "A")
    assert [residue.get_resname() for residue in chain_residues(added)] == [
        "ALA",
        "Q3W",
        "ALA",
    ]


def test_custom_terminal_and_oxt_error_paths_preserved(temp_dir):
    catalog = custom_file_catalog(temp_dir)
    custom_only = PeptideBuilder.initialize_res(
        "custom:MYRES", catalog=catalog
    )
    assert atom_names(chain_residues(custom_only)[0]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "C1",
    ]
    PeptideBuilder.add_terminal_OXT(custom_only, catalog=catalog)
    assert atom_names(chain_residues(custom_only)[0])[-1] == "OXT"
    with pytest.raises(ValueError, match="already has an OXT atom"):
        PeptideBuilder.add_terminal_OXT(custom_only, catalog=catalog)

    missing_atom = PeptideBuilder.initialize_res(
        "custom:MYRES", catalog=catalog
    )
    del missing_atom[0]["A"][1]["O"]
    with pytest.raises(ValueError, match="missing atom"):
        PeptideBuilder.add_terminal_OXT(missing_atom, catalog=catalog)

    before = structure_signature(custom_only)
    with pytest.raises(ValueError, match="standard amino acids"):
        append_residue(custom_only, "A", catalog=catalog)
    assert structure_signature(custom_only) == before

    with pytest.raises(ValueError, match="capped residue"):
        PeptideBuilder.add_terminal_OXT(
            PeptideBuilder.initialize_res("ACE", catalog=catalog),
            catalog=catalog,
        )
    with pytest.raises(ValueError, match="NME is a C-terminal cap"):
        PeptideBuilder.initialize_res("NME", catalog=catalog)

    nme_terminated = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(nme_terminated, "NME", catalog=catalog)
    with pytest.raises(ValueError, match="after NME"):
        PeptideBuilder.add_residue(
            nme_terminated, "A", catalog=catalog
        )


def test_builder_helpers_keep_positional_signatures_with_catalog(
    temp_dir,
):
    catalog = custom_file_catalog(temp_dir)
    with_catalog = PeptideBuilder.initialize_res("A")
    returned = PeptideBuilder.add_residue(
        with_catalog,
        "A",
        -60.0,
        -50.0,
        180.0,
        model_id=0,
        chain_id="A",
        catalog=catalog,
    )
    assert returned is with_catalog
    without_catalog = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(
        without_catalog, "A", -60.0, -50.0, 180.0
    )
    assert_structures_identical(with_catalog, without_catalog)

    assert (
        PeptideBuilder.getReferenceResidue(
            with_catalog, -1, 0, "A", catalog=catalog
        ).get_resname()
        == "ALA"
    )
    PeptideBuilder.add_residue_from_geo(
        with_catalog, Geometry.geometry("G"), 0, "A", catalog=catalog
    )
    assert chain_residues(with_catalog)[-1].get_resname() == "GLY"
    PeptideBuilder.add_terminal_OXT(
        with_catalog, 1.23, model_id=0, chain_id="A", catalog=catalog
    )
    assert "OXT" in chain_residues(with_catalog)[-1]

    built = build_peptide(["A", "custom:MYRES"], catalog=catalog)
    assert [residue.get_resname() for residue in chain_residues(built)] == [
        "ALA",
        "MYR",
    ]
