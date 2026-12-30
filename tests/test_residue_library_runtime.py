"""Tests for the data-driven modified-residue runtime support.

Inline ``ResidueSpec``/``SpecGeo`` tests need no catalog data. Whole-catalog
tests are skipped until ``PeptideConstructor/data/residue_library.json`` is
present and then exercise all 390 products.
"""

import json
import math
from dataclasses import FrozenInstanceError
from pathlib import Path

import pytest
from Bio.PDB import PDBParser
from Bio.PDB.Atom import Atom

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    append_residue,
    append_residues,
    build_peptide,
    residue_library,
    seq2pep,
    validate_structure,
)
from PeptideConstructor.residue_spec import (
    AtomSpec,
    ResidueSpec,
    SpecGeo,
    atom_spec_from_dict,
    residue_spec_from_dict,
)
from PeptideConstructor.validation import PeptideValidationError

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = (
    PROJECT_ROOT / "PeptideConstructor" / "data" / "residue_library.json"
)
PDB_DIR = Path(__file__).resolve().parent / "pdbs"
HAS_CATALOG = DATA_PATH.exists()
requires_catalog = pytest.mark.skipif(
    not HAS_CATALOG, reason="residue_library.json has not been generated yet"
)
ALIASES = {
    "N:deamidation": "D",
    "n:deamidation": "d",
    "Q:deamidation": "E",
    "q:deamidation": "e",
    "A:hydroxylation": "S",
    "a:hydroxylation": "s",
}
MIXED_KEY = "S:phosphorylation"
D_MIXED_KEY = "s:phosphorylation"


@pytest.fixture(scope="module")
def catalog():
    if not DATA_PATH.exists():
        pytest.skip("residue_library.json has not been generated yet")
    with DATA_PATH.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


def structure_signature(structure, model_id=0, chain_id="A"):
    signature = []
    for residue in chain_residues(structure, model_id, chain_id):
        atoms = tuple(
            (
                atom.get_name(),
                tuple(float(value) for value in atom.coord),
                atom.element,
                atom.get_fullname(),
                atom.get_occupancy(),
                atom.get_bfactor(),
            )
            for atom in residue.get_atoms()
        )
        signature.append((residue.get_id(), residue.get_resname(), atoms))
    return signature


def atom_names(residue):
    return [atom.get_name() for atom in residue.get_atoms()]


def signed_volume(residue):
    n = residue["N"].coord
    ca = residue["CA"].coord
    c = residue["C"].coord
    cb = residue["CB"].coord
    b = c - ca
    c_vec = n - ca
    d = cb - ca
    normal = (
        b[1] * c_vec[2] - b[2] * c_vec[1],
        b[2] * c_vec[0] - b[0] * c_vec[2],
        b[0] * c_vec[1] - b[1] * c_vec[0],
    )
    return float(
        normal[0] * d[0] + normal[1] * d[1] + normal[2] * d[2]
    )


def build_inline_spec(
    key="A:test",
    pdb_name="X01",
    parent="A",
    chirality="L",
    dihedral=None,
):
    parent_geo = Geometry.geometry(parent)
    if dihedral is None:
        dihedral = parent_geo.N_C_CA_CB_diangle
    spec = ResidueSpec(
        key=key,
        pdb_name=pdb_name,
        parent=parent,
        chirality=chirality,
        method="test",
        atoms=(
            AtomSpec(
                "CB",
                "C",
                ("N", "C", "CA"),
                parent_geo.CA_CB_length,
                parent_geo.C_CA_CB_angle,
                dihedral,
            ),
        ),
        provenance={"mode": "inline"},
    )
    return spec, SpecGeo(spec, parent_geo)


# ---------------------------------------------------------------------------
# Inline spec and generic builder tests (no catalog required)
# ---------------------------------------------------------------------------


def test_atom_spec_and_residue_spec_are_frozen():
    atom = AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686)
    assert atom.refs == ("N", "C", "CA")
    with pytest.raises(FrozenInstanceError):
        atom.length = 1.5

    spec = ResidueSpec(
        key="A:test",
        pdb_name="X01",
        parent="A",
        chirality="L",
        atoms=(atom,),
    )
    assert spec.atoms == (atom,)
    assert spec.method is None and spec.site is None
    assert spec.equivalent_to is None
    with pytest.raises(FrozenInstanceError):
        spec.pdb_name = "X02"


def test_spec_dict_helpers_build_frozen_specs():
    atom = atom_spec_from_dict(
        {
            "name": "CB",
            "element": "C",
            "refs": ["N", "C", "CA"],
            "length": "1.52",
            "angle": 109.5,
            "dihedral": 122.686,
        }
    )
    assert isinstance(atom, AtomSpec)
    assert atom.refs == ("N", "C", "CA")
    assert atom.length == pytest.approx(1.52)

    spec = residue_spec_from_dict(
        {
            "key": "ignored",
            "pdb_name": "X01",
            "parent": "A",
            "chirality": "L",
            "method": "test",
            "site": "CB",
            "atoms": [
                {
                    "name": "CB",
                    "element": "C",
                    "refs": ["N", "C", "CA"],
                    "length": 1.52,
                    "angle": 109.5,
                    "dihedral": 122.686,
                }
            ],
            "provenance": {"mode": "inline"},
            "equivalent_to": None,
        },
        key="A:test",
    )
    assert spec.key == "A:test"
    assert spec.pdb_name == "X01"
    assert spec.atoms == (atom,)
    assert spec.provenance == {"mode": "inline"}

    alias = residue_spec_from_dict(
        {
            "pdb_name": "ASP",
            "parent": "N",
            "chirality": "L",
            "method": "deamidation",
            "atoms": [],
            "equivalent_to": "D",
        },
        key="N:deamidation",
    )
    assert alias.equivalent_to == "D"
    assert alias.atoms == ()

    with pytest.raises(ValueError, match="Invalid atom specification"):
        atom_spec_from_dict({"name": "CB"})
    with pytest.raises(ValueError, match="non-empty"):
        residue_spec_from_dict({"pdb_name": "", "parent": "A", "chirality": "L"})


def test_spec_geo_copies_parent_backbone_geometry():
    parent = Geometry.geometry("S")
    spec = ResidueSpec(
        key="S:test",
        pdb_name="Q99",
        parent="S",
        chirality="L",
        atoms=(),
    )
    geo = SpecGeo(spec, parent)
    assert geo.residue_name == "S:test"
    assert geo.spec is spec
    assert geo.parent_geo is parent
    assert geo.phi == parent.phi
    assert geo.psi_im1 == parent.psi_im1
    assert geo.omega == parent.omega
    assert geo.CA_N_length == parent.CA_N_length
    assert geo.CA_C_length == parent.CA_C_length
    assert geo.C_O_length == parent.C_O_length
    assert geo.peptide_bond == parent.peptide_bond
    assert geo.CA_C_N_angle == parent.CA_C_N_angle
    assert geo.C_N_CA_angle == parent.C_N_CA_angle

    geo.phi = -60.0
    geo.psi_im1 = -50.0
    assert geo.phi == -60.0 and geo.psi_im1 == -50.0
    assert parent.phi == -120 and parent.psi_im1 == 140

    default_parent_geo = SpecGeo(spec)
    assert default_parent_geo.phi == Geometry.geometry("S").phi
    assert getattr(geo, "inputRotamers", None) is None


def test_spec_geo_rejects_wrong_argument_types():
    spec, geo = build_inline_spec()
    with pytest.raises(TypeError):
        SpecGeo("not a spec")
    with pytest.raises(TypeError):
        SpecGeo(spec, "not a geo")
    assert isinstance(geo, Geometry.Geo)


def test_generic_builder_matches_standard_sidechain_and_atom_metadata():
    spec, spec_geo = build_inline_spec()
    structure = PeptideBuilder.make_structure_from_geos([spec_geo])
    residue = chain_residues(structure)[0]

    assert residue.get_resname() == "X01"
    assert residue.get_id() == (" ", 1, " ")
    assert atom_names(residue) == ["N", "CA", "C", "O", "CB"]
    expected_metadata = {
        "N": (" N", "N"),
        "CA": (" CA", "C"),
        "C": (" C", "C"),
        "O": (" O", "O"),
        "CB": (" CB", "C"),
    }
    for atom in residue.get_atoms():
        fullname, element = expected_metadata[atom.get_name()]
        assert atom.get_fullname() == fullname
        assert atom.element == element
        assert atom.get_occupancy() == pytest.approx(1.0)
        assert atom.get_bfactor() == pytest.approx(0.0)
        assert all(math.isfinite(float(value)) for value in atom.coord)

    alanine = chain_residues(PeptideBuilder.initialize_res("A"))[0]
    assert (
        abs(residue["CB"].coord - alanine["CB"].coord) < 1e-9
    ).all()

    direct = PeptideBuilder.make_res_of_type(
        1,
        residue["N"],
        residue["CA"],
        residue["C"],
        residue["O"],
        spec_geo,
    )
    assert atom_names(direct) == ["N", "CA", "C", "O", "CB"]
    assert PeptideBuilder._make_res_from_spec is PeptideBuilder.make_res_from_spec


def test_generic_builder_supports_d_parent_geometry():
    spec_l, geo_l = build_inline_spec(
        key="A:test", pdb_name="X01", parent="A", chirality="L"
    )
    spec_d, geo_d = build_inline_spec(
        key="a:test", pdb_name="R01", parent="a", chirality="D"
    )
    res_l = chain_residues(
        PeptideBuilder.make_structure_from_geos([geo_l])
    )[0]
    res_d = chain_residues(
        PeptideBuilder.make_structure_from_geos([geo_d])
    )[0]
    assert res_l.get_resname() == "X01"
    assert res_d.get_resname() == "R01"
    assert signed_volume(res_l) * signed_volume(res_d) < 0
    assert (res_l["CB"].coord[:2] == res_d["CB"].coord[:2]).all()
    assert res_l["CB"].coord[2] == pytest.approx(-res_d["CB"].coord[2])


def test_builder_adds_spec_residue_after_standard_residue():
    _, spec_geo = build_inline_spec()
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(structure, spec_geo)
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == ["ALA", "X01"]
    assert atom_names(residues[1]) == ["N", "CA", "C", "O", "CB"]

    initialized = PeptideBuilder.initialize_res(spec_geo)
    assert chain_residues(initialized)[0].get_resname() == "X01"


def test_builder_can_extend_and_cap_a_spec_geo_terminal_residue():
    _, spec_geo = build_inline_spec()
    structure = PeptideBuilder.initialize_res(spec_geo)
    PeptideBuilder.add_residue(structure, spec_geo)
    assert [residue.get_resname() for residue in chain_residues(structure)] == [
        "X01",
        "X01",
    ]
    assert PeptideBuilder.getReferenceResidue(
        structure, -1
    ).get_resname() == "X01"
    PeptideBuilder.add_terminal_OXT(structure)
    assert "OXT" in chain_residues(structure)[-1]
    report = validate_structure(structure)
    assert report.ok
    assert report.warnings == []
    assert not any(
        issue.code == "unsupported_residue" for issue in report.issues
    )


def test_generic_builder_rejects_duplicate_missing_and_non_finite_atoms():
    def make_geo(atoms):
        spec = ResidueSpec(
            key="A:test",
            pdb_name="X01",
            parent="A",
            chirality="L",
            atoms=tuple(atoms),
        )
        return SpecGeo(spec, Geometry.geometry("A"))

    duplicate = AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686)
    with pytest.raises(ValueError, match="Duplicate atom name"):
        PeptideBuilder.make_structure_from_geos(
            [make_geo([duplicate, duplicate])]
        )

    with pytest.raises(ValueError, match="Duplicate atom name"):
        PeptideBuilder.make_structure_from_geos(
            [
                make_geo(
                    [
                        AtomSpec(
                            "CA", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686
                        )
                    ]
                )
            ]
        )

    with pytest.raises(ValueError, match="unplaced"):
        PeptideBuilder.make_structure_from_geos(
            [
                make_geo(
                    [
                        AtomSpec(
                            "CB", "C", ("N", "C", "MISSING"), 1.52, 109.5, 0.0
                        )
                    ]
                )
            ]
        )

    with pytest.raises(ValueError, match="unplaced"):
        PeptideBuilder.make_structure_from_geos(
            [
                make_geo(
                    [
                        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 0.0),
                        AtomSpec("CG", "C", ("N", "CA", "CD"), 1.52, 109.5, 0.0),
                    ]
                )
            ]
        )

    with pytest.raises(ValueError, match="exactly three"):
        PeptideBuilder.make_structure_from_geos(
            [
                make_geo(
                    [
                        AtomSpec(
                            "CB", "C", ("N", "C"), 1.52, 109.5, 122.686
                        )
                    ]
                )
            ]
        )

    for bad_length, bad_angle, bad_dihedral in (
        (float("nan"), 109.5, 0.0),
        (1.52, float("inf"), 0.0),
        (1.52, 109.5, float("nan")),
    ):
        with pytest.raises(ValueError, match="non-finite"):
            PeptideBuilder.make_structure_from_geos(
                [
                    make_geo(
                        [
                            AtomSpec(
                                "CB",
                                "C",
                                ("N", "C", "CA"),
                                bad_length,
                                bad_angle,
                                bad_dihedral,
                            )
                        ]
                    )
                ]
            )


# ---------------------------------------------------------------------------
# Standard list-sequence behavior without catalog dependency
# ---------------------------------------------------------------------------


def test_standard_list_sequence_matches_string_sequence():
    for cap in (0, 1, 2, 3):
        from_list = build_peptide(["A", "V"], cap=cap)
        from_string = build_peptide("AV", cap=cap)
        assert structure_signature(from_list) == structure_signature(
            from_string
        )

    from_tuple = build_peptide(("A", "V"), cap=1)
    from_list = build_peptide(["A", "V"], cap=1)
    assert structure_signature(from_tuple) == structure_signature(from_list)


def test_list_sequence_ss_and_seq2pep():
    built = build_peptide(["A", "V"], secondary_structure=["a", "b"])
    manual = build_peptide(
        "AV", secondary_structure=[(-60.0, -50.0), (-140.0, 130.0)]
    )
    assert structure_signature(built) == structure_signature(manual)

    structure, capped = seq2pep(["A", "V"], cap=1, ss="l")
    assert capped == ["ACE", "A", "V", "NME"]
    assert [res.get_resname() for res in chain_residues(structure)] == [
        "ACE",
        "ALA",
        "VAL",
        "NME",
    ]


def test_list_sequence_validation_standard():
    structure = build_peptide("ACDE")
    assert validate_structure(
        structure, sequence=["A", "C", "D", "E"]
    ).issues == []
    assert validate_structure(
        build_peptide("acde"), sequence=["a", "c", "d", "e"]
    ).issues == []
    report = validate_structure(build_peptide("acde"), sequence=["A", "C", "D", "E"])
    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ] * 4


def test_validate_sequence_type_errors_preserve_message():
    structure = build_peptide("AK")
    with pytest.raises(ValueError, match="sequence must be a string"):
        validate_structure(structure, sequence=123)
    with pytest.raises(ValueError, match="sequence\\[0\\]"):
        validate_structure(structure, sequence=[123])
    with pytest.raises(ValueError, match="caps"):
        validate_structure(structure, sequence=["ACE", "A"])


def test_list_sequence_basic_errors():
    with pytest.raises(ValueError, match="must not be empty"):
        build_peptide([])
    with pytest.raises(ValueError, match="must be a string"):
        build_peptide(123)
    with pytest.raises(ValueError, match="must be a string"):
        build_peptide([1])
    with pytest.raises(ValueError, match="caps"):
        build_peptide(["ACE", "A"])
    with pytest.raises(ValueError, match="caps"):
        append_residues(build_peptide("A"), ["NME"])


def test_append_list_standard_sequences_match_string_sequence():
    def load(filename):
        return PDBParser(QUIET=True).get_structure(
            filename, str(PDB_DIR / filename)
        )

    from_list = load("extended.pdb")
    append_residues(from_list, ["A", "K"], secondary_structure="a")
    from_string = load("extended.pdb")
    append_residues(from_string, "AK", secondary_structure="a")
    assert structure_signature(from_list) == structure_signature(from_string)


# ---------------------------------------------------------------------------
# Whole-catalog tests
# ---------------------------------------------------------------------------


@requires_catalog
def test_catalog_shape_and_counts(catalog):
    assert catalog["schema_version"] == 1
    assert len(catalog["parents"]) == 39
    assert len(catalog["methods"]) == 20
    assert len(catalog["products"]) == 390
    assert len(residue_library.parent_keys()) == 39
    assert len(residue_library.method_keys()) == 20
    assert len(residue_library.product_keys()) == 390
    assert len(residue_library.PARENT_KEYS) == 39
    assert len(residue_library.METHOD_KEYS) == 20
    assert len(residue_library.PRODUCT_KEYS) == 390

    parents = catalog["parents"]
    expected_l = set("ACDEFGHIKLMNPQRSTVWY")
    expected_d = set("acdefghiklmnpqrstvwy") - {"g"}
    assert set(parents) == expected_l | expected_d
    assert all(not key.startswith("G:") for key in catalog["products"])
    assert all(not key.startswith("g:") for key in catalog["products"])

    products = catalog["products"]
    aliases = {
        key: entry["equivalent_to"]
        for key, entry in products.items()
        if entry.get("equivalent_to") is not None
    }
    assert aliases == ALIASES
    assert len(aliases) == 6
    novel = {
        key: entry
        for key, entry in products.items()
        if entry.get("equivalent_to") is None
    }
    assert len(novel) == 384

    pdb_names = set()
    methods = set(catalog["methods"])
    for key, entry in novel.items():
        assert entry["key"] == key
        assert key == "{}:{}".format(entry["parent"], entry["method"])
        assert entry["parent"] in parents
        assert entry["method"] in methods
        assert entry["chirality"] in ("L", "D")
        name = entry["pdb_name"]
        assert len(name) == 3
        expected_initial = "Q" if entry["chirality"] == "L" else "R"
        assert name[0] == expected_initial
        assert name not in pdb_names
        pdb_names.add(name)
        assert entry["atoms"]
        atom_names_seen = set()
        for atom in entry["atoms"]:
            assert len(atom["refs"]) == 3
            assert atom["name"] not in atom_names_seen
            atom_names_seen.add(atom["name"])
            assert all(ref in atom_names_seen or ref in ("N", "CA", "C", "O") for ref in atom["refs"])

    for key, equivalent in aliases.items():
        entry = products[key]
        assert entry["pdb_name"] == (
            "ASP" if equivalent.upper() == "D" else "GLU" if equivalent.upper() == "E" else "SER"
        )
        assert entry["atoms"] == []
        assert entry["chirality"] == ("L" if equivalent.isupper() else "D")

    assert MIXED_KEY in products
    assert D_MIXED_KEY in products


@requires_catalog
def test_library_lookup_helpers(catalog):
    products = catalog["products"]
    assert residue_library.is_standard_key("A")
    assert residue_library.is_standard_key("a")
    assert residue_library.is_standard_key("g")
    assert residue_library.is_standard_key("ACE")
    assert residue_library.is_standard_key("NME")
    assert not residue_library.is_standard_key("Z")
    assert not residue_library.is_standard_key("S:phosphorylation")
    assert not residue_library.is_library_key("A")
    assert residue_library.is_library_key(MIXED_KEY)
    assert residue_library.is_library_key("N:deamidation")

    assert residue_library.resolve_key("A") == ("standard", "A")
    assert residue_library.resolve_key("ACE") == ("standard", "ACE")
    for alias, equivalent in ALIASES.items():
        assert residue_library.is_alias_key(alias)
        assert residue_library.resolve_key(alias) == ("standard", equivalent)
        assert residue_library.equivalent_standard_key(alias) == equivalent
        assert residue_library.chirality_for_key(alias) == (
            "L" if equivalent.isupper() else "D"
        )
        assert residue_library.pdb_name_for_key(
            alias
        ) in ("ASP", "GLU", "SER")
    assert not residue_library.is_alias_key(MIXED_KEY)
    assert residue_library.equivalent_standard_key(MIXED_KEY) is None

    kind, spec = residue_library.resolve_key(MIXED_KEY)
    assert kind == "spec"
    assert isinstance(spec, ResidueSpec)
    assert spec.key == MIXED_KEY
    assert residue_library.get_residue_spec(MIXED_KEY) is spec
    assert residue_library.get_residue_spec(D_MIXED_KEY).chirality == "D"
    assert residue_library.spec_for_pdb_name(spec.pdb_name) is spec
    assert residue_library.spec_for_pdb_name("ALA") is None
    assert residue_library.spec_for_pdb_name("ZZZ") is None
    alias_pdb_name = products["N:deamidation"]["pdb_name"]
    assert residue_library.spec_for_pdb_name(alias_pdb_name) is None

    for bad in ("A", "ACE", "N:deamidation", "S:not-a-method", 123):
        with pytest.raises(ValueError):
            residue_library.get_residue_spec(bad)
    with pytest.raises(ValueError, match="S:phosphorylation"):
        residue_library.resolve_key("Z")
    with pytest.raises(ValueError):
        residue_library.geometry_for_key("S:not-a-method")

    standard_geo = residue_library.geometry_for_key("A")
    assert isinstance(standard_geo, Geometry.AlaGeo)
    assert not isinstance(standard_geo, SpecGeo)
    alias_geo = residue_library.geometry_for_key("N:deamidation")
    assert isinstance(alias_geo, Geometry.AspGeo)
    assert not isinstance(alias_geo, SpecGeo)
    spec_geo = residue_library.geometry_for_key(MIXED_KEY)
    assert isinstance(spec_geo, SpecGeo)
    assert spec_geo.spec is spec
    assert spec_geo.residue_name == MIXED_KEY
    parent_geo = Geometry.geometry(spec.parent)
    assert spec_geo.phi == parent_geo.phi
    assert spec_geo.psi_im1 == parent_geo.psi_im1

    metadata = residue_library.list_modified_residues()
    assert len(metadata) == 390
    assert residue_library.list_library_products() == metadata
    assert {item["key"] for item in metadata} == set(products)
    required_fields = {
        "key",
        "parent",
        "method",
        "chirality",
        "site",
        "pdb_name",
        "equivalent_to",
        "provenance",
    }
    assert all(required_fields <= set(item) for item in metadata)
    assert residue_library.expected_sidechain_atom_names(MIXED_KEY) == tuple(
        atom.name for atom in spec.atoms
    )
    assert residue_library.expected_sidechain_atom_names("A") == ()
    assert residue_library.expected_atom_names(MIXED_KEY) == (
        "N",
        "CA",
        "C",
        "O",
    ) + tuple(atom.name for atom in spec.atoms)

    import PeptideConstructor

    assert len(PeptideConstructor.PARENT_KEYS) == 39
    assert len(PeptideConstructor.METHOD_KEYS) == 20
    assert len(PeptideConstructor.PRODUCT_KEYS) == 390
    assert len(PeptideConstructor.PARENT_RESIDUES) == 39
    assert len(PeptideConstructor.MODIFICATION_METHODS) == 20
    assert PeptideConstructor.get_residue_spec is residue_library.get_residue_spec


@requires_catalog
def test_build_and_validate_all_catalog_products(catalog):
    products = catalog["products"]
    for key, entry in products.items():
        structure = build_peptide([key])
        residues = chain_residues(structure)
        assert len(residues) == 1, key
        residue = residues[0]
        assert residue.get_resname() == entry["pdb_name"], key

        names = atom_names(residue)
        if entry.get("equivalent_to") is not None:
            standard_structure = build_peptide(entry["equivalent_to"])
            standard_residue = chain_residues(standard_structure)[0]
            assert names == atom_names(standard_residue), key
        else:
            expected = (
                ["N", "CA", "C", "O"]
                + [atom["name"] for atom in entry["atoms"]]
                + ["OXT"]
            )
            assert names == expected, key

        for atom in residue.get_atoms():
            assert all(
                math.isfinite(float(value)) for value in atom.coord
            ), (key, atom.get_name())
            assert atom.element
            assert atom.get_occupancy() == pytest.approx(1.0)
            assert atom.get_bfactor() == pytest.approx(0.0)

        report = validate_structure(structure, sequence=[key])
        assert report.ok, (key, report.summary())
        assert report.errors == [], (key, report.summary())
        assert report.warnings == [], (key, report.summary())

    with pytest.raises(PeptideValidationError):
        broken = build_peptide([MIXED_KEY])
        chain_residues(broken)[0].detach_child("O")
        validate_structure(broken, sequence=[MIXED_KEY], strict=True)


@requires_catalog
def test_aliases_match_standard_builds(catalog):
    for alias, equivalent in ALIASES.items():
        assert catalog["products"][alias]["equivalent_to"] == equivalent
        for cap in (0, 1):
            alias_structure = build_peptide([alias], cap=cap)
            standard_structure = build_peptide(equivalent, cap=cap)
            assert structure_signature(alias_structure) == structure_signature(
                standard_structure
            ), (alias, cap)

        alias_residue = chain_residues(build_peptide([alias]))[0]
        standard_residue = chain_residues(build_peptide(equivalent))[0]
        assert alias_residue.get_resname() == standard_residue.get_resname()
        report = validate_structure(build_peptide([alias]), sequence=[alias])
        assert report.ok
        assert report.issues == []


@requires_catalog
def test_mixed_sequences_caps_and_secondary_structure(catalog):
    products = catalog["products"]
    assert MIXED_KEY in products and D_MIXED_KEY in products
    l_pdb = products[MIXED_KEY]["pdb_name"]
    d_pdb = products[D_MIXED_KEY]["pdb_name"]

    mixed = build_peptide(["A", MIXED_KEY, "K"])
    residues = chain_residues(mixed)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        l_pdb,
        "LYS",
    ]
    assert "OXT" in residues[-1]
    assert validate_structure(
        mixed, sequence=["A", MIXED_KEY, "K"]
    ).issues == []

    with_ss = build_peptide(
        ["A", MIXED_KEY, "K"],
        secondary_structure=["a", "b", (-140.0, 130.0)],
    )
    assert structure_signature(with_ss) != structure_signature(mixed)
    assert validate_structure(
        with_ss, sequence=["A", MIXED_KEY, "K"]
    ).issues == []

    expected_names = {
        0: ["ALA", l_pdb, "LYS"],
        1: ["ACE", "ALA", l_pdb, "LYS", "NME"],
        2: ["ACE", "ALA", l_pdb, "LYS"],
        3: ["ALA", l_pdb, "LYS", "NME"],
    }
    for cap, names in expected_names.items():
        capped = build_peptide(["A", MIXED_KEY, "K"], cap=cap)
        assert [res.get_resname() for res in chain_residues(capped)] == names
        report = validate_structure(
            capped, sequence=["A", MIXED_KEY, "K"]
        )
        assert report.ok, (cap, report.summary())
        assert report.warnings == [], (cap, report.summary())

    d_mixed = build_peptide(["A", D_MIXED_KEY, "K"])
    assert [res.get_resname() for res in chain_residues(d_mixed)] == [
        "ALA",
        d_pdb,
        "LYS",
    ]
    assert products[D_MIXED_KEY]["chirality"] == "D"
    assert validate_structure(
        d_mixed, sequence=["A", D_MIXED_KEY, "K"]
    ).issues == []
    mismatch = validate_structure(
        d_mixed, sequence=["A", MIXED_KEY, "K"]
    )
    assert not mismatch.ok
    assert [issue.code for issue in mismatch.errors] == [
        "sequence_mismatch"
    ]


@requires_catalog
def test_d_preset_warning_and_proline_warning_for_library_keys(catalog, capsys):
    build_peptide(["A", D_MIXED_KEY], secondary_structure="a")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "D-rich peptides" in captured.err

    build_peptide(["A", MIXED_KEY], secondary_structure="a")
    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err

    proline_keys = [
        key
        for key, entry in catalog["products"].items()
        if entry.get("equivalent_to") is None
        and entry["parent"] in ("P", "p")
        and entry["chirality"] == "L"
    ]
    if proline_keys:
        build_peptide([proline_keys[0]], secondary_structure="a")
        captured = capsys.readouterr()
        assert captured.out == ""
        assert "Proline" in captured.err


@requires_catalog
def test_library_residue_terminal_and_nonterminal_oxt_and_caps(catalog):
    l_pdb = catalog["products"][MIXED_KEY]["pdb_name"]
    d_pdb = catalog["products"][D_MIXED_KEY]["pdb_name"]

    terminal = build_peptide(["A", MIXED_KEY], cap=0)
    assert "OXT" in chain_residues(terminal)[-1]
    assert chain_residues(terminal)[-1].get_resname() == l_pdb
    assert validate_structure(
        terminal, sequence=["A", MIXED_KEY]
    ).issues == []

    non_terminal = build_peptide([MIXED_KEY, "K"], cap=0)
    assert "OXT" not in chain_residues(non_terminal)[0]
    assert "OXT" in chain_residues(non_terminal)[-1]
    assert validate_structure(
        non_terminal, sequence=[MIXED_KEY, "K"]
    ).issues == []

    terminal_cap2 = build_peptide(["A", MIXED_KEY], cap=2)
    assert [
        residue.get_resname() for residue in chain_residues(terminal_cap2)
    ] == ["ACE", "ALA", l_pdb]
    assert "OXT" in chain_residues(terminal_cap2)[-1]
    assert validate_structure(
        terminal_cap2, sequence=["A", MIXED_KEY]
    ).issues == []

    non_terminal_cap3 = build_peptide([MIXED_KEY, "K"], cap=3)
    assert [
        residue.get_resname()
        for residue in chain_residues(non_terminal_cap3)
    ] == [l_pdb, "LYS", "NME"]
    assert all(
        "OXT" not in residue for residue in chain_residues(non_terminal_cap3)
    )
    assert validate_structure(
        non_terminal_cap3, sequence=[MIXED_KEY, "K"]
    ).issues == []

    capped_terminal = build_peptide(["A", MIXED_KEY], cap=1)
    assert [
        residue.get_resname() for residue in chain_residues(capped_terminal)
    ] == ["ACE", "ALA", l_pdb, "NME"]
    assert validate_structure(
        capped_terminal, sequence=["A", MIXED_KEY]
    ).issues == []

    d_terminal = build_peptide(["A", D_MIXED_KEY], cap=0)
    assert chain_residues(d_terminal)[-1].get_resname() == d_pdb
    assert "OXT" in chain_residues(d_terminal)[-1]
    assert validate_structure(
        d_terminal, sequence=["A", D_MIXED_KEY]
    ).issues == []


@requires_catalog
def test_d_products_mirror_l_products(catalog):
    products = catalog["products"]
    pairs = [(MIXED_KEY, D_MIXED_KEY)]
    for key, entry in products.items():
        if entry.get("equivalent_to") is not None:
            continue
        parent = entry["parent"]
        if not parent.isupper():
            continue
        d_key = "{}:{}".format(parent.lower(), entry["method"])
        if d_key in products and products[d_key].get("equivalent_to") is None:
            pair = (key, d_key)
            if pair not in pairs:
                pairs.append(pair)
        if len(pairs) >= 4:
            break

    for l_key, d_key in pairs:
        assert l_key in products and d_key in products
        assert products[l_key]["chirality"] == "L"
        assert products[d_key]["chirality"] == "D"
        l_residue = chain_residues(build_peptide([l_key]))[0]
        d_residue = chain_residues(build_peptide([d_key]))[0]
        l_atoms = list(l_residue.get_atoms())
        d_atoms = list(d_residue.get_atoms())
        assert [a.get_name() for a in l_atoms] == [
            a.get_name() for a in d_atoms
        ]
        for l_atom, d_atom in zip(l_atoms, d_atoms):
            mirrored = l_atom.coord * (1.0, 1.0, -1.0)
            assert (
                abs(mirrored - d_atom.coord) < 1e-6
            ).all(), (l_key, d_key, l_atom.get_name())


@requires_catalog
def test_rotamers_with_library_and_standard_residues(catalog):
    # Val CG1/CG2 share the CA-CB rotation axis; their targets must have
    # equal rotation deltas from the geometry defaults (177.2, -63.3):
    # 70.0 shifts CG2 to -170.5.
    values = [70.0, -170.5]
    from_list = build_peptide(
        ["A", "V"], rotamers={1: values}
    )
    from_string = build_peptide("AV", rotamers={1: values})
    assert structure_signature(from_list) == structure_signature(from_string)

    mixed_standard = build_peptide(["V", MIXED_KEY], rotamers={0: values})
    manual = build_peptide(["V", MIXED_KEY])
    assert structure_signature(mixed_standard) != structure_signature(manual)
    assert validate_structure(
        mixed_standard, sequence=["V", MIXED_KEY]
    ).ok

    mixed_rotated = build_peptide([MIXED_KEY], rotamers={0: [60.0]})
    assert structure_signature(mixed_rotated) != structure_signature(
        build_peptide([MIXED_KEY])
    )
    assert validate_structure(
        mixed_rotated, sequence=[MIXED_KEY]
    ).ok

    with pytest.raises(ValueError, match="expected 1 rotamer angle"):
        build_peptide([MIXED_KEY], rotamers={0: values})

    with pytest.raises(ValueError, match="does not support rotamers"):
        build_peptide(["A", MIXED_KEY], rotamers={0: values})

    with pytest.raises(ValueError, match="expected 1 rotamer angle"):
        append_residues(
            build_peptide("A"), [MIXED_KEY], rotamers={0: values}
        )

    explicit = PeptideBuilder.initialize_res("A")
    append_residue(explicit, MIXED_KEY, phi=-60.0, psi_im1=-50.0)
    manual = PeptideBuilder.initialize_res("A")
    geo = residue_library.geometry_for_key(MIXED_KEY)
    geo.phi, geo.psi_im1 = -60.0, -50.0
    PeptideBuilder.add_residue(manual, geo)
    assert structure_signature(explicit) == structure_signature(manual)


@requires_catalog
def test_sequence_and_key_errors_with_catalog(catalog):
    with pytest.raises(ValueError) as excinfo:
        build_peptide(["A", "S:not-a-method"])
    message = str(excinfo.value)
    assert "S:not-a-method" in message
    assert "S:phosphorylation" in message

    with pytest.raises(ValueError) as excinfo:
        build_peptide(["A", "Z"])
    assert "Z" in str(excinfo.value)
    assert "S:phosphorylation" in str(excinfo.value)

    with pytest.raises(ValueError):
        validate_structure(build_peptide("A"), sequence=["S:not-a-method"])

    built_tuple = build_peptide(("A", MIXED_KEY))
    assert len(chain_residues(built_tuple)) == 2


@requires_catalog
def test_validation_library_residues(catalog):
    products = catalog["products"]
    spec = residue_library.get_residue_spec(MIXED_KEY)
    structure = build_peptide([MIXED_KEY])
    residue = chain_residues(structure)[0]

    report = validate_structure(structure)
    assert report.ok
    assert report.warnings == []
    assert not any(
        issue.code == "unsupported_residue" for issue in report.issues
    )

    assert validate_structure(
        structure, sequence=[MIXED_KEY], strict=True
    ).ok

    sidechain_atom = spec.atoms[-1].name
    missing_sidechain = build_peptide([MIXED_KEY])
    chain_residues(missing_sidechain)[0].detach_child(sidechain_atom)
    report = validate_structure(
        missing_sidechain, sequence=[MIXED_KEY]
    )
    assert not report.ok
    missing_issues = [
        issue for issue in report.errors if issue.code == "missing_atom"
    ]
    assert len(missing_issues) == 1
    assert missing_issues[0].residue_id == 1
    assert sidechain_atom in missing_issues[0].message
    with pytest.raises(PeptideValidationError, match="missing_atom"):
        validate_structure(
            missing_sidechain, sequence=[MIXED_KEY], strict=True
        )

    report = validate_structure(structure, sequence=["A"])
    assert [issue.code for issue in report.errors] == ["sequence_mismatch"]
    report = validate_structure(structure, sequence=[MIXED_KEY, "A"])
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("sequence_mismatch", None)
    ]
    report = validate_structure(structure, sequence=[MIXED_KEY, MIXED_KEY])
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("sequence_mismatch", None)
    ]

    d_structure = build_peptide([D_MIXED_KEY])
    d_residue = chain_residues(d_structure)[0]
    assert validate_structure(
        d_structure, sequence=[D_MIXED_KEY]
    ).issues == []
    d_residue.resname = products[MIXED_KEY]["pdb_name"]
    report = validate_structure(d_structure, sequence=[MIXED_KEY])
    assert not report.ok
    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ]
    assert report.errors[0].residue_id == 1

    duplicate_structure = build_peptide(["A", MIXED_KEY, "K"])
    middle = chain_residues(duplicate_structure)[1]
    middle.child_list.append(middle["CB"])
    report = validate_structure(duplicate_structure)
    assert any(
        issue.code == "duplicate_atom" and issue.residue_id == 2
        for issue in report.errors
    )

    moved_structure = build_peptide(["A", MIXED_KEY, "K"])
    ca = chain_residues(moved_structure)[1]["CA"]
    coord = ca.coord.copy()
    coord[0] += 0.3
    ca.set_coord(coord)
    warnings = [
        issue
        for issue in validate_structure(moved_structure).warnings
        if issue.code == "bond_length"
    ]
    assert warnings
    assert {issue.residue_id for issue in warnings} >= {2}

    oxt_structure = build_peptide(["A", MIXED_KEY, "K"])
    middle = chain_residues(oxt_structure)[1]
    middle.add(
        Atom(
            "OXT",
            middle["O"].coord.copy(),
            0.0,
            1.0,
            " ",
            "OXT",
            0,
            "O",
        )
    )
    report = validate_structure(oxt_structure)
    assert any(
        issue.code == "oxt_position" and issue.residue_id == 2
        for issue in report.errors
    )


@requires_catalog
def test_append_library_residues(catalog):
    products = catalog["products"]
    spec = residue_library.get_residue_spec(MIXED_KEY)
    l_pdb = spec.pdb_name

    structure = build_peptide("A", cap=0)
    assert "OXT" in chain_residues(structure)[0]
    append_residue(structure, MIXED_KEY)
    residues = chain_residues(structure)
    assert len(residues) == 2
    assert [residue.get_id()[1] for residue in residues] == [1, 2]
    assert residues[-1].get_resname() == l_pdb
    assert atom_names(residues[-1]) == (
        ["N", "CA", "C", "O"]
        + [atom.name for atom in spec.atoms]
        + ["OXT"]
    )
    assert "OXT" not in residues[0]
    assert PeptideBuilder.getReferenceResidue(
        structure, -1
    ).get_resname() == l_pdb
    assert validate_structure(
        structure, sequence=["A", MIXED_KEY]
    ).issues == []

    with pytest.raises(ValueError, match="standard amino acids"):
        append_residue(structure, "A")
    with pytest.raises(ValueError, match="standard amino acids"):
        append_residues(structure, ["A"])

    no_oxt = build_peptide("A", cap=0)
    append_residue(no_oxt, MIXED_KEY, preserve_oxt=False)
    assert all("OXT" not in residue for residue in chain_residues(no_oxt))

    multi = build_peptide("A", cap=0)
    append_residues(multi, ["A", MIXED_KEY, "K"])
    residues = chain_residues(multi)
    assert len(residues) == 4
    assert [residue.get_id()[1] for residue in residues] == [1, 2, 3, 4]
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "ALA",
        l_pdb,
        "LYS",
    ]
    assert "OXT" in residues[-1]
    report = validate_structure(
        multi, sequence=["A", "A", MIXED_KEY, "K"]
    )
    assert report.ok, report.summary()
    assert report.warnings == [], report.summary()

    ending_library = build_peptide("A", cap=0)
    append_residues(ending_library, ["K", MIXED_KEY])
    residues = chain_residues(ending_library)
    assert residues[-1].get_resname() == l_pdb
    assert "OXT" in residues[-1]
    assert all("OXT" not in residue for residue in residues[:-1])
    assert validate_structure(
        ending_library, sequence=["A", "K", MIXED_KEY]
    ).issues == []

    no_oxt_multi = build_peptide("A", cap=0)
    append_residues(
        no_oxt_multi, ["K", MIXED_KEY], preserve_oxt=False
    )
    assert all(
        "OXT" not in residue for residue in chain_residues(no_oxt_multi)
    )

    for alias, equivalent in ALIASES.items():
        from_alias = build_peptide("A", cap=0)
        append_residue(from_alias, alias)
        from_standard = build_peptide("A", cap=0)
        append_residue(from_standard, equivalent)
        assert structure_signature(from_alias) == structure_signature(
            from_standard
        ), alias
        assert validate_structure(
            from_alias, sequence=["A", alias]
        ).issues == []

    assert validate_structure(
        build_peptide(["A", MIXED_KEY, "K"]),
        sequence=["A", MIXED_KEY, "K"],
    ).ok
