"""Tests for ResidueCatalog, custom residue files and catalog injection.

Custom residue files are written to temporary directories created inside the
tests directory and cleaned up automatically by :mod:`tempfile`.
"""

import copy
import hashlib
import json
import tempfile
from dataclasses import replace
from pathlib import Path

import pytest

from PeptideConstructor import (
    Geometry,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_peptide,
    residue_library,
    seq2pep,
    validate_structure,
)
from PeptideConstructor.residue_catalog import (
    default_catalog,
    load_custom_residues,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo
from PeptideConstructor.validation import PeptideValidationError

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = (
    PROJECT_ROOT / "PeptideConstructor" / "data" / "residue_library.json"
)
ALIASES = {
    "N:deamidation": "D",
    "n:deamidation": "d",
    "Q:deamidation": "E",
    "q:deamidation": "e",
    "A:hydroxylation": "S",
    "a:hydroxylation": "s",
}
NOVEL_KEY = "S:phosphorylation"
D_NOVEL_KEY = "s:phosphorylation"


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
        yield Path(directory)


def write_json(path, payload):
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def custom_atoms(chirality="L"):
    sign = 1.0 if chirality == "L" else -1.0
    return [
        {
            "name": "CB",
            "element": "C",
            "refs": ["N", "C", "CA"],
            "length": 1.52,
            "angle": 109.5,
            "dihedral": 122.5 * sign,
        },
        {
            "name": "C1",
            "element": "C",
            "refs": ["N", "CA", "CB"],
            "length": 1.46,
            "angle": 112.0,
            "dihedral": 180.0,
        },
    ]


def delta_atom(name="C1", refs=("CD", "CE", "NZ")):
    return {
        "name": name,
        "element": "C",
        "refs": list(refs),
        "length": 1.46,
        "angle": 112.0,
        "dihedral": 180.0,
    }


def residue_entry(
    pdb_name="MYR", parent="A", chirality="L", **overrides
):
    entry = {
        "pdb_name": pdb_name,
        "parent": parent,
        "chirality": chirality,
        "method": "custom",
        "site": "CB",
        "atoms": custom_atoms(chirality),
        "provenance": {"mode": "user", "notes": "test custom residue"},
    }
    entry.update(overrides)
    return entry


def custom_document(entries=None, section="residues"):
    if entries is None:
        entries = {"MYRES": residue_entry()}
    return {"schema_version": 1, section: entries}


def write_custom(temp_dir, payload, name="custom.json"):
    return write_json(temp_dir / name, payload)


def expect_invalid(temp_dir, payload, *substrings, name="invalid.json"):
    path = write_custom(temp_dir, payload, name=name)
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([path])
    message = str(excinfo.value)
    assert str(path) in message
    for text in substrings:
        assert text in message, "expected {!r} in {!r}".format(text, message)
    return message


def expect_raw_invalid(temp_dir, text, *substrings, name="invalid_raw.json"):
    path = temp_dir / name
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([path])
    message = str(excinfo.value)
    assert str(path) in message
    for text_item in substrings:
        assert text_item in message, "expected {!r} in {!r}".format(
            text_item, message
        )
    return message


def structure_signature(structure, model_id=0, chain_id="A"):
    signature = []
    for residue in structure[model_id][chain_id]:
        atoms = tuple(
            (
                atom.get_name(),
                tuple(float(value) for value in atom.coord),
                atom.element,
            )
            for atom in residue.get_atoms()
        )
        signature.append(
            (residue.get_id(), residue.get_resname(), atoms)
        )
    return signature


def resnames(structure, model_id=0, chain_id="A"):
    return [residue.get_resname() for residue in structure[model_id][chain_id]]


def atom_names(residue):
    return [atom.get_name() for atom in residue.get_atoms()]


def make_mixed_catalog(temp_dir):
    payload = custom_document(
        {
            "MYRES": residue_entry(
                pdb_name="MYR",
                parent="A",
                chirality="L",
                method="acylation",
                site="CB",
            ),
            "custom:DMYRES": residue_entry(
                pdb_name="DMR",
                parent="a",
                chirality="D",
                method="custom",
                site="",
            ),
        }
    )
    path = write_custom(temp_dir, payload)
    return path, ResidueCatalog.from_files([path])


# ---------------------------------------------------------------------------
# Default catalog
# ---------------------------------------------------------------------------


def test_default_catalog_matches_builtin_library():
    catalog = ResidueCatalog.default()
    assert ResidueCatalog.default() is catalog
    assert default_catalog() is catalog

    assert catalog.parent_keys() == residue_library.parent_keys()
    assert catalog.method_keys() == residue_library.method_keys()
    assert catalog.product_keys() == residue_library.product_keys()
    assert len(catalog.parent_keys()) == 39
    assert len(catalog.method_keys()) == 20
    assert len(catalog.product_keys()) == 390

    metadata = catalog.list_modified_residues()
    assert metadata == residue_library.list_modified_residues()
    assert catalog.list_library_products() == metadata
    assert len(metadata) == 390
    assert all("source" not in item for item in metadata)

    keys = [
        "A",
        "a",
        "ACE",
        "NME",
        NOVEL_KEY,
        D_NOVEL_KEY,
        *ALIASES,
    ]
    for key in keys:
        assert catalog.is_standard_key(key) == residue_library.is_standard_key(key)
        assert catalog.is_library_key(key) == residue_library.is_library_key(key)
        assert catalog.is_alias_key(key) == residue_library.is_alias_key(key)
        assert catalog.is_custom_key(key) is False
        assert catalog.resolve_key(key) == residue_library.resolve_key(key)
        assert catalog.pdb_name_for_key(key) == residue_library.pdb_name_for_key(key)
        assert (
            catalog.chirality_for_key(key)
            == residue_library.chirality_for_key(key)
        )
        assert (
            catalog.equivalent_standard_key(key)
            == residue_library.equivalent_standard_key(key)
        )
        assert (
            catalog.expected_atom_names(key)
            == residue_library.expected_atom_names(key)
        )
        assert (
            catalog.expected_sidechain_atom_names(key)
            == residue_library.expected_sidechain_atom_names(key)
        )
        builtin_geo = residue_library.geometry_for_key(key)
        catalog_geo = catalog.geometry_for_key(key)
        assert type(catalog_geo) is type(builtin_geo)
        if isinstance(builtin_geo, SpecGeo):
            assert catalog_geo.spec is builtin_geo.spec
            assert catalog.get_residue_spec(key) is residue_library.get_residue_spec(
                key
            )
            pdb_name = residue_library.pdb_name_for_key(key)
            assert (
                catalog.spec_for_pdb_name(pdb_name)
                is residue_library.spec_for_pdb_name(pdb_name)
            )

    assert catalog.spec_for_pdb_name("ALA") is None
    assert catalog.spec_for_pdb_name("ACE") is None
    assert catalog.spec_for_pdb_name("ZZZ") is None
    assert catalog.spec_for_pdb_name("") is None
    assert catalog.spec_for_pdb_name(None) is None
    for alias in ALIASES:
        alias_pdb = residue_library.pdb_name_for_key(alias)
        assert catalog.spec_for_pdb_name(alias_pdb) is None

    with pytest.raises(ValueError, match="standard amino acid"):
        catalog.get_residue_spec("A")
    with pytest.raises(ValueError, match="resolve_key"):
        catalog.get_residue_spec("N:deamidation")
    with pytest.raises(ValueError, match="must be a string"):
        catalog.resolve_key(123)
    with pytest.raises(ValueError, match="must be a string"):
        catalog.get_residue_spec(123)
    with pytest.raises(ValueError, match="Did you mean"):
        catalog.resolve_key("S:phosphorilation")
    with pytest.raises(ValueError, match="S:phosphorylation"):
        catalog.resolve_key("Z")
    with pytest.raises(ValueError):
        catalog.pdb_name_for_key("S:not-a-method")
    with pytest.raises(ValueError):
        catalog.chirality_for_key("S:not-a-method")
    with pytest.raises(ValueError):
        catalog.equivalent_standard_key("S:not-a-method")


def test_default_catalog_metadata_and_suggestions():
    catalog = ResidueCatalog.default()
    info = catalog.catalog_info()
    assert info["schema_version"] == 1
    assert info["custom_count"] == 0
    assert info["custom_keys"] == []
    assert info["custom_files"] == []
    assert info["sources"]["custom_files"] == []
    assert info["sources"]["builtin_data"] == str(residue_library.DATA_PATH)
    expected_sha = hashlib.sha256(DATA_PATH.read_bytes()).hexdigest()
    assert info["sha256"] == expected_sha
    assert info["sources"]["builtin_sha256"] == expected_sha
    assert info["sources"]["builtin_generated_at"] == info["generated_at"]
    assert isinstance(info["sources"]["builtin"], dict)
    assert info["builtin_counts"] == {
        "parents": 39,
        "methods": 20,
        "products": 390,
        "novel": 384,
        "aliases": 6,
    }
    assert json.loads(json.dumps(info)) == info
    assert copy.deepcopy(info) == info

    assert catalog.suggest_keys("S:phosphorilation")[0] == NOVEL_KEY
    assert D_NOVEL_KEY in catalog.suggest_keys("S:phosphorilation")
    assert catalog.suggest_keys("S:PHOSPHORYLATION")[0] == NOVEL_KEY
    assert catalog.suggest_keys(NOVEL_KEY)[0] == D_NOVEL_KEY
    assert catalog.suggest_keys("S:phosphorilation", limit=1) == [NOVEL_KEY]
    assert catalog.suggest_keys("Z") == []
    assert catalog.suggest_keys("") == []
    assert catalog.suggest_keys(None) == []
    assert catalog.suggest_keys("S:phosphorilation", limit=0) == []


def test_default_catalog_build_validate_append_unchanged():
    catalog = ResidueCatalog.default()
    sequence = ["A", NOVEL_KEY, "K"]
    secondary_structure = ["a", "b", "l"]

    plain = build_peptide(
        sequence,
        secondary_structure=secondary_structure,
        cap=1,
    )
    with_catalog = build_peptide(
        sequence,
        secondary_structure=secondary_structure,
        cap=1,
        catalog=catalog,
    )
    assert structure_signature(with_catalog) == structure_signature(plain)

    plain_pep, plain_seq = seq2pep(sequence, cap=2, ss="a")
    catalog_pep, catalog_seq = seq2pep(
        sequence, cap=2, ss="a", catalog=catalog
    )
    assert catalog_seq == plain_seq
    assert structure_signature(catalog_pep) == structure_signature(plain_pep)

    built = build_peptide(["A", NOVEL_KEY, "K"])
    plain_report = validate_structure(
        built, sequence=["A", NOVEL_KEY, "K"]
    )
    catalog_report = validate_structure(
        built, sequence=["A", NOVEL_KEY, "K"], catalog=catalog
    )
    assert plain_report.ok and catalog_report.ok
    assert catalog_report.issues == plain_report.issues == []

    plain_appended = build_peptide("A")
    catalog_appended = build_peptide("A")
    append_residues(plain_appended, [NOVEL_KEY, "K"])
    append_residues(
        catalog_appended, [NOVEL_KEY, "K"], catalog=catalog
    )
    assert structure_signature(catalog_appended) == structure_signature(
        plain_appended
    )


# ---------------------------------------------------------------------------
# Custom catalog loading and API
# ---------------------------------------------------------------------------


def test_load_custom_file_and_catalog_api(temp_dir):
    path, catalog = make_mixed_catalog(temp_dir)
    assert catalog.product_keys()[-2:] == (
        "custom:DMYRES",
        "custom:MYRES",
    )
    assert len(catalog.product_keys()) == 392
    assert len(catalog.parent_keys()) == 39
    assert len(catalog.method_keys()) == 20

    assert catalog.is_custom_key("custom:MYRES")
    assert catalog.is_custom_key("custom:DMYRES")
    assert not catalog.is_custom_key("MYRES")
    assert not catalog.is_custom_key("A")
    assert catalog.is_library_key("custom:MYRES")
    assert catalog.is_library_key(NOVEL_KEY)
    assert catalog.is_library_key("N:deamidation")
    assert not catalog.is_library_key("A")
    assert not catalog.is_library_key("S:not-a-method")
    assert not catalog.is_alias_key("custom:MYRES")
    assert catalog.is_alias_key("N:deamidation")
    assert catalog.is_standard_key("a")
    assert catalog.is_standard_key("ACE")

    kind, spec = catalog.resolve_key("custom:MYRES")
    assert kind == "spec"
    assert isinstance(spec, ResidueSpec)
    assert spec.key == "custom:MYRES"
    assert spec.pdb_name == "MYR"
    assert spec.parent == "A"
    assert spec.chirality == "L"
    assert spec.method == "acylation"
    assert spec.site == "CB"
    assert spec.equivalent_to is None
    assert [atom.name for atom in spec.atoms] == ["CB", "C1"]
    assert spec.provenance == {"mode": "user", "notes": "test custom residue"}
    assert catalog.get_residue_spec("custom:MYRES") is spec

    d_kind, d_spec = catalog.resolve_key("custom:DMYRES")
    assert d_kind == "spec"
    assert d_spec.parent == "a"
    assert d_spec.chirality == "D"
    assert d_spec.method == "custom"
    assert d_spec.site == ""

    geo = catalog.geometry_for_key("custom:MYRES")
    assert isinstance(geo, SpecGeo)
    assert geo.spec is spec
    assert geo.residue_name == "custom:MYRES"
    parent_geo = Geometry.geometry("A")
    assert geo.phi == parent_geo.phi
    assert geo.psi_im1 == parent_geo.psi_im1
    assert isinstance(catalog.geometry_for_key("custom:DMYRES"), SpecGeo)
    assert not isinstance(catalog.geometry_for_key("A"), SpecGeo)
    assert not isinstance(
        catalog.geometry_for_key("N:deamidation"), SpecGeo
    )
    assert isinstance(
        catalog.geometry_for_key(NOVEL_KEY), SpecGeo
    )

    assert catalog.spec_for_pdb_name("MYR") is spec
    assert catalog.spec_for_pdb_name(" MYR ") is spec
    assert catalog.spec_for_pdb_name("DMR") is d_spec
    assert catalog.spec_for_pdb_name("ALA") is None
    assert catalog.spec_for_pdb_name("ACE") is None
    assert catalog.spec_for_pdb_name("SER") is None
    assert catalog.spec_for_pdb_name("ZZZ") is None
    assert catalog.spec_for_pdb_name(None) is None
    builtin_pdb = residue_library.pdb_name_for_key(NOVEL_KEY)
    assert (
        catalog.spec_for_pdb_name(builtin_pdb)
        is residue_library.spec_for_pdb_name(builtin_pdb)
    )

    assert catalog.expected_sidechain_atom_names("custom:MYRES") == (
        "CB",
        "C1",
    )
    assert catalog.expected_atom_names("custom:MYRES") == (
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "C1",
    )
    assert catalog.expected_sidechain_atom_names("A") == ()
    assert catalog.expected_atom_names("A") == ("N", "CA", "C", "O")
    assert catalog.expected_atom_names("N:deamidation") == (
        "N",
        "CA",
        "C",
        "O",
    )
    assert catalog.expected_atom_names("custom:DMYRES") == (
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "C1",
    )

    assert catalog.equivalent_standard_key("custom:MYRES") is None
    assert catalog.equivalent_standard_key(NOVEL_KEY) is None
    assert catalog.equivalent_standard_key("N:deamidation") == "D"
    assert catalog.equivalent_standard_key("a") == "a"
    assert catalog.equivalent_standard_key("ACE") == "ACE"

    assert catalog.chirality_for_key("custom:MYRES") == "L"
    assert catalog.chirality_for_key("custom:DMYRES") == "D"
    assert catalog.chirality_for_key("ACE") is None
    assert catalog.chirality_for_key("a") == "D"
    assert catalog.chirality_for_key("N:deamidation") == "L"
    assert catalog.chirality_for_key("n:deamidation") == "D"

    assert catalog.pdb_name_for_key("custom:MYRES") == "MYR"
    assert catalog.pdb_name_for_key("custom:DMYRES") == "DMR"
    assert catalog.pdb_name_for_key("A") == "ALA"
    assert catalog.pdb_name_for_key("ACE") == "ACE"
    assert catalog.pdb_name_for_key("N:deamidation") == "ASP"
    assert catalog.pdb_name_for_key(NOVEL_KEY) == builtin_pdb
    with pytest.raises(ValueError, match="Did you mean"):
        catalog.pdb_name_for_key("custom:MYRSE")

    metadata = catalog.list_modified_residues()
    assert len(metadata) == 392
    assert metadata[:390] == residue_library.list_modified_residues()
    custom_entries = metadata[390:]
    assert [entry["key"] for entry in custom_entries] == [
        "custom:DMYRES",
        "custom:MYRES",
    ]
    assert all(entry["source"] == "custom" for entry in custom_entries)
    required_fields = {
        "key",
        "parent",
        "method",
        "chirality",
        "site",
        "pdb_name",
        "equivalent_to",
        "provenance",
        "source",
    }
    assert all(required_fields <= set(entry) for entry in custom_entries)
    myres_meta = custom_entries[1]
    assert myres_meta["pdb_name"] == "MYR"
    assert myres_meta["parent"] == "A"
    assert myres_meta["method"] == "acylation"
    assert myres_meta["site"] == "CB"
    assert myres_meta["equivalent_to"] is None
    assert myres_meta["provenance"] == {
        "mode": "user",
        "notes": "test custom residue",
    }

    info = catalog.catalog_info()
    assert info["custom_count"] == 2
    assert info["custom_keys"] == ["custom:DMYRES", "custom:MYRES"]
    assert info["custom_files"] == [str(path)]
    assert info["sources"]["custom_files"] == [str(path)]
    assert info["builtin_counts"]["products"] == 390
    assert json.loads(json.dumps(info)) == info

    assert catalog.suggest_keys("custom:MYRSE")[0] == "custom:MYRES"
    assert catalog.suggest_keys("MYRSE")[0] == "custom:MYRES"
    assert catalog.suggest_keys("MYRES")[0] == "custom:MYRES"
    assert catalog.suggest_keys("DMYRES")[0] == "custom:DMYRES"
    with pytest.raises(ValueError, match="custom:MYRES"):
        catalog.resolve_key("custom:MYRSE")
    with pytest.raises(ValueError, match="custom:MYRES"):
        catalog.resolve_key("MYRES")

    loaded = load_custom_residues([path])
    assert loaded.catalog_info()["custom_keys"] == [
        "custom:DMYRES",
        "custom:MYRES",
    ]

    default = ResidueCatalog.default()
    assert default.product_keys() == residue_library.product_keys()
    assert not default.is_custom_key("custom:MYRES")
    assert default.spec_for_pdb_name("MYR") is None
    with pytest.raises(ValueError):
        default.get_residue_spec("custom:MYRES")
    with pytest.raises(ValueError):
        default.resolve_key("custom:MYRES")


def test_custom_build_validate_append_injection(temp_dir, capsys):
    _, catalog = make_mixed_catalog(temp_dir)

    mixed = build_peptide(
        ["A", "custom:MYRES", "K"], catalog=catalog
    )
    assert resnames(mixed) == ["ALA", "MYR", "LYS"]
    custom_residue = list(mixed[0]["A"])[1]
    assert atom_names(custom_residue) == ["N", "CA", "C", "O", "CB", "C1"]
    report = validate_structure(
        mixed,
        sequence=["A", "custom:MYRES", "K"],
        catalog=catalog,
    )
    assert report.ok
    assert report.issues == []

    d_built = build_peptide(["custom:DMYRES"], catalog=catalog)
    assert resnames(d_built) == ["DMR"]
    d_report = validate_structure(
        d_built, sequence=["custom:DMYRES"], catalog=catalog
    )
    assert d_report.ok
    assert d_report.issues == []

    capped = build_peptide(
        ["A", "custom:MYRES"],
        secondary_structure=["a", "b"],
        cap=1,
        catalog=catalog,
    )
    assert resnames(capped) == ["ACE", "ALA", "MYR", "NME"]
    capped_report = validate_structure(
        capped, sequence=["A", "custom:MYRES"], catalog=catalog
    )
    assert capped_report.ok

    with pytest.raises(ValueError, match="does not support rotamers"):
        build_peptide(
            ["custom:MYRES"], rotamers={0: (60.0,)}, catalog=catalog
        )
    with pytest.raises(ValueError, match="index 1") as excinfo:
        build_peptide(["A", "custom:MYRSE"], catalog=catalog)
    assert "custom:MYRES" in str(excinfo.value)
    with pytest.raises(ValueError, match="index 1"):
        build_peptide(["A", "custom:MYRES"])

    pep, capped_sequence = seq2pep(
        ["A", "custom:MYRES"], cap=0, ss="l", catalog=catalog
    )
    assert resnames(pep) == ["ALA", "MYR"]
    assert capped_sequence == ["A", "custom:MYRES"]
    with pytest.raises(ValueError, match="index 1"):
        seq2pep(["A", "custom:MYRES"])

    # Validation mismatches and custom side-chain atom checks.
    mismatch_structure = build_peptide("A")
    mismatch = validate_structure(
        mismatch_structure, sequence=["custom:MYRES"], catalog=catalog
    )
    assert not mismatch.ok
    assert any(
        issue.code == "sequence_mismatch" and "'custom:MYRES'" in issue.message
        for issue in mismatch.errors
    )
    reverse_mismatch = validate_structure(
        d_built, sequence=["A"], catalog=catalog
    )
    assert not reverse_mismatch.ok
    assert any(
        issue.code == "sequence_mismatch"
        for issue in reverse_mismatch.errors
    )

    broken = build_peptide(["custom:MYRES"], catalog=catalog)
    list(broken[0]["A"])[0].detach_child("C1")
    broken_report = validate_structure(
        broken, sequence=["custom:MYRES"], catalog=catalog
    )
    assert not broken_report.ok
    assert any(
        issue.code == "missing_atom" and "C1" in issue.message
        for issue in broken_report.errors
    )
    with pytest.raises(PeptideValidationError, match="missing_atom"):
        validate_structure(
            broken,
            sequence=["custom:MYRES"],
            catalog=catalog,
            strict=True,
        )

    # Without a catalog, a structure built with a catalog is still recognized
    # through its attached spec marker, but custom keys are not resolvable.
    marker_report = validate_structure(
        build_peptide(["custom:MYRES"], catalog=catalog)
    )
    assert marker_report.ok
    with pytest.raises(ValueError, match="custom:MYRES"):
        validate_structure(
            build_peptide(["custom:MYRES"], catalog=catalog),
            sequence=["custom:MYRES"],
        )

    # Append single custom residue and a mixed sequence.
    appended = build_peptide("A")
    returned = append_residue(appended, "custom:MYRES", catalog=catalog)
    assert returned is appended
    assert resnames(appended) == ["ALA", "MYR"]
    assert "OXT" in list(appended[0]["A"])[-1]
    assert atom_names(list(appended[0]["A"])[-1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "C1",
        "OXT",
    ]
    append_report = validate_structure(
        appended, sequence=["A", "custom:MYRES"], catalog=catalog
    )
    assert append_report.ok
    assert append_report.issues == []

    multi = build_peptide("K")
    append_residues(
        multi,
        ["A", "custom:MYRES", "custom:DMYRES"],
        catalog=catalog,
    )
    assert resnames(multi) == ["LYS", "ALA", "MYR", "DMR"]
    multi_report = validate_structure(
        multi,
        sequence=["K", "A", "custom:MYRES", "custom:DMYRES"],
        catalog=catalog,
    )
    assert multi_report.ok

    with pytest.raises(ValueError):
        append_residue(build_peptide("A"), "custom:MYRES")
    with pytest.raises(ValueError):
        append_residues(build_peptide("A"), ["custom:MYRES"])

    custom_only = build_peptide(["custom:MYRES"], catalog=catalog)
    with pytest.raises(ValueError, match="standard amino acids"):
        append_residue(custom_only, "A", catalog=catalog)

    # Warnings recognize custom D residues and proline parents.
    build_peptide(
        ["custom:DMYRES"], secondary_structure="a", catalog=catalog
    )
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "D-rich peptides" in captured.err
    proline_payload = custom_document(
        {
            "PROX": residue_entry(
                pdb_name="PRX",
                parent="P",
                chirality="L",
                atoms=[],
            )
        }
    )
    proline_catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, proline_payload, name="proline.json")]
    )
    build_peptide(
        ["custom:PROX"],
        secondary_structure="a",
        catalog=proline_catalog,
    )
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Proline" in captured.err


# ---------------------------------------------------------------------------
# Synonyms, multiple files and defaults
# ---------------------------------------------------------------------------


def test_products_synonym_multiple_files_and_defaults(temp_dir):
    alpha_entry = residue_entry(pdb_name="ALP", parent="A")
    alpha_entry["key"] = "custom:ALPHA"
    alpha_entry["equivalent_to"] = None
    alpha_payload = custom_document(
        {"custom:ALPHA": alpha_entry}, section="products"
    )
    alpha_path = write_custom(temp_dir, alpha_payload, name="alpha.json")

    beta_payload = custom_document(
        {
            "BETA": {
                "pdb_name": "BET",
                "parent": "A",
                "chirality": "L",
                "atoms": [],
            }
        },
        section="residues",
    )
    beta_path = write_custom(temp_dir, beta_payload, name="beta.json")

    catalog = ResidueCatalog.from_files([alpha_path, beta_path])
    assert catalog.catalog_info()["custom_keys"] == [
        "custom:ALPHA",
        "custom:BETA",
    ]
    assert catalog.catalog_info()["custom_files"] == [
        str(alpha_path),
        str(beta_path),
    ]
    assert catalog.product_keys()[-2:] == (
        "custom:ALPHA",
        "custom:BETA",
    )

    alpha = catalog.get_residue_spec("custom:ALPHA")
    assert alpha.key == "custom:ALPHA"
    assert alpha.equivalent_to is None
    beta = catalog.get_residue_spec("custom:BETA")
    assert beta.method == "custom"
    assert beta.site == ""
    assert beta.atoms == ()
    assert beta.provenance == {
        "mode": "user",
        "notes": "custom residue from {}".format(beta_path.name),
    }
    assert catalog.expected_atom_names("custom:BETA") == (
        "N",
        "CA",
        "C",
        "O",
    )
    assert catalog.expected_sidechain_atom_names("custom:BETA") == ()

    built = build_peptide(["custom:BETA"], catalog=catalog)
    assert resnames(built) == ["BET"]
    assert atom_names(list(built[0]["A"])[0]) == [
        "N",
        "CA",
        "C",
        "O",
        "OXT",
    ]
    report = validate_structure(
        built, sequence=["custom:BETA"], catalog=catalog
    )
    assert report.ok
    assert report.issues == []

    # Loading order of files is preserved for provenance, and custom keys are
    # always sorted by full key.
    reverse = ResidueCatalog.from_files([beta_path, alpha_path])
    assert reverse.catalog_info()["custom_keys"] == [
        "custom:ALPHA",
        "custom:BETA",
    ]
    assert reverse.catalog_info()["custom_files"] == [
        str(beta_path),
        str(alpha_path),
    ]

    assert ResidueCatalog.from_files([]) is ResidueCatalog.default()
    assert ResidueCatalog.from_files(()) is ResidueCatalog.default()
    single = ResidueCatalog.from_files(beta_path)
    assert single.catalog_info()["custom_keys"] == ["custom:BETA"]
    assert single.catalog_info()["custom_files"] == [str(beta_path)]


def test_custom_geometry_boundaries_and_element_normalization(temp_dir):
    payload = custom_document(
        {
            "BOUNDS": residue_entry(
                pdb_name="BND",
                atoms=[
                    {
                        "name": "C1",
                        "element": "cl",
                        "refs": ["N", "CA", "C"],
                        "length": 0.5,
                        "angle": 30.0,
                        "dihedral": -360.0,
                    },
                    {
                        "name": "X9",
                        "element": "br",
                        "refs": ["N", "CA", "C1"],
                        "length": 3.5,
                        "angle": 180.0,
                        "dihedral": 360.0,
                    },
                ],
            )
        }
    )
    path = write_custom(temp_dir, payload)
    catalog = ResidueCatalog.from_files([path])
    spec = catalog.get_residue_spec("custom:BOUNDS")
    assert spec.atoms[0].element == "CL"
    assert spec.atoms[0].length == 0.5
    assert spec.atoms[0].angle == 30.0
    assert spec.atoms[0].dihedral == -360.0
    assert spec.atoms[1].element == "BR"
    assert spec.atoms[1].length == 3.5
    assert spec.atoms[1].angle == 180.0
    assert spec.atoms[1].dihedral == 360.0


def test_delta_mode_parent_sidechain_extension_and_multiple_files(temp_dir):
    delta_payload = custom_document(
        {
            "MYLYS": residue_entry(
                pdb_name="DLK",
                parent="K",
                chirality="L",
                atoms=[delta_atom()],
            )
        }
    )
    delta_path = write_custom(temp_dir, delta_payload, name="delta.json")
    other_payload = custom_document(
        {
            "OTHER": residue_entry(
                pdb_name="OTH",
                parent="A",
                chirality="L",
                atoms=[],
            )
        }
    )
    other_path = write_custom(temp_dir, other_payload, name="other.json")

    catalog = ResidueCatalog.from_files([delta_path, other_path])
    assert catalog.catalog_info()["custom_keys"] == [
        "custom:MYLYS",
        "custom:OTHER",
    ]
    assert catalog.catalog_info()["custom_files"] == [
        str(delta_path),
        str(other_path),
    ]

    spec = catalog.get_residue_spec("custom:MYLYS")
    assert [atom.name for atom in spec.atoms] == [
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    ]
    assert spec.atoms[-1].refs == ("CD", "CE", "NZ")
    assert catalog.expected_sidechain_atom_names("custom:MYLYS") == (
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    )
    assert catalog.expected_atom_names("custom:MYLYS") == (
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    )

    built = build_peptide(["custom:MYLYS"], catalog=catalog)
    assert resnames(built) == ["DLK"]
    assert atom_names(list(built[0]["A"])[0]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
        "OXT",
    ]
    report = validate_structure(
        built, sequence=["custom:MYLYS"], catalog=catalog
    )
    assert report.ok
    assert report.issues == []

    mixed = build_peptide(["A", "custom:MYLYS", "K"], catalog=catalog)
    mixed_report = validate_structure(
        mixed,
        sequence=["A", "custom:MYLYS", "K"],
        catalog=catalog,
    )
    assert mixed_report.ok
    assert mixed_report.issues == []

    appended = build_peptide("A")
    append_residue(appended, "custom:MYLYS", catalog=catalog)
    assert resnames(appended) == ["ALA", "DLK"]
    assert atom_names(list(appended[0]["A"])[-1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
        "OXT",
    ]
    append_report = validate_structure(
        appended, sequence=["A", "custom:MYLYS"], catalog=catalog
    )
    assert append_report.ok
    assert append_report.issues == []

    multi = build_peptide("A")
    append_residues(
        multi, ["custom:MYLYS", "custom:OTHER"], catalog=catalog
    )
    assert resnames(multi) == ["ALA", "DLK", "OTH"]

    single = ResidueCatalog.from_files([delta_path])
    assert single.catalog_info()["custom_keys"] == ["custom:MYLYS"]
    assert resnames(build_peptide(["custom:MYLYS"], catalog=single)) == [
        "DLK"
    ]


def test_full_tree_mode_is_unchanged(temp_dir):
    parent_atoms = copy.deepcopy(
        residue_library.PARENT_RESIDUES["K"]["sidechain_atoms"]
    )
    full_payload = custom_document(
        {
            "FULLK": residue_entry(
                pdb_name="FUL",
                parent="K",
                chirality="L",
                atoms=parent_atoms + [delta_atom()],
            )
        }
    )
    delta_payload = custom_document(
        {
            "DELTAK": residue_entry(
                pdb_name="DLK",
                parent="K",
                chirality="L",
                atoms=[delta_atom()],
            )
        }
    )
    full_path = write_custom(temp_dir, full_payload, name="full_k.json")
    delta_path = write_custom(temp_dir, delta_payload, name="delta_k.json")
    full_catalog = ResidueCatalog.from_files([full_path])
    delta_catalog = ResidueCatalog.from_files([delta_path])

    full_spec = full_catalog.get_residue_spec("custom:FULLK")
    delta_spec = delta_catalog.get_residue_spec("custom:DELTAK")
    assert [atom.name for atom in full_spec.atoms] == [
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    ]
    assert full_spec.atoms == delta_spec.atoms
    full_built = build_peptide(
        ["custom:FULLK"], catalog=full_catalog
    )
    assert atom_names(list(full_built[0]["A"])[0]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
        "OXT",
    ]
    full_report = validate_structure(
        full_built, sequence=["custom:FULLK"], catalog=full_catalog
    )
    assert full_report.ok
    assert full_report.issues == []

    # A self-contained list redeclaring parent A's CB is complete mode: it is
    # neither rejected as a delta collision nor prepended with another CB.
    a_payload = custom_document(
        {"MYRES": residue_entry(pdb_name="MYR", parent="A")}
    )
    a_catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, a_payload, name="full_a.json")]
    )
    a_spec = a_catalog.get_residue_spec("custom:MYRES")
    assert [atom.name for atom in a_spec.atoms] == ["CB", "C1"]


def test_delta_mode_error_cases_and_parent_g(temp_dir):
    collision_payload = custom_document(
        {
            "MYLYS": residue_entry(
                pdb_name="DLK",
                parent="K",
                chirality="L",
                atoms=[delta_atom(name="CB", refs=("CD", "CE", "NZ"))],
            )
        }
    )
    expect_invalid(
        temp_dir,
        collision_payload,
        "duplicate atom name",
        "collides with parent",
        "side-chain",
        "atom index 0",
        "CB",
        "complete atom list",
        "do not redeclare",
    )

    g_payload = custom_document(
        {
            "GMY": residue_entry(
                pdb_name="GMY",
                parent="g",
                chirality="D",
                atoms=[delta_atom(refs=("CD", "CE", "NZ"))],
            )
        }
    )
    expect_invalid(
        temp_dir,
        g_payload,
        "not self-contained",
        "parent 'g'",
        "unavailable",
        "delta mode",
        "complete atom list",
        "required",
    )

    g_complete_payload = custom_document(
        {
            "GMY": residue_entry(
                pdb_name="GMY",
                parent="g",
                chirality="D",
                atoms=[
                    {
                        "name": "C1",
                        "element": "C",
                        "refs": ["N", "CA", "C"],
                        "length": 1.5,
                        "angle": 110.0,
                        "dihedral": 180.0,
                    }
                ],
            )
        }
    )
    g_catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, g_complete_payload, name="g_full.json")]
    )
    assert g_catalog.get_residue_spec("custom:GMY").parent == "g"
    assert [
        atom.name
        for atom in g_catalog.get_residue_spec("custom:GMY").atoms
    ] == ["C1"]

    unplaced_payload = custom_document(
        {
            "MYLYS": residue_entry(
                pdb_name="DLK",
                parent="K",
                chirality="L",
                atoms=[delta_atom(refs=("CD", "CE", "ZZ"))],
            )
        }
    )
    expect_invalid(
        temp_dir,
        unplaced_payload,
        "unplaced",
        "ZZ",
        "atom index 0",
        "C1",
        "available at this point",
        "CB",
        "parent 'K' side-chain atoms",
    )


def test_catalog_constructor_and_module_helpers(temp_dir):
    spec = ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="CB",
        atoms=(
            AtomSpec(
                name="CB",
                element="C",
                refs=("N", "C", "CA"),
                length=1.52,
                angle=109.5,
                dihedral=122.5,
            ),
        ),
        provenance={"mode": "user", "notes": "inline"},
    )
    catalog = ResidueCatalog(custom_specs={"MYRES": spec})
    assert catalog.is_custom_key("custom:MYRES")
    assert catalog.product_keys()[-1] == "custom:MYRES"
    assert catalog.catalog_info()["custom_keys"] == ["custom:MYRES"]
    assert catalog.catalog_info()["custom_files"] == []
    with pytest.raises(ValueError, match="from_files"):
        ResidueCatalog(
            custom_specs={"MYRES": spec},
            custom_paths=[Path("relative/custom.json")],
        )
    with pytest.raises(ValueError, match="from_files"):
        ResidueCatalog(custom_paths=["relative/custom.json"])
    built = build_peptide(["custom:MYRES"], catalog=catalog)
    assert resnames(built) == ["MYR"]
    assert atom_names(list(built[0]["A"])[0]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "OXT",
    ]
    bare_spec = replace(spec, key="MYRES")
    bare_catalog = ResidueCatalog(custom_specs={"MYRES": bare_spec})
    assert bare_catalog.get_residue_spec("custom:MYRES").key == "custom:MYRES"

    with pytest.raises(ValueError, match="ResidueSpec"):
        ResidueCatalog(custom_specs={"custom:X1": object()})
    with pytest.raises(ValueError, match="does not match mapping key"):
        ResidueCatalog(custom_specs={"custom:OTHER": spec})
    with pytest.raises(ValueError, match="Invalid custom_specs key"):
        ResidueCatalog(custom_specs={"bad id": spec})
    with pytest.raises(ValueError, match="standard residue or cap"):
        ResidueCatalog(
            custom_specs={"custom:MYRES": replace(spec, pdb_name="ALA")}
        )
    builtin_pdb = residue_library.pdb_name_for_key(NOVEL_KEY)
    with pytest.raises(ValueError, match="built-in library product"):
        ResidueCatalog(
            custom_specs={
                "custom:MYRES": replace(spec, pdb_name=builtin_pdb)
            }
        )
    other = replace(spec, key="custom:OTHER", pdb_name="MYR")
    with pytest.raises(ValueError, match="share pdb_name"):
        ResidueCatalog(
            custom_specs={"custom:MYRES": spec, "custom:OTHER": other}
        )
    with pytest.raises(ValueError, match="invalid pdb_name"):
        ResidueCatalog(
            custom_specs={"custom:MYRES": replace(spec, pdb_name="myr")}
        )
    oxt_spec = replace(
        spec,
        atoms=(
            AtomSpec(
                name="OXT",
                element="O",
                refs=("N", "CA", "C"),
                length=1.23,
                angle=120.0,
                dihedral=180.0,
            ),
        ),
    )
    with pytest.raises(ValueError, match="OXT"):
        ResidueCatalog(custom_specs={"custom:MYRES": oxt_spec})


# ---------------------------------------------------------------------------
# Invalid files
# ---------------------------------------------------------------------------


def test_invalid_file_structure_and_json(temp_dir):
    missing = temp_dir / "does_not_exist.json"
    with pytest.raises(FileNotFoundError) as excinfo:
        ResidueCatalog.from_files([missing])
    assert str(missing) in str(excinfo.value)

    expect_raw_invalid(temp_dir, "{not valid json", "malformed JSON")
    expect_raw_invalid(
        temp_dir,
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "pdb_name": "MYX", "parent": "A", '
        '"chirality": "L", "atoms": []}}}',
        "duplicate JSON key",
        "pdb_name",
    )
    bad_utf8 = temp_dir / "bad_utf8.json"
    bad_utf8.write_bytes(b"\xff\xfe")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([bad_utf8])
    assert str(bad_utf8) in str(excinfo.value)
    assert "UTF-8" in str(excinfo.value)

    expect_invalid(temp_dir, [], "top-level JSON value must be an object")
    expect_invalid(
        temp_dir,
        {**custom_document(), "extra": 1},
        "unknown top-level",
        "extra",
    )
    both = custom_document()
    both["products"] = {}
    expect_invalid(temp_dir, both, "only one")
    missing_section = {"schema_version": 1}
    expect_invalid(temp_dir, missing_section, "missing residue mapping")
    expect_invalid(
        temp_dir,
        {"residues": {}},
        "schema_version",
    )
    for version in (2, "1", True, None):
        expect_invalid(
            temp_dir,
            {"schema_version": version, "residues": {}},
            "schema_version",
        )
    expect_invalid(
        temp_dir,
        {"schema_version": 1, "residues": []},
        "JSON object mapping",
    )
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": []}),
        "entry must be a JSON object",
    )
    expect_invalid(
        temp_dir,
        custom_document(
            {
                "MYRES": residue_entry(pdb_name="MYR"),
                "custom:MYRES": residue_entry(pdb_name="MYX"),
            }
        ),
        "duplicate custom residue ID",
        "custom:MYRES",
    )
    for bad_id in ("bad id", "bad:id", "bad,id", "", "custom:"):
        expect_invalid(
            temp_dir,
            custom_document({bad_id: residue_entry()}),
            "invalid custom residue ID",
        )


def test_invalid_custom_entry_fields(temp_dir):
    expect_invalid(
        temp_dir,
        custom_document(
            {"MYRES": residue_entry(pdb_name="MYR", typo=1)}
        ),
        "unknown field",
        "typo",
        "allowed",
    )
    for field_name in ("pdb_name", "parent", "chirality", "atoms"):
        payload = custom_document()
        payload["residues"]["MYRES"].pop(field_name)
        expect_invalid(
            temp_dir,
            payload,
            "missing required field",
            field_name,
        )
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(equivalent_to="S")}),
        "equivalent_to",
        "aliases",
    )
    expect_invalid(
        temp_dir,
        custom_document(
            {"MYRES": residue_entry(pdb_name="MYR", key="OTHER")}
        ),
        "field 'key'",
        "does not match",
    )
    valid_keyed = custom_document(
        {
            "MYRES": residue_entry(pdb_name="MYR", key="custom:MYRES"),
            "OTHER": residue_entry(
                pdb_name="OTH", parent="A", chirality="L", key="OTHER"
            ),
        }
    )
    catalog = ResidueCatalog.from_files(
        [write_custom(temp_dir, valid_keyed, name="keyed.json")]
    )
    assert catalog.catalog_info()["custom_keys"] == [
        "custom:MYRES",
        "custom:OTHER",
    ]

    for bad_pdb in ("myr", "MY", "MYRR", "M-R", "", 123):
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(pdb_name=bad_pdb)}),
            "pdb_name",
        )
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(pdb_name="ALA")}),
        "pdb_name",
        "ALA",
        "standard residue",
        "collides",
    )
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(pdb_name="ACE")}),
        "pdb_name",
        "ACE",
        "cap",
    )
    builtin_pdb = residue_library.pdb_name_for_key(NOVEL_KEY)
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(pdb_name=builtin_pdb)}),
        "pdb_name",
        builtin_pdb,
        "built-in library product",
        NOVEL_KEY,
    )
    expect_invalid(
        temp_dir,
        custom_document(
            {
                "MYRES": residue_entry(pdb_name="MYR"),
                "OTHER": residue_entry(pdb_name="MYR"),
            }
        ),
        "collides with custom residue",
        "custom:OTHER",
        "custom:MYRES",
    )

    for bad_parent in ("ACE", "NME", "X", "AA", "1", "", None):
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(parent=bad_parent)}),
            "parent",
        )
    expect_invalid(
        temp_dir,
        custom_document(
            {"MYRES": residue_entry(parent="a", chirality="L")}
        ),
        "chirality",
        "does not match parent",
    )
    expect_invalid(
        temp_dir,
        custom_document(
            {"MYRES": residue_entry(parent="A", chirality="D")}
        ),
        "chirality",
        "does not match parent",
    )
    for bad_chirality in ("X", "l", "d", 1, None):
        expect_invalid(
            temp_dir,
            custom_document(
                {"MYRES": residue_entry(chirality=bad_chirality)}
            ),
            "chirality",
        )
    for bad_method in ("", 1, None):
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(method=bad_method)}),
            "method",
        )
    for bad_site in (1, None, []):
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(site=bad_site)}),
            "site",
        )
    for bad_provenance in ("text", [], None, 1):
        expect_invalid(
            temp_dir,
            custom_document(
                {"MYRES": residue_entry(provenance=bad_provenance)}
            ),
            "provenance",
        )
    for bad_atoms in ({}, "atoms", None):
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=bad_atoms)}),
            "atoms must be a JSON list",
        )


def test_invalid_custom_atoms(temp_dir):
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(atoms=["not-an-object"])}),
        "atom entry must be a JSON object",
        "atom index 0",
    )
    atom_unknown = residue_entry()["atoms"]
    atom_unknown[0]["charge"] = 1
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(atoms=atom_unknown)}),
        "unknown field",
        "charge",
        "allowed",
        "atom index 0",
    )
    for field_name in (
        "name",
        "element",
        "refs",
        "length",
        "angle",
        "dihedral",
    ):
        atoms = residue_entry()["atoms"]
        atoms[0].pop(field_name)
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=atoms)}),
            "missing required field",
            field_name,
            "atom index 0",
        )

    for bad_name in ("cb", "1C", "ABCDE", "", "C-1", 1):
        atoms = residue_entry()["atoms"]
        atoms[0]["name"] = bad_name
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=atoms)}),
            "atom name",
            "atom index 0",
        )
    for reserved in ("N", "CA", "C", "O"):
        atoms = residue_entry()["atoms"]
        atoms[0]["name"] = reserved
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=atoms)}),
            "reserved backbone",
            reserved,
        )
    atoms = residue_entry()["atoms"]
    atoms[0]["name"] = "OXT"
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(atoms=atoms)}),
        "OXT",
        "reserved",
        "terminal carbonyl oxygen",
        "atom index 0",
    )
    atoms = residue_entry()["atoms"]
    atoms[1]["name"] = "CB"
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(atoms=atoms)}),
        "duplicate atom name",
        "CB",
        "atom index 1",
    )

    for bad_element in ("C1", "", "Carbon", 6, None):
        atoms = residue_entry()["atoms"]
        atoms[0]["element"] = bad_element
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=atoms)}),
            "element",
        )
    for bad_refs in ("N,CA,C", ["N", "CA"], ["N", "CA", 1], None):
        atoms = residue_entry()["atoms"]
        atoms[0]["refs"] = bad_refs
        expect_invalid(
            temp_dir,
            custom_document({"MYRES": residue_entry(atoms=atoms)}),
            "refs",
        )
    atoms = residue_entry()["atoms"]
    atoms[0]["refs"] = ["N", "CA", "CA"]
    expect_invalid(
        temp_dir,
        custom_document({"MYRES": residue_entry(atoms=atoms)}),
        "refs",
        "distinct",
    )
    unplaced_atoms = [delta_atom(name="C9", refs=("N", "CA", "ZZ"))]
    expect_invalid(
        temp_dir,
        custom_document(
            {"MYRES": residue_entry(atoms=unplaced_atoms)}
        ),
        "unplaced",
        "ZZ",
        "atom index 0",
        "C9",
    )
    future_payload = custom_document(
        {
            "MYRES": residue_entry(
                atoms=[
                    {
                        "name": "C1",
                        "element": "C",
                        "refs": ["N", "CA", "C2"],
                        "length": 1.5,
                        "angle": 110.0,
                        "dihedral": 180.0,
                    },
                    {
                        "name": "C2",
                        "element": "C",
                        "refs": ["N", "CA", "C1"],
                        "length": 1.5,
                        "angle": 110.0,
                        "dihedral": 180.0,
                    },
                ]
            )
        }
    )
    expect_invalid(
        temp_dir,
        future_payload,
        "unplaced",
        "C2",
        "atom index 0",
        "C1",
    )

    def invalid_geometry(field_name, value):
        atoms = residue_entry()["atoms"]
        atoms[0][field_name] = value
        return custom_document({"MYRES": residue_entry(atoms=atoms)})

    for value in (True, "1.5", None):
        expect_invalid(
            temp_dir,
            invalid_geometry("length", value),
            "length",
            "finite number",
        )
    for field_name, values in (
        ("length", (0.4, 3.6)),
        ("angle", (29.9, 180.1)),
        ("dihedral", (-360.1, 360.1)),
    ):
        for value in values:
            expect_invalid(
                temp_dir,
                invalid_geometry(field_name, value),
                field_name,
                "outside the allowed range",
            )
    expect_raw_invalid(
        temp_dir,
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "parent": "A", "chirality": "L", '
        '"atoms": [{"name": "C1", "element": "C", '
        '"refs": ["N", "CA", "C"], "length": NaN, "angle": 110.0, '
        '"dihedral": 180.0}]}}}',
        "non-finite",
        "NaN",
    )
    expect_raw_invalid(
        temp_dir,
        '{"schema_version": 1, "residues": {"MYRES": '
        '{"pdb_name": "MYR", "parent": "A", "chirality": "L", '
        '"atoms": [{"name": "C1", "element": "C", '
        '"refs": ["N", "CA", "C"], "length": 1e999, "angle": 110.0, '
        '"dihedral": 180.0}]}}}',
        "must be finite",
        "length",
        "atom index 0",
        "C1",
    )


def test_cross_file_duplicate_and_collision_errors(temp_dir):
    first_payload = custom_document(
        {"MYRES": residue_entry(pdb_name="MYR")}
    )
    first = write_custom(temp_dir, first_payload, name="first.json")

    duplicate_id = write_custom(
        temp_dir,
        custom_document(
            {"custom:MYRES": residue_entry(pdb_name="MYX")}
        ),
        name="duplicate_id.json",
    )
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([first, duplicate_id])
    message = str(excinfo.value)
    assert str(duplicate_id) in message
    assert "duplicate custom residue ID" in message
    assert "custom:MYRES" in message
    assert str(first) in message

    duplicate_pdb = write_custom(
        temp_dir,
        custom_document({"OTHER": residue_entry(pdb_name="MYR")}),
        name="duplicate_pdb.json",
    )
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([first, duplicate_pdb])
    message = str(excinfo.value)
    assert str(duplicate_pdb) in message
    assert "pdb_name 'MYR'" in message
    assert "collides with custom residue 'custom:MYRES'" in message
    assert str(first) in message
