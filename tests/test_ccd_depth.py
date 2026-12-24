"""Tests for CCD cache auto-recognition, metadata and generic rotamers.

All tests run offline against the real wwPDB CCD fixtures under
``tests/ccd_fixtures``. Temporary cache directories and mutated test CIFs are
created inside a temporary directory under ``tests/`` and cleaned up
automatically.
"""

import copy
import json
import math
import re
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.vectors import calc_angle, calc_dihedral

from PeptideConstructor import (
    Geometry,
    ResidueCatalog,
    append_residues,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.residue_spec import (
    ResidueSpec,
    SpecGeo,
    atom_spec_from_dict,
    residue_spec_from_dict,
)
from PeptideConstructor.rotamers import (
    apply_rotamers,
    expected_rotamer_count,
    validate_rotamer_mapping,
)

TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"

INFERRED_DIHEDRALS = {
    "SEP": (
        ("N", "CA", "CB", "OG"),
        ("CA", "CB", "OG", "P"),
        ("CB", "OG", "P", "O1P"),
    ),
    "TPO": (
        ("N", "CA", "CB", "OG1"),
        ("CA", "CB", "OG1", "P"),
        ("CB", "OG1", "P", "O1P"),
    ),
    "HYP": (),
    "MSE": (
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "SE"),
        ("CB", "CG", "SE", "CE"),
    ),
    "MLY": (
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "CE"),
        ("CG", "CD", "CE", "NZ"),
        ("CD", "CE", "NZ", "CH1"),
    ),
    "CSO": (
        ("N", "CA", "CB", "SG"),
        ("CA", "CB", "SG", "OD"),
    ),
    "DAL": (),
}

PARENT_ROTAMER_COUNTS = {
    "SEP": ("S", 1),
    "TPO": ("T", 2),
    "HYP": ("P", 0),
    "MSE": ("M", 3),
    "MLY": ("K", 4),
    "CSO": ("C", 1),
    "DAL": ("A", 0),
}

CCD_ROTAMER_CASES = {
    "SEP": [70.0, -120.0, 45.0],
    "TPO": [70.0, -120.0, 45.0],
    "MSE": [70.0, -120.0, 45.0],
    # chi1=-60 keeps the dimethylamino side chain clear of backbone N;
    # the old chi1=70 folded CH2 onto N at ~1.73 A (a genuine severe clash).
    "MLY": [-60.0, -120.0, 45.0, 60.0, -150.0],
    "CSO": [70.0, -120.0],
}


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=TESTS_DIR) as directory:
        yield Path(directory)


@pytest.fixture
def provider():
    return CCDProvider(cache_dir=FIXTURES, offline=True)


def _rewrite_cif(
    source_id,
    *,
    atom_transform=None,
    bond_transform=None,
    text_transform=None,
):
    text = (FIXTURES / "{}.cif".format(source_id)).read_text(
        encoding="utf-8"
    )
    if text_transform is not None:
        text = text_transform(text)
    output = []
    mode = None
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("loop_"):
            mode = None
            output.append(line)
            continue
        if stripped.startswith("_chem_comp_atom."):
            mode = "atom"
            output.append(line)
            continue
        if stripped.startswith("_chem_comp_bond."):
            mode = "bond"
            output.append(line)
            continue
        if stripped.startswith("#"):
            mode = None
            output.append(line)
            continue
        if stripped.startswith("_"):
            if not (
                stripped.startswith("_chem_comp_atom.")
                or stripped.startswith("_chem_comp_bond.")
            ):
                mode = None
            output.append(line)
            continue
        if mode in ("atom", "bond") and stripped:
            parts = stripped.split()
            if mode == "atom" and atom_transform is not None:
                parts = atom_transform(parts)
            if mode == "bond" and bond_transform is not None:
                parts = bond_transform(parts)
            output.append(" ".join(parts))
            continue
        output.append(line)
    return "\n".join(output) + "\n"


def _write_cache(temp_dir, folder, component_id, text):
    cache_dir = temp_dir / folder
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / "{}.cif".format(component_id)
    path.write_text(text, encoding="utf-8")
    return cache_dir, path


def _mutate_atom_row(atom_name, column_index, value):
    def transform(parts):
        if parts[1] == atom_name:
            parts[column_index] = value
        return parts

    return transform


def _mutate_bond_row(atom_pair, column_index, value):
    pair = set(atom_pair)

    def transform(parts):
        if {parts[1], parts[2]} == pair:
            parts[column_index] = value
        return parts

    return transform


def _chain_residues(structure):
    return list(structure[0]["A"])


def _geometry_for_residue_atom(residue, atom_spec):
    atom = residue[atom_spec.name]
    refs = [residue[ref] for ref in atom_spec.refs]
    length = float(np.linalg.norm(atom.coord - refs[2].coord))
    angle = math.degrees(
        calc_angle(refs[1].get_vector(), refs[2].get_vector(), atom.get_vector())
    )
    return length, angle


def _signed_volume(residue, names=("N", "CA", "C", "CB")):
    a, b, c, d = [np.asarray(residue[name].coord, dtype=float) for name in names]
    return float(np.dot(np.cross(b - a, c - a), d - a))


def _full_tree_atoms(parent):
    return tuple(
        atom_spec_from_dict(copy.deepcopy(atom))
        for atom in residue_library.PARENT_RESIDUES[parent]["sidechain_atoms"]
    )


def _json_safe(value):
    return json.loads(json.dumps(value, allow_nan=False)) == value


# ---------------------------------------------------------------------------
# CCD cache auto-recognition and listing
# ---------------------------------------------------------------------------


def test_provider_list_cached_ids_scans_without_parsing_or_creating(
    temp_dir,
):
    missing_dir = temp_dir / "missing_cache"
    provider = CCDProvider(cache_dir=missing_dir, offline=True)
    assert provider.list_cached_ids() == []
    assert not missing_dir.exists()

    cache_dir = temp_dir / "cache"
    cache_dir.mkdir()
    (cache_dir / "SEP.cif").write_text("not a cif at all\n", encoding="utf-8")
    (cache_dir / "DAL.cif").write_text("", encoding="utf-8")
    (cache_dir / "sep.cif").write_text("", encoding="utf-8")
    (cache_dir / "SEPP.cif").write_text("", encoding="utf-8")
    (cache_dir / "SE-.cif").write_text("", encoding="utf-8")
    (cache_dir / ".SEP.123.tmp").write_text("", encoding="utf-8")
    (cache_dir / ".hidden.cif").write_text("", encoding="utf-8")
    (cache_dir / "TPO.cif").mkdir()
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    assert provider.list_cached_ids() == ["DAL", "SEP"]
    assert provider.resolved_ids == ()

    file_cache = temp_dir / "cache_file"
    file_cache.write_text("not a directory", encoding="utf-8")
    with pytest.raises(ValueError, match="not a directory"):
        CCDProvider(cache_dir=file_cache, offline=True)


def test_spec_for_pdb_name_lazily_loads_cached_without_fetch(
    provider, temp_dir, monkeypatch
):
    catalog = ResidueCatalog(ccd_provider=provider)

    def fail(*args, **kwargs):
        raise AssertionError("spec_for_pdb_name must not fetch or resolve")

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(provider, "resolve_spec", fail)
        patch.setattr(provider, "_fetch_bytes", fail)
        for query in ("ZZZ", "ALA", "GLY", "ACE", None, "", "   "):
            assert catalog.spec_for_pdb_name(query) is None
        assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
        sep_spec = catalog.spec_for_pdb_name("SEP")
        assert isinstance(sep_spec, ResidueSpec)
        assert sep_spec.key == "ccd:SEP"
        assert sep_spec.rotamer_dihedrals == INFERRED_DIHEDRALS["SEP"]
        assert catalog.spec_for_pdb_name("sep") is sep_spec
        assert catalog.spec_for_pdb_name("  Sep ") is sep_spec
        assert catalog.catalog_info()["ccd"]["resolved_keys"] == [
            "ccd:SEP"
        ]
        dal_spec = catalog.spec_for_pdb_name("DAL")
        assert dal_spec.chirality == "D"
        assert dal_spec.parent == "a"
        assert dal_spec.rotamer_dihedrals == ()

    cache_dir, cache_path = _write_cache(
        temp_dir,
        "online_cache",
        "SEP",
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
    )
    online_provider = CCDProvider(cache_dir=cache_dir, offline=False)
    online_catalog = ResidueCatalog(ccd_provider=online_provider)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(urllib.request, "urlopen", fail)
        cached = online_catalog.spec_for_pdb_name("SEP")
        assert cached.provenance["cache_status"] == "cache_hit"
        assert cached.provenance["offline"] is False
        assert cached.provenance["cache_path"] == str(cache_path)
        assert online_catalog.spec_for_pdb_name("ZZZ") is None
        assert online_provider.resolved_ids == ("SEP",)


def test_spec_for_pdb_name_recognizes_resolved_provider_memory(
    provider, temp_dir
):
    sep_spec = provider.resolve_spec("SEP")

    class ResolvedProvider:
        cache_dir = temp_dir / "empty_cache"
        offline = True

        def __init__(self, spec):
            self._spec = spec
            self.calls = []

        @property
        def resolved_ids(self):
            return ("SEP",)

        def resolve_cached_spec(self, component_id):
            self.calls.append(component_id)
            assert component_id == "SEP"
            return self._spec

        def resolve_spec(self, component_id):
            raise AssertionError("resolved provider memory must be reused")

    fake = ResolvedProvider(sep_spec)
    catalog = ResidueCatalog(ccd_provider=fake)
    assert catalog.spec_for_pdb_name("SEP") is sep_spec
    assert fake.calls == ["SEP"]
    assert catalog.catalog_info()["ccd"]["resolved_keys"] == ["ccd:SEP"]
    assert not ResolvedProvider.cache_dir.exists()


def test_spec_for_pdb_name_precedence_over_cached_files(temp_dir):
    builtin_pdb = residue_library.pdb_name_for_key("C:methylation")
    cache_dir = temp_dir / "precedence_cache"
    cache_dir.mkdir()
    for name in ("ALA", "ACE", "GLY", "MYR", builtin_pdb):
        (cache_dir / "{}.cif".format(name)).write_text(
            "garbage that must not be parsed\n", encoding="utf-8"
        )
    (cache_dir / "SEP.cif").write_text(
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    custom_spec = ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        atoms=(),
        provenance={"mode": "user"},
    )
    catalog = ResidueCatalog(
        custom_specs={"MYRES": custom_spec},
        ccd_provider=CCDProvider(cache_dir=cache_dir, offline=True),
    )
    stored_custom = catalog.get_residue_spec("custom:MYRES")
    assert catalog.spec_for_pdb_name("ALA") is None
    assert catalog.spec_for_pdb_name("ACE") is None
    assert catalog.spec_for_pdb_name("GLY") is None
    assert catalog.spec_for_pdb_name("MYR") is stored_custom
    builtin_spec = residue_library.spec_for_pdb_name(builtin_pdb)
    assert catalog.spec_for_pdb_name(builtin_pdb) is builtin_spec
    assert catalog.spec_for_pdb_name("SEP").key == "ccd:SEP"

    supported = catalog.list_ccd_residues()
    assert [entry["key"] for entry in supported] == ["ccd:SEP"]
    all_entries = catalog.list_ccd_residues(include_unsupported=True)
    unsupported = {
        entry["key"]: entry
        for entry in all_entries
        if not entry["supported"]
    }
    assert set(unsupported) == {
        "ccd:ALA",
        "ccd:ACE",
        "ccd:GLY",
        "ccd:MYR",
        "ccd:{}".format(builtin_pdb),
    }
    for entry in unsupported.values():
        assert entry["source"] == "ccd"
        assert entry["parent"] is None and entry["chirality"] is None
        assert entry["error"]
        assert _json_safe(entry)


def test_spec_for_pdb_name_malformed_and_unsupported_cached_errors(
    temp_dir, monkeypatch
):
    def fail(*args, **kwargs):
        raise AssertionError("cached lookup must not fetch")

    bad_dir, bad_path = _write_cache(
        temp_dir, "bad_cache", "BAD", "this is not a cif\n"
    )
    provider = CCDProvider(cache_dir=bad_dir, offline=False)
    catalog = ResidueCatalog(ccd_provider=provider)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(urllib.request, "urlopen", fail)
        patch.setattr(provider, "_fetch_bytes", fail)
        with pytest.raises(ValueError) as excinfo:
            catalog.spec_for_pdb_name("BAD")
        message = str(excinfo.value)
        assert "BAD" in message and str(bad_path) in message
        assert catalog.spec_for_pdb_name("ZZZ") is None
        assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
        assert not provider.resolved_ids

    gly_text = _rewrite_cif(
        "GLY",
        text_transform=lambda text: re.sub(
            r"(?<![A-Za-z0-9])GLY(?![A-Za-z0-9])", "GLA", text
        ),
    )
    gla_dir, gla_path = _write_cache(temp_dir, "gla_cache", "GLA", gly_text)
    gla_catalog = ResidueCatalog(
        ccd_provider=CCDProvider(cache_dir=gla_dir, offline=True)
    )
    with pytest.raises(ValueError) as excinfo:
        gla_catalog.spec_for_pdb_name("GLA")
    message = str(excinfo.value)
    assert "GLA" in message
    assert "chiral CA" in message
    assert str(gla_path) in message
    assert gla_catalog.catalog_info()["ccd"]["resolved_count"] == 0


def test_provider_resolve_cached_spec_never_fetches_or_creates_cache(
    temp_dir, monkeypatch
):
    def fail(*args, **kwargs):
        raise AssertionError("resolve_cached_spec must not fetch")

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(urllib.request, "urlopen", fail)
        patch.setattr(CCDProvider, "_fetch_bytes", fail)
        online_fixture_provider = CCDProvider(
            cache_dir=FIXTURES, offline=False
        )
        spec = online_fixture_provider.resolve_cached_spec("SEP")
        assert spec.provenance["cache_status"] == "cache_hit"
        assert spec.provenance["offline"] is False
        assert online_fixture_provider.resolve_spec("SEP") is spec

        missing_dir = temp_dir / "empty_cache"
        missing_provider = CCDProvider(
            cache_dir=missing_dir, offline=False
        )
        with pytest.raises(FileNotFoundError) as excinfo:
            missing_provider.resolve_cached_spec("SEP")
        message = str(excinfo.value)
        assert "SEP" in message and str(missing_dir / "SEP.cif") in message
        assert "network" in message.lower()
        assert not missing_dir.exists()


def test_catalog_list_ccd_and_modified_residues(provider, temp_dir):
    catalog = ResidueCatalog(ccd_provider=provider)
    default_modified = catalog.list_modified_residues()
    assert default_modified == residue_library.list_modified_residues()
    assert all(
        not str(entry.get("key", "")).startswith("ccd:")
        for entry in default_modified
    )
    assert catalog.list_library_products() == default_modified

    entries = catalog.list_ccd_residues()
    assert [entry["key"] for entry in entries] == [
        "ccd:CSO",
        "ccd:DAL",
        "ccd:HYP",
        "ccd:MLY",
        "ccd:MSE",
        "ccd:SEP",
        "ccd:TPO",
    ]
    for entry in entries:
        assert entry["source"] == "ccd"
        assert entry["supported"] is True
        assert entry["method"] == "ccd"
        assert entry["site"] == ""
        assert entry["component_name"]
        assert entry["formula"]
        assert entry["atom_count"] == len(entry["atom_names"])
        assert entry["rotamer_count"] == len(entry["rotamer_dihedrals"])
        assert entry["chem_comp_metadata"] is not None
        assert _json_safe(entry)

    all_entries = catalog.list_ccd_residues(include_unsupported=True)
    supported = [entry for entry in all_entries if entry["supported"]]
    unsupported = [entry for entry in all_entries if not entry["supported"]]
    assert supported == entries
    assert [entry["key"] for entry in unsupported] == ["ccd:GLY"]
    assert "GLY" in unsupported[0]["error"]
    assert "collides" in unsupported[0]["error"]
    assert _json_safe(all_entries)

    with_ccd = catalog.list_modified_residues(include_ccd=True)
    assert with_ccd == default_modified + entries
    assert catalog.list_library_products(include_ccd=True) == with_ccd
    with_unsupported = catalog.list_modified_residues(
        include_ccd=True, include_unsupported_ccd=True
    )
    assert len(with_unsupported) == len(default_modified) + 8

    assert ResidueCatalog().list_ccd_residues() == []
    assert (
        ResidueCatalog().list_modified_residues(include_ccd=True)
        == residue_library.list_modified_residues()
    )


def test_suggest_keys_include_cached_without_parsing_or_fetch(
    temp_dir, monkeypatch
):
    cache_dir, _cache_path = _write_cache(
        temp_dir,
        "suggest_cache",
        "SEP",
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
    )
    (cache_dir / "BAD.cif").write_text("garbage\n", encoding="utf-8")
    provider = CCDProvider(cache_dir=cache_dir, offline=False)
    catalog = ResidueCatalog(ccd_provider=provider)

    def fail(*args, **kwargs):
        raise AssertionError("suggest_keys must not fetch")

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(urllib.request, "urlopen", fail)
        assert catalog.suggest_keys("ccd:SEPP")[0] == "ccd:SEP"
        assert "ccd:SEP" in catalog.suggest_keys("SEP")
        assert set(catalog.suggest_keys("ccd:")) == {
            "ccd:BAD",
            "ccd:SEP",
        }
        assert "ccd:BAD" in catalog.suggest_keys("ccd:BA")
        assert provider.resolved_ids == ()
        assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
        with pytest.raises(ValueError):
            catalog.spec_for_pdb_name("BAD")


def test_cached_ccd_recognized_in_pdb_reload_validation_and_append(
    provider, temp_dir
):
    catalog = ResidueCatalog(ccd_provider=provider)
    sequence = ["A", "ccd:SEP", "K"]
    structure = build_peptide(sequence, catalog=catalog)
    pdb_path = temp_dir / "cached_sep.pdb"
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_path))
    loaded = PDBParser(QUIET=True).get_structure("loaded", str(pdb_path))

    fresh_provider = CCDProvider(cache_dir=FIXTURES, offline=True)
    fresh_catalog = ResidueCatalog(ccd_provider=fresh_provider)
    assert fresh_catalog.catalog_info()["ccd"]["resolved_count"] == 0
    report = validate_structure(
        loaded, sequence=sequence, catalog=fresh_catalog
    )
    assert report.ok, [(issue.code, issue.message) for issue in report.issues]
    assert fresh_catalog.catalog_info()["ccd"]["resolved_keys"] == [
        "ccd:SEP"
    ]

    fresh_no_sequence = ResidueCatalog(
        ccd_provider=CCDProvider(cache_dir=FIXTURES, offline=True)
    )
    report = validate_structure(loaded, catalog=fresh_no_sequence)
    assert report.ok, [(issue.code, issue.message) for issue in report.issues]
    assert fresh_no_sequence.catalog_info()["ccd"]["resolved_keys"] == [
        "ccd:SEP"
    ]

    append_provider = CCDProvider(cache_dir=FIXTURES, offline=True)
    append_catalog = ResidueCatalog(ccd_provider=append_provider)
    structure = build_peptide("A")
    angles = [70.0, -120.0, 45.0]
    append_residues(
        structure,
        ["ccd:SEP"],
        rotamers={0: angles},
        catalog=append_catalog,
    )
    assert validate_structure(
        structure, sequence=["A", "ccd:SEP"], catalog=append_catalog
    ).ok
    assert append_provider.resolved_ids == ("SEP",)
    assert (
        append_catalog.spec_for_pdb_name("SEP")
        is append_catalog.get_residue_spec("ccd:SEP")
    )


def test_catalog_info_resolved_includes_rotamer_and_metadata(provider):
    catalog = ResidueCatalog(ccd_provider=provider)
    spec = catalog.resolve_key("ccd:SEP")[1]
    info = catalog.catalog_info()
    entry = info["ccd"]["resolved"]["ccd:SEP"]
    assert entry["source"] == "ccd"
    assert entry["rotamer_count"] == 3
    assert entry["rotamer_dihedrals"] == [
        list(dihedral) for dihedral in spec.rotamer_dihedrals
    ]
    assert entry["chem_comp_metadata"] == spec.provenance[
        "chem_comp_metadata"
    ]
    assert _json_safe(info)
    assert copy.deepcopy(info) == info


# ---------------------------------------------------------------------------
# CCD metadata and rotamer inference
# ---------------------------------------------------------------------------


def test_ccd_rotamer_inference_counts_dihedrals_and_provenance(provider):
    catalog = ResidueCatalog(ccd_provider=provider)
    for component_id, expected in INFERRED_DIHEDRALS.items():
        spec = catalog.resolve_key("ccd:{}".format(component_id))[1]
        assert spec.rotamer_dihedrals == expected, component_id
        assert expected_rotamer_count(
            "ccd:{}".format(component_id), catalog
        ) == len(expected)
        assert Geometry.rotamer_count(
            catalog.geometry_for_key("ccd:{}".format(component_id))
        ) == len(expected)
        parent_key, parent_count = PARENT_ROTAMER_COUNTS[component_id]
        assert expected_rotamer_count(parent_key) == parent_count
        inference = spec.provenance["rotamers"]
        assert inference["method"] == "ccd_acyclic_single_bond_inference"
        assert inference["count"] == len(expected)
        assert inference["dihedrals"] == [list(d) for d in expected]
        assert inference["selection_rules"]
        assert "A" in inference["atom_choice_policy"]
        assert "D" in inference["atom_choice_policy"]
        assert _json_safe(spec.provenance)

    sep_spec = provider.resolve_spec("SEP")
    sep_inference = sep_spec.provenance["rotamers"]
    assert sep_inference["excluded_non_single_bonds"] == [["O1P", "P"]]
    assert sep_inference["excluded_terminal_axis_bonds"] == [
        ["P", "O2P"],
        ["P", "O3P"],
    ]

    tpo_spec = provider.resolve_spec("TPO")
    assert ["CB", "CG2"] in tpo_spec.provenance["rotamers"][
        "excluded_terminal_axis_bonds"
    ]

    hyp_spec = provider.resolve_spec("HYP")
    hyp_inference = hyp_spec.provenance["rotamers"]
    assert ["CA", "CB"] in hyp_inference["excluded_ring_bonds"]
    assert ["CB", "CG"] in hyp_inference["excluded_ring_bonds"]
    assert ["CG", "OD1"] in hyp_inference["excluded_terminal_axis_bonds"]
    assert hyp_inference["count"] == 0

    mly_inference = provider.resolve_spec("MLY").provenance["rotamers"]
    assert mly_inference["excluded_terminal_axis_bonds"] == [
        ["NZ", "CH1"],
        ["NZ", "CH2"],
    ]

    dal_inference = provider.resolve_spec("DAL").provenance["rotamers"]
    assert dal_inference["excluded_terminal_axis_bonds"] == [["CA", "CB"]]


def test_ccd_metadata_parsed_and_stored_in_provenance(provider):
    spec = provider.resolve_spec("SEP")
    component = provider.load_component("SEP")
    by_name = {atom.name: atom for atom in component.atoms}
    assert by_name["OG"].charge == 0
    assert by_name["OXT"].leaving_flag is True
    assert by_name["H2"].leaving_flag is True
    assert by_name["CA"].leaving_flag is False
    bonds = {(bond.atom1, bond.atom2): bond for bond in component.bonds}
    assert bonds[("C", "O")].order == "DOUB"
    assert bonds[("C", "O")].aromatic_flag is False
    assert bonds[("CA", "CB")].order == "SING"
    assert bonds[("P", "O1P")].order == "DOUB"
    assert bonds[("P", "O1P")].aromatic_flag is False

    metadata = spec.provenance["chem_comp_metadata"]
    assert metadata["formal_charges"]["OG"] == 0
    assert metadata["formal_charges"]["P"] == 0
    assert metadata["charged_atoms"] == []
    assert metadata["leaving_atoms"] == ["OXT", "H2", "HXT"]
    details = {
        detail["name"]: detail for detail in metadata["leaving_atom_details"]
    }
    assert details["OXT"] == {
        "name": "OXT",
        "element": "O",
        "skipped": True,
        "status": "skipped",
        "skip_reason": "OXT",
    }
    assert details["H2"]["skipped"] is True
    assert details["H2"]["skip_reason"] == "hydrogen"
    assert metadata["bond_order_counts"] == {"SING": 16, "DOUB": 2}
    assert metadata["heavy_bond_orders"]["CA-CB"] == "SING"
    assert metadata["heavy_bond_orders"]["CB-OG"] == "SING"
    assert metadata["heavy_bond_orders"]["O1P-P"] == "DOUB"
    assert metadata["aromatic_bonds"] == []
    assert "protonation" in metadata["notes"].lower()
    assert "charge model" in metadata["notes"].lower()
    assert _json_safe(spec.provenance)
    assert copy.deepcopy(spec.provenance) == spec.provenance


@pytest.mark.parametrize(
    "component_id", ["TPO", "HYP", "MSE", "MLY", "CSO", "DAL"]
)
def test_ccd_fixture_metadata_present_and_json_safe(provider, component_id):
    spec = provider.resolve_spec(component_id)
    metadata = spec.provenance["chem_comp_metadata"]
    assert metadata["formal_charges"]
    assert "OXT" in metadata["leaving_atoms"]
    assert all(
        detail["skipped"] for detail in metadata["leaving_atom_details"]
    )
    assert metadata["bond_order_counts"]["DOUB"] >= 1
    assert metadata["aromatic_bonds"] == []
    assert _json_safe(spec.provenance)
    assert spec.provenance["rotamers"]["count"] == len(
        spec.rotamer_dihedrals
    )


def test_ccd_metadata_nonzero_charge_retained_leaving_and_bond_order_mutation(
    temp_dir, provider
):
    baseline = provider.resolve_spec("SEP")

    def atom_transform(parts):
        if parts[1] == "OG":
            parts[4] = "-1"
        if parts[1] == "CB":
            parts[7] = "Y"
        return parts

    charge_dir, _ = _write_cache(
        temp_dir,
        "charge_cache",
        "SEP",
        _rewrite_cif("SEP", atom_transform=atom_transform),
    )
    charge_provider = CCDProvider(cache_dir=charge_dir, offline=True)
    charge_spec = charge_provider.resolve_cached_spec("SEP")
    charge_component = charge_provider.load_component("SEP")
    atoms = {atom.name: atom for atom in charge_component.atoms}
    assert atoms["OG"].charge == -1
    assert atoms["CB"].leaving_flag is True
    metadata = charge_spec.provenance["chem_comp_metadata"]
    assert metadata["formal_charges"]["OG"] == -1
    assert metadata["charged_atoms"] == [{"name": "OG", "charge": -1}]
    assert "CB" in metadata["leaving_atoms"]
    details = {
        detail["name"]: detail for detail in metadata["leaving_atom_details"]
    }
    assert details["CB"] == {
        "name": "CB",
        "element": "C",
        "skipped": False,
        "status": "retained",
        "skip_reason": None,
    }
    assert charge_spec.rotamer_dihedrals == baseline.rotamer_dihedrals
    assert [
        (atom.name, atom.refs, atom.length, atom.angle, atom.dihedral)
        for atom in charge_spec.atoms
    ] == [
        (atom.name, atom.refs, atom.length, atom.angle, atom.dihedral)
        for atom in baseline.atoms
    ]

    order_dir, _ = _write_cache(
        temp_dir,
        "order_cache",
        "SEP",
        _rewrite_cif(
            "SEP",
            bond_transform=_mutate_bond_row(("CA", "CB"), 3, "DOUB"),
        ),
    )
    order_provider = CCDProvider(cache_dir=order_dir, offline=True)
    order_spec = order_provider.resolve_cached_spec("SEP")
    assert order_spec.rotamer_dihedrals == (
        ("CA", "CB", "OG", "P"),
        ("CB", "OG", "P", "O1P"),
    )
    assert order_spec.provenance["chem_comp_metadata"][
        "heavy_bond_orders"
    ]["CA-CB"] == "DOUB"
    assert ["CA", "CB"] in order_spec.provenance["rotamers"][
        "excluded_non_single_bonds"
    ]

    aromatic_dir, _ = _write_cache(
        temp_dir,
        "aromatic_cache",
        "SEP",
        _rewrite_cif(
            "SEP",
            bond_transform=_mutate_bond_row(("CB", "OG"), 4, "Y"),
        ),
    )
    aromatic_provider = CCDProvider(cache_dir=aromatic_dir, offline=True)
    aromatic_spec = aromatic_provider.resolve_cached_spec("SEP")
    assert aromatic_spec.rotamer_dihedrals == (
        ("N", "CA", "CB", "OG"),
        ("CB", "OG", "P", "O1P"),
    )
    assert aromatic_spec.provenance["chem_comp_metadata"][
        "aromatic_bonds"
    ] == [["CB", "OG"]]
    assert ["CB", "OG"] in aromatic_spec.provenance["rotamers"][
        "excluded_non_single_bonds"
    ]

    lower_dir, _ = _write_cache(
        temp_dir,
        "lower_order_cache",
        "SEP",
        _rewrite_cif(
            "SEP",
            bond_transform=_mutate_bond_row(("CA", "CB"), 3, "sing"),
        ),
    )
    lower_provider = CCDProvider(cache_dir=lower_dir, offline=True)
    lower_spec = lower_provider.resolve_cached_spec("SEP")
    assert lower_spec.rotamer_dihedrals == baseline.rotamer_dihedrals
    assert lower_provider.load_component("SEP").bonds is not None
    assert any(
        bond.order == "SING" and {bond.atom1, bond.atom2} == {"CA", "CB"}
        for bond in lower_provider.load_component("SEP").bonds
    )


@pytest.mark.parametrize(
    "mutation,expected_text",
    [
        ({"atom_transform": _mutate_atom_row("OG", 4, "abc")}, "charge"),
        ({"atom_transform": _mutate_atom_row("OG", 7, "X")}, "flag"),
        ({"bond_transform": _mutate_bond_row(("CA", "CB"), 4, "X")}, "flag"),
    ],
)
def test_ccd_malformed_metadata_errors_include_id_and_path(
    temp_dir, mutation, expected_text
):
    cache_dir, path = _write_cache(
        temp_dir,
        "malformed_meta_cache",
        "SEP",
        _rewrite_cif("SEP", **mutation),
    )
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_cached_spec("SEP")
    message = str(excinfo.value)
    assert "SEP" in message
    assert str(path) in message
    assert expected_text in message.lower()
    assert provider.resolved_ids == ()


# ---------------------------------------------------------------------------
# Generic rotamers for custom and CCD specs
# ---------------------------------------------------------------------------


def test_custom_json_explicit_rotamers_build_validate_and_apply(temp_dir):
    payload = {
        "schema_version": 1,
        "residues": {
            "MYPHOS": {
                "pdb_name": "MPH",
                "parent": "S",
                "chirality": "L",
                "atoms": [
                    {
                        "name": "P",
                        "element": "P",
                        "refs": ["CA", "CB", "OG"],
                        "length": 1.6,
                        "angle": 120.0,
                        "dihedral": 60.0,
                    }
                ],
                "rotamer_dihedrals": [
                    ["N", "CA", "CB", "OG"],
                    ["CA", "CB", "OG", "P"],
                ],
            }
        },
    }
    path = temp_dir / "custom_rotamers.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    catalog = ResidueCatalog.from_files([path])
    spec = catalog.get_residue_spec("custom:MYPHOS")
    assert spec.rotamer_dihedrals == (
        ("N", "CA", "CB", "OG"),
        ("CA", "CB", "OG", "P"),
    )
    assert expected_rotamer_count("custom:MYPHOS", catalog) == 2
    angles = [70.0, -120.0]
    assert validate_rotamer_mapping(
        {1: angles}, ["A", "custom:MYPHOS"], catalog
    ) == {1: tuple(angles)}
    built = build_peptide(
        ["A", "custom:MYPHOS"], rotamers={1: angles}, catalog=catalog
    )
    parent = build_peptide(["A", "S"], rotamers={1: [angles[0]]})
    default = build_peptide(["A", "custom:MYPHOS"], catalog=catalog)
    residue = _chain_residues(built)[1]
    parent_residue = _chain_residues(parent)[1]
    default_residue = _chain_residues(default)[1]
    for name in ("N", "CA", "C", "O", "CB", "OG"):
        assert np.allclose(
            residue[name].coord, parent_residue[name].coord, atol=1e-5
        ), name
    assert not np.allclose(residue["P"].coord, default_residue["P"].coord)
    for dihedral, target in zip(spec.rotamer_dihedrals, angles):
        value = math.degrees(
            calc_dihedral(
                *[residue[name].get_vector() for name in dihedral]
            )
        )
        assert abs((value - target + 180.0) % 360.0 - 180.0) < 1e-3
    for atom_spec in spec.atoms:
        default_geometry = _geometry_for_residue_atom(
            default_residue, atom_spec
        )
        rotated_geometry = _geometry_for_residue_atom(
            residue, atom_spec
        )
        assert rotated_geometry[0] == pytest.approx(
            default_geometry[0], abs=1e-4
        )
        assert rotated_geometry[1] == pytest.approx(
            default_geometry[1], abs=1e-4
        )
    report = validate_structure(
        built, sequence=["A", "custom:MYPHOS"], catalog=catalog
    )
    assert report.ok, [(issue.code, issue.message) for issue in report.issues]
    assert report.issues == []

    geo = catalog.geometry_for_key("custom:MYPHOS")
    assert Geometry.rotamer_count(geo) == 2
    returned = apply_rotamers(geo, angles)
    assert returned is geo
    dihedrals = {atom.name: atom.dihedral for atom in geo.spec.atoms}
    assert dihedrals["OG"] == pytest.approx(angles[0])
    assert dihedrals["P"] == pytest.approx(angles[1])
    assert dihedrals["CB"] == pytest.approx(spec.atoms[0].dihedral)
    apply_rotamers(geo, [-60.0, 60.0])
    dihedrals = {atom.name: atom.dihedral for atom in geo.spec.atoms}
    assert dihedrals["OG"] == pytest.approx(-60.0)
    assert dihedrals["P"] == pytest.approx(60.0)


def _full_tree_spec_payload(
    residue_id, pdb_name, parent, rotamer_dihedrals, chirality="L"
):
    atoms = copy.deepcopy(residue_library.PARENT_RESIDUES[parent][
        "sidechain_atoms"
    ])
    for atom in atoms:
        atom["refs"] = list(atom["refs"])
    return {
        "schema_version": 1,
        "residues": {
            residue_id: {
                "pdb_name": pdb_name,
                "parent": parent,
                "chirality": chirality,
                "atoms": atoms,
                "rotamer_dihedrals": rotamer_dihedrals,
            }
        },
    }


def test_custom_json_reversed_dihedral_is_canonicalized(temp_dir):
    payload = _full_tree_spec_payload(
        "MYREV",
        "MRV",
        "S",
        [["OG", "CB", "CA", "N"]],
    )
    path = temp_dir / "reversed.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    catalog = ResidueCatalog.from_files([path])
    spec = catalog.get_residue_spec("custom:MYREV")
    assert spec.rotamer_dihedrals == (("N", "CA", "CB", "OG"),)
    assert expected_rotamer_count("custom:MYREV", catalog) == 1
    built = build_peptide(
        ["custom:MYREV"], rotamers={0: [70.0]}, catalog=catalog
    )
    assert validate_structure(
        built, sequence=["custom:MYREV"], catalog=catalog
    ).ok


def test_residue_spec_from_dict_parses_rotamer_dihedrals():
    spec = residue_spec_from_dict(
        {
            "pdb_name": "X01",
            "parent": "S",
            "chirality": "L",
            "atoms": [
                {
                    "name": "CB",
                    "element": "C",
                    "refs": ["N", "C", "CA"],
                    "length": 1.52,
                    "angle": 109.5,
                    "dihedral": 122.686,
                },
                {
                    "name": "OG",
                    "element": "O",
                    "refs": ["N", "CA", "CB"],
                    "length": 1.417,
                    "angle": 110.773,
                    "dihedral": -63.3,
                },
            ],
            "rotamer_dihedrals": [["N", "CA", "CB", "OG"]],
        },
        key="S:testrot",
    )
    assert spec.rotamer_dihedrals == (("N", "CA", "CB", "OG"),)


@pytest.mark.parametrize(
    "rotamer_dihedrals,expected_text",
    [
        ([["N", "CA", "CB", "XX"]], "unknown atom"),
        ([["N", "CA", "CB", "CB"]], "distinct"),
        ([["N", "CA", "CB"]], "exactly four"),
        (["N_CA_CB_OG"], "list or tuple"),
        ([["CB", "OG1", "CG2", "N"]], "not an acyclic placement-tree bond"),
        ([["OG", "CA", "CB", "N"]], "must lie on the B side"),
        ([["CA", "CB", "OG", "N"]], "must lie downstream"),
    ],
)
def test_custom_json_invalid_rotamer_dihedrals_rejected(
    temp_dir, rotamer_dihedrals, expected_text
):
    parent = "T" if "OG1" in str(rotamer_dihedrals) else "S"
    payload = _full_tree_spec_payload(
        "MYBAD", "MBD", parent, rotamer_dihedrals
    )
    path = temp_dir / "invalid.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([path])
    message = str(excinfo.value)
    assert "MYBAD" in message
    assert "rotamer_dihedrals" in message
    assert expected_text in message


@pytest.mark.parametrize(
    "rotamer_dihedrals,expected_text",
    [
        ([("N", "CA", "CB", "XX")], "unknown atom"),
        ([("N", "CA", "CB", "CB")], "distinct"),
        ([("CB", "OG1", "CG2", "N")], "not an acyclic placement-tree bond"),
        ([("OG", "CA", "CB", "N")], "must lie on the B side"),
        ([("CA", "CB", "OG", "N")], "must lie downstream"),
    ],
)
def test_programmatic_invalid_rotamer_dihedrals_rejected(
    rotamer_dihedrals, expected_text
):
    parent = "T" if "OG1" in str(rotamer_dihedrals) else "S"
    spec = ResidueSpec(
        key="custom:MYBAD",
        pdb_name="MBD",
        parent=parent,
        chirality="L",
        atoms=_full_tree_atoms(parent),
        rotamer_dihedrals=rotamer_dihedrals,
    )
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog(custom_specs={"MYBAD": spec})
    message = str(excinfo.value)
    assert "MYBAD" in message
    assert "rotamer_dihedrals" in message
    assert expected_text in message


def test_custom_programmatic_explicit_rotamers_match_parent_and_precedence():
    atoms = _full_tree_atoms("K")
    extra = atom_spec_from_dict(
        {
            "name": "C1",
            "element": "C",
            "refs": ["CD", "CE", "NZ"],
            "length": 1.469,
            "angle": 106.761,
            "dihedral": 179.96,
        }
    )
    dihedrals = (
        ("N", "CA", "CB", "CG"),
        ("CA", "CB", "CG", "CD"),
        ("CB", "CG", "CD", "CE"),
        ("CG", "CD", "CE", "NZ"),
    )
    spec = ResidueSpec(
        key="custom:MYLYS",
        pdb_name="DLK",
        parent="K",
        chirality="L",
        atoms=atoms + (extra,),
        rotamer_dihedrals=dihedrals,
    )
    catalog = ResidueCatalog(custom_specs={"MYLYS": spec})
    angles = [70.0, -170.0, 60.0, -60.0]
    customized = build_peptide(
        ["custom:MYLYS"], rotamers={0: angles}, catalog=catalog
    )
    standard = build_peptide(["K"], rotamers={0: angles})
    default = build_peptide(["custom:MYLYS"], catalog=catalog)
    custom_residue = _chain_residues(customized)[0]
    standard_residue = _chain_residues(standard)[0]
    default_residue = _chain_residues(default)[0]
    for name in ("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"):
        assert np.allclose(
            custom_residue[name].coord,
            standard_residue[name].coord,
            atol=1e-6,
        ), name
    assert not np.allclose(
        custom_residue["C1"].coord, default_residue["C1"].coord
    )
    for atom_spec in spec.atoms:
        default_geometry = _geometry_for_residue_atom(
            default_residue, atom_spec
        )
        rotated_geometry = _geometry_for_residue_atom(
            custom_residue, atom_spec
        )
        assert rotated_geometry[0] == pytest.approx(
            default_geometry[0], abs=1e-4
        )
        assert rotated_geometry[1] == pytest.approx(
            default_geometry[1], abs=1e-4
        )
    assert validate_structure(
        customized, sequence=["custom:MYLYS"], catalog=catalog
    ).ok

    one_dihedral_spec = ResidueSpec(
        key="custom:ONE",
        pdb_name="ONX",
        parent="K",
        chirality="L",
        atoms=atoms + (extra,),
        rotamer_dihedrals=(("N", "CA", "CB", "CG"),),
    )
    one_catalog = ResidueCatalog(custom_specs={"ONE": one_dihedral_spec})
    assert expected_rotamer_count("custom:ONE", one_catalog) == 1
    geo = one_catalog.geometry_for_key("custom:ONE")
    assert geo.rotamer_count() == 1
    assert Geometry.rotamer_count(geo) == 1
    built = build_peptide(
        ["custom:ONE"], rotamers={0: [70.0]}, catalog=one_catalog
    )
    assert validate_structure(
        built, sequence=["custom:ONE"], catalog=one_catalog
    ).ok
    with pytest.raises(ValueError, match="expected 1 rotamer angle"):
        build_peptide(
            ["custom:ONE"],
            rotamers={0: [70.0, -170.0, 60.0, -60.0]},
            catalog=one_catalog,
        )

    fallback_spec = ResidueSpec(
        key="custom:FALL",
        pdb_name="FAL",
        parent="K",
        chirality="L",
        atoms=atoms,
    )
    fallback_catalog = ResidueCatalog(
        custom_specs={"FALL": fallback_spec}
    )
    assert expected_rotamer_count("custom:FALL", fallback_catalog) == 4


def test_generic_rotamer_ordering_error_and_direct_invalid_spec():
    atoms = _full_tree_atoms("K")
    child_first_spec = ResidueSpec(
        key="custom:ORD",
        pdb_name="ORD",
        parent="K",
        chirality="L",
        atoms=atoms,
        rotamer_dihedrals=(
            ("CA", "CB", "CG", "CD"),
            ("N", "CA", "CB", "CG"),
        ),
    )
    catalog = ResidueCatalog(custom_specs={"ORD": child_first_spec})
    built = build_peptide(
        ["custom:ORD"],
        rotamers={0: [-120.0, 70.0]},
        catalog=catalog,
    )
    residue = _chain_residues(built)[0]
    for dihedral, target in zip(
        child_first_spec.rotamer_dihedrals, [-120.0, 70.0]
    ):
        value = math.degrees(
            calc_dihedral(
                *[residue[name].get_vector() for name in dihedral]
            )
        )
        assert abs((value - target + 180.0) % 360.0 - 180.0) < 1e-3
    assert validate_structure(
        built, sequence=["custom:ORD"], catalog=catalog
    ).ok

    duplicate_spec = ResidueSpec(
        key="custom:DUP",
        pdb_name="DUP",
        parent="S",
        chirality="L",
        atoms=_full_tree_atoms("S"),
        rotamer_dihedrals=(
            ("N", "CA", "CB", "OG"),
            ("OG", "CB", "CA", "N"),
        ),
    )
    with pytest.raises(ValueError, match="duplicate"):
        ResidueCatalog(custom_specs={"DUP": duplicate_spec})

    out_of_order_spec = ResidueSpec(
        key="custom:ORDER",
        pdb_name="OUT",
        parent="K",
        chirality="L",
        atoms=_full_tree_atoms("K"),
        rotamer_dihedrals=(
            ("N", "CA", "CB", "CD"),
            ("CA", "CB", "CG", "CD"),
        ),
    )
    out_of_order_catalog = ResidueCatalog(
        custom_specs={"ORDER": out_of_order_spec}
    )
    with pytest.raises(ValueError, match="backbone outward"):
        build_peptide(
            ["custom:ORDER"],
            rotamers={0: [45.0, 70.0]},
            catalog=out_of_order_catalog,
        )

    t_atoms = _full_tree_atoms("T")
    direct_spec = ResidueSpec(
        key="custom:DIRECT",
        pdb_name="DIR",
        parent="T",
        chirality="L",
        atoms=t_atoms,
        rotamer_dihedrals=(("CB", "OG1", "CG2", "N"),),
    )
    geo = SpecGeo(direct_spec, Geometry.geometry("T"))
    assert geo.rotamer_count() == 1
    with pytest.raises(ValueError) as excinfo:
        apply_rotamers(geo, [60.0])
    message = str(excinfo.value)
    assert "invalid rotamer_dihedrals" in message
    assert "not an acyclic placement-tree bond" in message


@pytest.mark.parametrize(
    "component_id,angles", sorted(CCD_ROTAMER_CASES.items())
)
def test_ccd_generic_rotamers_build_validate_and_append(
    provider, component_id, angles
):
    catalog = ResidueCatalog(ccd_provider=provider)
    key = "ccd:{}".format(component_id)
    spec = catalog.get_residue_spec(key)
    assert spec.rotamer_dihedrals == INFERRED_DIHEDRALS[component_id]
    assert expected_rotamer_count(key, catalog) == len(angles)
    assert Geometry.rotamer_count(
        catalog.geometry_for_key(key)
    ) == len(angles)
    assert validate_rotamer_mapping(
        {1: angles}, ["A", key, "K"], catalog
    ) == {1: tuple(angles)}

    default = build_peptide(["A", key, "K"], catalog=catalog)
    rotated = build_peptide(
        ["A", key, "K"], rotamers={1: angles}, catalog=catalog
    )
    default_residue = _chain_residues(default)[1]
    rotated_residue = _chain_residues(rotated)[1]
    for dihedral, target in zip(spec.rotamer_dihedrals, angles):
        value = math.degrees(
            calc_dihedral(
                *[rotated_residue[name].get_vector() for name in dihedral]
            )
        )
        assert abs((value - target + 180.0) % 360.0 - 180.0) < 1e-3
    for atom_spec in spec.atoms:
        default_geometry = _geometry_for_residue_atom(
            default_residue, atom_spec
        )
        rotated_geometry = _geometry_for_residue_atom(
            rotated_residue, atom_spec
        )
        assert rotated_geometry[0] == pytest.approx(
            default_geometry[0], abs=1e-4
        )
        assert rotated_geometry[1] == pytest.approx(
            default_geometry[1], abs=1e-4
        )
    default_volume = _signed_volume(default_residue)
    rotated_volume = _signed_volume(rotated_residue)
    assert abs(default_volume) > 1e-3
    assert default_volume * rotated_volume > 0.0
    assert any(
        not np.allclose(
            default_residue[name].coord, rotated_residue[name].coord
        )
        for name in (atom.name for atom in spec.atoms)
    )
    report = validate_structure(
        rotated, sequence=["A", key, "K"], catalog=catalog
    )
    assert report.ok, [(issue.code, issue.message) for issue in report.issues]
    assert report.issues == []

    appended = build_peptide("A", catalog=catalog)
    append_residues(
        appended, [key], rotamers={0: angles}, catalog=catalog
    )
    built_pair = build_peptide(
        ["A", key], rotamers={1: angles}, catalog=catalog
    )
    appended_residue = _chain_residues(appended)[1]
    built_residue = _chain_residues(built_pair)[1]
    for atom in built_residue.get_atoms():
        assert np.allclose(
            appended_residue[atom.get_name()].coord,
            atom.coord,
            atol=1e-6,
        ), (component_id, atom.get_name())
    assert validate_structure(
        appended, sequence=["A", key], catalog=catalog
    ).ok


@pytest.mark.parametrize("component_id", ["HYP", "DAL"])
def test_ccd_components_without_rotatable_bonds(provider, component_id):
    catalog = ResidueCatalog(ccd_provider=provider)
    key = "ccd:{}".format(component_id)
    spec = catalog.get_residue_spec(key)
    assert spec.rotamer_dihedrals == ()
    assert expected_rotamer_count(key, catalog) == 0
    assert Geometry.rotamer_count(catalog.geometry_for_key(key)) == 0
    with pytest.raises(ValueError, match="does not support rotamers"):
        build_peptide([key], rotamers={0: [60.0]}, catalog=catalog)
    built = build_peptide(["A", key], catalog=catalog)
    assert validate_structure(
        built, sequence=["A", key], catalog=catalog
    ).ok


def test_catalog_rejects_provider_spec_with_invalid_rotamer_dihedrals(
    provider,
):
    valid_spec = provider.resolve_spec("SEP")
    bad_spec = ResidueSpec(
        key="ccd:SEP",
        pdb_name="SEP",
        parent="A",
        chirality="L",
        method="ccd",
        site="",
        atoms=valid_spec.atoms,
        provenance=valid_spec.provenance,
        rotamer_dihedrals=(("N", "CA", "CB", "XX"),),
    )

    class FakeProvider:
        cache_dir = FIXTURES
        offline = True

        def resolve_spec(self, component_id):
            return bad_spec

        def resolve_cached_spec(self, component_id):
            return bad_spec

    catalog = ResidueCatalog(ccd_provider=FakeProvider())
    with pytest.raises(ValueError) as excinfo:
        catalog.resolve_key("ccd:SEP")
    message = str(excinfo.value)
    assert "ccd:SEP" in message
    assert "rotamer_dihedrals" in message
    assert "XX" in message
    assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
