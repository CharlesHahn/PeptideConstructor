"""Tests for the runtime CCD residue provider and ResidueCatalog integration.

All CIF fixtures under ``tests/ccd_fixtures`` are real wwPDB CCD files (see
``tests/ccd_fixtures/README.md``). Tests run offline against those fixtures;
any temporary cache directories or mutated test-only CIFs are created inside
a temporary directory under ``tests/`` and cleaned up automatically.
"""

import copy
import hashlib
import json
import math
import re
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser

from PeptideConstructor import (
    Geometry,
    ResidueCatalog,
    append_residue,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor.ccd_provider import (
    CCD_CACHE_ENV_VAR,
    CCD_SOURCE_URL_TEMPLATE,
    CCDProvider,
    normalize_ccd_id,
)
from PeptideConstructor.Geometry import geometry
from PeptideConstructor.PeptideBuilder import initialize_res
from PeptideConstructor.residue_spec import ResidueSpec, SpecGeo

TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"

HYDROGEN_ELEMENTS = {"H", "D", "T", "1H", "2H", "3H"}

CONVERSION_CASES = {
    "SEP": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("OG", "O"),
            ("P", "P"),
            ("O1P", "O"),
            ("O2P", "O"),
            ("O3P", "O"),
        ],
    },
    "TPO": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("CG2", "C"),
            ("OG1", "O"),
            ("P", "P"),
            ("O1P", "O"),
            ("O2P", "O"),
            ("O3P", "O"),
        ],
    },
    "HYP": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("CD", "C"),
            ("CG", "C"),
            ("OD1", "O"),
        ],
    },
    "MSE": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("CG", "C"),
            ("SE", "SE"),
            ("CE", "C"),
        ],
    },
    "MLY": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("CG", "C"),
            ("CD", "C"),
            ("CE", "C"),
            ("NZ", "N"),
            ("CH1", "C"),
            ("CH2", "C"),
        ],
    },
    "CSO": {
        "chirality": "L",
        "parent": "A",
        "atoms": [
            ("CB", "C"),
            ("SG", "S"),
            ("OD", "O"),
        ],
    },
    "DAL": {
        "chirality": "D",
        "parent": "a",
        "atoms": [("CB", "C")],
    },
}


@pytest.fixture
def repo_temp_dir():
    with tempfile.TemporaryDirectory(dir=TESTS_DIR) as directory:
        yield Path(directory)


@pytest.fixture
def provider():
    return CCDProvider(cache_dir=FIXTURES, offline=True)


def assert_json_safe(value):
    if value is None or isinstance(value, (str, bool, int)):
        return
    if isinstance(value, float):
        assert math.isfinite(value)
        return
    if isinstance(value, dict):
        assert all(isinstance(key, str) for key in value)
        for item in value.values():
            assert_json_safe(item)
        return
    if isinstance(value, list):
        for item in value:
            assert_json_safe(item)
        return
    raise AssertionError(
        "non-JSON-safe value {!r} of type {}".format(
            value, type(value).__name__
        )
    )


def _kabsch_proper(source, target):
    src = np.asarray(source, dtype=float)
    tgt = np.asarray(target, dtype=float)
    src_c = src.mean(axis=0)
    tgt_c = tgt.mean(axis=0)
    p = src - src_c
    q = tgt - tgt_c
    u, _singular, vt = np.linalg.svd(p.T @ q)
    v = vt.T
    sign = 1.0 if float(np.linalg.det(v @ u.T)) >= 0.0 else -1.0
    rotation = v @ np.diag([1.0, 1.0, sign]) @ u.T
    translation = tgt_c - rotation @ src_c
    return rotation, translation


def _aligned_ccd_coordinates(provider, component_id, parent):
    component = provider.load_component(component_id)
    raw = {
        atom.name: np.asarray(atom.coord, dtype=float)
        for atom in component.atoms
        if atom.coord is not None
    }
    builder = next(iter(initialize_res(parent)[0]["A"]))
    source = np.asarray([raw[name] for name in ("N", "CA", "C")])
    target = np.asarray(
        [builder[name].coord for name in ("N", "CA", "C")], dtype=float
    )
    rotation, translation = _kabsch_proper(source, target)
    aligned = {
        name: rotation @ coord + translation for name, coord in raw.items()
    }
    return aligned, raw, builder


def _reconstruct_residue(spec):
    structure = initialize_res(
        SpecGeo(spec, geometry(spec.parent))
    )
    return next(iter(structure[0]["A"]))


def _distance(point_a, point_b):
    return float(
        np.linalg.norm(
            np.asarray(point_a, dtype=float) - np.asarray(point_b, dtype=float)
        )
    )


def _angle_degrees(point_a, point_b, point_c):
    u = np.asarray(point_a, dtype=float) - np.asarray(point_b, dtype=float)
    v = np.asarray(point_c, dtype=float) - np.asarray(point_b, dtype=float)
    cosine = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _mutate_fixture_text(
    component_id,
    *,
    atom_filter=None,
    bond_filter=None,
    atom_transform=None,
    bond_transform=None,
):
    text = (FIXTURES / "{}.cif".format(component_id)).read_text(
        encoding="utf-8"
    )
    lines = text.splitlines()
    output = []
    mode = None
    for line in lines:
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
            if mode == "atom":
                if atom_filter is not None and not atom_filter(parts):
                    continue
                if atom_transform is not None:
                    parts = atom_transform(parts)
            else:
                if bond_filter is not None and not bond_filter(parts):
                    continue
                if bond_transform is not None:
                    parts = bond_transform(parts)
            output.append(" ".join(parts))
            continue
        output.append(line)
    return "\n".join(output) + "\n"


def _write_cache_cif(repo_temp_dir, folder_name, component_id, text):
    cache_dir = repo_temp_dir / folder_name
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / "{}.cif".format(component_id)
    path.write_text(text, encoding="utf-8")
    return cache_dir, path


# ---------------------------------------------------------------------------
# ID validation and provider construction
# ---------------------------------------------------------------------------


def test_normalize_ccd_id_accepts_normal_case_and_prefix():
    assert normalize_ccd_id("SEP") == "SEP"
    assert normalize_ccd_id("sep") == "SEP"
    assert normalize_ccd_id(" sep ") == "SEP"
    assert normalize_ccd_id("ccd:sep") == "SEP"
    assert normalize_ccd_id(" ccd: SEP ") == "SEP"
    assert normalize_ccd_id("ccd:SEP") == "SEP"
    assert CCDProvider.normalize_id("ccd:tpo") == "TPO"
    with pytest.raises(ValueError, match="invalid CCD component ID"):
        normalize_ccd_id("ccd:SEP", allow_key_prefix=False)


@pytest.mark.parametrize(
    "bad_id",
    [
        "",
        "   ",
        "SE",
        "SEPP",
        "../SEP",
        "S/P",
        "SE-P",
        "SE P",
        "ccd:",
        "ccd:../SEP",
        "SÉP",
        "1234",
        None,
        123,
        b"SEP",
    ],
)
def test_normalize_ccd_id_rejects_invalid_and_unsafe_ids(bad_id):
    with pytest.raises(ValueError):
        normalize_ccd_id(bad_id)


def test_provider_constructor_validation_and_cache_dir_resolution(
    repo_temp_dir, monkeypatch
):
    explicit = Path(repo_temp_dir) / "explicit_cache"
    provider = CCDProvider(cache_dir=explicit, offline=True, timeout=5)
    assert provider.cache_dir == Path(str(explicit))
    assert provider.offline is True
    assert provider.timeout == 5.0
    assert provider.resolved_ids == ()

    monkeypatch.setenv(CCD_CACHE_ENV_VAR, str(repo_temp_dir / "env_cache"))
    overriding = CCDProvider(cache_dir=explicit)
    assert overriding.cache_dir == Path(str(explicit))

    for bad_offline in (1, "yes", None):
        with pytest.raises(ValueError, match="offline must be a bool"):
            CCDProvider(cache_dir=explicit, offline=bad_offline)
    for bad_timeout in (0, -1, float("nan"), float("inf"), True, "5"):
        with pytest.raises(ValueError, match="timeout"):
            CCDProvider(cache_dir=explicit, timeout=bad_timeout)
    with pytest.raises(ValueError, match="cache_dir"):
        CCDProvider(cache_dir="")
    with pytest.raises(ValueError, match="cache_dir"):
        CCDProvider(cache_dir=object())


def test_provider_invalid_ids_rejected_before_cache_access(provider):
    with pytest.raises(ValueError, match="invalid CCD component ID"):
        provider.resolve_spec("../SEP")
    with pytest.raises(ValueError, match="invalid CCD component ID"):
        provider.cache_path_for("SE")
    assert provider.cache_path_for("sep") == FIXTURES / "SEP.cif"
    assert provider.is_cached("SEP")
    assert not provider.is_cached("ZZZ")


# ---------------------------------------------------------------------------
# CIF parsing, cache and provenance
# ---------------------------------------------------------------------------


def test_parse_metadata_atoms_and_bonds_from_real_cif(provider):
    component = provider.load_component("SEP")
    assert component.component_id == "SEP"
    assert component.name == "PHOSPHOSERINE"
    assert component.formula == "C3 H8 N O6 P"
    assert component.component_type == "L-PEPTIDE LINKING"
    atom_names = [atom.name for atom in component.atoms]
    assert "N" in atom_names and "CA" in atom_names
    assert "P" in atom_names and "O1P" in atom_names
    assert "OXT" in atom_names and "H" in atom_names
    by_name = {atom.name: atom for atom in component.atoms}
    assert by_name["N"].element == "N"
    assert by_name["P"].coord is not None
    assert all(math.isfinite(value) for value in by_name["P"].coord)
    bonds = {(bond.atom1, bond.atom2): bond.order for bond in component.bonds}
    assert bonds[("CA", "CB")] == "SING"
    assert bonds[("C", "O")] == "DOUB"
    assert bonds[("P", "O1P")] == "DOUB"
    assert component.source_url == CCD_SOURCE_URL_TEMPLATE.format(
        component_id="SEP"
    )
    assert component.cache_path == str(FIXTURES / "SEP.cif")
    raw = (FIXTURES / "SEP.cif").read_bytes()
    assert component.sha256 == hashlib.sha256(raw).hexdigest()
    assert component.cache_status == "cache_hit"
    assert component.offline is True
    assert re.fullmatch(
        r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", component.retrieved_at
    )
    assert component.retrieved_date == component.retrieved_at[:10]
    assert_json_safe(component.provenance)
    json.dumps(component.provenance, allow_nan=False)

    # Parsed components and specs are cached in memory under normalized IDs.
    assert provider.load_component("sep") is component
    assert provider.component("SEP") is component
    assert provider.get_component("ccd:SEP") is component
    spec = provider.resolve_spec("SEP")
    assert provider.get_spec("sep") is spec
    assert provider.resolved_ids == ("SEP",)


def test_cif_parser_handles_quoted_multiline_and_commented_fields(
    repo_temp_dir
):
    text = (FIXTURES / "SEP.cif").read_text(encoding="utf-8")
    injected = (
        "data_SEP\n"
        "_chem_comp.pdbx_test_note\n"
        ";\n"
        "line one # not a comment\n"
        "line two 'quoted text'\n"
        ";\n"
        "_chem_comp.pdbx_test_quoted \"value with spaces # and 'quote'\"\n"
    )
    mutated = text.replace("data_SEP\n", injected, 1)
    assert "_chem_comp.pdbx_test_note" in mutated
    cache_dir, cache_path = _write_cache_cif(
        repo_temp_dir, "quoted", "SEP", mutated
    )
    assert cache_path.exists()
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    spec = provider.resolve_spec("SEP")
    assert spec.pdb_name == "SEP"
    assert spec.provenance["component_name"] == "PHOSPHOSERINE"


def test_provider_offline_missing_cache_error_is_clear_and_writes_nothing(
    repo_temp_dir, monkeypatch
):
    def fail_urlopen(*args, **kwargs):
        raise AssertionError("offline provider must not touch the network")

    monkeypatch.setattr(urllib.request, "urlopen", fail_urlopen)
    cache_dir = repo_temp_dir / "never_created"
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(FileNotFoundError) as excinfo:
        provider.resolve_spec("SEP")
    message = str(excinfo.value)
    assert "SEP" in message
    assert str(cache_dir / "SEP.cif") in message
    assert "offline" in message.lower()
    assert "https://files.rcsb.org/ligands/view/SEP.cif" in message
    assert not cache_dir.exists()

    with pytest.raises(FileNotFoundError):
        provider.load_component("SEP")
    assert not cache_dir.exists()


def test_provider_offline_reads_real_fixture_without_writing(provider):
    before = {
        path.name: path.read_bytes() for path in sorted(FIXTURES.glob("*.cif"))
    }
    spec = provider.resolve_spec("SEP")
    after = {
        path.name: path.read_bytes() for path in sorted(FIXTURES.glob("*.cif"))
    }
    assert before == after
    provenance = spec.provenance
    assert provenance["cache_status"] == "cache_hit"
    assert provenance["offline"] is True
    assert provenance["cache_path"] == str(FIXTURES / "SEP.cif")
    assert provenance["sha256"] == hashlib.sha256(
        before["SEP.cif"]
    ).hexdigest()


def test_provider_cache_hit_is_offline_first_even_when_online(
    monkeypatch,
):
    def fail_urlopen(*args, **kwargs):
        raise AssertionError("cache hit must not fetch")

    monkeypatch.setattr(urllib.request, "urlopen", fail_urlopen)
    provider = CCDProvider(cache_dir=FIXTURES, offline=False)
    spec = provider.resolve_spec("TPO")
    assert spec.pdb_name == "TPO"
    assert spec.provenance["cache_status"] == "cache_hit"
    assert spec.provenance["offline"] is False


class _DummyResponse:
    def __init__(self, data, status=200):
        self._data = data
        self.status = status

    def read(self):
        return self._data

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        return False


def test_provider_fetch_path_writes_cache_atomically_and_records_provenance(
    repo_temp_dir, monkeypatch
):
    raw = (FIXTURES / "SEP.cif").read_bytes()
    calls = []

    def fake_urlopen(request, timeout=None):
        calls.append((request.full_url, timeout, dict(request.header_items())))
        return _DummyResponse(raw)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    cache_dir = repo_temp_dir / "fetched_cache"
    provider = CCDProvider(cache_dir=cache_dir, offline=False, timeout=12.5)
    spec = provider.resolve_spec("SEP")
    assert len(calls) == 1
    url, timeout, headers = calls[0]
    assert url == "https://files.rcsb.org/ligands/view/SEP.cif"
    assert timeout == 12.5
    assert any("PeptideConstructor" in key or "PeptideConstructor" in value
               for key, value in headers.items())
    provenance = spec.provenance
    assert provenance["cache_status"] == "fetched"
    assert provenance["offline"] is False
    assert provenance["source_url"] == url
    cache_path = cache_dir / "SEP.cif"
    assert provenance["cache_path"] == str(cache_path)
    assert provenance["sha256"] == hashlib.sha256(raw).hexdigest()
    assert cache_path.read_bytes() == raw
    assert sorted(path.name for path in cache_dir.iterdir()) == ["SEP.cif"]

    # A fresh offline provider now reads the written cache without network.
    offline_provider = CCDProvider(cache_dir=cache_dir, offline=True)
    cached_spec = offline_provider.resolve_spec("SEP")
    assert cached_spec.provenance["cache_status"] == "cache_hit"
    assert cached_spec.provenance["offline"] is True
    assert (
        cached_spec.provenance["sha256"] == provenance["sha256"]
    )
    assert [
        (atom.name, atom.length, atom.angle, atom.dihedral)
        for atom in cached_spec.atoms
    ] == [
        (atom.name, atom.length, atom.angle, atom.dihedral)
        for atom in spec.atoms
    ]


def test_provider_fetched_unsupported_component_not_cached(
    repo_temp_dir, monkeypatch
):
    gly_raw = (FIXTURES / "GLY.cif").read_bytes()

    def fake_urlopen(request, timeout=None):
        return _DummyResponse(gly_raw)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    cache_dir = repo_temp_dir / "unsupported_cache"
    provider = CCDProvider(cache_dir=cache_dir, offline=False)
    with pytest.raises(ValueError, match="chiral CA"):
        provider.resolve_spec("GLY")
    assert not cache_dir.exists()


def test_provider_fetch_404_and_network_errors_are_clear(
    repo_temp_dir, monkeypatch
):
    cache_dir = repo_temp_dir / "error_cache"
    provider = CCDProvider(cache_dir=cache_dir, offline=False)
    url = "https://files.rcsb.org/ligands/view/ZZZ.cif"
    error = urllib.error.HTTPError(url, 404, "Not Found", {}, None)

    def raise_404(request, timeout=None):
        raise error

    monkeypatch.setattr(urllib.request, "urlopen", raise_404)
    with pytest.raises(FileNotFoundError) as excinfo:
        provider.resolve_spec("ZZZ")
    message = str(excinfo.value)
    assert "ZZZ" in message and "404" in message
    assert url in message
    assert str(cache_dir / "ZZZ.cif") in message
    assert not cache_dir.exists()

    def raise_network(request, timeout=None):
        raise urllib.error.URLError("network unavailable")

    monkeypatch.setattr(urllib.request, "urlopen", raise_network)
    with pytest.raises(OSError) as excinfo:
        provider.resolve_spec("SEP")
    message = str(excinfo.value)
    assert "SEP" in message
    assert "https://files.rcsb.org/ligands/view/SEP.cif" in message
    assert "network unavailable" in message
    assert not cache_dir.exists()


def test_cached_malformed_or_mismatched_cif_errors_include_path_and_id(
    repo_temp_dir
):
    bad_dir, bad_path = _write_cache_cif(
        repo_temp_dir, "garbage", "BAD", "this is not a cif\n"
    )
    provider = CCDProvider(cache_dir=bad_dir, offline=True)
    original = bad_path.read_bytes()
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("BAD")
    message = str(excinfo.value)
    assert "BAD" in message and str(bad_path) in message
    assert bad_path.read_bytes() == original
    assert provider.resolved_ids == ()

    mismatch_dir, mismatch_path = _write_cache_cif(
        repo_temp_dir,
        "mismatch",
        "TPO",
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
    )
    provider = CCDProvider(cache_dir=mismatch_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("TPO")
    message = str(excinfo.value)
    assert "TPO" in message and "SEP" in message
    assert str(mismatch_path) in message

    truncated = "data_SYN\nloop_\n_a.x\n_a.y\n1\n"
    syn_dir, syn_path = _write_cache_cif(
        repo_temp_dir, "truncated", "SYN", truncated
    )
    provider = CCDProvider(cache_dir=syn_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("SYN")
    message = str(excinfo.value)
    assert "SYN" in message and str(syn_path) in message


# ---------------------------------------------------------------------------
# Conversion policy and error handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("component_id", sorted(CONVERSION_CASES))
def test_real_component_conversion_and_geometry(provider, component_id):
    expected = CONVERSION_CASES[component_id]
    spec = provider.resolve_spec(component_id)
    assert spec.key == "ccd:{}".format(component_id)
    assert spec.pdb_name == component_id
    assert spec.parent == expected["parent"]
    assert spec.chirality == expected["chirality"]
    assert spec.method == "ccd"
    assert spec.site == ""
    assert spec.equivalent_to is None
    assert [(atom.name, atom.element) for atom in spec.atoms] == expected[
        "atoms"
    ]

    placed = {"N", "CA", "C", "O"}
    for atom in spec.atoms:
        assert re.fullmatch(r"[A-Z][A-Z0-9]{0,3}", atom.name)
        assert len(atom.refs) == 3
        assert len(set(atom.refs)) == 3
        assert atom.name not in atom.refs
        assert all(ref in placed for ref in atom.refs)
        assert 0.5 <= atom.length <= 3.5
        assert 30.0 <= atom.angle <= 180.0
        assert -360.0 <= atom.dihedral <= 360.0
        for value in (atom.length, atom.angle, atom.dihedral):
            assert math.isfinite(value)
            assert value == round(value, 6)
        placed.add(atom.name)

    provenance = spec.provenance
    assert_json_safe(provenance)
    assert json.loads(json.dumps(provenance, allow_nan=False)) == provenance
    assert copy.deepcopy(provenance) == provenance
    assert provenance["mode"] == "ccd"
    assert provenance["component_id"] == component_id
    assert provenance["component_name"]
    assert provenance["formula"]
    assert provenance["source_url"] == CCD_SOURCE_URL_TEMPLATE.format(
        component_id=component_id
    )
    assert provenance["cache_path"] == str(
        FIXTURES / "{}.cif".format(component_id)
    )
    assert provenance["cache_status"] == "cache_hit"
    assert provenance["offline"] is True
    assert provenance["sha256"] == hashlib.sha256(
        (FIXTURES / "{}.cif".format(component_id)).read_bytes()
    ).hexdigest()
    assert re.fullmatch(
        r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z",
        provenance["retrieved_at"],
    )
    assert provenance["retrieved_date"] == provenance["retrieved_at"][:10]

    component = provider.load_component(component_id)
    expected_skipped = [
        atom.name
        for atom in component.atoms
        if atom.element.upper() in HYDROGEN_ELEMENTS
        or atom.name == "OXT"
    ]
    assert "OXT" in expected_skipped
    assert provenance["skipped_atoms"] == expected_skipped
    assert "OXT" in provenance["skipped_atoms"]
    skipped_detail_names = [
        item["name"] for item in provenance["skipped_atom_details"]
    ]
    assert skipped_detail_names == expected_skipped
    assert all(
        item["reason"] in ("hydrogen", "OXT")
        for item in provenance["skipped_atom_details"]
    )
    assert set(provenance["skipped_atoms"]).isdisjoint(
        {atom.name for atom in spec.atoms} | {"N", "CA", "C", "O"}
    )

    backbone_policy = provenance["backbone_policy"]
    assert backbone_policy["method"] == "kabsch_proper_rotation"
    assert backbone_policy["aligned_atoms"] == ["N", "CA", "C"]
    assert backbone_policy["parent_key"] == expected["parent"]
    assert backbone_policy["kabsch_rmsd_angstrom"] >= 0.0
    assert backbone_policy["kabsch_rmsd_angstrom"] < 0.5
    chirality = provenance["chirality_method"]
    assert chirality["method"] == "signed_volume_at_CA"
    assert chirality["chiral_atom"] == "CB"
    assert chirality["inferred_chirality"] == expected["chirality"]
    assert chirality["parent_key"] == expected["parent"]
    volume_product = (
        chirality["observed_signed_volume_angstrom3"]
        * chirality["l_reference_sign"]
    )
    if expected["chirality"] == "L":
        assert volume_product > 0.0
    else:
        assert volume_product < 0.0
    assert provenance["rounding"]["decimal_places"] == 6
    assert provenance["rounding"]["length_range_angstrom"] == [0.5, 3.5]
    assert provenance["rounding"]["angle_range_degrees"] == [30.0, 180.0]
    assert provenance["rounding"]["dihedral_range_degrees"] == [
        -360.0,
        360.0,
    ]
    assert provenance["max_reconstruction_error_angstrom"] <= 1e-3
    assert provenance["verification"]["max_error_angstrom"] == provenance[
        "max_reconstruction_error_angstrom"
    ]
    assert provenance["verification"]["verified_sidechain_atoms"] == [
        atom.name for atom in spec.atoms
    ]
    assert provenance["notes"]

    aligned, raw, builder = _aligned_ccd_coordinates(
        provider, component_id, expected["parent"]
    )
    residue = _reconstruct_residue(spec)
    max_error = 0.0
    for atom in spec.atoms:
        error = _distance(residue[atom.name].coord, aligned[atom.name])
        max_error = max(max_error, error)
        assert error <= 1e-3
    assert max_error <= 1e-4

    # Backbone comes from PeptideConstructor's standard geometry, not CCD.
    for name in ("N", "CA", "C", "O"):
        assert _distance(residue[name].coord, builder[name].coord) <= 1e-9
    parent_geo = geometry(expected["parent"])
    assert abs(
        _distance(residue["N"].coord, residue["CA"].coord)
        - parent_geo.CA_N_length
    ) <= 1e-9
    assert abs(
        _distance(residue["CA"].coord, residue["C"].coord)
        - parent_geo.CA_C_length
    ) <= 1e-9
    assert abs(
        _distance(residue["C"].coord, residue["O"].coord)
        - parent_geo.C_O_length
    ) <= 1e-9

    # Intra-side-chain distances are rigid transformations of the CCD data.
    for index, atom_a in enumerate(spec.atoms):
        for atom_b in spec.atoms[index + 1:]:
            raw_distance = _distance(raw[atom_a.name], raw[atom_b.name])
            recon_distance = _distance(
                residue[atom_a.name].coord, residue[atom_b.name].coord
            )
            assert abs(raw_distance - recon_distance) <= 2e-3
    all_names = ["N", "CA", "C", "O"] + [atom.name for atom in spec.atoms]
    for index, name_a in enumerate(all_names):
        for name_b in all_names[index + 1:]:
            assert _distance(residue[name_a].coord, residue[name_b].coord) > 0.9


def test_hyp_ring_closure_and_sep_phosphate_tetrahedral_geometry(provider):
    hyp_spec = provider.resolve_spec("HYP")
    hyp_component = provider.load_component("HYP")
    hyp_raw = {
        atom.name: atom.coord
        for atom in hyp_component.atoms
        if atom.coord is not None
    }
    hyp_residue = _reconstruct_residue(hyp_spec)
    assert {"CB", "CG", "CD", "OD1"}.issubset(
        {atom.name for atom in hyp_spec.atoms}
    )
    assert "N" in hyp_raw and "CD" in hyp_raw
    ring_closure = _distance(
        hyp_residue["N"].coord, hyp_residue["CD"].coord
    )
    raw_closure = _distance(hyp_raw["N"], hyp_raw["CD"])
    assert 1.2 < ring_closure < 1.7
    assert abs(ring_closure - raw_closure) <= 0.05
    for atom_a, atom_b in (("CB", "CG"), ("CG", "CD"), ("CG", "OD1")):
        assert _distance(
            hyp_residue[atom_a].coord, hyp_residue[atom_b].coord
        ) <= 1.8
        assert abs(
            _distance(
                hyp_residue[atom_a].coord, hyp_residue[atom_b].coord
            )
            - _distance(hyp_raw[atom_a], hyp_raw[atom_b])
        ) <= 2e-3

    sep_spec = provider.resolve_spec("SEP")
    sep_component = provider.load_component("SEP")
    sep_raw = {
        atom.name: atom.coord
        for atom in sep_component.atoms
        if atom.coord is not None
    }
    sep_residue = _reconstruct_residue(sep_spec)
    phosphate_neighbors = ("OG", "O1P", "O2P", "O3P")
    for neighbor in phosphate_neighbors:
        recon_length = _distance(
            sep_residue["P"].coord, sep_residue[neighbor].coord
        )
        raw_length = _distance(sep_raw["P"], sep_raw[neighbor])
        assert 1.4 < recon_length < 1.7
        assert abs(recon_length - raw_length) <= 2e-3
    for index, atom_a in enumerate(phosphate_neighbors):
        for atom_b in phosphate_neighbors[index + 1:]:
            recon_angle = _angle_degrees(
                sep_residue[atom_a].coord,
                sep_residue["P"].coord,
                sep_residue[atom_b].coord,
            )
            raw_angle = _angle_degrees(
                sep_raw[atom_a], sep_raw["P"], sep_raw[atom_b]
            )
            assert abs(recon_angle - raw_angle) <= 0.05
            assert 95.0 < recon_angle < 125.0


def test_unsupported_component_errors_are_clear(repo_temp_dir, provider):
    # Real glycine-like component: no chiral CA centre.
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("GLY")
    message = str(excinfo.value)
    assert "GLY" in message
    assert "chiral CA" in message
    assert "glycine" in message.lower()
    assert "supported subset" in message.lower() or "peptide-like" in message

    # Missing standard backbone atom O (remove atom row and C-O bond row).
    missing_oxygen = _mutate_fixture_text(
        "SEP",
        atom_filter=lambda parts: not (
            parts[0] == "SEP" and parts[1] == "O"
        ),
        bond_filter=lambda parts: not (
            parts[0] == "SEP" and {parts[1], parts[2]} == {"C", "O"}
        ),
    )
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "missing_oxygen", "SEP", missing_oxygen
    )
    with pytest.raises(ValueError) as excinfo:
        CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("SEP")
    message = str(excinfo.value)
    assert "SEP" in message and "'O'" in message
    assert "backbone" in message and "peptide-like" in message

    # Disconnected side-chain fragment (remove MSE CG-SE bond).
    disconnected = _mutate_fixture_text(
        "MSE",
        bond_filter=lambda parts: not (
            parts[0] == "MSE" and {parts[1], parts[2]} == {"CG", "SE"}
        ),
    )
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "disconnected", "MSE", disconnected
    )
    with pytest.raises(ValueError) as excinfo:
        CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("MSE")
    message = str(excinfo.value)
    assert "MSE" in message
    assert "disconnected" in message
    assert "'SE'" in message and "'CE'" in message
    assert "peptide-like" in message

    # Unsupported atom name (rename P to 1P in atom and bond rows).
    def rename_atom(parts):
        if parts[0] == "SEP" and parts[1] == "P":
            parts = list(parts)
            parts[1] = "1P"
        return parts

    def rename_bond(parts):
        if parts[0] == "SEP":
            parts = list(parts)
            if len(parts) > 2:
                if parts[1] == "P":
                    parts[1] = "1P"
                if parts[2] == "P":
                    parts[2] = "1P"
        return parts

    bad_name = _mutate_fixture_text(
        "SEP", atom_transform=rename_atom, bond_transform=rename_bond
    )
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "bad_name", "SEP", bad_name
    )
    with pytest.raises(ValueError) as excinfo:
        CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("SEP")
    message = str(excinfo.value)
    assert "1P" in message
    assert "unsupported atom name" in message
    assert "peptide-like" in message

    # Invalid heavy element symbol.
    def bad_element(parts):
        if parts[0] == "SEP" and parts[1] == "P":
            parts = list(parts)
            parts[3] = "XX"
        return parts

    bad_element_text = _mutate_fixture_text(
        "SEP", atom_transform=bad_element
    )
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "bad_element", "SEP", bad_element_text
    )
    with pytest.raises(ValueError) as excinfo:
        CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("SEP")
    message = str(excinfo.value)
    assert "XX" in message and "'P'" in message
    assert "element" in message.lower()

    # Missing ideal coordinates for a required heavy atom.
    def clear_cb_ideal(parts):
        if parts[0] == "SEP" and parts[1] == "CB":
            parts = list(parts)
            parts[15] = "?"
            parts[16] = "?"
            parts[17] = "?"
        return parts

    missing_ideal = _mutate_fixture_text(
        "SEP", atom_transform=clear_cb_ideal
    )
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "missing_ideal", "SEP", missing_ideal
    )
    with pytest.raises(ValueError) as excinfo:
        CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("SEP")
    message = str(excinfo.value)
    assert "CB" in message and "ideal coordinates" in message


def test_mirrored_sep_coordinates_infer_d_chirality(repo_temp_dir, provider):
    def mirror(parts):
        if parts[0] == "SEP":
            parts = list(parts)
            parts[12] = "{:.3f}".format(-float(parts[12]))
            parts[15] = "{:.3f}".format(-float(parts[15]))
        return parts

    mirrored = _mutate_fixture_text("SEP", atom_transform=mirror)
    # Sanity check: the test-only mutated copy really mirrored the ideal x.
    assert "-1.855" in mirrored
    cache_dir, _ = _write_cache_cif(
        repo_temp_dir, "mirrored", "SEP", mirrored
    )
    mirrored_provider = CCDProvider(cache_dir=cache_dir, offline=True)
    spec = mirrored_provider.resolve_spec("SEP")
    assert spec.chirality == "D"
    assert spec.parent == "a"
    assert (
        spec.provenance["chirality_method"][
            "observed_signed_volume_angstrom3"
        ]
        > 0.0
    )
    assert spec.provenance["max_reconstruction_error_angstrom"] <= 1e-3
    aligned, _raw, builder = _aligned_ccd_coordinates(
        mirrored_provider, "SEP", "a"
    )
    residue = _reconstruct_residue(spec)
    for atom in spec.atoms:
        assert _distance(residue[atom.name].coord, aligned[atom.name]) <= 1e-3
    for name in ("N", "CA", "C", "O"):
        assert _distance(residue[name].coord, builder[name].coord) <= 1e-9
    # The original fixture is untouched: L configuration still resolves.
    assert provider.resolve_spec("SEP").chirality == "L"


# ---------------------------------------------------------------------------
# ResidueCatalog integration
# ---------------------------------------------------------------------------


def test_catalog_requires_provider_for_ccd_keys():
    for catalog in (ResidueCatalog(), ResidueCatalog.default()):
        assert catalog.ccd_provider is None
        assert catalog.is_ccd_key("ccd:SEP")
        assert not catalog.is_ccd_key("ccd:")
        assert not catalog.is_library_key("ccd:SEP")
        assert not catalog.is_alias_key("ccd:SEP")
        assert catalog.spec_for_pdb_name("SEP") is None
        for method, args in (
            (catalog.resolve_key, ("ccd:SEP",)),
            (catalog.get_residue_spec, ("ccd:SEP",)),
            (catalog.geometry_for_key, ("ccd:SEP",)),
            (catalog.pdb_name_for_key, ("ccd:SEP",)),
            (catalog.chirality_for_key, ("ccd:SEP",)),
            (catalog.expected_atom_names, ("ccd:SEP",)),
            (catalog.expected_sidechain_atom_names, ("ccd:SEP",)),
        ):
            with pytest.raises(ValueError) as excinfo:
                method(*args)
            message = str(excinfo.value)
            assert "ccd:SEP" in message
            assert "CCDProvider" in message
            assert "ccd_provider" in message
            assert "--ccd-cache" in message
            assert "--ccd-offline" in message
            assert "ResidueCatalog(ccd_provider=CCDProvider(...))" in message
        info = catalog.catalog_info()
        assert info["ccd"]["enabled"] is False
        assert info["ccd"]["cache_dir"] is None
        assert info["ccd"]["offline"] is None
        assert info["ccd"]["resolved_count"] == 0
        assert info["ccd"]["resolved_ids"] == []
        assert info["ccd"]["resolved_keys"] == []
        assert info["ccd"]["resolved"] == {}
        assert_json_safe(info)


def test_catalog_ccd_key_methods_and_normalization(provider):
    catalog = ResidueCatalog(ccd_provider=provider)
    assert catalog.ccd_provider is provider
    kind, spec = catalog.resolve_key("ccd:seP")
    assert kind == "spec"
    assert isinstance(spec, ResidueSpec)
    assert spec.key == "ccd:SEP"
    assert spec.pdb_name == "SEP"
    assert catalog.resolve_key("ccd:SEP")[1] is spec
    assert catalog.get_residue_spec("ccd:sep") is spec
    assert catalog.pdb_name_for_key("ccd:sep") == "SEP"
    assert catalog.chirality_for_key("ccd:SEP") == "L"
    assert catalog.equivalent_standard_key("ccd:SEP") is None
    assert catalog.expected_sidechain_atom_names("ccd:SEP") == (
        "CB",
        "OG",
        "P",
        "O1P",
        "O2P",
        "O3P",
    )
    assert catalog.expected_atom_names("ccd:SEP") == (
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "OG",
        "P",
        "O1P",
        "O2P",
        "O3P",
    )
    geo = catalog.geometry_for_key("ccd:SEP")
    assert isinstance(geo, SpecGeo)
    assert geo.residue_name == "ccd:SEP"
    assert geo.spec is spec
    assert catalog.is_ccd_key("ccd:SEP")
    assert catalog.is_ccd_key("ccd:sep")
    assert not catalog.is_ccd_key("ccd:SE")
    assert catalog.is_library_key("ccd:SEP")
    assert not catalog.is_alias_key("ccd:SEP")
    assert not catalog.is_custom_key("ccd:SEP")
    assert catalog.is_standard_key("A")
    for bad_key in ("ccd:", "ccd:SE", "ccd:../SEP", "ccd:SEPP", "ccd:ccd:SEP"):
        assert not catalog.is_ccd_key(bad_key)
        with pytest.raises(ValueError, match="CCD"):
            catalog.resolve_key(bad_key)


def test_catalog_ccd_collision_policy_does_not_override_standards(
    monkeypatch
):
    provider = CCDProvider(cache_dir=FIXTURES, offline=True)

    def fail_resolve(*args, **kwargs):
        raise AssertionError("collision must be rejected before provider")

    monkeypatch.setattr(provider, "resolve_spec", fail_resolve)
    custom_spec = ResidueSpec(
        key="custom:MYRES",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=(),
        provenance={"mode": "user"},
        equivalent_to=None,
    )
    catalog = ResidueCatalog(
        custom_specs={"custom:MYRES": custom_spec}, ccd_provider=provider
    )
    for reserved_key, expected_text in (
        ("ccd:ALA", "standard residue A (ALA)"),
        ("ccd:GLY", "standard residue G (GLY)"),
        ("ccd:ACE", "cap name 'ACE'"),
        ("ccd:NME", "cap name 'NME'"),
        ("ccd:MYR", "custom residue 'custom:MYRES'"),
    ):
        with pytest.raises(ValueError) as excinfo:
            catalog.resolve_key(reserved_key)
        message = str(excinfo.value)
        assert reserved_key in message
        assert expected_text in message
        assert "rejected" in message
    builtin_key = "C:methylation"
    builtin_pdb = residue_library.pdb_name_for_key(builtin_key)
    with pytest.raises(ValueError) as excinfo:
        catalog.resolve_key("ccd:{}".format(builtin_pdb))
    message = str(excinfo.value)
    assert builtin_pdb in message
    assert "built-in library product" in message
    assert builtin_key in message

    # Existing standard/custom resolutions are unchanged.
    assert catalog.resolve_key("A") == ("standard", "A")
    assert catalog.spec_for_pdb_name("ALA") is None
    assert catalog.resolve_key("custom:MYRES")[1] is custom_spec
    assert catalog.spec_for_pdb_name("MYR") is custom_spec


def test_catalog_ccd_from_files_and_empty_paths(provider, repo_temp_dir):
    path = repo_temp_dir / "custom.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": {
                    "MYRES": {
                        "pdb_name": "MYR",
                        "parent": "A",
                        "chirality": "L",
                        "method": "custom",
                        "atoms": [],
                        "provenance": {"mode": "user"},
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    catalog = ResidueCatalog.from_files([path], ccd_provider=provider)
    assert catalog.ccd_provider is provider
    assert catalog.is_custom_key("custom:MYRES")
    assert catalog.is_library_key("ccd:SEP")
    assert catalog.resolve_key("ccd:SEP")[1].pdb_name == "SEP"
    empty_with_provider = ResidueCatalog.from_files(
        [], ccd_provider=provider
    )
    assert empty_with_provider is not ResidueCatalog.default()
    assert empty_with_provider.ccd_provider is provider
    assert empty_with_provider.catalog_info()["custom_count"] == 0
    assert ResidueCatalog.from_files([]) is ResidueCatalog.default()
    with pytest.raises(ValueError, match="ccd_provider"):
        ResidueCatalog(ccd_provider=object())
    with pytest.raises(ValueError, match="ccd_provider"):
        ResidueCatalog.from_files([], ccd_provider=object())


def test_build_validate_append_and_pdbio_roundtrip_with_ccd_catalog(
    provider, repo_temp_dir
):
    catalog = ResidueCatalog(ccd_provider=provider)
    sequence = ["A", "ccd:SEP", "K"]
    structure = build_peptide(sequence, catalog=catalog)
    residues = list(structure[0]["A"])
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "SEP",
        "LYS",
    ]
    sep_residue = residues[1]
    spec = catalog.get_residue_spec("ccd:SEP")
    assert getattr(
        sep_residue, "_peptideconstructor_residue_spec", None
    ) is spec
    assert set(atom.get_name() for atom in sep_residue.get_atoms()) == {
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "OG",
        "P",
        "O1P",
        "O2P",
        "O3P",
    }
    report = validate_structure(
        structure, sequence=sequence, catalog=catalog
    )
    assert report.ok, [(issue.code, issue.message) for issue in report.issues]
    assert report.issues == []

    appended = build_peptide("A", catalog=catalog)
    append_residue(appended, "ccd:SEP", catalog=catalog)
    appended_residues = list(appended[0]["A"])
    assert [residue.get_resname() for residue in appended_residues] == [
        "ALA",
        "SEP",
    ]
    assert getattr(
        appended_residues[1], "_peptideconstructor_residue_spec", None
    ) is spec
    appended_report = validate_structure(
        appended, sequence=["A", "ccd:SEP"], catalog=catalog
    )
    assert appended_report.ok, [
        (issue.code, issue.message) for issue in appended_report.issues
    ]

    for component_id in sorted(CONVERSION_CASES):
        seq = ["A", "ccd:{}".format(component_id), "K"]
        built = build_peptide(seq, catalog=catalog)
        result = validate_structure(built, sequence=seq, catalog=catalog)
        assert result.ok, (
            component_id,
            [(issue.code, issue.message) for issue in result.issues],
        )

    pdb_path = repo_temp_dir / "ccd_sep.pdb"
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_path))
    loaded = PDBParser(QUIET=True).get_structure(
        "loaded", str(pdb_path)
    )
    loaded_residues = list(loaded[0]["A"])
    assert [residue.get_resname() for residue in loaded_residues] == [
        "ALA",
        "SEP",
        "LYS",
    ]
    assert not hasattr(
        loaded_residues[1], "_peptideconstructor_residue_spec"
    )
    fresh_catalog = ResidueCatalog(ccd_provider=provider)
    reloaded_report = validate_structure(
        loaded, sequence=sequence, catalog=fresh_catalog
    )
    assert reloaded_report.ok, [
        (issue.code, issue.message) for issue in reloaded_report.issues
    ]
    assert fresh_catalog.catalog_info()["ccd"]["resolved_keys"] == [
        "ccd:SEP"
    ]

    # In-memory marker recognition works without calling provider.resolve_spec
    # (the fresh catalog lazily recognizes the cached SEP.cif instead).
    marker_catalog = ResidueCatalog(ccd_provider=provider)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(
            provider,
            "resolve_spec",
            lambda *args, **kwargs: (_ for _ in ()).throw(
                AssertionError("marker validation must not fetch")
            ),
        )
        marker_report = validate_structure(
            structure, catalog=marker_catalog
        )
        assert marker_report.ok
        assert marker_catalog.catalog_info()["ccd"]["resolved_ids"] == [
            "SEP"
        ]


def test_catalog_spec_for_pdb_name_never_fetches_and_uses_cached_specs(
    provider,
):
    catalog = ResidueCatalog(ccd_provider=provider)

    def fail_fetch(*args, **kwargs):
        raise AssertionError("spec_for_pdb_name must not trigger a CCD fetch")

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(provider, "_fetch_bytes", fail_fetch)
        for query in ("ZZZ", "Q99", "ALA", "GLY", "ACE", None, "", "   "):
            assert catalog.spec_for_pdb_name(query) is None
        assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
        sep_spec = catalog.spec_for_pdb_name("SEP")
        assert isinstance(sep_spec, ResidueSpec)
        assert sep_spec.key == "ccd:SEP"
        assert sep_spec.rotamer_dihedrals == (
            ("N", "CA", "CB", "OG"),
            ("CA", "CB", "OG", "P"),
            ("CB", "OG", "P", "O1P"),
        )
        assert catalog.spec_for_pdb_name("sep") is sep_spec
        assert catalog.spec_for_pdb_name("  Sep ") is sep_spec
        assert catalog.catalog_info()["ccd"]["resolved_keys"] == [
            "ccd:SEP"
        ]
        tpo_spec = catalog.spec_for_pdb_name("TPO")
        assert isinstance(tpo_spec, ResidueSpec)
        assert tpo_spec.pdb_name == "TPO"
        assert catalog.spec_for_pdb_name("TPO") is tpo_spec
    builtin_pdb = residue_library.pdb_name_for_key("C:methylation")
    builtin_spec = residue_library.spec_for_pdb_name(builtin_pdb)
    assert catalog.spec_for_pdb_name(builtin_pdb) is builtin_spec
    assert catalog.spec_for_pdb_name("ALA") is None

    spec = catalog.resolve_key("ccd:SEP")[1]
    assert catalog.spec_for_pdb_name("SEP") is spec
    assert catalog.spec_for_pdb_name("sep") is spec
    assert catalog.spec_for_pdb_name("  Sep ") is spec
    assert catalog.spec_for_pdb_name("TPO") is tpo_spec
    assert catalog.spec_for_pdb_name("ALA") is None
    assert catalog.spec_for_pdb_name("ACE") is None


def test_catalog_info_and_suggestions_are_json_safe_and_handle_ccd(provider):
    catalog = ResidueCatalog(ccd_provider=provider)
    info = catalog.catalog_info()
    assert info["ccd"]["enabled"] is True
    assert info["ccd"]["cache_dir"] == str(FIXTURES)
    assert info["ccd"]["offline"] is True
    assert info["ccd"]["resolved_count"] == 0
    assert info["ccd"]["resolved_ids"] == []
    assert info["ccd"]["resolved_keys"] == []
    assert info["ccd"]["resolved"] == {}
    cached_keys = [
        "ccd:" + component_id
        for component_id in info["ccd"]["cached_ids"]
    ]
    assert info["ccd"]["cached_count"] == len(cached_keys) == 8
    assert info["ccd"]["cached_ids"] == [
        "CSO",
        "DAL",
        "GLY",
        "HYP",
        "MLY",
        "MSE",
        "SEP",
        "TPO",
    ]
    assert_json_safe(info)
    assert "ccd:SEP" not in catalog.suggest_keys("ccd:SEP")
    for token in ("ccd:", "ccd:SEP", "ccd:SEPP"):
        suggestions = catalog.suggest_keys(token)
        assert all(item in cached_keys for item in suggestions)
        assert len(suggestions) <= 3
    assert catalog.suggest_keys("ccd:SEPP")[0] == "ccd:SEP"
    assert catalog.suggest_keys("ccd:")
    assert catalog.catalog_info()["ccd"]["resolved_count"] == 0

    sep_spec = catalog.resolve_key("ccd:SEP")[1]
    catalog.resolve_key("ccd:DAL")
    info = catalog.catalog_info()
    assert info["ccd"]["resolved_count"] == 2
    assert info["ccd"]["resolved_ids"] == ["DAL", "SEP"]
    assert info["ccd"]["resolved_keys"] == ["ccd:DAL", "ccd:SEP"]
    entry = info["ccd"]["resolved"]["ccd:SEP"]
    assert entry["key"] == "ccd:SEP"
    assert entry["pdb_name"] == "SEP"
    assert entry["parent"] == "A"
    assert entry["chirality"] == "L"
    assert entry["method"] == "ccd"
    assert entry["site"] == ""
    assert entry["atom_count"] == 6
    assert entry["atom_names"] == [
        "CB",
        "OG",
        "P",
        "O1P",
        "O2P",
        "O3P",
    ]
    assert entry["provenance"] == sep_spec.provenance
    assert info["ccd"]["resolved"]["ccd:DAL"]["chirality"] == "D"
    assert info["ccd"]["resolved"]["ccd:DAL"]["parent"] == "a"
    assert_json_safe(info)
    assert json.loads(json.dumps(info, allow_nan=False)) == info
    assert copy.deepcopy(info) == info

    assert catalog.suggest_keys("ccd:SEPP")[0] == "ccd:SEP"
    assert "ccd:SEP" not in catalog.suggest_keys("ccd:SEP")
    assert catalog.suggest_keys("ccd:sep")[0] == "ccd:SEP"
    assert "ccd:DAL" in catalog.suggest_keys("ccd:")
    assert set(catalog.suggest_keys("ccd:")) <= set(cached_keys)
    assert catalog.catalog_info()["ccd"]["resolved_count"] == 2
    assert "ccd:SEP" in catalog.suggest_keys("SEP")
    assert catalog.suggest_keys("ccd:SEP", limit=0) == []
    default_info = ResidueCatalog.default().catalog_info()
    assert default_info["ccd"]["enabled"] is False
    assert_json_safe(default_info)
    assert json.loads(json.dumps(default_info, allow_nan=False)) == default_info


def test_catalog_rejects_invalid_provider_output(provider):
    valid_spec = provider.resolve_spec("SEP")

    class FakeProvider:
        cache_dir = FIXTURES

        offline = True

        def __init__(self, returned):
            self.returned = returned
            self.calls = []

        def resolve_spec(self, component_id):
            self.calls.append(component_id)
            return self.returned

    cases = [
        ("not a spec", ValueError),
        (
            ResidueSpec(
                key="ccd:TPO",
                pdb_name="SEP",
                parent="A",
                chirality="L",
                method="ccd",
                site="",
                atoms=valid_spec.atoms,
                provenance=valid_spec.provenance,
            ),
            ValueError,
        ),
        (
            ResidueSpec(
                key="ccd:SEP",
                pdb_name="TPO",
                parent="A",
                chirality="L",
                method="ccd",
                site="",
                atoms=valid_spec.atoms,
                provenance=valid_spec.provenance,
            ),
            ValueError,
        ),
        (
            ResidueSpec(
                key="ccd:SEP",
                pdb_name="SEP",
                parent="S",
                chirality="L",
                method="ccd",
                site="",
                atoms=valid_spec.atoms,
                provenance=valid_spec.provenance,
            ),
            ValueError,
        ),
        (
            ResidueSpec(
                key="ccd:SEP",
                pdb_name="SEP",
                parent="A",
                chirality="L",
                method="custom",
                site="",
                atoms=valid_spec.atoms,
                provenance=valid_spec.provenance,
            ),
            ValueError,
        ),
    ]
    for returned, error_type in cases:
        fake = FakeProvider(returned)
        catalog = ResidueCatalog(ccd_provider=fake)
        with pytest.raises(error_type):
            catalog.resolve_key("ccd:SEP")
        assert fake.calls == ["SEP"]
        assert catalog.catalog_info()["ccd"]["resolved_count"] == 0
