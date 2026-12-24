"""Round-2 regression tests for CIR provenance/dihedral, CCD heavy-atom
geometry sanity, corrupt-library error propagation and concise CCD cached-CIF
error wording.

All CCD tests are offline and use the real wwPDB fixtures under
``tests/ccd_fixtures``. Temporary files are created inside a temporary
directory under ``tests/`` and cleaned up automatically.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import math
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, Iterator

import numpy as np
import pytest

from PeptideConstructor import (
    PCcli,
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor import residue_catalog as residue_catalog_module
from PeptideConstructor.ccd_provider import (
    CCDAtom,
    CCDBond,
    CCDProvider,
    _validate_heavy_atom_geometry,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
SCRIPT_PATH = ROOT / "scripts" / "build_residue_library.py"
TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"

CIR_MAPPING = {
    "C3": "CB",
    "C4": "CG",
    "C5": "CD",
    "N6": "NE",
    "C7": "CZ",
    "O7": "O1",
    "N8": "NH2",
}
CIR_MAPPING_TEXT = "C3~CB, C4~CG, C5~CD, N6~NE, C7~CZ, O7~O1, N8~NH2"
REAL_FIXTURE_COMPONENTS = ("SEP", "TPO", "HYP", "MSE", "MLY", "CSO", "DAL")
CORRUPT_LIBRARY_CASES = (
    ("corrupt", ValueError, "Could not read residue library data"),
    ("wrong_schema", ValueError, "schema_version"),
    ("bad_structure", ValueError, "parents"),
    ("missing", FileNotFoundError, "not found"),
)


@pytest.fixture
def temp_dir() -> Iterator[Path]:
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


@pytest.fixture(scope="module")
def catalog_json() -> Dict[str, Any]:
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def generator_module() -> Any:
    spec = importlib.util.spec_from_file_location(
        "_build_residue_library_round2", SCRIPT_PATH
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _dihedral_degrees(
    point_a: np.ndarray,
    point_b: np.ndarray,
    point_c: np.ndarray,
    point_d: np.ndarray,
) -> float:
    b0 = -(point_b - point_a)
    b1 = point_c - point_b
    b2 = point_d - point_c
    b1_unit = b1 / np.linalg.norm(b1)
    v = b0 - float(np.dot(b0, b1_unit)) * b1_unit
    w = b2 - float(np.dot(b2, b1_unit)) * b1_unit
    return math.degrees(
        math.atan2(
            float(np.dot(np.cross(b1_unit, v), w)),
            float(np.dot(v, w)),
        )
    )


def _angle_degrees(
    point_a: np.ndarray, point_b: np.ndarray, point_c: np.ndarray
) -> float:
    u = point_a - point_b
    v = point_c - point_b
    cosine = float(
        np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    )
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


# ---------------------------------------------------------------------------
# CIR provenance mapping and bonded O1 dihedral
# ---------------------------------------------------------------------------


def test_cir_reference_mapping_and_bonded_references(generator_module):
    cir = generator_module.CCD_REFERENCE_VALUES["CIR"]
    assert cir["atom_mapping"] == CIR_MAPPING
    assert cir["atoms"]["O7"] == (
        "C5",
        "N6",
        "C7",
        "O7",
        1.215,
        119.988,
        0.009,
    )
    assert cir["atoms"]["N8"] == (
        "C5",
        "N6",
        "C7",
        "N8",
        1.347,
        119.959,
        -179.990,
    )
    assert CIR_MAPPING_TEXT in generator_module.__doc__


def test_cir_product_specs_notes_and_counts(catalog_json, generator_module):
    products = catalog_json["products"]
    for key, expected_dihedral in (
        ("R:citrullination", 0.009),
        ("r:citrullination", -0.009),
    ):
        product = products[key]
        atoms = {atom["name"]: atom for atom in product["atoms"]}
        assert "NH1" not in atoms
        assert atoms["O1"] == {
            "name": "O1",
            "element": "O",
            "refs": ["CD", "NE", "CZ"],
            "length": 1.215,
            "angle": 119.988,
            "dihedral": expected_dihedral,
        }
        provenance = product["provenance"]
        assert provenance["mode"] == "ccd_reference"
        assert provenance["reference"] == "CIR"
        notes = provenance["notes"]
        assert CIR_MAPPING_TEXT in notes
        assert "C5-N6-C7-O7" in notes
        assert "0.009 deg" in notes
        assert "1.347 A/119.959 deg/-179.990 deg" in notes
        for obsolete in ("C3~CG", "C4~CD", "-179.940", "0.059"):
            assert obsolete not in notes

    l_atoms = {
        atom["name"]: atom
        for atom in products["R:citrullination"]["atoms"]
    }
    d_atoms = {
        atom["name"]: atom
        for atom in products["r:citrullination"]["atoms"]
    }
    assert d_atoms["O1"]["dihedral"] == -l_atoms["O1"]["dihedral"]
    assert l_atoms["NH2"] == {
        "name": "NH2",
        "element": "N",
        "refs": ["CD", "NE", "CZ"],
        "length": 1.33,
        "angle": 119.63,
        "dihedral": -180.0,
    }
    assert d_atoms["NH2"] == l_atoms["NH2"]

    method_notes = catalog_json["methods"]["citrullination"]["notes"]
    sources_usage = catalog_json["sources"]["ccd_reference_usage"]
    for text in (method_notes, sources_usage):
        assert CIR_MAPPING_TEXT in text
        assert "C5-N6-C7-O7" in text
        assert "-179.990" in text
        for obsolete in ("C3~CG", "C4~CD", "-179.940", "0.059"):
            assert obsolete not in text

    assert len(catalog_json["parents"]) == 39
    assert len(catalog_json["methods"]) == 20
    assert len(products) == 390
    ccd_products = [
        key
        for key, product in products.items()
        if product["provenance"]["mode"] == "ccd_reference"
    ]
    assert len(ccd_products) == 16
    assert (
        sum(
            len(entry["atoms"])
            for entry in generator_module.CCD_REFERENCE_VALUES.values()
        )
        == 25
    )


def test_generator_reproduces_json_bytes_and_validates(generator_module, catalog_json):
    regenerated = generator_module.build_catalog()
    assert regenerated == catalog_json
    rendered = json.dumps(regenerated, indent=2, ensure_ascii=False) + "\n"
    assert rendered == DATA_PATH.read_text(encoding="utf-8")
    summary = generator_module.validate_catalog(regenerated)
    assert summary["products"] == 390
    assert summary["novel_l"] == 192
    assert summary["novel_d"] == 192
    assert summary["aliases"] == 6
    assert summary["max_mirror_error"] <= 1e-3


def test_cir_citrullination_geometry_planar_and_validates():
    for key, expected_o1_dihedral in (
        ("R:citrullination", 0.009),
        ("r:citrullination", -0.009),
    ):
        spec = residue_library.get_residue_spec(key)
        assert [atom.name for atom in spec.atoms][-1] == "O1"
        structure = build_peptide([key])
        report = validate_structure(structure, sequence=[key])
        assert report.ok, report.summary()
        assert report.issues == []
        residue = list(structure[0]["A"])[0]
        coords = {
            atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
            for atom in residue
        }
        o1_dihedral = _dihedral_degrees(
            coords["CD"], coords["NE"], coords["CZ"], coords["O1"]
        )
        assert o1_dihedral == pytest.approx(expected_o1_dihedral, abs=1e-3)
        nh2_dihedral = _dihedral_degrees(
            coords["CD"], coords["NE"], coords["CZ"], coords["NH2"]
        )
        assert abs(
            (nh2_dihedral - 180.0 + 180.0) % 360.0 - 180.0
        ) <= 1e-3
        assert float(
            np.linalg.norm(coords["O1"] - coords["NH2"])
        ) == pytest.approx(2.209004, abs=1e-3)
        assert float(
            np.linalg.norm(coords["CZ"] - coords["O1"])
        ) == pytest.approx(1.215, abs=1e-6)


# ---------------------------------------------------------------------------
# CCD heavy-atom geometry sanity
# ---------------------------------------------------------------------------


def _mutate_fixture_atom_coord(
    source_id: str, atom_name: str, axis: int, delta: float
) -> str:
    """Return fixture CIF text with one ideal coordinate shifted by delta."""
    lines = (FIXTURES / "{}.cif".format(source_id)).read_text(
        encoding="utf-8"
    ).splitlines()
    output = []
    in_atoms = False
    mutated = False
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("_chem_comp_atom."):
            in_atoms = True
            output.append(line)
            continue
        if stripped.startswith("_chem_comp_bond.") or stripped.startswith("#"):
            in_atoms = False
            output.append(line)
            continue
        if (
            in_atoms
            and stripped
            and not stripped.startswith("_")
            and not stripped.startswith("loop_")
        ):
            parts = stripped.split()
            if parts[0] == source_id and parts[1] == atom_name:
                column = 15 + axis
                parts[column] = "{:.3f}".format(
                    float(parts[column]) + delta
                )
                line = " ".join(parts)
                mutated = True
        output.append(line)
    assert mutated, (source_id, atom_name)
    return "\n".join(output) + "\n"


def _write_mutated_fixture(
    temp_dir: Path,
    folder: str,
    component_id: str,
    atom_name: str,
    axis: int,
    delta: float,
):
    cache_dir = temp_dir / folder
    cache_dir.mkdir()
    path = cache_dir / "{}.cif".format(component_id)
    path.write_text(
        _mutate_fixture_atom_coord(component_id, atom_name, axis, delta),
        encoding="utf-8",
    )
    return cache_dir, path


@pytest.mark.parametrize("component_id", REAL_FIXTURE_COMPONENTS)
def test_real_ccd_fixtures_pass_geometry_sanity(component_id):
    spec = CCDProvider(cache_dir=FIXTURES, offline=True).resolve_spec(
        component_id
    )
    sanity = spec.provenance["geometry_sanity"]
    assert sanity["method"] == "heavy_atom_bond_graph_sanity"
    assert sanity["bond_length_ratio_range"] == [0.65, 1.25]
    assert sanity["min_angle_degrees"] == 75.0
    assert sanity["min_three_membered_ring_angle_degrees"] == 50.0
    assert sanity["max_angle_degrees"] == 180.0
    low, high = sanity["observed_bond_length_ratio_range"]
    assert 0.65 <= low <= high <= 1.25
    assert sanity["observed_min_angle_degrees"] >= 75.0
    assert sanity["checked_heavy_bonds"] > 0
    assert sanity["checked_heavy_bond_angles"] > 0
    assert "0.65-1.25x" in sanity["notes"]
    assert "75 degrees" in sanity["notes"]
    json.dumps(spec.provenance, allow_nan=False)
    assert "geometry_sanity" in spec.provenance["notes"]


@pytest.mark.parametrize(
    "shift,expected_substrings",
    [
        (
            3.0,
            (
                "CSO",
                "OD",
                "SG",
                "2.960",
                "expected length",
                "0.65",
                "1.25",
                "malformed or unsupported",
            ),
        ),
        (
            1.0,
            (
                "CSO",
                "CB-SG-OD",
                "67.29",
                "expected angle",
                "75.0",
                "malformed or unsupported",
            ),
        ),
    ],
)
def test_ccd_sidechain_distortions_rejected_without_cache_rewrite(
    temp_dir, shift, expected_substrings
):
    cache_dir, cache_path = _write_mutated_fixture(
        temp_dir,
        "cso_shift_{}".format(str(shift).replace(".", "_")),
        "CSO",
        "OD",
        0,
        shift,
    )
    original = cache_path.read_bytes()
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("CSO")
    message = str(excinfo.value)
    assert message.startswith(
        "CCD component 'CSO' from cached CIF at {}: ".format(cache_path)
    )
    assert "(component 'CSO')" not in message
    for substring in expected_substrings:
        assert substring in message, (substring, message)
    assert cache_path.read_bytes() == original
    assert provider.resolved_ids == ()


@pytest.mark.parametrize("shift", [0.1, 0.2, 0.3])
def test_small_sidechain_shifts_remain_accepted(temp_dir, shift):
    cache_dir, _ = _write_mutated_fixture(
        temp_dir,
        "cso_ok_{}".format(str(shift).replace(".", "_")),
        "CSO",
        "OD",
        0,
        shift,
    )
    spec = CCDProvider(cache_dir=cache_dir, offline=True).resolve_spec("CSO")
    sanity = spec.provenance["geometry_sanity"]
    low, high = sanity["observed_bond_length_ratio_range"]
    assert 0.65 <= low <= high <= 1.25
    assert sanity["observed_min_angle_degrees"] >= 75.0
    assert spec.provenance["max_reconstruction_error_angstrom"] <= 1e-3


def test_oxt_bond_included_when_ideal_coordinates_present(temp_dir):
    cache_dir, cache_path = _write_mutated_fixture(
        temp_dir, "oxt_shift", "CSO", "OXT", 0, 3.0
    )
    original = cache_path.read_bytes()
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("CSO")
    message = str(excinfo.value)
    assert "'C'-'OXT'" in message
    assert "expected length" in message
    assert cache_path.read_bytes() == original


def test_three_membered_ring_angle_allowed_but_acyclic_collapse_rejected():
    side = 1.51
    height = side * math.sqrt(3.0) / 2.0
    atoms = (
        CCDAtom("C1", "C", (0.0, 0.0, 0.0)),
        CCDAtom("C2", "C", (side, 0.0, 0.0)),
        CCDAtom("C3", "C", (side / 2.0, height, 0.0)),
    )
    ring_bonds = (
        CCDBond("C1", "C2"),
        CCDBond("C2", "C3"),
        CCDBond("C3", "C1"),
    )
    stats = _validate_heavy_atom_geometry(
        component_id="TST",
        source_context="unit test",
        atoms=atoms,
        bonds=ring_bonds,
    )
    assert stats["checked_heavy_bonds"] == 3
    assert stats["checked_heavy_bond_angles"] == 3
    assert stats["observed_min_angle_degrees"] == pytest.approx(
        60.0, abs=1e-3
    )
    chain_bonds = (CCDBond("C1", "C2"), CCDBond("C1", "C3"))
    with pytest.raises(ValueError) as excinfo:
        _validate_heavy_atom_geometry(
            component_id="TST",
            source_context="unit test",
            atoms=atoms,
            bonds=chain_bonds,
        )
    message = str(excinfo.value)
    assert "C2-C1-C3" in message
    assert "60.00 degrees" in message
    assert "75.0" in message


# ---------------------------------------------------------------------------
# Concise cached CIF error wording (F10)
# ---------------------------------------------------------------------------


def test_cached_cif_parse_error_wording_is_concise(temp_dir):
    cache_dir = temp_dir / "bad"
    cache_dir.mkdir()
    cache_path = cache_dir / "BAD.cif"
    cache_path.write_text("this is not a cif\n", encoding="utf-8")
    original = cache_path.read_bytes()
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_cached_spec("BAD")
    message = str(excinfo.value)
    assert message.startswith(
        "CCD cached CIF at {} for component 'BAD': ".format(cache_path)
    )
    assert "unexpected token" in message
    assert "CCD CIF cached CIF" not in message
    assert "for component 'BAD' for component 'BAD'" not in message
    assert "(component 'BAD')" not in message
    assert cache_path.read_bytes() == original
    assert provider.resolved_ids == ()


def test_cached_cif_mismatch_error_wording_names_path_and_both_ids(temp_dir):
    cache_dir = temp_dir / "mismatch"
    cache_dir.mkdir()
    cache_path = cache_dir / "TPO.cif"
    cache_path.write_text(
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("TPO")
    message = str(excinfo.value)
    assert message.startswith(
        "CCD cached CIF at {} for component 'TPO'".format(cache_path)
    )
    assert "declares _chem_comp.id 'SEP'" in message
    assert "expected 'TPO'" in message
    assert "CCD CIF cached CIF" not in message
    assert "(component 'TPO')" not in message


def test_cached_conversion_error_has_no_duplicated_component_context():
    provider = CCDProvider(cache_dir=FIXTURES, offline=True)
    with pytest.raises(ValueError) as excinfo:
        provider.resolve_spec("GLY")
    message = str(excinfo.value)
    assert message.startswith(
        "CCD component 'GLY' from cached CIF at {}".format(
            FIXTURES / "GLY.cif"
        )
    )
    assert "chiral CA" in message
    assert "(component 'GLY')" not in message
    assert "for component 'GLY' from cached" not in message


# ---------------------------------------------------------------------------
# Corrupt/missing built-in library error propagation
# ---------------------------------------------------------------------------


@contextmanager
def _temporary_library_data_path(path: Path) -> Iterator[None]:
    original = residue_library.DATA_PATH
    residue_library.DATA_PATH = path
    residue_library._CATALOG = None
    residue_library._SPECS = None
    residue_library._PDB_NAME_MAP = None
    residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()
    residue_catalog_module._BUILTIN_METADATA_CACHE.clear()
    try:
        yield
    finally:
        residue_library.DATA_PATH = original
        residue_library._CATALOG = None
        residue_library._SPECS = None
        residue_library._PDB_NAME_MAP = None
        residue_catalog_module._BUILTIN_PARENT_ATOMS_CACHE.clear()
        residue_catalog_module._BUILTIN_METADATA_CACHE.clear()


@pytest.fixture
def corrupt_library_cases(temp_dir) -> Dict[str, Path]:
    corrupt = temp_dir / "corrupt.json"
    corrupt.write_text("{not valid json", encoding="utf-8")
    wrong_schema = temp_dir / "wrong_schema.json"
    wrong_schema.write_text(
        json.dumps(
            {
                "schema_version": 2,
                "parents": {},
                "methods": {},
                "products": {},
            }
        ),
        encoding="utf-8",
    )
    bad_structure = temp_dir / "bad_structure.json"
    bad_structure.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "parents": [],
                "methods": {},
                "products": {},
            }
        ),
        encoding="utf-8",
    )
    missing = temp_dir / "missing.json"
    return {
        "corrupt": corrupt,
        "wrong_schema": wrong_schema,
        "bad_structure": bad_structure,
        "missing": missing,
    }


@pytest.mark.parametrize("case,error_type,detail", CORRUPT_LIBRARY_CASES)
def test_corrupt_or_missing_library_propagates_from_catalog_lookups(
    corrupt_library_cases, case, error_type, detail
):
    path = corrupt_library_cases[case]
    with _temporary_library_data_path(path):
        catalog = ResidueCatalog()
        lookups = [
            lambda: catalog.resolve_key("S:phosphorylation"),
            lambda: catalog.geometry_for_key("S:phosphorylation"),
            lambda: catalog.pdb_name_for_key("S:phosphorylation"),
            lambda: catalog.chirality_for_key("S:phosphorylation"),
            lambda: catalog.get_residue_spec("S:phosphorylation"),
            lambda: catalog.is_library_key("S:phosphorylation"),
            lambda: catalog.is_alias_key("S:phosphorylation"),
            lambda: catalog.equivalent_standard_key("S:phosphorylation"),
            lambda: catalog.expected_sidechain_atom_names(
                "S:phosphorylation"
            ),
            lambda: catalog.expected_atom_names("S:phosphorylation"),
            lambda: catalog.product_keys(),
            lambda: catalog.parent_keys(),
            lambda: catalog.method_keys(),
            lambda: catalog.list_modified_residues(),
            lambda: catalog.spec_for_pdb_name("Q3G"),
        ]
        for lookup in lookups:
            with pytest.raises(error_type) as excinfo:
                lookup()
            message = str(excinfo.value)
            assert str(path) in message, message
            assert detail.lower() in message.lower(), message
        assert catalog.resolve_key("A") == ("standard", "A")
        assert catalog.pdb_name_for_key("A") == "ALA"
        assert catalog.chirality_for_key("A") == "L"


def test_genuine_unknown_key_keeps_suggestions_and_custom_hint():
    catalog = ResidueCatalog()
    with pytest.raises(ValueError) as excinfo:
        catalog.resolve_key("S:phosphorilation")
    message = str(excinfo.value)
    assert message.startswith("Unknown residue key 'S:phosphorilation':")
    assert "Did you mean" in message
    assert "S:phosphorylation" in message
    assert "custom:<ID>" in message
    assert "custom:MYRES" in message
    with pytest.raises(ValueError) as excinfo:
        catalog.pdb_name_for_key("S:phosphorilation")
    message = str(excinfo.value)
    assert message.startswith("Unknown residue key 'S:phosphorilation':")
    assert "Did you mean" in message
    with pytest.raises(ValueError) as excinfo:
        catalog.get_residue_spec("S:phosphorilation")
    assert str(excinfo.value).startswith(
        "Unknown residue key 'S:phosphorilation':"
    )


def _run_cli(argv):
    stdout = io.StringIO()
    stderr = io.StringIO()
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        code = PCcli.main(list(argv))
    return code, stdout.getvalue(), stderr.getvalue()


@pytest.mark.parametrize(
    "case,detail",
    [
        ("corrupt", "Could not read residue library data"),
        ("missing", "Residue library data file not found"),
    ],
)
def test_cli_commands_report_corrupt_or_missing_library_cleanly(
    temp_dir, corrupt_library_cases, case, detail
):
    library_path = corrupt_library_cases[case]
    pdb_path = temp_dir / "valid.pdb"
    code, _out, err = _run_cli(["build", "-s", "A", "-o", str(pdb_path)])
    assert code == 0, err
    delta_path = temp_dir / "delta.json"
    delta_path.write_text(
        json.dumps(
            {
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
                                "length": 1.46,
                                "angle": 112.0,
                                "dihedral": 180.0,
                            }
                        ],
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    full_path = temp_dir / "full.json"
    full_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": {
                    "FULL": {
                        "pdb_name": "FUL",
                        "parent": "A",
                        "chirality": "L",
                        "atoms": [],
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    with _temporary_library_data_path(library_path):
        cases = [
            (
                [
                    "build",
                    "-s",
                    "S:phosphorylation",
                    "-o",
                    str(temp_dir / "known.pdb"),
                ],
                ("S:phosphorylation",),
            ),
            (
                ["validate", str(pdb_path), "-s", "S:phosphorylation"],
                ("S:phosphorylation",),
            ),
            (["show", "S:phosphorylation"], ()),
            (
                [
                    "build",
                    "-s",
                    "custom:MYLYS",
                    "--residue-file",
                    str(delta_path),
                    "-o",
                    str(temp_dir / "delta.pdb"),
                ],
                (str(delta_path),),
            ),
        ]
        for argv, extra_substrings in cases:
            code, stdout, stderr = _run_cli(argv)
            assert code == 1, (argv, code, stdout, stderr)
            assert stdout == ""
            assert stderr.startswith("error: ")
            assert "Traceback" not in stderr
            assert str(library_path) in stderr
            assert detail in stderr
            for substring in extra_substrings:
                assert substring in stderr, (substring, stderr)
        code, stdout, stderr = _run_cli(
            ["build", "-s", "Z", "-o", str(temp_dir / "unknown.pdb")]
        )
        assert code == 1
        assert stdout == ""
        assert "Traceback" not in stderr
        assert str(library_path) in stderr
        assert detail in stderr
        # Self-contained custom residue definitions stay usable offline from
        # the built-in library.
        code, _stdout, stderr = _run_cli(
            [
                "build",
                "-s",
                "custom:FULL",
                "--residue-file",
                str(full_path),
                "-o",
                str(temp_dir / "full.pdb"),
            ]
        )
        assert code == 0, stderr
        assert (temp_dir / "full.pdb").is_file()
