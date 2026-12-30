"""Round-2 regression tests for validation, CCD provider and library cache fixes.

All fixtures are read-only real wwPDB CCD files under ``tests/ccd_fixtures``;
mutated CIFs, generated PDBs and alternate library JSON files are created
inside auto-cleaned temporary directories under ``tests/``. No network access
is performed (the fetch-path provenance test patches ``urlopen``).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom, DisorderedAtom

from PeptideConstructor import (
    PCcli,
    PeptideBuilder,
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.Geometry import geometry
from PeptideConstructor.residue_library import get_parent_sidechain_atoms
from PeptideConstructor.stereochemistry import has_alternate_stereoisomer
from PeptideConstructor.validation import (
    ValidationReport,
    check_interchain_clashes,
    validate_structure_chains,
    validate_structure_models,
)

TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"
L_SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"
D_SEQUENCE = L_SEQUENCE.lower()
CCD_IDS = ("CSO", "DAL", "HYP", "MLY", "MSE", "SEP", "TPO")


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


def _chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


def _perturb_sidechain_atom(structure, atom_spec, dihedral_delta):
    residue = _chain_residues(structure)[0]
    coordinate = PeptideBuilder.calculateCoordinates(
        residue[atom_spec.refs[0]],
        residue[atom_spec.refs[1]],
        residue[atom_spec.refs[2]],
        atom_spec.length,
        atom_spec.angle,
        atom_spec.dihedral + dihedral_delta,
    )
    residue[atom_spec.name].set_coord(np.asarray(coordinate, dtype=float))


def _atom_spec(atom_specs, name):
    return next(atom_spec for atom_spec in atom_specs if atom_spec.name == name)


def _assert_json_safe(value):
    if value is None or isinstance(value, (str, bool, int)):
        return
    if isinstance(value, float):
        assert math.isfinite(value)
        return
    if isinstance(value, dict):
        assert all(isinstance(key, str) for key in value)
        for item in value.values():
            _assert_json_safe(item)
        return
    if isinstance(value, list):
        for item in value:
            _assert_json_safe(item)
        return
    raise AssertionError(
        "non-JSON-safe value {!r} of type {}".format(
            value, type(value).__name__
        )
    )


def _mutate_fixture_text(
    component_id,
    *,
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
            if mode == "atom" and atom_transform is not None:
                parts = atom_transform(parts)
            elif mode == "bond" and bond_transform is not None:
                parts = bond_transform(parts)
            output.append(" ".join(parts))
            continue
        output.append(line)
    return "\n".join(output) + "\n"


def _write_cache_cif(temp_dir, folder, component_id, text):
    cache_dir = temp_dir / folder
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / "{}.cif".format(component_id)
    path.write_text(text, encoding="utf-8")
    return cache_dir, path


def _fixture_atom_parts(component_id, atom_name):
    text = (FIXTURES / "{}.cif".format(component_id)).read_text(
        encoding="utf-8"
    )
    for line in text.splitlines():
        parts = line.split()
        if (
            len(parts) > 20
            and parts[0] == component_id
            and parts[1] == atom_name
        ):
            return list(parts)
    raise AssertionError("atom row not found")


# ---------------------------------------------------------------------------
# 1. Standard missing side-chain atoms
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "key,atom_name",
    [("A", "CB"), ("a", "CB"), ("K", "NZ"), ("F", "CZ"), ("P", "CD")],
)
def test_standard_missing_sidechain_atoms_report_missing_atom_errors(
    key, atom_name
):
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    residue.detach_child(atom_name)

    report = validate_structure(structure)

    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("missing_atom", 1)]
    assert atom_name in report.errors[0].message
    assert report.warnings == []
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_standard_gly_caps_oxt_and_alias_sidechains_behave_consistently():
    for structure, sequence in (
        (build_peptide("G"), "G"),
        (build_peptide("FYHWP", cap=1), "FYHWP"),
        (build_peptide("A", cap=0), "A"),
        (build_peptide("A", cap=2), "A"),
        (build_peptide("A", cap=3), "A"),
    ):
        assert validate_structure(structure, sequence=sequence).issues == []

    alias = build_peptide(["A", "N:deamidation", "K"])
    alias_sequence = ["A", "N:deamidation", "K"]
    assert (
        validate_structure(alias, sequence=alias_sequence).issues == []
    )
    middle = _chain_residues(alias)[1]
    assert middle.get_resname() == "ASP"
    middle.detach_child("CG")
    report = validate_structure(alias, sequence=alias_sequence)
    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("missing_atom", 2)]
    assert "CG" in report.errors[0].message
    assert report.warnings == []


def test_standard_nonfinite_sidechain_reported_once_without_extra_warnings():
    structure = build_peptide("F")
    _chain_residues(structure)[0]["CZ"].set_coord(
        np.asarray([np.nan, 0.0, 0.0], dtype=np.float32)
    )

    report = validate_structure(structure)

    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("non_finite_coordinate", 1)]
    assert report.warnings == []


def test_standard_missing_sidechain_is_skipped_gracefully_without_data(
    monkeypatch, temp_dir
):
    structure = build_peptide("A")
    _chain_residues(structure)[0].detach_child("CB")

    missing = temp_dir / "missing_library.json"
    monkeypatch.setattr(residue_library, "DATA_PATH", missing)
    missing_report = validate_structure(structure)
    assert missing_report.ok
    assert missing_report.issues == []

    corrupt = temp_dir / "corrupt_library.json"
    corrupt.write_text("{not valid json", encoding="utf-8")
    monkeypatch.setattr(residue_library, "DATA_PATH", corrupt)
    corrupt_report = validate_structure(structure)
    assert corrupt_report.ok
    assert corrupt_report.issues == []


# ---------------------------------------------------------------------------
# 2. Parameter validation at all validation entrypoints
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "kwargs,parameter",
    [
        ({"bond_tolerance": float("nan")}, "bond_tolerance"),
        ({"bond_tolerance": float("inf")}, "bond_tolerance"),
        ({"bond_tolerance": -0.01}, "bond_tolerance"),
        ({"bond_tolerance": True}, "bond_tolerance"),
        ({"bond_tolerance": "0.05"}, "bond_tolerance"),
        ({"bond_tolerance": None}, "bond_tolerance"),
        ({"angle_tolerance": float("nan")}, "angle_tolerance"),
        ({"angle_tolerance": -1.0}, "angle_tolerance"),
        ({"angle_tolerance": True}, "angle_tolerance"),
        ({"angle_tolerance": "5"}, "angle_tolerance"),
        ({"angle_tolerance": None}, "angle_tolerance"),
        ({"omega_tolerance": float("nan")}, "omega_tolerance"),
        ({"omega_tolerance": -1.0}, "omega_tolerance"),
        ({"omega_tolerance": True}, "omega_tolerance"),
        ({"omega_tolerance": None}, "omega_tolerance"),
        ({"clash_cutoff": 0}, "clash_cutoff"),
        ({"clash_cutoff": -1.0}, "clash_cutoff"),
        ({"clash_cutoff": float("nan")}, "clash_cutoff"),
        ({"clash_cutoff": float("inf")}, "clash_cutoff"),
        ({"clash_cutoff": True}, "clash_cutoff"),
        ({"clash_cutoff": "1.8"}, "clash_cutoff"),
        ({"clash_cutoff": None}, "clash_cutoff"),
        ({"check_clashes": 0}, "check_clashes"),
        ({"check_clashes": 1}, "check_clashes"),
        ({"check_clashes": "yes"}, "check_clashes"),
        ({"check_clashes": None}, "check_clashes"),
        ({"strict": 0}, "strict"),
        ({"strict": "yes"}, "strict"),
        ({"strict": None}, "strict"),
    ],
)
def test_validate_structure_rejects_invalid_parameters(kwargs, parameter):
    structure = build_peptide("AK")
    with pytest.raises(ValueError) as excinfo:
        validate_structure(structure, **kwargs)
    message = str(excinfo.value)
    assert parameter in message
    assert isinstance(excinfo.value, ValueError)


def test_validate_structure_allows_zero_tolerances_and_positive_cutoff():
    structure = build_peptide("AK")
    for kwargs in (
        {"bond_tolerance": 0},
        {"bond_tolerance": 0.0},
        {"angle_tolerance": 0},
        {"angle_tolerance": 0.0},
        {"omega_tolerance": 0},
        {"omega_tolerance": 0.0},
        {"clash_cutoff": 0.1},
        {"check_clashes": True},
        {"strict": False},
    ):
        report = validate_structure(structure, **kwargs)
        assert isinstance(report, ValidationReport)


def test_other_validation_entrypoints_validate_parameters():
    structure = build_peptide("AK")
    invalid_calls = [
        (
            lambda: validate_structure_models(
                structure, bond_tolerance=float("nan")
            ),
            "bond_tolerance",
        ),
        (
            lambda: validate_structure_models(
                structure, angle_tolerance=-1
            ),
            "angle_tolerance",
        ),
        (
            lambda: validate_structure_models(
                structure, omega_tolerance=float("inf")
            ),
            "omega_tolerance",
        ),
        (
            lambda: validate_structure_models(structure, clash_cutoff=0),
            "clash_cutoff",
        ),
        (
            lambda: validate_structure_models(structure, check_clashes="yes"),
            "check_clashes",
        ),
        (
            lambda: validate_structure_models(
                structure, model_ids=[], angle_tolerance=float("nan")
            ),
            "angle_tolerance",
        ),
        (
            lambda: validate_structure_chains(
                structure, bond_tolerance="0.05"
            ),
            "bond_tolerance",
        ),
        (
            lambda: validate_structure_chains(
                structure, angle_tolerance=float("nan")
            ),
            "angle_tolerance",
        ),
        (
            lambda: validate_structure_chains(
                structure, omega_tolerance=-1
            ),
            "omega_tolerance",
        ),
        (
            lambda: validate_structure_chains(structure, clash_cutoff=0),
            "clash_cutoff",
        ),
        (
            lambda: validate_structure_chains(structure, check_clashes=0),
            "check_clashes",
        ),
        (
            lambda: validate_structure_chains(
                structure, chain_ids=[], check_clashes="x"
            ),
            "check_clashes",
        ),
        (
            lambda: check_interchain_clashes(structure, clash_cutoff=0),
            "clash_cutoff",
        ),
        (
            lambda: check_interchain_clashes(
                structure, clash_cutoff=float("nan")
            ),
            "clash_cutoff",
        ),
        (
            lambda: check_interchain_clashes(structure, clash_cutoff=-1.0),
            "clash_cutoff",
        ),
        (
            lambda: check_interchain_clashes(structure, clash_cutoff="1.8"),
            "clash_cutoff",
        ),
        (
            lambda: check_interchain_clashes(structure, clash_cutoff=True),
            "clash_cutoff",
        ),
        (
            lambda: check_interchain_clashes(structure, clash_cutoff=None),
            "clash_cutoff",
        ),
    ]
    for call, parameter in invalid_calls:
        with pytest.raises(ValueError) as excinfo:
            call()
        assert parameter in str(excinfo.value)


def test_validated_parameters_propagate_to_models_and_chains_helpers():
    structure = build_peptide("ACDE")
    residue = _chain_residues(structure)[0]
    # Place residue 1 CB 1.5 A from its N (intra-residue 1-3 clash) and
    # residue 3 CB 0.5 A from that CB (inter-residue clash).
    cb_coord = np.asarray(residue["N"].coord, dtype=float) + np.asarray(
        [1.5, 0.0, 0.0]
    )
    residue["CB"].set_coord(cb_coord)
    _chain_residues(structure)[2]["CB"].set_coord(
        cb_coord + np.asarray([0.0, 0.5, 0.0])
    )

    default = validate_structure(
        structure, sequence="ACDE", check_clashes=True
    )
    assert any(issue.code == "intra_residue_clash" for issue in default.issues)
    assert any(issue.code == "clash" for issue in default.issues)

    disabled = validate_structure(
        structure, sequence="ACDE", check_clashes=False
    )
    assert not any(
        issue.code in ("clash", "intra_residue_clash")
        for issue in disabled.issues
    )

    small_cutoff = validate_structure(
        structure, sequence="ACDE", clash_cutoff=0.1
    )
    assert not any(
        issue.code in ("clash", "intra_residue_clash")
        for issue in small_cutoff.issues
    )

    for reports in (
        validate_structure_models(
            structure,
            sequence="ACDE",
            model_ids=[0],
            check_clashes=True,
        ),
        validate_structure_chains(
            structure, sequences={"A": "ACDE"}, check_clashes=True
        ),
    ):
        report = next(iter(reports.values()))
        assert report.to_dict() == default.to_dict()

    models_disabled = validate_structure_models(
        structure,
        sequence="ACDE",
        model_ids=[0],
        check_clashes=False,
    )[0]
    chains_disabled = validate_structure_chains(
        structure, sequences={"A": "ACDE"}, check_clashes=False
    )["A"]
    for report in (models_disabled, chains_disabled):
        assert not any(
            issue.code in ("clash", "intra_residue_clash")
            for issue in report.issues
        )

    models_small = validate_structure_models(
        structure,
        sequence="ACDE",
        model_ids=[0],
        clash_cutoff=0.1,
    )[0]
    chains_small = validate_structure_chains(
        structure, sequences={"A": "ACDE"}, clash_cutoff=0.1
    )["A"]
    for report in (models_small, chains_small):
        assert not any(
            issue.code in ("clash", "intra_residue_clash")
            for issue in report.issues
        )


# ---------------------------------------------------------------------------
# 3. Sibling bond angles, OXT geometry and intra-residue clashes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "key,atom_name,expected_message,minimum_deviation",
    [
        ("T", "CG2", "Angle OG1-CB-CG2 deviates from the reference value", 20.0),
        ("R", "NH2", "Angle NH1-CZ-NH2 deviates from the reference value", 20.0),
        (
            "K:fluorination",
            "F1",
            "Angle CG-CB-F1 deviates from the reference value",
            20.0,
        ),
    ],
)
def test_sibling_bond_angle_detection(
    key, atom_name, expected_message, minimum_deviation
):
    if ":" in key:
        atom_specs = residue_library.get_residue_spec(key).atoms
    else:
        atom_specs = get_parent_sidechain_atoms(key)
    atom_spec = _atom_spec(atom_specs, atom_name)

    clean = build_peptide([key])
    assert validate_structure(clean, sequence=[key]).issues == []

    structure = build_peptide([key])
    _perturb_sidechain_atom(structure, atom_spec, 180.0)
    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    sibling_warnings = [
        issue
        for issue in report.warnings
        if issue.code == "bond_angle" and issue.message == expected_message
    ]
    assert len(sibling_warnings) == 1
    warning = sibling_warnings[0]
    assert warning.residue_id == 1
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert abs(warning.value - warning.expected) > minimum_deviation
    assert json.dumps(report.to_dict(), allow_nan=False)

    tolerant = validate_structure(
        structure, sequence=[key], angle_tolerance=180.0
    )
    assert not any(
        issue.code == "bond_angle" for issue in tolerant.issues
    )


def test_lowercase_d_standard_sibling_angle_reference_is_mirror_invariant():
    atom_spec = _atom_spec(get_parent_sidechain_atoms("t"), "CG2")
    structure = build_peptide(["t"])
    _perturb_sidechain_atom(structure, atom_spec, 180.0)
    report = validate_structure(structure, sequence=["t"])
    messages = {
        issue.message
        for issue in report.warnings
        if issue.code == "bond_angle"
    }
    assert "Angle OG1-CB-CG2 deviates from the reference value" in messages


def test_oxt_geometry_length_and_angle_and_graceful_skips():
    clean = build_peptide("A", cap=0)
    assert validate_structure(clean, sequence="A").issues == []

    moved = build_peptide("A", cap=0)
    residue = _chain_residues(moved)[0]
    residue["OXT"].set_coord(residue["OXT"].coord + np.asarray([1.0, 0.0, 0.0]))
    report = validate_structure(moved, sequence="A")
    assert report.ok
    assert report.errors == []
    length_warnings = [
        issue
        for issue in report.warnings
        if issue.code == "bond_length"
        and issue.message == "Bond C-OXT deviates from the reference length"
    ]
    angle_warnings = [
        issue
        for issue in report.warnings
        if issue.code == "bond_angle"
        and issue.message == "Angle CA-C-OXT deviates from the reference value"
    ]
    assert len(length_warnings) == 1
    assert len(angle_warnings) == 1
    assert length_warnings[0].residue_id == 1
    assert length_warnings[0].expected == pytest.approx(1.23)
    assert length_warnings[0].value != pytest.approx(1.23)
    assert angle_warnings[0].residue_id == 1
    assert angle_warnings[0].expected == pytest.approx(
        geometry("A").CA_C_O_angle
    )
    assert abs(angle_warnings[0].value - angle_warnings[0].expected) > 1.0
    assert json.dumps(report.to_dict(), allow_nan=False)

    tolerant = validate_structure(
        moved, sequence="A", bond_tolerance=2.0, angle_tolerance=180.0
    )
    assert not any(
        issue.message in (
            "Bond C-OXT deviates from the reference length",
            "Angle CA-C-OXT deviates from the reference value",
        )
        for issue in tolerant.issues
    )

    nonfinite = build_peptide("A", cap=0)
    _chain_residues(nonfinite)[0]["OXT"].set_coord(
        np.asarray([np.inf, 0.0, 0.0], dtype=np.float32)
    )
    nonfinite_report = validate_structure(nonfinite, sequence="A")
    assert [
        (issue.code, issue.residue_id) for issue in nonfinite_report.errors
    ] == [("non_finite_coordinate", 1)]
    assert not any(
        issue.message in (
            "Bond C-OXT deviates from the reference length",
            "Angle CA-C-OXT deviates from the reference value",
        )
        for issue in nonfinite_report.issues
    )

    missing_oxygen = build_peptide("A", cap=0)
    _chain_residues(missing_oxygen)[0].detach_child("O")
    missing_report = validate_structure(missing_oxygen, sequence="A")
    assert [
        (issue.code, issue.residue_id) for issue in missing_report.errors
    ] == [("missing_atom", 1)]
    assert not any(
        issue.message in (
            "Bond C-OXT deviates from the reference length",
            "Angle CA-C-OXT deviates from the reference value",
        )
        for issue in missing_report.issues
    )

    # Library residues with a terminal OXT are checked with the same rules.
    library = build_peptide(["S:phosphorylation"])
    assert validate_structure(library, sequence=["S:phosphorylation"]).issues == []
    library_residue = _chain_residues(library)[0]
    library_residue["OXT"].set_coord(
        library_residue["OXT"].coord + np.asarray([1.0, 0.0, 0.0])
    )
    library_report = validate_structure(
        library, sequence=["S:phosphorylation"]
    )
    assert any(
        issue.message == "Bond C-OXT deviates from the reference length"
        for issue in library_report.warnings
    )
    assert any(
        issue.message == "Angle CA-C-OXT deviates from the reference value"
        for issue in library_report.warnings
    )


def test_intra_residue_clash_detects_1_3_overlap_and_respects_flags():
    structure = build_peptide("A")
    residue = _chain_residues(structure)[0]
    residue["CB"].set_coord(np.asarray(residue["N"].coord, dtype=float))

    report = validate_structure(structure, sequence="A")
    assert report.ok
    assert report.errors == []
    clashes = [
        issue
        for issue in report.warnings
        if issue.code == "intra_residue_clash"
    ]
    assert len(clashes) == 1
    clash = clashes[0]
    assert clash.residue_id == 1
    assert "CB" in clash.message and "N" in clash.message
    assert clash.value == pytest.approx(0.0, abs=1e-6)
    assert clash.expected == pytest.approx(1.8)
    assert type(clash.value) is float
    assert type(clash.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)

    assert not any(
        issue.code == "intra_residue_clash"
        for issue in validate_structure(
            structure, sequence="A", check_clashes=False
        ).issues
    )

    offset = build_peptide("A")
    offset_residue = _chain_residues(offset)[0]
    offset_residue["CB"].set_coord(
        np.asarray(offset_residue["N"].coord, dtype=float)
        + np.asarray([1.5, 0.0, 0.0])
    )
    assert any(
        issue.code == "intra_residue_clash"
        for issue in validate_structure(offset, sequence="A").issues
    )
    assert not any(
        issue.code == "intra_residue_clash"
        for issue in validate_structure(
            offset, sequence="A", clash_cutoff=1.0
        ).issues
    )


def test_intra_residue_clash_ignores_hydrogens_and_uses_selected_altloc():
    hydrogenated = build_peptide("A")
    residue = _chain_residues(hydrogenated)[0]
    residue.add(
        Atom(
            "H",
            residue["CB"].coord.copy(),
            0.0,
            1.0,
            " ",
            " H",
            0,
            "H",
        )
    )
    assert validate_structure(hydrogenated, sequence="A").issues == []

    altloc = build_peptide("A")
    residue = _chain_residues(altloc)[0]
    original_cb = residue["CB"].coord.copy()
    oxygen_coord = residue["O"].coord.copy()
    residue.detach_child("CB")
    disordered = DisorderedAtom("CB")
    alt_a = Atom("CB", original_cb, 0.0, 0.6, "A", " CB", 0, "C")
    alt_b = Atom("CB", oxygen_coord, 0.0, 0.4, "B", " CB", 0, "C")
    residue.add(disordered)
    disordered.disordered_add(alt_a)
    disordered.disordered_add(alt_b)
    disordered.disordered_select("A")
    assert validate_structure(altloc, sequence="A").issues == []

    disordered.disordered_select("B")
    report = validate_structure(altloc, sequence="A")
    clashes = [
        issue
        for issue in report.warnings
        if issue.code == "intra_residue_clash"
    ]
    assert clashes
    assert any(
        "CB" in issue.message and "O" in issue.message
        and issue.value == pytest.approx(0.0, abs=1e-6)
        for issue in clashes
    )


def test_clean_standard_l_d_caps_and_pdb_roundtrips_zero_issues(temp_dir):
    for sequence in (L_SEQUENCE, D_SEQUENCE):
        built = build_peptide(sequence)
        assert validate_structure(built, sequence=sequence).issues == []

    for cap in (0, 1, 2, 3):
        capped = build_peptide("FYHWP", cap=cap)
        assert validate_structure(capped, sequence="FYHWP").issues == []

    parser = PDBParser(QUIET=True)
    writer = PDBIO()
    for sequence in (L_SEQUENCE, D_SEQUENCE):
        structure = build_peptide(sequence)
        path = temp_dir / "roundtrip_{}_{}.pdb".format(
            "L" if sequence[0].isupper() else "D", len(sequence)
        )
        writer.set_structure(structure)
        writer.save(str(path))
        loaded = parser.get_structure("roundtrip", str(path))
        report = validate_structure(loaded, sequence=sequence)
        assert report.ok, report.summary()
        assert report.issues == [], report.summary()


def test_clean_all_library_products_and_benzylation_ring_closure():
    product_keys = residue_library.product_keys()
    assert len(product_keys) == 390
    bad = []
    for key in product_keys:
        structure = build_peptide([key])
        report = validate_structure(structure, sequence=[key])
        if report.issues:
            bad.append(
                (key, [(issue.code, issue.message) for issue in report.issues])
            )
    assert bad == []

    # Breaking the implicit benzyl ring closure C2-C7 changes sibling ring
    # angles; C2-C7 itself is treated as bonded, not as an intra clash.
    benzyl_spec = residue_library.get_residue_spec("K:benzylation")
    structure = build_peptide(["K:benzylation"])
    _perturb_sidechain_atom(
        structure, _atom_spec(benzyl_spec.atoms, "C7"), 60.0
    )
    report = validate_structure(structure, sequence=["K:benzylation"])
    assert report.ok
    assert any(
        issue.code == "bond_angle" and issue.message.startswith("Angle ")
        for issue in report.warnings
    )
    assert not any(
        issue.code == "intra_residue_clash"
        and "C2" in issue.message
        and "C7" in issue.message
        for issue in report.warnings
    )


def test_clean_ccd_fixtures_and_stereo_alternates():
    for component_id in CCD_IDS:
        catalog = ResidueCatalog(
            ccd_provider=CCDProvider(cache_dir=FIXTURES, offline=True)
        )
        sequence = ["A", "ccd:" + component_id, "K"]
        structure = build_peptide(sequence, catalog=catalog)
        report = validate_structure(
            structure, sequence=sequence, catalog=catalog
        )
        assert report.ok, (component_id, report.summary())
        assert report.issues == [], (component_id, report.summary())

    alternate_keys = [
        key
        for key in residue_library.product_keys()
        if has_alternate_stereoisomer(key)
    ]
    assert len(alternate_keys) == 94
    for key in alternate_keys:
        structure = build_peptide([key], stereoisomers={0: "alternate"})
        report = validate_structure(structure, sequence=[key])
        assert report.ok, (key, report.summary())
        assert report.issues == [], (key, report.summary())


# ---------------------------------------------------------------------------
# 4-6. CCD provider alignment/degeneracy, cache path and provenance
# ---------------------------------------------------------------------------


def test_ccd_real_fixtures_pass_alignment_threshold_and_record_provenance():
    provider = CCDProvider(cache_dir=FIXTURES, offline=True)
    for component_id in CCD_IDS:
        spec = provider.resolve_spec(component_id)
        backbone_policy = spec.provenance["backbone_policy"]
        assert backbone_policy["max_kabsch_rmsd_angstrom"] == 0.25
        assert 0.0 < backbone_policy["kabsch_rmsd_angstrom"] <= 0.25
        assert spec.provenance["retrieved_at_source"] == "cache_file_mtime"
        _assert_json_safe(spec.provenance)
        json.dumps(spec.provenance, allow_nan=False)


def test_ccd_rejects_shifted_degenerate_and_collinear_backbones(
    temp_dir,
):
    def assert_rejected(
        folder, transform, expected_substrings
    ):
        text = _mutate_fixture_text("SEP", atom_transform=transform)
        cache_dir, cache_path = _write_cache_cif(
            temp_dir, folder, "SEP", text
        )
        original_bytes = cache_path.read_bytes()
        provider = CCDProvider(cache_dir=cache_dir, offline=True)
        with pytest.raises(ValueError) as excinfo:
            provider.resolve_spec("SEP")
        message = str(excinfo.value)
        assert "SEP" in message
        assert str(cache_path) in message
        for substring in expected_substrings:
            assert substring in message
        assert cache_path.read_bytes() == original_bytes
        assert provider.resolved_ids == ()

    def shift_n(parts):
        if parts[0] == "SEP" and parts[1] == "N":
            parts = list(parts)
            parts[15] = "{:.3f}".format(float(parts[15]) + 5.0)
        return parts

    assert_rejected(
        "shifted_n",
        shift_n,
        ("distorted", "RMSD", "maximum allowed"),
    )

    n_parts = _fixture_atom_parts("SEP", "N")

    def ca_equals_n(parts):
        if parts[0] == "SEP" and parts[1] == "CA":
            parts = list(parts)
            parts[15], parts[16], parts[17] = (
                n_parts[15],
                n_parts[16],
                n_parts[17],
            )
        return parts

    assert_rejected(
        "ca_equals_n",
        ca_equals_n,
        ("degenerate", "N-CA"),
    )

    ca_parts = _fixture_atom_parts("SEP", "CA")
    c_parts = _fixture_atom_parts("SEP", "C")
    collinear = [
        2.0 * float(ca_parts[index]) - float(c_parts[index])
        for index in (15, 16, 17)
    ]

    def make_collinear(parts):
        if parts[0] == "SEP" and parts[1] == "N":
            parts = list(parts)
            parts[15], parts[16], parts[17] = [
                "{:.3f}".format(value) for value in collinear
            ]
        return parts

    assert_rejected(
        "collinear",
        make_collinear,
        ("degenerate", "collinear"),
    )


def test_ccd_translation_invariance_accepts_translated_component(temp_dir):
    original = CCDProvider(cache_dir=FIXTURES, offline=True).resolve_spec("SEP")

    def translate(parts):
        parts = list(parts)
        for index, delta in (
            (12, 3.0),
            (13, -2.0),
            (14, 1.0),
            (15, 3.0),
            (16, -2.0),
            (17, 1.0),
        ):
            parts[index] = "{:.3f}".format(float(parts[index]) + delta)
        return parts

    text = _mutate_fixture_text("SEP", atom_transform=translate)
    cache_dir, _ = _write_cache_cif(temp_dir, "translated", "SEP", text)
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    spec = provider.resolve_spec("SEP")

    assert spec.chirality == "L"
    assert spec.parent == "A"
    assert spec.provenance["cache_status"] == "cache_hit"
    assert (
        0.0
        < spec.provenance["backbone_policy"]["kabsch_rmsd_angstrom"]
        <= 0.25
    )
    assert (
        spec.provenance["backbone_policy"]["kabsch_rmsd_angstrom"]
        == pytest.approx(
            original.provenance["backbone_policy"]["kabsch_rmsd_angstrom"],
            abs=2e-3,
        )
    )
    catalog = ResidueCatalog(ccd_provider=provider)
    built = build_peptide(["A", "ccd:SEP", "K"], catalog=catalog)
    report = validate_structure(
        built, sequence=["A", "ccd:SEP", "K"], catalog=catalog
    )
    assert report.ok
    assert report.issues == []


def test_ccd_cache_path_must_be_a_directory_for_provider_and_cli(
    temp_dir, capsys
):
    file_path = temp_dir / "ccd_cache_file"
    file_path.write_text("not a directory", encoding="utf-8")
    for offline in (True, False):
        with pytest.raises(ValueError) as excinfo:
            CCDProvider(cache_dir=file_path, offline=offline)
        message = str(excinfo.value)
        assert "CCD cache path" in message
        assert str(file_path) in message
        assert "not a directory" in message

    missing = temp_dir / "missing_cache"
    provider = CCDProvider(cache_dir=missing, offline=True)
    assert provider.list_cached_ids() == []
    with pytest.raises(FileNotFoundError):
        provider.resolve_spec("SEP")
    assert not missing.exists()

    existing = temp_dir / "existing_cache"
    existing.mkdir()
    assert CCDProvider(cache_dir=existing, offline=True).list_cached_ids() == []

    try:
        code = PCcli.main(["list", "--ccd-cache", str(file_path)])
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 1
    captured = capsys.readouterr()
    assert code == 1
    assert captured.out == ""
    assert captured.err.startswith("error: ")
    assert "not a directory" in captured.err
    assert str(file_path) in captured.err
    assert "Traceback" not in captured.err


class _FakeResponse:
    def __init__(self, data, status=200):
        self._data = data
        self.status = status

    def read(self):
        return self._data

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        return False


def test_ccd_cache_hit_uses_file_mtime_and_fetch_uses_fetch_time(
    temp_dir, monkeypatch
):
    cache_dir, cache_path = _write_cache_cif(
        temp_dir,
        "mtime_cache",
        "SEP",
        (FIXTURES / "SEP.cif").read_text(encoding="utf-8"),
    )
    known_mtime = 1704164645.0  # 2024-01-02T03:04:05Z
    os.utime(cache_path, (known_mtime, known_mtime))
    expected_at = datetime.fromtimestamp(
        os.stat(cache_path).st_mtime, tz=timezone.utc
    ).strftime("%Y-%m-%dT%H:%M:%SZ")
    provider = CCDProvider(cache_dir=cache_dir, offline=True)
    spec = provider.resolve_spec("SEP")
    provenance = spec.provenance
    assert provenance["cache_status"] == "cache_hit"
    assert provenance["retrieved_at"] == expected_at
    assert provenance["retrieved_date"] == expected_at[:10]
    assert provenance["retrieved_at_source"] == "cache_file_mtime"
    component = provider.load_component("SEP")
    assert component.retrieved_at == expected_at
    assert component.retrieved_date == expected_at[:10]
    _assert_json_safe(provenance)

    # A real fixture cache hit also reports its file mtime, not "now".
    fixture_path = FIXTURES / "SEP.cif"
    fixture_expected = datetime.fromtimestamp(
        os.stat(fixture_path).st_mtime, tz=timezone.utc
    ).strftime("%Y-%m-%dT%H:%M:%SZ")
    fixture_spec = CCDProvider(
        cache_dir=FIXTURES, offline=True
    ).resolve_spec("SEP")
    assert fixture_spec.provenance["retrieved_at"] == fixture_expected
    assert (
        fixture_spec.provenance["retrieved_at_source"]
        == "cache_file_mtime"
    )

    raw = (FIXTURES / "SEP.cif").read_bytes()

    def fake_urlopen(request, timeout=None):
        return _FakeResponse(raw)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    fetch_dir = temp_dir / "fetch_cache"
    start = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetched_spec = CCDProvider(
        cache_dir=fetch_dir, offline=False
    ).resolve_spec("SEP")
    end = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetched = fetched_spec.provenance
    assert fetched["cache_status"] == "fetched"
    assert fetched["retrieved_at_source"] == "fetch_time"
    assert start <= fetched["retrieved_at"] <= end
    assert fetched["retrieved_date"] == fetched["retrieved_at"][:10]
    assert (fetch_dir / "SEP.cif").read_bytes() == raw
    _assert_json_safe(fetched)


# ---------------------------------------------------------------------------
# 7-8. Library cache consistency and stale CCD-provider message
# ---------------------------------------------------------------------------


def test_library_cache_and_metadata_switch_with_data_path(
    temp_dir, monkeypatch
):
    original_path = Path(residue_library.DATA_PATH)
    original_bytes = original_path.read_bytes()
    original_sha = hashlib.sha256(original_bytes).hexdigest()

    data = json.loads(original_bytes.decode("utf-8"))
    alternate = {
        "schema_version": 1,
        "generated_at": "alternate-test",
        "sources": {"test": "alternate"},
        "parents": data["parents"],
        "methods": data["methods"],
        "products": dict(list(data["products"].items())[:1]),
    }
    alternate["parents"] = dict(data["parents"])
    alternate["parents"]["A"] = dict(data["parents"]["A"])
    alternate["parents"]["A"]["sidechain_atoms"] = [
        dict(atom) for atom in data["parents"]["A"]["sidechain_atoms"]
    ]
    alternate["parents"]["A"]["sidechain_atoms"][0]["length"] = 1.6
    alternate_path = temp_dir / "alternate_library.json"
    alternate_path.write_text(json.dumps(alternate), encoding="utf-8")
    alternate_sha = hashlib.sha256(alternate_path.read_bytes()).hexdigest()

    missing_path = temp_dir / "missing_library.json"
    corrupt_path = temp_dir / "corrupt_library.json"
    corrupt_path.write_text("{not valid json", encoding="utf-8")

    try:
        first = residue_library.load_catalog()
        assert residue_library.load_catalog() is first
        assert len(residue_library.product_keys()) == 390
        assert get_parent_sidechain_atoms("A")[0].length == pytest.approx(1.52)

        # Switching DATA_PATH without clearing caches reloads everything.
        monkeypatch.setattr(
            residue_library, "DATA_PATH", alternate_path
        )
        second = residue_library.load_catalog()
        assert second is not first
        assert residue_library.load_catalog() is second
        assert residue_library.product_keys() == ("C:methylation",)
        assert len(residue_library.list_modified_residues()) == 1
        assert get_parent_sidechain_atoms("A")[0].length == pytest.approx(1.6)

        info = ResidueCatalog().catalog_info()
        assert info["sources"]["builtin_data"] == str(alternate_path)
        assert info["sha256"] == alternate_sha
        assert info["sources"]["builtin_sha256"] == alternate_sha
        assert info["generated_at"] == "alternate-test"
        assert info["builtin_counts"] == {
            "parents": 39,
            "methods": 20,
            "products": 1,
            "novel": 1,
            "aliases": 0,
        }
        assert json.loads(json.dumps(info, allow_nan=False)) == info

        # Missing new path: clear errors, no stale counts or mixed metadata.
        monkeypatch.setattr(residue_library, "DATA_PATH", missing_path)
        with pytest.raises(FileNotFoundError) as excinfo:
            residue_library.load_catalog()
        assert str(missing_path) in str(excinfo.value)
        with pytest.raises(FileNotFoundError) as excinfo:
            ResidueCatalog().catalog_info()
        assert str(missing_path) in str(excinfo.value)

        # Corrupt new path: clear errors, no stale counts or mixed metadata.
        monkeypatch.setattr(residue_library, "DATA_PATH", corrupt_path)
        with pytest.raises(ValueError) as excinfo:
            residue_library.load_catalog()
        assert str(corrupt_path) in str(excinfo.value)
        assert "Could not read residue library data" in str(excinfo.value)
        with pytest.raises(ValueError) as excinfo:
            ResidueCatalog().catalog_info()
        assert str(corrupt_path) in str(excinfo.value)
        assert "Could not read built-in residue library data" in str(
            excinfo.value
        )

        # Restoring the original path restores counts, metadata and parents.
        monkeypatch.setattr(residue_library, "DATA_PATH", original_path)
        assert len(residue_library.product_keys()) == 390
        assert get_parent_sidechain_atoms("A")[0].length == pytest.approx(1.52)
        restored = ResidueCatalog().catalog_info()
        assert restored["sources"]["builtin_data"] == str(original_path)
        assert restored["sha256"] == original_sha
        assert restored["builtin_counts"] == {
            "parents": 39,
            "methods": 20,
            "products": 390,
            "novel": 384,
            "aliases": 6,
        }
    finally:
        monkeypatch.setattr(residue_library, "DATA_PATH", original_path)
        residue_library.load_catalog()


def test_library_none_cache_monkeypatch_seam_is_respected(
    monkeypatch, temp_dir
):
    original_path = Path(residue_library.DATA_PATH)
    missing_path = temp_dir / "missing.json"
    monkeypatch.setattr(residue_library, "DATA_PATH", missing_path)
    monkeypatch.setattr(residue_library, "_CATALOG", None)
    monkeypatch.setattr(residue_library, "_SPECS", None)
    monkeypatch.setattr(residue_library, "_PDB_NAME_MAP", None)
    with pytest.raises(FileNotFoundError):
        residue_library.load_catalog()

    monkeypatch.setattr(residue_library, "DATA_PATH", original_path)
    loaded = residue_library.load_catalog()
    assert len(loaded["products"]) == 390
    assert residue_library.load_catalog() is loaded

    monkeypatch.setattr(residue_library, "_CATALOG", None)
    monkeypatch.setattr(residue_library, "_SPECS", None)
    monkeypatch.setattr(residue_library, "_PDB_NAME_MAP", None)
    reloaded = residue_library.load_catalog()
    assert reloaded is not loaded
    assert len(reloaded["products"]) == 390


def test_ccd_provider_missing_message_reflects_current_cli_options():
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog().resolve_key("ccd:SEP")
    message = str(excinfo.value)
    assert "ccd:SEP" in message
    assert "CCDProvider" in message
    assert "ccd_provider" in message
    assert "CLI: pass --ccd-cache DIR" in message
    assert "omit --ccd-offline to allow fetching" in message
    assert "--ccd-cache" in message
    assert "--ccd-offline" in message
    assert "once CCD integration is enabled" not in message
