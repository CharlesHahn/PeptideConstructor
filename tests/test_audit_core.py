"""Regression tests for audit-confirmed validation and API defects."""

import json
import math
import tempfile
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser

from PeptideConstructor import (
    PCcli,
    PeptideBuilder,
    append_residues,
    build_peptide,
    seq2pep,
    validate_structure,
)
from PeptideConstructor.validation import PeptideValidationError


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(Path(__file__).parent)) as directory:
        yield Path(directory)


def run_cli(argv, capsys):
    try:
        code = PCcli.main(list(argv))
    except SystemExit as exc:
        if exc.code is None:
            code = 0
        elif isinstance(exc.code, int):
            code = exc.code
        else:
            code = 1
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id].child_list)


def structure_signature(structure, model_id=0, chain_id="A"):
    return [
        (
            residue.get_resname(),
            tuple(
                (atom.get_name(), tuple(float(x) for x in atom.coord))
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain_residues(structure, model_id, chain_id)
    ]


def save_pdb(structure, path):
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(path))
    return path


# ---------------------------------------------------------------------------
# 1. JSON-safe built-in numeric issue values
# ---------------------------------------------------------------------------


def test_chirality_issue_values_are_builtin_float_and_json_safe():
    report = validate_structure(build_peptide("AK"), sequence="ak")

    assert not report.ok
    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ] * 2
    for issue in report.errors:
        assert issue.value is not None
        assert type(issue.value) is float
        assert math.isfinite(issue.value)

    payload = report.to_dict()
    assert payload["ok"] is False
    assert payload["errors"] == 2
    assert payload["warnings"] == 0
    assert all(type(issue["value"]) is float for issue in payload["issues"])
    encoded = json.dumps(payload, allow_nan=False)
    assert json.loads(encoded)["errors"] == 2


def test_token_list_chirality_issue_values_are_builtin_float_and_json_safe():
    report = validate_structure(
        build_peptide("AK"), sequence=["a", "k"]
    )

    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ] * 2
    assert all(type(issue.value) is float for issue in report.errors)
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_all_issue_numeric_values_are_builtin_floats_or_ints():
    structure = build_peptide("ACDE")
    residues = chain_residues(structure)
    coord = residues[0]["CA"].coord.copy()
    coord[0] += 0.3
    residues[0]["CA"].set_coord(coord)
    residues[2]["CB"].set_coord(residues[0]["CB"].coord.copy())

    report = validate_structure(structure)
    codes = {issue.code for issue in report.issues}
    assert "bond_length" in codes
    assert "clash" in codes
    for issue in report.issues:
        for number in (issue.value, issue.expected):
            assert number is None or type(number) in (float, int)
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_validation_on_float32_pdb_issues_are_builtin_float():
    structure, _ = seq2pep("AK", 0, "l")
    parsed = PDBParser(QUIET=True)
    # Roundtrip through PDBIO/PDBParser so atom coordinates are float32.
    with tempfile.TemporaryDirectory(dir=str(Path(__file__).parent)) as directory:
        path = Path(directory) / "ak.pdb"
        save_pdb(structure, path)
        loaded = parsed.get_structure("ak", str(path))

    report = validate_structure(loaded, sequence="ak")
    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ] * 2
    for issue in report.errors:
        assert type(issue.value) is float
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_cli_validate_json_with_chirality_mismatch(workdir, capsys):
    structure, _ = seq2pep("AK", 0, "l")
    pdb = save_pdb(structure, workdir / "l_ak.pdb")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "ak", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] == 2
    assert all(
        issue["code"] == "chirality_mismatch"
        and type(issue["value"]) is float
        and math.isfinite(issue["value"])
        for issue in payload["issues"]
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "ak"], capsys
    )
    assert code == 1
    assert stderr == ""
    assert "chirality_mismatch" in stdout
    assert "Traceback" not in stdout + stderr


# ---------------------------------------------------------------------------
# 2. Non-finite coordinates
# ---------------------------------------------------------------------------


def test_all_nan_coordinates_are_reported_as_errors_without_warnings():
    structure = build_peptide("A")
    atoms = list(structure.get_atoms())
    for atom in atoms:
        atom.set_coord(np.array([np.nan, np.nan, np.nan], dtype=np.float32))

    report = validate_structure(structure, sequence="A")

    assert not report.ok
    assert report.warnings == []
    assert report.errors
    assert all(
        issue.code == "non_finite_coordinate" for issue in report.errors
    )
    assert len(report.errors) == len(atoms)
    assert all(issue.residue_id == 1 for issue in report.errors)
    assert all("non-finite" in issue.message for issue in report.errors)
    assert json.dumps(report.to_dict(), allow_nan=False)
    with pytest.raises(PeptideValidationError, match="non_finite_coordinate"):
        validate_structure(structure, sequence="A", strict=True)


@pytest.mark.parametrize(
    "bad_value,residue_index,atom_name",
    [
        (float("nan"), 0, "CA"),
        (float("inf"), 1, "CB"),
        (float("-inf"), 1, "CA"),
    ],
)
def test_single_non_finite_atom_is_an_error_without_misleading_warnings(
    bad_value, residue_index, atom_name
):
    structure = build_peptide("AK")
    residues = chain_residues(structure)
    residues[residue_index][atom_name].set_coord(
        np.array([bad_value, 0.0, 0.0], dtype=np.float32)
    )

    report = validate_structure(structure, sequence="AK")

    assert not report.ok
    errors = [
        issue for issue in report.errors
        if issue.code == "non_finite_coordinate"
    ]
    assert len(errors) == 1
    assert errors[0].residue_id == residues[residue_index].id[1]
    assert atom_name in errors[0].message
    assert "non-finite" in errors[0].message
    assert not any(
        issue.code
        in (
            "bond_length",
            "bond_angle",
            "omega_nonplanar",
            "chirality_mismatch",
            "clash",
        )
        for issue in report.issues
    )
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_cli_validate_non_finite_atom_pdb_exits_nonzero(workdir, capsys):
    structure, _ = seq2pep("AK", 0, "l")
    chain_residues(structure)[0]["CA"].set_coord(
        np.array([np.nan, 0.0, 0.0], dtype=np.float32)
    )
    pdb = save_pdb(structure, workdir / "nan.pdb")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "AK"], capsys
    )
    assert code == 1
    assert stderr == ""
    assert "non_finite_coordinate" in stdout
    assert "Traceback" not in stdout + stderr

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "AK", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] >= 1
    assert any(
        issue["code"] == "non_finite_coordinate"
        and issue["value"] is None
        for issue in payload["issues"]
    )


# ---------------------------------------------------------------------------
# 3. Clash adjacency uses chain order rather than residue numbering
# ---------------------------------------------------------------------------


def test_clash_adjacency_uses_chain_order_for_numbering_gap():
    structure = build_peptide("AK", cap=0)
    residues = chain_residues(structure)
    residues[1].id = (" ", 3, " ")

    report = validate_structure(structure)

    assert report.ok
    assert report.warnings == []
    assert not any(issue.code == "clash" for issue in report.issues)


def test_cli_validate_numbering_gap_adjacent_residues_not_clash(
    workdir, capsys
):
    structure = build_peptide("AK", cap=0)
    chain_residues(structure)[1].id = (" ", 3, " ")
    pdb = save_pdb(structure, workdir / "gap.pdb")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--fail-on-warnings"], capsys
    )

    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout
    assert "clash" not in stdout


def test_non_adjacent_residues_with_shared_numbers_and_insertion_codes_checked():
    structure = build_peptide("ACDE")
    residues = chain_residues(structure)
    residues[0].id = (" ", 1, "A")
    residues[2].id = (" ", 1, "B")
    residues[2]["CB"].set_coord(residues[0]["CB"].coord.copy())

    report = validate_structure(structure)

    clashes = [issue for issue in report.warnings if issue.code == "clash"]
    assert clashes
    assert any(
        issue.residue_id == 1
        and "CB" in issue.message
        and issue.value is not None
        and issue.value < 1.8
        for issue in clashes
    )


# ---------------------------------------------------------------------------
# 4. Secondary-structure explicit pairs must be finite numbers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "pair",
    [
        [float("nan"), -50.0],
        [float("inf"), -50.0],
        [-50.0, float("-inf")],
        [1e999, -50.0],
        [True, -50.0],
        ["0", 0.0],
    ],
)
def test_build_peptide_rejects_non_finite_or_non_numeric_ss_pairs(pair):
    with pytest.raises(ValueError, match="secondary_structure\\[0\\]"):
        build_peptide("AA", secondary_structure=[pair, "l"])


def test_seq2pep_rejects_non_finite_ss_pair():
    with pytest.raises(ValueError, match="finite numbers"):
        seq2pep("AA", ss=[[float("nan"), -50.0], "l"])
    with pytest.raises(ValueError, match="finite numbers"):
        seq2pep("AA", ss=[[float("inf"), 0.0], "l"])


def test_finite_explicit_ss_pairs_still_build():
    structure = build_peptide(
        ["A", "A"], secondary_structure=[[-60, -50], (140, -130)]
    )
    assert all(
        math.isfinite(float(value))
        for atom in structure.get_atoms()
        for value in atom.coord
    )


# ---------------------------------------------------------------------------
# 5. Cap validation requires a real integer 0..3
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cap", [True, False, 1.0, 0.0, -1, 4, "1", None])
def test_build_peptide_rejects_invalid_cap_types_and_values(cap):
    with pytest.raises(ValueError, match="cap must be one of 0, 1, 2 or 3"):
        build_peptide("A", cap=cap)


@pytest.mark.parametrize("cap", [True, 1.0, -1, 4])
def test_seq2pep_rejects_invalid_caps(cap):
    with pytest.raises(ValueError, match="cap must be one of 0, 1, 2 or 3"):
        seq2pep("A", cap=cap)


@pytest.mark.parametrize("cap", [0, 1, 2, 3])
def test_integer_caps_still_build_expected_residue_lists(cap):
    structure, capped = seq2pep("A", cap=cap)
    assert capped == {
        0: ["A"],
        1: ["ACE", "A", "NME"],
        2: ["ACE", "A"],
        3: ["A", "NME"],
    }[cap]
    assert len(chain_residues(structure)) == len(capped)


# ---------------------------------------------------------------------------
# 6. Rotamer values must be finite real numbers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "values",
    [
        ["x", 0.0],
        [0.0, None],
        [True, 0.0],
        [float("nan"), 0.0],
        [float("inf"), 0.0],
        [-50.0, float("-inf")],
        [1e999, 0.0],
        [(1.0, 2.0), 0.0],
    ],
)
def test_build_peptide_rejects_invalid_rotamer_values(values):
    with pytest.raises(ValueError, match="rotamers\\[1\\]"):
        build_peptide(["A", "V"], rotamers={1: values})


def test_append_residues_rejects_invalid_rotamers_before_modifying():
    structure = build_peptide("A", cap=0)
    before = len(chain_residues(structure))

    with pytest.raises(ValueError, match="rotamers\\[1\\]"):
        append_residues(
            structure, ["A", "V"], rotamers={1: [float("nan"), 0.0]}
        )
    assert len(chain_residues(structure)) == before

    with pytest.raises(ValueError, match="rotamers\\[1\\]"):
        append_residues(structure, ["A", "V"], rotamers={1: ["x", 0.0]})
    assert len(chain_residues(structure)) == before


def test_valid_finite_rotamers_still_build_identical_structures():
    # Val CG1/CG2 share the CA-CB axis; a rigid rotation needs equal deltas
    # from the 177.2 / -63.3 defaults (70.0 and -170.5 both change by -107.2).
    from_list = build_peptide(["A", "V"], rotamers={1: [70.0, -170.5]})
    from_tuple = build_peptide(["A", "V"], rotamers={1: (70.0, -170.5)})
    from_string = build_peptide("AV", rotamers={1: [70.0, -170.5]})

    assert structure_signature(from_list) == structure_signature(from_tuple)
    assert structure_signature(from_list) == structure_signature(from_string)
    assert all(
        math.isfinite(float(value))
        for atom in from_list.get_atoms()
        for value in atom.coord
    )
