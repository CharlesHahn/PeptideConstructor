"""CLI UX contract tests for ``validate``, ``list`` and ``show``.

These tests pin the user-experience contract added for the validate/list/show
commands:

* ``validate`` prints an explicit scope on every human-readable report and
  includes the same summary plus ``schema_version``/``ok``/``passed``/
  ``warnings_as_errors``/``model_id``/``chain_id`` fields in every JSON
  report.  Single-model/single-chain clean reports read
  ``Validation OK: 0 errors, 0 warnings (model M, chain 'C')``; issue reports
  read ``Validation: E error(s), W warning(s) (model M, chain 'C').`` followed
  by the existing ``- [severity] code @ ...`` lines.  Multi-mode clean reports
  append the scope phrase, e.g.
  ``Validation OK: 0 errors, 0 warnings across 2 chain(s) in model 0.``.
* Operational ``validate`` errors in JSON mode print the JSON error envelope
  to stdout (exit 1, no plain stderr, no ``-o`` file).
* ``validate -o FILE`` writes text/JSON reports atomically; ``--dry-run``
  prints a deterministic plan without running validation; ``--quiet`` and
  ``--verbose`` follow the documented stdout/stderr split.
* ``list`` supports ``--json``/``--output-format``/``--format`` aliases, adds
  ``source`` to every JSON entry, validates explicit ``--ccd-cache`` paths
  when CCD entries are requested, and notes a missing default CCD cache.
* ``show`` supports ``--format text|json`` (alias of ``--json``) and hints
  one-letter/``ccd:<ID>`` spellings for bare three-letter keys.
"""

import csv
import json
import shutil
import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import PCcli, build_multi_chain, build_peptide
from PeptideConstructor import io as pc_io
from PeptideConstructor.validation import ValidationIssue, ValidationReport

TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"

CUSTOM_ATOMS = [
    {
        "name": "CB",
        "element": "C",
        "refs": ["N", "C", "CA"],
        "length": 1.53,
        "angle": 111.0,
        "dihedral": 122.0,
    },
    {
        "name": "CG",
        "element": "C",
        "refs": ["CA", "CB", "N"],
        "length": 1.52,
        "angle": 113.0,
        "dihedral": -60.0,
    },
]


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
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


def dash_error(what):
    return (
        "{} '-' is not supported: provide a file path (stdin/stdout "
        "conventions are not implemented)".format(what)
    )


def assert_clean_error(code, out, err, *substrings):
    assert code == 1, (code, out, err)
    assert out == ""
    assert err.startswith("error: ")
    assert "Traceback" not in err
    for text in substrings:
        assert text in err, (text, err)


def write_pdb(path, sequence="AK", **kwargs):
    structure = build_peptide(sequence, **kwargs)
    path.write_text(
        pc_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    return path


def write_multi_pdb(path, chains, *, models=1, spacing=10.0):
    structure = build_multi_chain(
        [
            {"chain_id": chain_id, "sequence": sequence}
            for chain_id, sequence in chains
        ],
        models=models,
        spacing=spacing,
    )
    path.write_text(
        pc_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    return path


def write_custom_file(path):
    payload = {
        "schema_version": 1,
        "residues": {
            "MYRES": {
                "pdb_name": "MYR",
                "parent": "K",
                "chirality": "L",
                "atoms": CUSTOM_ATOMS,
            }
        },
    }
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def copy_ccd_fixtures(workdir):
    cache = workdir / "ccd_cache"
    shutil.copytree(FIXTURES, cache)
    return cache


def warning_validator(structure, sequence=None, **kwargs):
    return ValidationReport(
        issues=[
            ValidationIssue(
                severity="warning",
                code="clash",
                residue_id=2,
                message="clash message",
                value=1.5,
                expected=1.8,
            )
        ]
    )


# ---------------------------------------------------------------------------
# Validate: scope resolution, summaries and JSON schema
# ---------------------------------------------------------------------------


def test_validate_clean_single_summary_scope_and_json_payload(
    workdir, capsys
):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    code, stdout, stderr = run_cli(["validate", str(pdb)], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert json.dumps(payload, allow_nan=False)
    assert payload == {
        "schema_version": 1,
        "ok": True,
        "passed": True,
        "warnings_as_errors": False,
        "summary": "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')",
        "errors": 0,
        "warnings": 0,
        "issues": [],
        "model_id": 0,
        "chain_id": "A",
    }


def test_validate_single_issue_summary_scope_keeps_issue_lines(
    workdir, capsys
):
    pdb = write_pdb(workdir / "good.pdb", "AKSK")
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A"], capsys
    )
    assert code == 1
    assert stderr == ""
    lines = stdout.splitlines()
    assert lines[0] == (
        "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')."
    )
    assert lines[1].startswith(
        "- [error] sequence_mismatch @ structure: "
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["passed"] is False
    assert payload["warnings_as_errors"] is False
    assert payload["errors"] == 1
    assert payload["summary"].splitlines()[0] == (
        "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')."
    )
    assert payload["model_id"] == 0
    assert payload["chain_id"] == "A"
    assert set(payload["issues"][0].keys()) == {
        "severity",
        "code",
        "residue_id",
        "message",
        "value",
        "expected",
    }


def test_validate_auto_selects_single_chain_and_notes_multi_chain(
    workdir, capsys
):
    single = write_multi_pdb(
        workdir / "single_x.pdb", [("X", "AK")]
    )
    code, stdout, stderr = run_cli(["validate", str(single)], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'X')\n"
    )

    multi = write_multi_pdb(
        workdir / "multi_chain.pdb", [("A", "AK"), ("B", "GS")]
    )
    code, stdout, stderr = run_cli(["validate", str(multi)], capsys)
    assert code == 0
    assert stderr == (
        "note: structure has 2 chains (A, B); validating chain 'A' in "
        "model 0 only (use --all-chains to validate all chains, or "
        "--chain ID)\n"
    )
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(multi), "--chain", "B"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'B')\n"
    )


def test_validate_multi_chain_without_a_errors_and_quiet_suppresses_notes(
    workdir, capsys
):
    multi = write_multi_pdb(
        workdir / "no_a.pdb", [("B", "AK"), ("C", "GS")]
    )
    code, stdout, stderr = run_cli(["validate", str(multi)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Chain 'A' not found in model 0 (available chains: ['B', 'C']); "
        "use --chain ID or --all-chains",
    )
    code, stdout, stderr = run_cli(
        ["validate", str(multi), "--chain", "C"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "(model 0, chain 'C')" in stdout

    two_chains = write_multi_pdb(
        workdir / "quiet_multi.pdb", [("A", "AK"), ("B", "GS")]
    )
    code, stdout, stderr = run_cli(
        ["validate", str(two_chains), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""

    models = write_multi_pdb(
        workdir / "models.pdb", [("A", "AK")], models=2
    )
    code, stdout, stderr = run_cli(["validate", str(models)], capsys)
    assert code == 0
    assert stderr == (
        "note: structure has 2 models; validating model 0 only (use "
        "--all-models to validate every model)\n"
    )
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n"
    )
    code, stdout, stderr = run_cli(
        ["validate", str(models), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""


def test_validate_all_models_scope_summary_and_json_fields(
    workdir, capsys
):
    multi = write_multi_pdb(
        workdir / "models.pdb", [("A", "AK")], models=2
    )
    code, stdout, stderr = run_cli(
        ["validate", str(multi), "--all-models"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings across 2 model(s) for "
        "chain 'A'.\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(multi), "--all-models", "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["schema_version"] == 1
    assert payload["ok"] is True
    assert payload["passed"] is True
    assert payload["warnings_as_errors"] is False
    assert payload["summary"] == (
        "Validation OK: 0 errors, 0 warnings across 2 model(s) for "
        "chain 'A'."
    )
    assert payload["errors"] == 0
    assert payload["warnings"] == 0
    assert payload["issues"] == []
    assert payload["model_id"] is None
    assert payload["chain_id"] == "A"
    assert payload["model_ids"] == [0, 1]
    assert [entry["model_id"] for entry in payload["models"]] == [0, 1]
    assert all(
        entry["chain_id"] == "A"
        and entry["ok"] is True
        and entry["errors"] == 0
        and entry["warnings"] == 0
        and entry["issues"] == []
        for entry in payload["models"]
    )


def test_validate_all_chains_and_all_models_chains_scope_and_json(
    workdir, capsys
):
    multi = write_multi_pdb(
        workdir / "multi.pdb",
        [("A", "AK"), ("B", "GS")],
        models=2,
    )
    code, stdout, stderr = run_cli(
        ["validate", str(multi), "--all-chains", "--model", "1"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings across 2 chain(s) in "
        "model 1.\n"
    )
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-chains",
            "--model",
            "1",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["summary"] == (
        "Validation OK: 0 errors, 0 warnings across 2 chain(s) in "
        "model 1."
    )
    assert payload["model_id"] == 1
    assert payload["chain_id"] is None
    assert payload["chain_ids"] == ["A", "B"]
    assert payload["ok"] is True
    assert payload["passed"] is True
    assert payload["warnings_as_errors"] is False
    assert payload["errors"] == 0
    assert payload["warnings"] == 0
    assert payload["issues"] == []
    assert [entry["chain_id"] for entry in payload["chains"]] == ["A", "B"]
    assert payload["interchain_clashes"] == []

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-models",
            "--all-chains",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings across 2 chain(s) and "
        "2 model(s).\n"
    )
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-models",
            "--all-chains",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["summary"] == (
        "Validation OK: 0 errors, 0 warnings across 2 chain(s) and "
        "2 model(s)."
    )
    assert payload["model_id"] is None
    assert payload["chain_id"] is None
    assert payload["model_ids"] == [0, 1]
    assert payload["chain_ids"] == ["A", "B"]
    assert [entry["model_id"] for entry in payload["models"]] == [0, 1]
    assert [entry["chain_id"] for entry in payload["chains"]] == ["A", "B"]
    assert all(len(entry["models"]) == 2 for entry in payload["chains"])
    assert all(len(entry["chains"]) == 2 for entry in payload["models"])
    assert payload["interchain_clashes"] == []
    assert payload["ok"] is True
    assert payload["passed"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 0


def test_validate_all_chains_fail_on_warnings_json_and_human(
    workdir, capsys, monkeypatch
):
    multi = write_multi_pdb(
        workdir / "multi.pdb", [("A", "AK"), ("B", "GS")]
    )

    def warning_on_a(structure, sequence=None, **kwargs):
        if kwargs.get("chain_id") == "A":
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="warning",
                        code="clash",
                        residue_id=1,
                        message="warn on A",
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", warning_on_a)
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-chains",
            "--json",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["passed"] is False
    assert payload["warnings_as_errors"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 1
    assert payload["summary"].startswith(
        "Validation: 0 error(s), 1 warning(s) across 2 chain(s) in "
        "model 0."
    )
    assert "- [warning] clash @ chain A model 0 residue 1: warn on A" in stdout

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-chains",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert stdout.startswith(
        "Validation: 0 error(s), 1 warning(s) across 2 chain(s) in "
        "model 0.\n"
    )


# ---------------------------------------------------------------------------
# Validate: --fail-on-warnings semantics, JSON purity and error envelope
# ---------------------------------------------------------------------------


def test_validate_fail_on_warnings_json_and_human_semantics(
    workdir, capsys, monkeypatch
):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    monkeypatch.setattr(PCcli, "validate_structure", warning_validator)

    code, stdout, stderr = run_cli(["validate", str(pdb)], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout.splitlines()[0] == (
        "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A')."
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert stderr == ""
    assert stdout.splitlines()[0] == (
        "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A')."
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["passed"] is True
    assert payload["warnings_as_errors"] is False
    assert payload["errors"] == 0
    assert payload["warnings"] == 1
    assert "NaN" not in stdout and "Infinity" not in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json", "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["schema_version"] == 1
    assert payload["ok"] is True
    assert payload["passed"] is False
    assert payload["warnings_as_errors"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 1
    assert payload["issues"][0]["value"] == 1.5
    assert payload["issues"][0]["expected"] == 1.8


def test_validate_json_safe_issue_values(workdir, capsys, monkeypatch):
    pdb = write_pdb(workdir / "good.pdb", "AK")

    def nonfinite_validator(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="warning",
                    code="bond_length",
                    residue_id=1,
                    message="non-finite numeric scalar",
                    value=float("nan"),
                    expected=float("inf"),
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", nonfinite_validator)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "NaN" not in stdout
    assert "Infinity" not in stdout
    payload = json.loads(stdout)
    issue = payload["issues"][0]
    assert issue["value"] is None
    assert issue["expected"] is None
    assert payload["warnings"] == 1


def test_validate_json_error_envelope_missing_file(workdir, capsys):
    missing = workdir / "missing.pdb"
    code, stdout, stderr = run_cli(
        ["validate", str(missing), "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert json.dumps(payload, allow_nan=False)
    message = "input PDB file not found: '{}'".format(missing)
    assert payload == {
        "schema_version": 1,
        "ok": False,
        "passed": False,
        "warnings_as_errors": False,
        "summary": "error: {}".format(message),
        "error": message,
        "errors": 1,
        "warnings": 0,
        "issues": [
            {
                "severity": "error",
                "code": "cli_error",
                "residue_id": None,
                "message": message,
                "value": None,
                "expected": None,
            }
        ],
        "model_id": None,
        "chain_id": None,
    }

    code, stdout, stderr = run_cli(
        ["validate", str(missing), "--json", "--fail-on-warnings"],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["warnings_as_errors"] is True
    assert payload["error"] == message


def test_validate_json_error_envelope_scope_errors(workdir, capsys):
    pdb = write_pdb(workdir / "good.pdb", "AK")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--chain", "B", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] == 1
    assert payload["issues"][0]["code"] == "cli_error"
    assert payload["error"] == (
        "Chain 'B' not found in model 0 (available chains: ['A']); "
        "use --chain ID or --all-chains"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--model", "5", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["error"] == (
        "Model 5 not found in the structure (available models: [0])"
    )

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--model",
            "0",
            "--all-models",
            "--json",
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["error"].startswith(
        "--model cannot be combined with --all-models"
    )


def test_validate_json_error_envelope_sequence_and_residue_file(
    workdir, capsys
):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "-s",
            "A,S:phosphorilation",
            "--json",
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert "invalid residue token 'S:phosphorilation'" in payload["error"]
    assert "did you mean 'S:phosphorylation'?" in payload["error"]
    assert payload["passed"] is False

    missing_residue = workdir / "nope.json"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--residue-file",
            str(missing_residue),
            "--json",
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert "residue file not found" in payload["error"]
    assert str(missing_residue) in payload["error"]

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--format",
            "json",
            "--residue-file",
            str(missing_residue),
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    assert json.loads(stdout)["ok"] is False


def test_validate_json_error_envelope_output_path_never_writes_file(
    workdir, capsys, monkeypatch
):
    monkeypatch.chdir(workdir)
    pdb = write_pdb(workdir / "good.pdb", "AK")
    original = pdb.read_text(encoding="utf-8")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json", "-o", "-"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["error"] == dash_error("--output")
    assert payload["summary"] == "error: {}".format(dash_error("--output"))
    assert not (workdir / "-").exists()

    target = workdir / "report.json"
    code, stdout, stderr = run_cli(
        ["validate", str(workdir / "missing.pdb"), "--json", "-o", str(target)],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    assert json.loads(stdout)["error"].startswith(
        "input PDB file not found"
    )
    assert not target.exists()

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json", "-o", str(pdb)], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert "--output path must not be the same as the input path" in payload["error"]
    assert pdb.read_text(encoding="utf-8") == original

    missing_dir = workdir / "no_such_dir" / "report.json"
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json", "-o", str(missing_dir)], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert "output directory does not exist" in payload["error"]
    assert not missing_dir.exists()


# ---------------------------------------------------------------------------
# Validate: --format, -o, quiet/verbose and --dry-run
# ---------------------------------------------------------------------------


def test_validate_format_alias_equivalence_and_conflict(workdir, capsys):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    code, default_out, _ = run_cli(["validate", str(pdb)], capsys)
    assert code == 0
    code, json_out, _ = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0

    for argv in (
        ["validate", str(pdb), "--format", "text"],
        ["validate", str(pdb), "--format", "TEXT"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == default_out

    for argv in (
        ["validate", str(pdb), "--format", "json"],
        ["validate", str(pdb), "--format", "JSON"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == json_out
        assert json.loads(stdout)["schema_version"] == 1

    for argv in (
        ["validate", str(pdb), "--json", "--format", "text"],
        ["validate", str(pdb), "--format", "text", "--json"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: --json cannot be combined with --format text\n"

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--format", "xml"], capsys
    )
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr


def test_validate_output_file_human_and_json(workdir, capsys):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    text_report = workdir / "report.txt"
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-o", str(text_report)], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert text_report.read_text(encoding="utf-8") == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n"
    )

    json_report = workdir / "report.json"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--format",
            "json",
            "-o",
            str(json_report),
        ],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    payload = json.loads(json_report.read_text(encoding="utf-8"))
    assert payload["schema_version"] == 1
    assert payload["ok"] is True
    assert payload["passed"] is True
    assert payload["summary"] == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')"
    )
    assert payload["model_id"] == 0
    assert payload["chain_id"] == "A"

    error_report = workdir / "error.txt"
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A", "-o", str(error_report)], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr == ""
    lines = error_report.read_text(encoding="utf-8").splitlines()
    assert lines[0] == (
        "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')."
    )
    assert lines[1].startswith("- [error] sequence_mismatch @ structure: ")

    error_json_report = workdir / "error.json"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "-s",
            "A",
            "--json",
            "-o",
            str(error_json_report),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr == ""
    payload = json.loads(error_json_report.read_text(encoding="utf-8"))
    assert payload["ok"] is False
    assert payload["passed"] is False
    assert payload["errors"] == 1
    assert payload["model_id"] == 0
    assert payload["chain_id"] == "A"


def test_validate_output_file_collision_dash_and_missing_parent(
    workdir, capsys, monkeypatch
):
    monkeypatch.chdir(workdir)
    pdb = write_pdb(workdir / "good.pdb", "AK")
    original = pdb.read_text(encoding="utf-8")
    for argv, expected in (
        (
            ["validate", str(pdb), "-o", "-"],
            dash_error("--output"),
        ),
        (
            ["validate", str(pdb), "-o", str(pdb)],
            "--output path must not be the same as the input path",
        ),
        (
            ["validate", str(pdb), "-o", str(workdir / "nodir" / "r.txt")],
            "output directory does not exist",
        ),
        (
            ["validate", str(pdb), "-s", "A", "-o", str(pdb)],
            "--output path must not be the same as the input path",
        ),
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, expected)
    assert pdb.read_text(encoding="utf-8") == original
    assert not (workdir / "-").exists()


def test_validate_dash_paths_rejected_plain_and_json(
    workdir, capsys, monkeypatch
):
    monkeypatch.chdir(workdir)
    pdb = write_pdb(workdir / "good.pdb", "AK")
    cases = [
        (["validate", "-"], "input"),
        (["validate", "-", "--input-format", "pdb"], "input"),
        (
            ["validate", str(pdb), "--residue-file", "-"],
            "--residue-file",
        ),
        (["validate", str(pdb), "--ccd-cache", "-"], "--ccd-cache"),
        (["validate", str(pdb), "--output", "-"], "--output"),
    ]
    for argv, what in cases:
        expected = dash_error(what)
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: {}\n".format(expected)

        code, stdout, stderr = run_cli(argv + ["--json"], capsys)
        assert code == 1
        assert stderr == ""
        payload = json.loads(stdout)
        assert payload["ok"] is False
        assert payload["passed"] is False
        assert payload["errors"] == 1
        assert payload["warnings"] == 0
        assert payload["error"] == expected
        assert payload["summary"] == "error: {}".format(expected)
        assert payload["issues"] == [
            {
                "severity": "error",
                "code": "cli_error",
                "residue_id": None,
                "message": expected,
                "value": None,
                "expected": None,
            }
        ]
    assert not (workdir / "-").exists()
    assert sorted(p.name for p in workdir.iterdir()) == ["good.pdb"]


def test_validate_output_file_uses_atomic_write_seam(
    workdir, capsys, monkeypatch
):
    pdb = write_pdb(workdir / "good.pdb", "AK")
    target = workdir / "report.txt"
    writes = []
    original_write = PCcli._write_text_atomic

    def spy_write(path, content, what="output"):
        writes.append((str(path), content, what))
        return original_write(path, content, what=what)

    monkeypatch.setattr(PCcli, "_write_text_atomic", spy_write)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-o", str(target)], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert writes == [
        (
            str(target),
            "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n",
            "output",
        )
    ]
    assert target.is_file()


def test_validate_quiet_and_verbose_behavior(
    workdir, capsys, monkeypatch
):
    pdb = write_pdb(workdir / "good.pdb", "AK")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--quiet", "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert json.loads(stdout)["ok"] is True

    report = workdir / "quiet_report.txt"
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--quiet", "-o", str(report)], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert report.read_text(encoding="utf-8").startswith("Validation OK")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A", "--quiet"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith(
        "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A').\n"
    )
    assert "sequence_mismatch" in stderr

    quiet_error_report = workdir / "quiet_error.txt"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "-s",
            "A",
            "--quiet",
            "-o",
            str(quiet_error_report),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')." in stderr
    assert quiet_error_report.read_text(encoding="utf-8").startswith(
        "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')."
    )

    monkeypatch.setattr(PCcli, "validate_structure", warning_validator)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--quiet", "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith(
        "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A').\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--verbose"], capsys
    )
    assert code == 0
    assert stderr == (
        "verbose: validate input={} format=pdb model=0 chain=A "
        "sequence=none fail_on_warnings=false output=stdout "
        "json=false\n".format(pdb)
    )
    assert stdout.startswith(
        "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A').\n"
    )

    verbose_report = workdir / "verbose.txt"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--verbose",
            "--json",
            "-o",
            str(verbose_report),
        ],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert stderr == (
        "verbose: validate input={} format=pdb model=0 chain=A "
        "sequence=none fail_on_warnings=false output={} json=true\n".format(
            pdb, verbose_report
        )
    )
    assert json.loads(verbose_report.read_text(encoding="utf-8"))["ok"] is True


def test_validate_dry_run_plan_and_no_validation(
    workdir, capsys, monkeypatch
):
    pdb = write_pdb(workdir / "good.pdb", "AK")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("validation must not run under --dry-run")

    monkeypatch.setattr(PCcli, "validate_structure", fail_if_called)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--dry-run"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == "\n".join(
        [
            "Dry run: validate",
            "  input: {}".format(pdb),
            "  format: pdb",
            "  model: 0",
            "  chain: 'A'",
            "  sequence: none",
            "  fail_on_warnings: false",
            "  output: stdout",
            "  json: false",
        ]
    ) + "\n"

    report = workdir / "plan_report.txt"
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(pdb),
            "--dry-run",
            "-o",
            str(report),
            "-s",
            "AK",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert not report.exists()
    assert stdout == "\n".join(
        [
            "Dry run: validate",
            "  input: {}".format(pdb),
            "  format: pdb",
            "  model: 0",
            "  chain: 'A'",
            "  sequence: AK",
            "  fail_on_warnings: true",
            "  output: {}".format(report),
            "  json: false",
        ]
    ) + "\n"


def test_validate_dry_run_all_modes_json_mode_and_errors(
    workdir, capsys
):
    multi = write_multi_pdb(
        workdir / "multi.pdb",
        [("A", "AK"), ("B", "GS")],
        models=2,
    )
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--all-models",
            "--all-chains",
            "--dry-run",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = stdout.splitlines()
    assert lines[0] == "Dry run: validate"
    assert "  model: all" in lines
    assert "  chain: all" in lines
    assert "  json: true" in lines

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi),
            "--model",
            "1",
            "--chain",
            "B",
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "  model: 1" in stdout
    assert "  chain: 'B'" in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(workdir / "missing.pdb"), "--dry-run"], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "input PDB file not found"
    )

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(workdir / "missing.pdb"),
            "--dry-run",
            "--json",
        ],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert "input PDB file not found" in payload["error"]

    no_a = write_multi_pdb(
        workdir / "no_a.pdb", [("B", "AK"), ("C", "GS")]
    )
    code, stdout, stderr = run_cli(
        ["validate", str(no_a), "--dry-run"], capsys
    )
    assert_clean_error(code, stdout, stderr, "Chain 'A' not found")


def test_validate_model_index_alias_and_errors(workdir, capsys):
    models = write_multi_pdb(
        workdir / "models.pdb", [("A", "AK")], models=2
    )
    code, stdout, stderr = run_cli(
        ["validate", str(models), "--model-index", "1"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 1, chain 'A')\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(models), "--model", "5"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Model 5 not found in the structure (available models: [0, 1])",
    )

    for argv in (
        ["validate", str(models), "--model", "-1"],
        ["validate", str(models), "--model-index", "-1"],
        ["validate", str(models), "--model", "abc"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 2
        assert stdout == ""
        assert "usage:" in stderr
        assert "Traceback" not in stderr


# ---------------------------------------------------------------------------
# List UX
# ---------------------------------------------------------------------------


def test_list_json_aliases_source_field_and_table_overview(capsys):
    code, overview, stderr = run_cli(["list"], capsys)
    assert code == 0
    assert stderr == ""
    assert overview.startswith(
        "Modified residue library: 390 built-in products"
    )
    assert "KEY" not in overview
    assert "PCcli list --format json" in overview

    code, table_default, stderr = run_cli(["list", "--format", "table"], capsys)
    assert code == 0
    assert stderr == ""
    assert table_default == overview

    code, json_default, stderr = run_cli(["list", "--json"], capsys)
    assert code == 0
    assert stderr == ""
    assert json_default.startswith("[\n")
    entries = json.loads(json_default)
    assert isinstance(entries, list)
    assert len(entries) == 390
    assert all(isinstance(entry, dict) for entry in entries)
    assert all(entry.get("source") == "builtin" for entry in entries)
    phospho = next(
        entry for entry in entries if entry["key"] == "S:phosphorylation"
    )
    assert phospho["pdb_name"] == "Q3W"
    assert phospho["parent"] == "S"
    assert phospho["provenance"]["mode"] == "ccd_reference"
    json.dumps(entries, allow_nan=False)

    for argv in (
        ["list", "--format", "json"],
        ["list", "--output-format", "json"],
        ["list", "--format", "JSON"],
        ["list", "--json", "--format", "json"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == json_default

    code, filtered_table, stderr = run_cli(["list", "--parent", "S"], capsys)
    assert code == 0
    assert stderr == ""
    assert "KEY" in filtered_table
    assert "S:phosphorylation" in filtered_table

    code, filtered_json, stderr = run_cli(
        ["list", "--parent", "S", "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    filtered = json.loads(filtered_json)
    assert filtered
    assert all(entry["parent"] == "S" for entry in filtered)
    assert all(entry["source"] == "builtin" for entry in filtered)

    code, csv_default, stderr = run_cli(["list", "--format", "csv"], capsys)
    assert code == 0
    assert stderr == ""
    rows = list(csv.reader(csv_default.splitlines()))
    assert rows[0] == [
        "key",
        "pdb_name",
        "parent",
        "chirality",
        "method",
        "site",
        "equivalent_to",
        "source",
        "provenance_mode",
    ]
    assert len(rows) == 391
    assert all(row[7] == "builtin" for row in rows[1:])


def test_list_source_filter_and_custom_json_source(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom), "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    entries = json.loads(stdout)
    by_key = {entry["key"]: entry for entry in entries}
    assert len(entries) == 391
    assert by_key["custom:MYRES"]["source"] == "custom"
    assert by_key["custom:MYRES"]["pdb_name"] == "MYR"
    assert all(
        entry["source"] == "builtin"
        for key, entry in by_key.items()
        if not key.startswith("custom:")
    )

    code, stdout, stderr = run_cli(
        [
            "list",
            "--residue-file",
            str(custom),
            "--source",
            "custom",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    custom_entries = json.loads(stdout)
    assert [entry["key"] for entry in custom_entries] == ["custom:MYRES"]
    assert custom_entries[0]["source"] == "custom"

    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom), "--source", "builtin", "--json"],
        capsys,
    )
    assert code == 0
    builtin_entries = json.loads(stdout)
    assert len(builtin_entries) == 390
    assert all(entry["source"] == "builtin" for entry in builtin_entries)


def test_list_include_ccd_json_source_and_extra_fields(
    workdir, capsys
):
    cache = copy_ccd_fixtures(workdir)
    code, stdout, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    entries = json.loads(stdout)
    by_key = {entry["key"]: entry for entry in entries}
    assert len(entries) == 397
    assert all("source" in entry for entry in entries)
    sep = by_key["ccd:SEP"]
    assert sep["source"] == "ccd"
    assert sep["key"] == "ccd:SEP"
    assert sep["pdb_name"] == "SEP"
    assert sep["parent"] == "A"
    assert sep["method"] == "ccd"
    assert sep["component_name"] == "PHOSPHOSERINE"
    assert sep["rotamer_count"] == 3
    assert len(sep["rotamer_dihedrals"]) == 3
    assert sep["supported"] is True
    assert by_key["S:phosphorylation"]["source"] == "builtin"
    assert not any(
        entry["key"].startswith("ccd:")
        and entry["source"] != "ccd"
        for entry in entries
    )

    code, stdout, stderr = run_cli(
        [
            "list",
            "--source",
            "ccd",
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    ccd_entries = json.loads(stdout)
    assert len(ccd_entries) == 7
    assert all(entry["source"] == "ccd" for entry in ccd_entries)

    code, stdout, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
            "--format",
            "csv",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    rows = list(csv.reader(stdout.splitlines()))
    assert len(rows) == 398
    sep_row = next(row for row in rows[1:] if row[0] == "ccd:SEP")
    assert sep_row[7] == "ccd"


def test_list_ccd_cache_validation_errors(workdir, capsys, monkeypatch):
    monkeypatch.chdir(workdir)
    missing = workdir / "missing_cache"
    for argv in (
        ["list", "--include-ccd", "--ccd-cache", str(missing)],
        ["list", "--include-unsupported-ccd", "--ccd-cache", str(missing)],
        ["list", "--source", "ccd", "--ccd-cache", str(missing)],
        ["list", "--include-ccd", "--ccd-cache", str(missing), "--json"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(
            code,
            stdout,
            stderr,
            "CCD cache directory does not exist: '{}'".format(missing),
        )
    assert not missing.exists()

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--ccd-cache", "-"], capsys
    )
    assert_clean_error(
        code, stdout, stderr, dash_error("--ccd-cache")
    )
    assert not (workdir / "-").exists()

    not_a_dir = workdir / "cache_file"
    not_a_dir.write_text("not a directory", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--ccd-cache", str(not_a_dir)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "not a directory", str(not_a_dir)
    )

    # Without CCD listing flags the historical catalog behaviour is kept.
    code, stdout, stderr = run_cli(
        ["list", "--parent", "S", "--ccd-cache", str(not_a_dir)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "not a directory", str(not_a_dir)
    )


def test_list_dash_paths_rejected_always(workdir, capsys, monkeypatch):
    monkeypatch.chdir(workdir)
    for argv, what in (
        (["list", "--residue-file", "-"], "--residue-file"),
        (["list", "--residue-file", "-", "--json"], "--residue-file"),
        (["list", "--ccd-cache", "-"], "--ccd-cache"),
        (
            ["list", "--parent", "S", "--ccd-cache", "-"],
            "--ccd-cache",
        ),
        (
            ["list", "--include-ccd", "--ccd-cache", "-"],
            "--ccd-cache",
        ),
        (["list", "--ccd-cache", "-", "--json"], "--ccd-cache"),
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: {}\n".format(dash_error(what))
    assert not (workdir / "-").exists()
    assert list(workdir.iterdir()) == []


def test_list_missing_default_ccd_cache_note_and_quiet(
    workdir, capsys, monkeypatch
):
    xdg = workdir / "xdg_cache"
    monkeypatch.delenv("PEPTIDECONSTRUCTOR_CCD_CACHE", raising=False)
    monkeypatch.setenv("XDG_CACHE_HOME", str(xdg))
    default_cache = xdg / "PeptideConstructor" / "ccd"
    note = (
        "note: CCD cache directory '{}' does not exist; no CCD entries "
        "listed\n".format(default_cache)
    )

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd"], capsys
    )
    assert code == 0
    assert stderr == note
    assert "Modified residue library: 390 built-in products" in stdout
    assert "CCD (" not in stdout
    assert not default_cache.exists()

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--quiet"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Modified residue library: 390 built-in products" in stdout

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--format", "json"], capsys
    )
    assert code == 0
    assert stderr == note
    entries = json.loads(stdout)
    assert len(entries) == 390
    assert all(entry["source"] == "builtin" for entry in entries)
    assert not default_cache.exists()

    # A CCD cache that exists (even empty) suppresses the missing note.
    default_cache.mkdir(parents=True)
    code, stdout, stderr = run_cli(
        ["list", "--include-ccd"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Modified residue library: 390 built-in products" in stdout


def test_list_ccd_offline_noop_and_verbose(workdir, capsys):
    cache = copy_ccd_fixtures(workdir)
    code, base, stderr = run_cli(
        ["list", "--parent", "S", "--format", "json"], capsys
    )
    assert code == 0
    assert stderr == ""
    for flag in ("--ccd-offline", "--ccd-online"):
        code, stdout, stderr = run_cli(
            ["list", "--parent", "S", "--format", "json", flag], capsys
        )
        assert code == 0
        assert stderr == ""
        assert stdout == base

    code, overview, stderr = run_cli(["list"], capsys)
    assert code == 0
    assert stderr == ""
    for flag in ("--ccd-offline", "--ccd-online"):
        code, stdout, stderr = run_cli(["list", flag], capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == overview

    code, base_ccd, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--ccd-cache",
            str(cache),
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    code, offline_ccd, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    # CCD provenance records the provider's offline setting (existing
    # behaviour); list accepts the compatibility flag without crashing and
    # returns the same cached entries.
    def without_offline(entries):
        cleaned = []
        for entry in entries:
            item = dict(entry)
            provenance = item.get("provenance")
            if isinstance(provenance, dict):
                provenance = dict(provenance)
                provenance.pop("offline", None)
                item["provenance"] = provenance
            cleaned.append(item)
        return cleaned

    assert without_offline(json.loads(offline_ccd)) == without_offline(
        json.loads(base_ccd)
    )

    code, stdout, stderr = run_cli(
        ["list", "--parent", "S", "--verbose"], capsys
    )
    assert code == 0
    assert stderr == "verbose: list format=table\n"
    assert "S:phosphorylation" in stdout

    code, stdout, stderr = run_cli(
        ["list", "--parent", "S", "--json", "--quiet"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert json.loads(stdout)


def test_list_format_conflicts_and_usage_errors(capsys):
    for argv, message in (
        (
            ["list", "--json", "--format", "table"],
            "--json cannot be combined with --format table",
        ),
        (
            ["list", "--json", "--format", "csv"],
            "--json cannot be combined with --format csv",
        ),
        (
            ["list", "--output-format", "csv", "--json"],
            "--json cannot be combined with --format csv",
        ),
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: {}\n".format(message)

    code, stdout, stderr = run_cli(
        ["list", "--format", "xml"], capsys
    )
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr
    assert "Traceback" not in stderr

    code, stdout, stderr = run_cli(
        ["list", "--search", ""], capsys
    )
    assert_clean_error(code, stdout, stderr, "--search text must not be empty")


# ---------------------------------------------------------------------------
# Show UX
# ---------------------------------------------------------------------------


def test_show_format_alias_equivalence_and_conflict(capsys):
    code, text_out, stderr = run_cli(["show", "A"], capsys)
    assert code == 0
    assert stderr == ""
    code, json_out, stderr = run_cli(["show", "A", "--json"], capsys)
    assert code == 0
    assert stderr == ""

    for argv in (
        ["show", "A", "--format", "text"],
        ["show", "A", "--format", "TEXT"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == text_out

    for argv in (
        ["show", "A", "--format", "json"],
        ["show", "A", "--format", "JSON"],
        ["show", "A", "--json", "--format", "json"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 0
        assert stderr == ""
        assert stdout == json_out
        payload = json.loads(stdout)
        assert set(payload.keys()) == {
            "key",
            "kind",
            "pdb_name",
            "chirality",
            "rotamer_count",
            "rotamer_source",
            "rotamer_dihedrals",
        }

    for argv in (
        ["show", "A", "--json", "--format", "text"],
        ["show", "A", "--format", "text", "--json"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: --json cannot be combined with --format text\n"

    code, stdout, stderr = run_cli(
        ["show", "A", "--format", "xml"], capsys
    )
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr


def test_show_bare_three_letter_key_hints(capsys):
    code, stdout, stderr = run_cli(["show", "SEP"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'SEP'",
        "did you mean 'ccd:SEP'?",
        "bare three-letter names are residue names, not show keys",
        "for a CCD component use 'ccd:<ID>'",
    )

    for key, one_letter in (("ALA", "A"), ("ala", "A")):
        code, stdout, stderr = run_cli(["show", key], capsys)
        assert_clean_error(
            code,
            stdout,
            stderr,
            "unknown residue key {!r}".format(key),
            "one-letter key {!r}".format(one_letter),
            "ccd:ALA",
        )

    code, stdout, stderr = run_cli(["show", "ZZZ"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'ZZZ'",
        "did you mean 'ccd:ZZZ'?",
        "bare three-letter names are residue names, not show keys",
    )
    assert stderr.lower().count("unknown residue key") == 1
    assert "Unknown residue key" not in stderr


def test_show_existing_keys_library_and_error_behaviour(
    workdir, capsys
):
    code, stdout, stderr = run_cli(["show", "ACE", "--json"], capsys)
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["key"] == "ACE"
    assert payload["kind"] == "standard"
    assert payload["pdb_name"] == "ACE"

    code, stdout, stderr = run_cli(
        ["show", "S:phosphorylation", "--format", "json"], capsys
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["key"] == "S:phosphorylation"
    assert payload["source"] == "builtin"
    assert payload["kind"] == "library"
    assert payload["pdb_name"] == "Q3W"
    assert payload["provenance"]["mode"] == "ccd_reference"

    code, stdout, stderr = run_cli(["show", "S:phosphorilation"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'S:phosphorilation'",
        "did you mean 'S:phosphorylation'?",
    )
    assert "bare three-letter" not in stderr

    code, stdout, stderr = run_cli(["show", "custom:MYRES"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'custom:MYRES'",
        "--residue-file",
    )

    code, stdout, stderr = run_cli(["show", "NOPE", "--json"], capsys)
    assert_clean_error(code, stdout, stderr, "unknown residue key 'NOPE'")

    custom = write_custom_file(workdir / "custom.json")
    code, stdout, stderr = run_cli(
        ["show", "custom:MYRES", "--residue-file", str(custom)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Key        : custom:MYRES" in stdout
    assert "Type       : custom" in stdout


def test_show_ccd_key_with_copied_cache_and_format_json(
    workdir, capsys
):
    cache = copy_ccd_fixtures(workdir)
    code, stdout, stderr = run_cli(
        [
            "show",
            "ccd:SEP",
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["key"] == "ccd:SEP"
    assert payload["source"] == "ccd"
    assert payload["kind"] == "ccd"
    assert payload["method"] == "ccd"
    assert payload["site"] == ""
    assert payload["equivalent_to"] is None
    assert payload["rotamer_count"] == 3
    assert payload["rotamer_source"] == "explicit"
    assert payload["rotamer_dihedrals"] == [
        ["N", "CA", "CB", "OG"],
        ["CA", "CB", "OG", "P"],
        ["CB", "OG", "P", "O1P"],
    ]
    json.dumps(payload, allow_nan=False)


def test_show_dash_paths_rejected_and_dash_key_is_not_stdin(
    workdir, capsys, monkeypatch
):
    monkeypatch.chdir(workdir)
    for argv, what in (
        (["show", "A", "--residue-file", "-"], "--residue-file"),
        (
            ["show", "custom:MYRES", "--residue-file", "-"],
            "--residue-file",
        ),
        (["show", "A", "--ccd-cache", "-"], "--ccd-cache"),
        (["show", "ccd:SEP", "--ccd-cache", "-"], "--ccd-cache"),
        (
            ["show", "A", "--json", "--residue-file", "-"],
            "--residue-file",
        ),
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == "error: {}\n".format(dash_error(what))

    code, stdout, stderr = run_cli(["show", "-"], capsys)
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("error: unknown residue key '-'")
    assert "not supported" not in stderr
    assert not (workdir / "-").exists()
