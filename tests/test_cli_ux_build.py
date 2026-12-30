"""CLI UX behavior of the build command (round 3).

These tests cover chain-id handling, validation toggles/fail-on-warnings,
CCD online/offline precedence, dry-run plans, quiet/verbose output, bare
legacy-sequence notes, reserved '-' paths, the output+manifest pair
transaction, success summaries and manifest/schema additions.
"""

import contextlib
import json
import os
import shutil
import tempfile
from pathlib import Path

import jsonschema
import pytest

from PeptideConstructor import PCcli
from PeptideConstructor import chemistry
from PeptideConstructor.cli import manifest as manifest_module
from PeptideConstructor.validation import ValidationIssue, ValidationReport

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
CCD_FIXTURES = TESTS_DIR / "ccd_fixtures"
SCHEMA_PATH = (
    REPO_ROOT / "PeptideConstructor" / "schemas" / "manifest.schema.json"
)
SINGLE_CHAIN_LAYOUT_SPACING_NOTE = (
    "note: --layout/--spacing have no effect for a single-chain build "
    "(they position multiple chains relative to each other)\n"
)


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


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


@contextlib.contextmanager
def chdir(path):
    previous = os.getcwd()
    os.chdir(str(path))
    try:
        yield
    finally:
        os.chdir(previous)


def pdb_chain_ids(path):
    chains = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM") and line[21] not in chains:
            chains.append(line[21])
    return chains


def pdb_residue_names(path, chain_id):
    names = []
    seen = set()
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM") or line[21] != chain_id:
            continue
        key = (line[21], line[22:26], line[26])
        if key in seen:
            continue
        seen.add(key)
        names.append(line[17:20].strip())
    return names


def header_user_lines(path):
    lines = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("USER"):
            break
        lines.append(line)
    return lines


def warning_report():
    return ValidationReport(
        issues=[
            ValidationIssue(
                severity="warning",
                code="synthetic_warning",
                residue_id=0,
                message="synthetic warning",
            )
        ]
    )


def error_report():
    return ValidationReport(
        issues=[
            ValidationIssue(
                severity="error",
                code="synthetic_error",
                residue_id=0,
                message="synthetic error",
            )
        ]
    )


def manifest_validator():
    schema = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator.check_schema(schema)
    return jsonschema.Draft202012Validator(schema)


def assert_manifest_valid(manifest):
    validator = manifest_validator()
    errors = [error.message for error in validator.iter_errors(manifest)]
    assert errors == [], errors


# ---------------------------------------------------------------------------
# Success summary and quiet mode
# ---------------------------------------------------------------------------


def test_success_message_single_and_quiet(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "==> Peptide 1A-2K has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)
    assert "May you good day" not in stdout
    assert pdb_chain_ids(out) == ["A"]

    quiet_out = workdir / "quiet.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(quiet_out), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert quiet_out.is_file()


def test_success_message_capped_models_and_multi_chain(workdir, capsys):
    out = workdir / "capped.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "-o",
            str(out),
            "--cap",
            "1",
            "--models",
            "2",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout == (
        "==> Peptide 1ACE-2A-3NME has been generated and saved to {} "
        "(chain A, models: 2, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)
    header = header_user_lines(out)
    assert header[0] == "USER  Residues : A=1ACE-2A-3NME"
    assert any(line.startswith("USER  Models : 2 ") for line in header)

    multi_out = workdir / "multi.pdb"
    spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "A", "cap": 1},
            ],
            "output": str(multi_out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout == (
        "==> Peptide A:1A-2K; B:1ACE-2A-3NME has been generated and saved "
        "to {} (chains: A, B, models: 1, validation: 0 error(s), "
        "0 warning(s)).\n"
    ).format(multi_out)


# ---------------------------------------------------------------------------
# Validation toggles and fail-on-warnings
# ---------------------------------------------------------------------------


def test_validation_override_flags_and_manifest_status(
    workdir, capsys, monkeypatch
):
    original = PCcli.validate_structure
    calls = []

    def spy(structure, **kwargs):
        calls.append(dict(kwargs))
        return original(structure, **kwargs)

    monkeypatch.setattr(PCcli, "validate_structure", spy)

    spec_off = write_json(
        workdir / "off.spec.json",
        {
            "schema_version": 1,
            "residues": "AK",
            "validate": False,
            "output": str(workdir / "off.pdb"),
            "manifest": str(workdir / "off.manifest.json"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_off)], capsys
    )
    assert code == 0, stderr
    assert calls == []
    assert "validation: skipped" in stdout
    manifest = json.loads(
        (workdir / "off.manifest.json").read_text(encoding="utf-8")
    )
    assert manifest["validation"] == {
        "ok": None,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }

    spec_on = write_json(
        workdir / "on.spec.json",
        {
            "schema_version": 1,
            "residues": "AK",
            "validate": False,
            "output": str(workdir / "on.pdb"),
            "manifest": str(workdir / "on.manifest.json"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_on), "--validate"], capsys
    )
    assert code == 0, stderr
    assert len(calls) == 1
    assert calls[0]["chain_id"] == "A"
    assert "validation: 0 error(s), 0 warning(s)" in stdout
    manifest = json.loads(
        (workdir / "on.manifest.json").read_text(encoding="utf-8")
    )
    assert manifest["validation"]["ok"] is True
    assert manifest["validation"]["errors"] == 0

    calls.clear()
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(workdir / "nov.pdb"),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert calls == []
    assert "validation: skipped" in stdout

    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(workdir / "both.pdb"),
            "--validate",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert not (workdir / "both.pdb").exists()


def test_fail_on_warnings_requires_validation(workdir, capsys):
    out = workdir / "out.pdb"
    man = workdir / "out.json"
    expected = (
        "error: --fail-on-warnings requires validation (do not combine with "
        "--no-validate / spec validate: false)\n"
    )
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "--no-validate",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr == expected
    assert not out.exists()
    assert not man.exists()

    spec = write_json(
        workdir / "off.spec.json",
        {
            "schema_version": 1,
            "residues": "AK",
            "validate": False,
            "output": str(out),
            "manifest": str(man),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr == expected
    assert not out.exists()
    assert not man.exists()


def test_fail_on_warnings_warning_counts_and_atomic_output(
    workdir, capsys, monkeypatch
):
    monkeypatch.setattr(
        PCcli,
        "validate_structure",
        lambda structure, **kwargs: warning_report(),
    )
    out = workdir / "warn.pdb"
    man = workdir / "warn.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(man)],
        capsys,
    )
    assert code == 0
    assert stderr.startswith("Validation: 0 error(s), 1 warning(s).")
    assert "synthetic warning" in stderr
    assert stdout == (
        "==> Peptide 1A-2K has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 1 warning(s)).\n"
    ).format(out)
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["validation"]["warnings"] == 1
    assert manifest["validation"]["ok"] is True

    out.write_text("OUT_SENTINEL", encoding="utf-8")
    man.write_text("MAN_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("Validation: 0 error(s), 1 warning(s).")
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"
    assert man.read_text(encoding="utf-8") == "MAN_SENTINEL"
    assert sorted(p.name for p in workdir.iterdir()) == [
        "warn.json",
        "warn.pdb",
    ]

    fresh_out = workdir / "fresh.pdb"
    fresh_man = workdir / "fresh.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(fresh_out),
            "--manifest",
            str(fresh_man),
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert not fresh_out.exists()
    assert not fresh_man.exists()

    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(workdir / "mm.pdb"),
            "--models",
            "2",
        ],
        capsys,
    )
    assert code == 0
    assert "validation: 0 error(s), 2 warning(s)" in stdout
    assert "across 2 model(s)" in stderr

    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(workdir / "quiet.pdb"), "--quiet"],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert "Validation: 0 error(s), 1 warning(s)." in stderr


def test_validation_error_returns_one_without_writing(
    workdir, capsys, monkeypatch
):
    monkeypatch.setattr(
        PCcli,
        "validate_structure",
        lambda structure, **kwargs: error_report(),
    )
    out = workdir / "err.pdb"
    man = workdir / "err.json"
    out.write_text("OUT_SENTINEL", encoding="utf-8")
    man.write_text("MAN_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(man)],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("Validation: 1 error(s), 0 warning(s).")
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"
    assert man.read_text(encoding="utf-8") == "MAN_SENTINEL"
    assert sorted(p.name for p in workdir.iterdir()) == [
        "err.json",
        "err.pdb",
    ]


def test_multi_chain_interchain_warning_counts_and_fail_on_warnings(
    workdir, capsys
):
    out = workdir / "clash.pdb"
    man = workdir / "clash.json"
    spec = write_json(
        workdir / "clash.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 0.0,
            "output": str(out),
            "manifest": str(man),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    assert "warning" in stderr.lower()
    manifest = json.loads(man.read_text(encoding="utf-8"))
    warnings = manifest["validation"]["warnings"]
    assert warnings > 0
    assert "validation: 0 error(s), {} warning(s)".format(warnings) in stdout
    assert "(chains: A, B, models: 1," in stdout

    out.write_text("OUT_SENTINEL", encoding="utf-8")
    man.write_text("MAN_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert "warning" in stderr.lower()
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"
    assert man.read_text(encoding="utf-8") == "MAN_SENTINEL"


# ---------------------------------------------------------------------------
# Chain ID handling
# ---------------------------------------------------------------------------


def test_chain_id_default_a_header_and_manifest(workdir, capsys):
    out = workdir / "a.pdb"
    man = workdir / "a.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(man)],
        capsys,
    )
    assert code == 0, stderr
    assert header_user_lines(out)[0] == "USER  Sequence : 1A-2K "
    assert pdb_chain_ids(out) == ["A"]
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["chain_id"] == "A"
    assert manifest["position_base"] == 0
    assert (
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s))."
        in stdout
    )


def test_chain_id_x_header_validation_manifest_and_chains_spec_match(
    workdir, capsys, monkeypatch
):
    original = PCcli.validate_structure
    calls = []

    def spy(structure, **kwargs):
        calls.append(dict(kwargs))
        return original(structure, **kwargs)

    monkeypatch.setattr(PCcli, "validate_structure", spy)

    out = workdir / "x.pdb"
    man = workdir / "x.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--chain-id",
            "X",
            "--manifest",
            str(man),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert pdb_chain_ids(out) == ["X"]
    assert calls and calls[0]["chain_id"] == "X"
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : X=1A-2K"
    assert not any(line.startswith("USER  Sequence") for line in lines)
    assert not any(line.startswith("USER  Models") for line in lines)
    assert (
        "(chain X, models: 1, validation: 0 error(s), 0 warning(s))."
        in stdout
    )
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["chain_id"] == "X"
    assert manifest["position_base"] == 0
    assert manifest["validation"]["ok"] is True
    assert_manifest_valid(manifest)

    spec = write_json(
        workdir / "x_spec.json",
        {
            "schema_version": 1,
            "chains": [{"chain_id": "X", "residues": "AK"}],
            "output": str(workdir / "x_spec.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    spec_lines = header_user_lines(workdir / "x_spec.pdb")

    def without_generated_at(items):
        return [
            line for line in items if not line.startswith("USER  generated at")
        ]

    assert without_generated_at(lines) == without_generated_at(spec_lines)


def test_chain_id_punctuation_header_map_stereo_and_manifest(
    workdir, capsys
):
    stereoisomers = write_json(workdir / "stereo.json", {"1": "alternate"})
    out = workdir / "colon.pdb"
    man = workdir / "colon.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K:fluorination,K",
            "-o",
            str(out),
            "--chain-id",
            ":",
            "--stereoisomers",
            str(stereoisomers),
            "--manifest",
            str(man),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert pdb_chain_ids(out) == [":"]
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : %3A=1A-2K:fluorination-3K"
    map_text = "".join(
        line[len("USER  Map : "):]
        for line in lines
        if line.startswith("USER  Map : ")
    )
    assert "%3A:2=K:fluorination(" in map_text
    assert "stereoisomer=alternate" in map_text
    assert (
        "(chain :, models: 1, validation: 0 error(s), 0 warning(s))."
        in stdout
    )
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["chain_id"] == ":"
    assert manifest["position_base"] == 0
    assert_manifest_valid(manifest)


def test_chain_id_custom_with_models_header_chain_entry_and_validation(
    workdir, capsys
):
    out = workdir / "mx.pdb"
    man = workdir / "mx.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--chain-id",
            "X",
            "--models",
            "2",
            "--manifest",
            str(man),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert pdb_chain_ids(out) == ["X"]
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : X=1A-2K"
    assert any(line.startswith("USER  Models : 2 ") for line in lines)
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["chain_id"] == "X"
    assert manifest["position_base"] == 0
    assert len(manifest["chains"]) == 1
    assert manifest["chains"][0]["chain_id"] == "X"
    assert manifest["validation"]["ok"] is True
    assert_manifest_valid(manifest)
    assert (
        "(chain X, models: 2, validation: 0 error(s), 0 warning(s))."
        in stdout
    )


@pytest.mark.parametrize(
    "bad",
    ["AB", "", " ", "\t", "A B", "\u00e9", "\x7f", "A\n"],
)
def test_invalid_chain_id_rejected(workdir, capsys, bad):
    out = workdir / "bad.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--chain-id", bad], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith(
        "error: chain_id must be a single printable non-whitespace ASCII "
        "character, got "
    )
    assert not out.exists()


def test_chain_id_rejected_with_chains_spec(workdir, capsys):
    spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "A"},
            ],
            "output": str(workdir / "multi.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--chain-id", "X"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr == (
        "error: --chain-id cannot be used with a spec file that defines "
        "'chains'; set chain_id on each chain entry instead\n"
    )
    assert not (workdir / "multi.pdb").exists()


# ---------------------------------------------------------------------------
# CCD online/offline precedence
# ---------------------------------------------------------------------------


def test_ccd_online_offline_precedence_over_spec(
    workdir, capsys, monkeypatch
):
    from PeptideConstructor.ccd_provider import CCDProvider as RealProvider

    seen = []

    class RecordingProvider(RealProvider):
        def __init__(self, *args, **kwargs):
            seen.append(kwargs.get("offline"))
            super().__init__(*args, **kwargs)

    monkeypatch.setattr(PCcli, "CCDProvider", RecordingProvider)

    base = {
        "schema_version": 1,
        "residues": "A,ccd:SEP,K",
        "ccd_cache": str(CCD_FIXTURES),
        "output": str(workdir / "ccd.pdb"),
    }
    spec_offline = write_json(
        workdir / "offline.spec.json", {**base, "ccd_offline": True}
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_offline)], capsys
    )
    assert code == 0, stderr
    assert seen[-1] is True

    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_offline), "--ccd-online"], capsys
    )
    assert code == 0, stderr
    assert seen[-1] is False

    spec_online = write_json(
        workdir / "online.spec.json", {**base, "ccd_offline": False}
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_online)], capsys
    )
    assert code == 0, stderr
    assert seen[-1] is False

    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_online), "--ccd-offline"], capsys
    )
    assert code == 0, stderr
    assert seen[-1] is True

    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec_online),
            "--ccd-online",
            "--ccd-offline",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""


# ---------------------------------------------------------------------------
# Dry run
# ---------------------------------------------------------------------------


def test_dry_run_plan_does_not_write_and_leaves_existing_files(
    workdir, capsys
):
    out = workdir / "out.pdb"
    man = workdir / "out.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout == "\n".join(
        [
            "Dry run: build",
            "sequence: 1A-2K (chain A)",
            "output: {} (pdb)".format(out),
            "manifest: {}".format(man),
            "models: 1",
            "layout: x spacing: 10.0",
            "validation: on (warnings fail: false)",
            "chemistry: off",
        ]
    ) + "\n"
    assert sorted(p.name for p in workdir.iterdir()) == []

    out.write_text("OUT_SENTINEL", encoding="utf-8")
    man.write_text("MAN_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "--dry-run",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0
    assert "Dry run: build" in stdout
    assert "has been generated" not in stdout
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"
    assert man.read_text(encoding="utf-8") == "MAN_SENTINEL"
    assert sorted(p.name for p in workdir.iterdir()) == [
        "out.json",
        "out.pdb",
    ]


def test_dry_run_plan_reflects_options_and_chains_spec(workdir, capsys):
    out = workdir / "out.cif"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--dry-run",
            "--no-validate",
            "--models",
            "3",
            "--layout",
            "origin",
            "--spacing",
            "5.5",
            "--cap",
            "1",
            "--chain-id",
            "X",
            "--format",
            "mmcif",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == SINGLE_CHAIN_LAYOUT_SPACING_NOTE
    assert "sequence: 1ACE-2A-3K-4NME (chain X)" in stdout
    assert "output: {} (mmcif)".format(out) in stdout
    assert "manifest: none" in stdout
    assert "models: 3" in stdout
    assert "layout: origin spacing: 5.5" in stdout
    assert "validation: off" in stdout
    assert not out.exists()

    spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "cap": 0,
                    "secondary_structure": "l",
                },
                {
                    "chain_id": "B",
                    "residues": "A",
                    "cap": 1,
                    "secondary_structure": "a",
                    "offset": [1.0, 2.0, 3.0],
                },
            ],
            "spacing": 4.0,
            "models": 2,
            "output": str(workdir / "multi.pdb"),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--dry-run"], capsys
    )
    assert code == 0
    assert stderr == ""
    lines = stdout.splitlines()
    assert lines[0] == "Dry run: build"
    assert lines[1] == "chains: 2"
    assert lines[2] == "chain A: 1A-2K cap=0 ss=l"
    assert lines[3] == (
        "chain B: 1ACE-2A-3NME cap=1 ss=a offset=[1.0, 2.0, 3.0]"
    )
    assert "spacing: 4.0" in stdout
    assert "models: 2" in stdout
    assert "validation: off" in stdout
    assert not (workdir / "multi.pdb").exists()


def test_single_chain_layout_spacing_note_quiet_defaults_and_multi_chain(
    workdir, capsys
):
    out = workdir / "spacing.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--spacing",
            "5.0",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == SINGLE_CHAIN_LAYOUT_SPACING_NOTE
    assert out.is_file()

    layout_out = workdir / "layout.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(layout_out),
            "--layout",
            "origin",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == SINGLE_CHAIN_LAYOUT_SPACING_NOTE
    assert layout_out.is_file()

    quiet_out = workdir / "quiet.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(quiet_out),
            "--layout",
            "origin",
            "--spacing",
            "5.5",
            "--quiet",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stdout == ""
    assert stderr == ""
    assert quiet_out.is_file()

    dry_out = workdir / "dry.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(dry_out),
            "--spacing",
            "5.5",
            "--dry-run",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == SINGLE_CHAIN_LAYOUT_SPACING_NOTE
    assert "layout: x spacing: 5.5" in stdout
    assert not dry_out.exists()

    default_out = workdir / "default.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(default_out),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert default_out.is_file()

    multi_out = workdir / "multi.pdb"
    multi_spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "A"},
            ],
            "layout": "origin",
            "spacing": 7.0,
            "output": str(multi_out),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(multi_spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    assert multi_out.is_file()


def test_single_chain_chains_spec_prints_layout_spacing_note_once(
    workdir, capsys
):
    out = workdir / "single_spec.pdb"
    spec = write_json(
        workdir / "single.spec.json",
        {
            "schema_version": 1,
            "chains": [{"chain_id": "A", "residues": "AK"}],
            "layout": "origin",
            "spacing": 4.0,
            "output": str(out),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == SINGLE_CHAIN_LAYOUT_SPACING_NOTE
    assert stderr.count("have no effect for a single-chain build") == 1
    assert out.is_file()


def test_build_help_mentions_single_chain_layout_spacing_note(capsys):
    code, stdout, stderr = run_cli(["build", "--help"], capsys)
    assert code == 0
    assert stderr == ""
    flat = " ".join(stdout.split())
    assert "has no effect for a single-chain build" in flat
    assert flat.count("has no effect for a single-chain build") == 2


def test_dry_run_reports_warnings_errors_and_fail_on_warnings(
    workdir, capsys, monkeypatch
):
    monkeypatch.setattr(
        PCcli,
        "validate_structure",
        lambda structure, **kwargs: warning_report(),
    )
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--dry-run"], capsys
    )
    assert code == 0
    assert "Dry run: build" in stdout
    assert "validation: on (warnings fail: false)" in stdout
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert not out.exists()

    out.write_text("OUT_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--dry-run",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert "Dry run: build" in stdout
    assert "validation: on (warnings fail: true)" in stdout
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"

    monkeypatch.setattr(
        PCcli,
        "validate_structure",
        lambda structure, **kwargs: error_report(),
    )
    err_out = workdir / "err.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(err_out), "--dry-run"], capsys
    )
    assert code == 1
    assert "Dry run: build" in stdout
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert not err_out.exists()


def test_dry_run_requires_output_path(workdir, capsys):
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "--dry-run"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert "no output path specified" in stderr


def test_dry_run_chemistry_plan_when_rdkit_available(workdir, capsys):
    if not chemistry.rdkit_available():
        pytest.skip("RDKit not available")
    out = workdir / "chem.pdb"
    man = workdir / "chem.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "--dry-run",
            "--add-hydrogens",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert (
        "chemistry: add_hydrogens=True optimize=False force_field=MMFF94 "
        "max_iters=200"
    ) in stdout
    assert "validation: off" in stdout
    assert not out.exists()
    assert not man.exists()


# ---------------------------------------------------------------------------
# Quiet/verbose and bare sequence notes
# ---------------------------------------------------------------------------


def test_verbose_summary_single_and_multi_chain(workdir, capsys):
    out = workdir / "v.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--verbose"], capsys
    )
    assert code == 0, stderr
    assert stdout.startswith(
        "==> Peptide 1A-2K has been generated and saved to {}".format(out)
    )
    assert stderr.startswith(
        "verbose: build chains=1 output={} format=pdb models=1 layout=x "
        "spacing=10.0 cap=0 validation=on chemistry=off".format(out)
    )
    assert "chain=A" in stderr
    assert out.is_file()

    out2 = workdir / "v2.cif"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out2),
            "--verbose",
            "--no-validate",
            "--models",
            "2",
            "--spacing",
            "5.0",
            "--layout",
            "origin",
            "--cap",
            "1",
            "--chain-id",
            "X",
            "--format",
            "mmcif",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr.startswith(
        "verbose: build chains=1 output={} format=mmcif models=2 layout=origin "
        "spacing=5.0 cap=1 validation=off chemistry=off".format(out2)
    )
    assert "chain=X" in stderr

    multi_out = workdir / "multi.pdb"
    spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "A"},
            ],
            "output": str(multi_out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--verbose"], capsys
    )
    assert code == 0, stderr
    assert stderr.startswith(
        "verbose: build chains=2 output={} format=pdb models=1 layout=x "
        "spacing=10.0 cap=per-chain validation=on chemistry=off".format(
            multi_out
        )
    )
    assert "chain_ids=A,B" in stderr


def test_bare_sequence_note_ace_nme_cached_ccd_and_quiet(workdir, capsys):
    out = workdir / "ace.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "ACE", "-o", str(out)], capsys
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s ACE' is interpreted as the legacy one-letter sequence "
        "1A-2C-3E; use --cap for ACE/NME caps or 'ccd:ACE' for a CCD "
        "component\n"
    )
    assert pdb_residue_names(out, "A") == ["ALA", "CYS", "GLU"]
    assert "==> Peptide 1A-2C-3E has been generated" in stdout

    out_nme = workdir / "nme.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "NME", "-o", str(out_nme)], capsys
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s NME' is interpreted as the legacy one-letter sequence "
        "1N-2M-3E; use --cap for ACE/NME caps or 'ccd:NME' for a CCD "
        "component\n"
    )
    assert pdb_residue_names(out_nme, "A") == ["ASN", "MET", "GLU"]

    quiet_out = workdir / "ace_quiet.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "ACE", "-o", str(quiet_out), "--quiet"], capsys
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert quiet_out.is_file()

    cache = workdir / "ccd_cache"
    cache.mkdir()
    shutil.copyfile(CCD_FIXTURES / "SEP.cif", cache / "SEP.cif")
    sep_out = workdir / "sep.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "SEP",
            "-o",
            str(sep_out),
            "--ccd-cache",
            str(cache),
            "--ccd-offline",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s SEP' is interpreted as the legacy one-letter sequence "
        "1S-2E-3P; use --cap for ACE/NME caps or 'ccd:SEP' for a CCD "
        "component\n"
    )
    assert pdb_residue_names(sep_out, "A") == ["SER", "GLU", "PRO"]
    assert "==> Peptide 1S-2E-3P has been generated" in stdout

    ordinary_out = workdir / "ordinary.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AKSK", "-o", str(ordinary_out)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""

    tokens_out = workdir / "tokens.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,C,E", "-o", str(tokens_out)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""

    spec = write_json(
        workdir / "ace.spec.json",
        {
            "schema_version": 1,
            "residues": "ACE",
            "output": str(workdir / "ace_spec.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s ACE' is interpreted as the legacy one-letter sequence "
        "1A-2C-3E; use --cap for ACE/NME caps or 'ccd:ACE' for a CCD "
        "component\n"
    )


# ---------------------------------------------------------------------------
# Output+manifest pair transaction
# ---------------------------------------------------------------------------


def test_pair_transaction_writes_both_and_preserves_modes(workdir, capsys):
    out = workdir / "pair.pdb"
    man = workdir / "pair.json"
    out.write_text("OLD", encoding="utf-8")
    man.write_text("OLD", encoding="utf-8")
    os.chmod(out, 0o600)
    os.chmod(man, 0o640)
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(man)],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert pdb_chain_ids(out) == ["A"]
    manifest = json.loads(man.read_text(encoding="utf-8"))
    assert manifest["chain_id"] == "A"
    assert sorted(p.name for p in workdir.iterdir()) == [
        "pair.json",
        "pair.pdb",
    ]
    assert os.stat(out).st_mode & 0o777 == 0o600
    assert os.stat(man).st_mode & 0o777 == 0o640


def test_pair_transaction_long_manifest_name_leaves_no_output(
    workdir, capsys
):
    out = workdir / "out.pdb"
    long_manifest = workdir / ("m" * 300)
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(long_manifest),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith(
        "error: could not write manifest file '{}'".format(long_manifest)
    )
    assert "File name too long" in stderr
    assert not out.exists()
    assert sorted(p.name for p in workdir.iterdir()) == []

    out.write_text("OUT_SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(long_manifest),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 1
    assert out.read_text(encoding="utf-8") == "OUT_SENTINEL"
    assert sorted(p.name for p in workdir.iterdir()) == ["out.pdb"]


# ---------------------------------------------------------------------------
# Reserved '-' paths
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "argv,what",
    [
        (["build", "-s", "AK", "-o", "-"], "--output"),
        (
            ["build", "-s", "AK", "-o", "out.pdb", "--manifest", "-"],
            "--manifest",
        ),
        (["build", "--spec", "-"], "--spec"),
        (
            [
                "build",
                "-s",
                "AK",
                "-o",
                "out.pdb",
                "--residue-file",
                "-",
            ],
            "--residue-file",
        ),
        (
            ["build", "-s", "AK", "-o", "out.pdb", "--rotamers", "-"],
            "--rotamers",
        ),
        (
            [
                "build",
                "-s",
                "AK",
                "-o",
                "out.pdb",
                "--stereoisomers",
                "-",
            ],
            "--stereoisomers",
        ),
        (
            ["build", "-s", "AK", "-o", "out.pdb", "--ccd-cache", "-"],
            "--ccd-cache",
        ),
    ],
)
def test_dash_paths_rejected_and_no_literal_dash_file(
    workdir, capsys, argv, what
):
    with chdir(workdir):
        code, stdout, stderr = run_cli(argv, capsys)
    assert code == 1
    assert stdout == ""
    assert stderr == (
        "error: {} '-' is not supported: provide a file path "
        "(stdin/stdout conventions are not implemented)\n"
    ).format(what)
    assert sorted(p.name for p in workdir.iterdir()) == []


@pytest.mark.parametrize(
    "payload,what",
    [
        (
            {"schema_version": 1, "residues": "AK", "output": "-"},
            "spec 'output'",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "output": "out.pdb",
                "manifest": "-",
            },
            "spec 'manifest'",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "output": "out.pdb",
                "residue_files": ["-"],
            },
            "spec 'residue_files[0]'",
        ),
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "output": "out.pdb",
                "ccd_cache": "-",
            },
            "spec 'ccd_cache'",
        ),
    ],
)
def test_dash_paths_from_spec_rejected(
    workdir, capsys, payload, what
):
    spec = write_json(workdir / "spec.json", payload)
    with chdir(workdir):
        code, stdout, stderr = run_cli(
            ["build", "--spec", str(spec)], capsys
        )
    assert code == 1
    assert stdout == ""
    assert stderr == (
        "error: {} '-' is not supported: provide a file path "
        "(stdin/stdout conventions are not implemented)\n"
    ).format(what)
    assert sorted(p.name for p in workdir.iterdir()) == ["spec.json"]


# ---------------------------------------------------------------------------
# Manifest fields/schema and chemistry error message
# ---------------------------------------------------------------------------


def test_manifest_chain_id_position_base_and_schema_validation(
    workdir, capsys
):
    validator = manifest_validator()

    single_out = workdir / "single.pdb"
    single_man = workdir / "single.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,S:phosphorylation,K",
            "-o",
            str(single_out),
            "--manifest",
            str(single_man),
        ],
        capsys,
    )
    assert code == 0, stderr
    single = json.loads(single_man.read_text(encoding="utf-8"))
    assert single["chain_id"] == "A"
    assert single["position_base"] == 0
    assert [entry["position"] for entry in single["residues"]] == [0, 1, 2]
    assert list(validator.iter_errors(single)) == []

    x_out = workdir / "x.pdb"
    x_man = workdir / "x.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(x_out),
            "--chain-id",
            "X",
            "--manifest",
            str(x_man),
        ],
        capsys,
    )
    assert code == 0, stderr
    x_manifest = json.loads(x_man.read_text(encoding="utf-8"))
    assert x_manifest["chain_id"] == "X"
    assert x_manifest["position_base"] == 0
    assert list(validator.iter_errors(x_manifest)) == []

    multi_out = workdir / "multi.pdb"
    multi_man = workdir / "multi.json"
    multi_spec = write_json(
        workdir / "multi.spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "A", "cap": 1},
            ],
            "output": str(multi_out),
            "manifest": str(multi_man),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(multi_spec)], capsys
    )
    assert code == 0, stderr
    multi = json.loads(multi_man.read_text(encoding="utf-8"))
    assert multi["position_base"] == 0
    assert "chain_id" not in multi
    assert list(validator.iter_errors(multi)) == []

    nv_out = workdir / "nv.pdb"
    nv_man = workdir / "nv.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(nv_out),
            "--no-validate",
            "--manifest",
            str(nv_man),
        ],
        capsys,
    )
    assert code == 0, stderr
    nv_manifest = json.loads(nv_man.read_text(encoding="utf-8"))
    assert nv_manifest["validation"] == {
        "ok": None,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }
    assert list(validator.iter_errors(nv_manifest)) == []

    noop_spec = write_json(
        workdir / "noop.spec.json",
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {},
            "output": str(workdir / "noop.pdb"),
            "manifest": str(workdir / "noop.json"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(noop_spec)], capsys
    )
    assert code == 0, stderr
    noop_manifest = json.loads(
        (workdir / "noop.json").read_text(encoding="utf-8")
    )
    assert noop_manifest["chemistry"] is None
    assert list(validator.iter_errors(noop_manifest)) == []

    if chemistry.rdkit_available():
        chem_out = workdir / "chem.pdb"
        chem_man = workdir / "chem.json"
        code, stdout, stderr = run_cli(
            [
                "build",
                "-s",
                "AK",
                "-o",
                str(chem_out),
                "--add-hydrogens",
                "--manifest",
                str(chem_man),
            ],
            capsys,
        )
        assert code == 0, stderr
        chem_manifest = json.loads(chem_man.read_text(encoding="utf-8"))
        assert chem_manifest["chemistry"]["optimize"] is False
        assert "chemistry: enabled" in stdout
        assert list(validator.iter_errors(chem_manifest)) == []

    assert list(validator.iter_errors(dict(x_manifest, position_base=1)))
    assert list(validator.iter_errors(dict(multi, position_base=1)))
    for bad_chain in ("AB", "", "A\n", " "):
        assert list(
            validator.iter_errors(dict(x_manifest, chain_id=bad_chain))
        )
    legacy = {
        key: value
        for key, value in single.items()
        if key not in ("chain_id", "position_base")
    }
    assert list(validator.iter_errors(legacy)) == []


def test_single_model_validation_helpers_chain_id_backward_compatible():
    issue = ValidationIssue(
        severity="warning",
        code="synthetic",
        residue_id=1,
        message="synthetic",
    )
    reports = [(0, ValidationReport(issues=[issue]))]
    default_payload = manifest_module.single_model_validation_payload(reports)
    assert default_payload["issues"][0]["chain_id"] == "A"
    assert default_payload["issues"][0]["model_id"] == 0
    x_payload = manifest_module.single_model_validation_payload(
        reports, chain_id="X"
    )
    assert x_payload["issues"][0]["chain_id"] == "X"
    assert "chain X" in manifest_module.single_model_validation_summary_text(
        reports, chain_id="X"
    )
    assert "chain A" in manifest_module.single_model_validation_summary_text(
        reports
    )


def test_cli_max_iters_error_mentions_flag(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--optimize",
            "MMFF94",
            "--max-iters",
            "2000000",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "--max-iters" in stderr
    assert "max_iters" in stderr
    assert ">= 1" in stderr
    assert "1000000" in stderr
    assert not out.exists()


def test_basic_build_regression_and_manifest_fields(workdir, capsys):
    out = workdir / "basic.pdb"
    man = workdir / "basic.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(man),
            "-ss",
            "a",
            "--cap",
            "1",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert header_user_lines(out)[0] == "USER  Sequence : 1ACE-2A-3K-4NME "
    assert pdb_residue_names(out, "A") == ["ACE", "ALA", "LYS", "NME"]
    manifest = json.loads(man.read_text(encoding="utf-8"))
    for key in (
        "schema_version",
        "tool_version",
        "input",
        "chain_id",
        "position_base",
        "residues",
        "cap",
        "secondary_structure",
        "rotamers",
        "stereoisomers",
        "models",
        "spacing",
        "layout",
        "format",
        "output",
        "catalog",
        "validation",
        "chemistry",
    ):
        assert key in manifest
    assert manifest["cap"] == 1
    assert manifest["chain_id"] == "A"
    assert manifest["position_base"] == 0
    assert manifest["models"] == 1
    assert manifest["layout"] == "x"
    assert manifest["spacing"] == 10.0
    assert manifest["format"] == "pdb"
    assert manifest["validation"]["ok"] is True
    assert_manifest_valid(manifest)
