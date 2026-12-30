"""UX regression tests for warning streams, error wording and shell completion.

All temporary files live in an auto-cleaned directory inside ``tests``.
"""

import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import (
    PCcli,
    ResidueCatalog,
    append_residues,
    build_peptide,
)
from PeptideConstructor.api import seq2pep
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.rotamers import normalize_rotamer_mapping

TESTS_DIR = Path(__file__).resolve().parent
SCRIPTS_DIR = TESTS_DIR.parent / "scripts"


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


# ---------------------------------------------------------------------------
# Warning streams
# ---------------------------------------------------------------------------


def test_warn_d_preset_writes_to_stderr_only(capsys):
    build_peptide("aA", secondary_structure="a")
    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err.startswith("\n=== Warning : ")
    assert "D-rich peptides" in captured.err
    assert "'la' or 'lb'" in captured.err
    assert captured.err.endswith(" ===\n\n")


def test_warn_proline_writes_to_stderr_only(capsys):
    build_peptide("P", secondary_structure="a")
    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err.startswith("\n=== Warning : ")
    assert "Applying helix preset 'a' to Proline or D-Proline" in captured.err
    assert captured.err.endswith(" ===\n\n")


def test_clean_build_writes_no_warning(capsys):
    build_peptide("AA", secondary_structure="a")
    captured = capsys.readouterr()

    assert captured.out == ""
    assert "Warning" not in captured.err


def test_seq2pep_and_append_api_warnings_go_to_stderr(capsys):
    seq2pep("aA", ss="a")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "=== Warning" in captured.err
    assert "D-rich peptides" in captured.err

    structure = build_peptide("A")
    capsys.readouterr()
    append_residues(structure, ["a"], secondary_structure="a")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "=== Warning" in captured.err
    assert "D-rich peptides" in captured.err


def test_cli_build_sends_d_preset_warning_to_stderr(workdir, capsys):
    out = workdir / "d_helix.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "aA", "-o", str(out), "-ss", "a"], capsys
    )

    assert code == 0
    assert "Warning" not in stdout
    assert "D-rich peptides" not in stdout
    assert "=== Warning" in stderr
    assert "D-rich peptides" in stderr
    assert "'la' or 'lb'" in stderr
    assert out.is_file()


def test_cli_build_sends_proline_warning_to_stderr(workdir, capsys):
    out = workdir / "proline.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "P", "-o", str(out), "-ss", "a"], capsys
    )

    assert code == 0
    assert "Warning" not in stdout
    assert "Proline" not in stdout
    assert "=== Warning" in stderr
    assert "Applying helix preset 'a' to Proline or D-Proline" in stderr
    assert out.is_file()


def test_cli_append_sends_d_preset_warning_to_stderr(workdir, capsys):
    base = workdir / "base.pdb"
    code, _, _ = run_cli(["build", "-s", "AK", "-o", str(base)], capsys)
    assert code == 0

    out = workdir / "appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(out),
            "-s",
            "a",
            "-ss",
            "a",
        ],
        capsys,
    )

    assert code == 0
    assert "Warning" not in stdout
    assert "D-rich peptides" not in stdout
    assert "=== Warning" in stderr
    assert "D-rich peptides" in stderr
    assert out.is_file()


# ---------------------------------------------------------------------------
# Rotamer / stereoisomer index errors
# ---------------------------------------------------------------------------


def test_rotamer_out_of_range_message_explains_index_base():
    with pytest.raises(ValueError) as excinfo:
        build_peptide("AK", rotamers={5: [60.0]})
    message = str(excinfo.value)

    assert "rotamers index 5 is out of range for a sequence of length 2" in message
    assert "0-based input residue indices" in message
    assert "not 1-based header/PDB residue numbers" in message
    assert "valid indices 0..1" in message


def test_rotamer_out_of_range_on_empty_sequence_reports_no_valid_indices():
    with pytest.raises(ValueError) as excinfo:
        normalize_rotamer_mapping({0: [60.0]}, 0)
    message = str(excinfo.value)

    assert "rotamers index 0 is out of range for a sequence of length 0" in message
    assert "0-based input residue indices" in message
    assert "not 1-based header/PDB residue numbers" in message
    assert "no valid residue indices" in message


@pytest.mark.parametrize("index", [5, -1])
def test_stereoisomer_out_of_range_message_explains_index_base(index):
    with pytest.raises(ValueError) as excinfo:
        build_peptide("AK", stereoisomers={index: "alternate"})
    message = str(excinfo.value)

    assert (
        "stereoisomers index {} is out of range for a sequence of length 2".format(
            index
        )
        in message
    )
    assert "0-based input residue indices" in message
    assert "not 1-based header/PDB residue numbers" in message
    assert "valid indices 0..1" in message


def test_cli_rotamer_and_stereoisomer_errors_keep_index_clarification(
    workdir, capsys
):
    rotamers_file = workdir / "rotamers.json"
    rotamers_file.write_text(json.dumps({"3": [60.0]}), encoding="utf-8")
    out = workdir / "never.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "--rotamers",
            str(rotamers_file),
            "-o",
            str(out),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "rotamers index 3 is out of range for a sequence of length 2" in stderr
    assert "0-based input residue indices" in stderr
    assert "not 1-based header/PDB residue numbers" in stderr
    assert "valid indices 0..1" in stderr
    assert not out.exists()

    stereoisomers_file = workdir / "stereoisomers.json"
    stereoisomers_file.write_text(
        json.dumps({"3": "alternate"}), encoding="utf-8"
    )
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "--stereoisomers",
            str(stereoisomers_file),
            "-o",
            str(out),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert (
        "stereoisomers index 3 is out of range for a sequence of length 2"
        in stderr
    )
    assert "0-based input residue indices" in stderr
    assert "not 1-based header/PDB residue numbers" in stderr
    assert "valid indices 0..1" in stderr
    assert not out.exists()


# ---------------------------------------------------------------------------
# CCD error wording
# ---------------------------------------------------------------------------


def test_ccd_offline_missing_cache_error_is_cli_and_api_friendly(workdir):
    cache = workdir / "missing_cache"
    provider = CCDProvider(cache_dir=cache, offline=True)
    with pytest.raises(FileNotFoundError) as excinfo:
        provider.resolve_spec("SEP")
    message = str(excinfo.value)

    assert (
        "CCD component 'SEP' CIF not found in cache at {}".format(
            cache / "SEP.cif"
        )
        in message
    )
    assert "offline mode forbids network access" in message
    assert "Place SEP.cif in {}".format(cache) in message
    assert "CLI: omit --ccd-offline" in message
    assert "API: offline=False" in message
    assert "https://files.rcsb.org/ligands/view/SEP.cif" in message
    assert "create CCDProvider" not in message
    assert "offline=True forbids" not in message
    assert not cache.exists()


def test_cli_show_ccd_offline_missing_cache_error_is_cli_friendly(
    workdir, capsys
):
    cache = workdir / "cli_missing_cache"
    code, stdout, stderr = run_cli(
        ["show", "ccd:SEP", "--ccd-cache", str(cache), "--ccd-offline"],
        capsys,
    )

    assert code == 1
    assert stdout == ""
    assert stderr.startswith("error: ")
    assert "CCD component 'SEP' CIF not found in cache at" in stderr
    assert "offline mode forbids network access" in stderr
    assert "CLI: omit --ccd-offline" in stderr
    assert "API: offline=False" in stderr
    assert "create CCDProvider" not in stderr
    assert "offline=True forbids" not in stderr
    assert not cache.exists()


def test_catalog_missing_ccd_provider_error_is_cli_and_api_friendly():
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog().resolve_key("ccd:SEP")
    message = str(excinfo.value)

    assert (
        "CCD residue key 'ccd:SEP' requires a configured CCD provider"
        in message
    )
    assert "CLI: pass --ccd-cache DIR" in message
    assert "omit --ccd-offline to allow fetching" in message
    assert "ResidueCatalog(ccd_provider=CCDProvider(...))" in message
    assert "once CCD integration" not in message
    assert "create CCDProvider" not in message


# ---------------------------------------------------------------------------
# Shell completion scripts
# ---------------------------------------------------------------------------


def test_bash_completion_script_has_valid_syntax():
    bash_script = SCRIPTS_DIR / "PCcli_completion.bash"
    assert bash_script.is_file()
    assert bash_script.stat().st_size > 0
    result = subprocess.run(
        ["bash", "-n", str(bash_script)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.skipif(shutil.which("zsh") is None, reason="zsh is not installed")
def test_zsh_completion_script_has_valid_syntax():
    zsh_script = SCRIPTS_DIR / "PCcli_completion.zsh"
    assert zsh_script.is_file()
    assert zsh_script.stat().st_size > 0
    result = subprocess.run(
        ["zsh", "-n", str(zsh_script)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


def test_completion_scripts_cover_commands_options_and_paths():
    bash_text = (SCRIPTS_DIR / "PCcli_completion.bash").read_text(
        encoding="utf-8"
    )
    zsh_text = (SCRIPTS_DIR / "PCcli_completion.zsh").read_text(
        encoding="utf-8"
    )
    subcommands = ("build", "append", "validate", "list", "show", "help")
    options = (
        "-h",
        "--help",
        "--version",
        "-q",
        "--quiet",
        "-v",
        "--verbose",
        "--dry-run",
        "--chain-id",
        "--validate",
        "--no-validate",
        "--fail-on-warnings",
        "--input-format",
        "--output-format",
        "--manifest",
        "--in-place",
        "--ccd-online",
        "--ccd-offline",
        "--ccd-cache",
        "--json",
        "--format",
        "--output",
        "-o",
        "--model-index",
        "--residue-file",
        "--spec",
        "--rotamers",
        "--stereoisomers",
        "-i",
        "--input",
    )
    for label, text in (("bash", bash_text), ("zsh", zsh_text)):
        for token in subcommands + options:
            assert token in text, "{} completion missing {!r}".format(
                label, token
            )

    assert "compgen -W" in bash_text
    assert "COMPREPLY" in bash_text
    assert "compgen -d" in bash_text
    assert "complete -F _pccli PCcli" in bash_text

    assert zsh_text.startswith("#compdef PCcli\n")
    assert "_arguments" in zsh_text
    assert "_files" in zsh_text
    assert "_describe" in zsh_text
    assert "_files -/" in zsh_text


def test_bash_completion_offers_subcommands_options_and_paths(workdir):
    bash_script = SCRIPTS_DIR / "PCcli_completion.bash"
    (workdir / "spec.json").write_text("{}", encoding="utf-8")
    (workdir / "ccd_cache").mkdir()
    probe = r'''
source "$1"
complete_case() {
    local label="$1"
    shift
    COMP_WORDS=("$@")
    COMP_CWORD=$(( ${#COMP_WORDS[@]} - 1 ))
    COMPREPLY=()
    _pccli
    printf '%s=%s\n' "$label" "${COMPREPLY[*]}"
}
complete_case subcommands PCcli ""
complete_case build_opts PCcli build "--dr"
complete_case version_opt PCcli build "--ver"
complete_case spec_file PCcli build --spec ""
complete_case ccd_dir PCcli build --ccd-cache ""
'''
    result = subprocess.run(
        ["bash", "-c", probe, "bash", str(bash_script)],
        cwd=str(workdir),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    results = dict(
        line.split("=", 1)
        for line in result.stdout.splitlines()
        if "=" in line
    )
    assert set(results["subcommands"].split()) == {
        "build",
        "append",
        "validate",
        "list",
        "show",
        "help",
    }
    assert "--dry-run" in results["build_opts"].split()
    assert "--version" in results["version_opt"].split()
    assert "spec.json" in results["spec_file"].split()
    assert "ccd_cache" in results["ccd_dir"].split()
    assert "spec.json" not in results["ccd_dir"].split()
