"""Architecture contract tests for the PCcli compatibility shim and cli package."""

import ast
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
PACKAGE_ROOT = REPO_ROOT / "PeptideConstructor"


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(Path(__file__).parent)) as directory:
        yield Path(directory)


def _subprocess_env(workdir):
    env = os.environ.copy()
    python_path = [str(REPO_ROOT)]
    if env.get("PYTHONPATH"):
        python_path.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(python_path)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PEPTIDECONSTRUCTOR_CCD_CACHE"] = str(workdir / "ccd-cache")
    env["XDG_CACHE_HOME"] = str(workdir / "xdg-cache")
    return env


def test_pccli_shim_entry_points_and_cli_reexports():
    import PeptideConstructor
    from PeptideConstructor import PCcli
    from PeptideConstructor import cli
    from PeptideConstructor.api import seq2pep as api_seq2pep

    assert callable(PCcli.main)
    assert PCcli.main is cli.main
    assert callable(PCcli.seq2pep)
    assert PCcli.seq2pep is api_seq2pep
    assert PCcli.seq2pep is cli.seq2pep
    assert issubclass(PCcli.CLIError, Exception)
    assert issubclass(cli.CLIError, Exception)
    assert PCcli.CLIError is cli.CLIError
    assert "main" in PCcli.__all__
    assert "seq2pep" in PCcli.__all__
    assert "main" in cli.__all__
    assert "seq2pep" in cli.__all__
    assert PeptideConstructor.__version__


def test_pccli_shim_compatibility_attributes_exist():
    from PeptideConstructor import PCcli

    compatibility_names = (
        # entry points / classes
        "main",
        "seq2pep",
        "CLIError",
        "validate_structure",
        "_StrictJSONError",
        "_ResidueInfo",
        "_ParsedSequence",
        "_BuildInputs",
        "_COMMAND_HANDLERS",
        # common helpers and constants
        "_PRESETS",
        "_PRESET_SET",
        "_SUBCOMMANDS",
        "_SPEC_KEYS",
        "_CHAIN_SPEC_KEYS",
        "_OUTPUT_FORMATS",
        "_TERMINI",
        "_ROTAMER_KEY_RE",
        "_TOKEN_SPLIT_RE",
        "_ASCII_LETTERS_RE",
        "_ONE_LETTER_RE",
        "_CAPS",
        "_CUSTOM_PREFIX",
        "_CCD_PREFIX",
        "_CONTROL_CHARS_RE",
        "_print_error",
        "_sanitize_display",
        "_format_suggestions",
        "_strip_embedded_suggestions",
        "_call_or_none",
        "_provenance_to_dict",
        "_format_provenance",
        "_json_safe",
        "_issue_to_dict",
        "_validation_summary_text",
        "_dedupe_strings",
        "_dedupe_residue_paths",
        "_has_trailing_path_separator",
        "_default_output_mode",
        "_target_output_mode",
        "_ensure_parent_dir",
        "_path_identity",
        "_write_text_atomic",
        "_parse_structure_input",
        "_parse_pdb_structure",
        "_serialize_structure",
        "_resolve_output_format",
        # catalog and parsing helpers
        "_safe_suggestions",
        "_metadata_index",
        "_is_custom_key",
        "_is_alias_key",
        "_is_library_key",
        "_catalog_error_detail",
        "_load_catalog",
        "_catalog_for_command",
        "_resolve_known_token",
        "_parse_token",
        "_parse_sequence_value",
        "_legacy_residue_infos",
        "_capped_sequence_tokens",
        "_parse_cli_ss",
        "_json_object_no_duplicates",
        "_reject_json_constant",
        "_strict_json_float",
        "_find_non_finite_json",
        "_is_non_finite_number",
        "_load_strict_json_document",
        "_validate_rotamers_mapping_value",
        "_load_rotamers_file",
        "_rotamers_to_manifest",
        "_validate_spec_secondary_structure",
        "_validate_spec_chain_id",
        "_load_spec",
        # headers and commands
        "_wrap_user_record",
        "_format_map_entry",
        "_build_map_entries",
        "_build_pdb_header",
        "_build_multi_chain_pdb_header",
        "_check_build_path_collisions",
        "_resolve_build_inputs",
        "_manifest_residue_entry",
        "_validation_payload",
        "_multi_validation_payload",
        "_multi_validation_summary_text",
        "_chain_manifest_entry",
        "_catalog_payload",
        "_build_single_manifest",
        "_build_multi_manifest",
        "_command_build",
        "_extract_output_settings",
        "_build_single_chain_command",
        "_build_multi_chain_command",
        "_modified_terminal_message",
        "_check_append_output_collisions",
        "_command_append",
        "_command_validate",
        "_entry_is_custom",
        "_entry_search_text",
        "_cell",
        "_entry_mode_eq",
        "_list_overview",
        "_list_table",
        "_command_list",
        "_command_show",
        # argument parser helpers
        "_positive_int_arg",
        "_nonnegative_finite_float_arg",
        "_terminus_arg",
        "_add_ccd_arguments",
        "_add_build_arguments",
        "_create_build_parser",
        "_add_append_parser",
        "_add_validate_parser",
        "_add_list_parser",
        "_add_show_parser",
        "_create_root_parser",
    )
    for name in compatibility_names:
        assert hasattr(PCcli, name), name


def test_cli_module_imports_have_no_data_network_or_cache_side_effects(workdir):
    script = """
import os
import sys

opens = []
network_events = []

def audit_hook(event, args):
    if event == "open" and args:
        opens.append(str(args[0]))
    elif event.startswith(("socket.", "urllib.")):
        network_events.append(event)

sys.addaudithook(audit_hook)

import PeptideConstructor.cli
import PeptideConstructor.cli.append
import PeptideConstructor.cli.build
import PeptideConstructor.cli.catalog
import PeptideConstructor.cli.common
import PeptideConstructor.cli.compat
import PeptideConstructor.cli.headers
import PeptideConstructor.cli.list_show
import PeptideConstructor.cli.manifest
import PeptideConstructor.cli.parse
import PeptideConstructor.cli.parsers
import PeptideConstructor.cli.spec
import PeptideConstructor.cli.validate
from PeptideConstructor import PCcli

assert not [path for path in opens if path.endswith("residue_library.json")], opens
assert not network_events, network_events
assert not os.path.exists(os.environ["PEPTIDECONSTRUCTOR_CCD_CACHE"])
assert not os.path.exists(os.environ["XDG_CACHE_HOME"])
print("side-effect-free")
"""
    result = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(REPO_ROOT),
        env=_subprocess_env(workdir),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "side-effect-free"


def test_pccli_main_help_version_and_no_args(capsys):
    from PeptideConstructor import PCcli
    import PeptideConstructor

    assert PCcli.main([]) == 0
    captured = capsys.readouterr()
    assert "usage: PCcli" in captured.out
    assert captured.err == ""

    assert PCcli.main(["--help"]) == 0
    captured = capsys.readouterr()
    assert "usage: PCcli" in captured.out
    assert captured.err == ""

    assert PCcli.main(["build", "--help"]) == 0
    captured = capsys.readouterr()
    assert "usage: PCcli build" in captured.out
    assert captured.err == ""

    assert PCcli.main(["--version"]) == 0
    captured = capsys.readouterr()
    assert captured.out.strip() == "PCcli {}".format(
        PeptideConstructor.__version__
    )
    assert captured.err == ""


def test_python_m_pccli_module_entry_subprocess(workdir):
    import PeptideConstructor

    env = _subprocess_env(workdir)
    version_result = subprocess.run(
        [sys.executable, "-m", "PeptideConstructor.PCcli", "--version"],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
    )
    assert version_result.returncode == 0, version_result.stderr
    assert version_result.stdout.strip() == "PCcli {}".format(
        PeptideConstructor.__version__
    )
    assert version_result.stderr == ""

    help_result = subprocess.run(
        [sys.executable, "-m", "PeptideConstructor.PCcli"],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
    )
    assert help_result.returncode == 0, help_result.stderr
    assert "usage: PCcli" in help_result.stdout
    assert help_result.stderr == ""


def test_shim_monkeypatch_affects_runtime_seams(workdir, monkeypatch, capsys):
    from PeptideConstructor import PCcli

    monkeypatch.setattr(
        PCcli, "_safe_suggestions", lambda catalog, token: ["custom:FAKE"]
    )
    code = PCcli.main(
        ["build", "-s", "A,X:y", "-o", str(workdir / "never.pdb")]
    )
    captured = capsys.readouterr()
    assert code == 1
    assert captured.out == ""
    assert captured.err.startswith("error: ")
    assert "custom:FAKE" in captured.err
    assert not (workdir / "never.pdb").exists()

    original_write = PCcli._write_text_atomic
    writes = []

    def spy_write(path, content, what="output"):
        writes.append((str(path), what))
        return original_write(path, content, what=what)

    monkeypatch.setattr(PCcli, "_write_text_atomic", spy_write)
    output = workdir / "seam.pdb"
    code = PCcli.main(
        ["build", "-s", "AK", "-o", str(output), "--no-validate"]
    )
    captured = capsys.readouterr()
    assert code == 0, captured.err
    assert writes == [(str(output), "output")]
    assert output.is_file()


def test_package_sources_parse_with_python_310_syntax():
    package_files = sorted(PACKAGE_ROOT.rglob("*.py"))
    cli_files = sorted((PACKAGE_ROOT / "cli").glob("*.py"))
    assert (PACKAGE_ROOT / "PCcli.py") in package_files
    assert len(cli_files) >= 9
    for path in package_files:
        source = path.read_text(encoding="utf-8")
        ast.parse(source, filename=str(path), feature_version=(3, 10))


def test_setup_python_requires_and_classifiers():
    setup_source = (REPO_ROOT / "setup.py").read_text(encoding="utf-8")
    tree = ast.parse(setup_source)
    setup_calls = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "setup"
    ]
    assert len(setup_calls) == 1
    keywords = {
        keyword.arg: keyword.value
        for keyword in setup_calls[0].keywords
        if keyword.arg is not None
    }
    python_requires = ast.literal_eval(keywords["python_requires"])
    match = re.fullmatch(r">=\s*3\.(\d+)", python_requires)
    assert match is not None, python_requires
    assert int(match.group(1)) >= 10
    assert "3.7" not in setup_source

    classifiers = ast.literal_eval(keywords["classifiers"])
    for minor in ("3.10", "3.11", "3.12", "3.13"):
        assert (
            "Programming Language :: Python :: {}".format(minor)
            in classifiers
        )
    entry_points = ast.literal_eval(keywords["entry_points"])
    assert "PCcli = PeptideConstructor.PCcli:main" in entry_points[
        "console_scripts"
    ]
