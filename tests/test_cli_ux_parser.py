"""Parser/dispatch UX tests for the PCcli command line interface.

These tests exercise the argument parser and dispatch layer directly: option
abbreviation rejection, subcommand usage/error routing, help/version commands,
global flags, enum/cap normalization, the namespace contract consumed by the
command handlers, and help examples/documentation.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import PCcli
from PeptideConstructor.cli import (
    create_build_parser,
    create_command_parser,
    create_root_parser,
)
from PeptideConstructor.cli.common import SUBCOMMANDS
from PeptideConstructor import __version__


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


def parse_command(name, argv):
    return create_command_parser(name).parse_args(list(argv))


def parse_build(argv):
    return create_build_parser().parse_args(list(argv))


@pytest.fixture
def workdir():
    with tempfile.TemporaryDirectory(dir=str(Path(__file__).parent)) as directory:
        yield Path(directory)


@pytest.fixture
def stub_handlers(monkeypatch):
    captured = {}

    def record(name):
        def handler(args):
            captured[name] = dict(vars(args))
            return 0

        return handler

    monkeypatch.setattr(
        PCcli,
        "_COMMAND_HANDLERS",
        {name: record(name) for name in SUBCOMMANDS},
    )
    return captured


@pytest.fixture
def stub_legacy(monkeypatch):
    captured = {}

    def handler(args):
        captured.update(vars(args))
        return 0

    monkeypatch.setattr(PCcli, "_command_build", handler)
    return captured


# ---------------------------------------------------------------------------
# Abbreviation rejection and option pre-scan
# ---------------------------------------------------------------------------


def test_allow_abbrev_disabled_on_all_parsers(capsys):
    parsers = [create_root_parser(), create_build_parser()]
    parsers.extend(create_command_parser(name) for name in SUBCOMMANDS)
    for parser in parsers:
        assert parser.allow_abbrev is False

    cases = [
        (
            ["build", "--model", "2"],
            "usage: PCcli build",
            "unrecognized arguments: --model",
            "did you mean '--models'?",
        ),
        (
            ["build", "--seq", "AK"],
            "usage: PCcli build",
            "unrecognized arguments: --seq",
            "did you mean '--sequence'?",
        ),
        (
            ["build", "-s", "AK", "-o", "out.pdb", "--no-valid"],
            "usage: PCcli build",
            "unrecognized arguments: --no-valid",
            "did you mean '--no-validate'?",
        ),
        (
            ["show", "A", "--j"],
            "usage: PCcli show",
            "unrecognized arguments: --j",
            "did you mean '--json'?",
        ),
        (
            ["--seq", "AK"],
            "usage: PCcli",
            "unrecognized arguments: --seq",
        ),
    ]
    for argv, usage_line, error_line, *extra in cases:
        code, out, err = run_cli(argv, capsys)
        assert code == 2, argv
        assert out == ""
        assert usage_line in err, argv
        assert error_line in err, argv
        for text in extra:
            assert text in err, argv


def test_unknown_option_reported_before_missing_required_args(capsys):
    for command in ("append", "validate", "show"):
        code, out, err = run_cli([command, "--bogus"], capsys)
        assert code == 2
        assert out == ""
        assert "usage: PCcli {}".format(command) in err
        assert "PCcli {}: error: unrecognized arguments: --bogus".format(
            command
        ) in err
        assert "the following arguments are required" not in err
        assert "Traceback" not in err

    code, out, err = run_cli(["append"], capsys)
    assert code == 2
    assert out == ""
    assert "usage: PCcli append" in err
    assert "PCcli append: error: the following arguments are required" in err


def test_prescan_handles_attached_values_negative_values_and_terminator(
    capsys, stub_handlers
):
    code, out, err = run_cli(
        ["build", "-sAK", "-oout.pdb", "--models", "2"], capsys
    )
    assert code == 0, err
    assert stub_handlers["build"]["sequence"] == "AK"
    assert stub_handlers["build"]["output"] == "out.pdb"
    assert stub_handlers["build"]["models"] == 2

    code, out, err = run_cli(["build", "-s", "AK", "-o", "-"], capsys)
    assert code == 0, err
    assert stub_handlers["build"]["output"] == "-"

    code, out, err = run_cli(
        ["build", "-s", "AK", "-o", "out.pdb", "--spacing", "-1"], capsys
    )
    assert code == 2
    assert "spacing must be a finite real number >= 0" in err
    assert "unrecognized arguments" not in err

    code, out, err = run_cli(["show", "--", "--bogus"], capsys)
    assert code == 0, err
    assert stub_handlers["show"]["key"] == "--bogus"

    # Help/version actions still work even when an unknown option is present.
    code, out, err = run_cli(["append", "--bogus", "--help"], capsys)
    assert code == 0
    assert "usage: PCcli append" in out
    code, out, err = run_cli(["append", "--bogus", "--version"], capsys)
    assert code == 0
    assert out.strip() == "PCcli {}".format(__version__)


# ---------------------------------------------------------------------------
# Subcommand dispatch, unknown commands, help, and version
# ---------------------------------------------------------------------------


def test_unknown_subcommand_errors_with_root_usage_and_suggestion(capsys):
    for argv, bad, suggestion in (
        (["buid", "-h"], "buid", "did you mean 'build'?"),
        (["validatee", "--help"], "validatee", "did you mean 'validate'?"),
    ):
        code, out, err = run_cli(argv, capsys)
        assert code == 2
        assert out == ""
        assert "usage: PCcli " in err
        assert "usage: PCcli build" not in err
        assert "PCcli: error: unknown command '{}'".format(bad) in err
        assert suggestion in err
        assert "Traceback" not in err

    code, out, err = run_cli(["frobnicate"], capsys)
    assert code == 2
    assert out == ""
    assert "PCcli: error: unknown command 'frobnicate'" in err
    assert "supported commands:" in err
    for name in SUBCOMMANDS:
        assert name in err


def test_legacy_mode_only_for_leading_dash(capsys, stub_legacy):
    code, out, err = run_cli(["-s", "AKSK", "-o", "out.pdb"], capsys)
    assert code == 0, err
    assert stub_legacy["sequence"] == "AKSK"
    assert stub_legacy["output"] == "out.pdb"

    captured_before = dict(stub_legacy)
    code, out, err = run_cli(["buid", "-s", "AK", "-o", "out.pdb"], capsys)
    assert code == 2
    assert "unknown command 'buid'" in err
    assert stub_legacy == captured_before


@pytest.mark.parametrize("command", SUBCOMMANDS)
def test_help_command_for_each_subcommand(capsys, command):
    code, out, err = run_cli(["help", command], capsys)
    assert code == 0
    assert err == ""
    assert "usage: PCcli {}".format(command) in out
    assert "Examples:" in out


def test_help_command_root_and_errors(capsys):
    code, out, err = run_cli(["help"], capsys)
    assert code == 0
    assert err == ""
    assert "usage: PCcli" in out
    for command in SUBCOMMANDS:
        assert command in out
    assert "help" in out

    code, out, err = run_cli(["help", "--help"], capsys)
    assert code == 0
    assert err == ""
    assert "usage: PCcli" in out

    code, out, err = run_cli(["help", "buid"], capsys)
    assert code == 2
    assert out == ""
    assert "usage: PCcli" in err
    assert "unknown command 'buid'" in err
    assert "did you mean 'build'?" in err


def test_version_works_globally_and_on_every_command(capsys):
    expected = "PCcli {}".format(__version__)
    assert expected == "PCcli 0.2.1"
    cases = [
        ["--version"],
        ["build", "--version"],
        ["append", "--version"],
        ["validate", "--version"],
        ["list", "--version"],
        ["show", "--version"],
        ["--version", "build"],
        ["-q", "--version"],
        ["-s", "AK", "--version"],
        ["help", "--version"],
    ]
    for argv in cases:
        code, out, err = run_cli(argv, capsys)
        assert code == 0, argv
        assert err == "", argv
        assert out.strip() == expected, argv


def test_help_flag_still_works_on_every_command(capsys):
    for command in SUBCOMMANDS:
        code, out, err = run_cli([command, "--help"], capsys)
        assert code == 0
        assert err == ""
        assert "usage: PCcli {}".format(command) in out
        assert "Examples:" in out
        code, out, err = run_cli([command, "-h"], capsys)
        assert code == 0
        assert err == ""
        assert "usage: PCcli {}".format(command) in out

    code, out, err = run_cli(
        ["build", "-s", "AK", "-o", "x.pdb", "--help"], capsys
    )
    assert code == 0
    assert err == ""
    assert "usage: PCcli build" in out


# ---------------------------------------------------------------------------
# Global flags and dry-run routing
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("command", SUBCOMMANDS)
def test_global_flags_defaults(command):
    if command == "append":
        args = parse_command(
            command, ["-i", "in.pdb", "-o", "out.pdb", "-s", "K"]
        )
    elif command in ("validate", "show"):
        args = parse_command(command, ["in"])
    else:
        args = parse_command(command, [])
    assert args.quiet is False
    assert args.verbose is False


def test_quiet_verbose_before_after_and_legacy(capsys, stub_handlers, stub_legacy):
    code, out, err = run_cli(
        ["-q", "build", "-s", "AK", "-o", "out.pdb"], capsys
    )
    assert code == 0, err
    assert stub_handlers["build"]["quiet"] is True
    assert stub_handlers["build"]["verbose"] is False

    code, out, err = run_cli(
        ["build", "--verbose", "-s", "AK", "-o", "out.pdb"], capsys
    )
    assert code == 0, err
    assert stub_handlers["build"]["quiet"] is False
    assert stub_handlers["build"]["verbose"] is True

    code, out, err = run_cli(
        ["-q", "-s", "AK", "-o", "out.pdb"], capsys
    )
    assert code == 0, err
    assert stub_legacy["quiet"] is True
    assert stub_legacy["verbose"] is False

    code, out, err = run_cli(["-s", "AK", "-o", "out.pdb", "--verbose"], capsys)
    assert code == 0, err
    assert stub_legacy["quiet"] is False
    assert stub_legacy["verbose"] is True

    code, out, err = run_cli(["-q", "-v", "build", "-s", "AK"], capsys)
    assert code == 2
    assert out == ""
    assert "usage: PCcli build" in err
    assert "PCcli build: error: --quiet and --verbose are mutually exclusive" in err

    code, out, err = run_cli(
        ["build", "-q", "-v", "-s", "AK"], capsys
    )
    assert code == 2
    assert "PCcli build: error: --quiet and --verbose are mutually exclusive" in err

    code, out, err = run_cli(
        ["-qv", "build", "-s", "AK"], capsys
    )
    assert code == 2
    assert "PCcli build: error: --quiet and --verbose are mutually exclusive" in err

    code, out, err = run_cli(
        ["-q", "-v", "-s", "AK", "-o", "out.pdb"], capsys
    )
    assert code == 2
    assert "usage: PCcli" in err
    assert "PCcli: error: --quiet and --verbose are mutually exclusive" in err

    for parser, argv in (
        (create_command_parser("build"), ["-q", "-v"]),
        (create_build_parser(), ["-q", "-v"]),
    ):
        with pytest.raises(SystemExit) as excinfo:
            parser.parse_args(argv)
        assert excinfo.value.code == 2


def test_dry_run_accepted_for_build_append_validate(capsys, stub_handlers):
    for argv, command, expected in (
        (["--dry-run", "build", "-s", "AK", "-o", "out.pdb"], "build", True),
        (["build", "-s", "AK", "-o", "out.pdb", "--dry-run"], "build", True),
        (
            [
                "--dry-run",
                "append",
                "-i",
                "in.pdb",
                "-o",
                "out.pdb",
                "-s",
                "K",
            ],
            "append",
            True,
        ),
        (
            ["validate", "in.pdb", "--dry-run"],
            "validate",
            True,
        ),
    ):
        code, out, err = run_cli(argv, capsys)
        assert code == 0, (argv, err)
        assert stub_handlers[command]["dry_run"] is expected

    for command, required in (
        ("build", []),
        ("append", ["-i", "in.pdb", "-o", "out.pdb", "-s", "K"]),
        ("validate", ["in.pdb"]),
    ):
        args = parse_command(command, required)
        assert args.dry_run is False

    code, out, err = run_cli(
        ["--dry-run", "list", "--search", "phospho"], capsys
    )
    assert code == 2
    assert out == ""
    assert "usage: PCcli list" in err
    assert "PCcli list: error: --dry-run is not supported for 'list'" in err

    code, out, err = run_cli(["list", "--dry-run"], capsys)
    assert code == 2
    assert "PCcli list: error: --dry-run is not supported for 'list'" in err

    code, out, err = run_cli(["show", "A", "--dry-run"], capsys)
    assert code == 2
    assert out == ""
    assert "usage: PCcli show" in err
    assert "PCcli show: error: --dry-run is not supported for 'show'" in err

    code, out, err = run_cli(["--dry-run", "show", "A"], capsys)
    assert code == 2
    assert "PCcli show: error: --dry-run is not supported for 'show'" in err


def test_dry_run_legacy_build(capsys, stub_legacy):
    code, out, err = run_cli(
        ["--dry-run", "-s", "AK", "-o", "out.pdb"], capsys
    )
    assert code == 0, err
    assert stub_legacy["dry_run"] is True

    code, out, err = run_cli(
        ["-s", "AK", "-o", "out.pdb", "--dry-run"], capsys
    )
    assert code == 0, err
    assert stub_legacy["dry_run"] is True


# ---------------------------------------------------------------------------
# Normalization: formats, cap aliases, model index, max-iters
# ---------------------------------------------------------------------------


def test_structure_format_case_and_whitespace_normalization(capsys):
    assert parse_command(
        "build", ["--format", " PDB "]
    ).format == "pdb"
    assert parse_command(
        "build", ["--format", "MmCiF"]
    ).format == "mmcif"
    assert parse_command(
        "append",
        [
            "-i",
            "in.pdb",
            "-o",
            "out.pdb",
            "-s",
            "K",
            "--format",
            " PDB ",
            "--input-format",
            " MmCiF ",
        ],
    ).format == "pdb"
    assert parse_command(
        "append",
        [
            "-i",
            "in.pdb",
            "-o",
            "out.pdb",
            "-s",
            "K",
            "--input-format",
            " MmCiF ",
        ],
    ).input_format == "mmcif"
    assert parse_command(
        "validate", ["in.pdb", "--input-format", " PDB "]
    ).input_format == "pdb"

    for command, argv, choices in (
        ("build", ["--format", "xml"], ("pdb", "mmcif")),
        (
            "append",
            [
                "-i",
                "in.pdb",
                "-o",
                "out.pdb",
                "-s",
                "K",
                "--format",
                "xml",
            ],
            ("pdb", "mmcif"),
        ),
        (
            "append",
            [
                "-i",
                "in.pdb",
                "-o",
                "out.pdb",
                "-s",
                "K",
                "--input-format",
                "xml",
            ],
            ("pdb", "mmcif"),
        ),
        ("validate", ["in.pdb", "--input-format", "xml"], ("pdb", "mmcif")),
        ("validate", ["in.pdb", "--format", "xml"], ("text", "json")),
        ("show", ["A", "--format", "xml"], ("text", "json")),
        ("list", ["--format", "xml"], ("table", "json", "csv")),
        ("list", ["--output-format", "xml"], ("table", "json", "csv")),
    ):
        code, out, err = run_cli([command] + argv, capsys)
        assert code == 2, (command, argv)
        assert out == ""
        assert "usage: PCcli {}".format(command) in err
        assert "invalid choice" in err
        for choice in choices:
            assert choice in err, (command, argv, choice)


def test_report_and_list_format_normalization(capsys, stub_handlers):
    args = parse_command("validate", ["in.pdb", "--format", " JSON "])
    assert args.format == "json"
    assert args.format is not None and args.format.islower()
    args = parse_command("show", ["A", "--format", " Text "])
    assert args.format == "text"
    assert parse_command("list", ["--output-format", "CSV"]).format == "csv"
    assert parse_command("list", ["--format", "Table"]).format == "table"
    code, out, err = run_cli(
        ["list", "--output-format", "JSON", "--search", "x"], capsys
    )
    assert code == 0, err
    assert stub_handlers["list"]["format"] == "json"


def test_cap_aliases_and_invalid_values(capsys):
    for value, expected in (
        ("0", 0),
        ("1", 1),
        ("2", 2),
        ("3", 3),
        ("none", 0),
        ("NONE", 0),
        ("ace_nme", 1),
        ("ACE_NME", 1),
        ("ace", 2),
        ("nme", 3),
        (" 2 ", 2),
    ):
        args = parse_command("build", ["--cap", value])
        assert args.cap == expected, value
        assert isinstance(args.cap, int)
        legacy = parse_build(["-cap", value])
        assert legacy.cap == expected, value

    code, out, err = run_cli(["build", "--cap", "5"], capsys)
    assert code == 2
    assert out == ""
    assert "usage: PCcli build" in err
    assert "invalid choice" in err
    for choice in ("0", "1", "2", "3", "none", "ace_nme", "ace", "nme"):
        assert choice in err

    code, out, err = run_cli(["build", "--cap", "unknown"], capsys)
    assert code == 2
    assert "invalid choice" in err


def test_optimize_terminus_layout_case_insensitive():
    assert parse_command(
        "build", ["--optimize", " mmff94 ", "--layout", " Origin "]
    ).optimize == "MMFF94"
    assert parse_command(
        "build", ["--optimize", "uff"]
    ).optimize == "UFF"
    assert parse_command("build", ["--layout", " X "]).layout == "x"
    assert parse_command(
        "append",
        ["-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--terminus", " n "],
    ).terminus == "N"


def test_model_alias_and_nonnegative_int_errors(capsys):
    args = parse_command(
        "append",
        ["-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--model-index", "3"],
    )
    assert args.model == 3
    assert parse_command(
        "append", ["-i", "in.pdb", "-o", "out.pdb", "-s", "K"]
    ).model == 0
    args = parse_command("validate", ["in.pdb", "--model-index", "2"])
    assert args.model == 2
    assert parse_command("validate", ["in.pdb"]).model is None

    for argv in (
        ["append", "-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--model", "-1"],
        [
            "append",
            "-i",
            "in.pdb",
            "-o",
            "out.pdb",
            "-s",
            "K",
            "--model-index",
            "abc",
        ],
        ["validate", "in.pdb", "--model", "-2"],
        ["validate", "in.pdb", "--model-index", "abc"],
    ):
        code, out, err = run_cli(argv, capsys)
        assert code == 2, argv
        assert out == ""
        assert "usage: PCcli {}".format(argv[0]) in err
        assert "model index must be an integer >= 0" in err


def test_max_iters_error_uses_option_name(capsys):
    for value in ("0", "notanint"):
        code, out, err = run_cli(
            ["build", "--optimize", "MMFF94", "--max-iters", value], capsys
        )
        assert code == 2
        assert out == ""
        assert "--max-iters must be an integer >= 1" in err
        assert "max_iters must be" not in err


# ---------------------------------------------------------------------------
# Namespace contract for every command (and legacy build)
# ---------------------------------------------------------------------------


def test_build_namespace_contract():
    defaults = parse_command("build", [])
    expected_defaults = {
        "sequence": None,
        "output": None,
        "cap": None,
        "ss": None,
        "residue_file": None,
        "spec": None,
        "manifest": None,
        "no_validate": False,
        "rotamers": None,
        "stereoisomers": None,
        "add_hydrogens": None,
        "optimize": None,
        "max_iters": None,
        "format": None,
        "models": None,
        "spacing": None,
        "layout": None,
        "ccd_cache": None,
        "ccd_offline": None,
        "ccd_online": None,
        "chain_id": None,
        "validate_flag": False,
        "fail_on_warnings": False,
        "dry_run": False,
        "quiet": False,
        "verbose": False,
    }
    for name, value in expected_defaults.items():
        assert getattr(defaults, name) == value, name
    assert defaults.command == "build"

    args = parse_command(
        "build",
        [
            "-s",
            "A,ccd:SEP,K",
            "-o",
            "out.pdb",
            "--cap",
            "ace_nme",
            "--ss",
            "a,b",
            "--residue-file",
            "r.json",
            "--spec",
            "spec.json",
            "--manifest",
            "m.json",
            "--validate",
            "--fail-on-warnings",
            "--rotamers",
            "rot.json",
            "--stereoisomers",
            "st.json",
            "--add-hydrogens",
            "--optimize",
            "mmff94",
            "--max-iters",
            "25",
            "--format",
            " PDB ",
            "--models",
            "2",
            "--spacing",
            "3.5",
            "--layout",
            " ORIGIN ",
            "--chain-id",
            "B",
            "--ccd-cache",
            "cache",
            "--ccd-online",
            "--dry-run",
            "--quiet",
        ],
    )
    assert args.sequence == "A,ccd:SEP,K"
    assert args.cap == 1
    assert args.ss == "a,b"
    assert args.residue_file == ["r.json"]
    assert args.spec == "spec.json"
    assert args.manifest == "m.json"
    assert args.validate_flag is True
    assert args.no_validate is False
    assert args.fail_on_warnings is True
    assert args.rotamers == "rot.json"
    assert args.stereoisomers == "st.json"
    assert args.add_hydrogens is True
    assert args.optimize == "MMFF94"
    assert args.max_iters == 25
    assert args.format == "pdb"
    assert args.models == 2
    assert args.spacing == 3.5
    assert args.layout == "origin"
    assert args.chain_id == "B"
    assert args.ccd_cache == "cache"
    assert args.ccd_offline is None
    assert args.ccd_online is True
    assert args.dry_run is True
    assert args.quiet is True
    assert args.verbose is False

    no_validate = parse_command("build", ["--no-validate"])
    assert no_validate.no_validate is True
    assert no_validate.validate_flag is False

    for argv in (
        ["--validate", "--no-validate"],
        ["--ccd-offline", "--ccd-online"],
    ):
        with pytest.raises(SystemExit) as excinfo:
            parse_command("build", argv)
        assert excinfo.value.code == 2


def test_legacy_build_namespace_contract():
    args = parse_build(
        [
            "-s",
            "AK",
            "-o",
            "out.pdb",
            "--chain-id",
            "C",
            "--validate",
            "--fail-on-warnings",
            "--ccd-online",
            "--dry-run",
            "--quiet",
        ]
    )
    assert args.sequence == "AK"
    assert args.output == "out.pdb"
    assert args.chain_id == "C"
    assert args.validate_flag is True
    assert args.no_validate is False
    assert args.fail_on_warnings is True
    assert args.ccd_offline is None
    assert args.ccd_online is True
    assert args.dry_run is True
    assert args.quiet is True
    assert args.verbose is False

    defaults = parse_build(["-s", "AK", "-o", "out.pdb"])
    assert defaults.ccd_offline is None
    assert defaults.ccd_online is None
    assert defaults.chain_id is None
    assert defaults.dry_run is False
    assert defaults.quiet is False
    assert defaults.verbose is False
    verbose_args = parse_build(["-s", "AK", "-o", "out.pdb", "--verbose"])
    assert verbose_args.quiet is False
    assert verbose_args.verbose is True


def test_append_namespace_contract():
    defaults = parse_command(
        "append", ["-i", "in.pdb", "-o", "out.pdb", "-s", "K"]
    )
    expected_defaults = {
        "input": "in.pdb",
        "output": "out.pdb",
        "sequence": "K",
        "residue_file": None,
        "chain": None,
        "model": 0,
        "insert_after": None,
        "preserve_oxt": None,
        "ss": None,
        "validate": True,
        "rotamers": None,
        "stereoisomers": None,
        "format": None,
        "terminus": None,
        "preserve_header": True,
        "rewrite_header": False,
        "ccd_cache": None,
        "ccd_offline": None,
        "ccd_online": None,
        "input_format": None,
        "manifest": None,
        "fail_on_warnings": False,
        "in_place": False,
        "dry_run": False,
        "quiet": False,
        "verbose": False,
    }
    for name, value in expected_defaults.items():
        assert getattr(defaults, name) == value, name
    assert defaults.command == "append"

    args = parse_command(
        "append",
        [
            "-i",
            "in.pdb",
            "-o",
            "out.pdb",
            "-s",
            "K",
            "--model-index",
            "2",
            "--preserve-oxt",
            "--no-validate",
            "--format",
            "PDB",
            "--input-format",
            " MmCiF ",
            "--terminus",
            "n",
            "--manifest",
            "append.json",
            "--fail-on-warnings",
            "--in-place",
            "--ccd-offline",
            "--dry-run",
            "--verbose",
        ],
    )
    assert args.model == 2
    assert args.preserve_oxt is True
    assert args.validate is False
    assert args.format == "pdb"
    assert args.input_format == "mmcif"
    assert args.terminus == "N"
    assert args.manifest == "append.json"
    assert args.fail_on_warnings is True
    assert args.in_place is True
    assert args.ccd_offline is True
    assert args.ccd_online is None
    assert args.dry_run is True
    assert args.verbose is True
    assert args.quiet is False

    assert parse_command(
        "append",
        ["-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--no-preserve-oxt"],
    ).preserve_oxt is False
    assert parse_command(
        "append",
        ["-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--validate"],
    ).validate is True
    assert parse_command(
        "append",
        ["-i", "in.pdb", "-o", "out.pdb", "-s", "K", "--chain", "B"],
    ).chain == "B"

    for argv in (
        ["--preserve-oxt", "--no-preserve-oxt"],
        ["--validate", "--no-validate"],
        ["--ccd-offline", "--ccd-online"],
    ):
        with pytest.raises(SystemExit) as excinfo:
            parse_command(
                "append", ["-i", "in.pdb", "-o", "out.pdb", "-s", "K"] + argv
            )
        assert excinfo.value.code == 2


def test_validate_namespace_contract():
    defaults = parse_command("validate", ["in.pdb"])
    expected_defaults = {
        "input": "in.pdb",
        "sequence": None,
        "residue_file": None,
        "json_output": False,
        "fail_on_warnings": False,
        "chain": None,
        "model": None,
        "all_models": False,
        "all_chains": False,
        "input_format": None,
        "format": None,
        "output": None,
        "ccd_cache": None,
        "ccd_offline": None,
        "ccd_online": None,
        "dry_run": False,
        "quiet": False,
        "verbose": False,
    }
    for name, value in expected_defaults.items():
        assert getattr(defaults, name) == value, name
    assert defaults.command == "validate"

    args = parse_command(
        "validate",
        [
            "in.pdb",
            "--model-index",
            "1",
            "--format",
            " JSON ",
            "--output",
            "report.json",
            "--input-format",
            " PDB ",
            "--fail-on-warnings",
            "--json",
            "--ccd-online",
            "--dry-run",
            "--quiet",
        ],
    )
    assert args.model == 1
    assert args.format == "json"
    assert args.output == "report.json"
    assert args.input_format == "pdb"
    assert args.fail_on_warnings is True
    assert args.json_output is True
    assert args.ccd_online is True
    assert args.ccd_offline is None
    assert args.dry_run is True
    assert args.quiet is True

    with pytest.raises(SystemExit) as excinfo:
        parse_command(
            "validate", ["in.pdb", "--ccd-offline", "--ccd-online"]
        )
    assert excinfo.value.code == 2


def test_list_namespace_contract():
    defaults = parse_command("list", [])
    expected_defaults = {
        "parent": None,
        "method": None,
        "search": None,
        "residue_file": None,
        "include_ccd": False,
        "include_unsupported_ccd": False,
        "source": None,
        "ccd_cache": None,
        "ccd_offline": None,
        "ccd_online": None,
        "format": None,
        "json_output": False,
        "quiet": False,
        "verbose": False,
    }
    for name, value in expected_defaults.items():
        assert getattr(defaults, name) == value, name
    assert defaults.command == "list"

    args = parse_command(
        "list",
        [
            "--search",
            "phosphorylation",
            "--output-format",
            "JSON",
            "--include-ccd",
            "--ccd-cache",
            "cache",
            "--ccd-offline",
            "--quiet",
        ],
    )
    assert args.format == "json"
    assert args.json_output is False
    assert args.search == "phosphorylation"
    assert args.include_ccd is True
    assert args.ccd_cache == "cache"
    assert args.ccd_offline is True
    assert args.ccd_online is None
    assert args.quiet is True

    alias = parse_command("list", ["--format", "CSV"])
    assert alias.format == "csv"
    shortcut = parse_command("list", ["--json"])
    assert shortcut.json_output is True
    assert shortcut.format is None

    with pytest.raises(SystemExit) as excinfo:
        parse_command("list", ["--ccd-offline", "--ccd-online"])
    assert excinfo.value.code == 2


def test_show_namespace_contract():
    defaults = parse_command("show", ["A"])
    expected_defaults = {
        "key": "A",
        "json_output": False,
        "residue_file": None,
        "ccd_cache": None,
        "ccd_offline": None,
        "ccd_online": None,
        "format": None,
        "quiet": False,
        "verbose": False,
    }
    for name, value in expected_defaults.items():
        assert getattr(defaults, name) == value, name
    assert defaults.command == "show"

    args = parse_command(
        "show",
        [
            "ccd:SEP",
            "--format",
            " JSON ",
            "--ccd-cache",
            "cache",
            "--ccd-online",
            "--verbose",
        ],
    )
    assert args.key == "ccd:SEP"
    assert args.format == "json"
    assert args.ccd_cache == "cache"
    assert args.ccd_online is True
    assert args.ccd_offline is None
    assert args.verbose is True

    assert parse_command("show", ["A", "--json"]).json_output is True
    with pytest.raises(SystemExit) as excinfo:
        parse_command("show", ["A", "--ccd-offline", "--ccd-online"])
    assert excinfo.value.code == 2


# ---------------------------------------------------------------------------
# Help text: examples, presets, exit codes, completion hints, option details
# ---------------------------------------------------------------------------


def _help(capsys, argv):
    code, out, err = run_cli(argv, capsys)
    assert code == 0, (argv, err)
    assert err == ""
    return out


def _flat(text):
    return " ".join(text.split())


def test_root_help_epilog_examples_exit_codes_and_hints(capsys):
    out = _flat(_help(capsys, ["--help"]))
    for token in (
        "Examples:",
        "PCcli build",
        "PCcli append",
        "PCcli validate",
        "PCcli list",
        "PCcli show",
        "PCcli help build",
        "Exit codes:",
        "0 success",
        "1 runtime/data/validation failure",
        "2 usage/argument error",
        "--fail-on-warnings exits 1 on warnings",
        "PEPTIDECONSTRUCTOR_CCD_CACHE",
        "scripts/PCcli_completion.bash",
        "scripts/PCcli_completion.zsh",
        "Legacy mode",
    ):
        assert token in out, token
    for command in SUBCOMMANDS:
        assert command in out


def test_build_help_documents_new_flags_examples_and_presets(capsys):
    out = _flat(_help(capsys, ["build", "--help"]))
    for token in (
        "Examples:",
        "--chain-id",
        "--fail-on-warnings",
        "--dry-run",
        "--validate",
        "--no-validate",
        "--ccd-online",
        "spec ccd_offline:true in build",
        "all standard chains/models",
        "0-based input residue index strings",
        "not 1-based PDB residue numbers/header positions",
        "contrast with append/validate --model",
        "ACE",
        "NME",
        "SEP",
        "Ala-Cys-Glu",
        "Asn-Met-Glu",
        "Ser-Glu-Pro",
        "ccd:<ID>",
        "parent:method",
        "--cap",
        "{0,1,2,3,none,ace_nme,ace,nme}",
        "ACE+NME",
        "right-handed alpha-helix",
        "left-handed helix",
        "mirror beta sheet",
        "(phi, psi)",
        "multi-chain 'chains'",
        "offset",
        "schema_version 1",
    ):
        assert token in out, token


def test_append_help_documents_new_defaults_flags_and_examples(capsys):
    out = _flat(_help(capsys, ["append", "--help"]))
    for token in (
        "Examples:",
        "--no-validate",
        "validation is on by default",
        "--validate",
        "--input-format",
        "--manifest",
        "--in-place",
        "safety flag",
        "--insert-after",
        "cannot be combined with --terminus",
        "--preserve-oxt/--no-preserve-oxt",
        "--terminus",
        "default C",
        "negative numbers when the chain starts at 1",
        "--rewrite-header",
        "0-based input residue index strings",
        "appended/inserted residues",
        "not 1-based PDB residue numbers/header positions",
        "auto-select if the structure has a single chain",
        "otherwise 'A'",
        "right-handed alpha-helix",
        "left-handed helix",
        "mirror beta sheet",
        "(phi, psi)",
        "only accepted in a --spec file",
        "--model-index",
        "--ccd-online",
    ):
        assert token in out, token
    assert "Examples:" in out
    assert "--model" in out


def test_validate_help_documents_format_output_and_examples(capsys):
    out = _flat(_help(capsys, ["validate", "--help"]))
    for token in (
        "Examples:",
        "--format",
        "{text,json}",
        "--output",
        "--model-index",
        "--all-chains",
        "--all-models",
        "--input-format",
        "alias for --format json",
        "auto-select if the structure has a single chain",
        "otherwise A",
        "prints a note unless --all-chains",
        "--ccd-online",
        "spec ccd_offline:true in build",
        "-o/--output",
    ):
        assert token in out, token


def test_list_help_documents_format_ccd_and_examples(capsys):
    out = _flat(_help(capsys, ["list", "--help"]))
    for token in (
        "Examples:",
        "--output-format",
        "--format",
        "--json",
        "--include-ccd",
        "never accesses the network",
        "never fetches missing CCD entries",
        "accepted for consistency",
        "cached entries are listed with --include-ccd",
        "missing entries are never fetched by list",
        "--output-format is preferred",
        "alias",
        "--ccd-online",
        "{table,json,csv}",
    ):
        assert token in out, token


def test_show_help_documents_format_and_examples(capsys):
    out = _flat(_help(capsys, ["show", "--help"]))
    for token in (
        "Examples:",
        "--format",
        "{text,json}",
        "--json",
        "alias for --format json",
        "ccd:<ID>",
        "ccd:SEP",
        "--ccd-online",
        "spec ccd_offline:true in build",
    ):
        assert token in out, token


def test_quiet_and_verbose_help_wording(capsys):
    for command in SUBCOMMANDS:
        out = _flat(_help(capsys, [command, "--help"]))
        assert "--quiet" in out
        assert "--verbose" in out
        assert "warnings and errors still go to stderr" in out
        assert "print effective settings to stderr" in out
    out = _flat(_help(capsys, ["build", "--help"]))
    assert "print the resolved plan without writing files" in out
    out = _flat(_help(capsys, ["append", "--help"]))
    assert "print the resolved plan without writing files" in out
    out = _flat(_help(capsys, ["validate", "--help"]))
    assert "print the resolved plan without writing files" in out


def test_help_subcommand_lists_new_options_of_command(capsys):
    out = _flat(_help(capsys, ["help", "build"]))
    assert "--chain-id" in out
    assert "--dry-run" in out
    assert "--fail-on-warnings" in out
    out = _flat(_help(capsys, ["help", "append"]))
    assert "--no-validate" in out
    assert "--in-place" in out
    out = _flat(_help(capsys, ["help", "validate"]))
    assert "--format" in out
    assert "--output" in out
    out = _flat(_help(capsys, ["help", "list"]))
    assert "--output-format" in out
    out = _flat(_help(capsys, ["help", "show"]))
    assert "--format" in out
