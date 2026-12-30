"""CLI UX tests for the ``append`` command.

All temporary files are created in an auto-cleaned directory inside
``tests``.
"""

import argparse
import json
import tempfile
from pathlib import Path

import pytest

from PeptideConstructor import PCcli
from PeptideConstructor import __version__ as TOOL_VERSION
from PeptideConstructor import io as pc_io
from PeptideConstructor.cli import append as append_module
from PeptideConstructor.cli.common import CLIError
from PeptideConstructor.validation import ValidationIssue, ValidationReport

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
SCHEMA_PATH = (
    REPO_ROOT
    / "PeptideConstructor"
    / "schemas"
    / "append_manifest.schema.json"
)
CCD_FIXTURES = TESTS_DIR / "ccd_fixtures"
FIXTURE_ARGS = ["--ccd-cache", str(CCD_FIXTURES), "--ccd-offline"]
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


def assert_clean_error(code, out, err, *substrings):
    assert code == 1, (code, out, err)
    assert out == ""
    assert err.startswith("error: ")
    assert "Traceback" not in err
    for text in substrings:
        assert text in err, (text, err)


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def write_custom_file(path):
    return write_json(
        path,
        {
            "schema_version": 1,
            "residues": {
                "MYRES": {
                    "pdb_name": "MYR",
                    "parent": "K",
                    "chirality": "L",
                    "atoms": CUSTOM_ATOMS,
                }
            },
        },
    )


def build_input(workdir, capsys, name="input.pdb", sequence="AK", *extra):
    path = workdir / name
    code, out, err = run_cli(
        [
            "build",
            "-s",
            sequence,
            "-o",
            str(path),
            "--no-validate",
            "--quiet",
        ]
        + list(extra),
        capsys,
    )
    assert code == 0, (out, err)
    return path


def build_multi(workdir, capsys, name, chains):
    built = workdir / (name + ".pdb")
    spec = write_json(
        workdir / (name + ".json"),
        {
            "schema_version": 1,
            "chains": chains,
            "output": str(built),
            "validate": False,
        },
    )
    code, out, err = run_cli(
        ["build", "--spec", str(spec), "--quiet"], capsys
    )
    assert code == 0, (out, err)
    return built


def chain_residues(path, chain_id="A", model_index=0):
    structure = pc_io.parse_structure(str(path))
    model = list(structure.get_models())[model_index]
    return list(model[chain_id])


def residue_names(path, chain_id="A", model_index=0):
    return [
        residue.get_resname().strip()
        for residue in chain_residues(path, chain_id, model_index)
    ]


def load_manifest(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def validate_against_append_schema(document):
    jsonschema = pytest.importorskip("jsonschema")
    schema = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator.check_schema(schema)
    jsonschema.Draft202012Validator(schema).validate(document)
    return schema


def warning_report():
    return ValidationReport(
        issues=[
            ValidationIssue(
                severity="warning",
                code="clash",
                residue_id=2,
                message="minor clash",
                value=1.6,
                expected=1.8,
            )
        ]
    )


def error_report():
    return ValidationReport(
        issues=[
            ValidationIssue(
                severity="error",
                code="missing_atom",
                residue_id=1,
                message="Missing required atom N",
            )
        ]
    )


# ---------------------------------------------------------------------------
# Validation defaults and fail-on-warnings
# ---------------------------------------------------------------------------


def test_default_validation_catches_errors_and_leaves_input_untouched(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    original_text = input_pdb.read_text(encoding="utf-8")
    out = workdir / "appended.pdb"
    manifest = workdir / "appended.json"

    def fake_error(structure, **kwargs):
        return error_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("Validation: 1 error(s), 0 warning(s).")
    assert "[error] missing_atom @ residue 1" in stderr
    assert not out.exists()
    assert not manifest.exists()
    assert input_pdb.read_text(encoding="utf-8") == original_text
    assert sorted(path.name for path in workdir.iterdir()) == [
        "input.pdb"
    ]


def test_default_validation_warnings_reported_but_success(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    out = workdir / "appended.pdb"
    manifest = workdir / "appended.json"

    def fake_warning(structure, **kwargs):
        return warning_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert "[warning] clash @ residue 2" in stderr
    assert out.exists()
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 1 warning(s))"
    ).format(out)
    data = load_manifest(manifest)
    assert data["validation"]["ok"] is True
    assert data["validation"]["errors"] == 0
    assert data["validation"]["warnings"] == 1
    assert data["validation"]["issues"][0]["code"] == "clash"
    assert data["validation"]["issues"][0]["severity"] == "warning"
    validate_against_append_schema(data)


def test_no_validate_skips_validation_and_manifest_null(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    out = workdir / "appended.pdb"
    manifest = workdir / "appended.json"

    def fail_validate(*args, **kwargs):
        raise AssertionError("validation should be skipped")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--no-validate",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert out.exists()
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: skipped)"
    ).format(out)
    data = load_manifest(manifest)
    assert data["validation"] is None
    validate_against_append_schema(data)


def test_fail_on_warnings_errors_and_conflicts(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    original_text = input_pdb.read_text(encoding="utf-8")

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(workdir / "never.pdb"),
            "-s",
            "K",
            "--no-validate",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "--fail-on-warnings requires validation (do not combine with "
        "--no-validate)",
    )
    assert not (workdir / "never.pdb").exists()

    def fake_warning(structure, **kwargs):
        return warning_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    out = workdir / "warn.pdb"
    manifest = workdir / "warn.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--fail-on-warnings",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert not out.exists()
    assert not manifest.exists()
    assert input_pdb.read_text(encoding="utf-8") == original_text

    def fake_error(structure, **kwargs):
        return error_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert not out.exists()


# ---------------------------------------------------------------------------
# Input / output format
# ---------------------------------------------------------------------------


def test_input_format_nonstandard_suffix_and_parser_errors(
    workdir, capsys
):
    input_pdb = build_input(workdir, capsys)
    weird = workdir / "input.dat"
    weird.write_bytes(input_pdb.read_bytes())
    out = workdir / "weird_out.pdb"

    code, stdout, stderr = run_cli(
        ["append", "-i", str(weird), "-o", str(out), "-s", "K"],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot infer structure format",
        "use --input-format pdb|mmcif for other suffixes",
    )
    assert "input format is inferred from the file suffix" not in stderr
    assert not out.exists()

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(weird),
            "-o",
            str(out),
            "-s",
            "K",
            "--input-format",
            "PDB",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert residue_names(out) == ["ALA", "LYS", "LYS"]

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(weird),
            "-o",
            str(workdir / "never.pdb"),
            "-s",
            "K",
            "--input-format",
            "xml",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr
    assert "--input-format" in stderr
    assert "Traceback" not in stderr
    assert not (workdir / "never.pdb").exists()


def test_input_format_mmcif_nonstandard_suffix(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    structure = pc_io.parse_structure(str(input_pdb))
    weird = workdir / "input.txt"
    weird.write_text(
        pc_io.structure_to_text(structure, "mmcif"), encoding="utf-8"
    )
    out = workdir / "out.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(weird),
            "-o",
            str(out),
            "-s",
            "G",
            "--input-format",
            "mmcif",
            "--format",
            "mmcif",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert residue_names(out) == ["ALA", "LYS", "GLY"]
    assert out.read_text(encoding="utf-8").startswith("data_")


# ---------------------------------------------------------------------------
# Manifest payload, collisions and atomic pair writing
# ---------------------------------------------------------------------------


def test_manifest_shape_and_schema_for_actions_and_header_modes(
    workdir, capsys
):
    input_pdb = build_input(workdir, capsys)

    out = workdir / "appended.pdb"
    manifest = workdir / "appended.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,K",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    data = load_manifest(manifest)
    assert data == {
        "schema_version": 1,
        "tool_version": TOOL_VERSION,
        "command": "append",
        "action": "append",
        "input": str(input_pdb),
        "output": str(out),
        "format": "pdb",
        "model_id": 0,
        "chain_id": "A",
        "sequence": ["A", "K"],
        "input_sequence": "A,K",
        "residue_count": 2,
        "insert_after": None,
        "terminus": "C",
        "preserve_oxt": True,
        "header_mode": "preserve",
        "in_place": False,
        "catalog": data["catalog"],
        "validation": {
            "ok": True,
            "errors": 0,
            "warnings": 0,
            "issues": [],
        },
    }
    assert isinstance(data["catalog"], dict)
    validate_against_append_schema(data)

    prepend_out = workdir / "prepended.pdb"
    prepend_manifest = workdir / "prepended.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(prepend_out),
            "-s",
            "G",
            "--terminus",
            "N",
            "--manifest",
            str(prepend_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    prepend_data = load_manifest(prepend_manifest)
    assert prepend_data["action"] == "prepend"
    assert prepend_data["terminus"] == "N"
    assert prepend_data["insert_after"] is None
    validate_against_append_schema(prepend_data)

    insert_out = workdir / "inserted.pdb"
    insert_manifest = workdir / "inserted.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(insert_out),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--manifest",
            str(insert_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    insert_data = load_manifest(insert_manifest)
    assert insert_data["action"] == "insert"
    assert insert_data["terminus"] is None
    assert insert_data["insert_after"] == 1
    assert insert_data["preserve_oxt"] is True
    validate_against_append_schema(insert_data)

    for flags, expected_mode in (
        (["--no-preserve-header"], "drop"),
        (["--rewrite-header"], "rewrite"),
    ):
        mode_out = workdir / ("mode_{}.pdb".format(expected_mode))
        mode_manifest = workdir / ("mode_{}.json".format(expected_mode))
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(input_pdb),
                "-o",
                str(mode_out),
                "-s",
                "K",
                "--manifest",
                str(mode_manifest),
            ]
            + flags,
            capsys,
        )
        assert code == 0, stderr
        mode_data = load_manifest(mode_manifest)
        assert mode_data["header_mode"] == expected_mode
        validate_against_append_schema(mode_data)
    no_preserve_header = pc_io.read_pdb_header_lines(
        str(workdir / "mode_drop.pdb")
    )
    assert no_preserve_header == []

    no_oxt_out = workdir / "no_oxt.pdb"
    no_oxt_manifest = workdir / "no_oxt.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(no_oxt_out),
            "-s",
            "K",
            "--no-preserve-oxt",
            "--manifest",
            str(no_oxt_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    no_oxt_data = load_manifest(no_oxt_manifest)
    assert no_oxt_data["preserve_oxt"] is False
    validate_against_append_schema(no_oxt_data)


def test_manifest_collisions_and_atomic_pair_failures(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    input_text = input_pdb.read_text(encoding="utf-8")
    custom = write_custom_file(workdir / "custom.json")
    rotamers = write_json(workdir / "rotamers.json", {"0": [60.0]})
    stereo = write_json(workdir / "stereo.json", {"0": "alternate"})
    out = workdir / "out.pdb"

    cases = [
        (
            ["--manifest", str(out)],
            ["output path", "manifest path", "path collision"],
        ),
        (
            ["--manifest", str(input_pdb)],
            ["manifest path", "input file", "path collision"],
        ),
        (
            ["--manifest", str(custom), "--residue-file", str(custom)],
            ["manifest path", "--residue-file", "path collision"],
        ),
        (
            ["--manifest", str(rotamers), "--rotamers", str(rotamers)],
            ["manifest path", "--rotamers file", "path collision"],
        ),
        (
            [
                "--manifest",
                str(stereo),
                "--stereoisomers",
                str(stereo),
            ],
            ["manifest path", "--stereoisomers file", "path collision"],
        ),
    ]
    for extra, expected in cases:
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
            ]
            + extra,
            capsys,
        )
        assert_clean_error(code, stdout, stderr, *expected)
        assert not out.exists()
        assert input_pdb.read_text(encoding="utf-8") == input_text

    # A manifest in a missing directory fails before the output is written.
    missing_manifest = workdir / "missing" / "manifest.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--manifest",
            str(missing_manifest),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "manifest directory does not exist"
    )
    assert not out.exists()

    # Overlong manifest names fail during preparation, leaving no output
    # and no temporary files behind.
    long_manifest = workdir / ("a" * 250 + ".json")
    long_out = workdir / "long_out.pdb"
    before_names = sorted(path.name for path in workdir.iterdir())
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(long_out),
            "-s",
            "K",
            "--manifest",
            str(long_manifest),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "could not write manifest file")
    assert str(long_manifest) in stderr
    assert not long_out.exists()
    assert input_pdb.read_text(encoding="utf-8") == input_text
    assert sorted(path.name for path in workdir.iterdir()) == before_names

    # Existing output sentinels are also untouched on pair failure.
    sentinel_out = workdir / "sentinel.pdb"
    sentinel_out.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(sentinel_out),
            "-s",
            "K",
            "--manifest",
            str(long_manifest),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "could not write manifest file" in stderr
    assert sentinel_out.read_text(encoding="utf-8") == "SENTINEL"
    assert not any(path.name.endswith(".tmp") for path in workdir.iterdir())

    # Pair failure during an in-place update leaves the input untouched too.
    in_place_pdb = build_input(workdir, capsys, "in_place_long.pdb")
    in_place_text = in_place_pdb.read_text(encoding="utf-8")
    before_in_place = sorted(path.name for path in workdir.iterdir())
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(in_place_pdb),
            "-o",
            str(in_place_pdb),
            "-s",
            "K",
            "--in-place",
            "--manifest",
            str(long_manifest),
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "could not write manifest file" in stderr
    assert in_place_pdb.read_text(encoding="utf-8") == in_place_text
    assert sorted(path.name for path in workdir.iterdir()) == before_in_place

    # Successful pair write leaves exactly output and manifest.
    pair_dir = workdir / "pair"
    pair_dir.mkdir()
    pair_out = pair_dir / "out.pdb"
    pair_manifest = pair_dir / "manifest.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(pair_out),
            "-s",
            "K",
            "--manifest",
            str(pair_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert sorted(path.name for path in pair_dir.iterdir()) == [
        "manifest.json",
        "out.pdb",
    ]
    validate_against_append_schema(load_manifest(pair_manifest))


# ---------------------------------------------------------------------------
# In-place updates
# ---------------------------------------------------------------------------


def test_in_place_rules(workdir, capsys, monkeypatch):
    input_pdb = build_input(workdir, capsys)

    # output == input is allowed with default validation, even without the
    # explicit --in-place flag (backward compatibility).
    manifest = workdir / "in_place.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(input_pdb),
            "-s",
            "K",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s), in place)"
    ).format(input_pdb)
    assert residue_names(input_pdb) == ["ALA", "LYS", "LYS"]
    data = load_manifest(manifest)
    assert data["in_place"] is True
    validate_against_append_schema(data)
    assert sorted(path.name for path in workdir.iterdir()) == [
        "in_place.json",
        "input.pdb",
    ]

    # --no-validate in place requires the explicit --in-place safety flag.
    guarded = build_input(workdir, capsys, "guarded.pdb")
    guarded_text = guarded.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(guarded),
            "-o",
            str(guarded),
            "-s",
            "K",
            "--no-validate",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "in-place update with --no-validate requires --in-place",
    )
    assert guarded.read_text(encoding="utf-8") == guarded_text

    # --in-place rejects distinct input/output paths.
    other_out = workdir / "other.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(guarded),
            "-o",
            str(other_out),
            "-s",
            "K",
            "--in-place",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "--in-place requires -o/--output to name the same file as "
        "-i/--input",
    )
    assert not other_out.exists()

    # --in-place + --no-validate on the same path is allowed.
    in_place_no_validate = build_input(
        workdir, capsys, "in_place_nv.pdb"
    )
    nv_manifest = workdir / "in_place_nv.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(in_place_no_validate),
            "-o",
            str(in_place_no_validate),
            "-s",
            "K",
            "--in-place",
            "--no-validate",
            "--manifest",
            str(nv_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: skipped, in place)"
    ).format(in_place_no_validate)
    assert residue_names(in_place_no_validate) == ["ALA", "LYS", "LYS"]
    nv_data = load_manifest(nv_manifest)
    assert nv_data["in_place"] is True
    assert nv_data["validation"] is None
    validate_against_append_schema(nv_data)

    # Equivalent spelling of the same path is recognized by path identity.
    dotted_in_place = build_input(workdir, capsys, "dotted.pdb")
    dotted_text = str(dotted_in_place.parent / "." / dotted_in_place.name)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(dotted_in_place),
            "-o",
            dotted_text,
            "-s",
            "K",
            "--in-place",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert "(validation: skipped, in place)" in stdout
    assert residue_names(dotted_in_place) == ["ALA", "LYS", "LYS"]

    # Validation errors during an explicit in-place update keep the input.
    error_in_place = build_input(workdir, capsys, "error_in_place.pdb")
    error_text = error_in_place.read_text(encoding="utf-8")

    def fake_error(structure, **kwargs):
        return error_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(error_in_place),
            "-o",
            str(error_in_place),
            "-s",
            "K",
            "--in-place",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert error_in_place.read_text(encoding="utf-8") == error_text


# ---------------------------------------------------------------------------
# Chain selection
# ---------------------------------------------------------------------------


def test_auto_and_explicit_chain_selection(workdir, capsys):
    single_x = build_input(
        workdir, capsys, "single_x.pdb", "AK", "--chain-id", "X"
    )
    out_x = workdir / "x_out.pdb"
    manifest_x = workdir / "x_out.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(single_x),
            "-o",
            str(out_x),
            "-s",
            "G",
            "--manifest",
            str(manifest_x),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip().startswith(
        "Appended 1 residue(s) to chain X (model 0) -> {} ".format(out_x)
    )
    assert residue_names(out_x, "X") == ["ALA", "LYS", "GLY"]
    data_x = load_manifest(manifest_x)
    assert data_x["chain_id"] == "X"
    validate_against_append_schema(data_x)

    punctuation = build_input(
        workdir, capsys, "punctuation.pdb", "AK", "--chain-id", "*"
    )
    punct_out = workdir / "punct_out.pdb"
    punct_manifest = workdir / "punct_out.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(punctuation),
            "-o",
            str(punct_out),
            "-s",
            "G",
            "--manifest",
            str(punct_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "chain *" in stdout
    punct_data = load_manifest(punct_manifest)
    assert punct_data["chain_id"] == "*"
    validate_against_append_schema(punct_data)

    multi = build_multi(
        workdir,
        capsys,
        "multi",
        [
            {"chain_id": "A", "residues": "AK"},
            {"chain_id": "B", "residues": "AK"},
        ],
    )
    multi_out = workdir / "multi_out.pdb"
    multi_manifest = workdir / "multi_out.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(multi_out),
            "-s",
            "G",
            "--manifest",
            str(multi_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == (
        "note: structure has 2 chains (A, B); using chain 'A' in model 0 "
        "(use --chain ID to select another)\n"
    )
    assert "chain A (model 0)" in stdout
    assert residue_names(multi_out, "A") == ["ALA", "LYS", "GLY"]
    assert residue_names(multi_out, "B") == ["ALA", "LYS"]
    multi_data = load_manifest(multi_manifest)
    assert multi_data["chain_id"] == "A"
    validate_against_append_schema(multi_data)

    quiet_out = workdir / "multi_quiet.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(quiet_out),
            "-s",
            "G",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stdout == ""
    assert stderr == ""
    assert residue_names(quiet_out, "A") == ["ALA", "LYS", "GLY"]

    explicit_out = workdir / "multi_b.pdb"
    explicit_manifest = workdir / "multi_b.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(explicit_out),
            "-s",
            "G",
            "--chain",
            "B",
            "--manifest",
            str(explicit_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "chain B (model 0)" in stdout
    assert residue_names(explicit_out, "A") == ["ALA", "LYS"]
    assert residue_names(explicit_out, "B") == ["ALA", "LYS", "GLY"]
    explicit_data = load_manifest(explicit_manifest)
    assert explicit_data["chain_id"] == "B"

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(workdir / "never_c.pdb"),
            "-s",
            "G",
            "--chain",
            "C",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Chain 'C' not found in model 0 (available chains: ['A', 'B'])",
    )
    assert not (workdir / "never_c.pdb").exists()

    no_a = build_multi(
        workdir,
        capsys,
        "no_a",
        [
            {"chain_id": "B", "residues": "AK"},
            {"chain_id": "C", "residues": "AK"},
        ],
    )
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(no_a),
            "-o",
            str(workdir / "never_no_a.pdb"),
            "-s",
            "G",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Chain 'A' not found in model 0 (available chains: ['B', 'C']); "
        "use --chain ID",
    )
    assert not (workdir / "never_no_a.pdb").exists()


# ---------------------------------------------------------------------------
# Insertion conflicts and action-specific messages
# ---------------------------------------------------------------------------


def test_insert_terminus_and_oxt_conflicts(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    input_text = input_pdb.read_text(encoding="utf-8")
    out = workdir / "never.pdb"
    conflict_cases = [
        (
            ["--insert-after", "1", "--terminus", "N"],
            "--insert-after cannot be combined with --terminus; insertion is "
            "strictly internal between residues (omit --terminus or use "
            "--terminus N without --insert-after to prepend)",
        ),
        (
            ["--insert-after", "1", "--terminus", "C"],
            "--insert-after cannot be combined with --terminus; insertion is "
            "strictly internal between residues",
        ),
        (
            ["--insert-after", "1", "--preserve-oxt"],
            "--insert-after cannot be combined with "
            "--preserve-oxt/--no-preserve-oxt; OXT is carried with the rigid "
            "suffix",
        ),
        (
            ["--insert-after", "1", "--no-preserve-oxt"],
            "--insert-after cannot be combined with "
            "--preserve-oxt/--no-preserve-oxt; OXT is carried with the rigid "
            "suffix",
        ),
    ]
    for extra, expected_message in conflict_cases:
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "G",
            ]
            + extra,
            capsys,
        )
        assert_clean_error(code, stdout, stderr, expected_message)
        assert not out.exists()
        assert input_pdb.read_text(encoding="utf-8") == input_text

    insert_out = workdir / "inserted.pdb"
    insert_manifest = workdir / "inserted.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(insert_out),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--manifest",
            str(insert_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip() == (
        "Inserted 1 residue(s) after residue 1 of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(insert_out)
    assert residue_names(insert_out) == ["ALA", "GLY", "LYS"]
    validate_against_append_schema(load_manifest(insert_manifest))

    prepend_out = workdir / "prepended.pdb"
    prepend_manifest = workdir / "prepended.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(prepend_out),
            "-s",
            "G",
            "--terminus",
            "N",
            "--manifest",
            str(prepend_manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip() == (
        "Prepended 1 residue(s) to N-terminus of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(prepend_out)
    assert residue_names(prepend_out) == ["GLY", "ALA", "LYS"]
    validate_against_append_schema(load_manifest(prepend_manifest))


def test_action_specific_success_messages_quiet_and_verbose(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    out = workdir / "out.pdb"

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--verbose",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    assert (
        "verbose: append action=append chain=A model=0 format=pdb "
        "validate=on header=preserve in_place=false output={}".format(out)
        in stderr
    )
    assert "manifest=none" in stderr
    assert "preserve_oxt=true" in stderr
    assert "dry_run=false" in stderr

    quiet_out = workdir / "quiet.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(quiet_out),
            "-s",
            "K",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert quiet_out.exists()

    def fake_warning(structure, **kwargs):
        return warning_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    quiet_warn_out = workdir / "quiet_warn.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(quiet_warn_out),
            "-s",
            "K",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert quiet_warn_out.exists()

    def fake_error(structure, **kwargs):
        return error_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    quiet_error_out = workdir / "quiet_error.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(quiet_error_out),
            "-s",
            "K",
            "--quiet",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert not quiet_error_out.exists()


# ---------------------------------------------------------------------------
# Dry run
# ---------------------------------------------------------------------------


def test_dry_run_no_writes_and_plan(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    input_text = input_pdb.read_text(encoding="utf-8")
    out = workdir / "dry_out.pdb"
    manifest = workdir / "dry_manifest.json"

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,K",
            "--manifest",
            str(manifest),
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout == "\n".join(
        [
            "Dry run: append",
            "  action: append",
            "  input: {}".format(input_pdb),
            "  output: {} (pdb)".format(out),
            "  manifest: {}".format(manifest),
            "  model: 0",
            "  chain: A",
            "  sequence: A-K (2 residue(s))",
            "  insert_after: none",
            "  preserve_oxt: true",
            "  header_mode: preserve",
            "  validate: on",
            "  in_place: false",
        ]
    ) + "\n"
    assert not out.exists()
    assert not manifest.exists()
    assert input_pdb.read_text(encoding="utf-8") == input_text

    sentinel = workdir / "sentinel.pdb"
    sentinel.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(sentinel),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert "Dry run: insert" in stdout
    assert "  action: insert" in stdout
    assert "  insert_after: 1" in stdout
    assert "  sequence: G (1 residue(s))" in stdout
    assert "  manifest: none" in stdout
    assert sentinel.read_text(encoding="utf-8") == "SENTINEL"

    quiet_out = workdir / "dry_quiet.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(quiet_out),
            "-s",
            "K",
            "--dry-run",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.startswith("Dry run: append\n")
    assert not quiet_out.exists()

    in_place_manifest = workdir / "dry_in_place.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(input_pdb),
            "-s",
            "K",
            "--in-place",
            "--manifest",
            str(in_place_manifest),
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert "  in_place: true" in stdout
    assert "  manifest: {}".format(in_place_manifest) in stdout
    assert not in_place_manifest.exists()
    assert input_pdb.read_text(encoding="utf-8") == input_text


def test_dry_run_validation_outcomes_and_no_validate(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)

    def fake_error(structure, **kwargs):
        return error_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    out = workdir / "dry_err.pdb"
    manifest = workdir / "dry_err.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--manifest",
            str(manifest),
            "--dry-run",
        ],
        capsys,
    )
    assert code == 1
    assert "Dry run: append" in stdout
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert not out.exists()
    assert not manifest.exists()

    def fake_warning(structure, **kwargs):
        return warning_report()

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    warn_out = workdir / "dry_warn.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(warn_out),
            "-s",
            "K",
            "--dry-run",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert "Dry run: append" in stdout
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert not warn_out.exists()

    def fail_validate(*args, **kwargs):
        raise AssertionError("validation should be skipped")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    no_validate_out = workdir / "dry_nv.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(no_validate_out),
            "-s",
            "K",
            "--dry-run",
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "  validate: off" in stdout
    assert not no_validate_out.exists()

    capped = workdir / "capped.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "-o",
            str(capped),
            "--cap",
            "3",
            "--no-validate",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0, stderr
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(capped),
            "-o",
            str(workdir / "never_capped.pdb"),
            "-s",
            "A",
            "--dry-run",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot append to a capped C terminus (NME)",
        "only the 20 standard amino acids can be extended",
    )
    assert "Dry run:" not in stdout
    assert not (workdir / "never_capped.pdb").exists()


# ---------------------------------------------------------------------------
# Bare sequence notes, quiet/verbose and dash path rejection
# ---------------------------------------------------------------------------


def test_bare_sequence_notes(workdir, capsys):
    input_pdb = build_input(workdir, capsys)

    out = workdir / "ace.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "ACE"],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s ACE' is interpreted as the legacy one-letter sequence "
        "1A-2C-3E; use ccd:ACE if you meant a CCD component "
        "(caps are not added by append)\n"
    )
    assert residue_names(out) == ["ALA", "LYS", "ALA", "CYS", "GLU"]
    assert "NME" not in residue_names(out)

    nme_out = workdir / "nme.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(nme_out),
            "-s",
            "NME",
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s NME' is interpreted as the legacy one-letter sequence "
        "1N-2M-3E; use ccd:NME if you meant a CCD component "
        "(caps are not added by append)\n"
    )
    assert "  sequence: N-M-E (3 residue(s))" in stdout
    assert not nme_out.exists()

    sep_out = workdir / "sep.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(sep_out),
            "-s",
            "SEP",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == (
        "note: '-s SEP' is interpreted as the legacy one-letter sequence "
        "1S-2E-3P; use ccd:SEP if you meant a CCD component "
        "(caps are not added by append)\n"
    )
    assert residue_names(sep_out) == [
        "ALA",
        "LYS",
        "SER",
        "GLU",
        "PRO",
    ]

    empty_cache = workdir / "empty_ccd"
    empty_cache.mkdir()
    uncached_out = workdir / "sep_uncached.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(uncached_out),
            "-s",
            "SEP",
            "--ccd-cache",
            str(empty_cache),
            "--ccd-offline",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert residue_names(uncached_out) == [
        "ALA",
        "LYS",
        "SER",
        "GLU",
        "PRO",
    ]

    k_out = workdir / "k.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(k_out), "-s", "K"],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(workdir / "aksk.pdb"),
            "-s",
            "AKSK",
            "--dry-run",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""

    quiet_out = workdir / "ace_quiet.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(quiet_out),
            "-s",
            "ACE",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0
    assert stdout == ""
    assert stderr == ""
    assert quiet_out.exists()


def test_dash_path_rejection(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    input_text = input_pdb.read_text(encoding="utf-8")
    out = workdir / "out.pdb"
    cases = [
        (["-i", "-", "-o", str(out), "-s", "K"], "--input"),
        (["-i", str(input_pdb), "-o", "-", "-s", "K"], "--output"),
        (
            [
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
                "--manifest",
                "-",
            ],
            "--manifest",
        ),
        (
            [
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
                "--residue-file",
                "-",
            ],
            "--residue-file",
        ),
        (
            [
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
                "--rotamers",
                "-",
            ],
            "--rotamers",
        ),
        (
            [
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
                "--stereoisomers",
                "-",
            ],
            "--stereoisomers",
        ),
        (
            [
                "-i",
                str(input_pdb),
                "-o",
                str(out),
                "-s",
                "K",
                "--ccd-cache",
                "-",
            ],
            "--ccd-cache",
        ),
    ]
    for argv, what in cases:
        code, stdout, stderr = run_cli(["append"] + argv, capsys)
        assert code == 1
        assert stdout == ""
        assert stderr == (
            "error: {} '-' is not supported: provide a file path "
            "(stdin/stdout conventions are not implemented)\n"
        ).format(what)
        assert not out.exists()
        assert not (workdir / "-").exists()
        assert input_pdb.read_text(encoding="utf-8") == input_text
    assert sorted(path.name for path in workdir.iterdir()) == [
        "input.pdb"
    ]


# ---------------------------------------------------------------------------
# Models and direct Namespace compatibility
# ---------------------------------------------------------------------------


def test_model_selection_errors_and_manifest(workdir, capsys):
    input_pdb = build_input(workdir, capsys)

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(workdir / "never.pdb"),
            "-s",
            "K",
            "--model",
            "5",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Model 5 not found in the structure (available models: [0])",
    )
    assert not (workdir / "never.pdb").exists()

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(workdir / "never_neg.pdb"),
            "-s",
            "K",
            "--model",
            "-1",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr
    assert "Traceback" not in stderr
    assert not (workdir / "never_neg.pdb").exists()

    multi_model = workdir / "models.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(multi_model),
            "--models",
            "2",
            "--no-validate",
            "--quiet",
        ],
        capsys,
    )
    assert code == 0, stderr
    out = workdir / "model_out.pdb"
    manifest = workdir / "model_out.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi_model),
            "-o",
            str(out),
            "-s",
            "G",
            "--model",
            "1",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "(model 1)" in stdout
    assert residue_names(out, "A", 0) == ["ALA", "LYS"]
    assert residue_names(out, "A", 1) == ["ALA", "LYS", "GLY"]
    data = load_manifest(manifest)
    assert data["model_id"] == 1
    validate_against_append_schema(data)


def test_direct_namespace_defaults_and_model_validation(
    workdir, capsys, monkeypatch
):
    input_pdb = build_input(workdir, capsys)
    out = workdir / "namespace_out.pdb"
    calls = []

    def fake_validate(structure, **kwargs):
        calls.append(kwargs)
        return ValidationReport(issues=[])

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    namespace = argparse.Namespace(
        input=str(input_pdb),
        output=str(out),
        sequence="K",
        residue_file=None,
        chain="A",
        terminus="C",
        preserve_oxt=True,
        ss=None,
        rotamers=None,
        stereoisomers=None,
        format=None,
        preserve_header=True,
        rewrite_header=False,
        ccd_cache=None,
        ccd_offline=None,
        insert_after=None,
        model=0,
    )
    code = append_module.command_append(namespace)
    assert code == 0
    captured = capsys.readouterr()
    assert captured.err == ""
    assert (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))".format(out)
        in captured.out
    )
    assert len(calls) == 1
    assert calls[0]["chain_id"] == "A"
    assert out.exists()

    for invalid_model in (-1, "1", True):
        bad = argparse.Namespace(**vars(namespace))
        bad.output = str(workdir / "never_model.pdb")
        bad.model = invalid_model
        with pytest.raises(
            CLIError,
            match="model must be an integer >= 0, got ",
        ):
            append_module.command_append(bad)
    assert not (workdir / "never_model.pdb").exists()


# ---------------------------------------------------------------------------
# Clean valid appends under default validation
# ---------------------------------------------------------------------------


def test_valid_library_ccd_custom_appends_clean_under_default_validation(
    workdir, capsys
):
    input_pdb = build_input(workdir, capsys)

    library_out = workdir / "library.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(library_out),
            "-s",
            "S:phosphorylation,K",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "(validation: 0 error(s), 0 warning(s))" in stdout
    assert residue_names(library_out) == ["ALA", "LYS", "Q3W", "LYS"]

    ccd_out = workdir / "ccd.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(ccd_out),
            "-s",
            "ccd:SEP",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "(validation: 0 error(s), 0 warning(s))" in stdout
    assert residue_names(ccd_out) == ["ALA", "LYS", "SEP"]

    custom = write_custom_file(workdir / "custom.json")
    custom_out = workdir / "custom.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(custom_out),
            "-s",
            "custom:MYRES,K",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert "(validation: 0 error(s), 0 warning(s))" in stdout
    assert residue_names(custom_out) == ["ALA", "LYS", "MYR", "LYS"]


# ---------------------------------------------------------------------------
# Append manifest schema
# ---------------------------------------------------------------------------


def test_append_manifest_schema_negative_cases(workdir, capsys):
    input_pdb = build_input(workdir, capsys)
    out = workdir / "schema_out.pdb"
    manifest = workdir / "schema_manifest.json"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0, stderr
    base = load_manifest(manifest)
    jsonschema = pytest.importorskip("jsonschema")
    schema = validate_against_append_schema(base)
    validator = jsonschema.Draft202012Validator(schema)
    assert validator.is_valid(base)

    invalid_documents = []
    for key, value in (
        ("schema_version", 2),
        ("schema_version", True),
        ("tool_version", ""),
        ("command", "build"),
        ("action", "delete"),
        ("input", ""),
        ("output", ""),
        ("format", "xyz"),
        ("model_id", -1),
        ("model_id", True),
        ("chain_id", "AB"),
        ("chain_id", "A\n"),
        ("chain_id", "A\r"),
        ("chain_id", "A\u2028"),
        ("sequence", []),
        ("sequence", [1]),
        ("input_sequence", ""),
        ("residue_count", -1),
        ("insert_after", "1"),
        ("terminus", "X"),
        ("preserve_oxt", "yes"),
        ("header_mode", "keep"),
        ("in_place", 1),
        ("catalog", []),
        ("validation", []),
        (
            "validation",
            {"ok": True, "errors": 0, "warnings": 0},
        ),
        (
            "validation",
            {
                "ok": True,
                "errors": -1,
                "warnings": 0,
                "issues": [],
            },
        ),
        (
            "validation",
            {
                "ok": True,
                "errors": 0,
                "warnings": 0,
                "issues": [{"severity": "error"}],
            },
        ),
        ("extra", 1),
    ):
        document = dict(base)
        document[key] = value
        invalid_documents.append(((key, value), document))
    for label, document in invalid_documents:
        assert not validator.is_valid(document), label

    # Null validation and warning issue payloads are schema-valid.
    no_validate = dict(base)
    no_validate["validation"] = None
    assert validator.is_valid(no_validate)
    warning_doc = dict(base)
    warning_doc["validation"] = {
        "ok": True,
        "errors": 0,
        "warnings": 1,
        "issues": [
            {
                "severity": "warning",
                "code": "clash",
                "residue_id": 2,
                "message": "minor clash",
                "value": 1.6,
                "expected": 1.8,
            }
        ],
    }
    assert validator.is_valid(warning_doc)
