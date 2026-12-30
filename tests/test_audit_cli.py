"""Audit regression tests for PCcli hard safety/UX fixes."""

import json
import os
import stat
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from Bio.PDB import PDBIO, PDBParser
from PeptideConstructor import PCcli
from PeptideConstructor.api import seq2pep
from PeptideConstructor.validation import ValidationIssue, ValidationReport

CUSTOM_ATOMS = [
    {
        "name": "CB",
        "element": "C",
        "refs": ["N", "C", "CA"],
        "length": 1.53,
        "angle": 111.0,
        "dihedral": 122.0,
    }
]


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


def assert_clean_error(code, out, err, *substrings):
    assert code == 1
    assert out == ""
    assert err.startswith("error: ")
    assert "Traceback" not in err
    for text in substrings:
        assert text in err


def write_custom_file(path, residues=None):
    if residues is None:
        residues = {
            "MYRES": {
                "pdb_name": "MYR",
                "parent": "K",
                "chirality": "L",
                "atoms": CUSTOM_ATOMS,
            }
        }
    path.write_text(
        json.dumps({"schema_version": 1, "residues": residues}),
        encoding="utf-8",
    )
    return path


def build_pdb(path, sequence, cap=0, ss="l", catalog=None):
    structure, _ = seq2pep(sequence, cap, ss, catalog=catalog)
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(path))
    return path


def residue_names(path):
    structure = PDBParser(QUIET=True).get_structure("audit", str(path))
    return [
        residue.get_resname().strip()
        for residue in structure[0]["A"].child_list
    ]


def first_line(path):
    return Path(path).read_text(encoding="utf-8").splitlines()[0]


# ---------------------------------------------------------------------------
# 1. Strict spec JSON parsing
# ---------------------------------------------------------------------------


def test_spec_duplicate_keys_rejected_top_and_nested(workdir, capsys):
    out = workdir / "out.pdb"
    top_path = workdir / "dup_top.json"
    top_path.write_text(
        '{"schema_version": 1, "residues": "A", "residues": "K", '
        '"output": %s}' % json.dumps(str(out)),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(top_path)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "duplicate JSON key 'residues'",
        str(top_path),
    )
    assert not out.exists()

    nested_path = workdir / "dup_nested.json"
    nested_path.write_text(
        '{"schema_version": 1, "residues": "A", "extra": {"a": 1, "a": 2}, '
        '"output": %s}' % json.dumps(str(out)),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(nested_path)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "duplicate JSON key 'a'",
        str(nested_path),
    )
    assert not out.exists()


@pytest.mark.parametrize(
    "ss_raw, token",
    [
        ('["a", NaN]', "NaN"),
        ('["a", Infinity]', "Infinity"),
        ('["a", -Infinity]', "-Infinity"),
        ("[[0, 1e999]]", "1e999"),
    ],
)
def test_spec_nonfinite_numbers_rejected(workdir, capsys, ss_raw, token):
    out = workdir / "out.pdb"
    spec_path = workdir / "nonfinite.json"
    spec_path.write_text(
        '{"schema_version": 1, "residues": "AK", "secondary_structure": %s, '
        '"output": %s}' % (ss_raw, json.dumps(str(out))),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec_path)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "non-finite",
        token,
        str(spec_path),
    )
    assert not out.exists()


def test_spec_invalid_utf8_and_missing_file(workdir, capsys):
    bad_utf8 = workdir / "bad_utf8.json"
    bad_utf8.write_bytes(b'{"schema_version": 1, "residues": "\xff"}')
    code, stdout, stderr = run_cli(["build", "--spec", str(bad_utf8)], capsys)
    assert_clean_error(
        code, stdout, stderr, "UTF-8", str(bad_utf8)
    )
    assert "Traceback" not in stderr

    missing = workdir / "missing.json"
    code, stdout, stderr = run_cli(["build", "--spec", str(missing)], capsys)
    assert_clean_error(
        code, stdout, stderr, "spec file not found", str(missing)
    )


# ---------------------------------------------------------------------------
# 2. Sequence trailing newline / whitespace handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "sequence, expected_header, expected_names",
    [
        ("A\n", "USER  Sequence : 1A ", ["ALA"]),
        ("AK\n", "USER  Sequence : 1A-2K ", ["ALA", "LYS"]),
        ("A\r\n", "USER  Sequence : 1A ", ["ALA"]),
        (" A ", "USER  Sequence : 1A ", ["ALA"]),
        ("A\nK", "USER  Sequence : 1A-2K ", ["ALA", "LYS"]),
    ],
)
def test_sequence_trailing_newline_and_whitespace(
    workdir, capsys, sequence, expected_header, expected_names
):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["-s", sequence, "-o", str(out)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert first_line(out) == expected_header
    assert residue_names(out) == expected_names
    assert "has been generated and saved" in stdout


@pytest.mark.parametrize("sequence", ["\n", " \r\n ", "   "])
def test_sequence_whitespace_only_still_rejected(workdir, capsys, sequence):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["-s", sequence, "-o", str(out)], capsys
    )
    assert_clean_error(code, stdout, stderr, "sequence must not be empty")
    assert not out.exists()


# ---------------------------------------------------------------------------
# 3. Legacy invalid-letter position/suggestions + legacy preservation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "sequence, bad_token, position",
    [
        ("AB", "B", 2),
        ("X", "X", 1),
        ("AKZ", "Z", 3),
    ],
)
def test_legacy_invalid_letter_reports_position(
    workdir, capsys, sequence, bad_token, position
):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["-s", sequence, "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token '{}' at position {}".format(
            bad_token, position
        ),
        "Unknown residue key '{}'".format(bad_token),
    )
    assert not out.exists()


def test_legacy_invalid_letter_in_spec_and_append_consistent(
    workdir, capsys
):
    out = workdir / "out.pdb"
    spec = workdir / "spec.json"
    spec.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": "AB",
                "output": str(out),
            }
        ),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid residue token 'B' at position 2",
    )
    assert not out.exists()

    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(input_pdb),
            "-s",
            "AB",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "invalid residue token 'B' at position 2"
    )

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "AX",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "invalid residue token 'X' at position 2"
    )
    assert not out.exists()


def test_legacy_valid_sequences_preserved(workdir, capsys):
    cases = [
        ("SEP", "USER  Sequence : 1S-2E-3P ", ["SER", "GLU", "PRO"], ""),
        (
            "ACE",
            "USER  Sequence : 1A-2C-3E ",
            ["ALA", "CYS", "GLU"],
            "note: '-s ACE' is interpreted as the legacy one-letter sequence "
            "1A-2C-3E; use --cap for ACE/NME caps or 'ccd:ACE' for a CCD "
            "component\n",
        ),
        ("g", "USER  Sequence : 1g ", ["GLY"], ""),
        (
            "AKSK",
            "USER  Sequence : 1A-2K-3S-4K ",
            ["ALA", "LYS", "SER", "LYS"],
            "",
        ),
    ]
    for index, (
        sequence,
        expected_header,
        expected_names,
        expected_stderr,
    ) in enumerate(cases):
        out = workdir / "legacy_{}.pdb".format(index)
        code, stdout, stderr = run_cli(
            ["-s", sequence, "-o", str(out)], capsys
        )
        assert code == 0, (sequence, stderr)
        assert stderr == expected_stderr
        assert first_line(out) == expected_header
        assert residue_names(out) == expected_names


# ---------------------------------------------------------------------------
# 4. Trailing separators, file modes and symlink policy
# ---------------------------------------------------------------------------


def test_trailing_path_separator_rejected(workdir, capsys):
    newdir = workdir / "newdir"
    code, stdout, stderr = run_cli(
        ["-s", "A", "-o", str(newdir) + "/"], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "output path", "path separator"
    )
    assert not newdir.exists()
    assert not (workdir / "newdir").exists()

    out = workdir / "out.pdb"
    manifest_dir = workdir / "manifestdir"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "-o",
            str(out),
            "--manifest",
            str(manifest_dir) + "/",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "manifest path", "path separator"
    )
    assert not out.exists()
    assert not manifest_dir.exists()

    existing = workdir / "existing_dir"
    existing.mkdir()
    code, stdout, stderr = run_cli(
        ["-s", "A", "-o", str(existing)], capsys
    )
    assert_clean_error(code, stdout, stderr, "output path is a directory")

    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    append_dir = workdir / "appenddir"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(append_dir) + "/",
            "-s",
            "K",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "output path", "path separator"
    )
    assert not append_dir.exists()


def test_atomic_write_file_modes_and_symlink_policy(workdir, capsys):
    current_umask = os.umask(0)
    os.umask(current_umask)
    expected_default = 0o666 & ~current_umask

    out = workdir / "out.pdb"
    manifest = workdir / "manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stat.S_IMODE(os.stat(out).st_mode) == expected_default
    assert stat.S_IMODE(os.stat(manifest).st_mode) == expected_default

    os.chmod(out, 0o640)
    os.chmod(manifest, 0o604)
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "K",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stat.S_IMODE(os.stat(out).st_mode) == 0o640
    assert stat.S_IMODE(os.stat(manifest).st_mode) == 0o604
    assert first_line(out) == "USER  Sequence : 1K "
    assert json.loads(manifest.read_text(encoding="utf-8"))["input"] == "K"

    target = workdir / "target.txt"
    target.write_text("ORIGINAL", encoding="utf-8")
    link = workdir / "link.pdb"
    link.symlink_to(target.resolve())
    code, stdout, stderr = run_cli(["-s", "A", "-o", str(link)], capsys)
    assert code == 0
    assert stderr == ""
    assert not link.is_symlink()
    assert link.is_file()
    assert "ATOM" in link.read_text(encoding="utf-8")
    assert target.read_text(encoding="utf-8") == "ORIGINAL"
    assert stat.S_IMODE(os.stat(link).st_mode) == expected_default


# ---------------------------------------------------------------------------
# 5. Alias manifest metadata
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "alias, equivalent, parent, chirality, standard_pdb",
    [
        ("N:deamidation", "D", "N", "L", "ASP"),
        ("n:deamidation", "d", "n", "D", "ASP"),
    ],
)
def test_alias_manifest_metadata(
    workdir, capsys, alias, equivalent, parent, chirality, standard_pdb
):
    out = workdir / "alias.pdb"
    manifest = workdir / "alias.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,{},K".format(alias),
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "USER  Residues : 1A-2{}-3K".format(alias)
    assert lines[1] == "USER  Map : 2={}({},alias_of={})".format(
        alias, standard_pdb, equivalent
    )
    entry = json.loads(manifest.read_text(encoding="utf-8"))["residues"][1]
    assert entry["kind"] == "alias"
    assert entry["parent"] == parent
    assert entry["method"] == "deamidation"
    assert entry["site"] == "ND2"
    assert entry["chirality"] == chirality
    assert entry["equivalent_to"] == equivalent
    assert entry["resolved_key"] == equivalent
    assert entry["pdb_name"] == standard_pdb
    assert entry["provenance"]["mode"] == "standard_alias"


# ---------------------------------------------------------------------------
# 6. Control-character injection defenses
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_content",
    [
        "2=x\nUSER  forged",
        "2=x\rUSER  forged",
        "2=x\tUSER  forged",
        "2=x\x00USER  forged",
        "2=x\x1bUSER  forged",
        "2=x\x7fUSER  forged",
        "2=x\u2028USER  forged",
    ],
)
def test_pdb_user_record_rejects_control_characters(bad_content):
    with pytest.raises(PCcli.CLIError) as excinfo:
        PCcli._wrap_user_record("Map", bad_content, ("; ", ","))
    assert "control" in str(excinfo.value)


def test_build_pdb_header_rejects_control_characters_and_keeps_wrap():
    info = PCcli._ResidueInfo(
        position=0,
        input_key="custom:X",
        kind="custom",
        resolved_key="custom:X",
        pdb_name="XXX",
        chirality="L",
        parent="K",
        method="bad\nmethod",
        site="OG",
        equivalent_to=None,
        provenance=None,
    )
    with pytest.raises(PCcli.CLIError) as excinfo:
        PCcli._build_pdb_header(False, ["1custom:X"], [info], 0)
    assert "control" in str(excinfo.value)

    safe_info = PCcli._ResidueInfo(
        position=0,
        input_key="custom:X",
        kind="custom",
        resolved_key="custom:X",
        pdb_name="XXX",
        chirality="L",
        parent="K",
        method="custom",
        site="OG",
        equivalent_to=None,
        provenance=None,
    )
    header = PCcli._build_pdb_header(False, ["custom:X"], [safe_info], 0)
    for line in header.splitlines():
        assert len(line) <= 80
    assert header.startswith("USER  Residues : 1custom:X\n")
    assert "USER  Map : 1=custom:X(XXX,parent=K,method=custom,site=OG)\n" in header

    with pytest.raises(PCcli.CLIError):
        PCcli._build_pdb_header(False, ["1A\nUSER  forged"], [], 0)


def test_list_and_show_display_sanitizes_control_characters(
    workdir, capsys, monkeypatch
):
    assert "\n" not in PCcli._cell("bad\tmethod\nnext\x01")
    assert "\t" not in PCcli._cell("bad\tmethod\nnext\x01")
    assert "bad method next " in PCcli._cell("bad\tmethod\nnext\x01")
    provenance = PCcli._format_provenance(
        {"mode": "m\node", "notes": "line1\nline2\tend"}
    )
    assert "\n" not in provenance
    assert "\t" not in provenance
    assert "m ode" in provenance
    assert "line1 line2 end" in provenance

    entry = {
        "key": "X:bad",
        "pdb_name": "BAD",
        "parent": "X",
        "chirality": "L",
        "method": "bad\nmethod",
        "site": "S\tG",
        "equivalent_to": None,
        "provenance": {"mode": "m\node", "notes": "line1\nline2"},
    }
    table = PCcli._list_table([entry])
    assert "bad\nmethod" not in table
    assert "bad method" in table
    assert "S G" in table
    assert "m ode" in table
    assert "\t" not in table

    class FakeCatalog:
        def list_modified_residues(self):
            return [dict(entry)]

        def catalog_info(self):
            return {
                "builtin_counts": {
                    "products": 1,
                    "novel": 1,
                    "aliases": 0,
                }
            }

        def parent_keys(self):
            return ("X",)

        def method_keys(self):
            return ("bad\nmethod",)

        def resolve_key(self, key):
            if key != "X:bad":
                raise ValueError("Unknown residue key {!r}".format(key))
            spec = SimpleNamespace(
                key="X:bad",
                pdb_name="BAD",
                parent="X",
                chirality="L",
                method="bad\nmethod",
                site="S\tG",
                atoms=(),
                provenance={"mode": "m\node", "notes": "line1\nline2"},
                equivalent_to=None,
            )
            return ("spec", spec)

        def is_custom_key(self, key):
            return False

        def is_alias_key(self, key):
            return False

        def is_library_key(self, key):
            return True

        def pdb_name_for_key(self, key):
            return "BAD"

        def chirality_for_key(self, key):
            return "L"

    monkeypatch.setattr(PCcli, "_load_catalog", lambda files: FakeCatalog())

    code, stdout, stderr = run_cli(["list"], capsys)
    assert code == 0
    assert stderr == ""
    assert "bad method" in stdout
    assert "bad\nmethod" not in stdout

    code, stdout, stderr = run_cli(["list", "--parent", "X"], capsys)
    assert code == 0
    assert stderr == ""
    assert "bad method" in stdout
    assert "S G" in stdout
    assert "m ode" in stdout
    assert "bad\nmethod" not in stdout
    assert "\t" not in stdout

    code, stdout, stderr = run_cli(["show", "X:bad"], capsys)
    assert code == 0
    assert stderr == ""
    assert "bad method" in stdout
    assert "S G" in stdout
    assert "m ode" in stdout
    assert "line1 line2" in stdout
    assert "bad\nmethod" not in stdout
    assert "\t" not in stdout


# ---------------------------------------------------------------------------
# 7. JSON numeric scalar safety
# ---------------------------------------------------------------------------


def test_json_safe_handles_numeric_scalars_and_nonfinite():
    safe = PCcli._json_safe(
        {
            "i64": np.int64(3),
            "i32": np.int32(4),
            "f32": np.float32(1.5),
            "nan32": np.float32("nan"),
            "inf64": np.float64("inf"),
            "neg_inf": float("-inf"),
            "flag": np.bool_(True),
            "seq": (np.int16(2), np.float64("-inf")),
        }
    )
    assert safe["i64"] == 3 and type(safe["i64"]) is int
    assert safe["i32"] == 4 and type(safe["i32"]) is int
    assert safe["f32"] == 1.5 and type(safe["f32"]) is float
    assert safe["nan32"] is None
    assert safe["inf64"] is None
    assert safe["neg_inf"] is None
    assert safe["flag"] is True
    assert safe["seq"] == [2, None]
    encoded = json.dumps(safe, allow_nan=False)
    assert "NaN" not in encoded
    assert "Infinity" not in encoded


def test_validate_json_and_manifest_handle_numpy_scalar_values(
    workdir, capsys, monkeypatch
):
    pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)

    def fake_validate(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="warning",
                    code="bond_length",
                    residue_id=1,
                    message="numeric scalar issue",
                    value=np.float32(1.25),
                    expected=np.float32("nan"),
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "NaN" not in stdout
    assert "Infinity" not in stdout
    payload = json.loads(stdout)
    issue = payload["issues"][0]
    assert issue["value"] == pytest.approx(1.25)
    assert issue["expected"] is None

    def fake_validate_inf(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="warning",
                    code="bond_length",
                    residue_id=1,
                    message="numeric scalar issue",
                    value=np.float32(1.5),
                    expected=np.float32("inf"),
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate_inf)
    out = workdir / "out.pdb"
    manifest = workdir / "out.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    text = manifest.read_text(encoding="utf-8")
    assert "NaN" not in text
    assert "Infinity" not in text
    data = json.loads(text)
    manifest_issue = data["validation"]["issues"][0]
    assert manifest_issue["value"] == pytest.approx(1.5)
    assert manifest_issue["expected"] is None


# ---------------------------------------------------------------------------
# 8. main unexpected-exception resilience
# ---------------------------------------------------------------------------


def test_main_unexpected_exception_resilience(capsys, monkeypatch):
    def boom(files):
        raise RuntimeError("boom")

    monkeypatch.setattr(PCcli, "_load_catalog", boom)
    code, stdout, stderr = run_cli(["list"], capsys)
    assert code == 1
    assert stdout == ""
    assert stderr == "error: RuntimeError: boom\n"
    assert "Traceback" not in stderr

    def interrupt(files):
        raise KeyboardInterrupt()

    monkeypatch.setattr(PCcli, "_load_catalog", interrupt)
    with pytest.raises(KeyboardInterrupt):
        PCcli.main(["list"])


# ---------------------------------------------------------------------------
# 9. Spec token list whitespace handling
# ---------------------------------------------------------------------------


def test_spec_residues_list_tokens_are_stripped(workdir, capsys):
    out = workdir / "list_ws.pdb"
    manifest = workdir / "list_ws.json"
    spec_path = workdir / "list_ws_spec.json"
    spec_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": [" A ", " K "],
                "output": str(out),
                "manifest": str(manifest),
            }
        ),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec_path)], capsys)
    assert code == 0
    assert stderr == ""
    assert first_line(out) == "USER  Sequence : 1A-2K "
    assert residue_names(out) == ["ALA", "LYS"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["input"] == [" A ", " K "]
    assert [entry["input_key"] for entry in data["residues"]] == ["A", "K"]
    assert [entry["resolved_key"] for entry in data["residues"]] == ["A", "K"]

    out2 = workdir / "string_ws.pdb"
    manifest2 = workdir / "string_ws.json"
    spec_path2 = workdir / "string_ws_spec.json"
    spec_path2.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": " A, K ",
                "output": str(out2),
                "manifest": str(manifest2),
            }
        ),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_path2)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert first_line(out2) == "USER  Sequence : 1A-2K "
    assert residue_names(out2) == ["ALA", "LYS"]
    data2 = json.loads(manifest2.read_text(encoding="utf-8"))
    assert data2["input"] == " A, K "
    assert [entry["input_key"] for entry in data2["residues"]] == ["A", "K"]

    out3 = workdir / "list_empty_token.pdb"
    spec_path3 = workdir / "list_empty_spec.json"
    spec_path3.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": ["A", "   "],
                "output": str(out3),
            }
        ),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec_path3)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token at position 2",
        "must not be empty",
    )
    assert not out3.exists()


# ---------------------------------------------------------------------------
# 10. Residue-file duplicate identity handling end-to-end
# ---------------------------------------------------------------------------


def test_residue_file_duplicate_identity_cli_end_to_end(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    dotted = "{}/./custom.json".format(str(workdir))
    link = workdir / "custom_link.json"
    link.symlink_to(custom.resolve())

    out = workdir / "dedupe.pdb"
    manifest = workdir / "dedupe.json"
    spec = workdir / "dedupe_spec.json"
    spec.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "residues": ["A", "custom:MYRES"],
                "residue_files": [str(custom)],
                "output": str(out),
                "manifest": str(manifest),
            }
        ),
        encoding="utf-8",
    )
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "--residue-file",
            dotted,
            "--residue-file",
            str(link),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["ALA", "MYR"]
    catalog_info = json.loads(manifest.read_text(encoding="utf-8"))["catalog"]
    assert catalog_info["custom_count"] == 1
    assert catalog_info["custom_keys"] == ["custom:MYRES"]
    assert len(catalog_info["custom_files"]) == 1

    out2 = workdir / "dedupe_cli.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES",
            "--residue-file",
            str(custom),
            "--residue-file",
            dotted,
            "--residue-file",
            str(link),
            "-o",
            str(out2),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out2) == ["ALA", "MYR"]

    code, stdout, stderr = run_cli(
        [
            "list",
            "--residue-file",
            str(custom),
            "--residue-file",
            dotted,
            "--residue-file",
            str(link),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Custom (1): custom:MYRES" in stdout

    code, stdout, stderr = run_cli(
        [
            "show",
            "custom:MYRES",
            "--residue-file",
            str(custom),
            "--residue-file",
            dotted,
            "--residue-file",
            str(link),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Key        : custom:MYRES" in stdout
