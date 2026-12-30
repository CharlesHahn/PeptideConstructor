"""Tests for Wave 2 CLI features: insertion, model selection, header rewrite,
CCD listing/rotamers, sequence-aware validation, multi-model/multi-chain
validation, layout/offset specs and mmCIF header metadata.
"""

import csv
import io
import json
import tempfile
import warnings
from pathlib import Path

import pytest

from PeptideConstructor import PCcli, ResidueCatalog
from PeptideConstructor import io as pc_io
from PeptideConstructor.validation import ValidationIssue, ValidationReport

TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"
FIXTURE_ARGS = ["--ccd-cache", str(FIXTURES), "--ccd-offline"]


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
    assert code == 1
    assert out == ""
    assert err.startswith("error: ")
    assert "Traceback" not in err
    for text in substrings:
        assert text in err, (text, err)


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def write_custom_dlk(path):
    payload = {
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
                        "length": 1.469,
                        "angle": 106.761,
                        "dihedral": 179.96,
                    }
                ],
            }
        },
    }
    return write_json(path, payload)


def write_custom_long(path):
    long_id = "LONG_CUSTOM_RESIDUE_NAME_EXTRA_LONG_ID"
    payload = {
        "schema_version": 1,
        "residues": {
            long_id: {
                "pdb_name": "LNG",
                "parent": "K",
                "chirality": "L",
                "atoms": [],
            }
        },
    }
    return write_json(path, payload)


def build_ok(workdir, capsys, name, sequence, *extra):
    out = workdir / name
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)] + list(extra), capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    return out


def parse_structure(path):
    return pc_io.parse_structure(str(path))


def chain_residues(path, chain_id="A", model_index=0):
    structure = parse_structure(path)
    model = list(structure.get_models())[model_index]
    return list(model[chain_id])


def residue_names(path, chain_id="A", model_index=0):
    return [
        residue.get_resname().strip()
        for residue in chain_residues(path, chain_id, model_index)
    ]


def header_lines(path):
    return [line.rstrip("\r\n") for line in pc_io.read_pdb_header_lines(str(path))]


def body_only_pdb(path, out_path):
    structure = parse_structure(path)
    Path(out_path).write_text(
        pc_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    return out_path


def make_unknown_internal_pdb(workdir, capsys):
    base = build_ok(workdir, capsys, "aka.pdb", "AKA", "--no-validate")
    text = base.read_text(encoding="utf-8").replace("LYS", "UNK")
    unknown = workdir / "unknown_internal.pdb"
    unknown.write_text(text, encoding="utf-8")
    return unknown


def write_multi_spec(workdir, name, payload):
    spec = workdir / (name + ".json")
    out = workdir / (name + ".pdb")
    manifest = workdir / (name + ".manifest.json")
    document = {
        "schema_version": 1,
        "output": str(out),
        "manifest": str(manifest),
    }
    document.update(payload)
    write_json(spec, document)
    return spec, out, manifest


# ---------------------------------------------------------------------------
# Append completion: insertion, model selection, header rewrite and validation
# ---------------------------------------------------------------------------


def test_insert_after_standard_validation_and_no_generated_header(
    workdir, capsys
):
    built = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    input_pdb = body_only_pdb(built, workdir / "body.pdb")
    out = workdir / "inserted.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Inserted 1 residue(s) after residue 1 of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    residues = chain_residues(out)
    assert [residue.get_resname().strip() for residue in residues] == [
        "ALA",
        "GLY",
        "LYS",
    ]
    assert [residue.id[1] for residue in residues] == [1, 1, 2]
    assert [residue.id[2] for residue in residues] == [" ", "A", " "]
    assert out.read_text(encoding="utf-8").startswith("ATOM")
    assert header_lines(out) == []


def test_insert_after_library_custom_ccd_rotamers_and_ss(workdir, capsys):
    input_pdb = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    custom = write_custom_dlk(workdir / "custom.json")
    rotamers = write_json(
        workdir / "rot.json",
        {
            "0": [60.0],
            "1": [70.0, -170.0, 60.0, -60.0],
            "2": [180.0, 180.0, 180.0],
        },
    )
    out = workdir / "inserted.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "S:phosphorylation,custom:MYLYS,ccd:SEP",
            "--insert-after",
            "1",
            "--rotamers",
            str(rotamers),
            "--ss",
            "a,b,l",
            "--residue-file",
            str(custom),
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert stdout.strip() == (
        "Inserted 3 residue(s) after residue 1 of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    assert residue_names(out) == ["ALA", "Q3W", "DLK", "SEP", "LYS"]
    assert [residue.id[1] for residue in chain_residues(out)] == [
        1,
        1,
        1,
        1,
        2,
    ]


def test_insert_after_in_place_and_failures_are_atomic(workdir, capsys):
    pdb = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(pdb),
            "-o",
            str(pdb),
            "-s",
            "G",
            "--insert-after",
            "1",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Inserted 1 residue(s) after residue 1 of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s), in place)"
    ).format(pdb)
    assert residue_names(pdb) == ["ALA", "GLY", "LYS"]
    assert [path.name for path in workdir.iterdir()] == ["base.pdb"]

    original = pdb.read_text(encoding="utf-8")
    out = workdir / "never.pdb"
    error_cases = [
        (
            ["--insert-after", "2"],
            ["C-terminal residue", "strictly internal"],
        ),
        (
            ["--insert-after", "9"],
            ["not found", "available residue numbers"],
        ),
        (
            ["--insert-after", "1", "--terminus", "N"],
            [
                "--insert-after cannot be combined with --terminus; "
                "insertion is strictly internal between residues (omit "
                "--terminus or use --terminus N without --insert-after to "
                "prepend)"
            ],
        ),
    ]
    for extra, expected in error_cases:
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(pdb),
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
        assert pdb.read_text(encoding="utf-8") == original

    # Terminal cap anchors are rejected before any mutation.
    capped = build_ok(
        workdir, capsys, "capped.pdb", "AK", "--cap", "2", "--no-validate"
    )
    capped_original = capped.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(capped),
            "-o",
            str(capped),
            "-s",
            "G",
            "--insert-after",
            "1",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "cannot insert after terminal cap ACE"
    )
    assert capped.read_text(encoding="utf-8") == capped_original

    # Ambiguous residue numbers (insertion codes share the same number).
    structure = parse_structure(pdb)
    chain = structure[0]["A"]
    residues = list(chain)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        residues[2].id = (" ", 1, "A")
    ambiguous = workdir / "ambiguous.pdb"
    ambiguous.write_text(pc_io.structure_to_text(structure, "pdb"), encoding="utf-8")
    ambiguous_original = ambiguous.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(ambiguous),
            "-o",
            str(ambiguous),
            "-s",
            "K",
            "--insert-after",
            "1",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "residue number 1 is ambiguous", "insertion code"
    )
    assert ambiguous.read_text(encoding="utf-8") == ambiguous_original

    # Hetero anchor residues are rejected cleanly.
    hetero_base = build_ok(
        workdir, capsys, "hetero_base.pdb", "AK", "--no-validate"
    )
    body = pc_io.structure_to_text(parse_structure(hetero_base), "pdb")
    hetero_lines = []
    for line in body.splitlines(keepends=True):
        if (
            line.startswith("ATOM")
            and len(line) > 26
            and line[22:26].strip() == "1"
            and line[26] == " "
        ):
            line = "HETATM" + line[6:17] + "LIG" + line[20:]
        hetero_lines.append(line)
    hetero = workdir / "hetero.pdb"
    hetero.write_text("".join(hetero_lines), encoding="utf-8")
    hetero_original = hetero.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(hetero),
            "-o",
            str(hetero),
            "-s",
            "G",
            "--insert-after",
            "1",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "cannot insert after hetero residue LIG"
    )
    assert hetero.read_text(encoding="utf-8") == hetero_original


def test_insert_after_validation_failure_in_place_is_atomic(
    workdir, capsys, monkeypatch
):
    pdb = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    original = pdb.read_text(encoding="utf-8")

    def fake_error(structure, **kwargs):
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

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(pdb),
            "-o",
            str(pdb),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--validate",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "[error] missing_atom" in stderr
    assert pdb.read_text(encoding="utf-8") == original
    assert [path.name for path in workdir.iterdir()] == ["base.pdb"]


def test_insert_after_mmcif_roundtrip_and_rewrite_header(workdir, capsys):
    cif = build_ok(workdir, capsys, "base.cif", "AK", "--no-validate")
    assert header_lines(cif)[0].startswith("USER  Sequence")
    out = workdir / "inserted.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(cif),
            "-o",
            str(out),
            "-s",
            "G",
            "--insert-after",
            "1",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["ALA", "GLY", "LYS"]
    assert out.read_text(encoding="utf-8").startswith("#PCHEADER USER  Sequence")
    # Default preserve copies the input header verbatim (not rewritten).
    assert header_lines(out)[0] == "USER  Sequence : 1A-2K "

    rewritten = workdir / "rewritten.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(cif),
            "-o",
            str(rewritten),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_lines(rewritten)
    assert lines[0] == "USER  Sequence : 1A-2G-3K "
    assert any(line.startswith("USER  generated at ") for line in lines)


def test_append_model_selection_preserves_other_models(workdir, capsys):
    multi = build_ok(
        workdir, capsys, "multi.pdb", "AK", "--models", "2", "--no-validate"
    )
    before = parse_structure(multi)
    model0_coords = [
        atom.coord.copy()
        for residue in before[0]["A"]
        for atom in residue.get_atoms()
    ]
    appended = workdir / "model_appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(appended),
            "-s",
            "K",
            "--model",
            "1",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(appended, model_index=0) == ["ALA", "LYS"]
    assert residue_names(appended, model_index=1) == ["ALA", "LYS", "LYS"]
    after = parse_structure(appended)
    model0_after = [
        atom.coord
        for residue in after[0]["A"]
        for atom in residue.get_atoms()
    ]
    for original, changed in zip(model0_coords, model0_after):
        assert list(original) == list(changed)

    inserted = workdir / "model_inserted.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(inserted),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--model",
            "1",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(inserted, model_index=0) == ["ALA", "LYS"]
    assert residue_names(inserted, model_index=1) == ["ALA", "GLY", "LYS"]

    out = workdir / "never.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(out),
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
    assert "model index must be an integer >= 0" in stderr
    assert "Traceback" not in stderr
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(out),
            "-s",
            "K",
            "--model",
            "5",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "Model 5 not found", "available models"
    )
    assert not out.exists()
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(out),
            "-s",
            "K",
            "--model",
            "abc",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert not out.exists()


def test_append_validation_uses_selected_model_and_inferred_sequence(
    workdir, capsys, monkeypatch
):
    multi = build_ok(
        workdir, capsys, "multi.pdb", "AK", "--models", "2", "--no-validate"
    )
    calls = []

    def fake_validate(structure, sequence=None, **kwargs):
        calls.append((sequence, kwargs))
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(out),
            "-s",
            "K",
            "--model",
            "1",
            "--chain",
            "A",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert len(calls) == 1
    sequence, kwargs = calls[0]
    assert sequence == ["A", "K", "K"]
    assert kwargs["model_id"] == 1
    assert kwargs["chain_id"] == "A"
    assert isinstance(kwargs["catalog"], ResidueCatalog)


def test_rewrite_header_preserves_non_user_and_replaces_generated(
    workdir, capsys
):
    built = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    body = pc_io.structure_to_text(parse_structure(built), "pdb")
    header_text = (
        "HEADER    TEST HEADER\n"
        "REMARK   1 synthetic remark\n"
        "USER  CustomHeader : preserved value\n"
        "USER  Sequence : 1A-2K \n"
        "USER  Residues : 1A-2K\n"
        "USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)\n"
        "USER  generated at 2020-01-01 00:00:00 \n"
    )
    input_pdb = workdir / "with_header.pdb"
    input_pdb.write_text(header_text + body, encoding="utf-8")
    out = workdir / "rewritten.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K", "--rewrite-header"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_lines(out)
    assert lines[:3] == [
        "HEADER    TEST HEADER",
        "REMARK   1 synthetic remark",
        "USER  CustomHeader : preserved value",
    ]
    assert "USER  Sequence : 1A-2K-3K " in lines
    assert any(line.startswith("USER  generated at ") for line in lines)
    assert not any("USER  Map : 2=old" in line for line in lines)
    assert all(len(line) <= 80 for line in lines)


def test_rewrite_header_caps_modified_ntexec_insertion_and_wrap(
    workdir, capsys
):
    # Cap offset and modified residue map positions.
    capped = build_ok(
        workdir, capsys, "capped.pdb", "AK", "--cap", "2", "--no-validate"
    )
    out = workdir / "capped_rewrite.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(capped),
            "-o",
            str(out),
            "-s",
            "ccd:SEP",
            "--rewrite-header",
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    lines = header_lines(out)
    assert lines[0] == "USER  Residues : 1ACE-2A-3K-4ccd:SEP"
    assert lines[1] == "USER  Map : 4=ccd:SEP(SEP,parent=A,method=ccd)"
    assert all(len(line) <= 80 for line in lines)

    # N-terminal prepend shifts the rewritten prefix/map numbering.
    plain = build_ok(workdir, capsys, "plain.pdb", "AK", "--no-validate")
    nout = workdir / "ntexec_rewrite.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(plain),
            "-o",
            str(nout),
            "-s",
            "ccd:SEP,A",
            "--terminus",
            "N",
            "--rewrite-header",
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    nlines = header_lines(nout)
    assert nlines[0] == "USER  Residues : 1ccd:SEP-2A-3A-4K"
    assert nlines[1] == "USER  Map : 1=ccd:SEP(SEP,parent=A,method=ccd)"

    # Insertion rewrite uses final chain order numbering.
    iout = workdir / "insert_rewrite.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(plain),
            "-o",
            str(iout),
            "-s",
            "G",
            "--insert-after",
            "1",
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0
    assert header_lines(iout)[0] == "USER  Sequence : 1A-2G-3K "

    # Long custom IDs wrap at <= 80 columns with the Map content intact.
    custom = write_custom_long(workdir / "long_custom.json")
    long_id = "LONG_CUSTOM_RESIDUE_NAME_EXTRA_LONG_ID"
    lout = workdir / "long_rewrite.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(plain),
            "-o",
            str(lout),
            "-s",
            "custom:" + long_id,
            "--residue-file",
            str(custom),
            "--rewrite-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    long_lines = header_lines(lout)
    assert all(len(line) <= 80 for line in long_lines)
    map_prefix = "USER  Map : "
    map_lines = [line for line in long_lines if line.startswith(map_prefix)]
    assert len(map_lines) >= 2
    map_content = "".join(line[len(map_prefix):] for line in map_lines)
    assert map_content == (
        "3=custom:{}(LNG,parent=K,method=custom)".format(long_id)
    )

    # Rewrite is mutually exclusive with header preservation flags.
    for flags in (
        ["--rewrite-header", "--preserve-header"],
        ["--rewrite-header", "--no-preserve-header"],
    ):
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(plain),
                "-o",
                str(workdir / "mutex.pdb"),
                "-s",
                "K",
            ]
            + flags,
            capsys,
        )
        assert code == 2
        assert stdout == ""


def test_rewrite_header_inference_failure_keeps_output_and_input_safe(
    workdir, capsys
):
    unknown = make_unknown_internal_pdb(workdir, capsys)
    original = unknown.read_text(encoding="utf-8")
    out = workdir / "never.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(unknown),
            "-o",
            str(unknown),
            "-s",
            "K",
            "--rewrite-header",
            "--in-place",
            "--no-validate",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "cannot rewrite header",
        "could not infer final sequence",
        "UNK",
    )
    assert unknown.read_text(encoding="utf-8") == original
    assert not out.exists()

    # Sequence-aware validation falls back to structure-only validation with
    # a clear stderr note when the final chain cannot be inferred.
    out = workdir / "fallback.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(unknown), "-o", str(out), "-s", "K", "--validate"],
        capsys,
    )
    assert code == 0
    assert "note: sequence identity check skipped" in stderr
    assert "could not infer final sequence" in stderr
    assert out.exists()
    assert residue_names(out) == ["ALA", "UNK", "ALA", "LYS"]


def test_append_validation_infers_ccd_sequence(workdir, capsys, monkeypatch):
    pdb = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    calls = []

    def fake_validate(structure, sequence=None, **kwargs):
        calls.append((sequence, kwargs))
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(pdb),
            "-o",
            str(out),
            "-s",
            "ccd:SEP",
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert calls
    sequence, kwargs = calls[0]
    assert sequence == ["A", "K", "ccd:SEP"]
    assert kwargs["model_id"] == 0
    assert kwargs["chain_id"] == "A"


# ---------------------------------------------------------------------------
# CCD depth CLI: list/show/errors and rotamers
# ---------------------------------------------------------------------------


def test_list_include_ccd_overview_json_csv_filters_and_source(
    workdir, capsys
):
    # Default output is unchanged even when CCD flags are supplied.
    code, stdout, stderr = run_cli(
        ["list", "--format", "json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
    assert len(json.loads(stdout)) == 390

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Modified residue library: 390 built-in products" in stdout
    assert "CCD (7 cached):" in stdout
    assert "ccd:SEP" in stdout
    assert len(stdout.splitlines()) < 20

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--format", "json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
    entries = json.loads(stdout)
    assert len(entries) == 397
    by_key = {entry["key"]: entry for entry in entries}
    sep = by_key["ccd:SEP"]
    assert sep["source"] == "ccd"
    assert sep["parent"] == "A"
    assert sep["method"] == "ccd"
    assert sep["pdb_name"] == "SEP"
    assert sep["component_name"] == "PHOSPHOSERINE"
    assert sep["rotamer_count"] == 3
    assert len(sep["rotamer_dihedrals"]) == 3

    code, stdout, stderr = run_cli(
        ["list", "--include-ccd", "--format", "csv"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    rows = list(csv.reader(stdout.splitlines()))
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
    assert len(rows) == 398
    assert all(len(row) == len(rows[0]) for row in rows)
    sep_row = next(row for row in rows if row[0] == "ccd:SEP")
    assert sep_row[1] == "SEP"
    assert sep_row[2] == "A"
    assert sep_row[3] == "L"
    assert sep_row[4] == "ccd"
    assert sep_row[7] == "ccd"
    assert sep_row[8] == "ccd"

    code, stdout, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--parent",
            "A",
            "--method",
            "ccd",
            "--search",
            "phosphoserine",
            "--format",
            "json",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    filtered = json.loads(stdout)
    assert [entry["key"] for entry in filtered] == ["ccd:SEP"]

    code, stdout, stderr = run_cli(
        ["list", "--source", "ccd", "--format", "json"] + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert len(json.loads(stdout)) == 7
    code, stdout, stderr = run_cli(
        ["list", "--ccd", "--format", "json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert len(json.loads(stdout)) == 397

    # Malformed cached CIFs are skipped unless explicitly requested.
    bad_cache = workdir / "bad_cache"
    bad_cache.mkdir()
    (bad_cache / "BAD.cif").write_text(
        "data_BAD\n_chem_comp.id BAD\n", encoding="utf-8"
    )
    code, stdout, stderr = run_cli(
        [
            "list",
            "--include-ccd",
            "--ccd-cache",
            str(bad_cache),
            "--ccd-offline",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    assert len(json.loads(stdout)) == 390
    code, stdout, stderr = run_cli(
        [
            "list",
            "--include-unsupported-ccd",
            "--ccd-cache",
            str(bad_cache),
            "--ccd-offline",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    bad_entries = [
        entry for entry in json.loads(stdout) if entry["key"] == "ccd:BAD"
    ]
    assert len(bad_entries) == 1
    assert bad_entries[0]["supported"] is False
    assert bad_entries[0]["error"]


def test_show_and_parse_ccd_key_error_classification(workdir, capsys):
    for key in ("ccd:AB", "ccd:SEP-"):
        code, stdout, stderr = run_cli(
            ["show", key] + FIXTURE_ARGS, capsys
        )
        assert_clean_error(
            code,
            stdout,
            stderr,
            "invalid CCD residue key",
            "expected exactly 3 ASCII",
        )
        assert "did you mean" not in stderr

    code, stdout, stderr = run_cli(
        ["build", "-s", "A,ccd:SEP-", "-o", str(workdir / "never.pdb")]
        + FIXTURE_ARGS,
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'ccd:SEP-' at position 2",
        "invalid CCD residue key",
        "expected exactly 3 ASCII",
    )
    assert "did you mean" not in stderr
    assert not (workdir / "never.pdb").exists()

    # Valid unknown CCD IDs report the cache/offline detail and may suggest
    # cached CCD components.
    code, stdout, stderr = run_cli(
        ["show", "ccd:SEA"] + FIXTURE_ARGS, capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "CCD component 'SEA'",
        "offline mode forbids network access",
        "CLI: omit --ccd-offline",
        "did you mean 'ccd:",
    )

    # Collisions keep their rejection detail without unrelated suggestions.
    code, stdout, stderr = run_cli(
        ["show", "ccd:ALA"] + FIXTURE_ARGS, capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "CCD residue key 'ccd:ALA' rejected",
        "collides with standard residue",
    )
    assert "did you mean" not in stderr


def test_rotamers_with_ccd_build_append_insert_and_spec(workdir, capsys):
    sep_angles = [180.0, 180.0, 180.0]
    rot_sep = write_json(workdir / "sep.json", {"1": sep_angles})
    out = workdir / "sep.pdb"
    manifest = workdir / "sep.manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,ccd:SEP,K",
            "-o",
            str(out),
            "--rotamers",
            str(rot_sep),
            "--manifest",
            str(manifest),
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["ALA", "SEP", "LYS"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["rotamers"] == {"1": sep_angles}
    assert data["validation"]["ok"] is True

    mly_angles = [60.0, -60.0, 180.0, -60.0, 60.0]
    rot_mly = write_json(workdir / "mly.json", {"0": mly_angles})
    mly_out = workdir / "mly.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "ccd:MLY",
            "-o",
            str(mly_out),
            "--rotamers",
            str(rot_mly),
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert residue_names(mly_out) == ["MLY"]

    # Wrong angle counts and residues without rotamers.
    error_cases = [
        ("ccd:SEP", {"0": [60.0]}, "expected 3 rotamer angle(s), got 1"),
        ("ccd:SEP", {"0": [1.0, 2.0, 3.0, 4.0]}, "expected 3 rotamer angle(s), got 4"),
        ("ccd:HYP", {"0": [60.0]}, "does not support rotamers"),
        ("ccd:DAL", {"0": [60.0]}, "does not support rotamers"),
        ("ccd:MLY", {"0": [60.0]}, "expected 5 rotamer angle(s), got 1"),
    ]
    for sequence, payload, expected in error_cases:
        rot_file = write_json(workdir / "bad_rot.json", payload)
        bad_out = workdir / "bad_rot.pdb"
        code, stdout, stderr = run_cli(
            [
                "build",
                "-s",
                sequence,
                "-o",
                str(bad_out),
                "--rotamers",
                str(rot_file),
            ]
            + FIXTURE_ARGS,
            capsys,
        )
        assert_clean_error(code, stdout, stderr, "rotamers", expected)
        assert not bad_out.exists()

    # Append and insertion with CCD rotamers.
    base = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    append_rot = write_json(workdir / "append_sep.json", {"0": sep_angles})
    append_out = workdir / "append_sep.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(append_out),
            "-s",
            "ccd:SEP",
            "--rotamers",
            str(append_rot),
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(append_out) == ["ALA", "LYS", "SEP"]

    insert_out = workdir / "insert_sep.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(insert_out),
            "-s",
            "ccd:SEP",
            "--insert-after",
            "1",
            "--rotamers",
            str(append_rot),
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(insert_out) == ["ALA", "SEP", "LYS"]

    # Spec chain-level CCD rotamers.
    spec, spec_out, spec_manifest = write_multi_spec(
        workdir,
        "chain_rot",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {
                    "chain_id": "B",
                    "residues": ["G", "ccd:SEP"],
                    "rotamers": {"1": sep_angles},
                },
            ],
            "ccd_cache": str(FIXTURES),
            "ccd_offline": True,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    data = json.loads(spec_manifest.read_text(encoding="utf-8"))
    assert data["chains"][1]["rotamers"] == {"1": sep_angles}
    assert data["validation"]["ok"] is True

    bad_spec, _, _ = write_multi_spec(
        workdir,
        "chain_rot_bad",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {
                    "chain_id": "B",
                    "residues": ["G", "ccd:SEP"],
                    "rotamers": {"1": [60.0]},
                },
            ],
            "ccd_cache": str(FIXTURES),
            "ccd_offline": True,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(bad_spec)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "chains[1] (chain_id='B')",
        "expected 3 rotamer angle(s), got 1",
    )


# ---------------------------------------------------------------------------
# Build validation across models/chains, layout/offset and mmCIF headers
# ---------------------------------------------------------------------------


def test_build_interchain_clashes_are_reported_for_each_model(workdir, capsys):
    # Single-residue chains at spacing=0 overlap and produce inter-chain
    # clash warnings in every model.
    spec, out, manifest = write_multi_spec(
        workdir,
        "overlap",
        {
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 0.0,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert "Validation: 0 error(s)," in stderr
    assert "[warning] clash @ interchain:" in stderr
    assert "chain A" in stderr and "chain B" in stderr
    assert out.exists() and manifest.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    validation = data["validation"]
    assert validation["ok"] is True
    assert validation["warnings"] > 0
    assert validation["interchain_clashes"]
    assert any(issue["code"] == "clash" for issue in validation["issues"])

    spec2, out2, manifest2 = write_multi_spec(
        workdir,
        "overlap_models",
        {
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 0.0,
            "models": 2,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec2)], capsys)
    assert code == 0
    assert "across 2 chain(s) and 2 model(s)" in stderr
    assert "[warning] clash @ model 0 interchain:" in stderr
    assert "[warning] clash @ model 1 interchain:" in stderr
    data2 = json.loads(manifest2.read_text(encoding="utf-8"))
    validation2 = data2["validation"]
    assert validation2["warnings"] == validation["warnings"] * 2
    assert len(validation2["models"]) == 2
    assert [entry["model_id"] for entry in validation2["models"]] == [0, 1]
    assert all(entry["warnings"] > 0 for entry in validation2["models"])
    assert {issue["model_id"] for issue in validation2["interchain_clashes"]} == {
        0,
        1,
    }
    assert [model.id for model in parse_structure(out2).get_models()] == [0, 1]


def test_build_validates_all_models_and_errors_block_output(
    workdir, capsys, monkeypatch
):
    spec, out, manifest = write_multi_spec(
        workdir,
        "two_chains_models",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "models": 2,
            "spacing": 10.0,
        },
    )
    calls = []
    warning_calls = []

    def warning_validate(structure, sequence=None, **kwargs):
        calls.append((kwargs["chain_id"], kwargs["model_id"]))
        if kwargs["chain_id"] == "A" and kwargs["model_id"] == 1:
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="warning",
                        code="bond_length",
                        residue_id=2,
                        message="bad sidechain bond",
                        value=1.4,
                        expected=1.5,
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", warning_validate)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert "across 2 chain(s) and 2 model(s)" in stderr
    assert "[warning] bond_length @ chain A model 1 residue 2" in stderr
    assert calls == [
        ("A", 0),
        ("A", 1),
        ("B", 0),
        ("B", 1),
    ]
    assert out.exists() and manifest.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    validation = data["validation"]
    assert validation["ok"] is True
    assert validation["errors"] == 0
    assert validation["warnings"] == 1
    issue = validation["issues"][0]
    assert issue["chain_id"] == "A"
    assert issue["model_id"] == 1
    assert validation["chains"][0]["warnings"] == 1
    assert validation["chains"][0]["models"][1]["warnings"] == 1
    assert validation["models"][1]["warnings"] == 1
    assert validation["models"][1]["issues"][0]["chain_id"] == "A"

    # An error in a later model blocks both output and manifest.
    error_out = workdir / "error_out.pdb"
    error_manifest = workdir / "error_manifest.json"
    error_spec = write_json(
        workdir / "error_spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "models": 2,
            "spacing": 10.0,
            "output": str(error_out),
            "manifest": str(error_manifest),
        },
    )

    def error_validate(structure, sequence=None, **kwargs):
        if kwargs["chain_id"] == "B" and kwargs["model_id"] == 1:
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="error",
                        code="missing_atom",
                        residue_id=1,
                        message="missing N in model 1",
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", error_validate)
    code, stdout, stderr = run_cli(["build", "--spec", str(error_spec)], capsys)
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)" in stderr
    assert "chain B model 1 residue 1" in stderr
    assert not error_out.exists()
    assert not error_manifest.exists()


def test_build_layout_and_offset_spec_and_cli(workdir, capsys):
    spec, out, manifest = write_multi_spec(
        workdir,
        "layout_origin",
        {
            "layout": "origin",
            "chains": [
                {"chain_id": "A", "residues": "A", "offset": [1.0, 2.0, 3.0]},
                {"chain_id": "B", "residues": "A", "offset": [9.0, 2.0, 3.0]},
            ],
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0, stderr
    assert stderr == ""
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["layout"] == "origin"
    assert data["chains"][0]["offset"] == [1.0, 2.0, 3.0]
    assert data["chains"][1]["offset"] == [9.0, 2.0, 3.0]
    structure = parse_structure(out)
    coords_a = [
        atom.coord for residue in structure[0]["A"] for atom in residue.get_atoms()
    ]
    coords_b = [
        atom.coord for residue in structure[0]["B"] for atom in residue.get_atoms()
    ]
    assert len(coords_a) == len(coords_b)
    for coord_a, coord_b in zip(coords_a, coords_b):
        delta = coord_b - coord_a
        assert delta[0] == pytest.approx(8.0, abs=1e-6)
        assert delta[1] == pytest.approx(0.0, abs=1e-6)
        assert delta[2] == pytest.approx(0.0, abs=1e-6)

    # Default layout remains x and is recorded in the manifest.
    plain_spec, plain_out, plain_manifest = write_multi_spec(
        workdir,
        "layout_default",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(plain_spec)], capsys)
    assert code == 0
    plain_data = json.loads(plain_manifest.read_text(encoding="utf-8"))
    assert plain_data["layout"] == "x"
    assert plain_data["chains"][0]["offset"] is None
    plain_structure = parse_structure(plain_out)
    xs_a = [
        float(atom.coord[0])
        for residue in plain_structure[0]["A"]
        for atom in residue.get_atoms()
    ]
    xs_b = [
        float(atom.coord[0])
        for residue in plain_structure[0]["B"]
        for atom in residue.get_atoms()
    ]
    assert min(xs_b) == pytest.approx(max(xs_a) + 10.0, abs=0.01)

    # CLI --layout overrides the spec layout.
    override_spec, override_out, override_manifest = write_multi_spec(
        workdir,
        "layout_override",
        {
            "layout": "origin",
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(override_spec), "--layout", "x", "--spacing", "7.0"],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    override_data = json.loads(override_manifest.read_text(encoding="utf-8"))
    assert override_data["layout"] == "x"
    override_structure = parse_structure(override_out)
    xs_a = [
        float(atom.coord[0])
        for residue in override_structure[0]["A"]
        for atom in residue.get_atoms()
    ]
    xs_b = [
        float(atom.coord[0])
        for residue in override_structure[0]["B"]
        for atom in residue.get_atoms()
    ]
    assert min(xs_b) == pytest.approx(max(xs_a) + 7.0, abs=0.01)


@pytest.mark.parametrize(
    "extra, expected",
    [
        ({"layout": "diagonal"}, "'layout' must be 'x' or 'origin'"),
        ({"layout": 5}, "'layout' must be 'x' or 'origin'"),
        (
            {
                "chains": [
                    {
                        "chain_id": "A",
                        "residues": "A",
                        "offset": [1.0, 2.0],
                    }
                ]
            },
            "must contain exactly 3 finite real numbers",
        ),
        (
            {
                "chains": [
                    {
                        "chain_id": "A",
                        "residues": "A",
                        "offset": [1.0, True, 2.0],
                    }
                ]
            },
            "must be a finite real number",
        ),
        (
            {
                "chains": [
                    {
                        "chain_id": "A",
                        "residues": "A",
                        "offset": "123",
                    }
                ]
            },
            "must be a list of 3 finite real numbers",
        ),
    ],
)
def test_build_layout_and_offset_spec_errors(
    workdir, capsys, extra, expected
):
    payload = {
        "residues": "A",
        "output": str(workdir / "never.pdb"),
    }
    if "chains" in extra:
        payload.pop("residues")
    payload.update(extra)
    spec = write_json(workdir / "bad_layout.json", dict(
        {"schema_version": 1}, **payload
    ))
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(code, stdout, stderr, "spec file", expected)
    assert not (workdir / "never.pdb").exists()


def test_build_layout_usage_error_exit_2(workdir, capsys):
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "-o",
            str(workdir / "never.pdb"),
            "--layout",
            "diagonal",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert not (workdir / "never.pdb").exists()


def test_build_mmcif_header_metadata_and_append_preserve_rewrite(
    workdir, capsys
):
    out = workdir / "built.cif"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,ccd:SEP,K", "-o", str(out)] + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    text = out.read_text(encoding="utf-8")
    assert text.startswith("#PCHEADER USER  Residues : ")
    lines = header_lines(out)
    assert lines[0] == "USER  Residues : 1A-2ccd:SEP-3K"
    assert lines[1] == "USER  Map : 2=ccd:SEP(SEP,parent=A,method=ccd)"
    assert parse_structure(out) is not None

    preserved = workdir / "preserved.cif"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(out), "-o", str(preserved), "-s", "K"]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert header_lines(preserved)[0] == "USER  Residues : 1A-2ccd:SEP-3K"

    rewritten = workdir / "rewritten.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(out),
            "-o",
            str(rewritten),
            "-s",
            "K",
            "--rewrite-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    rewritten_lines = header_lines(rewritten)
    assert rewritten_lines[0] == "USER  Residues : 1A-2ccd:SEP-3K-4K"
    assert (
        "USER  Map : 2=ccd:SEP(SEP,parent=A,method=ccd)"
        in rewritten_lines
    )

    stripped = workdir / "stripped.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(out),
            "-o",
            str(stripped),
            "-s",
            "K",
            "--no-preserve-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stripped.read_text(encoding="utf-8").startswith("data_")
    assert header_lines(stripped) == []


# ---------------------------------------------------------------------------
# Validate command: multi-model / multi-chain modes and sidechain warnings
# ---------------------------------------------------------------------------


def test_validate_all_models_and_all_chains_clean_and_conflicts(
    workdir, capsys
):
    spec, out, _ = write_multi_spec(
        workdir,
        "clean_models",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "models": 2,
            "spacing": 10.0,
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-models", "--chain", "A", "--json"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 0
    assert payload["chain_id"] == "A"
    assert [entry["model_id"] for entry in payload["models"]] == [0, 1]
    assert all(entry["ok"] is True for entry in payload["models"])
    assert payload["summary"] == (
        "Validation OK: 0 errors, 0 warnings across 2 model(s) for "
        "chain 'A'."
    )

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-models"], capsys
    )
    assert code == 0
    assert stderr == (
        "note: structure has 2 chains (A, B); validating chain 'A' across "
        "all models only (use --all-chains to validate all chains, or "
        "--chain ID)\n"
    )
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings across 2 model(s) for "
        "chain 'A'.\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-chains", "--model", "1", "--json"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["warnings"] == 0
    assert [entry["chain_id"] for entry in payload["chains"]] == ["A", "B"]
    assert payload["interchain_clashes"] == []
    assert payload["model_id"] == 1

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-chains", "--model", "1"], capsys
    )
    assert code == 0
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings across 2 chain(s) in "
        "model 1.\n"
    )

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "--all-models",
            "--all-chains",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert len(payload["models"]) == 2
    assert [entry["model_id"] for entry in payload["models"]] == [0, 1]
    assert [entry["chain_id"] for entry in payload["chains"]] == ["A", "B"]
    assert all(len(entry["models"]) == 2 for entry in payload["chains"])
    assert payload["interchain_clashes"] == []

    # Clear option conflicts.
    error_cases = [
        (
            ["validate", str(out), "--all-chains", "-s", "AK"],
            ["-s/--sequence cannot be combined with --all-chains"],
        ),
        (
            ["validate", str(out), "--all-chains", "--chain", "A"],
            ["--chain cannot be combined with --all-chains"],
        ),
        (
            ["validate", str(out), "--all-models", "--model", "0"],
            ["--model cannot be combined with --all-models"],
        ),
    ]
    for argv, expected in error_cases:
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, *expected)


def test_validate_all_chains_reports_interchain_clashes_and_warning_exit(
    workdir, capsys
):
    spec, out, _ = write_multi_spec(
        workdir,
        "overlap_validate",
        {
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 0.0,
            "models": 2,
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-chains", "--json"], capsys
    )
    assert code == 0
    assert stderr == (
        "note: structure has 2 models; validating model 0 only (use "
        "--all-models to validate every model)\n"
    )
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] > 0
    assert payload["interchain_clashes"]
    assert all(
        issue["code"] == "clash" for issue in payload["interchain_clashes"]
    )
    assert all(issue["model_id"] == 0 for issue in payload["interchain_clashes"])
    assert all(issue["chain_id"] is None for issue in payload["interchain_clashes"])
    assert any(issue["code"] == "clash" for issue in payload["issues"])
    assert "across 2 chain(s) in model 0" in payload["summary"]

    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-chains", "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert "Validation: 0 error(s), " in stdout
    assert "[warning] clash @ interchain model 0" in stdout

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "--all-models",
            "--all-chains",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["warnings"] > 0
    assert len(payload["models"]) == 2
    assert [entry["model_id"] for entry in payload["models"]] == [0, 1]
    assert all(len(entry["chains"]) == 2 for entry in payload["models"])
    assert [entry["chain_id"] for entry in payload["chains"]] == ["A", "B"]
    assert all(len(entry["models"]) == 2 for entry in payload["chains"])
    assert {issue["model_id"] for issue in payload["interchain_clashes"]} == {
        0,
        1,
    }
    assert "across 2 chain(s) and 2 model(s)" in payload["summary"]


def test_validate_all_modes_use_validation_seam(
    workdir, capsys, monkeypatch
):
    spec, out, _ = write_multi_spec(
        workdir,
        "seam_models",
        {
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "models": 2,
            "spacing": 10.0,
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0

    calls = []

    def warning_validate(structure, sequence=None, **kwargs):
        calls.append(
            (kwargs["chain_id"], kwargs["model_id"], sequence)
        )
        if kwargs["chain_id"] == "A" and kwargs["model_id"] == 1:
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="warning",
                        code="clash",
                        residue_id=2,
                        message="minor clash",
                        value=1.5,
                        expected=1.8,
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", warning_validate)
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "--all-models",
            "--all-chains",
            "--json",
        ],
        capsys,
    )
    assert code == 0
    assert calls == [
        ("A", 0, None),
        ("B", 0, None),
        ("A", 1, None),
        ("B", 1, None),
    ]
    payload = json.loads(stdout)
    assert payload["warnings"] == 1
    assert payload["errors"] == 0
    assert payload["ok"] is True
    issue = payload["issues"][0]
    assert issue["chain_id"] == "A"
    assert issue["model_id"] == 1
    assert issue["value"] == 1.5
    assert issue["expected"] == 1.8
    assert payload["models"][1]["issues"][0]["chain_id"] == "A"
    assert payload["chains"][0]["models"][1]["warnings"] == 1

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "--all-models",
            "--all-chains",
            "--fail-on-warnings",
        ],
        capsys,
    )
    assert code == 1
    assert "Validation: 0 error(s), 1 warning(s)" in stdout
    assert "chain A model 1 residue 2" in stdout

    # Error semantics: errors always exit 1 in the JSON mode as well.
    def error_validate(structure, sequence=None, **kwargs):
        if kwargs["chain_id"] == "B" and kwargs["model_id"] == 1:
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="error",
                        code="missing_atom",
                        residue_id=1,
                        message="bad model 1",
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", error_validate)
    code, stdout, stderr = run_cli(
        ["validate", str(out), "--all-models", "--all-chains", "--json"],
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] == 1
    assert payload["models"][1]["ok"] is False
    assert payload["chains"][1]["errors"] == 1


def test_standard_sidechain_warnings_flow_through_validate_cli(
    workdir, capsys
):
    pdb = build_ok(workdir, capsys, "base.pdb", "AK", "--no-validate")
    structure = parse_structure(pdb)
    residue = list(structure[0]["A"])[0]
    coord = residue["CB"].coord.copy()
    coord[0] += 0.4
    residue["CB"].set_coord(coord)
    perturbed = workdir / "perturbed.pdb"
    perturbed.write_text(
        pc_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(perturbed), "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] >= 1
    codes = {issue["code"] for issue in payload["issues"]}
    assert "bond_length" in codes
    assert "bond_angle" in codes
    assert all(
        issue["residue_id"] == 1
        for issue in payload["issues"]
        if issue["code"] in ("bond_length", "bond_angle")
    )

    code, stdout, stderr = run_cli(
        ["validate", str(perturbed), "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert "[warning] bond_length" in stdout
