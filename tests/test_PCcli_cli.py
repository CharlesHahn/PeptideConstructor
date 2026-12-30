import csv
import json
import re
import tempfile
from pathlib import Path

import pytest

import PeptideConstructor
from Bio.PDB import PDBIO, PDBParser
from PeptideConstructor import PCcli, ResidueCatalog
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


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def write_custom_file(path, residues=None, top_key="residues"):
    if residues is None:
        residues = {
            "MYRES": {
                "pdb_name": "MYR",
                "parent": "K",
                "chirality": "L",
                "atoms": CUSTOM_ATOMS,
                "provenance": {"mode": "user", "notes": "test custom residue"},
            }
        }
    payload = {"schema_version": 1, top_key: residues}
    return write_json(path, payload)


def custom_entry(pdb_name, parent="K", chirality="L", atoms=None, **extra):
    entry = {
        "pdb_name": pdb_name,
        "parent": parent,
        "chirality": chirality,
        "atoms": [] if atoms is None else atoms,
    }
    entry.update(extra)
    return entry


def build_pdb(path, sequence, cap=0, ss="l", catalog=None):
    structure, _ = seq2pep(sequence, cap, ss, catalog=catalog)
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(path))
    return path


def read_structure(path):
    return PDBParser(QUIET=True).get_structure("test", str(path))


def chain_residues(path, chain_id="A"):
    return list(read_structure(path)[0][chain_id].child_list)


def residue_names(path, chain_id="A"):
    return [residue.get_resname().strip() for residue in chain_residues(path, chain_id)]


def has_oxt(residue):
    return "OXT" in {atom.get_id() for atom in residue}


def header_user_lines(path):
    lines = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("USER"):
            break
        lines.append(line)
    return lines


def joined_user_content(lines, prefix):
    matching = [line for line in lines if line.startswith(prefix)]
    assert matching, "no header line with prefix {!r}".format(prefix)
    return "".join(line[len(prefix):] for line in matching)


def phosphorylation_tokens(count):
    return ", ".join(["S:phosphorylation"] * count)


# ---------------------------------------------------------------------------
# Legacy/default invocation
# ---------------------------------------------------------------------------


def test_legacy_cli_preserves_header_output_and_message(workdir, capsys):
    out = workdir / "legacy.pdb"
    code, stdout, stderr = run_cli(
        ["-s", "AaDdKSQym", "-o", str(out), "-ss", "a", "-cap", "1"], capsys
    )
    assert code == 0
    labels = "1ACE-2A-3a-4D-5d-6K-7S-8Q-9y-10m-11NME"
    assert stdout == (
        "==> Peptide {} has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(
        labels, out
    )
    assert stderr.startswith("\n=== Warning : ")
    assert "D-rich peptides" in stderr
    assert "'la' or 'lb'" in stderr
    assert "May you good day" not in stdout

    text = out.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    assert lines[0] == "USER  Sequence : {} \n".format(labels)
    assert re.match(
        r"^USER  generated at \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} \n$", lines[1]
    )
    assert "USER  Residues" not in text
    assert "USER  Map" not in text
    assert "ATOM" in text
    assert text.endswith("END   \n")
    assert residue_names(out) == [
        "ACE",
        "ALA",
        "ALA",
        "ASP",
        "ASP",
        "LYS",
        "SER",
        "GLN",
        "TYR",
        "MET",
        "NME",
    ]
    assert [p.name for p in workdir.iterdir()] == ["legacy.pdb"]


def test_legacy_sep_sequence_is_three_standard_residues(workdir, capsys):
    out = workdir / "sep.pdb"
    code, stdout, stderr = run_cli(["-s", "SEP", "-o", str(out)], capsys)
    assert code == 0
    assert stderr == ""
    first_line = out.read_text(encoding="utf-8").splitlines()[0]
    assert first_line == "USER  Sequence : 1S-2E-3P "
    assert residue_names(out) == ["SER", "GLU", "PRO"]
    assert stdout == (
        "==> Peptide 1S-2E-3P has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)


@pytest.mark.parametrize(
    "cap, labels, names, expects_oxt",
    [
        (0, "1A", ["ALA"], True),
        (1, "1ACE-2A-3NME", ["ACE", "ALA", "NME"], False),
        (2, "1ACE-2A", ["ACE", "ALA"], True),
        (3, "1A-2NME", ["ALA", "NME"], False),
    ],
)
def test_legacy_capping_modes(workdir, capsys, cap, labels, names, expects_oxt):
    out = workdir / "cap{}.pdb".format(cap)
    code, stdout, stderr = run_cli(
        ["-s", "A", "-o", str(out), "-cap", str(cap)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert out.read_text(encoding="utf-8").splitlines()[0] == (
        "USER  Sequence : {} ".format(labels)
    )
    assert residue_names(out) == names
    assert has_oxt(chain_residues(out)[-1]) is expects_oxt
    assert stdout == (
        "==> Peptide {} has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(labels, out)


def test_legacy_default_cap_and_ss(workdir, capsys):
    out = workdir / "default.pdb"
    code, stdout, stderr = run_cli(["-s", "A", "-o", str(out)], capsys)
    assert code == 0
    assert stderr == ""
    assert out.read_text(encoding="utf-8").splitlines()[0] == "USER  Sequence : 1A "
    assert residue_names(out) == ["ALA"]
    assert has_oxt(chain_residues(out)[0])


def test_legacy_errors_are_clean(workdir, capsys):
    out = workdir / "out.pdb"
    cases = [
        (["-s", "X", "-o", str(out)], "Unknown residue key 'X'"),
        (["-s", "AK", "-o", str(out), "-ss", "alpha"], "invalid secondary structure"),
        (["-s", "", "-o", str(out)], "sequence must not be empty"),
        (["-o", str(out)], "no sequence specified"),
        (["-s", "AK"], "no output path specified"),
    ]
    for argv, expected in cases:
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(code, stdout, stderr, expected)
        assert not out.exists()

    code, stdout, stderr = run_cli(["-s", "AK", "-o", str(out), "-cap", "5"], capsys)
    assert code == 2
    assert stdout == ""
    assert "invalid choice" in stderr
    assert "Traceback" not in stderr
    assert not out.exists()

    code, stdout, stderr = run_cli(["-z"], capsys)
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr
    assert "Traceback" not in stderr


def test_legacy_output_directory_missing(workdir, capsys):
    out = workdir / "missing" / "out.pdb"
    code, stdout, stderr = run_cli(["-s", "A", "-o", str(out)], capsys)
    assert_clean_error(code, stdout, stderr, "output directory does not exist")
    assert not out.exists()


def test_legacy_existing_output_untouched_on_build_error(workdir, capsys):
    out = workdir / "out.pdb"
    out.write_text("sentinel", encoding="utf-8")
    code, stdout, stderr = run_cli(["-s", "X", "-o", str(out)], capsys)
    assert_clean_error(code, stdout, stderr, "Unknown residue key 'X'")
    assert out.read_text(encoding="utf-8") == "sentinel"
    assert [p.name for p in workdir.iterdir()] == ["out.pdb"]


def test_legacy_existing_output_untouched_on_validation_error(
    workdir, capsys, monkeypatch
):
    out = workdir / "out.pdb"
    out.write_text("sentinel", encoding="utf-8")
    calls = {}

    def fake_validate(structure, sequence=None, **kwargs):
        calls["sequence"] = sequence
        calls["catalog"] = kwargs.get("catalog")
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="error",
                    code="missing_atom",
                    residue_id=2,
                    message="Missing required atom CB",
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(["-s", "AKSK", "-o", str(out)], capsys)
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert "[error] missing_atom @ residue 2: Missing required atom CB" in stderr
    assert "Traceback" not in stderr
    assert out.read_text(encoding="utf-8") == "sentinel"
    assert calls["sequence"] == "AKSK"
    assert isinstance(calls["catalog"], ResidueCatalog)


def test_legacy_validation_default_is_silent_when_clean(workdir, capsys):
    out = workdir / "clean.pdb"
    code, stdout, stderr = run_cli(["-s", "AKSK", "-o", str(out)], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "==> Peptide 1A-2K-3S-4K has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)


# ---------------------------------------------------------------------------
# Unified sequence parsing (build)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "sequence", ["A, S:phosphorylation, K", "A S:phosphorylation K"]
)
def test_build_extended_tokens_mixed_standard_and_library(
    workdir, capsys, sequence
):
    out = workdir / "mixed.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)], capsys
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2S:phosphorylation-3K"
    assert (
        lines[1]
        == "USER  Map : 2=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)"
    )
    assert lines[2].startswith("USER  generated at ")
    assert "USER  Sequence" not in "\n".join(lines)
    assert residue_names(out) == ["ALA", "Q3W", "LYS"]
    assert stdout == (
        "==> Peptide 1A-2S:phosphorylation-3K has been generated and saved "
        "to {} (chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)


@pytest.mark.parametrize("sequence", ["A, K", "A K"])
def test_build_extended_all_standard_uses_legacy_header(
    workdir, capsys, sequence
):
    out = workdir / "standard.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)], capsys
    )
    assert code == 0
    assert stderr == ""
    text = out.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert lines[0] == "USER  Sequence : 1A-2K "
    assert "USER  Residues" not in text
    assert "USER  Map" not in text
    assert residue_names(out) == ["ALA", "LYS"]
    assert stdout == (
        "==> Peptide 1A-2K has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)


def test_build_alias_token_header_map_and_manifest(workdir, capsys):
    out = workdir / "alias.pdb"
    manifest = workdir / "alias.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,N:deamidation,K",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2N:deamidation-3K"
    assert lines[1] == "USER  Map : 2=N:deamidation(ASP,alias_of=D)"
    assert residue_names(out) == ["ALA", "ASP", "LYS"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    entry = data["residues"][1]
    assert entry["position"] == 1
    assert entry["input_key"] == "N:deamidation"
    assert entry["resolved_key"] == "D"
    assert entry["kind"] == "alias"
    assert entry["pdb_name"] == "ASP"
    assert entry["chirality"] == "L"
    assert entry["parent"] == "N"
    assert entry["method"] == "deamidation"
    assert entry["site"] == "ND2"
    assert entry["equivalent_to"] == "D"
    assert entry["provenance"]["mode"] == "standard_alias"


def test_build_lowercase_parent_token_is_a_valid_d_product(workdir, capsys):
    out = workdir / "dprod.pdb"
    manifest = workdir / "dprod.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,s:phosphorylation,K",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2s:phosphorylation-3K"
    map_line = lines[1]
    assert "2=s:phosphorylation(" in map_line
    assert "parent=s,method=phosphorylation" in map_line
    data = json.loads(manifest.read_text(encoding="utf-8"))
    entry = data["residues"][1]
    assert entry["kind"] == "library"
    assert entry["chirality"] == "D"
    assert entry["parent"] == "s"
    assert entry["resolved_key"] == "s:phosphorylation"


def test_build_token_suggestion_for_typo(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,S:phosphorilation", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'S:phosphorilation' at position 2",
        "did you mean 'S:phosphorylation'?",
    )
    assert stderr.lower().count("did you mean") == 1
    assert not out.exists()


def test_build_invalid_parent_token_error(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,x:phosphorylation", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'x:phosphorylation' at position 2",
        "Unknown residue key 'x:phosphorylation'",
    )
    assert not out.exists()


def test_build_multi_letter_bare_token_errors(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,AKSK", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'AKSK' at position 2",
        "custom:<ID>",
        "legacy one-letter sequence",
    )
    assert not out.exists()

    spec = workdir / "spec.json"
    write_json(
        spec,
        {"schema_version": 1, "residues": ["AKSK"], "output": str(out)},
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid residue token 'AKSK' at position 1",
        "legacy one-letter sequence",
    )
    assert not out.exists()


@pytest.mark.parametrize("cap_token", ["ACE", "NME"])
def test_build_caps_rejected_as_sequence_tokens(workdir, capsys, cap_token):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,{}".format(cap_token), "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token '{}' at position 2".format(cap_token),
        "terminal caps",
        "--cap",
    )
    assert not out.exists()


def test_build_ccd_token_rejected(workdir, capsys):
    out = workdir / "out.pdb"
    empty_cache = workdir / "empty_ccd_cache"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "ccd:SEP",
            "-o",
            str(out),
            "--ccd-cache",
            str(empty_cache),
            "--ccd-offline",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'ccd:SEP' at position 1",
        "CCD component 'SEP'",
        "offline mode forbids network access",
        "CLI: omit --ccd-offline",
    )
    assert not out.exists()


def test_build_custom_token_errors(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,custom:MYRES", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'custom:MYRES' at position 2",
        "--residue-file",
    )
    assert not out.exists()

    code, stdout, stderr = run_cli(
        ["build", "-s", "A,custom:", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'custom:' at position 2",
        "must include an ID after 'custom:'",
    )
    assert not out.exists()


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("", "sequence must not be empty"),
        ("   ", "sequence must not be empty"),
        (",,,", "only separators"),
        (",A", "empty residue token"),
        ("A,", "empty residue token"),
    ],
)
def test_build_empty_and_separator_sequence_errors(
    workdir, capsys, sequence, expected
):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)], capsys
    )
    assert_clean_error(code, stdout, stderr, expected)
    assert not out.exists()


def test_build_invalid_single_letter_token_mode(workdir, capsys):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,B", "-o", str(out)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'B' at position 2",
        "Unknown residue key 'B'",
    )
    assert not out.exists()


def test_build_d_single_letter_tokens_manifest(workdir, capsys):
    out = workdir / "d.pdb"
    manifest = workdir / "d.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,a",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert out.read_text(encoding="utf-8").splitlines()[0] == "USER  Sequence : 1A-2a "
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["input"] == "A,a"
    assert data["residues"][1]["kind"] == "standard"
    assert data["residues"][1]["input_key"] == "a"
    assert data["residues"][1]["resolved_key"] == "a"
    assert data["residues"][1]["pdb_name"] == "ALA"
    assert data["residues"][1]["chirality"] == "D"


# ---------------------------------------------------------------------------
# Build: secondary structure, specs, manifests, validation
# ---------------------------------------------------------------------------


def test_build_spec_full_job(workdir, capsys):
    out = workdir / "job.pdb"
    manifest = workdir / "job.json"
    spec = workdir / "job_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["A", "S:phosphorylation", "K"],
            "secondary_structure": ["a", [-60, -50], "l"],
            "cap": 1,
            "output": str(out),
            "manifest": str(manifest),
            "validate": True,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    assert out.exists()
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1ACE-2A-3S:phosphorylation-4K-5NME"
    assert (
        lines[1]
        == "USER  Map : 3=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)"
    )
    labels = "1ACE-2A-3S:phosphorylation-4K-5NME"
    assert stdout == (
        "==> Peptide {} has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(labels, out)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["schema_version"] == 1
    assert data["tool_version"] == PeptideConstructor.__version__
    assert data["input"] == ["A", "S:phosphorylation", "K"]
    assert data["cap"] == 1
    assert data["secondary_structure"] == ["a", [-60, -50], "l"]
    assert data["output"] == str(out)
    assert len(data["residues"]) == 3
    assert [entry["position"] for entry in data["residues"]] == [0, 1, 2]
    assert [entry["kind"] for entry in data["residues"]] == [
        "standard",
        "library",
        "standard",
    ]
    library_entry = data["residues"][1]
    assert library_entry["input_key"] == "S:phosphorylation"
    assert library_entry["resolved_key"] == "S:phosphorylation"
    assert library_entry["pdb_name"] == "Q3W"
    assert library_entry["chirality"] == "L"
    assert library_entry["parent"] == "S"
    assert library_entry["method"] == "phosphorylation"
    assert library_entry["site"] == "OG"
    assert library_entry["equivalent_to"] is None
    assert library_entry["provenance"]["reference"] == "SEP"
    assert data["catalog"]["builtin_counts"]["products"] == 390
    assert data["catalog"]["custom_count"] == 0
    assert data["validation"] == {
        "ok": True,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }


@pytest.mark.parametrize(
    "residues, expected_input, expected_header, expected_kinds",
    [
        (
            "AKSK",
            "AKSK",
            "USER  Sequence : 1A-2K-3S-4K ",
            ["standard", "standard", "standard", "standard"],
        ),
        (
            "A, S:phosphorylation",
            "A, S:phosphorylation",
            "USER  Residues : 1A-2S:phosphorylation",
            ["standard", "library"],
        ),
    ],
)
def test_build_spec_string_residues_auto_detect(
    workdir,
    capsys,
    residues,
    expected_input,
    expected_header,
    expected_kinds,
):
    out = workdir / "str.pdb"
    manifest = workdir / "str.json"
    spec = workdir / "str_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": residues,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    assert header_user_lines(out)[0] == expected_header
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["input"] == expected_input
    assert [entry["kind"] for entry in data["residues"]] == expected_kinds


def test_build_spec_cli_overrides_and_residue_file_combination(
    workdir, capsys
):
    custom_one = write_custom_file(
        workdir / "one.json",
        residues={"CUSTOM_ONE": custom_entry("CN1", atoms=[])},
    )
    custom_two = write_custom_file(
        workdir / "two.json",
        residues={"CUSTOM_TWO": custom_entry("TW2", atoms=[])},
    )
    spec_out = workdir / "spec_out.pdb"
    spec_manifest = workdir / "spec_manifest.json"
    cli_out = workdir / "cli_out.pdb"
    cli_manifest = workdir / "cli_manifest.json"
    spec = workdir / "override_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["A", "K"],
            "secondary_structure": "a",
            "cap": 1,
            "output": str(spec_out),
            "manifest": str(spec_manifest),
            "residue_files": [str(custom_one)],
            "validate": True,
        },
    )
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "-o",
            str(cli_out),
            "--cap",
            "2",
            "--ss",
            "l",
            "--manifest",
            str(cli_manifest),
            "--residue-file",
            str(custom_one),
            "--residue-file",
            str(custom_two),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert cli_out.exists()
    assert not spec_out.exists()
    assert cli_manifest.exists()
    assert not spec_manifest.exists()
    assert cli_out.read_text(encoding="utf-8").splitlines()[0] == (
        "USER  Sequence : 1ACE-2A-3K "
    )
    data = json.loads(cli_manifest.read_text(encoding="utf-8"))
    assert data["cap"] == 2
    assert data["secondary_structure"] == "l"
    assert data["output"] == str(cli_out)
    info = data["catalog"]
    assert info["custom_count"] == 2
    assert info["custom_keys"] == ["custom:CUSTOM_ONE", "custom:CUSTOM_TWO"]
    assert info["custom_files"] == [str(custom_one), str(custom_two)]


def test_build_spec_missing_output_and_cli_supplied_output(workdir, capsys):
    spec = workdir / "no_output.json"
    out = workdir / "out.pdb"
    write_json(
        spec,
        {"schema_version": 1, "residues": ["A", "K"], "cap": 0},
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(code, stdout, stderr, "no output path specified")
    assert not out.exists()

    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "-o", str(out)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert out.exists()


def test_build_spec_and_cli_sequence_conflict(workdir, capsys):
    spec = workdir / "conflict.json"
    out = workdir / "out.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["A", "K"],
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "-s", "AK"], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "--spec and -s/--sequence cannot be used together"
    )
    assert not out.exists()


def test_build_spec_missing_file_and_bad_json(workdir, capsys):
    missing = workdir / "missing.json"
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(missing)], capsys
    )
    assert_clean_error(code, stdout, stderr, "spec file not found", str(missing))

    bad_json = workdir / "bad.json"
    bad_json.write_text("{not json", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(bad_json)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "invalid JSON in spec file", str(bad_json)
    )


@pytest.mark.parametrize(
    "payload, expected",
    [
        ({"residues": "AK"}, "missing required field 'schema_version'"),
        ({"schema_version": 2, "residues": "AK"}, "unsupported schema_version 2"),
        (
            {"schema_version": True, "residues": "AK"},
            "unsupported schema_version True",
        ),
        (
            {"schema_version": 1, "residues": "AK", "bogus": 1},
            "unknown field(s): 'bogus'",
        ),
        ({"schema_version": 1}, "missing required field 'residues'"),
        (
            {"schema_version": 1, "residues": 5},
            "'residues' must be a string or a list",
        ),
        (
            {"schema_version": 1, "residues": "AK", "cap": 4},
            "'cap' must be an integer in 0..3",
        ),
        (
            {"schema_version": 1, "residues": "AK", "cap": "1"},
            "'cap' must be an integer in 0..3",
        ),
        (
            {"schema_version": 1, "residues": "AK", "cap": True},
            "'cap' must be an integer in 0..3",
        ),
        (
            {"schema_version": 1, "residues": "AK", "validate": "yes"},
            "'validate' must be true or false",
        ),
        (
            {"schema_version": 1, "residues": "AK", "residue_files": "x.json"},
            "'residue_files' must be a list",
        ),
        (
            {"schema_version": 1, "residues": "AK", "residue_files": [""]},
            "'residue_files' must be a list",
        ),
        (
            {"schema_version": 1, "residues": "AK", "secondary_structure": 5},
            "'secondary_structure' must be a preset string",
        ),
        (
            {"schema_version": 1, "residues": "AK", "output": 123},
            "'output' must be a non-empty string",
        ),
        (
            {"schema_version": 1, "residues": "AK", "output": "  "},
            "'output' must be a non-empty string",
        ),
    ],
)
def test_build_spec_schema_errors(workdir, capsys, payload, expected):
    spec = workdir / "bad_spec.json"
    write_json(spec, payload)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "spec file '{}'".format(spec), expected
    )


def test_build_spec_empty_manifest_path_error(workdir, capsys):
    spec = workdir / "manifest_spec.json"
    out = workdir / "out.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "output": str(out),
            "manifest": "",
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "'manifest' must be a non-empty string"
    )
    assert not out.exists()


@pytest.mark.parametrize(
    "residues, expected",
    [
        ("", "sequence must not be empty"),
        ([], "empty residue list"),
        ([""], "invalid residue token at position 1: token must not be empty"),
        (
            ["A", 1],
            "residues[1] must be a string residue token, got int",
        ),
        (
            ["A", "AKSK"],
            "invalid residue token 'AKSK' at position 2",
        ),
        (
            ["A", "ACE"],
            "ACE and NME are terminal caps",
        ),
        (
            ["A", "S:phosphorilation"],
            "did you mean 'S:phosphorylation'?",
        ),
        (
            ["A", "ccd:"],
            "CCD residue keys must include a component ID",
        ),
        (
            ["A", "custom:MYRES"],
            "custom residues must be defined",
        ),
    ],
)
def test_build_spec_residue_errors(workdir, capsys, residues, expected):
    out = workdir / "out.pdb"
    spec = workdir / "residues_spec.json"
    write_json(
        spec,
        {"schema_version": 1, "residues": residues, "output": str(out)},
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "spec file '{}'".format(spec), expected
    )
    assert not out.exists()


@pytest.mark.parametrize(
    "secondary_structure, expected",
    [
        (["a"], "expected 2, got 1"),
        (["a", "b", "l"], "expected 2, got 3"),
        (["a", ["x", 0]], "secondary_structure[1]"),
        (["a", "z"], "secondary_structure[1] must be one of"),
        ("alpha", "'secondary_structure' must be one of"),
    ],
)
def test_build_spec_secondary_structure_errors(
    workdir, capsys, secondary_structure, expected
):
    out = workdir / "out.pdb"
    spec = workdir / "ss_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "secondary_structure": secondary_structure,
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "invalid secondary_structure", expected
    )
    assert not out.exists()


@pytest.mark.parametrize(
    "ss_value, expected",
    [
        ("a,b,l", "3 entries but the sequence has 2 residue(s)"),
        ("(60,50)", "only accepted in a --spec file"),
        ("A", "invalid secondary structure token 'A' at position 1"),
        ("", "secondary structure must not be empty"),
        (",,", "only separators"),
    ],
)
def test_build_cli_ss_errors(workdir, capsys, ss_value, expected):
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--ss", ss_value], capsys
    )
    assert_clean_error(code, stdout, stderr, expected)
    assert not out.exists()


def test_build_cli_ss_per_residue_valid(workdir, capsys):
    out = workdir / "ss.pdb"
    manifest = workdir / "ss.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K",
            "-o",
            str(out),
            "--ss",
            "a,b",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["secondary_structure"] == ["a", "b"]
    assert residue_names(out) == ["ALA", "LYS"]


def test_build_validation_warnings_continue_and_write_manifest(
    workdir, capsys, monkeypatch
):
    out = workdir / "warn.pdb"
    manifest = workdir / "warn.json"

    def fake_validate(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="warning",
                    code="clash",
                    residue_id=2,
                    message="Atom CB of residue 2 clashes with atom CA",
                    value=1.5,
                    expected=1.8,
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(
        ["build", "-s", "AKSK", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert code == 0
    assert out.exists()
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert "[warning] clash @ residue 2" in stderr
    assert "Traceback" not in stderr
    assert "has been generated and saved" in stdout
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["validation"]["ok"] is True
    assert data["validation"]["errors"] == 0
    assert data["validation"]["warnings"] == 1
    issue = data["validation"]["issues"][0]
    assert issue["severity"] == "warning"
    assert issue["code"] == "clash"
    assert issue["residue_id"] == 2
    assert issue["value"] == 1.5
    assert issue["expected"] == 1.8


def test_build_validation_errors_block_output_and_manifest(
    workdir, capsys, monkeypatch
):
    out = workdir / "err.pdb"
    manifest = workdir / "err.json"

    def fake_validate(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="error",
                    code="missing_atom",
                    residue_id=2,
                    message="Missing required atom CB",
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(
        ["build", "-s", "AKSK", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert "[error] missing_atom @ residue 2" in stderr
    assert "Traceback" not in stderr
    assert not out.exists()
    assert not manifest.exists()


def test_build_no_validate_skips_validation(workdir, capsys, monkeypatch):
    def fail_validate(*args, **kwargs):
        raise AssertionError("validation should have been skipped")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    out = workdir / "skip.pdb"
    manifest = workdir / "skip.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AKSK",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert out.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["validation"] == {
        "ok": None,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }


def test_build_spec_validate_false_skips_validation(
    workdir, capsys, monkeypatch
):
    def fail_validate(*args, **kwargs):
        raise AssertionError("validation should have been skipped")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    out = workdir / "skip.pdb"
    manifest = workdir / "skip.json"
    spec = workdir / "skip_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["A", "K"],
            "output": str(out),
            "manifest": str(manifest),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    assert out.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["validation"]["ok"] is None


def test_build_manifest_sanitizes_non_finite_values(
    workdir, capsys, monkeypatch
):
    out = workdir / "nan.pdb"
    manifest = workdir / "nan.json"

    def fake_validate(structure, sequence=None, **kwargs):
        return ValidationReport(
            issues=[
                ValidationIssue(
                    severity="warning",
                    code="clash",
                    residue_id=2,
                    message="weird values",
                    value=float("nan"),
                    expected=float("inf"),
                )
            ]
        )

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert code == 0
    text = manifest.read_text(encoding="utf-8")
    assert "NaN" not in text
    assert "Infinity" not in text
    data = json.loads(text)
    issue = data["validation"]["issues"][0]
    assert issue["value"] is None
    assert issue["expected"] is None


def test_build_manifest_invalid_path(workdir, capsys):
    out = workdir / "out.pdb"
    manifest = workdir / "missing_dir" / "m.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "manifest directory does not exist"
    )
    assert not out.exists()


def test_build_legacy_manifest_residues(workdir, capsys):
    out = workdir / "legacy_manifest.pdb"
    manifest = workdir / "legacy_manifest.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AaK", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert header_user_lines(out)[0] == "USER  Sequence : 1A-2a-3K "
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["input"] == "AaK"
    assert len(data["residues"]) == 3
    assert [entry["position"] for entry in data["residues"]] == [0, 1, 2]
    assert [entry["input_key"] for entry in data["residues"]] == ["A", "a", "K"]
    assert [entry["resolved_key"] for entry in data["residues"]] == ["A", "a", "K"]
    assert [entry["kind"] for entry in data["residues"]] == [
        "standard",
        "standard",
        "standard",
    ]
    assert [entry["pdb_name"] for entry in data["residues"]] == [
        "ALA",
        "ALA",
        "LYS",
    ]
    assert [entry["chirality"] for entry in data["residues"]] == ["L", "D", "L"]
    for entry in data["residues"]:
        assert entry["parent"] is None
        assert entry["method"] is None
        assert entry["site"] is None
        assert entry["equivalent_to"] is None
        assert entry["provenance"] is None


def test_build_output_path_is_directory(workdir, capsys):
    out_dir = workdir / "outdir"
    out_dir.mkdir()
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(out_dir)], capsys
    )
    assert_clean_error(code, stdout, stderr, "output path is a directory")


def test_build_header_wrapping_80_columns(workdir, capsys):
    out = workdir / "wrap.pdb"
    sequence = phosphorylation_tokens(5)
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)], capsys
    )
    assert code == 0
    lines = header_user_lines(out)
    for line in lines:
        assert len(line) <= 80
    residues_prefix = "USER  Residues : "
    map_prefix = "USER  Map : "
    residues_lines = [line for line in lines if line.startswith(residues_prefix)]
    map_lines = [line for line in lines if line.startswith(map_prefix)]
    assert len(residues_lines) >= 2
    assert len(map_lines) >= 5
    expected_residues = "-".join(
        "{}{}".format(index + 1, "S:phosphorylation") for index in range(5)
    )
    assert joined_user_content(lines, residues_prefix) == expected_residues
    expected_map_entries = [
        "{}=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)".format(
            index + 1
        )
        for index in range(5)
    ]
    assert joined_user_content(lines, map_prefix) == "; ".join(
        expected_map_entries
    )


def test_build_header_wrapping_single_long_map_entry(workdir, capsys):
    out = workdir / "wrap_single.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A,S:carboxymethylation", "-o", str(out)], capsys
    )
    assert code == 0
    lines = header_user_lines(out)
    for line in lines:
        assert len(line) <= 80
    map_prefix = "USER  Map : "
    map_lines = [line for line in lines if line.startswith(map_prefix)]
    assert len(map_lines) >= 2
    expected = (
        "2=S:carboxymethylation(Q3R,parent=S,method=carboxymethylation,site=OG)"
    )
    assert joined_user_content(lines, map_prefix) == expected


def test_build_header_wrapping_very_long_custom_id(workdir, capsys):
    long_id = "LONG_CUSTOM_RESIDUE_NAME_EXTRA_LONG_ID"
    custom = write_custom_file(
        workdir / "long.json",
        residues={long_id: custom_entry("LNG", atoms=[])},
    )
    out = workdir / "wrap_custom.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:{}".format(long_id),
            "--residue-file",
            str(custom),
            "-o",
            str(out),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0
    lines = header_user_lines(out)
    for line in lines:
        assert len(line) <= 80
    residues_prefix = "USER  Residues : "
    map_prefix = "USER  Map : "
    map_lines = [line for line in lines if line.startswith(map_prefix)]
    assert len(map_lines) >= 2
    assert joined_user_content(lines, residues_prefix) == (
        "1A-2custom:{}".format(long_id)
    )
    assert joined_user_content(lines, map_prefix) == (
        "2=custom:{}(LNG,parent=K,method=custom)".format(long_id)
    )


def test_build_atomic_leaves_no_temp_files(workdir, capsys):
    out = workdir / "atomic.pdb"
    manifest = workdir / "atomic.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--manifest", str(manifest)],
        capsys,
    )
    assert code == 0
    names = sorted(path.name for path in workdir.iterdir())
    assert names == ["atomic.json", "atomic.pdb"]


def test_build_output_manifest_path_collision_rejected(workdir, capsys):
    out = workdir / "collide.pdb"
    out.write_text("ORIGINAL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(out), "--manifest", str(out)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "same file", "manifest"
    )
    assert out.read_text(encoding="utf-8") == "ORIGINAL"
    assert [path.name for path in workdir.iterdir()] == ["collide.pdb"]

    new_path = workdir / "new.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(new_path), "--manifest", str(new_path)],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "path collision")
    assert not new_path.exists()

    dotted = "{}/./collide.pdb".format(str(workdir))
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", dotted, "--manifest", str(out)], capsys
    )
    assert_clean_error(code, stdout, stderr, "path collision", "same file")
    assert out.read_text(encoding="utf-8") == "ORIGINAL"


def test_build_output_spec_path_collision_rejected(workdir, capsys):
    spec = workdir / "job.json"
    spec_text = json.dumps(
        {"schema_version": 1, "residues": "AK", "output": str(spec)}
    )
    spec.write_text(spec_text, encoding="utf-8")
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "path collision", "--spec", "same file"
    )
    assert spec.read_text(encoding="utf-8") == spec_text
    assert [path.name for path in workdir.iterdir()] == ["job.json"]

    out = workdir / "out.pdb"
    write_json(spec, {"schema_version": 1, "residues": "AK", "output": str(out)})
    spec_text_second = spec.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "-o", str(spec)], capsys
    )
    assert_clean_error(code, stdout, stderr, "path collision", "--spec")
    assert spec.read_text(encoding="utf-8") == spec_text_second
    assert not out.exists()


def test_build_manifest_spec_path_collision_rejected(workdir, capsys):
    spec = workdir / "job.json"
    out = workdir / "out.pdb"
    spec_text = json.dumps(
        {
            "schema_version": 1,
            "residues": "AK",
            "output": str(out),
            "manifest": str(spec),
        }
    )
    spec.write_text(spec_text, encoding="utf-8")
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "path collision", "--spec", "same file"
    )
    assert spec.read_text(encoding="utf-8") == spec_text
    assert not out.exists()
    assert [path.name for path in workdir.iterdir()] == ["job.json"]


def test_build_output_and_manifest_residue_file_collision_rejected(
    workdir, capsys
):
    custom = write_custom_file(workdir / "custom.json")
    custom_text = custom.read_text(encoding="utf-8")

    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES",
            "--residue-file",
            str(custom),
            "-o",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "path collision",
        "--residue-file",
        "same file",
    )
    assert custom.read_text(encoding="utf-8") == custom_text
    assert [path.name for path in workdir.iterdir()] == ["custom.json"]

    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,K",
            "--residue-file",
            str(custom),
            "-o",
            str(out),
            "--manifest",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "path collision",
        "--residue-file",
        "same file",
    )
    assert custom.read_text(encoding="utf-8") == custom_text
    assert not out.exists()
    assert [path.name for path in workdir.iterdir()] == ["custom.json"]


# ---------------------------------------------------------------------------
# Custom residue files (build / list / show / validate / append)
# ---------------------------------------------------------------------------


def test_custom_build_manifest_and_header(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    out = workdir / "custom.pdb"
    manifest = workdir / "custom_manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES,K",
            "--residue-file",
            str(custom),
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2custom:MYRES-3K"
    assert lines[1] == (
        "USER  Map : 2=custom:MYRES(MYR,parent=K,method=custom)"
    )
    assert residue_names(out) == ["ALA", "MYR", "LYS"]
    assert stdout == (
        "==> Peptide 1A-2custom:MYRES-3K has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(out)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    entry = data["residues"][1]
    assert entry["position"] == 1
    assert entry["input_key"] == "custom:MYRES"
    assert entry["resolved_key"] == "custom:MYRES"
    assert entry["kind"] == "custom"
    assert entry["pdb_name"] == "MYR"
    assert entry["parent"] == "K"
    assert entry["chirality"] == "L"
    assert entry["method"] == "custom"
    assert entry["site"] == ""
    assert entry["equivalent_to"] is None
    assert entry["provenance"] == {
        "mode": "user",
        "notes": "test custom residue",
    }
    assert data["catalog"]["custom_count"] == 1
    assert data["catalog"]["custom_keys"] == ["custom:MYRES"]
    assert data["validation"]["ok"] is True


def test_custom_delta_file_builds_complete_spec(workdir, capsys):
    delta_file = write_json(
        workdir / "delta_custom.json",
        {
            "schema_version": 1,
            "residues": {
                "DELTA_K": {
                    "pdb_name": "DLT",
                    "parent": "K",
                    "chirality": "L",
                    "atoms": [
                        {
                            "name": "C1",
                            "element": "C",
                            "refs": ["CD", "CE", "NZ"],
                            "length": 1.47,
                            "angle": 112.0,
                            "dihedral": 180.0,
                        }
                    ],
                    "provenance": {
                        "mode": "user",
                        "notes": "minimal delta custom",
                    },
                }
            },
        },
    )
    out = workdir / "delta.pdb"
    manifest = workdir / "delta_manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:DELTA_K,K",
            "--residue-file",
            str(delta_file),
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2custom:DELTA_K-3K"
    assert lines[1] == (
        "USER  Map : 2=custom:DELTA_K(DLT,parent=K,method=custom)"
    )
    assert residue_names(out) == ["ALA", "DLT", "LYS"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    entry = data["residues"][1]
    assert entry["kind"] == "custom"
    assert entry["input_key"] == "custom:DELTA_K"
    assert entry["resolved_key"] == "custom:DELTA_K"
    assert entry["pdb_name"] == "DLT"
    assert entry["parent"] == "K"
    assert entry["method"] == "custom"
    assert data["validation"]["ok"] is True

    code, stdout, stderr = run_cli(
        [
            "show",
            "custom:DELTA_K",
            "--residue-file",
            str(delta_file),
            "--json",
        ],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert [atom["name"] for atom in payload["atoms"]] == [
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C1",
    ]
    assert payload["atoms"][-1]["refs"] == ["CD", "CE", "NZ"]

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "-s",
            "A,custom:DELTA_K,K",
            "--residue-file",
            str(delta_file),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout


def test_custom_cap_shifts_map_position(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    out = workdir / "custom_cap.pdb"
    manifest = workdir / "custom_cap.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES",
            "--residue-file",
            str(custom),
            "-o",
            str(out),
            "--cap",
            "1",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lines = header_user_lines(out)
    assert lines[0] == "USER  Residues : 1ACE-2A-3custom:MYRES-4NME"
    assert lines[1] == (
        "USER  Map : 3=custom:MYRES(MYR,parent=K,method=custom)"
    )
    labels = "1ACE-2A-3custom:MYRES-4NME"
    assert stdout == (
        "==> Peptide {} has been generated and saved to {} "
        "(chain A, models: 1, validation: 0 error(s), 0 warning(s)).\n"
    ).format(labels, out)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["cap"] == 1
    assert [entry["position"] for entry in data["residues"]] == [0, 1]


def test_custom_repeatable_files_and_dedupe(workdir, capsys):
    custom_one = write_custom_file(
        workdir / "one.json",
        residues={"CUSTOM_ONE": custom_entry("CN1", atoms=[])},
    )
    custom_two = write_custom_file(
        workdir / "two.json",
        residues={"CUSTOM_TWO": custom_entry("TW2", atoms=[])},
    )
    out = workdir / "two_custom.pdb"
    manifest = workdir / "two_custom.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:CUSTOM_ONE,custom:CUSTOM_TWO",
            "--residue-file",
            str(custom_one),
            "--residue-file",
            str(custom_two),
            "--residue-file",
            str(custom_one),
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["ALA", "CN1", "TW2"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["catalog"]["custom_count"] == 2
    assert data["catalog"]["custom_keys"] == [
        "custom:CUSTOM_ONE",
        "custom:CUSTOM_TWO",
    ]
    assert data["catalog"]["custom_files"] == [
        str(custom_one),
        str(custom_two),
    ]


@pytest.mark.parametrize(
    "kind, content, expected",
    [
        ("missing", None, "residue file not found"),
        ("badjson", "{not json", "malformed JSON"),
        (
            "schema2",
            json.dumps({"schema_version": 2, "residues": {}}),
            "unsupported schema_version 2",
        ),
        (
            "unknown",
            json.dumps({"schema_version": 1, "residues": {}, "foo": 1}),
            "unknown top-level key",
        ),
        (
            "badpdb",
            json.dumps(
                {
                    "schema_version": 1,
                    "residues": {
                        "MYRES": custom_entry("ALA")
                    },
                }
            ),
            "collides with standard residue",
        ),
        (
            "badatom",
            json.dumps(
                {
                    "schema_version": 1,
                    "residues": {
                        "MYRES": custom_entry(
                            "MYR",
                            atoms=[
                                {
                                    "name": "CB",
                                    "element": "C",
                                    "refs": ["N", "C", "CA"],
                                    "length": 9.5,
                                    "angle": 111.0,
                                    "dihedral": 122.0,
                                }
                            ],
                        )
                    },
                }
            ),
            "outside the allowed range",
        ),
        (
            "oxt",
            json.dumps(
                {
                    "schema_version": 1,
                    "residues": {
                        "MYRES": custom_entry(
                            "MYR",
                            atoms=[
                                {
                                    "name": "OXT",
                                    "element": "O",
                                    "refs": ["N", "C", "CA"],
                                    "length": 1.23,
                                    "angle": 120.0,
                                    "dihedral": 180.0,
                                }
                            ],
                        )
                    },
                }
            ),
            "reserved for the terminal carbonyl oxygen",
        ),
    ],
)
def test_custom_invalid_files_clean_errors(
    workdir, capsys, kind, content, expected
):
    custom = workdir / "custom_{}.json".format(kind)
    if content is not None:
        custom.write_text(content, encoding="utf-8")
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES",
            "--residue-file",
            str(custom),
            "-o",
            str(out),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, expected, str(custom))
    assert not out.exists()


def test_list_and_show_custom_residue_file(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Custom (1): custom:MYRES" in stdout
    assert "390 built-in products (384 novel, 6 aliases)" in stdout

    code, stdout, stderr = run_cli(
        [
            "list",
            "--residue-file",
            str(custom),
            "--parent",
            "K",
            "--format",
            "json",
        ],
        capsys,
    )
    assert code == 0
    entries = json.loads(stdout)
    custom_entries = [
        entry for entry in entries if entry["key"].startswith("custom:")
    ]
    assert len(custom_entries) == 1
    assert custom_entries[0]["key"] == "custom:MYRES"
    assert custom_entries[0]["source"] == "custom"
    assert custom_entries[0]["parent"] == "K"
    assert custom_entries[0]["pdb_name"] == "MYR"

    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom), "--format", "csv"], capsys
    )
    assert code == 0
    rows = list(csv.reader(stdout.splitlines()))
    header = rows[0]
    custom_rows = [row for row in rows[1:] if row[0] == "custom:MYRES"]
    assert len(custom_rows) == 1
    row = dict(zip(header, custom_rows[0]))
    assert row["pdb_name"] == "MYR"
    assert row["parent"] == "K"
    assert row["method"] == "custom"
    assert row["source"] == "custom"
    assert row["provenance_mode"] == "user"
    assert row["site"] == ""

    code, stdout, stderr = run_cli(
        [
            "show",
            "custom:MYRES",
            "--residue-file",
            str(custom),
            "--json",
        ],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert set(payload.keys()) == {
        "key",
        "source",
        "kind",
        "pdb_name",
        "parent",
        "chirality",
        "method",
        "site",
        "atoms",
        "rotamer_count",
        "rotamer_source",
        "rotamer_dihedrals",
        "provenance",
        "equivalent_to",
    }
    assert payload["key"] == "custom:MYRES"
    assert payload["source"] == "custom"
    assert payload["kind"] == "custom"
    assert payload["pdb_name"] == "MYR"
    assert payload["parent"] == "K"
    assert payload["method"] == "custom"
    assert payload["site"] == ""
    assert payload["equivalent_to"] is None
    assert payload["rotamer_count"] == 4
    assert payload["rotamer_source"] == "parent"
    assert payload["rotamer_dihedrals"] == []
    assert [atom["name"] for atom in payload["atoms"]] == ["CB", "CG"]
    assert payload["provenance"] == {
        "mode": "user",
        "notes": "test custom residue",
    }


def test_validate_and_append_custom_residue(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    built = workdir / "custom.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYRES,K",
            "--residue-file",
            str(custom),
            "-o",
            str(built),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(built),
            "-s",
            "A,custom:MYRES,K",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(built), "--residue-file", str(custom), "--json"],
        capsys,
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 0

    input_pdb = build_pdb(workdir / "input.pdb", "AK")
    appended = workdir / "appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(appended),
            "-s",
            "custom:MYRES,K",
            "--residue-file",
            str(custom),
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 2 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(appended)
    assert residue_names(appended) == ["ALA", "LYS", "MYR", "LYS"]


# ---------------------------------------------------------------------------
# Append command
# ---------------------------------------------------------------------------


def test_append_output_residue_file_collision_rejected(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    custom_text = custom.read_text(encoding="utf-8")
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    input_text = input_pdb.read_text(encoding="utf-8")

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(custom),
            "-s",
            "custom:MYRES",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--residue-file", "same file"
    )
    assert custom.read_text(encoding="utf-8") == custom_text
    assert input_pdb.read_text(encoding="utf-8") == input_text
    assert sorted(path.name for path in workdir.iterdir()) == [
        "custom.json",
        "input.pdb",
    ]

    dotted_output = "{}/./custom.json".format(str(workdir))
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            dotted_output,
            "-s",
            "custom:MYRES",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--residue-file", "same file"
    )
    assert custom.read_text(encoding="utf-8") == custom_text
    assert input_pdb.read_text(encoding="utf-8") == input_text

    link = workdir / "custom_link.json"
    link.symlink_to(custom.resolve())
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(link),
            "-s",
            "custom:MYRES",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--residue-file", "same file"
    )
    assert custom.read_text(encoding="utf-8") == custom_text
    assert input_pdb.read_text(encoding="utf-8") == input_text
    assert link.exists()

    # In-place append (output equals input) remains allowed even when a
    # distinct --residue-file is supplied.
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(input_pdb),
            "-s",
            "K",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s), in place)"
    ).format(input_pdb)
    assert residue_names(input_pdb) == ["ALA", "LYS", "LYS"]
    assert custom.read_text(encoding="utf-8") == custom_text


def test_append_library_and_oxt_preserved(workdir, capsys):
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    out = workdir / "appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "S:phosphorylation,K",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 2 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    residues = chain_residues(out)
    assert [residue.get_resname().strip() for residue in residues] == [
        "ALA",
        "LYS",
        "Q3W",
        "LYS",
    ]
    assert [residue.id[1] for residue in residues] == [1, 2, 3, 4]
    assert not has_oxt(residues[1])
    assert not has_oxt(residues[2])
    assert has_oxt(residues[3])


def test_append_in_place_atomic(workdir, capsys):
    pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    code, stdout, stderr = run_cli(
        ["append", "-i", str(pdb), "-o", str(pdb), "-s", "K"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s), in place)"
    ).format(pdb)
    residues = chain_residues(pdb)
    assert [residue.get_resname().strip() for residue in residues] == [
        "ALA",
        "LYS",
        "LYS",
    ]
    assert has_oxt(residues[-1])
    assert [path.name for path in workdir.iterdir()] == ["input.pdb"]


@pytest.mark.parametrize(
    "flags, expect_oxt",
    [
        ([], True),
        (["--preserve-oxt"], True),
        (["--no-preserve-oxt"], False),
    ],
)
def test_append_oxt_flags(workdir, capsys, flags, expect_oxt):
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K"] + flags,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    residues = chain_residues(out)
    assert len(residues) == 3
    oxt_residues = [index for index, residue in enumerate(residues) if has_oxt(residue)]
    assert oxt_residues == ([2] if expect_oxt else [])


def test_append_preserve_oxt_mutually_exclusive(workdir, capsys):
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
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
            "--preserve-oxt",
            "--no-preserve-oxt",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert "not allowed with argument" in stderr
    assert "Traceback" not in stderr
    assert not out.exists()


def test_append_errors_clean(workdir, capsys):
    out = workdir / "out.pdb"

    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(workdir / "missing.pdb"),
            "-o",
            str(out),
            "-s",
            "K",
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "input PDB file not found")

    garbage = workdir / "garbage.pdb"
    garbage.write_text("this is not a valid pdb file\n", encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["append", "-i", str(garbage), "-o", str(out), "-s", "K"], capsys
    )
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("error: ")
    assert "Traceback" not in stderr
    assert not out.exists()

    capped = build_pdb(workdir / "capped.pdb", "A", cap=3)
    code, stdout, stderr = run_cli(
        ["append", "-i", str(capped), "-o", str(out), "-s", "A"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot append to a capped C terminus (NME)",
        "only the 20 standard amino acids can be extended",
    )

    library_terminal = build_pdb(
        workdir / "library_terminal.pdb",
        ["A", "S:phosphorylation"],
        cap=0,
    )
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(library_terminal),
            "-o",
            str(out),
            "-s",
            "A",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "cannot append to C-terminal modified residue Q3W",
        "library key 'S:phosphorylation'",
        "parent S",
        "only the 20 standard amino acids can be extended",
        "replace the terminal residue with a standard amino acid or extend a chain ending in one",
    )
    assert not out.exists()

    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "A,ACE"],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "ACE and NME are terminal caps")

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,S:phosphorilation",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'S:phosphorilation' at position 2",
        "did you mean 'S:phosphorylation'?",
    )

    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "X"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'X' at position 1",
        "Unknown residue key 'X'",
    )
    assert not out.exists()


@pytest.mark.parametrize("terminal_key", ["S:phosphorylation", "K:acetylation"])
def test_append_library_terminal_error_mentions_key_parent_and_guidance(
    workdir, capsys, terminal_key
):
    catalog = ResidueCatalog.default()
    pdb_name = catalog.pdb_name_for_key(terminal_key)
    parent = terminal_key.split(":")[0]
    input_pdb = build_pdb(
        workdir / "library_terminal.pdb", ["A", terminal_key], cap=0
    )
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "C-terminal modified residue {}".format(pdb_name),
        "library key '{}'".format(terminal_key),
        "parent {}".format(parent),
        "only the 20 standard amino acids can be extended",
        "replace the terminal residue with a standard amino acid or extend a chain ending in one",
    )
    assert not out.exists()


def test_append_custom_terminal_error_mentions_custom_key(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    catalog = ResidueCatalog.from_files([str(custom)])
    input_pdb = build_pdb(
        workdir / "custom_terminal.pdb",
        ["A", "custom:MYRES"],
        cap=0,
        catalog=catalog,
    )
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
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "C-terminal modified residue MYR",
        "custom key 'custom:MYRES'",
        "parent K",
        "only the 20 standard amino acids can be extended",
        "replace the terminal residue with a standard amino acid or extend a chain ending in one",
    )
    assert not out.exists()


def test_append_standard_terminal_works_and_nme_error_preserved(
    workdir, capsys
):
    input_pdb = build_pdb(workdir / "standard_terminal.pdb", "AK", cap=0)
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert out.exists()
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    assert residue_names(out) == ["ALA", "LYS", "LYS"]

    capped = build_pdb(workdir / "nme_terminal.pdb", "A", cap=3)
    out_capped = workdir / "out_capped.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(capped), "-o", str(out_capped), "-s", "A"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot append to a capped C terminus (NME)",
        "only the 20 standard amino acids can be extended",
    )
    assert not out_capped.exists()


def test_append_ss_chain_and_output_errors(workdir, capsys):
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    out = workdir / "out.pdb"

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,K",
            "-ss",
            "a,l",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert len(chain_residues(out)) == 4

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,K",
            "-ss",
            "a,b,l",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "3 entries but the sequence has 2 residue(s)"
    )

    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K", "--chain", "B"],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "Chain 'B' not found in model 0")

    missing_dir_out = workdir / "missing" / "out.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(missing_dir_out), "-s", "K"],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "output directory does not exist")

    code, stdout, stderr = run_cli(["append"], capsys)
    assert code == 2
    assert "usage:" in stderr
    assert "Traceback" not in stderr


def test_append_validation_default_and_no_validate_errors_and_warnings(
    workdir, capsys, monkeypatch
):
    input_pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)

    def fail_validate(*args, **kwargs):
        raise AssertionError("--no-validate should skip validation")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    out = workdir / "no_validate.pdb"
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

    calls = []

    def fake_error(structure, **kwargs):
        calls.append(kwargs)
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
    out_err = workdir / "err.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out_err),
            "-s",
            "K",
            "--validate",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s)." in stderr
    assert "[error] missing_atom @ residue 1" in stderr
    assert "Traceback" not in stderr
    assert not out_err.exists()
    assert "catalog" in calls[0]
    assert isinstance(calls[0]["catalog"], ResidueCatalog)
    assert calls[0]["chain_id"] == "A"

    def fake_warning(structure, **kwargs):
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

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    out_warn = workdir / "warn.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out_warn),
            "-s",
            "K",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert "Validation: 0 error(s), 1 warning(s)." in stderr
    assert "[warning] clash @ residue 2" in stderr
    assert out_warn.exists()
    assert stdout.strip() == (
        "Appended 1 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 1 warning(s))"
    ).format(out_warn)


def test_append_in_place_validation_error_keeps_input(
    workdir, capsys, monkeypatch
):
    pdb = build_pdb(workdir / "input.pdb", "AK", cap=0)
    original_text = pdb.read_text(encoding="utf-8")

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
            "K",
            "--validate",
        ],
        capsys,
    )
    assert code == 1
    assert stdout == ""
    assert "[error] missing_atom" in stderr
    assert "Traceback" not in stderr
    assert pdb.read_text(encoding="utf-8") == original_text
    assert [path.name for path in workdir.iterdir()] == ["input.pdb"]


# ---------------------------------------------------------------------------
# Validate command
# ---------------------------------------------------------------------------


def test_validate_clean_human_and_json(workdir, capsys):
    pdb = build_pdb(workdir / "good.pdb", "AKSK", cap=0)
    code, stdout, stderr = run_cli(["validate", str(pdb)], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout == (
        "Validation OK: 0 errors, 0 warnings (model 0, chain 'A')\n"
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "AKSK", "--json"], capsys
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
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

    library_pdb = build_pdb(
        workdir / "library.pdb",
        ["A", "S:phosphorylation", "K"],
        cap=0,
    )
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(library_pdb),
            "-s",
            "A,S:phosphorylation,K",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout

    alias_pdb = build_pdb(workdir / "alias.pdb", ["A", "N:deamidation"], cap=0)
    code, stdout, stderr = run_cli(
        ["validate", str(alias_pdb), "-s", "A,N:deamidation"], capsys
    )
    assert code == 0
    assert stderr == ""


def test_validate_real_errors(workdir, capsys):
    pdb = build_pdb(workdir / "good.pdb", "AKSK", cap=0)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A"], capsys
    )
    assert code == 1
    assert stderr == ""
    assert "Validation: 1 error(s), 0 warning(s) (model 0, chain 'A')." in stdout
    assert "[error] sequence_mismatch" in stdout
    assert "Traceback" not in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] == 1
    assert payload["warnings"] == 0
    issue = payload["issues"][0]
    assert set(issue.keys()) == {
        "severity",
        "code",
        "residue_id",
        "message",
        "value",
        "expected",
    }
    assert issue["severity"] == "error"
    assert issue["code"] == "sequence_mismatch"
    assert issue["value"] is None
    assert issue["expected"] is None

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A,S:phosphorilation"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "invalid residue token 'S:phosphorilation' at position 2",
        "did you mean 'S:phosphorylation'?",
    )

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--chain", "B"], capsys
    )
    assert_clean_error(code, stdout, stderr, "Chain 'B' not found")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--model", "5"], capsys
    )
    assert_clean_error(code, stdout, stderr, "Model 5 not found")

    code, stdout, stderr = run_cli(
        ["validate", str(workdir / "missing.pdb")], capsys
    )
    assert_clean_error(code, stdout, stderr, "input PDB file not found")

    garbage = workdir / "garbage.pdb"
    garbage.write_text("not a pdb\n", encoding="utf-8")
    code, stdout, stderr = run_cli(["validate", str(garbage)], capsys)
    assert code == 1
    assert stdout == ""
    assert stderr.startswith("error: ")
    assert "Traceback" not in stderr


def test_validate_warnings_exit_codes_and_json(workdir, capsys, monkeypatch):
    pdb = build_pdb(workdir / "good.pdb", "AK", cap=0)

    def fake_warning(structure, sequence=None, **kwargs):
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

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    code, stdout, stderr = run_cli(["validate", str(pdb)], capsys)
    assert code == 0
    assert stderr == ""
    assert "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A')." in stdout
    assert "[warning] clash @ residue 2: clash message (value=1.500, expected=1.800)" in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--fail-on-warnings"], capsys
    )
    assert code == 1
    assert "Validation: 0 error(s), 1 warning(s) (model 0, chain 'A')." in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"], capsys
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 1
    assert payload["issues"][0]["value"] == 1.5
    assert payload["issues"][0]["expected"] == 1.8

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json", "--fail-on-warnings"], capsys
    )
    assert code == 1
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["warnings"] == 1


def test_validate_empty_sequence_and_argparse_errors(workdir, capsys):
    pdb = build_pdb(workdir / "good.pdb", "AK", cap=0)
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", ""], capsys
    )
    assert_clean_error(code, stdout, stderr, "sequence must not be empty")

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--residue-file", str(workdir / "nope.json")],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "residue file not found"
    )

    for argv in (
        ["validate"],
        ["validate", str(pdb), "--bogus"],
        ["validate", str(pdb), "--model", "abc"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 2
        assert stdout == ""
        assert "usage:" in stderr
        assert "Traceback" not in stderr


# ---------------------------------------------------------------------------
# List command
# ---------------------------------------------------------------------------


def test_list_default_overview(workdir, capsys):
    code, stdout, stderr = run_cli(["list"], capsys)
    assert code == 0
    assert stderr == ""
    lines = stdout.splitlines()
    assert len(lines) < 20
    assert lines[0] == (
        "Modified residue library: 390 built-in products (384 novel, 6 aliases)"
    )
    assert "Parents (39): L: A C D E F G H I K L M N P Q R S T V W Y" in stdout
    assert "D: a c d e f h i k l m n p q r s t v w y" in stdout
    assert "Methods (20):" in stdout
    for method in ("methylation", "phosphorylation", "acetylation"):
        assert method in stdout
    assert "Aliases (6):" in stdout
    for alias in (
        "N:deamidation -> D",
        "n:deamidation -> d",
        "Q:deamidation -> E",
        "q:deamidation -> e",
        "A:hydroxylation -> S",
        "a:hydroxylation -> s",
    ):
        assert alias in stdout
    for hint in (
        "PCcli list --parent S",
        "PCcli list --method phosphorylation",
        "PCcli list --search acetylation",
        "PCcli list --format json",
    ):
        assert hint in stdout
    assert "KEY" not in stdout
    assert "Custom (" not in stdout
    assert len(stdout.strip().splitlines()) > 5


def test_list_filters_table(workdir, capsys):
    catalog = ResidueCatalog.default()
    all_entries = catalog.list_modified_residues()

    code, stdout, stderr = run_cli(["list", "--parent", "S"], capsys)
    assert code == 0
    assert stderr == ""
    assert "KEY" in stdout
    assert "MODE/EQ" in stdout
    assert "S:phosphorylation" in stdout
    assert "Q3W" in stdout
    assert "K:methylation" not in stdout
    expected_count = sum(1 for entry in all_entries if entry["parent"] == "S")
    assert "{} matching residue(s).".format(expected_count) in stdout
    row_lines = [
        line
        for line in stdout.splitlines()
        if line.startswith("S:") and "phosphorylation" in line
    ]
    assert row_lines

    code, stdout, stderr = run_cli(["list", "--parent", "s"], capsys)
    assert code == 0
    assert "s:phosphorylation" in stdout
    assert "S:phosphorylation" not in stdout
    expected_lower = sum(1 for entry in all_entries if entry["parent"] == "s")
    assert "{} matching residue(s).".format(expected_lower) in stdout

    code, stdout, stderr = run_cli(
        ["list", "--method", "phosphorylation"], capsys
    )
    assert code == 0
    assert "S:phosphorylation" in stdout
    assert "s:phosphorylation" in stdout
    assert "K:methylation" not in stdout
    expected_method = sum(
        1 for entry in all_entries if entry["method"] == "phosphorylation"
    )
    assert "{} matching residue(s).".format(expected_method) in stdout

    code, stdout, stderr = run_cli(
        ["list", "--parent", "S", "--method", "phosphorylation"], capsys
    )
    assert code == 0
    assert "S:phosphorylation" in stdout
    assert "1 matching residue(s)." in stdout

    code, stdout, stderr = run_cli(
        ["list", "--search", "ACETYLATION"], capsys
    )
    assert code == 0
    assert "S:acetylation" in stdout
    assert "K:methylation" not in stdout
    assert "matching residue(s)." in stdout

    code, stdout, stderr = run_cli(["list", "--search", "q3w"], capsys)
    assert code == 0
    assert "S:phosphorylation" in stdout
    assert "1 matching residue(s)." in stdout

    code, stdout, stderr = run_cli(["list", "--search", "ccd sep"], capsys)
    assert code == 0
    assert "S:phosphorylation" in stdout

    code, stdout, stderr = run_cli(["list", "--parent", "Z"], capsys)
    assert code == 0
    assert stdout == "No matching residues.\n"

    code, stdout, stderr = run_cli(
        ["list", "--search", "definitely-not-found"], capsys
    )
    assert code == 0
    assert stdout == "No matching residues.\n"


def test_list_json_format(workdir, capsys):
    code, stdout, stderr = run_cli(["list", "--format", "json"], capsys)
    assert code == 0
    assert stderr == ""
    entries = json.loads(stdout)
    assert isinstance(entries, list)
    assert len(entries) == 390
    assert all(isinstance(entry, dict) for entry in entries)
    assert not any(str(entry["key"]).startswith("custom:") for entry in entries)
    phospho = [entry for entry in entries if entry["key"] == "S:phosphorylation"]
    assert len(phospho) == 1
    assert phospho[0]["pdb_name"] == "Q3W"
    assert phospho[0]["parent"] == "S"
    assert phospho[0]["provenance"]["mode"] == "ccd_reference"

    code, stdout, stderr = run_cli(
        ["list", "--parent", "S", "--format", "json"], capsys
    )
    assert code == 0
    filtered = json.loads(stdout)
    assert filtered
    assert all(entry["parent"] == "S" for entry in filtered)

    code, stdout, stderr = run_cli(
        ["list", "--parent", "Z", "--format", "json"], capsys
    )
    assert code == 0
    assert stdout == "[]\n"


def test_list_empty_search_error(workdir, capsys):
    for extra in ([], ["--format", "json"], ["--format", "csv"]):
        code, stdout, stderr = run_cli(
            ["list", "--search", ""] + extra, capsys
        )
        assert_clean_error(
            code, stdout, stderr, "--search text must not be empty"
        )
    code, stdout, stderr = run_cli(["list", "--search", "   "], capsys)
    assert_clean_error(code, stdout, stderr, "--search text must not be empty")


def test_list_csv_format(workdir, capsys):
    code, stdout, stderr = run_cli(["list", "--format", "csv"], capsys)
    assert code == 0
    assert stderr == ""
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
    assert len(rows) == 391
    assert all(len(row) == len(rows[0]) for row in rows)
    by_key = {row[0]: row for row in rows[1:]}
    phospho = by_key["S:phosphorylation"]
    assert phospho[1] == "Q3W"
    assert phospho[2] == "S"
    assert phospho[3] == "L"
    assert phospho[4] == "phosphorylation"
    assert phospho[5] == "OG"
    assert phospho[6] == ""
    assert phospho[7] == "builtin"
    assert phospho[8] == "ccd_reference"
    alias = by_key["N:deamidation"]
    assert alias[6] == "D"
    assert alias[7] == "builtin"
    assert alias[8] == "standard_alias"

    code, stdout, stderr = run_cli(
        ["list", "--method", "phosphorylation", "--format", "csv"], capsys
    )
    assert code == 0
    filtered_rows = list(csv.reader(stdout.splitlines()))
    assert len(filtered_rows) == 17
    assert all(row[4] == "phosphorylation" for row in filtered_rows[1:])


def test_list_custom_and_invalid_residue_file(workdir, capsys):
    custom = write_custom_file(
        workdir / "custom.json",
        residues={"MYRES": custom_entry("MYR", atoms=CUSTOM_ATOMS)},
    )
    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom)], capsys
    )
    assert code == 0
    assert "Custom (1): custom:MYRES" in stdout
    assert "390 built-in products (384 novel, 6 aliases)" in stdout

    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(custom), "--format", "csv"], capsys
    )
    assert code == 0
    rows = list(csv.reader(stdout.splitlines()))
    header = rows[0]
    custom_rows = [row for row in rows[1:] if row[0] == "custom:MYRES"]
    assert len(custom_rows) == 1
    assert dict(zip(header, custom_rows[0]))["source"] == "custom"

    missing = workdir / "missing.json"
    code, stdout, stderr = run_cli(
        ["list", "--residue-file", str(missing)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "residue file not found", str(missing)
    )

    code, stdout, stderr = run_cli(["list", "--format", "xml"], capsys)
    assert code == 2
    assert "usage:" in stderr
    assert "Traceback" not in stderr


# ---------------------------------------------------------------------------
# Show command
# ---------------------------------------------------------------------------


def test_show_standard_human_and_json(workdir, capsys):
    code, stdout, stderr = run_cli(["show", "A"], capsys)
    assert code == 0
    assert stderr == ""
    assert "Key        : A" in stdout
    assert "Type       : standard" in stdout
    assert "PDB name   : ALA" in stdout
    assert "Chirality  : L" in stdout

    code, stdout, stderr = run_cli(["show", "A", "--json"], capsys)
    assert code == 0
    assert json.loads(stdout) == {
        "key": "A",
        "kind": "standard",
        "pdb_name": "ALA",
        "chirality": "L",
        "rotamer_count": 0,
        "rotamer_source": "none",
        "rotamer_dihedrals": [],
    }

    code, stdout, stderr = run_cli(["show", "a", "--json"], capsys)
    assert code == 0
    payload = json.loads(stdout)
    assert payload == {
        "key": "a",
        "kind": "standard",
        "pdb_name": "ALA",
        "chirality": "D",
        "rotamer_count": 0,
        "rotamer_source": "none",
        "rotamer_dihedrals": [],
    }


def test_show_library_human_and_json(workdir, capsys):
    catalog = ResidueCatalog.default()
    spec = catalog.get_residue_spec("S:phosphorylation")
    code, stdout, stderr = run_cli(["show", "S:phosphorylation"], capsys)
    assert code == 0
    assert stderr == ""
    assert "Key        : S:phosphorylation" in stdout
    assert "Source     : builtin" in stdout
    assert "PDB name   : Q3W" in stdout
    assert "Parent     : S" in stdout
    assert "Chirality  : L" in stdout
    assert "Method     : phosphorylation" in stdout
    assert "Site       : OG" in stdout
    assert "Backbone   : N, CA, C, O" in stdout
    assert "ccd_reference" in stdout
    for atom in spec.atoms:
        assert "name={}".format(atom.name) in stdout
        assert "refs={}".format(",".join(atom.refs)) in stdout
        assert "length={}".format(atom.length) in stdout
        assert "angle={}".format(atom.angle) in stdout
        assert "dihedral={}".format(atom.dihedral) in stdout

    code, stdout, stderr = run_cli(
        ["show", "S:phosphorylation", "--json"], capsys
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["key"] == "S:phosphorylation"
    assert payload["source"] == "builtin"
    assert payload["pdb_name"] == "Q3W"
    assert payload["parent"] == "S"
    assert payload["chirality"] == "L"
    assert payload["method"] == "phosphorylation"
    assert payload["site"] == "OG"
    assert payload["equivalent_to"] is None
    assert len(payload["atoms"]) == len(spec.atoms)
    for atom_payload, atom_spec in zip(payload["atoms"], spec.atoms):
        assert set(atom_payload.keys()) == {
            "name",
            "element",
            "refs",
            "length",
            "angle",
            "dihedral",
        }
        assert atom_payload["name"] == atom_spec.name
        assert atom_payload["element"] == atom_spec.element
        assert atom_payload["refs"] == list(atom_spec.refs)
        assert atom_payload["length"] == atom_spec.length
        assert atom_payload["angle"] == atom_spec.angle
        assert atom_payload["dihedral"] == atom_spec.dihedral
    assert payload["provenance"]["mode"] == "ccd_reference"


@pytest.mark.parametrize(
    "key, expected_parent, equivalent, standard_chirality",
    [
        ("N:deamidation", "N", "D", "L"),
        ("n:deamidation", "n", "d", "D"),
    ],
)
def test_show_alias_human_and_json(
    workdir, capsys, key, expected_parent, equivalent, standard_chirality
):
    code, stdout, stderr = run_cli(["show", key], capsys)
    assert code == 0
    assert stderr == ""
    assert "Type       : alias" in stdout
    assert "Equivalent : {}".format(equivalent) in stdout
    assert "PDB name   : ASP" in stdout
    assert "Parent     : {}".format(expected_parent) in stdout
    assert "Provenance :" in stdout

    code, stdout, stderr = run_cli(["show", key, "--json"], capsys)
    assert code == 0
    payload = json.loads(stdout)
    assert payload["key"] == key
    assert payload["kind"] == "alias"
    assert payload["pdb_name"] == "ASP"
    assert payload["chirality"] == standard_chirality
    assert payload["equivalent_to"] == equivalent
    assert payload["standard"] == {
        "key": equivalent,
        "pdb_name": "ASP",
        "chirality": standard_chirality,
    }
    assert payload["provenance"]["mode"] == "standard_alias"
    assert payload["provenance"]["reference"] == "D"


def test_show_custom_human(workdir, capsys):
    custom = write_custom_file(workdir / "custom.json")
    code, stdout, stderr = run_cli(
        ["show", "custom:MYRES", "--residue-file", str(custom)], capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Source     : custom" in stdout
    assert "PDB name   : MYR" in stdout
    assert "Parent     : K" in stdout
    assert "Method     : custom" in stdout
    assert "Backbone   : N, CA, C, O" in stdout
    assert "name=CB" in stdout
    assert "name=CG" in stdout


def test_show_unknown_suggestions_and_errors(workdir, capsys):
    code, stdout, stderr = run_cli(["show", "S:phosphorilation"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'S:phosphorilation'",
        "did you mean 'S:phosphorylation'?",
    )
    assert "cannot resolve residue key" not in stderr
    assert "Unknown residue key" not in stderr
    assert stderr.count("'S:phosphorilation'") == 1
    assert stderr.lower().count("did you mean") == 1

    custom = write_custom_file(workdir / "custom.json")
    code, stdout, stderr = run_cli(
        ["show", "MYRES", "--residue-file", str(custom)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'MYRES'",
        "did you mean 'custom:MYRES'?",
    )

    code, stdout, stderr = run_cli(["show", "custom:MYRES"], capsys)
    assert_clean_error(
        code, stdout, stderr, "unknown residue key 'custom:MYRES'", "--residue-file"
    )

    code, stdout, stderr = run_cli(["show", "ZZZ"], capsys)
    assert_clean_error(
        code, stdout, stderr, "unknown residue key 'ZZZ'"
    )
    assert "Unknown residue key" not in stderr
    assert stderr.lower().count("unknown residue key") == 1

    empty_cache = workdir / "empty_ccd_cache"
    code, stdout, stderr = run_cli(
        [
            "show",
            "ccd:SEP",
            "--ccd-cache",
            str(empty_cache),
            "--ccd-offline",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "CCD component 'SEP'",
        "offline mode forbids network access",
        "CLI: omit --ccd-offline",
    )

    code, stdout, stderr = run_cli(["show", ""], capsys)
    assert_clean_error(code, stdout, stderr, "residue key must not be empty")

    code, stdout, stderr = run_cli(
        ["show", "S:phosphorylation", "--residue-file", str(workdir / "nope.json")],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "residue file not found")

    for argv in (["show"], ["show", "A", "--bogus"]):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 2
        assert stdout == ""
        assert "usage:" in stderr
        assert "Traceback" not in stderr


# ---------------------------------------------------------------------------
# Dispatch, help, version and usage errors
# ---------------------------------------------------------------------------


def test_no_args_prints_root_help(capsys):
    code, stdout, stderr = run_cli([], capsys)
    assert code == 0
    assert stderr == ""
    assert "usage: PCcli" in stdout
    for subcommand in ("build", "append", "validate", "list", "show"):
        assert subcommand in stdout
    assert "--version" in stdout


@pytest.mark.parametrize("flag", ["--help", "-h"])
def test_root_help_flags(capsys, flag):
    code, stdout, stderr = run_cli([flag], capsys)
    assert code == 0
    assert stderr == ""
    assert "usage: PCcli" in stdout
    for subcommand in ("build", "append", "validate", "list", "show"):
        assert subcommand in stdout


@pytest.mark.parametrize(
    "subcommand, expected_flags",
    [
        (
            "build",
            [
                "--sequence",
                "--output",
                "--cap",
                "--ss",
                "--residue-file",
                "--spec",
                "--manifest",
                "--no-validate",
            ],
        ),
        (
            "append",
            [
                "--input",
                "--output",
                "--sequence",
                "--chain",
                "--preserve-oxt",
                "--no-preserve-oxt",
                "--validate",
            ],
        ),
        (
            "validate",
            [
                "--sequence",
                "--json",
                "--fail-on-warnings",
                "--chain",
                "--model",
            ],
        ),
        (
            "list",
            ["--parent", "--method", "--search", "--format", "--residue-file"],
        ),
        ("show", ["--json", "--residue-file"]),
    ],
)
def test_subcommand_help(capsys, subcommand, expected_flags):
    code, stdout, stderr = run_cli([subcommand, "--help"], capsys)
    assert code == 0
    assert stderr == ""
    assert "usage: PCcli {}".format(subcommand) in stdout
    for flag in expected_flags:
        assert flag in stdout


def test_version_flag(capsys):
    code, stdout, stderr = run_cli(["--version"], capsys)
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == "PCcli {}".format(PeptideConstructor.__version__)
    assert stdout.strip() == "PCcli 0.2.1"


def test_argparse_usage_errors_exit_2(capsys):
    for argv in (
        ["build", "--unknown-flag"],
        ["append"],
        ["validate"],
        ["show"],
        ["list", "--format", "xml"],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 2
        assert stdout == ""
        assert "usage:" in stderr
        assert "Traceback" not in stderr
