"""Tests for Phase 3 PCcli extensions: CCD, rotamers, mmCIF, multi-chain, append/N."""

import io
import json
import os
import tempfile
from pathlib import Path

import pytest
from Bio.PDB import MMCIFParser, PDBIO, PDBParser

from PeptideConstructor import PCcli, ResidueCatalog, build_peptide
from PeptideConstructor import io as pc_io
from PeptideConstructor.api import seq2pep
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
        assert text in err


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def write_custom_mylsys(path):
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


def write_custom_cl(path):
    payload = {
        "schema_version": 1,
        "residues": {
            "MYCL": {
                "pdb_name": "MCL",
                "parent": "K",
                "chirality": "L",
                "atoms": [
                    {
                        "name": "CL1",
                        "element": "Cl",
                        "refs": ["CD", "CE", "NZ"],
                        "length": 1.8,
                        "angle": 110.0,
                        "dihedral": 180.0,
                    }
                ],
            }
        },
    }
    return write_json(path, payload)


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


def atom_coords(residue):
    return {
        atom.get_name(): tuple(float(value) for value in atom.coord)
        for atom in residue.get_atoms()
    }


def coords_close(first, second, tolerance=1e-6):
    assert set(first) == set(second)
    for name in first:
        for a, b in zip(first[name], second[name]):
            assert abs(a - b) <= tolerance, name
    return True


def coords_differ(first, second, tolerance=1e-3):
    common = set(first) & set(second)
    return any(
        any(abs(a - b) > tolerance for a, b in zip(first[name], second[name]))
        for name in common
    )


def user_lines(path):
    lines = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("USER"):
            lines.append(line)
        elif lines:
            break
    return lines


def header_preamble(path):
    lines = []
    for line in Path(path).read_text(encoding="utf-8").splitlines(keepends=True):
        if line[:6].strip().upper() in (
            "ATOM",
            "HETATM",
            "MODEL",
            "TER",
            "END",
            "CONECT",
            "MASTER",
        ):
            break
        lines.append(line)
    return lines


def write_pdb_with_header(path, header_lines, body_path):
    body = Path(body_path).read_text(encoding="utf-8")
    preamble = "".join(
        line if line.endswith("\n") else line + "\n" for line in header_lines
    )
    Path(path).write_text(preamble + body, encoding="utf-8")
    return path


def build_ok(workdir, capsys, name, sequence, *extra):
    out = workdir / name
    code, stdout, stderr = run_cli(
        ["build", "-s", sequence, "-o", str(out)] + list(extra), capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    return out


def body_only_pdb(path, out_path):
    structure = parse_structure(path)
    Path(out_path).write_text(
        pc_io.structure_to_text(structure, "pdb"), encoding="utf-8"
    )
    return out_path


# ---------------------------------------------------------------------------
# CCD CLI integration
# ---------------------------------------------------------------------------


def test_ccd_build_pdb_manifest_header_and_catalog(workdir, capsys):
    out = workdir / "ccd.pdb"
    manifest = workdir / "ccd.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,ccd:SEP,K",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "has been generated and saved to {}".format(out) in stdout
    assert residue_names(out) == ["ALA", "SEP", "LYS"]
    assert [residue.id[1] for residue in chain_residues(out)] == [1, 2, 3]
    lines = user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2ccd:SEP-3K"
    assert lines[1] == "USER  Map : 2=ccd:SEP(SEP,parent=A,method=ccd)"
    assert lines[2].startswith("USER  generated at ")
    assert all(len(line) <= 80 for line in lines)
    assert "USER  Sequence" not in "\n".join(lines)

    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["schema_version"] == 1
    assert data["tool_version"] == "0.2.1"
    assert data["input"] == "A,ccd:SEP,K"
    assert data["format"] == "pdb"
    assert data["rotamers"] is None
    assert data["models"] == 1
    assert data["spacing"] == 10.0
    assert [entry["kind"] for entry in data["residues"]] == [
        "standard",
        "ccd",
        "standard",
    ]
    ccd_entry = data["residues"][1]
    assert ccd_entry["position"] == 1
    assert ccd_entry["input_key"] == "ccd:SEP"
    assert ccd_entry["resolved_key"] == "ccd:SEP"
    assert ccd_entry["pdb_name"] == "SEP"
    assert ccd_entry["chirality"] == "L"
    assert ccd_entry["parent"] == "A"
    assert ccd_entry["method"] == "ccd"
    assert ccd_entry["site"] == ""
    assert ccd_entry["equivalent_to"] is None
    provenance = ccd_entry["provenance"]
    assert provenance["mode"] == "ccd"
    assert provenance["component_id"] == "SEP"
    assert provenance["component_name"] == "PHOSPHOSERINE"
    assert provenance["cache_status"] == "cache_hit"
    assert provenance["offline"] is True
    assert provenance["sha256"] == __import__("hashlib").sha256(
        (FIXTURES / "SEP.cif").read_bytes()
    ).hexdigest()
    ccd_info = data["catalog"]["ccd"]
    assert ccd_info["enabled"] is True
    assert ccd_info["cache_dir"] == str(FIXTURES)
    assert ccd_info["offline"] is True
    assert ccd_info["resolved_count"] == 1
    assert ccd_info["resolved_ids"] == ["SEP"]
    assert ccd_info["resolved_keys"] == ["ccd:SEP"]
    assert ccd_info["resolved"]["ccd:SEP"]["pdb_name"] == "SEP"
    assert data["validation"] == {
        "ok": True,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }


def test_ccd_build_lowercase_normalized_and_multiple_ccd(workdir, capsys):
    out = workdir / "ccd_lower.pdb"
    manifest = workdir / "ccd_lower.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,ccd:sep,ccd:DAL",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["ALA", "SEP", "DAL"]
    lines = user_lines(out)
    assert lines[0] == "USER  Residues : 1A-2ccd:sep-3ccd:DAL"
    map_lines = [line for line in lines if line.startswith("USER  Map : ")]
    joined_map = "".join(
        line[len("USER  Map : "):] for line in map_lines
    )
    assert joined_map == (
        "2=ccd:SEP(SEP,parent=A,method=ccd); "
        "3=ccd:DAL(DAL,parent=a,method=ccd)"
    )
    data = json.loads(manifest.read_text(encoding="utf-8"))
    sep_entry, dal_entry = data["residues"][1], data["residues"][2]
    assert sep_entry["input_key"] == "ccd:sep"
    assert sep_entry["resolved_key"] == "ccd:SEP"
    assert sep_entry["kind"] == "ccd"
    assert dal_entry["resolved_key"] == "ccd:DAL"
    assert dal_entry["parent"] == "a"
    assert dal_entry["chirality"] == "D"
    assert data["catalog"]["ccd"]["resolved_ids"] == ["DAL", "SEP"]
    assert data["validation"]["ok"] is True


def test_ccd_build_no_validate_and_lazy_cache_dir(workdir, capsys):
    missing_cache = workdir / "missing_ccd_cache"
    out = workdir / "plain.pdb"
    manifest = workdir / "plain.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--manifest",
            str(manifest),
            "--ccd-cache",
            str(missing_cache),
            "--ccd-offline",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert not missing_cache.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["catalog"]["ccd"]["enabled"] is True
    assert data["catalog"]["ccd"]["offline"] is True
    assert data["catalog"]["ccd"]["cache_dir"] == str(missing_cache.resolve())
    assert data["catalog"]["ccd"]["resolved_count"] == 0

    out2 = workdir / "ccd_noval.pdb"
    manifest2 = workdir / "ccd_noval.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,ccd:SEP",
            "-o",
            str(out2),
            "--manifest",
            str(manifest2),
            "--no-validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    data2 = json.loads(manifest2.read_text(encoding="utf-8"))
    assert data2["validation"] == {
        "ok": None,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }


def test_ccd_build_invalid_and_collisions_clean_errors(workdir, capsys):
    out = workdir / "bad.pdb"
    custom = write_json(
        workdir / "custom.json",
        {
            "schema_version": 1,
            "residues": {
                "MYSEP": {
                    "pdb_name": "SEP",
                    "parent": "S",
                    "chirality": "L",
                    "atoms": [],
                }
            },
        },
    )
    cases = [
        (["-s", "A,ccd:"], [], "CCD residue keys must include a component ID"),
        (["-s", "A,ccd:AB"], FIXTURE_ARGS, "expected exactly 3 ASCII"),
        (
            ["-s", "A,ccd:ALA"],
            FIXTURE_ARGS,
            "collides with standard residue",
        ),
        (
            ["-s", "A,ccd:GLY"],
            FIXTURE_ARGS,
            "collides with standard residue",
        ),
        (
            ["-s", "A,ccd:ACE"],
            FIXTURE_ARGS,
            "collides with the cap name",
        ),
        (
            ["-s", "A,ccd:Q3W"],
            ["--ccd-cache", str(workdir / "empty"), "--ccd-offline"],
            "collides with built-in library product",
        ),
        (
            ["-s", "A,ccd:SEP", "--residue-file", str(custom)],
            FIXTURE_ARGS,
            "collides with custom residue",
        ),
    ]
    for base_args, extra_args, expected in cases:
        code, stdout, stderr = run_cli(
            ["build"] + base_args + ["-o", str(out)] + extra_args, capsys
        )
        assert_clean_error(code, stdout, stderr, "ccd", expected)
        assert not out.exists()


def test_ccd_offline_missing_cache_error_without_network(workdir, capsys):
    empty_cache = workdir / "empty_cache"
    out = workdir / "out.pdb"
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
        "forbids network access",
        "CLI: omit --ccd-offline",
    )
    assert not out.exists()
    assert not empty_cache.exists()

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
        "forbids network access",
        "CLI: omit --ccd-offline",
    )

    code, stdout, stderr = run_cli(
        [
            "validate",
            str(workdir / "missing.pdb"),
            "-s",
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
    )


def test_ccd_spec_fields_and_cli_overrides(workdir, capsys, monkeypatch):
    wrong_cache = workdir / "wrong_cache"
    spec = workdir / "ccd_spec.json"
    out = workdir / "spec_out.pdb"
    manifest = workdir / "spec_out.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": ["A", "ccd:SEP"],
            "ccd_cache": str(wrong_cache),
            "ccd_offline": True,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "CCD component 'SEP'",
        "offline mode forbids network access",
    )
    assert not out.exists()

    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--ccd-cache", str(FIXTURES)], capsys
    )
    assert code == 0
    assert stderr == ""
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["catalog"]["ccd"]["cache_dir"] == str(FIXTURES)
    assert data["catalog"]["ccd"]["offline"] is True
    assert data["catalog"]["ccd"]["resolved_ids"] == ["SEP"]

    # Relative ccd_cache resolves against the current working directory.
    spec2 = workdir / "ccd_relative.json"
    out2 = workdir / "relative.pdb"
    manifest2 = workdir / "relative.json"
    rel_cache = os.path.relpath(str(FIXTURES), str(workdir))
    write_json(
        spec2,
        {
            "schema_version": 1,
            "residues": "A,ccd:SEP",
            "ccd_cache": rel_cache,
            "ccd_offline": True,
            "output": str(out2),
            "manifest": str(manifest2),
        },
    )
    monkeypatch.chdir(workdir)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec2)], capsys)
    monkeypatch.undo()
    assert code == 0
    assert stderr == ""
    data2 = json.loads(manifest2.read_text(encoding="utf-8"))
    assert data2["catalog"]["ccd"]["cache_dir"] == str(FIXTURES)
    assert data2["catalog"]["ccd"]["resolved_ids"] == ["SEP"]

    # Spec ccd_offline false is valid with a cache hit, and CLI flag overrides.
    spec3 = workdir / "ccd_online_flag.json"
    out3 = workdir / "flag.pdb"
    manifest3 = workdir / "flag.json"
    write_json(
        spec3,
        {
            "schema_version": 1,
            "residues": "A,ccd:SEP",
            "ccd_cache": str(FIXTURES),
            "ccd_offline": False,
            "output": str(out3),
            "manifest": str(manifest3),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec3)], capsys)
    assert code == 0
    assert json.loads(manifest3.read_text())["catalog"]["ccd"]["offline"] is False
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec3), "--ccd-offline"], capsys
    )
    assert code == 0
    assert json.loads(manifest3.read_text())["catalog"]["ccd"]["offline"] is True

    # Spec schema validation for the new CCD fields.
    for field, value, expected in (
        ("ccd_cache", "", "'ccd_cache' must be a non-empty string"),
        ("ccd_cache", "  ", "'ccd_cache' must be a non-empty string"),
        ("ccd_cache", 5, "'ccd_cache' must be a non-empty string"),
        ("ccd_offline", "yes", "'ccd_offline' must be true or false"),
        ("ccd_offline", 1, "'ccd_offline' must be true or false"),
    ):
        bad_spec = workdir / "bad_ccd_spec.json"
        write_json(
            bad_spec,
            {
                "schema_version": 1,
                "residues": "AK",
                field: value,
                "output": str(workdir / "never.pdb"),
            },
        )
        code, stdout, stderr = run_cli(["build", "--spec", str(bad_spec)], capsys)
        assert_clean_error(code, stdout, stderr, "spec file", expected)


def test_ccd_show_human_json_and_errors(workdir, capsys):
    code, stdout, stderr = run_cli(
        ["show", "ccd:SEP"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
    lines = stdout.splitlines()
    assert "Key        : ccd:SEP" in lines
    assert "Type       : ccd" in lines
    assert "Source     : ccd" in lines
    assert "PDB name   : SEP" in lines
    assert "Parent     : A" in lines
    assert "Chirality  : L" in lines
    assert "Method     : ccd" in lines
    assert "Site       : none" in lines
    assert "Equivalent : none" in lines
    assert "Backbone   : N, CA, C, O" in lines
    assert "Rotamers   : 3 (explicit)" in lines
    assert "  - N, CA, CB, OG" in lines
    assert "  - CA, CB, OG, P" in lines
    assert "  - CB, OG, P, O1P" in lines
    assert "Atoms (6):" in lines
    assert "mode=ccd" in stdout
    assert "component_id=SEP" in stdout
    assert "cache_status=cache_hit" in stdout
    assert "offline=True" in stdout

    code, stdout, stderr = run_cli(
        ["show", "ccd:sep", "--json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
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
    assert payload["key"] == "ccd:SEP"
    assert payload["source"] == "ccd"
    assert payload["kind"] == "ccd"
    assert payload["pdb_name"] == "SEP"
    assert payload["parent"] == "A"
    assert payload["chirality"] == "L"
    assert payload["method"] == "ccd"
    assert payload["site"] == ""
    assert payload["rotamer_count"] == 3
    assert payload["rotamer_dihedrals"] == [
        ["N", "CA", "CB", "OG"],
        ["CA", "CB", "OG", "P"],
        ["CB", "OG", "P", "O1P"],
    ]
    assert payload["equivalent_to"] is None
    assert [atom["name"] for atom in payload["atoms"]] == [
        "CB",
        "OG",
        "P",
        "O1P",
        "O2P",
        "O3P",
    ]
    assert payload["provenance"]["mode"] == "ccd"
    assert payload["provenance"]["component_id"] == "SEP"
    json.dumps(payload, allow_nan=False)

    errors = [
        (
            ["show", "ccd:"],
            [],
            ["CCD residue keys require a component ID"],
        ),
        (
            ["show", "ccd:AB"],
            FIXTURE_ARGS,
            ["invalid CCD residue key", "expected exactly 3 ASCII"],
        ),
        (
            ["show", "ccd:ALA"],
            FIXTURE_ARGS,
            [
                "CCD residue key 'ccd:ALA' rejected",
                "collides with standard residue",
                "cannot override standard residues",
            ],
        ),
        (
            ["show", "ccd:ZZZ"],
            ["--ccd-cache", str(workdir / "empty_cache"), "--ccd-offline"],
            [
                "CCD component 'ZZZ'",
                "offline mode forbids network access",
                "CLI: omit --ccd-offline",
            ],
        ),
    ]
    for base_args, extra, expected in errors:
        code, stdout, stderr = run_cli(base_args + extra, capsys)
        assert_clean_error(code, stdout, stderr, *expected)

    # Show a standard key still works when CCD flags are supplied.
    code, stdout, stderr = run_cli(
        ["show", "A", "--json"] + FIXTURE_ARGS, capsys
    )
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


def test_ccd_validate_with_sequence_and_mmcif(workdir, capsys):
    pdb = build_ok(
        workdir, capsys, "ccd.pdb", "A,ccd:SEP,K", *FIXTURE_ARGS
    )
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A,ccd:SEP,K", "--json"] + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["errors"] == 0
    assert payload["warnings"] == 0

    cif = build_ok(
        workdir, capsys, "ccd.cif", "A,ccd:SEP,K", *FIXTURE_ARGS
    )
    code, stdout, stderr = run_cli(
        ["validate", str(cif), "-s", "A,ccd:SEP,K"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout

    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "-s", "A,ccd:SEP", "--json"] + FIXTURE_ARGS,
        capsys,
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["errors"] == 1
    assert payload["issues"][0]["code"] == "sequence_mismatch"

    # Cached CCD components are recognized automatically without -s.
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    payload = json.loads(stdout)
    assert payload["ok"] is True
    assert payload["warnings"] == 0
    assert not any(
        issue["code"] == "unsupported_residue" for issue in payload["issues"]
    )
    code, stdout, stderr = run_cli(
        ["validate", str(pdb), "--fail-on-warnings"] + FIXTURE_ARGS, capsys
    )
    assert code == 0
    assert "Validation OK: 0 errors, 0 warnings" in stdout


def test_ccd_append_and_terminal_restriction(workdir, capsys):
    input_pdb = build_ok(workdir, capsys, "input.pdb", "AK")
    appended = workdir / "appended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(appended),
            "-s",
            "ccd:SEP,G",
            "--validate",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Appended 2 residue(s) to chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(appended)
    assert residue_names(appended) == ["ALA", "LYS", "SEP", "GLY"]
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(appended),
            "-s",
            "A,K,ccd:SEP,G",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""

    ccd_terminal = build_ok(
        workdir, capsys, "ccd_terminal.pdb", "A,ccd:SEP", *FIXTURE_ARGS
    )
    out = workdir / "out.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(ccd_terminal),
            "-o",
            str(out),
            "-s",
            "ccd:SEP",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "C-terminal modified residue SEP",
        "CCD key 'ccd:SEP'",
        "parent A",
        "only the 20 standard amino acids can be extended",
    )
    assert not out.exists()

    code, stdout, stderr = run_cli(
        ["append", "-i", str(ccd_terminal), "-o", str(out), "-s", "K"]
        + FIXTURE_ARGS,
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "cannot append to C-terminal modified residue SEP",
        "CCD key 'ccd:SEP'",
        "parent A",
        "only the 20 standard amino acids can be extended",
        "replace the terminal residue with a standard amino acid or extend a chain ending in one",
    )
    assert not out.exists()


# ---------------------------------------------------------------------------
# Rotamers
# ---------------------------------------------------------------------------


def test_build_rotamers_standard_library_custom_and_manifest(workdir, capsys):
    rot_file = write_json(workdir / "rot.json", {"1": [70.0, -170.0, 60.0, -60.0]})
    base = build_ok(workdir, capsys, "plain.pdb", "AK")
    rotated = workdir / "rot.pdb"
    manifest = workdir / "rot_manifest.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(rotated),
            "--rotamers",
            str(rot_file),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(rotated) == ["ALA", "LYS"]
    assert coords_differ(
        atom_coords(chain_residues(base)[1]),
        atom_coords(chain_residues(rotated)[1]),
    )
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["rotamers"] == {"1": [70.0, -170.0, 60.0, -60.0]}
    assert data["validation"]["ok"] is True

    lib_rot = write_json(workdir / "lib_rot.json", {"1": [60.0]})
    lib_out = workdir / "lib.pdb"
    lib_manifest = workdir / "lib.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,S:phosphorylation",
            "-o",
            str(lib_out),
            "--rotamers",
            str(lib_rot),
            "--manifest",
            str(lib_manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    lib_data = json.loads(lib_manifest.read_text(encoding="utf-8"))
    assert lib_data["residues"][1]["kind"] == "library"
    assert lib_data["rotamers"] == {"1": [60.0]}
    assert lib_data["validation"]["ok"] is True

    custom = write_custom_mylsys(workdir / "custom.json")
    custom_rot = write_json(workdir / "custom_rot.json", {"1": [70.0, -170.0, 60.0, -60.0]})
    custom_out = workdir / "custom.pdb"
    custom_manifest = workdir / "custom.json.out"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A,custom:MYLYS",
            "--residue-file",
            str(custom),
            "-o",
            str(custom_out),
            "--rotamers",
            str(custom_rot),
            "--manifest",
            str(custom_manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    custom_data = json.loads(custom_manifest.read_text(encoding="utf-8"))
    assert custom_data["residues"][1]["kind"] == "custom"
    assert custom_data["rotamers"] == {"1": [70.0, -170.0, 60.0, -60.0]}
    assert custom_data["validation"]["ok"] is True

    empty_rot = write_json(workdir / "empty_rot.json", {})
    empty_out = workdir / "empty.pdb"
    empty_manifest = workdir / "empty.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(empty_out),
            "--rotamers",
            str(empty_rot),
            "--manifest",
            str(empty_manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert json.loads(empty_manifest.read_text())["rotamers"] == {}
    assert coords_close(
        atom_coords(chain_residues(base)[1]),
        atom_coords(chain_residues(empty_out)[1]),
        tolerance=1e-6,
    )


@pytest.mark.parametrize(
    "content, expected",
    [
        ("{not json", "invalid JSON in rotamers file"),
        ('{"1": [1.0], "1": [2.0]}', "duplicate JSON key '1'"),
        ('{"1": [NaN]}', "non-finite JSON constant 'NaN'"),
        ('{"1": [Infinity]}', "non-finite JSON constant 'Infinity'"),
        ('{"1": [1e999]}', "non-finite JSON number '1e999'"),
        ("[]", "must contain a JSON object"),
        ('{"1": "x"}', "must be a list of finite numbers"),
        ('{"1": [true]}', "must be a finite number, got bool"),
        ('{"1": ["x"]}', "must be a finite number, got str"),
        ('{"-1": [1.0]}', "invalid residue index key '-1'"),
        ('{"1.5": [1.0]}', "invalid residue index key '1.5'"),
        ('{"x": [1.0]}', "invalid residue index key 'x'"),
        ('{"01": [1.0]}', "invalid residue index key '01'"),
        ('{"": [1.0]}', "invalid residue index key ''"),
        ('{"9": [70.0, -170.0, 60.0, -60.0]}', "out of range"),
        ('{"0": [60.0]}', "does not support rotamers"),
        ('{"1": [60.0]}', "expected 4 rotamer angle(s), got 1"),
    ],
)
def test_build_rotamers_file_errors_no_output(
    workdir, capsys, content, expected
):
    rot_file = workdir / "rot.json"
    rot_file.write_text(content, encoding="utf-8")
    out = workdir / "out.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    manifest = workdir / "out.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--rotamers",
            str(rot_file),
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "rotamers", expected)
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()


def test_build_rotamers_file_io_errors(workdir, capsys):
    out = workdir / "out.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--rotamers",
            str(workdir / "missing.json"),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "rotamers file not found")
    assert out.read_text(encoding="utf-8") == "SENTINEL"

    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--rotamers", str(workdir)],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "not a regular file")

    bad_utf8 = workdir / "bad_utf8.json"
    bad_utf8.write_bytes(b'{"0": [\xff]}')
    code, stdout, stderr = run_cli(
        ["build", "-s", "K", "-o", str(out), "--rotamers", str(bad_utf8)],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "invalid UTF-8 in rotamers file")
    assert out.read_text(encoding="utf-8") == "SENTINEL"


def test_build_rotamers_spec_cli_override_and_schema(workdir, capsys):
    spec_angles = [70.0, -170.0, 60.0, -60.0]
    cli_angles = [-60.0, 60.0, 180.0, -170.0]
    spec = workdir / "spec.json"
    out = workdir / "spec.pdb"
    manifest = workdir / "spec.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "rotamers": {"1": spec_angles},
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    spec_data = json.loads(manifest.read_text(encoding="utf-8"))
    assert spec_data["rotamers"] == {"1": spec_angles}

    cli_rot = write_json(workdir / "cli_rot.json", {"1": cli_angles})
    override_out = workdir / "override.pdb"
    override_manifest = workdir / "override.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "-o",
            str(override_out),
            "--rotamers",
            str(cli_rot),
            "--manifest",
            str(override_manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert json.loads(override_manifest.read_text())["rotamers"] == {
        "1": cli_angles
    }
    cli_only = workdir / "cli_only.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(cli_only),
            "--rotamers",
            str(cli_rot),
        ],
        capsys,
    )
    assert code == 0
    coords_close(
        atom_coords(chain_residues(override_out)[1]),
        atom_coords(chain_residues(cli_only)[1]),
        tolerance=1e-6,
    )
    assert coords_differ(
        atom_coords(chain_residues(out)[1]),
        atom_coords(chain_residues(override_out)[1]),
    )

    empty_spec = workdir / "empty_spec.json"
    empty_out = workdir / "empty_spec.pdb"
    empty_manifest = workdir / "empty_spec.json.out"
    write_json(
        empty_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "rotamers": {},
            "output": str(empty_out),
            "manifest": str(empty_manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(empty_spec)], capsys)
    assert code == 0
    assert json.loads(empty_manifest.read_text())["rotamers"] == {}

    schema_cases = [
        ({"rotamers": [1, 2]}, "rotamers must be a JSON object"),
        ({"rotamers": {"-1": [1.0]}}, "invalid residue index key '-1'"),
        ({"rotamers": {"1": [True]}}, "must be a finite number, got bool"),
        ({"rotamers": {"1": ["x"]}}, "must be a finite number, got str"),
        ({"rotamers": {"1": "x"}}, "must be a list of finite numbers"),
        (
            {"rotamers": {"9": [70.0, -170.0, 60.0, -60.0]}},
            "invalid rotamers: rotamers index 9 is out of range",
        ),
        ({"rotamers": {"1": [60.0]}}, "expected 4 rotamer angle(s), got 1"),
    ]
    for extra, expected in schema_cases:
        payload = {
            "schema_version": 1,
            "residues": "AK",
            "output": str(workdir / "never.pdb"),
        }
        payload.update(extra)
        bad_spec = workdir / "bad_spec.json"
        write_json(bad_spec, payload)
        code, stdout, stderr = run_cli(["build", "--spec", str(bad_spec)], capsys)
        assert_clean_error(code, stdout, stderr, "spec file", expected)
        assert not (workdir / "never.pdb").exists()

    # Unsupported residue (Ala has no rotamers) from a spec.
    bad_spec = workdir / "bad_spec.json"
    write_json(
        bad_spec,
        {
            "schema_version": 1,
            "residues": "A",
            "rotamers": {"0": [60.0]},
            "output": str(workdir / "never.pdb"),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(bad_spec)], capsys)
    assert_clean_error(code, stdout, stderr, "does not support rotamers")


def test_append_rotamers_valid_and_errors_no_mutation(workdir, capsys):
    input_pdb = build_ok(workdir, capsys, "input.pdb", "A")
    plain = workdir / "plain.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(plain), "-s", "K"], capsys
    )
    assert code == 0

    rot_file = write_json(workdir / "rot.json", {"0": [70.0, -170.0, 60.0, -60.0]})
    rotated = workdir / "rotated.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(rotated),
            "-s",
            "K",
            "--rotamers",
            str(rot_file),
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(rotated) == ["ALA", "LYS"]
    assert coords_differ(
        atom_coords(chain_residues(plain)[-1]),
        atom_coords(chain_residues(rotated)[-1]),
    )

    lib_rot = write_json(workdir / "lib_rot.json", {"0": [60.0]})
    lib_out = workdir / "lib.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(lib_out),
            "-s",
            "S:phosphorylation",
            "--rotamers",
            str(lib_rot),
        ],
        capsys,
    )
    assert code == 0
    assert residue_names(lib_out) == ["ALA", "Q3W"]

    original_text = input_pdb.read_text(encoding="utf-8")
    bad_cases = [
        ("A", {"1": [70.0, -170.0, 60.0, -60.0]}, "out of range"),
        ("A", {"0": [70.0, -170.0, 60.0, -60.0]}, "does not support rotamers"),
        ("A", {"0": [60.0]}, "does not support rotamers"),
        ("K", {"0": [60.0]}, "expected 4 rotamer angle(s), got 1"),
    ]
    for appended_sequence, payload, expected in bad_cases:
        bad_rot = write_json(workdir / "bad_rot.json", payload)
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(input_pdb),
                "-o",
                str(input_pdb),
                "-s",
                appended_sequence,
                "--rotamers",
                str(bad_rot),
            ],
            capsys,
        )
        assert_clean_error(code, stdout, stderr, "invalid rotamers", expected)
        assert input_pdb.read_text(encoding="utf-8") == original_text
        assert sorted(path.name for path in workdir.iterdir()) == sorted(
            ["input.pdb", "plain.pdb", "rot.json", "rotated.pdb", "lib_rot.json", "lib.pdb", "bad_rot.json"]
        )


def test_rotamers_path_collisions(workdir, capsys):
    rot_file = write_json(workdir / "rot.json", {"1": [70.0, -170.0, 60.0, -60.0]})
    original = rot_file.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(rot_file), "--rotamers", str(rot_file)],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "path collision", "--rotamers", "same file"
    )
    assert rot_file.read_text(encoding="utf-8") == original

    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(workdir / "out.pdb"),
            "--manifest",
            str(rot_file),
            "--rotamers",
            str(rot_file),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "path collision", "--rotamers")
    assert rot_file.read_text(encoding="utf-8") == original

    input_pdb = build_ok(workdir, capsys, "input.pdb", "AK")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(rot_file),
            "-s",
            "K",
            "--rotamers",
            str(rot_file),
        ],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "path collision", "--rotamers")
    assert rot_file.read_text(encoding="utf-8") == original


# ---------------------------------------------------------------------------
# mmCIF format support
# ---------------------------------------------------------------------------


def test_build_mmcif_flag_suffix_spec_and_manifest(workdir, capsys):
    explicit = workdir / "explicit.pdb"
    manifest = workdir / "explicit.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(explicit),
            "--format",
            "mmcif",
            "--manifest",
            str(manifest),
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    text = explicit.read_text(encoding="utf-8")
    assert text.startswith("#PCHEADER USER  Sequence : 1A-2K ")
    assert "\ndata_" in text
    structure = MMCIFParser(QUIET=True).get_structure("t", str(explicit))
    assert [residue.get_resname().strip() for residue in structure[0]["A"]] == [
        "ALA",
        "LYS",
    ]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["format"] == "mmcif"
    assert data["output"] == str(explicit)

    inferred = workdir / "inferred.cif"
    manifest2 = workdir / "inferred.json"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(inferred), "--manifest", str(manifest2)],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert inferred.read_text(encoding="utf-8").startswith(
        "#PCHEADER USER  Sequence : 1A-2K "
    )
    assert residue_names(inferred) == ["ALA", "LYS"]
    assert json.loads(manifest2.read_text())["format"] == "mmcif"

    suffix_mmcif = workdir / "upper.MMCIF"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(suffix_mmcif)], capsys
    )
    assert code == 0
    assert suffix_mmcif.read_text(encoding="utf-8").startswith(
        "#PCHEADER USER  Sequence : 1A-2K "
    )

    arbitrary = workdir / "custom.xyz"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(arbitrary)], capsys
    )
    assert code == 0
    assert arbitrary.read_text(encoding="utf-8").startswith("USER  Sequence")
    structure = PDBParser(QUIET=True).get_structure("t", str(arbitrary))
    assert len(list(structure[0]["A"])) == 2

    spec = workdir / "spec.json"
    spec_out = workdir / "spec.pdb"
    spec_manifest = workdir / "spec.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "format": "mmcif",
            "output": str(spec_out),
            "manifest": str(spec_manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert spec_out.read_text(encoding="utf-8").startswith(
        "#PCHEADER USER  Sequence : 1A-2K "
    )
    assert json.loads(spec_manifest.read_text())["format"] == "mmcif"

    override_out = workdir / "override.cif"
    override_manifest = workdir / "override.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "--spec",
            str(spec),
            "--format",
            "pdb",
            "-o",
            str(override_out),
            "--manifest",
            str(override_manifest),
        ],
        capsys,
    )
    assert code == 0
    assert override_out.read_text(encoding="utf-8").startswith("USER  Sequence")
    assert json.loads(override_manifest.read_text())["format"] == "pdb"
    PDBParser(QUIET=True).get_structure("t", str(override_out))

    invalid_spec = workdir / "bad_format.json"
    write_json(
        invalid_spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "format": "cif",
            "output": str(workdir / "never.pdb"),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(invalid_spec)], capsys)
    assert_clean_error(
        code, stdout, stderr, "'format' must be 'pdb' or 'mmcif'"
    )


def test_build_mmcif_atomic_mode_and_collision(workdir, capsys):
    out = workdir / "out.cif"
    out.write_text("OLD", encoding="utf-8")
    os.chmod(str(out), 0o600)
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out)], capsys
    )
    assert code == 0
    assert out.read_text(encoding="utf-8").startswith(
        "#PCHEADER USER  Sequence : 1A-2K "
    )
    assert (os.stat(str(out)).st_mode & 0o777) == 0o600
    assert [path.name for path in workdir.iterdir()] == ["out.cif"]

    spec = workdir / "spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "output": str(workdir / "spec.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "-o", str(spec), "--format", "mmcif"],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "path collision", "spec")


def test_validate_mmcif_input_format_and_models(workdir, capsys):
    cif = build_ok(workdir, capsys, "good.cif", "A,S:phosphorylation,K")
    code, stdout, stderr = run_cli(
        ["validate", str(cif), "-s", "A,S:phosphorylation,K", "--json"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert json.loads(stdout) == {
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

    code, stdout, stderr = run_cli(
        ["validate", str(cif), "-s", "A", "--json"], capsys
    )
    assert code == 1
    assert stderr == ""
    payload = json.loads(stdout)
    assert payload["ok"] is False
    assert payload["issues"][0]["code"] == "sequence_mismatch"

    spec = workdir / "multi.json"
    multi_cif = workdir / "multi.cif"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "models": 2,
            "spacing": 4.0,
            "output": str(multi_cif),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(multi_cif),
            "--model",
            "1",
            "--chain",
            "B",
            "-s",
            "GS",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK" in stdout

    weird = workdir / "structure.xyz"
    weird.write_text(cif.read_text(encoding="utf-8"), encoding="utf-8")
    code, stdout, stderr = run_cli(["validate", str(weird)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot infer structure format",
        "expected a .pdb, .ent, .cif or .mmcif suffix",
        "--input-format",
    )
    code, stdout, stderr = run_cli(
        ["validate", str(weird), "--input-format", "mmcif"], capsys
    )
    assert code == 0
    assert stderr == ""

    pdb = build_ok(workdir, capsys, "good.pdb", "AK")
    weird_pdb = workdir / "structure2.xyz"
    weird_pdb.write_text(pdb.read_text(encoding="utf-8"), encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["validate", str(weird_pdb), "--input-format", "pdb"], capsys
    )
    assert code == 0
    assert stderr == ""


def test_append_mmcif_and_header_behavior(workdir, capsys):
    pdb = build_ok(workdir, capsys, "input.pdb", "AK")
    header = header_preamble(pdb)
    assert any(line.startswith("USER  Sequence") for line in header)

    to_cif = workdir / "out.cif"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(pdb), "-o", str(to_cif), "-s", "K"], capsys
    )
    assert code == 0
    assert stderr == ""
    cif_text = to_cif.read_text(encoding="utf-8")
    assert cif_text.startswith("#PCHEADER USER  Sequence : 1A-2K ")
    assert "\ndata_" in cif_text
    assert residue_names(to_cif) == ["ALA", "LYS", "LYS"]

    cif_input = build_ok(workdir, capsys, "input.cif", "AK")
    code, stdout, stderr = run_cli(
        ["append", "-i", str(cif_input), "-o", str(cif_input), "-s", "A"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert cif_input.read_text(encoding="utf-8").startswith(
        "#PCHEADER USER  Sequence : 1A-2K "
    )
    assert residue_names(cif_input) == ["ALA", "LYS", "ALA"]

    to_pdb = workdir / "from_cif.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(cif_input), "-o", str(to_pdb), "-s", "K"],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert to_pdb.read_text(encoding="utf-8").startswith(
        "USER  Sequence : 1A-2K "
    )
    assert residue_names(to_pdb) == ["ALA", "LYS", "ALA", "LYS"]

    explicit_pdb = workdir / "explicit.cif"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(pdb),
            "-o",
            str(explicit_pdb),
            "-s",
            "K",
            "--format",
            "pdb",
        ],
        capsys,
    )
    assert code == 0
    assert explicit_pdb.read_text(encoding="utf-8").startswith("USER  Sequence")
    PDBParser(QUIET=True).get_structure("t", str(explicit_pdb))

    weird = workdir / "input.xyz"
    weird.write_text(pdb.read_text(encoding="utf-8"), encoding="utf-8")
    code, stdout, stderr = run_cli(
        ["append", "-i", str(weird), "-o", str(workdir / "never.pdb"), "-s", "K"],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "Cannot infer structure format", ".mmcif suffix"
    )
    assert not (workdir / "never.pdb").exists()


def test_mmcif_two_letter_element_roundtrip(workdir, capsys):
    custom = write_custom_cl(workdir / "custom_cl.json")
    pdb = build_ok(
        workdir,
        capsys,
        "cl.pdb",
        "A,custom:MYCL",
        "--residue-file",
        str(custom),
    )
    cif = build_ok(
        workdir,
        capsys,
        "cl.cif",
        "A,custom:MYCL",
        "--residue-file",
        str(custom),
    )
    pdb_structure = parse_structure(pdb)
    cif_structure = parse_structure(cif)
    pdb_atom = pdb_structure[0]["A"][2]["CL1"]
    cif_atom = cif_structure[0]["A"][2]["CL1"]
    assert cif_atom.element.upper() == "CL"
    assert pdb_atom.element.upper() != "CL"
    for a, b in zip(pdb_atom.coord, cif_atom.coord):
        assert abs(float(a) - float(b)) <= 1e-3


# ---------------------------------------------------------------------------
# Multi-chain / multi-model build
# ---------------------------------------------------------------------------


def test_multichain_build_pdb_manifest_and_layout(workdir, capsys):
    spec = workdir / "multi.json"
    out = workdir / "multi.pdb"
    manifest = workdir / "multi.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": ["A", "K"],
                    "secondary_structure": "a",
                    "cap": 0,
                    "rotamers": {"1": [70.0, -170.0, 60.0, -60.0]},
                },
                {
                    "chain_id": "B",
                    "residues": ["G", "ccd:SEP"],
                    "secondary_structure": "b",
                    "cap": 1,
                },
            ],
            "models": 1,
            "spacing": 5.0,
            "format": "pdb",
            "ccd_cache": str(FIXTURES),
            "ccd_offline": True,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    assert "A:1A-2K" in stdout
    assert "B:1ACE-2G-3ccd:SEP-4NME" in stdout

    structure = parse_structure(out)
    assert [chain.id for chain in structure[0]] == ["A", "B"]
    assert residue_names(out, "A") == ["ALA", "LYS"]
    assert residue_names(out, "B") == ["ACE", "GLY", "SEP", "NME"]
    x_a = [
        float(atom.coord[0])
        for residue in chain_residues(out, "A")
        for atom in residue.get_atoms()
    ]
    x_b = [
        float(atom.coord[0])
        for residue in chain_residues(out, "B")
        for atom in residue.get_atoms()
    ]
    assert min(x_b) == pytest.approx(max(x_a) + 5.0, abs=0.01)

    lines = user_lines(out)
    assert all(len(line) <= 80 for line in lines)
    assert (
        lines[0]
        == "USER  Residues : A=1A-2K; B=1ACE-2G-3ccd:SEP-4NME"
    )
    assert (
        lines[1]
        == "USER  Map : B:3=ccd:SEP(SEP,parent=A,method=ccd)"
    )
    assert any(line.startswith("USER  generated at ") for line in lines)

    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["schema_version"] == 1
    assert data["input"] == [["A", "K"], ["G", "ccd:SEP"]]
    assert data["models"] == 1
    assert data["spacing"] == 5.0
    assert data["format"] == "pdb"
    assert data["rotamers"] is None
    assert [entry["chain_id"] for entry in data["chains"]] == ["A", "B"]
    chain_a, chain_b = data["chains"]
    assert chain_a["input"] == ["A", "K"]
    assert chain_a["cap"] == 0
    assert chain_a["secondary_structure"] == "a"
    assert chain_a["rotamers"] == {"1": [70.0, -170.0, 60.0, -60.0]}
    assert [entry["kind"] for entry in chain_a["residues"]] == [
        "standard",
        "standard",
    ]
    assert chain_b["input"] == ["G", "ccd:SEP"]
    assert chain_b["cap"] == 1
    assert chain_b["secondary_structure"] == "b"
    assert chain_b["rotamers"] is None
    assert [entry["kind"] for entry in chain_b["residues"]] == [
        "standard",
        "ccd",
    ]
    assert chain_b["residues"][1]["resolved_key"] == "ccd:SEP"
    assert data["catalog"]["ccd"]["resolved_ids"] == ["SEP"]
    validation = data["validation"]
    assert validation["ok"] is True
    assert validation["errors"] == 0
    assert validation["warnings"] == 0
    assert validation["issues"] == []
    assert [entry["chain_id"] for entry in validation["chains"]] == ["A", "B"]
    assert all(entry["ok"] is True for entry in validation["chains"])
    json.dumps(data, allow_nan=False)


def test_multichain_validation_errors_warnings_and_skip(
    workdir, capsys, monkeypatch
):
    spec = workdir / "multi.json"
    out = workdir / "out.pdb"
    manifest = workdir / "out.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "AK"},
            ],
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    calls = []

    def fake_error(structure, sequence=None, **kwargs):
        calls.append(kwargs)
        if kwargs.get("chain_id") == "B":
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="error",
                        code="missing_atom",
                        residue_id=2,
                        message="bad chain B",
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", fake_error)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 1
    assert stdout == ""
    assert "Validation: 1 error(s), 0 warning(s) across 2 chain(s)." in stderr
    assert "[error] missing_atom @ chain B residue 2: bad chain B" in stderr
    assert "Traceback" not in stderr
    assert not out.exists()
    assert not manifest.exists()
    assert [call["chain_id"] for call in calls] == ["A", "B"]

    def fake_warning(structure, sequence=None, **kwargs):
        if kwargs.get("chain_id") == "B":
            return ValidationReport(
                issues=[
                    ValidationIssue(
                        severity="warning",
                        code="clash",
                        residue_id=2,
                        message="warn chain B",
                        value=1.5,
                        expected=1.8,
                    )
                ]
            )
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", fake_warning)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert "Validation: 0 error(s), 1 warning(s) across 2 chain(s)." in stderr
    assert "[warning] clash @ chain B residue 2" in stderr
    assert out.exists() and manifest.exists()
    data = json.loads(manifest.read_text(encoding="utf-8"))
    validation = data["validation"]
    assert validation["ok"] is True
    assert validation["errors"] == 0
    assert validation["warnings"] == 1
    assert validation["issues"][0]["chain_id"] == "B"
    assert validation["issues"][0]["value"] == 1.5
    assert validation["chains"][0]["warnings"] == 0
    assert validation["chains"][1]["warnings"] == 1
    assert validation["chains"][1]["issues"][0]["code"] == "clash"
    json.dumps(data, allow_nan=False)

    def fail_validate(*args, **kwargs):
        raise AssertionError("validation should be skipped")

    monkeypatch.setattr(PCcli, "validate_structure", fail_validate)
    skip_out = workdir / "skip.pdb"
    skip_manifest = workdir / "skip.json"
    skip_spec = workdir / "skip_spec.json"
    write_json(
        skip_spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "AK"},
            ],
            "validate": False,
            "output": str(skip_out),
            "manifest": str(skip_manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(skip_spec)], capsys)
    assert code == 0
    assert stderr == ""
    skip_data = json.loads(skip_manifest.read_text(encoding="utf-8"))
    assert skip_data["validation"] == {
        "ok": None,
        "errors": 0,
        "warnings": 0,
        "issues": [],
        "chains": [
            {
                "chain_id": "A",
                "ok": None,
                "errors": 0,
                "warnings": 0,
                "issues": [],
            },
            {
                "chain_id": "B",
                "ok": None,
                "errors": 0,
                "warnings": 0,
                "issues": [],
            },
        ],
    }


def test_multichain_header_wrapping_and_control_safety(workdir, capsys):
    spec = workdir / "long.json"
    out = workdir / "long.pdb"
    sequence = ",".join(["S:phosphorylation"] * 8)
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": sequence},
                {"chain_id": "B", "residues": sequence},
            ],
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    lines = user_lines(out)
    assert all(len(line) <= 80 for line in lines)
    residues_lines = [
        line for line in lines if line.startswith("USER  Residues : ")
    ]
    map_lines = [line for line in lines if line.startswith("USER  Map : ")]
    assert len(residues_lines) >= 2
    assert len(map_lines) >= 3
    residues_content = "".join(
        line[len("USER  Residues : "):] for line in residues_lines
    )
    expected_chain = "-".join(
        "{}{}".format(index + 1, "S:phosphorylation")
        for index in range(8)
    )
    assert residues_content == "A={}; B={}".format(
        expected_chain, expected_chain
    )
    map_content = "".join(line[len("USER  Map : "):] for line in map_lines)
    entries = []
    for chain_id in ("A", "B"):
        for index in range(8):
            entries.append(
                "{}:{}=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)".format(
                    chain_id, index + 1
                )
            )
    assert map_content == "; ".join(entries)
    structure = parse_structure(out)
    assert [chain.id for chain in structure[0]] == ["A", "B"]
    assert [len(list(chain)) for chain in structure[0]] == [8, 8]

    info = PCcli._ResidueInfo(
        position=0,
        input_key="custom:X",
        kind="custom",
        resolved_key="custom:X",
        pdb_name="XXX",
        chirality="L",
        parent="K",
        method="custom",
        site=None,
        equivalent_to=None,
        provenance=None,
    )
    with pytest.raises(PCcli.CLIError, match="control"):
        PCcli._build_multi_chain_pdb_header(
            [
                {
                    "chain_id": "A",
                    "capped_sequence": ["1A\nUSER  forged"],
                    "token_infos": [info],
                    "cap": 0,
                }
            ],
            1,
        )


def test_multichain_models_mmcif_roundtrip_and_validation_calls(
    workdir, capsys, monkeypatch
):
    spec = workdir / "multi_cif.json"
    cif = workdir / "multi.cif"
    manifest = workdir / "multi_cif.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {
                    "chain_id": "B",
                    "residues": ["G", "ccd:SEP"],
                    "cap": 1,
                },
            ],
            "models": 3,
            "spacing": 4.0,
            "ccd_cache": str(FIXTURES),
            "ccd_offline": True,
            "output": str(cif),
            "manifest": str(manifest),
        },
    )
    calls = []

    def fake_validate(structure, sequence=None, **kwargs):
        calls.append((kwargs.get("chain_id"), kwargs.get("model_id", 0)))
        return ValidationReport()

    monkeypatch.setattr(PCcli, "validate_structure", fake_validate)
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    # Every chain is validated on every model.
    assert calls == [
        ("A", 0),
        ("A", 1),
        ("A", 2),
        ("B", 0),
        ("B", 1),
        ("B", 2),
    ]
    cif_text = cif.read_text(encoding="utf-8")
    assert cif_text.startswith("#PCHEADER USER  Residues : ")
    assert "\ndata_" in cif_text
    structure = parse_structure(cif)
    assert [model.id for model in structure.get_models()] == [0, 1, 2]
    assert [model.serial_num for model in structure.get_models()] == [1, 2, 3]
    for model in structure.get_models():
        assert [chain.id for chain in model] == ["A", "B"]
        assert [
            residue.get_resname().strip() for residue in model["A"]
        ] == ["ALA", "LYS"]
        assert [
            residue.get_resname().strip() for residue in model["B"]
        ] == ["ACE", "GLY", "SEP", "NME"]
        x_a = [
            float(atom.coord[0])
            for residue in model["A"]
            for atom in residue.get_atoms()
        ]
        x_b = [
            float(atom.coord[0])
            for residue in model["B"]
            for atom in residue.get_atoms()
        ]
        assert min(x_b) == pytest.approx(max(x_a) + 4.0, abs=0.01)
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["models"] == 3
    assert data["spacing"] == 4.0
    assert data["format"] == "mmcif"
    assert data["validation"]["ok"] is True
    assert [entry["chain_id"] for entry in data["validation"]["chains"]] == [
        "A",
        "B",
    ]

    # validate command supports model/chain selection on multi-model mmCIF.
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(cif),
            "--model",
            "2",
            "--chain",
            "B",
            "-s",
            "G,ccd:SEP",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK" in stdout


def test_multichain_mixed_alias_library_custom_and_rotamers(
    workdir, capsys
):
    custom = write_custom_mylsys(workdir / "custom.json")
    spec = workdir / "mixed.json"
    out = workdir / "mixed.pdb"
    manifest = workdir / "mixed.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": ["A", "N:deamidation", "S:phosphorylation"],
                    "rotamers": {"1": [60.0, -60.0], "2": [60.0]},
                },
                {
                    "chain_id": "B",
                    "residues": ["custom:MYLYS"],
                    "rotamers": {"0": [70.0, -170.0, 60.0, -60.0]},
                },
            ],
            "residue_files": [str(custom)],
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == ""
    assert residue_names(out, "A") == ["ALA", "ASP", "Q3W"]
    assert residue_names(out, "B") == ["DLK"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert [
        entry["kind"] for entry in data["chains"][0]["residues"]
    ] == ["standard", "alias", "library"]
    assert data["chains"][0]["rotamers"] == {
        "1": [60.0, -60.0],
        "2": [60.0],
    }
    assert data["chains"][1]["residues"][0]["kind"] == "custom"
    assert data["chains"][1]["rotamers"] == {
        "0": [70.0, -170.0, 60.0, -60.0]
    }
    assert data["validation"]["ok"] is True
    assert data["catalog"]["custom_keys"] == ["custom:MYLYS"]
    lines = user_lines(out)
    assert all(len(line) <= 80 for line in lines)
    map_content = "".join(
        line[len("USER  Map : "):]
        for line in lines
        if line.startswith("USER  Map : ")
    )
    assert "A:2=N:deamidation(ASP,alias_of=D)" in map_content
    assert "A:3=S:phosphorylation(Q3W,parent=S" in map_content
    assert "B:1=custom:MYLYS(DLK,parent=K,method=custom)" in map_content


def test_single_chain_models_spacing_and_legacy_manifest(workdir, capsys):
    spec = workdir / "models.json"
    out = workdir / "models.pdb"
    manifest = workdir / "models.json.out"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "models": 2,
            "spacing": 3.5,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    assert stderr == (
        "note: --layout/--spacing have no effect for a single-chain build "
        "(they position multiple chains relative to each other)\n"
    )
    structure = parse_structure(out)
    assert [model.id for model in structure.get_models()] == [0, 1]
    assert [chain.id for chain in structure[0]] == ["A"]
    data = json.loads(manifest.read_text(encoding="utf-8"))
    assert data["models"] == 2
    assert data["spacing"] == 3.5
    assert data["format"] == "pdb"
    assert data["input"] == "AK"
    assert data["cap"] == 0
    assert data["secondary_structure"] == "l"
    assert [entry["kind"] for entry in data["residues"]] == [
        "standard",
        "standard",
    ]
    assert data["chains"][0]["chain_id"] == "A"
    assert data["chains"][0]["input"] == "AK"
    assert data["chains"][0]["rotamers"] is None
    assert data["validation"] == {
        "ok": True,
        "errors": 0,
        "warnings": 0,
        "issues": [],
    }
    lines = user_lines(out)
    assert lines[0] == "USER  Residues : A=1A-2K"
    assert "USER  Models : 2 " in lines
    assert all(len(line) <= 80 for line in lines)

    cli_out = workdir / "cli_models.pdb"
    cli_manifest = workdir / "cli_models.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(cli_out),
            "--models",
            "2",
            "--spacing",
            "2.5",
            "--manifest",
            str(cli_manifest),
        ],
        capsys,
    )
    assert code == 0
    cli_data = json.loads(cli_manifest.read_text(encoding="utf-8"))
    assert cli_data["models"] == 2
    assert cli_data["spacing"] == 2.5
    assert [model.id for model in parse_structure(cli_out).get_models()] == [0, 1]

    legacy_out = workdir / "legacy.pdb"
    legacy_manifest = workdir / "legacy.json"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(legacy_out),
            "--manifest",
            str(legacy_manifest),
        ],
        capsys,
    )
    assert code == 0
    legacy_data = json.loads(legacy_manifest.read_text(encoding="utf-8"))
    assert "chains" not in legacy_data
    assert legacy_data["models"] == 1
    assert legacy_data["spacing"] == 10.0
    assert legacy_data["format"] == "pdb"
    assert legacy_data["rotamers"] is None
    assert user_lines(legacy_out)[0] == "USER  Sequence : 1A-2K "


def test_models_spacing_cli_and_spec_errors(workdir, capsys):
    out = workdir / "out.pdb"
    for argv, expected in (
        (
            ["build", "-s", "AK", "-o", str(out), "--models", "0"],
            "models must be an integer >= 1",
        ),
        (
            ["build", "-s", "AK", "-o", str(out), "--models", "abc"],
            "models must be an integer >= 1",
        ),
        (
            ["build", "-s", "AK", "-o", str(out), "--spacing", "-1"],
            "spacing must be a finite real number >= 0",
        ),
        (
            ["build", "-s", "AK", "-o", str(out), "--spacing", "nan"],
            "spacing must be a finite real number >= 0",
        ),
        (
            ["build", "-s", "AK", "-o", str(out), "--spacing", "inf"],
            "spacing must be a finite real number >= 0",
        ),
        (
            ["build", "-s", "AK", "-o", str(out), "--spacing", "abc"],
            "spacing must be a finite real number >= 0",
        ),
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert code == 2
        assert stdout == ""
        assert expected in stderr
        assert "Traceback" not in stderr
        assert not out.exists()

    spec = workdir / "bad.json"
    cases = [
        ({"models": 0}, "'models' must be an integer >= 1, got 0"),
        ({"models": True}, "'models' must be an integer >= 1, got True"),
        ({"models": "2"}, "'models' must be an integer >= 1, got '2'"),
        ({"models": 1.5}, "'models' must be an integer >= 1, got 1.5"),
        ({"spacing": -1}, "'spacing' must be a finite real number >= 0"),
        ({"spacing": True}, "'spacing' must be a finite real number >= 0"),
        ({"spacing": "5"}, "'spacing' must be a finite real number >= 0"),
    ]
    for extra, expected in cases:
        payload = {
            "schema_version": 1,
            "residues": "AK",
            "output": str(out),
        }
        payload.update(extra)
        write_json(spec, payload)
        code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
        assert_clean_error(code, stdout, stderr, "spec file", expected)
        assert not out.exists()


def test_multichain_spec_schema_errors(workdir, capsys):
    out = workdir / "never.pdb"
    cases = [
        (
            {
                "schema_version": 1,
                "residues": "AK",
                "chains": [{"chain_id": "A", "residues": "AK"}],
                "output": str(out),
            },
            "'residues' and 'chains' are mutually exclusive",
        ),
        (
            {"schema_version": 1, "output": str(out)},
            "missing required field 'residues'",
        ),
        (
            {"schema_version": 1, "chains": [], "output": str(out)},
            "'chains' must be a non-empty list",
        ),
        (
            {"schema_version": 1, "chains": "AK", "output": str(out)},
            "'chains' must be a non-empty list",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK"}],
                "cap": 1,
                "output": str(out),
            },
            "'cap' cannot be combined with 'chains'",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK"}],
                "secondary_structure": "a",
                "output": str(out),
            },
            "'secondary_structure' cannot be combined with 'chains'",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK"}],
                "rotamers": {},
                "output": str(out),
            },
            "'rotamers' cannot be combined with 'chains'",
        ),
        (
            {"schema_version": 1, "chains": ["AK"], "output": str(out)},
            "'chains[0]' must be a JSON object",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK", "bogus": 1}],
                "output": str(out),
            },
            "'chains[0]' has unknown field(s): 'bogus'",
        ),
        (
            {"schema_version": 1, "chains": [{"residues": "AK"}], "output": str(out)},
            "missing required field 'chain_id'",
        ),
        (
            {"schema_version": 1, "chains": [{"chain_id": "A"}], "output": str(out)},
            "missing required field 'residues'",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "AB", "residues": "AK"}],
                "output": str(out),
            },
            "single non-whitespace printable ASCII character",
        ),
        (
            {
                "schema_version": 1,
                "chains": [
                    {"chain_id": "A", "residues": "AK"},
                    {"chain_id": "A", "residues": "GS"},
                ],
                "output": str(out),
            },
            "duplicate chain_id 'A'",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": 5}],
                "output": str(out),
            },
            "'chains[0]['residues']' must be a string or a list",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK", "cap": 4}],
                "output": str(out),
            },
            "'chains[0]['cap']' must be an integer in 0..3",
        ),
        (
            {
                "schema_version": 1,
                "chains": [{"chain_id": "A", "residues": "AK", "cap": True}],
                "output": str(out),
            },
            "'chains[0]['cap']' must be an integer in 0..3",
        ),
        (
            {
                "schema_version": 1,
                "chains": [
                    {"chain_id": "A", "residues": "AK", "secondary_structure": 5}
                ],
                "output": str(out),
            },
            "chains[0]['secondary_structure'] must be a preset string",
        ),
        (
            {
                "schema_version": 1,
                "chains": [
                    {
                        "chain_id": "A",
                        "residues": "AK",
                        "rotamers": {"-1": [1.0]},
                    }
                ],
                "output": str(out),
            },
            "invalid residue index key '-1'",
        ),
        (
            {
                "schema_version": 1,
                "chains": [
                    {
                        "chain_id": "A",
                        "residues": "AK",
                        "rotamers": {"1": [60.0]},
                    }
                ],
                "output": str(out),
            },
            "invalid rotamers: rotamers[1] for residue 'K'",
        ),
    ]
    spec = workdir / "bad_chains.json"
    for payload, expected in cases:
        write_json(spec, payload)
        code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
        assert_clean_error(code, stdout, stderr, "spec file", expected)
        assert not out.exists()

    # Chain residue token errors include the chain context prefix.
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [{"chain_id": "A", "residues": ["A", "S:phosphorilation"]}],
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "chains[0] (chain_id='A')",
        "invalid residue token 'S:phosphorilation' at position 2",
        "did you mean 'S:phosphorylation'?",
    )

    # CLI global flags conflict with a spec that defines chains.
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [{"chain_id": "A", "residues": "AK"}],
            "output": str(out),
        },
    )
    rot_file = write_json(workdir / "rot.json", {})
    for flags, expected in (
        (["--cap", "1"], "--cap cannot be used"),
        (["--ss", "a"], "--ss/--secondary-structure cannot be used"),
        (["--rotamers", str(rot_file)], "--rotamers cannot be used"),
    ):
        code, stdout, stderr = run_cli(
            ["build", "--spec", str(spec)] + flags, capsys
        )
        assert_clean_error(code, stdout, stderr, "chains", expected)
        assert not out.exists()


def test_append_multichain_input_chain_selection(workdir, capsys):
    spec = workdir / "multi.json"
    multi = workdir / "multi.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "GS"},
            ],
            "output": str(multi),
        },
    )
    code, stdout, stderr = run_cli(["build", "--spec", str(spec)], capsys)
    assert code == 0
    out = workdir / "extended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(multi),
            "-o",
            str(out),
            "-s",
            "K",
            "--chain",
            "B",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out, "A") == ["ALA", "LYS"]
    assert residue_names(out, "B") == ["GLY", "SER", "LYS"]


# ---------------------------------------------------------------------------
# Append extensions: N terminus and header preservation
# ---------------------------------------------------------------------------


def test_append_terminus_n_standard_header_and_validation(workdir, capsys):
    input_pdb = build_ok(workdir, capsys, "input.pdb", "SG")
    before = parse_structure(input_pdb)
    before_residues = {}
    for residue in before[0]["A"]:
        before_residues[residue.id[1]] = (
            residue.get_resname().strip(),
            atom_coords(residue),
        )
    assert "OXT" in before_residues[2][1]
    header = header_preamble(input_pdb)
    assert any(line.startswith("USER  Sequence") for line in header)

    out = workdir / "n_extended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "A,K",
            "--terminus",
            "n",
            "--validate",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert stdout.strip() == (
        "Prepended 2 residue(s) to N-terminus of chain A (model 0) -> {} "
        "(validation: 0 error(s), 0 warning(s))"
    ).format(out)
    assert residue_names(out) == ["ALA", "LYS", "SER", "GLY"]
    residues = chain_residues(out)
    assert [residue.id[1] for residue in residues] == [-1, 0, 1, 2]
    assert header_preamble(out) == header
    for residue in residues:
        if residue.id[1] in before_residues:
            name, coords = before_residues[residue.id[1]]
            assert residue.get_resname().strip() == name
            coords_close(atom_coords(residue), coords, tolerance=1e-6)
    assert "OXT" in atom_coords(residues[-1])

    # N extension is allowed even when the C terminus is modified.
    modified_c = build_ok(
        workdir, capsys, "modified_c.pdb", "A,S:phosphorylation", "--no-validate"
    )
    out_modified = workdir / "n_on_modified_c.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(modified_c),
            "-o",
            str(out_modified),
            "-s",
            "K",
            "--terminus",
            "N",
        ],
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out_modified) == ["LYS", "ALA", "Q3W"]
    assert [residue.id[1] for residue in chain_residues(out_modified)] == [
        0,
        1,
        2,
    ]

    # --preserve-oxt is ignored for N-terminal extension.
    out_oxt = workdir / "n_oxt.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out_oxt),
            "-s",
            "K",
            "--terminus",
            "N",
            "--no-preserve-oxt",
        ],
        capsys,
    )
    assert code == 0
    assert "OXT" in atom_coords(chain_residues(out_oxt)[-1])


def test_append_terminus_n_library_custom_ccd_and_validate(workdir, capsys):
    input_pdb = build_ok(workdir, capsys, "input.pdb", "AK")
    custom = write_custom_mylsys(workdir / "custom.json")
    out = workdir / "n_extended.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "ccd:SEP,custom:MYLYS,S:phosphorylation",
            "--residue-file",
            str(custom),
            "--terminus",
            "N",
            "--validate",
            "--preserve-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert residue_names(out) == ["SEP", "DLK", "Q3W", "ALA", "LYS"]
    assert [residue.id[1] for residue in chain_residues(out)] == [
        -2,
        -1,
        0,
        1,
        2,
    ]
    code, stdout, stderr = run_cli(
        [
            "validate",
            str(out),
            "-s",
            "ccd:SEP,custom:MYLYS,S:phosphorylation,A,K",
            "--residue-file",
            str(custom),
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    assert "Validation OK: 0 errors, 0 warnings" in stdout


def test_append_terminus_n_restrictions_and_numbering_collision(
    workdir, capsys
):
    out = workdir / "out.pdb"
    capped = build_ok(workdir, capsys, "capped.pdb", "AK", "--cap", "2")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(capped),
            "-o",
            str(out),
            "-s",
            "K",
            "--terminus",
            "N",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "Cannot prepend to a capped N terminus (ACE)",
        "only the 20 standard amino acids can be extended",
    )
    assert not out.exists()

    custom = write_custom_mylsys(workdir / "custom.json")
    modified_first = build_ok(
        workdir,
        capsys,
        "modified_first.pdb",
        "custom:MYLYS,A",
        "--residue-file",
        str(custom),
        "--no-validate",
    )
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(modified_first),
            "-o",
            str(out),
            "-s",
            "K",
            "--terminus",
            "N",
            "--residue-file",
            str(custom),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "cannot prepend to N-terminal modified residue DLK",
        "custom key 'custom:MYLYS'",
        "parent K",
        "only the 20 standard amino acids can be extended",
    )
    assert not out.exists()

    # Numbering collision: prepending 2 residues before residue 1 targets
    # numbers -1 and 0; an existing residue numbered -1 blocks the append
    # before mutation.
    structure, _ = seq2pep("AK", 0, "l")
    residues = list(structure[0]["A"])
    residues[1].id = (" ", -1, " ")
    collision_input = workdir / "collision.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(collision_input))
    original = collision_input.read_text(encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(collision_input),
            "-o",
            str(collision_input),
            "-s",
            "G,G",
            "--terminus",
            "N",
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "Cannot prepend residue number -1", "already uses"
    )
    assert collision_input.read_text(encoding="utf-8") == original


def test_append_header_preservation_default_opt_out_and_mmcif(workdir, capsys):
    body = build_ok(workdir, capsys, "body.pdb", "AK")
    body_only = body_only_pdb(body, workdir / "body_only.pdb")
    header_lines = [
        "HEADER    TEST HEADER\n",
        "REMARK   1 synthetic remark\n",
        "USER  CustomHeader : preserved value\n",
    ]
    input_pdb = write_pdb_with_header(
        workdir / "with_header.pdb", header_lines, body_only
    )
    original_header = header_preamble(input_pdb)
    assert original_header == header_lines

    out = workdir / "out_default.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out), "-s", "K"], capsys
    )
    assert code == 0
    assert stderr == ""
    assert header_preamble(out) == header_lines
    assert residue_names(out) == ["ALA", "LYS", "LYS"]

    out_explicit = workdir / "out_preserve.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out_explicit),
            "-s",
            "K",
            "--preserve-header",
        ],
        capsys,
    )
    assert code == 0
    assert header_preamble(out_explicit) == header_lines

    out_no = workdir / "out_no_header.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out_no),
            "-s",
            "K",
            "--no-preserve-header",
        ],
        capsys,
    )
    assert code == 0
    assert out_no.read_text(encoding="utf-8").startswith("ATOM")
    assert "USER  CustomHeader" not in out_no.read_text(encoding="utf-8")

    inplace = write_pdb_with_header(
        workdir / "inplace.pdb", header_lines, body_only
    )
    code, stdout, stderr = run_cli(
        ["append", "-i", str(inplace), "-o", str(inplace), "-s", "K"], capsys
    )
    assert code == 0
    assert header_preamble(inplace) == header_lines
    assert residue_names(inplace) == ["ALA", "LYS", "LYS"]

    # Input without header produces output without header.
    out_body = workdir / "out_body.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(body_only), "-o", str(out_body), "-s", "K"],
        capsys,
    )
    assert code == 0
    assert out_body.read_text(encoding="utf-8").startswith("ATOM")

    # mmCIF output carries preserved header metadata as #PCHEADER comments.
    out_cif = workdir / "out_cif.cif"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out_cif), "-s", "K"],
        capsys,
    )
    assert code == 0
    cif_text = out_cif.read_text(encoding="utf-8")
    assert cif_text.startswith("#PCHEADER HEADER    TEST HEADER")
    assert "#PCHEADER REMARK   1 synthetic remark" in cif_text
    assert "#PCHEADER USER  CustomHeader : preserved value" in cif_text

    # Preserved input header is not rewritten with new Map/Residues entries
    # when appending a CCD residue.
    out_ccd = workdir / "out_ccd.pdb"
    code, stdout, stderr = run_cli(
        ["append", "-i", str(input_pdb), "-o", str(out_ccd), "-s", "ccd:SEP"]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert header_preamble(out_ccd) == header_lines
    assert residue_names(out_ccd) == ["ALA", "LYS", "SEP"]

    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(workdir / "mutex.pdb"),
            "-s",
            "K",
            "--preserve-header",
            "--no-preserve-header",
        ],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    assert not (workdir / "mutex.pdb").exists()


# ---------------------------------------------------------------------------
# Help, flags and dispatch
# ---------------------------------------------------------------------------


def test_help_lists_new_flags_and_ccd_documentation(capsys):
    expected = {
        "build": [
            "--rotamers",
            "--format",
            "--ccd-cache",
            "--ccd-offline",
            "--models",
            "--spacing",
            "ccd:<ID>",
        ],
        "append": [
            "--rotamers",
            "--format",
            "--ccd-cache",
            "--ccd-offline",
            "--terminus",
            "--preserve-header",
            "--no-preserve-header",
        ],
        "validate": [
            "--ccd-cache",
            "--ccd-offline",
            "--input-format",
        ],
        "list": ["--ccd-cache", "--ccd-offline"],
        "show": ["--ccd-cache", "--ccd-offline", "ccd:<ID>"],
    }
    for subcommand, flags in expected.items():
        code, stdout, stderr = run_cli([subcommand, "--help"], capsys)
        assert code == 0
        assert stderr == ""
        assert "usage: PCcli {}".format(subcommand) in stdout
        for flag in flags:
            assert flag in stdout, (subcommand, flag)

    code, stdout, stderr = run_cli(["build", "-s", "AK", "-o", "x.pdb", "--help"], capsys)
    assert code == 0
    assert "--rotamers" in stdout

    code, stdout, stderr = run_cli(["append", "--help"], capsys)
    assert code == 0
    for flag in ("--insert-after", "--rewrite-header", "--model"):
        assert flag in stdout


def test_list_accepts_ccd_flags_harmlessly(workdir, capsys):
    code, stdout, stderr = run_cli(
        [
            "list",
            "--search",
            "phosphorylation",
            "--format",
            "json",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0
    assert stderr == ""
    payload = json.loads(stdout)
    assert any(entry["key"] == "S:phosphorylation" for entry in payload)


@pytest.mark.parametrize(
    "argv",
    [
        ["build", "-s", "A", "-o", "x.pdb", "--format", "xml"],
        ["build", "-s", "A", "-o", "x.pdb", "--models", "0"],
        ["build", "-s", "A", "-o", "x.pdb", "--spacing", "-1"],
        ["append", "-i", "in.pdb", "-o", "out.pdb", "-s", "A", "--format", "cif"],
        ["append", "-i", "in.pdb", "-o", "out.pdb", "-s", "A", "--terminus", "X"],
        ["validate", "in.pdb", "--input-format", "xml"],
        ["append", "-i", "in.pdb", "-o", "out.pdb", "-s", "A", "--preserve-header", "--no-preserve-header"],
    ],
)
def test_new_usage_errors_exit_2(capsys, argv):
    code, stdout, stderr = run_cli(argv, capsys)
    assert code == 2
    assert stdout == ""
    assert "usage:" in stderr
    assert "Traceback" not in stderr
