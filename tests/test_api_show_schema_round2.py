"""Round-2 regression tests for show, chemistry no-op, I/O, API, CLI and schemas.

Covers:

* truthful rotamer metadata (count/source/explicit dihedrals) for every
  ``PCcli show`` residue kind, with clean error handling;
* chemistry no-op report accuracy (restriction/notes/backend scope);
* rejection of all C1 control characters in preserved PDB/mmCIF headers via
  the I/O helpers and CLI append;
* secondary-structure spec error wording/path context and coordinate-bound
  enforcement in ``build_multi_chain`` (API and CLI, PDB/mmCIF);
* JSON Schema trailing-newline anchoring for job specs, custom residue files
  and manifests, in agreement with the strict loaders.

All temporary files live in an auto-cleaned directory inside ``tests/``.
"""

import json
import tempfile
from pathlib import Path

import numpy as np
import pytest

from PeptideConstructor import PCcli, ResidueCatalog, chemistry, residue_library
from PeptideConstructor import api as api_module
from PeptideConstructor import io as pc_io
from PeptideConstructor.api import build_multi_chain, build_peptide
from PeptideConstructor.cli import list_show as list_show_module
from PeptideConstructor.cli.spec import (
    load_rotamers_file,
    load_stereoisomers_file,
    load_spec,
)

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
SCHEMA_DIR = REPO_ROOT / "PeptideConstructor" / "schemas"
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
        "refs": ["N", "CA", "CB"],
        "length": 1.53,
        "angle": 111.0,
        "dihedral": 122.0,
    },
]
SPEC_PAYLOAD_KEYS = {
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
STANDARD_PAYLOAD_KEYS = {
    "key",
    "kind",
    "pdb_name",
    "chirality",
    "rotamer_count",
    "rotamer_source",
    "rotamer_dihedrals",
}
ALIAS_PAYLOAD_KEYS = STANDARD_PAYLOAD_KEYS | {
    "parent",
    "method",
    "site",
    "equivalent_to",
    "provenance",
    "standard",
}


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
    assert "RuntimeWarning" not in err
    for text in substrings:
        assert text in err, (text, err)


def write_json(path, payload):
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def custom_entry(**extra):
    entry = {
        "pdb_name": "MYR",
        "parent": "K",
        "chirality": "L",
        "atoms": CUSTOM_ATOMS,
    }
    entry.update(extra)
    return entry


def custom_doc(key="MYRES", **entry_extra):
    return {"schema_version": 1, "residues": {key: custom_entry(**entry_extra)}}


def dihedral_lines(stdout):
    return [
        line
        for line in stdout.splitlines()
        if line.startswith("  - ") and "name=" not in line
    ]


# ---------------------------------------------------------------------------
# PCcli show rotamer metadata
# ---------------------------------------------------------------------------


def test_show_rotamer_metadata_standard_alias_and_library(capsys):
    code, stdout, stderr = run_cli(["show", "V", "--json"], capsys)
    assert code == 0 and stderr == ""
    val = json.loads(stdout)
    assert set(val) == STANDARD_PAYLOAD_KEYS
    assert val == {
        "key": "V",
        "kind": "standard",
        "pdb_name": "VAL",
        "chirality": "L",
        "rotamer_count": 2,
        "rotamer_source": "standard",
        "rotamer_dihedrals": [],
    }
    json.dumps(val, allow_nan=False)

    code, stdout, stderr = run_cli(["show", "V"], capsys)
    assert code == 0 and stderr == ""
    lines = stdout.splitlines()
    assert "Key        : V" in lines
    assert "Type       : standard" in lines
    assert "PDB name   : VAL" in lines
    assert "Chirality  : L" in lines
    assert "Rotamers   : 2 (standard)" in lines
    assert dihedral_lines(stdout) == []

    code, stdout, stderr = run_cli(["show", "A", "--json"], capsys)
    assert code == 0 and stderr == ""
    ala = json.loads(stdout)
    assert set(ala) == STANDARD_PAYLOAD_KEYS
    assert ala["rotamer_count"] == 0
    assert ala["rotamer_source"] == "none"
    assert ala["rotamer_dihedrals"] == []
    code, stdout, stderr = run_cli(["show", "A"], capsys)
    assert code == 0 and stderr == ""
    assert "Rotamers   : 0 (none)" in stdout.splitlines()

    for key, pdb_name in (("P", "PRO"), ("ACE", "ACE"), ("NME", "NME")):
        code, stdout, stderr = run_cli(
            ["show", key, "--json"], capsys
        )
        assert code == 0 and stderr == ""
        payload = json.loads(stdout)
        assert set(payload) == STANDARD_PAYLOAD_KEYS
        assert payload["pdb_name"] == pdb_name
        assert payload["rotamer_count"] == 0
        assert payload["rotamer_source"] == "none"
        assert payload["rotamer_dihedrals"] == []

    code, stdout, stderr = run_cli(
        ["show", "N:deamidation", "--json"], capsys
    )
    assert code == 0 and stderr == ""
    alias = json.loads(stdout)
    assert set(alias) == ALIAS_PAYLOAD_KEYS
    assert alias["kind"] == "alias"
    assert alias["equivalent_to"] == "D"
    assert alias["rotamer_count"] == 2
    assert alias["rotamer_source"] == "standard"
    assert alias["rotamer_dihedrals"] == []
    json.dumps(alias, allow_nan=False)

    code, stdout, stderr = run_cli(["show", "N:deamidation"], capsys)
    assert code == 0 and stderr == ""
    lines = stdout.splitlines()
    assert "Type       : alias" in lines
    assert "Rotamers   : 2 (standard)" in lines
    assert dihedral_lines(stdout) == []

    code, stdout, stderr = run_cli(
        ["show", "S:phosphorylation", "--json"], capsys
    )
    assert code == 0 and stderr == ""
    ser = json.loads(stdout)
    assert set(ser) == SPEC_PAYLOAD_KEYS
    assert ser["kind"] == "library"
    assert ser["rotamer_count"] == 1
    assert ser["rotamer_source"] == "parent"
    assert ser["rotamer_dihedrals"] == []
    json.dumps(ser, allow_nan=False)
    code, stdout, stderr = run_cli(
        ["show", "S:phosphorylation"], capsys
    )
    assert code == 0 and stderr == ""
    lines = stdout.splitlines()
    assert "Rotamers   : 1 (parent)" in lines
    assert dihedral_lines(stdout) == []

    code, stdout, stderr = run_cli(
        ["show", "R:citrullination", "--json"], capsys
    )
    assert code == 0 and stderr == ""
    arg = json.loads(stdout)
    assert set(arg) == SPEC_PAYLOAD_KEYS
    assert arg["kind"] == "library"
    assert arg["rotamer_count"] == 6
    assert arg["rotamer_source"] == "parent"
    assert arg["rotamer_dihedrals"] == []
    code, stdout, stderr = run_cli(
        ["show", "R:citrullination"], capsys
    )
    assert code == 0 and stderr == ""
    assert "Rotamers   : 6 (parent)" in stdout.splitlines()
    assert dihedral_lines(stdout) == []


def test_show_rotamer_metadata_custom_and_ccd(workdir, capsys):
    parent_path = write_json(
        workdir / "custom_parent.json", custom_doc()
    )
    code, stdout, stderr = run_cli(
        [
            "show",
            "custom:MYRES",
            "--residue-file",
            str(parent_path),
            "--json",
        ],
        capsys,
    )
    assert code == 0 and stderr == ""
    parent = json.loads(stdout)
    assert set(parent) == SPEC_PAYLOAD_KEYS
    assert parent["kind"] == "custom"
    assert parent["parent"] == "K"
    assert parent["rotamer_count"] == 4
    assert parent["rotamer_source"] == "parent"
    assert parent["rotamer_dihedrals"] == []
    json.dumps(parent, allow_nan=False)
    code, stdout, stderr = run_cli(
        ["show", "custom:MYRES", "--residue-file", str(parent_path)],
        capsys,
    )
    assert code == 0 and stderr == ""
    assert "Rotamers   : 4 (parent)" in stdout.splitlines()
    assert dihedral_lines(stdout) == []

    explicit_path = write_json(
        workdir / "custom_explicit.json",
        custom_doc(rotamer_dihedrals=[["N", "CA", "CB", "CG"]]),
    )
    code, stdout, stderr = run_cli(
        [
            "show",
            "custom:MYRES",
            "--residue-file",
            str(explicit_path),
            "--json",
        ],
        capsys,
    )
    assert code == 0 and stderr == ""
    explicit = json.loads(stdout)
    assert set(explicit) == SPEC_PAYLOAD_KEYS
    assert explicit["rotamer_count"] == 1
    assert explicit["rotamer_source"] == "explicit"
    assert explicit["rotamer_dihedrals"] == [["N", "CA", "CB", "CG"]]
    code, stdout, stderr = run_cli(
        ["show", "custom:MYRES", "--residue-file", str(explicit_path)],
        capsys,
    )
    assert code == 0 and stderr == ""
    assert "Rotamers   : 1 (explicit)" in stdout.splitlines()
    assert dihedral_lines(stdout) == ["  - N, CA, CB, CG"]

    code, stdout, stderr = run_cli(
        ["show", "ccd:SEP", "--json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0 and stderr == ""
    sep = json.loads(stdout)
    assert set(sep) == SPEC_PAYLOAD_KEYS
    assert sep["kind"] == "ccd"
    assert sep["rotamer_count"] == 3
    assert sep["rotamer_source"] == "explicit"
    assert sep["rotamer_dihedrals"] == [
        ["N", "CA", "CB", "OG"],
        ["CA", "CB", "OG", "P"],
        ["CB", "OG", "P", "O1P"],
    ]
    json.dumps(sep, allow_nan=False)
    code, stdout, stderr = run_cli(
        ["show", "ccd:SEP"] + FIXTURE_ARGS, capsys
    )
    assert code == 0 and stderr == ""
    assert "Rotamers   : 3 (explicit)" in stdout.splitlines()
    assert dihedral_lines(stdout) == [
        "  - N, CA, CB, OG",
        "  - CA, CB, OG, P",
        "  - CB, OG, P, O1P",
    ]

    code, stdout, stderr = run_cli(
        ["show", "ccd:HYP", "--json"] + FIXTURE_ARGS, capsys
    )
    assert code == 0 and stderr == ""
    hyp = json.loads(stdout)
    assert set(hyp) == SPEC_PAYLOAD_KEYS
    assert hyp["kind"] == "ccd"
    assert hyp["rotamer_count"] == 0
    assert hyp["rotamer_source"] == "none"
    assert hyp["rotamer_dihedrals"] == []
    json.dumps(hyp, allow_nan=False)
    code, stdout, stderr = run_cli(
        ["show", "ccd:HYP"] + FIXTURE_ARGS, capsys
    )
    assert code == 0 and stderr == ""
    assert "Rotamers   : 0 (none)" in stdout.splitlines()
    assert dihedral_lines(stdout) == []


def test_show_rotamer_metadata_errors_are_clean(
    monkeypatch, capsys, workdir
):
    code, stdout, stderr = run_cli(["show", "ZZZ"], capsys)
    assert_clean_error(
        code, stdout, stderr, "unknown residue key 'ZZZ'"
    )

    def broken_rotamer_count(key, catalog=None):
        raise ValueError("synthetic rotamer lookup failure")

    monkeypatch.setattr(
        list_show_module.rotamers_module,
        "expected_rotamer_count",
        broken_rotamer_count,
    )
    code, stdout, stderr = run_cli(["show", "V"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "could not determine rotamer metadata for residue key 'V'",
        "synthetic rotamer lookup failure",
    )

    # Non-list/tuple rotamer_dihedrals metadata is rejected clearly even if a
    # helper were to return a count.
    class _BadSpec:
        key = "custom:BAD"
        pdb_name = "BAD"
        parent = "A"
        chirality = "L"
        method = "custom"
        site = ""
        equivalent_to = None
        provenance = {}
        atoms = ()
        rotamer_dihedrals = "not-a-list"

    class _BadCatalog:
        def resolve_key(self, key):
            return ("spec", _BadSpec())

        def is_custom_key(self, key):
            return True

        def is_alias_key(self, key):
            return False

        def pdb_name_for_key(self, key):
            return "BAD"

        def chirality_for_key(self, key):
            return "L"

    monkeypatch.setattr(
        list_show_module.rotamers_module,
        "expected_rotamer_count",
        lambda key, catalog=None: 1,
    )
    monkeypatch.setattr(
        list_show_module,
        "_call_catalog_for_command",
        lambda args, force_ccd: _BadCatalog(),
    )
    monkeypatch.setattr(
        list_show_module, "_call_metadata_index", lambda catalog: {}
    )
    monkeypatch.setattr(
        list_show_module, "_call_is_custom_key", lambda catalog, key: True
    )
    monkeypatch.setattr(
        list_show_module, "_call_is_alias_key", lambda catalog, key: False
    )
    code, stdout, stderr = run_cli(["show", "custom:BAD"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "could not determine rotamer metadata for residue key 'custom:BAD'",
        "invalid rotamer_dihedrals type str",
    )


def test_show_library_data_load_errors_propagate_cleanly(
    workdir, monkeypatch, capsys
):
    original_data_path = residue_library.DATA_PATH
    corrupt_path = workdir / "corrupt_residue_library.json"
    corrupt_path.write_text(
        '{"schema_version": 1, "parents": ', encoding="utf-8"
    )
    missing_path = workdir / "missing_residue_library.json"
    cases = (
        (corrupt_path, "Could not read residue library data from"),
        (missing_path, "Residue library data file not found at"),
    )
    for data_path, expected in cases:
        monkeypatch.setattr(residue_library, "DATA_PATH", data_path)
        for key in ("S:phosphorylation", "ZZZ", "custom:NOPE"):
            code, stdout, stderr = run_cli(
                ["show", key, "--json"], capsys
            )
            assert_clean_error(
                code,
                stdout,
                stderr,
                expected,
                str(data_path),
            )
            assert "unknown residue key" not in stderr.lower()
            assert "invalid residue key" not in stderr.lower()
            assert "--residue-file" not in stderr
            assert "Traceback" not in stderr

    # Restoring the real data path keeps genuine unknown-key diagnostics
    # (unknown-key wording, suggestions and custom-residue hint) intact.
    monkeypatch.setattr(residue_library, "DATA_PATH", original_data_path)
    code, stdout, stderr = run_cli(
        ["show", "S:phosphorilation"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'S:phosphorilation'",
        "did you mean 'S:phosphorylation'?",
    )
    code, stdout, stderr = run_cli(
        ["show", "custom:NOPE"], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'custom:NOPE'",
        "custom residues must be defined in a file passed with --residue-file",
    )
    code, stdout, stderr = run_cli(["show", "ZZZ"], capsys)
    assert_clean_error(
        code,
        stdout,
        stderr,
        "unknown residue key 'ZZZ'",
    )
    assert "Residue library data" not in stderr
    assert "Could not read residue library data" not in stderr


# ---------------------------------------------------------------------------
# Chemistry no-op report accuracy
# ---------------------------------------------------------------------------


def _residue_snapshot(structure):
    return [
        (
            model.id,
            chain.id,
            residue.id,
            residue.get_resname(),
            [
                (
                    atom.get_name(),
                    tuple(float(value) for value in atom.get_coord()),
                )
                for atom in residue.get_atoms()
            ],
        )
        for model in structure.get_models()
        for chain in model.get_chains()
        for residue in chain.get_residues()
    ]


def test_chemistry_noop_report_accuracy_and_scope(capsys):
    structure = build_peptide("AK")
    snapshot = _residue_snapshot(structure)
    new_structure, report = chemistry.postprocess_structure_with_report(
        structure, add_hydrogens=False, optimize=False
    )
    assert new_structure is not structure
    assert _residue_snapshot(new_structure) == snapshot
    assert _residue_snapshot(structure) == snapshot
    assert report["backend"] == "rdkit"
    assert report["rdkit_version"] is None
    assert report["add_hydrogens"] is False
    assert report["optimize"] is False
    assert report["force_field"] == "MMFF94"
    assert report["max_iters"] is None
    assert report["hydrogens_added"] == 0
    assert report["restriction"] == (
        "none (no-op: standard-chain restriction not applied)"
    )
    assert "selected standard 20-amino-acid chain only" not in report[
        "restriction"
    ]
    assert "No-op chemistry request" in report["notes"]
    assert "without importing RDKit" in report["notes"]
    assert "requested/default backend" in report["notes"]
    assert "rdkit_version" in report["notes"]
    assert isinstance(report["restriction"], str)
    json.dumps(report, allow_nan=False)

    # No-op still resolves the selected model/chain scope, including the
    # multi-chain requirement for an explicit chain_id.
    multi = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "A"},
            {"chain_id": "B", "sequence": "G"},
        ]
    )
    multi_snapshot = _residue_snapshot(multi)
    with pytest.raises(ValueError, match="multiple chains"):
        chemistry.postprocess_structure_with_report(
            multi, add_hydrogens=False, optimize=False
        )
    selected, selected_report = chemistry.postprocess_structure_with_report(
        multi,
        add_hydrogens=False,
        optimize=False,
        chain_id="B",
    )
    assert _residue_snapshot(selected) == multi_snapshot
    assert _residue_snapshot(multi) == multi_snapshot
    assert selected_report["chain_id"] == "B"
    assert selected_report["model_id"] == 0
    assert selected_report["restriction"] == (
        "none (no-op: standard-chain restriction not applied)"
    )

    # Standard-chain restrictions are not enforced on the no-op path: caps
    # and non-standard residues are accepted and counted.
    capped = build_peptide("A", cap=1)
    capped_snapshot = _residue_snapshot(capped)
    capped_copy, capped_report = chemistry.postprocess_structure_with_report(
        capped, add_hydrogens=False, optimize=False
    )
    assert _residue_snapshot(capped_copy) == capped_snapshot
    assert _residue_snapshot(capped) == capped_snapshot
    assert capped_report["residue_count"] == 3
    assert capped_report["restriction"] == (
        "none (no-op: standard-chain restriction not applied)"
    )

    # Active report restriction wording is unchanged.
    if chemistry.rdkit_available():
        active_structure, active_report = (
            chemistry.postprocess_structure_with_report(
                structure,
                add_hydrogens=True,
                optimize=False,
                force_field="MMFF94",
                max_iters=200,
                model_id=0,
                chain_id="A",
            )
        )
        assert _residue_snapshot(structure) == snapshot
        assert active_structure is not structure
        assert active_report["restriction"] == (
            "selected standard 20-amino-acid chain only; no caps, hetero, "
            "modified/library/CCD/custom residues or input hydrogens"
        )
        assert active_report["backend"] == "rdkit"
        assert isinstance(active_report["rdkit_version"], str)
        json.dumps(active_report, allow_nan=False)


# ---------------------------------------------------------------------------
# C1 control characters in preserved headers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "character",
    [
        "\x01",
        "\x7f",
        "\u0080",
        "\u0081",
        "\u0085",
        "\u009f",
        "\u2028",
        "\u2029",
    ],
)
def test_io_header_lines_reject_c0_del_c1_and_line_separators(character):
    structure = build_peptide("AG")
    header = ["REMARK   1 BAD {} CHAR\n".format(character)]
    for format_name in ("pdb", "mmcif"):
        with pytest.raises(ValueError, match="header_lines") as excinfo:
            pc_io.structure_to_text(
                structure, format_name, header_lines=header
            )
        message = str(excinfo.value)
        assert (
            "control characters" in message
            or "Unicode line separators" in message
        )


def test_io_header_lines_allow_tab_and_non_control_unicode(workdir):
    structure = build_peptide("AG")
    header = ["REMARK   1\tTAB\t\u00b5na\u00efve \u03a9\n"]
    pdb_text = pc_io.structure_to_text(
        structure, "pdb", header_lines=header
    )
    assert pdb_text.startswith(header[0])
    cif_text = pc_io.structure_to_text(
        structure, "mmcif", header_lines=header
    )
    assert cif_text.startswith("#PCHEADER " + header[0])
    path = workdir / "unicode_header.cif"
    path.write_text(cif_text, encoding="utf-8")
    assert pc_io.read_structure_header_lines(path) == header


@pytest.mark.parametrize(
    "character",
    ["\u0080", "\u0081", "\u009f", "\x01", "\u0085", "\u2028"],
)
def test_cli_append_preserve_header_rejects_c1_without_touching_output(
    workdir, capsys, character
):
    body = pc_io.structure_to_text(build_peptide("A"), "pdb")
    header_line = "REMARK   1 BAD {} CHAR\n".format(character)
    input_path = workdir / "input.pdb"
    input_path.write_text(header_line + body, encoding="utf-8")

    # Reading returns the raw header line verbatim; re-serializing it (as
    # append --preserve-header does) rejects it cleanly.
    preserved = pc_io.read_pdb_header_lines(input_path)
    assert header_line in preserved
    with pytest.raises(ValueError, match="header_lines"):
        pc_io.structure_to_text(
            build_peptide("A"), "pdb", header_lines=preserved
        )

    output_path = workdir / "out.pdb"
    output_path.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_path),
            "-o",
            str(output_path),
            "-s",
            "G",
            "--preserve-header",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "header_lines[0]",
        "control characters",
    )
    assert output_path.read_text(encoding="utf-8") == "SENTINEL"


def test_cli_append_preserve_header_allows_tab_and_unicode(
    workdir, capsys
):
    body = pc_io.structure_to_text(build_peptide("A"), "pdb")
    header_line = "REMARK   1\tTAB\t\u00b5na\u00efve \u03a9\n"
    input_path = workdir / "input_unicode.pdb"
    input_path.write_text(header_line + body, encoding="utf-8")
    output_path = workdir / "out_unicode.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_path),
            "-o",
            str(output_path),
            "-s",
            "G",
            "--preserve-header",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    preserved = pc_io.read_pdb_header_lines(output_path)
    assert header_line in preserved


# ---------------------------------------------------------------------------
# Secondary-structure/error wording
# ---------------------------------------------------------------------------


def test_spec_secondary_structure_error_wording_and_path_context(
    workdir, capsys
):
    out = workdir / "out.pdb"
    manifest = workdir / "out.manifest.json"
    out.write_text("SENTINEL", encoding="utf-8")

    def run_spec(doc):
        spec = write_json(workdir / "spec.json", doc)
        code, stdout, stderr = run_cli(
            ["build", "--spec", str(spec)], capsys
        )
        return spec, code, stdout, stderr

    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "residues": "AK",
            "secondary_structure": ["a"],
            "output": str(out),
            "manifest": str(manifest),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid secondary_structure",
        "secondary_structure must contain one entry per input residue: "
        "expected 2, got 1",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()

    # Single-chain models>1 path carries the same spec path context.
    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "residues": "AK",
            "secondary_structure": ["a"],
            "models": 2,
            "output": str(out),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid secondary_structure",
        "expected 2, got 1",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"

    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": ["a"],
                }
            ],
            "output": str(out),
            "manifest": str(manifest),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "chains[0] (chain_id='A'): invalid secondary_structure: "
        "secondary_structure must contain one entry per input residue: "
        "expected 2, got 1",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()

    # Top-level invalid preset: field path and allowed presets appear once.
    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "residues": "AK",
            "secondary_structure": "alpha",
            "output": str(out),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid secondary_structure: 'secondary_structure' must be one "
        "of 'l', 'a', 'b', 'la' or 'lb', got 'alpha'",
    )
    assert stderr.count("must be one of") == 1
    assert "ss must be one of" not in stderr
    assert out.read_text(encoding="utf-8") == "SENTINEL"

    # Chain invalid preset: clean field path without malformed nested quotes.
    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": "alpha",
                }
            ],
            "output": str(out),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid secondary_structure: "
        "chains[0]['secondary_structure'] must be one of 'l', 'a', 'b', "
        "'la' or 'lb', got 'alpha'",
    )
    assert stderr.count("must be one of") == 1
    assert "'chains[0]['secondary_structure']'" not in stderr
    assert "ss must be one of" not in stderr

    # Chain list entry preset and type errors keep a clean field path.
    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": ["a", "z"],
                }
            ],
            "output": str(out),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "invalid secondary_structure: "
        "chains[0]['secondary_structure'][1] must be one of 'l', 'a', "
        "'b', 'la' or 'lb', got 'z'",
    )
    assert stderr.count("must be one of") == 1

    spec, code, stdout, stderr = run_spec(
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": 5,
                }
            ],
            "output": str(out),
        }
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "chains[0]['secondary_structure'] must be a preset string",
    )
    assert "'chains[0]['secondary_structure']'" not in stderr

    # Valid preset pairs/lists still build and round-trip through manifests.
    valid_out = workdir / "valid_out.pdb"
    valid_manifest = workdir / "valid_manifest.json"
    valid_spec = write_json(
        workdir / "valid_spec.json",
        {
            "schema_version": 1,
            "residues": "AK",
            "secondary_structure": ["a", [-60, -50]],
            "output": str(valid_out),
            "manifest": str(valid_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(valid_spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    data = json.loads(valid_manifest.read_text(encoding="utf-8"))
    assert data["secondary_structure"] == ["a", [-60, -50]]

    valid_chain_out = workdir / "valid_chain.pdb"
    valid_chain_manifest = workdir / "valid_chain_manifest.json"
    valid_chain_spec = write_json(
        workdir / "valid_chain_spec.json",
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": "a",
                }
            ],
            "output": str(valid_chain_out),
            "manifest": str(valid_chain_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(valid_chain_spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    chain_manifest = json.loads(
        valid_chain_manifest.read_text(encoding="utf-8")
    )
    assert chain_manifest["chains"][0]["secondary_structure"] == "a"


# ---------------------------------------------------------------------------
# Final coordinate bound in build_multi_chain / CLI
# ---------------------------------------------------------------------------


def _all_coords(structure):
    return [
        float(value)
        for model in structure.get_models()
        for chain in model.get_chains()
        for residue in chain.get_residues()
        for atom in residue.get_atoms()
        for value in atom.get_coord()
    ]


def test_build_multi_chain_final_coordinate_bound_api():
    chains = [
        {"chain_id": "A", "sequence": "AK"},
        {"chain_id": "B", "sequence": "AK"},
    ]
    with pytest.raises(ValueError) as excinfo:
        build_multi_chain(chains, spacing=1_000_000.0)
    message = str(excinfo.value)
    for fragment in (
        "Final coordinate bound exceeded",
        "chain 'B'",
        "model 0",
        "residue 'ALA'",
        "atom ",
        "coordinate x=",
        "1000000",
        "MAX_COORDINATE_MAGNITUDE",
        "reduce spacing/offset",
    ):
        assert fragment in message, (fragment, message)

    for offset, chain_id in (
        ([1_000_000.0, 0.0, 0.0], "A"),
        ([-1_000_000.0, 0.0, 0.0], "A"),
        ([999_998.0, 0.0, 0.0], "A"),
        ([-999_999.6, 0.0, 0.0], "A"),
    ):
        with pytest.raises(ValueError) as excinfo:
            build_multi_chain(
                [
                    {
                        "chain_id": chain_id,
                        "sequence": "A",
                        "offset": offset,
                    }
                ]
            )
        message = str(excinfo.value)
        assert "Final coordinate bound exceeded" in message
        assert "chain {!r}".format(chain_id) in message
        assert "coordinate x=" in message
        assert "1000000" in message

    # Values near the boundary that keep every coordinate within the limit
    # are accepted.
    for offset in ([999_997.0, 0.0, 0.0], [-999_999.0, 0.0, 0.0]):
        structure = build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "offset": offset}]
        )
        coords = _all_coords(structure)
        assert all(np.isfinite(coords))
        assert max(abs(value) for value in coords) <= 1_000_000.0

    # Normal spacing/offset and spacing=9999 (within the API limit) remain
    # unaffected by the final-coordinate bound.
    normal = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "A"},
            {"chain_id": "B", "sequence": "A", "offset": [1.0, 2.0, 3.0]},
        ],
        spacing=10.0,
    )
    assert all(abs(value) <= 1_000_000.0 for value in _all_coords(normal))

    spacing_9999 = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "A"},
            {"chain_id": "B", "sequence": "A"},
        ],
        spacing=9999.0,
    )
    coords_9999 = _all_coords(spacing_9999)
    assert all(np.isfinite(coords_9999))
    assert all(abs(value) <= 1_000_000.0 for value in coords_9999)
    with pytest.raises(ValueError, match="PDB"):
        pc_io.structure_to_text(spacing_9999, "pdb")
    assert "ATOM" in pc_io.structure_to_text(spacing_9999, "mmcif")

    # Non-finite final coordinates are rejected by the same validation.
    broken = build_peptide("A")
    broken[0]["A"][(" ", 1, " ")]["CA"].set_coord(
        np.array([np.nan, 0.0, 0.0])
    )
    with pytest.raises(ValueError) as excinfo:
        api_module._validate_final_coordinates(broken)
    message = str(excinfo.value)
    assert "not finite" in message
    assert "coordinate x=nan" in message
    assert "1000000" in message


@pytest.mark.parametrize("format_name", ["pdb", "mmcif"])
def test_cli_build_coordinate_bound_fails_cleanly_both_formats(
    workdir, capsys, format_name
):
    out = workdir / "out.{}".format(format_name)
    out.write_text("SENTINEL", encoding="utf-8")
    manifest = workdir / "out.manifest.json"
    spec = write_json(
        workdir / "spec.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "AK"},
            ],
            "spacing": 1_000_000,
            "format": format_name,
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "Final coordinate bound exceeded",
        "chain 'B'",
        "residue 'ALA'",
        "atom ",
        "coordinate x=",
        "1000000",
        "MAX_COORDINATE_MAGNITUDE",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()


def test_cli_build_9999_spacing_pdb_error_mmcif_ok(workdir, capsys):
    pdb_out = workdir / "spacing9999.pdb"
    pdb_out.write_text("SENTINEL", encoding="utf-8")
    pdb_manifest = workdir / "spacing9999.manifest.json"
    pdb_spec = write_json(
        workdir / "spacing9999_pdb.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 9999,
            "output": str(pdb_out),
            "manifest": str(pdb_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(pdb_spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "could not serialize PDB output",
        "coordinate x=",
        "chain='B'",
        "%8.3f",
        "mmCIF output or a smaller spacing/offset",
    )
    assert pdb_out.read_text(encoding="utf-8") == "SENTINEL"
    assert not pdb_manifest.exists()

    cif_out = workdir / "spacing9999.cif"
    cif_manifest = workdir / "spacing9999_cif.manifest.json"
    cif_spec = write_json(
        workdir / "spacing9999_cif.json",
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "A"},
                {"chain_id": "B", "residues": "A"},
            ],
            "spacing": 9999,
            "format": "mmcif",
            "output": str(cif_out),
            "manifest": str(cif_manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(cif_spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    assert cif_out.exists()
    assert cif_manifest.exists()
    parsed = pc_io.parse_structure(str(cif_out))
    b_x = [
        float(atom.coord[0])
        for residue in parsed[0]["B"]
        for atom in residue.get_unpacked_list()
    ]
    assert max(b_x) > 10000.0
    assert max(abs(value) for value in _all_coords(parsed)) <= 1_000_000.0


def test_cli_build_offset_coordinate_bound_fails_cleanly(workdir, capsys):
    out = workdir / "offset_out.cif"
    out.write_text("SENTINEL", encoding="utf-8")
    manifest = workdir / "offset_manifest.json"
    spec = write_json(
        workdir / "offset_spec.json",
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "A",
                    "offset": [1_000_000.0, 0.0, 0.0],
                }
            ],
            "format": "mmcif",
            "output": str(out),
            "manifest": str(manifest),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(spec),
        "Final coordinate bound exceeded",
        "chain 'A'",
        "coordinate x=",
        "1000000",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()

    # Single-chain multi-model builds and normal offsets still work.
    good_out = workdir / "good_models.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "A",
            "--models",
            "2",
            "-o",
            str(good_out),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert good_out.exists()


# ---------------------------------------------------------------------------
# JSON Schema trailing-newline anchoring and loader agreement
# ---------------------------------------------------------------------------


def _load_schema(name):
    jsonschema = pytest.importorskip("jsonschema")
    document = json.loads(
        (SCHEMA_DIR / name).read_text(encoding="utf-8")
    )
    jsonschema.Draft202012Validator.check_schema(document)
    return jsonschema, document


def test_job_spec_schema_newline_anchoring_and_loader_agreement(workdir):
    jsonschema, schema = _load_schema("job_spec.schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    base = {
        "schema_version": 1,
        "chains": [{"chain_id": "A", "residues": "AK"}],
        "output": "out.pdb",
    }
    assert validator.is_valid(base)
    for bad_chain_id in ("A\n", "A\r", "A\u2028", "A\u2029"):
        document = {
            "schema_version": 1,
            "chains": [{"chain_id": bad_chain_id, "residues": "AK"}],
            "output": "out.pdb",
        }
        assert not validator.is_valid(document), repr(bad_chain_id)
    for bad_key in ("0\n", "0\r", "0\u2028", "0\u2029"):
        assert not validator.is_valid(
            {
                "schema_version": 1,
                "residues": "AK",
                "rotamers": {bad_key: [60.0]},
            }
        ), repr(bad_key)
        assert not validator.is_valid(
            {
                "schema_version": 1,
                "residues": "AK",
                "stereoisomers": {bad_key: "default"},
            }
        ), repr(bad_key)
    assert validator.is_valid(
        {
            "schema_version": 1,
            "residues": "AK",
            "rotamers": {"0": [60.0]},
            "stereoisomers": {"0": "default"},
        }
    )
    # Layout and force_field intentionally accept surrounding whitespace,
    # including newlines, because the loader strips them.
    whitespace_spec = {
        "schema_version": 1,
        "residues": "AK",
        "layout": "  X\t",
        "chemistry": {
            "add_hydrogens": True,
            "force_field": " mmff94 ",
        },
    }
    assert validator.is_valid(whitespace_spec)

    def load_spec_doc(document):
        path = write_json(workdir / "spec.json", document)
        return load_spec(str(path))

    loaded = load_spec_doc(base)
    assert loaded["chains"][0]["chain_id"] == "A"
    normalized = load_spec_doc(whitespace_spec)
    assert normalized["layout"] == "x"
    assert normalized["chemistry"]["force_field"] == "MMFF94"

    for bad_chain_id in ("A\n", "A\r", "A\u2028"):
        with pytest.raises(Exception) as excinfo:
            load_spec_doc(
                {
                    "schema_version": 1,
                    "chains": [
                        {"chain_id": bad_chain_id, "residues": "AK"}
                    ],
                    "output": "out.pdb",
                }
            )
        assert "single non-whitespace printable ASCII" in str(
            excinfo.value
        )
    for bad_key in ("0\n", "0\r", "0\u2028"):
        with pytest.raises(Exception) as excinfo:
            load_spec_doc(
                {
                    "schema_version": 1,
                    "residues": "AK",
                    "rotamers": {bad_key: [60.0]},
                }
            )
        assert "invalid residue index key" in str(excinfo.value)
        with pytest.raises(Exception) as excinfo:
            load_spec_doc(
                {
                    "schema_version": 1,
                    "residues": "AK",
                    "stereoisomers": {bad_key: "default"},
                }
            )
        assert "invalid residue index key" in str(excinfo.value)


def test_custom_residue_schema_newline_anchoring_and_loader_agreement(
    workdir,
):
    jsonschema, schema = _load_schema("custom_residues.schema.json")
    validator = jsonschema.Draft202012Validator(schema)

    valid_documents = [
        custom_doc(),
        custom_doc(key="custom:MYRES"),
        custom_doc(key="my-res_1"),
        custom_doc(key="custom:my-res_1"),
        custom_doc(pdb_name="Q5C"),
        custom_doc(pdb_name="R5C"),
        custom_doc(parent="a", chirality="D"),
        custom_doc(method="my-method_1.2+"),
        custom_doc(site=""),
        custom_doc(site="OG1"),
        custom_doc(rotamer_dihedrals=[["N", "CA", "CB", "CG"]]),
    ]
    for document in valid_documents:
        assert validator.is_valid(document), document

    # Schema rejects trailing newline/CR/line separators for every strict
    # anchored field; the catalog loader rejects the same documents.
    bad_documents = [
        custom_doc(key="MYRES\n"),
        custom_doc(key="custom:MYRES\n"),
        custom_doc(key="MYRES\r"),
        custom_doc(key="MYRES\u2028"),
        {"schema_version": 1, "residues": {"MYRES\n": custom_entry()}},
        {"schema_version": 1, "residues": {"MYRES": custom_entry(key="MYRES\n")}},
        custom_doc(pdb_name="MYR\n"),
        custom_doc(pdb_name="MYR\r"),
        custom_doc(pdb_name="Q5C\n"),
        custom_doc(parent="K\n"),
        custom_doc(parent="k\n", chirality="D"),
        custom_doc(method="x\n"),
        custom_doc(method="\n"),
        custom_doc(site="\n"),
        custom_doc(site="x\n"),
        custom_doc(site="x\r"),
        custom_doc(site="x\u2028"),
        custom_doc(
            atoms=[
                {
                    "name": "CB\n",
                    "element": "C",
                    "refs": ["N", "CA", "C"],
                    "length": 1.53,
                    "angle": 111.0,
                    "dihedral": 122.0,
                }
            ]
        ),
        custom_doc(
            atoms=[
                {
                    "name": "CB",
                    "element": "C",
                    "refs": ["N\n", "CA", "C"],
                    "length": 1.53,
                    "angle": 111.0,
                    "dihedral": 122.0,
                }
            ]
        ),
        custom_doc(rotamer_dihedrals=[["N\n", "CA", "CB", "CG"]]),
    ]
    for index, document in enumerate(bad_documents):
        assert not validator.is_valid(document), (index, document)
        path = write_json(
            workdir / "bad_custom_{}.json".format(index), document
        )
        with pytest.raises(Exception) as excinfo:
            ResidueCatalog.from_files([str(path)])
        assert str(excinfo.value), (index, document)

    # Loader accepts representative schema-valid documents.
    for index, document in enumerate(valid_documents):
        path = write_json(
            workdir / "good_custom_{}.json".format(index), document
        )
        catalog = ResidueCatalog.from_files([str(path)])
        assert catalog.catalog_info()["custom_count"] == 1


def test_manifest_schema_newline_anchoring_and_real_manifests(
    workdir, capsys
):
    jsonschema, schema = _load_schema("manifest.schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    out = workdir / "multi.pdb"
    manifest_path = workdir / "multi.manifest.json"
    spec = write_json(
        workdir / "multi_spec.json",
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "K",
                    "rotamers": {"0": [60.0, 180.0, -60.0, 120.0]},
                },
                {
                    "chain_id": "B",
                    "residues": ["P:hydroxylation"],
                    "stereoisomers": {"0": "alternate"},
                },
            ],
            "output": str(out),
            "manifest": str(manifest_path),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    errors = sorted(
        validator.iter_errors(manifest), key=lambda error: list(error.path)
    )
    assert not errors, (errors[0].message, list(errors[0].path))

    bad_chain = json.loads(json.dumps(manifest))
    bad_chain["chains"][0]["chain_id"] = "A\n"
    assert not validator.is_valid(bad_chain)

    bad_rotamers = json.loads(json.dumps(manifest))
    bad_rotamers["rotamers"] = {
        "0\n": [60.0, 180.0, -60.0, 120.0]
    }
    assert not validator.is_valid(bad_rotamers)

    bad_stereoisomers = json.loads(json.dumps(manifest))
    bad_stereoisomers["stereoisomers"] = {"0\n": "default"}
    assert not validator.is_valid(bad_stereoisomers)

    good_rotamers = json.loads(json.dumps(manifest))
    good_rotamers["rotamers"] = {"0": [60.0, 180.0, -60.0, 120.0]}
    good_rotamers["stereoisomers"] = {"0": "default"}
    assert validator.is_valid(good_rotamers)


def test_standalone_mapping_schemas_newline_anchoring_and_loader_agreement(
    workdir,
):
    cases = (
        (
            "rotamers.schema.json",
            load_rotamers_file,
            {"0": [60.0], "12": [1.0, 2.0]},
            [60.0],
            {"01": [60.0], "-1": [60.0]},
        ),
        (
            "stereoisomers.schema.json",
            load_stereoisomers_file,
            {"0": "default", "12": "alternate"},
            "default",
            {"01": "default", "-1": "default"},
        ),
    )
    for schema_name, loader, good_mapping, value, invalid_keys in cases:
        jsonschema, schema = _load_schema(schema_name)
        validator = jsonschema.Draft202012Validator(schema)
        assert validator.is_valid(good_mapping), good_mapping
        # Existing canonical-key rules still reject leading zeros/negatives.
        for invalid_key, invalid_value in invalid_keys.items():
            assert not validator.is_valid(
                {invalid_key: invalid_value}
            ), invalid_key

        good_path = write_json(
            workdir / "good_{}".format(schema_name), good_mapping
        )
        loaded = loader(str(good_path))
        assert all(isinstance(key, int) for key in loaded)
        assert set(loaded) == {0, 12}

        for index, bad_key in enumerate(("0\n", "0\r", "0\u2028", "0\u2029")):
            bad_mapping = {bad_key: value}
            assert not validator.is_valid(bad_mapping), repr(bad_key)
            bad_path = write_json(
                workdir / "bad_{}_{}.json".format(schema_name, index),
                bad_mapping,
            )
            with pytest.raises(Exception) as excinfo:
                loader(str(bad_path))
            assert "invalid residue index key" in str(excinfo.value)
