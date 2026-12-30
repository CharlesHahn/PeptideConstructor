"""Round-2 regression tests for CLI headers, coordinate bounds, chemistry
no-op/max_iters handling, multi-chain header rewrite, spec consistency and
structure IO error/encoding policies.

All temporary files are created in an auto-cleaned directory inside ``tests``.
"""

import json
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pytest

from PeptideConstructor import PCcli, chemistry
from PeptideConstructor import io as pc_io
from PeptideConstructor.api import build_multi_chain, build_peptide
from PeptideConstructor.cli import build as cli_build
from PeptideConstructor.cli.headers import (
    build_pdb_header,
    is_generated_user_line,
)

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


def header_lines(path):
    return [
        line.rstrip("\r\n")
        for line in pc_io.read_pdb_header_lines(str(path))
    ]


def parse_structure(path):
    return pc_io.parse_structure(str(path))


# ---------------------------------------------------------------------------
# Standard-only USER Sequence wrapping
# ---------------------------------------------------------------------------


def test_standard_only_user_sequence_wraps_all_lengths(workdir, capsys):
    expected_line_counts = {18: 1, 19: 2, 25: 2, 80: 6}
    for length, expected_count in expected_line_counts.items():
        out = workdir / "sequence_{}.pdb".format(length)
        code, stdout, stderr = run_cli(
            ["build", "-s", "A" * length, "-o", str(out), "--no-validate"],
            capsys,
        )
        assert code == 0, stderr
        assert stderr == ""
        lines = header_lines(out)
        sequence_lines = [
            line
            for line in lines
            if line.startswith("USER  Sequence : ")
        ]
        assert len(sequence_lines) == expected_count, (length, sequence_lines)
        assert all(len(line) <= 80 for line in lines)
        content = "".join(
            line[len("USER  Sequence : "):] for line in sequence_lines
        )
        expected_content = (
            "-".join("{}{}".format(index, "A") for index in range(1, length + 1))
            + " "
        )
        assert content == expected_content
        assert sequence_lines[-1].endswith(" ")
        assert any(
            line.startswith("USER  generated at ") for line in lines
        )
    eighteen = workdir / "sequence_18.pdb"
    first_line = header_lines(eighteen)[0]
    assert first_line == (
        "USER  Sequence : "
        + "-".join("{}A".format(index) for index in range(1, 19))
        + " "
    )
    assert len(first_line) == 80


def test_short_standard_header_remains_byte_identical():
    text = build_pdb_header(True, ["A", "K"], [], 0)
    first, second = text.splitlines()
    assert first == "USER  Sequence : 1A-2K "
    assert second.startswith("USER  generated at ")


def test_multichain_header_lines_stay_within_80_columns(workdir, capsys):
    spec = workdir / "long_multi.json"
    out = workdir / "long_multi.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "S:phosphorylation,G,S:phosphorylation,"
                    "S:phosphorylation,S:phosphorylation,S:phosphorylation,"
                    "S:phosphorylation,S:phosphorylation",
                    "cap": 2,
                },
                {
                    "chain_id": "B",
                    "residues": "S:phosphorylation,S:phosphorylation,"
                    "S:phosphorylation,S:phosphorylation,S:phosphorylation,"
                    "S:phosphorylation,S:phosphorylation,G",
                },
            ],
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--no-validate"], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    lines = header_lines(out)
    assert all(len(line) <= 80 for line in lines)
    assert parse_structure(out) is not None


# ---------------------------------------------------------------------------
# Coordinate bounds and serialization validation
# ---------------------------------------------------------------------------


def test_multi_chain_coordinate_bounds_api():
    chains = [
        {"chain_id": "A", "sequence": "AK"},
        {"chain_id": "B", "sequence": "AK"},
    ]
    normal = build_multi_chain(chains, spacing=10.0)
    assert len(normal) == 1
    with pytest.raises(ValueError, match="spacing") as excinfo:
        build_multi_chain(chains, spacing=1_000_001.0)
    assert "1000000" in str(excinfo.value)
    for bad_spacing in (1e308, float("nan"), float("inf"), -1.0):
        with pytest.raises(ValueError, match="spacing"):
            build_multi_chain(chains, spacing=bad_spacing)
    with pytest.raises(ValueError, match="offset") as excinfo:
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "offset": [1e308, 0, 0]}]
        )
    assert "1000000" in str(excinfo.value)
    with pytest.raises(ValueError, match="offset"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "offset": [0, 1_000_001, 0]}]
        )

    standalone = build_peptide("A")
    offset = build_multi_chain(
        [{"chain_id": "A", "sequence": "A", "offset": [50.0, -2.0, 3.0]}],
        layout=" ORIGIN ",
    )
    base_x = standalone[0]["A"][(" ", 1, " ")]["CA"].coord[0]
    shifted_x = offset[0]["A"][(" ", 1, " ")]["CA"].coord[0]
    assert shifted_x == pytest.approx(base_x + 50.0, abs=1e-6)


def test_build_spacing_overflow_pdb_error_mmcif_ok(workdir, capsys):
    def write_spec(name, output):
        spec = workdir / (name + ".json")
        write_json(
            spec,
            {
                "schema_version": 1,
                "chains": [
                    {"chain_id": "A", "residues": "AK"},
                    {"chain_id": "B", "residues": "AK"},
                ],
                "spacing": 10000,
                "output": str(output),
            },
        )
        return spec

    pdb_out = workdir / "overflow.pdb"
    pdb_out.write_text("SENTINEL", encoding="utf-8")
    manifest = workdir / "overflow.json"
    spec = write_spec("overflow_pdb", pdb_out)
    payload = json.loads(spec.read_text(encoding="utf-8"))
    payload["manifest"] = str(manifest)
    write_json(spec, payload)
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "could not serialize PDB output",
        "coordinate x=",
        "ALA",
        "chain='B'",
        "%8.3f",
        "mmCIF output or a smaller spacing/offset",
    )
    assert pdb_out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()

    cif_out = workdir / "overflow.cif"
    cif_manifest = workdir / "overflow_cif.manifest.json"
    cif_spec = write_spec("overflow_cif", cif_out)
    payload = json.loads(cif_spec.read_text(encoding="utf-8"))
    payload["manifest"] = str(cif_manifest)
    payload["validate"] = False
    write_json(cif_spec, payload)
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(cif_spec)], capsys
    )
    assert code == 0, stderr
    assert stderr == ""
    assert cif_out.exists()
    assert cif_manifest.exists()
    loaded = parse_structure(cif_out)
    b_x = [
        float(atom.coord[0])
        for residue in loaded[0]["B"]
        for atom in residue.get_unpacked_list()
    ]
    assert max(b_x) > 10000.0
    assert all(np.isfinite(b_x))


def test_build_extreme_spacing_or_offset_rejected_both_formats(
    workdir, capsys
):
    for format_name in ("pdb", "mmcif"):
        for case, payload_extra in (
            ("spacing", {"spacing": 1e308}),
            (
                "offset",
                {
                    "chains": [
                        {
                            "chain_id": "A",
                            "residues": "AK",
                            "offset": [1e308, 0, 0],
                        },
                        {"chain_id": "B", "residues": "AK"},
                    ]
                },
            ),
        ):
            out = workdir / "{}_{}.{}".format(case, format_name, format_name)
            out.write_text("SENTINEL", encoding="utf-8")
            manifest = workdir / "{}_{}.manifest.json".format(
                case, format_name
            )
            spec = workdir / "{}_{}.json".format(case, format_name)
            payload = {
                "schema_version": 1,
                "residues": "AK",
                "output": str(out),
                "manifest": str(manifest),
            }
            if "chains" in payload_extra:
                payload.pop("residues")
            payload.update(payload_extra)
            write_json(spec, payload)
            code, stdout, stderr = run_cli(
                ["build", "--spec", str(spec)], capsys
            )
            assert_clean_error(
                code, stdout, stderr, "spec file", "1000000"
            )
            assert out.read_text(encoding="utf-8") == "SENTINEL"
            assert not manifest.exists()
    out = workdir / "flag_spacing.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(out), "--spacing", "1e308"],
        capsys,
    )
    assert_clean_error(code, stdout, stderr, "spacing", "1000000")
    assert not out.exists()


def test_structure_to_text_coordinate_validation():
    structure = build_peptide("A")
    ca = structure[0]["A"][(" ", 1, " ")]["CA"]
    for ok_value in (9999.999, -999.999):
        ca.set_coord(np.array([ok_value, 0.0, 0.0]))
        assert "ATOM" in pc_io.structure_to_text(structure, "pdb")
    ca.set_coord(np.array([10000.0, 0.0, 0.0]))
    with pytest.raises(ValueError, match="PDB") as excinfo:
        pc_io.structure_to_text(structure, "pdb")
    message = str(excinfo.value)
    assert "CA" in message
    assert "ALA" in message
    assert "mmCIF" in message
    assert "spacing/offset" in message

    ca.set_coord(np.array([500000.0, 0.0, 0.0]))
    assert "ATOM" in pc_io.structure_to_text(structure, "mmcif")
    for bad_value in (1_000_001.0, 1e308):
        ca.set_coord(np.array([bad_value, 0.0, 0.0]))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with pytest.raises(ValueError, match="mmCIF") as excinfo:
                pc_io.structure_to_text(structure, "mmcif")
        assert "CA" in str(excinfo.value)
        assert "ALA" in str(excinfo.value)
        assert caught == []
    for bad_value in (float("nan"), float("inf")):
        ca.set_coord(np.array([bad_value, 0.0, 0.0]))
        for format_name in ("pdb", "mmcif"):
            with pytest.raises(ValueError, match="not finite"):
                pc_io.structure_to_text(structure, format_name)


def test_append_serialization_failure_is_atomic(workdir, capsys):
    structure = build_peptide("AK")
    structure[0]["A"][(" ", 1, " ")]["CA"].set_coord(
        np.array([10000.0, 0.0, 0.0])
    )
    cif_in = workdir / "overflow_input.cif"
    cif_in.write_text(
        pc_io.structure_to_text(structure, "mmcif"), encoding="utf-8"
    )
    pdb_out = workdir / "overflow_append.pdb"
    pdb_out.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(cif_in),
            "-o",
            str(pdb_out),
            "-s",
            "G",
            "--no-validate",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "could not serialize PDB output",
        "coordinate x=",
        "%8.3f",
    )
    assert pdb_out.read_text(encoding="utf-8") == "SENTINEL"


def test_halogen_pdb_mmcif_roundtrip_preserves_coordinates(
    workdir, capsys
):
    custom = workdir / "custom_halogen.json"
    write_json(
        custom,
        {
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
                },
                "MYBR": {
                    "pdb_name": "MBR",
                    "parent": "K",
                    "chirality": "L",
                    "atoms": [
                        {
                            "name": "BR1",
                            "element": "Br",
                            "refs": ["CD", "CE", "NZ"],
                            "length": 1.9,
                            "angle": 110.0,
                            "dihedral": 180.0,
                        }
                    ],
                },
            },
        },
    )
    outputs = {}
    for format_name in ("pdb", "mmcif"):
        out = workdir / ("halogen." + format_name)
        code, stdout, stderr = run_cli(
            [
                "build",
                "-s",
                "A,custom:MYCL,custom:MYBR",
                "-o",
                str(out),
                "--residue-file",
                str(custom),
                "--no-validate",
            ],
            capsys,
        )
        assert code == 0, stderr
        assert stderr == ""
        outputs[format_name] = parse_structure(out)

    def halogen_coords(structure):
        result = {}
        for residue in structure[0]["A"]:
            for atom in residue.get_unpacked_list():
                if atom.get_name().strip() in ("CL1", "BR1"):
                    result[atom.get_name().strip()] = np.asarray(
                        atom.coord, dtype=float
                    )
        return result

    pdb_coords = halogen_coords(outputs["pdb"])
    cif_coords = halogen_coords(outputs["mmcif"])
    assert set(pdb_coords) == set(cif_coords) == {"CL1", "BR1"}
    for name in ("CL1", "BR1"):
        assert np.allclose(pdb_coords[name], cif_coords[name], atol=1e-3)
    cif_atoms = {
        atom.get_name().strip(): atom.element.upper()
        for residue in outputs["mmcif"][0]["A"]
        for atom in residue.get_unpacked_list()
        if atom.get_name().strip() in ("CL1", "BR1")
    }
    assert cif_atoms == {"CL1": "CL", "BR1": "BR"}


# ---------------------------------------------------------------------------
# Chemistry no-op and max_iters validation
# ---------------------------------------------------------------------------


def test_chemistry_noop_specs_skip_rdkit_and_modified_chain(
    workdir, capsys, monkeypatch
):
    cases = [
        ("empty", {}),
        ("add_false", {"add_hydrogens": False}),
        ("force_only", {"force_field": "UFF"}),
    ]
    for name, chem in cases:
        spec = workdir / ("chem_" + name + ".json")
        out = workdir / ("chem_" + name + ".pdb")
        manifest = workdir / ("chem_" + name + ".manifest.json")
        write_json(
            spec,
            {
                "schema_version": 1,
                "residues": "A,ccd:SEP,K",
                "chemistry": chem,
                "output": str(out),
                "manifest": str(manifest),
            },
        )
        code, stdout, stderr = run_cli(
            ["build", "--spec", str(spec), "--no-validate"]
            + FIXTURE_ARGS,
            capsys,
        )
        assert code == 0, stderr
        assert stderr == ""
        data = json.loads(manifest.read_text(encoding="utf-8"))
        assert data["chemistry"] is None
        loaded = parse_structure(out)
        names = [
            residue.get_resname().strip() for residue in loaded[0]["A"]
        ]
        assert names == ["ALA", "SEP", "LYS"]
        assert not any(
            atom.element == "H"
            for residue in loaded[0]["A"]
            for atom in residue.get_unpacked_list()
        )

    def fail_postprocess(*args, **kwargs):
        raise AssertionError("postprocess must not be called for no-op chemistry")

    monkeypatch.setattr(
        PCcli, "postprocess_structure_with_report", fail_postprocess
    )
    monkeypatch.setattr(
        cli_build, "postprocess_structure_with_report", fail_postprocess
    )
    spec = workdir / "noop_skip.json"
    out = workdir / "noop_skip.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "A,ccd:SEP",
            "chemistry": {},
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec), "--no-validate"] + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert out.exists()

    def fail_rdkit():
        raise AssertionError("RDKit must not be required for no-op chemistry")

    monkeypatch.setattr(chemistry, "_require_rdkit", fail_rdkit)
    capped = build_peptide("AK", cap=1)
    new_structure, report = chemistry.postprocess_structure_with_report(
        capped, add_hydrogens=False, optimize=False
    )
    assert new_structure is not capped
    assert report["rdkit_version"] is None
    assert report["hydrogens_added"] == 0
    assert report["add_hydrogens"] is False
    assert report["optimize"] is False


def test_chemistry_active_paths_still_reject_nonstandard_chain(
    workdir, capsys
):
    if not chemistry.rdkit_available():
        pytest.skip("RDKit not installed")
    out = workdir / "active_cap.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AK",
            "-o",
            str(out),
            "--cap",
            "1",
            "--add-hydrogens",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "chemistry post-processing failed",
        "ACE",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"


def test_chemistry_max_iters_upper_bound(workdir, capsys):
    structure = build_peptide("AK")
    with pytest.raises(ValueError, match="max_iters") as excinfo:
        chemistry.postprocess_structure(structure, max_iters=10**21)
    message = str(excinfo.value)
    assert "1000000" in message
    assert "allowed range" in message

    out = workdir / "max_iters.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    manifest = workdir / "max_iters.json"
    spec = workdir / "max_iters.spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AK",
            "chemistry": {
                "add_hydrogens": True,
                "optimize": True,
                "max_iters": 10**21,
            },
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
        "chemistry.max_iters",
        ">= 1",
        "1000000",
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"
    assert not manifest.exists()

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
            str(10**21),
        ],
        capsys,
    )
    assert_clean_error(
        code, stdout, stderr, "max_iters", ">= 1", "1000000"
    )
    assert out.read_text(encoding="utf-8") == "SENTINEL"

    if chemistry.rdkit_available():
        new_structure, report = chemistry.postprocess_structure_with_report(
            structure, optimize=True, force_field="UFF", max_iters=1
        )
        assert new_structure is not structure
        assert report["max_iters"] == 1
        assert report["optimize"] is True
        assert report["energy_before"] is not None
        assert report["energy_after"] is not None
        assert report["converged"] in (True, False)


# ---------------------------------------------------------------------------
# Multi-chain header rewrite and generated-line detection
# ---------------------------------------------------------------------------


def test_is_generated_user_line_grammar_vs_custom_same_label():
    generated = [
        "USER  Sequence : 1A-2K ",
        "USER  Sequence : 1A-2A-3A-",
        "USER  Residues : 1A-2K",
        "USER  Residues : A=1ACE-2A-3ccd:SEP-4NME; B=1A",
        "USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)",
        "USER  Map : stereoisomer=alternate); B:1=S:phosphorylation("
        "Q3W,parent=S,",
        "USER  Map : method=custom)",
        "USER  Models : 2 ",
        "USER  generated at 2020-01-01 00:00:00 ",
    ]
    custom = [
        "USER  Sequence : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : custom user line",
        "USER  Models : custom user line",
        "USER  generated at custom",
        "USER  CustomHeader : preserved value",
    ]
    for line in generated:
        assert is_generated_user_line(line) is True, line
    for line in custom:
        assert is_generated_user_line(line) is False, line


def test_rewrite_header_rebuilds_all_chains_and_preserves_custom_lines(
    workdir, capsys
):
    spec = workdir / "multi_rewrite.json"
    built = workdir / "multi_rewrite.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "A,K:fluorination,K",
                    "cap": 2,
                    "stereoisomers": {"1": "alternate"},
                },
                {
                    "chain_id": "B",
                    "residues": "S:phosphorylation,G,ccd:SEP",
                },
            ],
            "output": str(built),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)] + FIXTURE_ARGS, capsys
    )
    assert code == 0, stderr
    original_text_with_header = built.read_text(encoding="utf-8")
    custom_header = (
        "HEADER    TEST HEADER\n"
        "REMARK   1 synthetic remark\n"
        "USER  CustomHeader : preserved value\n"
        "USER  Sequence : custom user line\n"
        "USER  Residues : custom user line\n"
        "USER  Map : custom user line\n"
        "USER  Models : custom user line\n"
        "USER  generated at custom\n"
        "USER  Sequence : 1A-2K \n"
        "USER  Residues : 1A-2K\n"
        "USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)\n"
        "USER  generated at 2020-01-01 00:00:00 \n"
    )
    input_pdb = workdir / "multi_with_custom_header.pdb"
    input_pdb.write_text(
        custom_header + original_text_with_header, encoding="utf-8"
    )
    original_text = input_pdb.read_text(encoding="utf-8")
    out = workdir / "multi_rewritten.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(input_pdb),
            "-o",
            str(out),
            "-s",
            "K",
            "--chain",
            "A",
            "--rewrite-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert input_pdb.read_text(encoding="utf-8") == original_text
    lines = header_lines(out)
    assert all(len(line) <= 80 for line in lines)
    for preserved in (
        "HEADER    TEST HEADER",
        "REMARK   1 synthetic remark",
        "USER  CustomHeader : preserved value",
        "USER  Sequence : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : custom user line",
        "USER  Models : custom user line",
        "USER  generated at custom",
    ):
        assert preserved in lines, preserved
    assert not any("2=old(Q3W" in line for line in lines)
    assert not any(
        line == "USER  Sequence : 1A-2K " for line in lines
    )
    residues_lines = [
        line
        for line in lines
        if is_generated_user_line(line)
        and line.startswith("USER  Residues : ")
    ]
    residues_content = "".join(
        line[len("USER  Residues : "):] for line in residues_lines
    )
    assert residues_content == (
        "A=1ACE-2A-3K:fluorination-4K-5K; "
        "B=1S:phosphorylation-2G-3ccd:SEP"
    )
    map_lines = [
        line
        for line in lines
        if is_generated_user_line(line)
        and line.startswith("USER  Map : ")
    ]
    map_content = "".join(line[len("USER  Map : "):] for line in map_lines)
    assert map_content == (
        "A:3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate); "
        "B:1=S:phosphorylation(Q3W,parent=S,method=phosphorylation,"
        "site=OG); "
        "B:3=ccd:SEP(SEP,parent=A,method=ccd)"
    )
    loaded = parse_structure(out)
    assert [chain.id for chain in loaded[0]] == ["A", "B"]
    assert [
        residue.get_resname().strip()
        for residue in loaded[0]["A"]
    ] == ["ACE", "ALA", "Q1V", "LYS", "LYS"]
    assert [
        residue.get_resname().strip()
        for residue in loaded[0]["B"]
    ] == ["Q3W", "GLY", "SEP"]


def test_rewrite_header_insertion_code_and_chain_selection(
    workdir, capsys
):
    spec = workdir / "insert_multi.json"
    built = workdir / "insert_multi.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "A,ccd:SEP,K",
                    "cap": 0,
                },
                {
                    "chain_id": "B",
                    "residues": "G,A,S:phosphorylation",
                    "cap": 0,
                },
            ],
            "output": str(built),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)] + FIXTURE_ARGS, capsys
    )
    assert code == 0, stderr
    original_text = built.read_text(encoding="utf-8")
    inserted = workdir / "inserted_multi.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(built),
            "-o",
            str(inserted),
            "-s",
            "G",
            "--chain",
            "B",
            "--insert-after",
            "1",
            "--rewrite-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert built.read_text(encoding="utf-8") == original_text
    lines = header_lines(inserted)
    assert all(len(line) <= 80 for line in lines)
    residues_content = "".join(
        line[len("USER  Residues : "):]
        for line in lines
        if line.startswith("USER  Residues : ")
    )
    assert residues_content == (
        "A=1A-2ccd:SEP-3K; B=1G-2G-3A-4S:phosphorylation"
    )
    map_content = "".join(
        line[len("USER  Map : "):]
        for line in lines
        if line.startswith("USER  Map : ")
    )
    assert map_content == (
        "A:2=ccd:SEP(SEP,parent=A,method=ccd); "
        "B:4=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)"
    )
    loaded = parse_structure(inserted)
    assert [
        (residue.get_resname().strip(), residue.id[2])
        for residue in loaded[0]["B"]
    ] == [
        ("GLY", " "),
        ("GLY", "A"),
        ("ALA", " "),
        ("Q3W", " "),
    ]
    assert [
        residue.get_resname().strip() for residue in loaded[0]["A"]
    ] == ["ALA", "SEP", "LYS"]


def test_rewrite_header_unknown_untouched_chain_is_atomic(
    workdir, capsys
):
    spec = workdir / "unknown_multi.json"
    built = workdir / "unknown_multi.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": "A", "residues": "AK"},
                {"chain_id": "B", "residues": "AK"},
            ],
            "output": str(built),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)], capsys
    )
    assert code == 0, stderr
    text = built.read_text(encoding="utf-8")
    modified_lines = []
    for line in text.splitlines(keepends=True):
        if (
            line.startswith(("ATOM", "HETATM"))
            and len(line) > 21
            and line[21] == "A"
            and line[17:20] == "ALA"
        ):
            line = line[:17] + "UNK" + line[20:]
        modified_lines.append(line)
    unknown = workdir / "unknown_chain_a.pdb"
    unknown.write_text("".join(modified_lines), encoding="utf-8")
    before = unknown.read_text(encoding="utf-8")
    out = workdir / "never_rewritten.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(unknown),
            "-o",
            str(out),
            "-s",
            "K",
            "--chain",
            "B",
            "--rewrite-header",
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "cannot rewrite header for chain 'A'",
        "could not infer final sequence",
        "UNK",
    )
    assert unknown.read_text(encoding="utf-8") == before
    assert out.read_text(encoding="utf-8") == "SENTINEL"


# ---------------------------------------------------------------------------
# Spec / layout / parsing / mmCIF header / encoding consistency
# ---------------------------------------------------------------------------


def test_spec_secondary_structure_early_validation_path_context(
    workdir, capsys
):
    out = workdir / "never.pdb"
    cases = [
        ([["a", "b"]], "secondary_structure[0]"),
        ([60], "secondary_structure[0]"),
        (["a", "z"], "secondary_structure[1] must be one of"),
        (["a", ["x", 0]], "secondary_structure[1]"),
        ([["a", 1, 2]], "secondary_structure[0]"),
        ("alpha", "must be one of 'l', 'a', 'b', 'la' or 'lb'"),
    ]
    for secondary, expected_fragment in cases:
        spec = workdir / "bad_ss.json"
        write_json(
            spec,
            {
                "schema_version": 1,
                "residues": "AK",
                "secondary_structure": secondary,
                "output": str(out),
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
            "invalid secondary_structure",
            expected_fragment,
        )
        assert not out.exists()

    chain_spec = workdir / "bad_chain_ss.json"
    write_json(
        chain_spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": "A",
                    "residues": "AK",
                    "secondary_structure": [60],
                }
            ],
            "output": str(out),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(chain_spec)], capsys
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "spec file '{}'".format(chain_spec),
        "chains[0]['secondary_structure'][0]",
    )
    assert not out.exists()

    valid_out = workdir / "valid_ss.pdb"
    valid_manifest = workdir / "valid_ss.manifest.json"
    valid_spec = write_json(
        workdir / "valid_ss.json",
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
    data = json.loads(valid_manifest.read_text(encoding="utf-8"))
    assert data["secondary_structure"] == ["a", [-60, -50]]


def test_layout_case_insensitive_consistency(workdir, capsys):
    for label, argv in (
        (
            "cli",
            [
                "build",
                "-s",
                "A",
                "--layout",
                " ORIGIN ",
                "--no-validate",
            ],
        ),
    ):
        out = workdir / (label + "_layout.pdb")
        manifest = workdir / (label + "_layout.json")
        code, stdout, stderr = run_cli(
            argv + ["-o", str(out), "--manifest", str(manifest)], capsys
        )
        assert code == 0, stderr
        assert stderr == (
            "note: --layout/--spacing have no effect for a single-chain build "
            "(they position multiple chains relative to each other)\n"
        )
        data = json.loads(manifest.read_text(encoding="utf-8"))
        assert data["layout"] == "origin"

    for index, spec_layout in enumerate((" ORIGIN ", "Origin", "X")):
        spec = workdir / "layout_{}.json".format(index)
        out = workdir / "layout_{}.pdb".format(index)
        manifest = workdir / "layout_{}.json.out".format(index)
        write_json(
            spec,
            {
                "schema_version": 1,
                "residues": "AK",
                "layout": spec_layout,
                "output": str(out),
                "manifest": str(manifest),
            },
        )
        code, stdout, stderr = run_cli(
            ["build", "--spec", str(spec)], capsys
        )
        assert code == 0, stderr
        data = json.loads(manifest.read_text(encoding="utf-8"))
        assert data["layout"] == spec_layout.strip().lower()

    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(workdir / "bad.pdb"), "--layout", "diagonal"],
        capsys,
    )
    assert code == 2
    assert stdout == ""
    bad_spec = write_json(
        workdir / "bad_layout.json",
        {
            "schema_version": 1,
            "residues": "A",
            "layout": "diagonal",
            "output": str(workdir / "bad_spec.pdb"),
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(bad_spec)], capsys
    )
    assert_clean_error(
        code, stdout, stderr, "spec file '{}'".format(bad_spec), "layout"
    )


@pytest.mark.parametrize(
    "filename,content,expected",
    [
        ("empty.pdb", "", "no models or atoms were parsed"),
        ("whitespace.pdb", "\n   \n", "no models or atoms were parsed"),
        ("remark_only.pdb", "REMARK   1 ONLY\n", "no models or atoms were parsed"),
        (
            "model_no_atoms.pdb",
            "MODEL        1\nENDMDL\nEND\n",
            "no atoms were parsed",
        ),
    ],
)
def test_malformed_coordinate_less_pdb_clean_errors(
    workdir, capsys, filename, content, expected
):
    path = workdir / filename
    path.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError, match=expected):
        parse_structure(path)
    for argv in (
        ["validate", str(path)],
        [
            "append",
            "-i",
            str(path),
            "-o",
            str(workdir / "never.pdb"),
            "-s",
            "A",
        ],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(
            code,
            stdout,
            stderr,
            "could not parse PDB file '{}'".format(path),
            expected,
        )
        assert "Model 0 not found" not in stderr
        assert not (workdir / "never.pdb").exists()


def test_mmcif_header_extraction_ignores_body_pcheader(workdir):
    structure = build_peptide("AK")
    header = ["REMARK   1 GENERATED\n", "USER  Sequence : 1A-2K \n"]
    text = pc_io.structure_to_text(
        structure, "mmcif", header_lines=header
    )
    body_fake = (
        "\n# ordinary comment\n"
        "#PCHEADER USER  Sequence : fake body line\n"
    )
    path = workdir / "body_fake.cif"
    path.write_text(text + body_fake, encoding="utf-8")
    assert pc_io.read_pdb_header_lines(path) == header
    assert pc_io.read_structure_header_lines(path) == header
    assert parse_structure(path) is not None


def test_header_reader_invalid_utf8_policy(workdir, capsys):
    valid = build_peptide("AK")
    body = pc_io.structure_to_text(valid, "pdb")
    raw = workdir / "invalid_utf8.pdb"
    raw.write_bytes(b"REMARK   1 BAD \xff\xfe\n" + body.encode("utf-8"))
    for reader in (
        pc_io.read_pdb_header_lines,
        pc_io.read_structure_header_lines,
    ):
        with pytest.raises(ValueError, match="UTF-8") as excinfo:
            reader(raw)
        assert str(raw) in str(excinfo.value)

    out = workdir / "utf8_out.pdb"
    out.write_text("SENTINEL", encoding="utf-8")
    for argv in (
        ["validate", str(raw)],
        [
            "append",
            "-i",
            str(raw),
            "-o",
            str(out),
            "-s",
            "K",
            "--preserve-header",
        ],
    ):
        code, stdout, stderr = run_cli(argv, capsys)
        assert_clean_error(
            code, stdout, stderr, "could not parse PDB file", "utf-8"
        )
    assert out.read_text(encoding="utf-8") == "SENTINEL"


def test_build_docstring_distinguishes_atomic_file_writes():
    doc = cli_build.__doc__ or ""
    assert "not transactional" in doc
    assert "atomically" in doc
