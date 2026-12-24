"""Round-2 regression tests for header wrapping/encoding grammar, standard
shared-axis rotamer error context, Geometry finite-value validation, shorthand
benzyl ring detection and duplicate explicit rotamer dihedrals.

All temporary files are created in an auto-cleaned directory inside ``tests``.
"""

from __future__ import annotations

import json
import re
import tempfile
from pathlib import Path

import numpy as np
import pytest

from PeptideConstructor import (
    PCcli,
    Geometry,
    ResidueCatalog,
    append_residues,
    build_peptide,
    insert_residues,
    residue_library,
    seq2pep,
    validate_structure,
)
from PeptideConstructor import io as pc_io
from PeptideConstructor.cli.append import _original_header_alternate_positions
from PeptideConstructor.cli.catalog import ResidueInfo
from PeptideConstructor.cli.headers import (
    build_multi_chain_pdb_header,
    build_pdb_header,
    decode_chain_id,
    encode_chain_id,
    is_generated_user_line,
    merge_rewritten_header_lines,
    wrap_user_record,
)
from PeptideConstructor.residue_spec import (
    AtomSpec,
    ResidueSpec,
    SpecGeo,
    bond_is_in_ring,
    chemical_ring_adjacency,
    normalize_rotamer_dihedrals,
    placement_parent_map,
    residue_spec_from_dict,
)
from PeptideConstructor.rotamers import apply_rotamers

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


def reconstruct_content(lines, prefix):
    fragments = []
    for line in lines:
        text = line.rstrip("\r\n")
        if not text.startswith(prefix):
            continue
        body = text[len(prefix):]
        if body.startswith("\\"):
            body = body[1:]
        if body.endswith("\\"):
            body = body[:-1]
        fragments.append(body)
    return "".join(fragments)


def assert_generated_grammar(lines, width=80):
    for line in lines:
        text = line.rstrip("\r\n")
        if not text.startswith("USER"):
            continue
        assert len(text) <= width, (len(text), text)
        assert is_generated_user_line(text), text


def residue_info(
    position,
    input_key,
    kind,
    pdb_name,
    parent,
    method=None,
    site=None,
    *,
    resolved_key=None,
    equivalent_to=None,
):
    return ResidueInfo(
        position=position,
        input_key=input_key,
        kind=kind,
        resolved_key=resolved_key or input_key,
        pdb_name=pdb_name,
        chirality="L",
        parent=parent,
        method=method,
        site=site,
        equivalent_to=equivalent_to,
        provenance=None,
    )


def write_custom_residue(
    directory,
    name,
    residue_id,
    *,
    pdb_name,
    parent="K",
    method=None,
    site=None,
    atoms=None,
):
    entry = {
        "pdb_name": pdb_name,
        "parent": parent,
        "chirality": "L",
        "atoms": atoms or [],
    }
    if method is not None:
        entry["method"] = method
    if site is not None:
        entry["site"] = site
    return write_json(
        directory / name,
        {"schema_version": 1, "residues": {residue_id: entry}},
    )


def structure_signature(structure):
    signature = []
    for model in structure:
        for chain in model:
            for residue in chain:
                atoms = tuple(
                    (
                        atom.get_name(),
                        tuple(float(value) for value in atom.get_coord()),
                    )
                    for atom in residue.get_atoms()
                )
                signature.append((chain.id, residue.id, atoms))
    return signature


# ---------------------------------------------------------------------------
# Header wrapping, encoding and generated-line grammar
# ---------------------------------------------------------------------------


def test_short_legacy_header_outputs_remain_byte_identical():
    standard = build_pdb_header(True, ["A", "K"], [], 0)
    lines = standard.splitlines()
    assert lines[0] == "USER  Sequence : 1A-2K "
    assert re.fullmatch(
        r"USER  generated at \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} ",
        lines[1],
    )
    assert len(lines) == 2

    phospho = residue_info(
        1,
        "S:phosphorylation",
        "library",
        "Q3W",
        "S",
        "phosphorylation",
        "OG",
    )
    nonstandard = build_pdb_header(
        False, ["A", "S:phosphorylation", "K"], [phospho], 0
    )
    ns_lines = nonstandard.splitlines()
    assert ns_lines[0] == "USER  Residues : 1A-2S:phosphorylation-3K"
    assert ns_lines[1] == (
        "USER  Map : 2=S:phosphorylation(Q3W,parent=S,"
        "method=phosphorylation,site=OG)"
    )
    assert ns_lines[2].startswith("USER  generated at ")

    alias = residue_info(
        1,
        "N:deamidation",
        "alias",
        "ASP",
        "N",
        "deamidation",
        "ND2",
        equivalent_to="D",
    )
    alias_header = build_pdb_header(
        False, ["A", "N:deamidation", "K"], [alias], 0
    ).splitlines()
    assert alias_header[0] == "USER  Residues : 1A-2N:deamidation-3K"
    assert alias_header[1] == "USER  Map : 2=N:deamidation(ASP,alias_of=D)"

    custom = residue_info(
        1, "custom:MY-RES", "custom", "MYR", "K", "custom"
    )
    custom_header = build_pdb_header(
        False, ["A", "custom:MY-RES", "K"], [custom], 0
    ).splitlines()
    assert custom_header[0] == "USER  Residues : 1A-2custom:MY-RES-3K"
    assert custom_header[1] == (
        "USER  Map : 2=custom:MY-RES(MYR,parent=K,method=custom)"
    )

    multi = build_multi_chain_pdb_header(
        [
            {
                "chain_id": "A",
                "capped_sequence": ["ACE", "A"],
                "token_infos": [],
                "cap": 2,
                "stereoisomers": {},
            },
            {
                "chain_id": "B",
                "capped_sequence": ["G", "K"],
                "token_infos": [],
                "cap": 0,
                "stereoisomers": {},
            },
        ],
        2,
    ).splitlines()
    assert multi[0] == "USER  Residues : A=1ACE-2A; B=1G-2K"
    assert multi[1] == "USER  Models : 2 "
    assert multi[2].startswith("USER  generated at ")


def test_residues_wrap_never_splits_hyphen_custom_label(workdir, capsys):
    capped = ["A"] * 15 + ["custom:MY-RES", "K"]
    info = residue_info(
        15, "custom:MY-RES", "custom", "MYR", "K", "custom"
    )
    text = build_pdb_header(False, capped, [info], 0)
    lines = text.splitlines()
    assert_generated_grammar(lines)
    content = "-".join(
        "{}{}".format(index + 1, key)
        for index, key in enumerate(capped)
    )
    residues_lines = [
        line for line in lines if line.startswith("USER  Residues : ")
    ]
    assert reconstruct_content(residues_lines, "USER  Residues : ") == content
    # The old delimiter wrapper broke the line at the hyphen inside MY-RES;
    # the token must now stay intact on one physical line.
    assert any("16custom:MY-RES" in line for line in residues_lines)
    assert not any(line.endswith("MY-") for line in residues_lines)
    map_lines = [
        line for line in lines if line.startswith("USER  Map : ")
    ]
    assert reconstruct_content(map_lines, "USER  Map : ") == (
        "16=custom:MY-RES(MYR,parent=K,method=custom)"
    )

    # Raw wrap_user_record (no structured atoms) uses the same safe boundary
    # heuristic for the Residues label.
    raw_lines = [
        line.rstrip("\n")
        for line in wrap_user_record("Residues", content, ("-",))
    ]
    assert all(len(line) <= 80 for line in raw_lines)
    assert all(is_generated_user_line(line) for line in raw_lines)
    assert reconstruct_content(raw_lines, "USER  Residues : ") == content
    assert any("16custom:MY-RES" in line for line in raw_lines)


def test_overlong_tokens_and_fields_use_backslash_continuation():
    long_id = "LONG_" + "X" * 100
    custom = residue_info(
        0, "custom:" + long_id, "custom", "LNG", "K", "custom"
    )
    header = build_pdb_header(
        False, ["custom:" + long_id, "A"], [custom], 0
    ).splitlines()
    assert_generated_grammar(header)
    residues_lines = [
        line for line in header if line.startswith("USER  Residues : ")
    ]
    map_lines = [
        line for line in header if line.startswith("USER  Map : ")
    ]
    assert reconstruct_content(residues_lines, "USER  Residues : ") == (
        "1custom:{}-2A".format(long_id)
    )
    assert reconstruct_content(map_lines, "USER  Map : ") == (
        "1=custom:{}(LNG,parent=K,method=custom)".format(long_id)
    )
    assert any(line.endswith("\\") for line in residues_lines)
    assert any(
        line.startswith("USER  Residues : \\") for line in residues_lines
    )
    assert any(line.endswith("\\") for line in map_lines)
    assert any(line.startswith("USER  Map : \\") for line in map_lines)

    # A token spanning more than two continuation lines exercises an
    # intermediate line that both starts and ends with the marker.
    huge_id = "Y" * 180
    huge = residue_info(
        0, "custom:" + huge_id, "custom", "HUG", "K", "custom"
    )
    huge_lines = build_pdb_header(
        False, ["custom:" + huge_id], [huge], 0
    ).splitlines()
    assert_generated_grammar(huge_lines)
    huge_residues = [
        line for line in huge_lines if line.startswith("USER  Residues : ")
    ]
    assert reconstruct_content(
        huge_residues, "USER  Residues : "
    ) == "1custom:" + huge_id
    bodies = [
        line[len("USER  Residues : "):] for line in huge_residues
    ]
    assert any(
        body.startswith("\\") and body.endswith("\\") and len(body) > 2
        for body in bodies
    )

    # Long method/site map fields wrap at field boundaries and continue with
    # the reserved backslash convention without corrupting the field text.
    method = "m" * 130
    site = "s" * 100
    long_field = residue_info(
        0,
        "custom:MY-RES",
        "custom",
        "MYR",
        "K",
        method,
        site,
    )
    field_header = build_pdb_header(
        False, ["custom:MY-RES"], [long_field], 0
    ).splitlines()
    assert_generated_grammar(field_header)
    field_map = [
        line for line in field_header if line.startswith("USER  Map : ")
    ]
    expected_entry = (
        "1=custom:MY-RES(MYR,parent=K,method={},site={})".format(
            method, site
        )
    )
    assert reconstruct_content(field_map, "USER  Map : ") == expected_entry
    field_bodies = [line[len("USER  Map : "):] for line in field_map]
    assert any(body.endswith("\\") for body in field_bodies)
    assert any(body.startswith("\\") for body in field_bodies)
    assert any(
        body.startswith("\\") and body.endswith("\\")
        for body in field_bodies
    )

    raw_entry = expected_entry
    raw_map_lines = [
        line.rstrip("\n")
        for line in wrap_user_record("Map", raw_entry, ("; ", ","))
    ]
    assert all(len(line) <= 80 for line in raw_map_lines)
    assert all(is_generated_user_line(line) for line in raw_map_lines)
    assert reconstruct_content(raw_map_lines, "USER  Map : ") == raw_entry


def test_standard_sequence_wrapping_probe_lengths_one_to_hundred():
    for length in range(1, 101):
        text = build_pdb_header(True, ["A"] * length, [], 0)
        lines = text.splitlines()
        assert all(len(line) <= 80 for line in lines), length
        for line in lines:
            if line.startswith("USER  "):
                assert is_generated_user_line(line), (length, line)
        expected = "-".join(
            "{}{}".format(index, "A")
            for index in range(1, length + 1)
        ) + " "
        assert reconstruct_content(lines, "USER  Sequence : ") == expected
        if length == 18:
            assert len(lines[0]) == 80
        if length == 19:
            assert len(lines) == 3


def test_is_generated_user_line_grammar_continuations_and_custom_lines():
    generated = [
        "USER  Sequence : 1A-2K ",
        "USER  Sequence : 1A-2A-3A-",
        "USER  Residues : 1A-2K",
        "USER  Residues : A=1ACE-2A-3ccd:SEP-4NME; B=1A",
        "USER  Residues : %3A=1A-2K",
        "USER  Residues : 2custom:LONG_TOKEN\\",
        "USER  Residues : \\TAIL_OF_TOKEN",
        "USER  Residues : \\MIDDLE\\",
        "USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)",
        "USER  Map : stereoisomer=alternate); B:1=S:phosphorylation("
        "Q3W,parent=S,",
        "USER  Map : method=custom)",
        "USER  Map : %3A:2=K:fluorination(Q1V,parent=K,",
        "USER  Map : method=fluorination\\",
        "USER  Map : \\mmmmmmmm,site=OG)",
        "USER  Map : ::2=K:fluorination(Q1V,parent=K,",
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
    # Manual lines that follow the generated grammar are replaced as a
    # documented caveat; the reserved continuation marker likewise marks a
    # generated continuation.
    assert is_generated_user_line(
        "USER  Map : 2=old(Q3W,parent=S,method=phosphorylation)"
    )
    assert is_generated_user_line("USER  Map : \\custom user line")


def test_merge_rewritten_header_lines_is_idempotent_and_strips_continuations():
    long_id = "LONG_" + "X" * 100
    custom = residue_info(
        0, "custom:" + long_id, "custom", "LNG", "K", "custom"
    )
    generated_one = build_pdb_header(
        False, ["custom:" + long_id, "A"], [custom], 0
    ).splitlines()
    generated_two = [
        "USER  Residues : 1A",
        "USER  generated at 2025-01-01 00:00:00 ",
    ]
    preserved = [
        "HEADER    TEST HEADER",
        "USER  CustomHeader : preserved value",
        "USER  Sequence : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : custom user line",
        "USER  Models : custom user line",
        "USER  generated at custom",
    ]
    original = preserved + generated_one
    first = merge_rewritten_header_lines(original, generated_two)
    assert first == preserved + generated_two
    assert not any(
        "LONG_" in line or line.startswith("USER  Residues : \\")
        for line in first
    )
    second = merge_rewritten_header_lines(first, generated_one)
    assert second == preserved + generated_one
    third = merge_rewritten_header_lines(second, generated_one)
    assert third == second
    assert len(third) == len(second)


@pytest.mark.parametrize(
    "raw_chain,encoded",
    [
        (":", "%3A"),
        ("=", "%3D"),
        (";", "%3B"),
        ("%", "%25"),
        (",", "%2C"),
        ("(", "%28"),
        (")", "%29"),
        ("\\", "%5C"),
        ("-", "-"),
        ("_", "_"),
        ("A", "A"),
        ("1", "1"),
        ("!", "%21"),
        ("~", "%7E"),
    ],
)
def test_chain_id_encoding_roundtrip_and_generated_grammar(
    raw_chain, encoded
):
    assert decode_chain_id(encoded) == raw_chain
    assert encode_chain_id(raw_chain) == encoded
    phospho = residue_info(
        0,
        "S:phosphorylation",
        "library",
        "Q3W",
        "S",
        "phosphorylation",
        "OG",
    )
    fluor = residue_info(
        1,
        "K:fluorination",
        "library",
        "Q1V",
        "K",
        "fluorination",
        "CB",
    )
    ccd = residue_info(
        2,
        "ccd:SEP",
        "ccd",
        "SEP",
        "A",
        "ccd",
        resolved_key="ccd:SEP",
    )
    header_text = build_multi_chain_pdb_header(
        [
            {
                "chain_id": raw_chain,
                "capped_sequence": [
                    "ACE",
                    "A",
                    "K:fluorination",
                    "K",
                ],
                "token_infos": [fluor],
                "cap": 2,
                "stereoisomers": {1: "alternate"},
            },
            {
                "chain_id": "B",
                "capped_sequence": [
                    "S:phosphorylation",
                    "G",
                    "ccd:SEP",
                ],
                "token_infos": [phospho, ccd],
                "cap": 0,
                "stereoisomers": {},
            },
        ],
        1,
    )
    lines = header_text.splitlines()
    assert_generated_grammar(lines)
    residues_content = reconstruct_content(
        lines, "USER  Residues : "
    )
    map_content = reconstruct_content(lines, "USER  Map : ")
    assert residues_content == (
        "{}=1ACE-2A-3K:fluorination-4K; B=1S:phosphorylation-2G-"
        "3ccd:SEP".format(encoded)
    )
    assert map_content == (
        "{}:3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate); "
        "B:1=S:phosphorylation(Q3W,parent=S,method=phosphorylation,"
        "site=OG); B:3=ccd:SEP(SEP,parent=A,method=ccd)"
    ).format(encoded)
    assert _original_header_alternate_positions(lines, raw_chain) == [
        (3, "Q1V")
    ]


def test_original_header_alternate_positions_wrapped_markers_and_legacy():
    wrapped = [
        "USER  Map : %3A:2=custom:LONG_ID(XXX,parent=K,\\",
        "USER  Map : \\method=custom,site=OG,\\",
        "USER  Map : \\stereoisomer=alternate); B:1=S:phosphorylation("
        "Q3W,parent=S,\\",
        "USER  Map : \\method=phosphorylation,site=OG)",
    ]
    assert all(is_generated_user_line(line) for line in wrapped)
    assert _original_header_alternate_positions(wrapped, ":") == [
        (2, "XXX")
    ]
    assert _original_header_alternate_positions(wrapped, "B") == []

    legacy = [
        "USER  Map : ::2=K:fluorination(Q1V,parent=K,"
        "method=fluorination,site=CB,stereoisomer=alternate)"
    ]
    assert is_generated_user_line(legacy[0])
    assert _original_header_alternate_positions(legacy, ":") == [
        (2, "Q1V")
    ]
    assert _original_header_alternate_positions(legacy, "B") == []

    with pytest.raises(ValueError):
        decode_chain_id("%ZZ")
    with pytest.raises(ValueError):
        decode_chain_id("%")


@pytest.mark.parametrize("chain_id", [":", "=", ";", "%", ",", "(", ")"])
def test_cli_punctuation_chain_build_and_rewrite(workdir, capsys, chain_id):
    spec = workdir / "spec.json"
    built = workdir / "built.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {
                    "chain_id": chain_id,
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
    assert stderr == ""
    encoded = encode_chain_id(chain_id)
    original_lines = header_lines(built)
    assert_generated_grammar(original_lines)
    assert reconstruct_content(
        original_lines, "USER  Residues : "
    ).startswith("{}=".format(encoded))
    assert "stereoisomer=alternate" in reconstruct_content(
        original_lines, "USER  Map : "
    )
    original_text = built.read_text(encoding="utf-8")

    rewritten = workdir / "rewritten.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(built),
            "-o",
            str(rewritten),
            "-s",
            "K",
            "--chain",
            chain_id,
            "--rewrite-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    assert stderr == ""
    assert built.read_text(encoding="utf-8") == original_text
    lines = header_lines(rewritten)
    assert_generated_grammar(lines)
    residues_content = reconstruct_content(lines, "USER  Residues : ")
    assert residues_content == (
        "{}=1ACE-2A-3K:fluorination-4K-5K; B=1S:phosphorylation-2G-"
        "3ccd:SEP".format(encoded)
    )
    map_content = reconstruct_content(lines, "USER  Map : ")
    assert map_content == (
        "{}:3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate); "
        "B:1=S:phosphorylation(Q3W,parent=S,method=phosphorylation,"
        "site=OG); B:3=ccd:SEP(SEP,parent=A,method=ccd)"
    ).format(encoded)


def test_cli_colon_chain_repeated_rewrite_matches_fresh_build(
    workdir, capsys
):
    def build_spec(name, residues_a, output):
        spec = workdir / (name + ".json")
        write_json(
            spec,
            {
                "schema_version": 1,
                "chains": [
                    {
                        "chain_id": ":",
                        "residues": residues_a,
                        "cap": 2,
                        "stereoisomers": {"1": "alternate"},
                    },
                    {
                        "chain_id": "B",
                        "residues": "S:phosphorylation,G,ccd:SEP",
                    },
                ],
                "output": str(output),
                "validate": False,
            },
        )
        return spec

    built = workdir / "start.pdb"
    spec = build_spec("start", "A,K:fluorination,K", built)
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)] + FIXTURE_ARGS, capsys
    )
    assert code == 0, stderr
    prev = built
    for index in range(3):
        current = workdir / "rewrite_{}.pdb".format(index)
        before_text = prev.read_text(encoding="utf-8")
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(prev),
                "-o",
                str(current),
                "-s",
                "K",
                "--chain",
                ":",
                "--rewrite-header",
            ]
            + FIXTURE_ARGS,
            capsys,
        )
        assert code == 0, stderr
        assert prev.read_text(encoding="utf-8") == before_text
        lines = header_lines(current)
        assert_generated_grammar(lines)
        assert "stereoisomer=alternate" in reconstruct_content(
            lines, "USER  Map : "
        )
        prev = current

    final_lines = header_lines(prev)
    residues_content = reconstruct_content(
        final_lines, "USER  Residues : "
    )
    assert residues_content == (
        "%3A=1ACE-2A-3K:fluorination-4K-5K-6K-7K; "
        "B=1S:phosphorylation-2G-3ccd:SEP"
    )
    map_content = reconstruct_content(final_lines, "USER  Map : ")
    assert map_content == (
        "%3A:3=K:fluorination(Q1V,parent=K,method=fluorination,site=CB,"
        "stereoisomer=alternate); "
        "B:1=S:phosphorylation(Q3W,parent=S,method=phosphorylation,"
        "site=OG); B:3=ccd:SEP(SEP,parent=A,method=ccd)"
    )

    fresh = workdir / "fresh.pdb"
    fresh_spec = build_spec(
        "fresh", "A,K:fluorination,K,K,K,K", fresh
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(fresh_spec)] + FIXTURE_ARGS, capsys
    )
    assert code == 0, stderr
    fresh_lines = header_lines(fresh)
    assert [
        line
        for line in final_lines
        if not line.startswith("USER  generated at ")
    ] == [
        line
        for line in fresh_lines
        if not line.startswith("USER  generated at ")
    ]


def test_cli_insertion_code_rewrite_with_encoded_chain(workdir, capsys):
    spec = workdir / "insert.json"
    built = workdir / "insert.pdb"
    write_json(
        spec,
        {
            "schema_version": 1,
            "chains": [
                {"chain_id": ":", "residues": "G,A,ccd:SEP", "cap": 0},
                {"chain_id": "B", "residues": "G,A,S:phosphorylation"},
            ],
            "output": str(built),
            "validate": False,
        },
    )
    code, stdout, stderr = run_cli(
        ["build", "--spec", str(spec)] + FIXTURE_ARGS, capsys
    )
    assert code == 0, stderr
    inserted = workdir / "inserted.pdb"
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
            ":",
            "--insert-after",
            "1",
            "--rewrite-header",
        ]
        + FIXTURE_ARGS,
        capsys,
    )
    assert code == 0, stderr
    lines = header_lines(inserted)
    assert_generated_grammar(lines)
    assert reconstruct_content(lines, "USER  Residues : ") == (
        "%3A=1G-2G-3A-4ccd:SEP; B=1G-2A-3S:phosphorylation"
    )
    assert reconstruct_content(lines, "USER  Map : ") == (
        "%3A:4=ccd:SEP(SEP,parent=A,method=ccd); "
        "B:3=S:phosphorylation(Q3W,parent=S,method=phosphorylation,site=OG)"
    )


def test_cli_standard_sequence_rewrite_without_stale_growth(
    workdir, capsys
):
    built = workdir / "seq100.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A" * 100, "-o", str(built), "--no-validate"],
        capsys,
    )
    assert code == 0, stderr
    lines = header_lines(built)
    assert_generated_grammar(lines)
    expected = "-".join(
        "{}A".format(index) for index in range(1, 101)
    ) + " "
    assert reconstruct_content(lines, "USER  Sequence : ") == expected

    prev = built
    for index in range(3):
        rewritten = workdir / "seq_rewrite_{}.pdb".format(index)
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(prev),
                "-o",
                str(rewritten),
                "-s",
                "K",
                "--rewrite-header",
            ],
            capsys,
        )
        assert code == 0, stderr
        prev = rewritten
    out_lines = header_lines(prev)
    assert_generated_grammar(out_lines)
    expected_labels = ["{}A".format(index) for index in range(1, 101)] + [
        "{}K".format(index) for index in range(101, 104)
    ]
    expected_next = "-".join(expected_labels) + " "
    assert reconstruct_content(out_lines, "USER  Sequence : ") == expected_next
    expected_header = build_pdb_header(
        True, ["A"] * 100 + ["K"] * 3, [], 0
    ).splitlines()
    assert [
        line
        for line in out_lines
        if not line.startswith("USER  generated at ")
    ] == [
        line
        for line in expected_header
        if not line.startswith("USER  generated at ")
    ]


def test_cli_rewrite_long_custom_fields_and_custom_header_lines(
    workdir, capsys
):
    long_id = "LONG_" + "X" * 100
    method = "m" * 120
    site = "s" * 90
    custom_file = write_custom_residue(
        workdir,
        "custom_long.json",
        long_id,
        pdb_name="LNG",
        method=method,
        site=site,
    )
    built = workdir / "built_long.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "custom:{},A".format(long_id),
            "--residue-file",
            str(custom_file),
            "-o",
            str(built),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    assert_generated_grammar(header_lines(built))

    preserved = [
        "HEADER    TEST HEADER",
        "REMARK   1 synthetic remark",
        "USER  CustomHeader : preserved value",
        "USER  Sequence : custom user line",
        "USER  Residues : custom user line",
        "USER  Map : custom user line",
        "USER  Models : custom user line",
        "USER  generated at custom",
    ]
    input_pdb = workdir / "with_custom_header.pdb"
    input_pdb.write_text(
        "\n".join(preserved)
        + "\nUSER  Map : 2=old(Q3W,parent=S,method=phosphorylation)\n"
        + built.read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    prev = input_pdb
    for index in range(3):
        current = workdir / "long_rewrite_{}.pdb".format(index)
        before_text = prev.read_text(encoding="utf-8")
        code, stdout, stderr = run_cli(
            [
                "append",
                "-i",
                str(prev),
                "-o",
                str(current),
                "-s",
                "K",
                "--rewrite-header",
                "--residue-file",
                str(custom_file),
            ],
            capsys,
        )
        assert code == 0, stderr
        assert prev.read_text(encoding="utf-8") == before_text
        lines = header_lines(current)
        assert lines[: len(preserved)] == preserved
        assert_generated_grammar(lines[len(preserved):])
        assert not any("2=old(Q3W" in line for line in lines)
        generated = lines[len(preserved):]
        expected_labels = ["custom:" + long_id, "A"] + ["K"] * (index + 1)
        expected_residues = "-".join(
            "{}{}".format(position, key)
            for position, key in enumerate(expected_labels, start=1)
        )
        assert reconstruct_content(
            generated, "USER  Residues : "
        ) == expected_residues
        expected_map = (
            "1=custom:{}(LNG,parent=K,method={},site={})".format(
                long_id, method, site
            )
        )
        map_lines = [
            line for line in generated if line.startswith("USER  Map : ")
        ]
        assert reconstruct_content(
            map_lines, "USER  Map : "
        ) == expected_map
        assert any(line.endswith("\\") for line in map_lines)
        assert any(
            line.startswith("USER  Map : \\") for line in map_lines
        )
        prev = current

    fresh = workdir / "fresh_long.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "custom:{},A,K,K,K".format(long_id),
            "--residue-file",
            str(custom_file),
            "-o",
            str(fresh),
            "--no-validate",
        ],
        capsys,
    )
    assert code == 0, stderr
    final_lines = header_lines(prev)
    fresh_lines = header_lines(fresh)
    final_generated = final_lines[len(preserved):]
    assert [
        line
        for line in final_generated
        if not line.startswith("USER  generated at ")
    ] == [
        line
        for line in fresh_lines
        if not line.startswith("USER  generated at ")
    ]
    assert len(final_lines) == len(preserved) + len(fresh_lines)


# ---------------------------------------------------------------------------
# Geometry finite-value validation and contextual shared-axis errors
# ---------------------------------------------------------------------------

ROTAMER_ATTRS = {
    "S": ["N_CA_CB_OG_diangle"],
    "C": ["N_CA_CB_SG_diangle"],
    "V": ["N_CA_CB_CG1_diangle", "N_CA_CB_CG2_diangle"],
    "I": [
        "N_CA_CB_CG1_diangle",
        "N_CA_CB_CG2_diangle",
        "CA_CB_CG1_CD1_diangle",
    ],
    "L": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD1_diangle",
        "CA_CB_CG_CD2_diangle",
    ],
    "T": ["N_CA_CB_OG1_diangle", "N_CA_CB_CG2_diangle"],
    "R": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_NE_diangle",
        "CG_CD_NE_CZ_diangle",
        "CD_NE_CZ_NH1_diangle",
        "CD_NE_CZ_NH2_diangle",
    ],
    "K": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_CE_diangle",
        "CG_CD_CE_NZ_diangle",
    ],
    "D": ["N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"],
    "N": ["N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"],
    "E": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ],
    "Q": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ],
    "M": [
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_SD_diangle",
        "CB_CG_SD_CE_diangle",
    ],
    "H": ["N_CA_CB_CG_diangle", "CA_CB_CG_ND1_diangle"],
    "F": ["N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"],
    "Y": ["N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"],
    "W": ["N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"],
}
SHARED_AXIS_INDICES = {
    "V": (0, 1),
    "T": (0, 1),
    "I": (0, 1),
    "L": (1, 2),
    "R": (4, 5),
}


def default_angles(key):
    attributes = ROTAMER_ATTRS[key.upper()]
    geo = Geometry.geometry(key)
    return [float(getattr(geo, attribute)) for attribute in attributes]


def inconsistent_angles(key):
    values = default_angles(key)
    first, second = SHARED_AXIS_INDICES[key.upper()]
    values[second] += 25.0
    return values


def test_geometry_input_rotamers_reject_invalid_values_atomically():
    invalid_values = (
        float("nan"),
        float("inf"),
        float("-inf"),
        True,
        "x",
        None,
    )
    for lower in (False, True):
        for key, attributes in ROTAMER_ATTRS.items():
            variant = key.lower() if lower else key
            defaults = default_angles(variant)
            for index, attribute in enumerate(attributes):
                for bad in invalid_values:
                    geo = Geometry.geometry(variant)
                    snapshot = dict(vars(geo))
                    values = list(defaults)
                    values[index] = bad
                    with pytest.raises(ValueError) as excinfo:
                        geo.inputRotamers(values)
                    message = str(excinfo.value)
                    assert type(geo).__name__ in message
                    assert attribute in message
                    assert "finite number" in message
                    assert repr(bad) in message
                    assert vars(geo) == snapshot, (variant, index, bad)

    # Short lists with invalid entries are rejected before the legacy no-op;
    # finite short lists keep the legacy "not long enough" no-op.
    for key in ("L", "V", "T", "I", "R", "D", "S"):
        for variant in (key, key.lower()):
            attributes = ROTAMER_ATTRS[key]
            geo = Geometry.geometry(variant)
            snapshot = dict(vars(geo))
            with pytest.raises(ValueError) as excinfo:
                geo.inputRotamers([float("nan")])
            assert attributes[0] in str(excinfo.value)
            assert vars(geo) == snapshot

            geo = Geometry.geometry(variant)
            snapshot = dict(vars(geo))
            geo.inputRotamers([10.0] * (len(attributes) - 1))
            assert vars(geo) == snapshot

    # Extra finite values keep legacy ignore behavior; invalid extras reject.
    geo = Geometry.geometry("V")
    defaults = default_angles("V")
    geo.inputRotamers(defaults + [1234.5])
    for attribute, target in zip(ROTAMER_ATTRS["V"], defaults):
        assert getattr(geo, attribute) == pytest.approx(target)
    geo = Geometry.geometry("V")
    snapshot = dict(vars(geo))
    with pytest.raises(ValueError) as excinfo:
        geo.inputRotamers(defaults + [float("nan")])
    assert "finite number" in str(excinfo.value)
    assert "nan" in str(excinfo.value)
    assert vars(geo) == snapshot

    for bad_input in (None, 5, b"abc"):
        geo = Geometry.geometry("L")
        snapshot = dict(vars(geo))
        with pytest.raises(ValueError) as excinfo:
            geo.inputRotamers(bad_input)
        assert "LeuGeo.inputRotamers" in str(excinfo.value)
        assert "finite number" in str(excinfo.value)
        assert vars(geo) == snapshot


def _modified_parent_keys():
    return [
        "V:fluorination",
        "v:fluorination",
        "T:phosphorylation",
        "t:phosphorylation",
        "I:fluorination",
        "i:fluorination",
        "L:hydroxylation",
        "l:hydroxylation",
        "R:methylation",
        "r:methylation",
        "r:citrullination",
    ]


def test_shared_axis_error_context_api_apply_modified_and_paths(
    workdir, capsys
):
    for key in "VTILR":
        for variant in (key, key.lower()):
            bad = inconsistent_angles(variant)
            with pytest.raises(ValueError) as excinfo:
                Geometry.geometry(variant).inputRotamers(bad)
            original_message = str(excinfo.value)
            assert "share one rotation axis" in original_message
            assert type(Geometry.geometry(variant)).__name__ in original_message

            geo = Geometry.geometry(variant)
            snapshot = dict(vars(geo))
            with pytest.raises(ValueError) as excinfo:
                apply_rotamers(geo, list(bad), residue=variant, index=3)
            message = str(excinfo.value)
            assert message.startswith(
                "residue '{}' at index 3: ".format(variant)
            )
            assert "share one rotation axis" in message
            assert type(geo).__name__ in message
            assert vars(geo) == snapshot

            with pytest.raises(ValueError) as excinfo:
                build_peptide(["A", variant], rotamers={1: bad})
            message = str(excinfo.value)
            assert "residue '{}' at index 1".format(variant) in message
            assert "share one rotation axis" in message
            assert type(geo).__name__ in message

            with pytest.raises(ValueError) as excinfo:
                seq2pep([variant], rotamers={0: bad})
            message = str(excinfo.value)
            assert "residue '{}' at index 0".format(variant) in message
            assert "share one rotation axis" in message

    for key in _modified_parent_keys():
        parent_key = key[0]
        bad = inconsistent_angles(parent_key)
        with pytest.raises(ValueError) as excinfo:
            build_peptide([key], rotamers={0: bad})
        message = str(excinfo.value)
        assert key in message
        assert "index 0" in message
        assert "share one rotation axis" in message

    structure = build_peptide("A")
    signature = structure_signature(structure)
    with pytest.raises(ValueError) as excinfo:
        append_residues(
            structure,
            ["A", "V"],
            rotamers={1: inconsistent_angles("V")},
        )
    message = str(excinfo.value)
    assert "residue 'V' at index 1" in message
    assert "share one rotation axis" in message
    assert structure_signature(structure) == signature

    inserted_structure = build_peptide("AA")
    inserted_signature = structure_signature(inserted_structure)
    with pytest.raises(ValueError) as excinfo:
        insert_residues(
            inserted_structure,
            ["V"],
            1,
            rotamers={0: inconsistent_angles("V")},
        )
    message = str(excinfo.value)
    assert "residue 'V' at index 0" in message
    assert "share one rotation axis" in message
    assert structure_signature(inserted_structure) == inserted_signature

    # CLI --rotamers on build and append, and spec-file rotamers.
    rot_file = write_json(
        workdir / "bad_rot.json", {"1": inconsistent_angles("V")}
    )
    out = workdir / "never.pdb"
    code, stdout, stderr = run_cli(
        [
            "build",
            "-s",
            "AV",
            "-o",
            str(out),
            "--rotamers",
            str(rot_file),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "residue 'V' at index 1",
        "share one rotation axis",
    )
    assert not out.exists()

    spec = workdir / "bad_rot_spec.json"
    write_json(
        spec,
        {
            "schema_version": 1,
            "residues": "AV",
            "rotamers": {"1": inconsistent_angles("V")},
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
        "residue 'V' at index 1",
        "share one rotation axis",
    )
    assert not out.exists()

    base = workdir / "base.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "A", "-o", str(base)], capsys
    )
    assert code == 0, stderr
    base_text = base.read_text(encoding="utf-8")
    append_rot = write_json(
        workdir / "append_bad_rot.json",
        {"0": inconsistent_angles("V")},
    )
    appended = workdir / "append_never.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base),
            "-o",
            str(appended),
            "-s",
            "V",
            "--rotamers",
            str(append_rot),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "residue 'V' at index 0",
        "share one rotation axis",
    )
    assert base.read_text(encoding="utf-8") == base_text
    assert not appended.exists()

    base_two = workdir / "base_two.pdb"
    code, stdout, stderr = run_cli(
        ["build", "-s", "AK", "-o", str(base_two)], capsys
    )
    assert code == 0, stderr
    base_two_text = base_two.read_text(encoding="utf-8")
    inserted = workdir / "insert_never.pdb"
    code, stdout, stderr = run_cli(
        [
            "append",
            "-i",
            str(base_two),
            "-o",
            str(inserted),
            "-s",
            "V",
            "--insert-after",
            "1",
            "--rotamers",
            str(append_rot),
        ],
        capsys,
    )
    assert_clean_error(
        code,
        stdout,
        stderr,
        "residue 'V' at index 0",
        "share one rotation axis",
    )
    assert base_two.read_text(encoding="utf-8") == base_two_text
    assert not inserted.exists()


# ---------------------------------------------------------------------------
# Shorthand benzyl ring closure and duplicate rotamer dihedrals
# ---------------------------------------------------------------------------


def _shorthand_cb_atoms():
    return (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
        AtomSpec("C2", "C", ("C", "CA", "CB"), 1.51, 112.0, -180.0),
        AtomSpec("C3", "C", ("CA", "CB", "C2"), 1.395, 120.0, 0.0),
        AtomSpec("C4", "C", ("CB", "C2", "C3"), 1.395, 120.0, -180.0),
        AtomSpec("C5", "C", ("C2", "C3", "C4"), 1.395, 120.0, 0.0),
        AtomSpec("C6", "C", ("C3", "C4", "C5"), 1.395, 120.0, 0.0),
        AtomSpec("C7", "C", ("C4", "C5", "C6"), 1.395, 120.0, 0.0),
    )


def test_shorthand_benzyl_ring_closure_rotamer_rejection_and_validation():
    atoms = _shorthand_cb_atoms()
    adjacency = chemical_ring_adjacency(atoms, context="shorthand")
    assert "C7" in adjacency["C2"]
    for atom_b, atom_c in (
        ("C2", "C3"),
        ("C3", "C4"),
        ("C4", "C5"),
        ("C5", "C6"),
        ("C6", "C7"),
    ):
        assert bond_is_in_ring(atom_b, atom_c, adjacency)
    assert not bond_is_in_ring("CB", "C2", adjacency)

    for dihedral in (
        ("CB", "C2", "C3", "C4"),
        ("C2", "C3", "C4", "C5"),
        ("C5", "C6", "C7", "C2"),
    ):
        with pytest.raises(ValueError, match="chemical ring"):
            normalize_rotamer_dihedrals(
                [dihedral], atoms, context="shorthand", parent="A"
            )
    assert normalize_rotamer_dihedrals(
        [("CA", "CB", "C2", "C3")],
        atoms,
        context="shorthand",
        parent="A",
    ) == (("CA", "CB", "C2", "C3"),)

    ring_spec = ResidueSpec(
        key="custom:SHBZR",
        pdb_name="SBR",
        parent="A",
        chirality="L",
        atoms=atoms,
        rotamer_dihedrals=(("CB", "C2", "C3", "C4"),),
    )
    with pytest.raises(ValueError, match="chemical ring"):
        ResidueCatalog(custom_specs={"SHBZR": ring_spec})

    valid_spec = ResidueSpec(
        key="custom:SHBZE",
        pdb_name="SBE",
        parent="A",
        chirality="L",
        atoms=atoms,
        rotamer_dihedrals=(("CA", "CB", "C2", "C3"),),
    )
    catalog = ResidueCatalog(custom_specs={"SHBZE": valid_spec})
    default_structure = build_peptide(
        ["custom:SHBZE"], catalog=catalog
    )
    rotated_structure = build_peptide(
        ["custom:SHBZE"], rotamers={0: [70.0]}, catalog=catalog
    )
    for structure in (default_structure, rotated_structure):
        report = validate_structure(
            structure,
            sequence=["custom:SHBZE"],
            catalog=catalog,
        )
        assert report.ok and report.issues == [], report.summary()

    def coords(structure):
        residue = next(structure[0]["A"].get_residues())
        return {
            atom.get_name(): atom.coord for atom in residue.get_atoms()
        }

    default_coords = coords(default_structure)
    rotated_coords = coords(rotated_structure)
    assert np.linalg.norm(
        default_coords["C2"] - default_coords["C7"]
    ) == pytest.approx(1.395, abs=1e-6)
    assert np.linalg.norm(
        rotated_coords["C2"] - rotated_coords["C7"]
    ) == pytest.approx(1.395, abs=1e-6)
    assert np.linalg.norm(
        default_coords["C3"] - rotated_coords["C3"]
    ) > 0.5

    # OG-anchored shorthand chain (C2 attached directly to OG) gets the same
    # ring detection and accepts its exocyclic OG-C2 bond.
    og_atoms = (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 120.0),
        AtomSpec("OG", "O", ("N", "CA", "CB"), 1.43, 110.0, 60.0),
        AtomSpec("C2", "C", ("CA", "CB", "OG"), 1.51, 112.0, -180.0),
        AtomSpec("C3", "C", ("CB", "OG", "C2"), 1.395, 120.0, 0.0),
        AtomSpec("C4", "C", ("OG", "C2", "C3"), 1.395, 120.0, -180.0),
        AtomSpec("C5", "C", ("C2", "C3", "C4"), 1.395, 120.0, 0.0),
        AtomSpec("C6", "C", ("C3", "C4", "C5"), 1.395, 120.0, 0.0),
        AtomSpec("C7", "C", ("C4", "C5", "C6"), 1.395, 120.0, 0.0),
    )
    with pytest.raises(ValueError, match="chemical ring"):
        normalize_rotamer_dihedrals(
            [("OG", "C2", "C3", "C4")],
            og_atoms,
            context="OG shorthand",
            parent="S",
        )
    assert normalize_rotamer_dihedrals(
        [("CB", "OG", "C2", "C3")],
        og_atoms,
        context="OG shorthand",
        parent="S",
    ) == (("CB", "OG", "C2", "C3"),)

    # Broken or unrelated chains receive no closure.
    base_atoms = residue_library.get_residue_spec("C:benzylation").atoms
    broken_atoms = tuple(
        AtomSpec(
            "C7",
            atom.element,
            ("C1", "C2", "C5"),
            atom.length,
            atom.angle,
            atom.dihedral,
        )
        if atom.name == "C7"
        else atom
        for atom in base_atoms
    )
    broken_adjacency = chemical_ring_adjacency(
        broken_atoms, parent="C", context="broken benzyl"
    )
    assert "C7" not in broken_adjacency["C2"]
    assert not bond_is_in_ring("C2", "C3", broken_adjacency)
    for key in ("K:acetylation", "K:malonylation"):
        unrelated = residue_library.get_residue_spec(key).atoms
        unrelated_adjacency = chemical_ring_adjacency(
            unrelated, parent="K", context=key
        )
        assert not (
            "C2" in unrelated_adjacency
            and "C7" in unrelated_adjacency["C2"]
        )
        parents = placement_parent_map(unrelated, key)
        assert parents.get("C1") is not None
        assert "C4" not in parents

    # Library benzylation with C1 keeps its closure and exocyclic C1-C2 bond.
    library_atoms = residue_library.get_residue_spec(
        "C:benzylation"
    ).atoms
    assert normalize_rotamer_dihedrals(
        [("SG", "C1", "C2", "C3")],
        library_atoms,
        context="library benzyl",
        parent="C",
    ) == (("SG", "C1", "C2", "C3"),)
    with pytest.raises(ValueError, match="chemical ring"):
        normalize_rotamer_dihedrals(
            [("C1", "C2", "C3", "C4")],
            library_atoms,
            context="library benzyl",
            parent="C",
        )


def _ser_tree_atoms():
    return (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.6618),
        AtomSpec("OG", "O", ("N", "CA", "CB"), 1.417, 110.773, -63.3),
    )


def _thr_tree_atoms():
    return (
        AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 123.0953),
        AtomSpec("OG1", "O", ("N", "CA", "CB"), 1.43, 109.18, 60.0),
        AtomSpec("CG2", "C", ("N", "CA", "CB"), 1.53, 111.13, -60.3),
    )


def test_duplicate_rotamer_dihedrals_rejected_at_normalization_and_loaders(
    workdir,
):
    ser_atoms = _ser_tree_atoms()
    for duplicate in (
        [("N", "CA", "CB", "OG"), ("N", "CA", "CB", "OG")],
        [("N", "CA", "CB", "OG"), ("OG", "CB", "CA", "N")],
    ):
        with pytest.raises(ValueError) as excinfo:
            normalize_rotamer_dihedrals(
                duplicate,
                ser_atoms,
                context="residue 'custom:DUP'",
                parent="S",
            )
        message = str(excinfo.value)
        assert "residue 'custom:DUP'" in message
        assert "rotamer_dihedrals[1]" in message
        assert "duplicate rotamer dihedral" in message

    thr_atoms = _thr_tree_atoms()
    valid = [
        ("N", "CA", "CB", "OG1"),
        ("C", "CA", "CB", "CG2"),
    ]
    assert normalize_rotamer_dihedrals(
        valid, thr_atoms, context="valid dihedrals", parent="T"
    ) == (("N", "CA", "CB", "OG1"), ("C", "CA", "CB", "CG2"))

    atom_dicts = [
        {
            "name": "CB",
            "element": "C",
            "refs": ["N", "C", "CA"],
            "length": 1.52,
            "angle": 109.5,
            "dihedral": 122.6618,
        },
        {
            "name": "OG",
            "element": "O",
            "refs": ["N", "CA", "CB"],
            "length": 1.417,
            "angle": 110.773,
            "dihedral": -63.3,
        },
    ]
    with pytest.raises(ValueError) as excinfo:
        residue_spec_from_dict(
            {
                "pdb_name": "MBD",
                "parent": "S",
                "chirality": "L",
                "atoms": atom_dicts,
                "rotamer_dihedrals": [
                    ["N", "CA", "CB", "OG"],
                    ["OG", "CB", "CA", "N"],
                ],
            },
            key="custom:MBD",
        )
    message = str(excinfo.value)
    assert "custom:MBD" in message
    assert "duplicate rotamer dihedral" in message

    custom_json = write_json(
        workdir / "duplicate.json",
        {
            "schema_version": 1,
            "residues": {
                "MBD": {
                    "pdb_name": "MBD",
                    "parent": "S",
                    "chirality": "L",
                    "atoms": atom_dicts,
                    "rotamer_dihedrals": [
                        ["N", "CA", "CB", "OG"],
                        ["OG", "CB", "CA", "N"],
                    ],
                }
            },
        },
    )
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog.from_files([custom_json])
    message = str(excinfo.value)
    assert "custom:MBD" in message
    assert "duplicate rotamer dihedral" in message

    duplicate_spec = ResidueSpec(
        key="custom:DUP",
        pdb_name="DUP",
        parent="S",
        chirality="L",
        atoms=ser_atoms,
        rotamer_dihedrals=(
            ("N", "CA", "CB", "OG"),
            ("OG", "CB", "CA", "N"),
        ),
    )
    with pytest.raises(ValueError) as excinfo:
        ResidueCatalog(custom_specs={"DUP": duplicate_spec})
    assert "duplicate rotamer dihedral" in str(excinfo.value)

    geo = SpecGeo(duplicate_spec, Geometry.geometry("S"))
    original_spec = geo.spec
    with pytest.raises(ValueError, match="duplicate rotamer dihedral"):
        apply_rotamers(geo, [70.0, 45.0], residue="custom:DUP", index=0)
    assert geo.spec is original_spec
    assert geo.spec == duplicate_spec
