"""Tests for the format-aware structure IO helpers in ``io.py``.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import pathlib
import tempfile

import pytest

from PeptideConstructor import build_peptide
from PeptideConstructor import io as structure_io
from PeptideConstructor.io import (
    STRUCTURE_FORMATS,
    format_from_path,
    parse_structure,
    read_pdb_header_lines,
    structure_format_description,
    structure_to_text,
)

TESTS_DIR = pathlib.Path(__file__).resolve().parent


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


def residue_names(structure):
    return [residue.get_resname() for residue in structure[0]["A"]]


def test_structure_formats_constant():
    assert STRUCTURE_FORMATS == ("pdb", "mmcif")


@pytest.mark.parametrize(
    "path,expected",
    [
        ("model.pdb", "pdb"),
        ("model.PDB", "pdb"),
        ("model.ent", "pdb"),
        ("model.cif", "mmcif"),
        ("model.CIF", "mmcif"),
        ("model.mmcif", "mmcif"),
        ("dir/model.MMCIF", "mmcif"),
    ],
)
def test_format_from_path_infers_known_suffixes(path, expected):
    assert format_from_path(path) == expected
    assert format_from_path(pathlib.Path(path)) == expected


@pytest.mark.parametrize(
    "explicit,expected",
    [
        ("pdb", "pdb"),
        ("PDB", "pdb"),
        (".pdb", "pdb"),
        ("ent", "pdb"),
        ("mmcif", "mmcif"),
        ("MMCIF", "mmcif"),
        ("cif", "mmcif"),
        (".cif", "mmcif"),
        (".mmcif", "mmcif"),
        (" mmcif ", "mmcif"),
    ],
)
def test_format_from_path_explicit_wins_and_accepts_aliases(
    explicit, expected
):
    assert format_from_path("model.unknown", explicit=explicit) == expected
    assert format_from_path("model.pdb", explicit=explicit) == expected


@pytest.mark.parametrize("path", ["", "   ", None, 7, b"model.pdb"])
def test_format_from_path_rejects_invalid_path(path):
    if path == b"model.pdb":
        # os.fspath accepts bytes but the helper requires a text path.
        with pytest.raises(ValueError, match="string path"):
            format_from_path(path)
    else:
        with pytest.raises(ValueError):
            format_from_path(path)


@pytest.mark.parametrize("explicit", ["", "xyz", ".json", 1, True, b"pdb"])
def test_format_from_path_rejects_invalid_explicit_format(explicit):
    with pytest.raises(ValueError, match="format"):
        format_from_path("model.pdb", explicit=explicit)


@pytest.mark.parametrize("path", ["model", "model.xyz", "model.pdb.gz"])
def test_format_from_path_rejects_unknown_suffix(path):
    with pytest.raises(ValueError, match="Cannot infer structure format"):
        format_from_path(path)
    assert format_from_path(path, explicit="pdb") == "pdb"


def test_structure_format_description():
    assert structure_format_description() == "PDB"
    assert structure_format_description("pdb") == "PDB"
    assert structure_format_description("mmcif") == "mmCIF"
    assert structure_format_description(".cif") == "mmCIF"
    with pytest.raises(ValueError):
        structure_format_description("mol2")


def test_structure_to_text_pdb_and_roundtrip(temp_dir):
    structure = build_peptide("AG")
    text = structure_to_text(structure, "pdb")
    assert isinstance(text, str)
    assert text.startswith("ATOM")
    assert "\r\n" not in text
    path = temp_dir / "roundtrip.pdb"
    path.write_text(text, encoding="utf-8")

    loaded = parse_structure(path)
    assert residue_names(loaded) == ["ALA", "GLY"]
    assert loaded[0]["A"][(" ", 1, " ")]["CA"].coord == pytest.approx(
        structure[0]["A"][(" ", 1, " ")]["CA"].coord, abs=1e-3
    )
    assert loaded[0]["A"][(" ", 2, " ")]["OXT"].coord == pytest.approx(
        structure[0]["A"][(" ", 2, " ")]["OXT"].coord, abs=1e-3
    )


def test_structure_to_text_mmcif_and_roundtrip(temp_dir):
    structure = build_peptide("AG")
    text = structure_to_text(structure, "mmcif")
    assert isinstance(text, str)
    assert "data_" in text
    assert "_atom_site." in text
    path = temp_dir / "roundtrip.cif"
    path.write_text(text, encoding="utf-8")

    loaded = parse_structure(path)
    assert residue_names(loaded) == ["ALA", "GLY"]
    assert loaded[0]["A"][(" ", 1, " ")]["CA"].coord == pytest.approx(
        structure[0]["A"][(" ", 1, " ")]["CA"].coord, abs=1e-3
    )


def test_structure_to_text_pdb_prepends_header_lines_verbatim():
    structure = build_peptide("A")
    header_lines = [
        "HEADER    TEST PEPTIDE\n",
        "REMARK   1 GENERATED\n",
        "USER  Sequence : 1A \n",
    ]
    text = structure_to_text(
        structure, "pdb", header_lines=header_lines
    )
    assert text.startswith("".join(header_lines))
    assert text[len("".join(header_lines)):].startswith("ATOM")
    assert not text.startswith("HEADER" + "\n")


def test_structure_to_text_pdb_header_lines_without_newline_get_newline():
    structure = build_peptide("A")
    text = structure_to_text(
        structure, "pdb", header_lines=["REMARK   1 NO NEWLINE"]
    )
    assert text.startswith("REMARK   1 NO NEWLINE\nATOM")


def test_structure_to_text_pdb_header_lines_accept_crlf():
    structure = build_peptide("A")
    text = structure_to_text(
        structure, "pdb", header_lines=["REMARK   1 CRLF\r\n"]
    )
    assert text.startswith("REMARK   1 CRLF\r\nATOM")


@pytest.mark.parametrize(
    "header_lines",
    [
        "REMARK   1 STRING NOT LIST\n",
        ["REMARK   1 OK\n", 7],
        ["REMARK   1 LINE ONE\nREMARK   2 LINE TWO\n"],
        ["REMARK   1 NUL\x00\n"],
        {"REMARK": "x"},
    ],
)
def test_structure_to_text_rejects_invalid_header_lines(header_lines):
    with pytest.raises(ValueError, match="header_lines"):
        structure_to_text(build_peptide("A"), "pdb", header_lines=header_lines)


def test_structure_to_text_mmcif_preserves_header_lines(temp_dir):
    structure = build_peptide("AG")
    header_lines = ["USER  Sequence : 1A \n"]
    with_header = structure_to_text(
        structure, "mmcif", header_lines=header_lines
    )
    without_header = structure_to_text(structure, "mmcif")
    assert with_header != without_header
    assert with_header.endswith(without_header)
    assert "#PCHEADER USER  Sequence : 1A \n" in with_header
    path = temp_dir / "preserved.cif"
    path.write_text(with_header, encoding="utf-8")
    assert read_pdb_header_lines(path) == header_lines
    assert residue_names(parse_structure(path)) == ["ALA", "GLY"]


@pytest.mark.parametrize("format_value", ["pdb", "mmcif"])
def test_structure_to_text_rejects_bad_structure_or_format(format_value):
    with pytest.raises(ValueError, match="structure"):
        structure_to_text(None, format_value)
    with pytest.raises(ValueError, match="format"):
        structure_to_text(build_peptide("A"), "mol2")


def test_parse_structure_explicit_format_overrides_suffix(temp_dir):
    structure = build_peptide("AG")
    pdb_text = structure_to_text(structure, "pdb")
    misleading = temp_dir / "actually_pdb.cif"
    misleading.write_text(pdb_text, encoding="utf-8")

    with pytest.raises(ValueError, match="mmCIF"):
        parse_structure(misleading)
    loaded = parse_structure(misleading, format="pdb")
    assert residue_names(loaded) == ["ALA", "GLY"]

    misleading_pdb = temp_dir / "actually_mmcif.pdb"
    misleading_pdb.write_text(
        structure_to_text(structure, "mmcif"), encoding="utf-8"
    )
    loaded_cif = parse_structure(misleading_pdb, format="mmcif")
    assert residue_names(loaded_cif) == ["ALA", "GLY"]


def test_parse_structure_path_and_parse_errors(temp_dir):
    with pytest.raises(ValueError):
        parse_structure("")
    with pytest.raises(ValueError, match="Cannot infer structure format"):
        parse_structure(str(temp_dir / "unknown.xyz"))

    missing = temp_dir / "missing.pdb"
    with pytest.raises(FileNotFoundError, match="missing.pdb"):
        parse_structure(missing)

    directory = temp_dir / "directory.pdb"
    directory.mkdir()
    with pytest.raises(ValueError, match="not a regular file"):
        parse_structure(directory)

    broken = temp_dir / "broken.pdb"
    broken.write_text("ATOM      1  N   ALA A   1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="broken.pdb"):
        parse_structure(broken)

    broken_cif = temp_dir / "broken.cif"
    broken_cif.write_text("data_TEST\n_bad_row\n", encoding="utf-8")
    with pytest.raises(ValueError, match="broken.cif"):
        parse_structure(broken_cif)


def test_parse_structure_does_not_mutate_existing_structures(temp_dir):
    original = build_peptide("A")
    before = [
        (residue.get_id(), tuple(atom.coord))
        for residue in original[0]["A"]
        for atom in residue.get_atoms()
    ]
    path = temp_dir / "model.pdb"
    path.write_text(structure_to_text(original, "pdb"), encoding="utf-8")
    parse_structure(path)
    after = [
        (residue.get_id(), tuple(atom.coord))
        for residue in original[0]["A"]
        for atom in residue.get_atoms()
    ]
    assert before == after


def test_read_pdb_header_lines_preserves_preamble_verbatim(temp_dir):
    path = temp_dir / "headed.pdb"
    preamble = [
        "HEADER    TEST PEPTIDE                          01-JAN-00   TST\n",
        "TITLE     A TEST STRUCTURE\n",
        "REMARK   1 GENERATED\n",
        "\n",
        "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n",
        "USER  Sequence : 1A \n",
        "SEQRES   1 A    1  ALA\n",
    ]
    body = structure_to_text(build_peptide("A"), "pdb")
    path.write_text("".join(preamble) + body, encoding="utf-8")
    assert read_pdb_header_lines(path) == preamble
    assert read_pdb_header_lines(str(path)) == preamble


@pytest.mark.parametrize(
    "record",
    ["ATOM  ", "HETATM", "MODEL ", "TER   ", "END   ", "CONECT", "MASTER"],
)
def test_read_pdb_header_lines_stops_at_first_data_record(temp_dir, record):
    path = temp_dir / "record_{}.pdb".format(record.strip())
    preamble = ["REMARK   1 HEADER\n", "USER  test\n"]
    path.write_text(
        "".join(preamble)
        + record
        + "     1\n"
        + "ATOM      1  N   ALA A   1\n",
        encoding="utf-8",
    )
    assert read_pdb_header_lines(path) == preamble


def test_read_pdb_header_lines_empty_beginning_with_data_or_mmcif(temp_dir):
    empty = temp_dir / "empty.pdb"
    empty.write_text("", encoding="utf-8")
    assert read_pdb_header_lines(empty) == []

    whitespace = temp_dir / "whitespace.pdb"
    whitespace.write_text("\n   \n", encoding="utf-8")
    assert read_pdb_header_lines(whitespace) == []

    starts_atom = temp_dir / "starts_atom.pdb"
    starts_atom.write_text(
        structure_to_text(build_peptide("A"), "pdb"), encoding="utf-8"
    )
    assert read_pdb_header_lines(starts_atom) == []

    cif = temp_dir / "model.cif"
    cif.write_text(
        "data_TEST\n#\nATOM    should not matter\n", encoding="utf-8"
    )
    assert read_pdb_header_lines(cif) == []

    cif_named_pdb = temp_dir / "cif_named.pdb"
    cif_named_pdb.write_text(
        "data_TEST\n_entry.id TEST\n", encoding="utf-8"
    )
    # mmCIF content returns [] even when the path suffix is misleading.
    assert read_pdb_header_lines(cif_named_pdb) == []

    cif_no_suffix = temp_dir / "cif_content"
    cif_no_suffix.write_text(
        "data_TEST\n_entry.id TEST\n", encoding="utf-8"
    )
    assert read_pdb_header_lines(cif_no_suffix) == []

    pdb_no_suffix = temp_dir / "pdb_content"
    pdb_no_suffix.write_text(
        "REMARK   1 TEST\n" + structure_to_text(build_peptide("A"), "pdb"),
        encoding="utf-8",
    )
    assert read_pdb_header_lines(pdb_no_suffix) == ["REMARK   1 TEST\n"]


def test_read_pdb_header_lines_preserves_crlf_and_missing_trailing_newline(
    temp_dir,
):
    path = temp_dir / "crlf.pdb"
    path.write_bytes(
        b"REMARK   1 CRLF\r\nUSER  Sequence : 1A \r\nATOM      1  N   ALA A   1\r\n"
    )
    assert read_pdb_header_lines(path) == [
        "REMARK   1 CRLF\r\n",
        "USER  Sequence : 1A \r\n",
    ]

    no_atom = temp_dir / "header_only.pdb"
    no_atom.write_text("REMARK   1 ONLY", encoding="utf-8")
    assert read_pdb_header_lines(no_atom) == ["REMARK   1 ONLY"]


def test_read_pdb_header_lines_errors(temp_dir):
    with pytest.raises(ValueError):
        read_pdb_header_lines("")
    missing = temp_dir / "missing.pdb"
    with pytest.raises(FileNotFoundError, match="missing.pdb"):
        read_pdb_header_lines(missing)
    directory = temp_dir / "directory.pdb"
    directory.mkdir()
    with pytest.raises(ValueError, match="not a regular file"):
        read_pdb_header_lines(directory)


def test_module_exports_expected_helpers():
    for name in (
        "STRUCTURE_FORMATS",
        "format_from_path",
        "structure_format_description",
        "parse_structure",
        "structure_to_text",
        "read_pdb_header_lines",
    ):
        assert hasattr(structure_io, name)
