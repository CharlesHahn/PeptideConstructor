"""Round-2 tests for mmCIF metadata, multi-chain layouts and altloc handling.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import copy
import io
import math
import pathlib
import tempfile

import pytest
from Bio.PDB import MMCIFIO, PDBIO
from Bio.PDB.Model import Model

from PeptideConstructor import (
    append_residue,
    build_multi_chain,
    build_peptide,
    infer_sequence_tokens,
    insert_residue,
    insert_residues,
    validate_structure,
)
from PeptideConstructor import io as structure_io
from PeptideConstructor.io import (
    parse_structure,
    read_pdb_header_lines,
    read_structure_header_lines,
    structure_to_text,
)
from PeptideConstructor.validation import (
    check_interchain_clashes,
    validate_structure_chains,
    validate_structure_models,
)

TESTS_DIR = pathlib.Path(__file__).resolve().parent


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


def chain_coords(structure, model_id=0, chain_id="A"):
    return [
        (residue.get_id(), atom.get_id(), tuple(float(v) for v in atom.coord))
        for residue in structure[model_id][chain_id].get_residues()
        for atom in residue.get_atoms()
    ]


def chain_signature(structure, model_id=0, chain_id="A"):
    return [
        (
            residue.get_id(),
            residue.get_resname(),
            tuple(
                (atom.get_id(), tuple(float(v) for v in atom.coord))
                for atom in residue.get_atoms()
            ),
        )
        for residue in structure[model_id][chain_id].get_residues()
    ]


def assert_offset_coords(actual, expected, offset):
    assert len(actual) == len(expected)
    for (rid_a, name_a, coord_a), (rid_e, name_e, coord_e) in zip(
        actual, expected
    ):
        assert rid_a == rid_e
        assert name_a == name_e
        for axis in range(3):
            assert coord_a[axis] == pytest.approx(
                coord_e[axis] + offset[axis], abs=1e-9
            )


def assert_close_coords(actual, expected, abs_tol=1e-3):
    assert len(actual) == len(expected)
    for (rid_a, name_a, coord_a), (rid_e, name_e, coord_e) in zip(
        actual, expected
    ):
        assert rid_a == rid_e
        assert name_a == name_e
        for axis in range(3):
            assert coord_a[axis] == pytest.approx(
                coord_e[axis], abs=abs_tol
            )


def altloc_pdb_text(structure, targets):
    """Return PDB text where each target atom has altloc A and B records.

    ``targets`` is an iterable of ``(resname, resseq, atom_name, shift)``.
    The A conformer keeps the original coordinates (occupancy 0.60); the B
    conformer is shifted by ``shift`` (occupancy 0.40).
    """
    lookup = {}
    for resname, resseq, atom_name, shift in targets:
        lookup[(resname, resseq, atom_name)] = tuple(
            float(value) for value in shift
        )
    output = []
    for line in structure_to_text(structure, "pdb").splitlines(True):
        if line[:6].strip() in ("ATOM", "HETATM"):
            key = (
                line[17:20].strip(),
                int(line[22:26]),
                line[12:16].strip(),
            )
            if key in lookup:
                shift = lookup[key]
                x = float(line[30:38]) + shift[0]
                y = float(line[38:46]) + shift[1]
                z = float(line[46:54]) + shift[2]
                alt_a = (
                    line[:16]
                    + "A"
                    + line[17:54]
                    + "{:6.2f}".format(0.60)
                    + line[60:]
                )
                alt_b = (
                    line[:16]
                    + "B"
                    + line[17:30]
                    + "{:8.3f}{:8.3f}{:8.3f}".format(x, y, z)
                    + "{:6.2f}".format(0.40)
                    + line[60:]
                )
                output.append(alt_a)
                output.append(alt_b)
                continue
        output.append(line)
    return "".join(output)


def altloc_coords(residue, atom_name):
    atom = residue[atom_name]
    assert hasattr(atom, "disordered_get_id_list")
    return {
        child.get_altloc(): tuple(float(v) for v in child.get_coord())
        for child in atom.disordered_get_list()
    }


def assert_coord_dict_close(actual, expected, abs_tol=1e-3):
    assert set(actual) == set(expected)
    for key in actual:
        for axis in range(3):
            assert actual[key][axis] == pytest.approx(
                expected[key][axis], abs=abs_tol
            )


def disordered_residue_pdb_text(structure):
    """Turn residue 2 of a two-ALA structure into an ALA/SER point mutation."""
    lines = structure_to_text(structure, "pdb").splitlines(True)
    head = []
    residue_two = []
    tail = []
    for line in lines:
        if line.startswith("TER") or line.startswith("END"):
            tail.append(line)
        elif line.startswith("ATOM") and int(line[22:26]) == 2:
            residue_two.append(line)
        else:
            head.append(line)
    grouped = []
    for line in residue_two:
        grouped.append(
            line[:16]
            + "A"
            + line[17:54]
            + "{:6.2f}".format(0.60)
            + line[60:]
        )
    for line in residue_two:
        grouped.append(
            line[:16]
            + "B"
            + "SER"
            + line[20:54]
            + "{:6.2f}".format(0.40)
            + line[60:]
        )
    return "".join(head + grouped + tail)


# ---------------------------------------------------------------------------
# mmCIF metadata/header preservation
# ---------------------------------------------------------------------------


def test_mmcif_header_lines_roundtrip_user_remark_and_parse(temp_dir):
    structure = build_peptide("AG")
    header_lines = [
        "HEADER    TEST PEPTIDE                          01-JAN-00   TST\n",
        "TITLE     A TEST STRUCTURE\n",
        "REMARK   1 GENERATED BY TEST\n",
        "USER  Sequence : 2AG \n",
        "\n",
        "REMARK   1 CRLF\r\n",
    ]
    text = structure_to_text(
        structure, "mmcif", header_lines=header_lines
    )
    without_header = structure_to_text(structure, "mmcif")
    assert text.endswith(without_header)
    prefix = text[: len(text) - len(without_header)]
    assert prefix.splitlines(keepends=True) == [
        "#PCHEADER " + line for line in header_lines
    ]
    path = temp_dir / "headed.cif"
    path.write_bytes(text.encode("utf-8"))
    assert read_structure_header_lines(path) == header_lines
    assert read_structure_header_lines(str(path)) == header_lines
    assert read_pdb_header_lines(path) == header_lines

    loaded = parse_structure(path)
    assert [residue.get_resname() for residue in loaded[0]["A"]] == [
        "ALA",
        "GLY",
    ]
    assert_close_coords(chain_coords(loaded), chain_coords(structure))
    report = validate_structure(loaded, sequence="AG")
    assert report.ok, report.summary()


def test_mmcif_header_build_append_rewrite_via_io_helpers(temp_dir):
    original_header = [
        "HEADER    TEST PEPTIDE                          01-JAN-00   TST\n",
        "REMARK   1 GENERATED\n",
        "USER  Sequence : 2AG \n",
    ]
    pdb_path = temp_dir / "input.pdb"
    pdb_path.write_text(
        structure_to_text(
            build_peptide("AG"), "pdb", header_lines=original_header
        ),
        encoding="utf-8",
    )
    assert read_structure_header_lines(pdb_path) == original_header
    assert read_pdb_header_lines(pdb_path) == original_header

    structure = parse_structure(pdb_path)
    append_residue(structure, "K")
    updated_header = [
        "REMARK   1 GENERATED\n",
        "USER  Sequence : 3AGK \n",
    ]
    cif_path = temp_dir / "appended.cif"
    cif_path.write_text(
        structure_to_text(
            structure, "mmcif", header_lines=updated_header
        ),
        encoding="utf-8",
    )
    assert read_structure_header_lines(cif_path) == updated_header
    assert read_pdb_header_lines(cif_path) == updated_header
    loaded = parse_structure(cif_path)
    assert [residue.get_resname() for residue in loaded[0]["A"]] == [
        "ALA",
        "GLY",
        "LYS",
    ]
    assert infer_sequence_tokens(loaded) == ["A", "G", "K"]
    report = validate_structure(loaded, sequence="AGK")
    assert report.ok, report.summary()

    # Existing PDB header behavior is unchanged.
    pdb_text = structure_to_text(
        structure, "pdb", header_lines=updated_header
    )
    assert pdb_text.startswith("".join(updated_header))
    assert pdb_text[len("".join(updated_header)):].startswith("ATOM")

    # Full mmCIF roundtrip: parse, preserve header via helper, prepend.
    preserved_source = temp_dir / "preserved_input.cif"
    preserved_source.write_text(
        structure_to_text(
            build_peptide("AG"), "mmcif", header_lines=original_header
        ),
        encoding="utf-8",
    )
    preserved = read_structure_header_lines(preserved_source)
    assert preserved == original_header
    mmcif_structure = parse_structure(preserved_source)
    append_residue(mmcif_structure, "K", terminus="N")
    preserved_output = temp_dir / "preserved_output.cif"
    preserved_output.write_text(
        structure_to_text(
            mmcif_structure, "mmcif", header_lines=preserved
        ),
        encoding="utf-8",
    )
    assert read_structure_header_lines(preserved_output) == original_header
    reloaded = parse_structure(preserved_output)
    assert [residue.get_resname() for residue in reloaded[0]["A"]] == [
        "LYS",
        "ALA",
        "GLY",
    ]


def test_mmcif_header_validation_and_empty_header_behavior():
    structure = build_peptide("AG")
    without_header = structure_to_text(structure, "mmcif")
    without_header_pdb = structure_to_text(structure, "pdb")
    for empty in (None, [], ()):
        assert (
            structure_to_text(structure, "mmcif", header_lines=empty)
            == without_header
        )
        assert (
            structure_to_text(structure, "pdb", header_lines=empty)
            == without_header_pdb
        )

    invalid_headers = (
        "REMARK   1 STRING NOT LIST\n",
        ["REMARK   1 OK\n", 7],
        ["REMARK   1 LINE ONE\nREMARK   2 LINE TWO\n"],
        ["REMARK   1 NUL\x00\n"],
        ["REMARK   1 EMBEDDED\rRETURN\n"],
        ["REMARK   1 CTRL\x01\n"],
        ["REMARK   1 VERTICAL\x0bTAB\n"],
        ["REMARK   1 DEL\x7f\n"],
        ["REMARK   1 LS\u2028SEPARATOR\n"],
        {"REMARK": "x"},
    )
    for header_lines in invalid_headers:
        with pytest.raises(ValueError, match="header_lines"):
            structure_to_text(
                structure, "mmcif", header_lines=header_lines
            )
        with pytest.raises(ValueError, match="header_lines"):
            structure_to_text(structure, "pdb", header_lines=header_lines)

    text = structure_to_text(
        structure, "mmcif", header_lines=["REMARK   1 NO NEWLINE"]
    )
    assert text.startswith("#PCHEADER REMARK   1 NO NEWLINE\n")
    tabbed = ["REMARK   1\tTAB\tALLOWED\n"]
    for format_name in ("pdb", "mmcif"):
        text = structure_to_text(
            structure, format_name, header_lines=tabbed
        )
        assert "REMARK   1\tTAB\tALLOWED" in text


def test_structure_to_text_without_header_lines_matches_biopython_writers():
    structure = build_peptide("AG")
    for format_name, writer_class in (
        ("pdb", PDBIO),
        ("mmcif", MMCIFIO),
    ):
        buffer = io.StringIO()
        writer = writer_class()
        writer.set_structure(structure)
        writer.save(buffer)
        expected = buffer.getvalue()
        assert structure_to_text(structure, format_name) == expected
        assert (
            structure_to_text(structure, format_name, header_lines=None)
            == expected
        )
        assert (
            structure_to_text(structure, format_name, header_lines=[])
            == expected
        )


def test_read_structure_header_lines_detection_and_errors(temp_dir):
    with pytest.raises(ValueError):
        read_structure_header_lines("")
    missing = temp_dir / "missing.pdb"
    with pytest.raises(FileNotFoundError, match="missing.pdb"):
        read_structure_header_lines(missing)
    directory = temp_dir / "directory.cif"
    directory.mkdir()
    with pytest.raises(ValueError, match="not a regular file"):
        read_structure_header_lines(directory)

    empty = temp_dir / "empty.cif"
    empty.write_text("", encoding="utf-8")
    assert read_structure_header_lines(empty) == []

    normal_cif = temp_dir / "normal.cif"
    normal_cif.write_text(
        structure_to_text(build_peptide("A"), "mmcif"), encoding="utf-8"
    )
    assert read_structure_header_lines(normal_cif) == []
    assert read_pdb_header_lines(normal_cif) == []

    # mmCIF content with preserved headers is detected by content even when
    # the path suffix is misleading.
    misnamed = temp_dir / "misnamed.pdb"
    misnamed.write_text(
        structure_to_text(
            build_peptide("A"),
            "mmcif",
            header_lines=["USER  Sequence : 1A \n"],
        ),
        encoding="utf-8",
    )
    assert read_structure_header_lines(misnamed) == [
        "USER  Sequence : 1A \n"
    ]

    pdb_path = temp_dir / "headed.pdb"
    preamble = ["REMARK   1 HEADER\n", "USER  test\n"]
    pdb_path.write_text(
        "".join(preamble)
        + structure_to_text(build_peptide("A"), "pdb"),
        encoding="utf-8",
    )
    assert read_structure_header_lines(pdb_path) == preamble
    assert read_pdb_header_lines(pdb_path) == preamble

    assert "read_structure_header_lines" in structure_io.__all__
    assert hasattr(structure_io, "read_structure_header_lines")


# ---------------------------------------------------------------------------
# Multi-chain layout and offset options
# ---------------------------------------------------------------------------


def test_build_multi_chain_layout_x_matches_default_and_spacing():
    chains = [
        {"chain_id": "A", "sequence": "AG"},
        {"chain_id": "B", "sequence": "K"},
    ]
    default = build_multi_chain(chains)
    explicit = build_multi_chain(chains, layout="x")
    assert chain_coords(default, chain_id="A") == chain_coords(
        explicit, chain_id="A"
    )
    assert chain_coords(default, chain_id="B") == chain_coords(
        explicit, chain_id="B"
    )
    a_max = max(
        coord[0] for _, _, coord in chain_coords(default, chain_id="A")
    )
    b_min = min(
        coord[0] for _, _, coord in chain_coords(default, chain_id="B")
    )
    assert b_min == pytest.approx(a_max + 10.0, abs=1e-9)

    spaced = build_multi_chain(chains, spacing=4.5)
    a_max = max(
        coord[0] for _, _, coord in chain_coords(spaced, chain_id="A")
    )
    b_min = min(
        coord[0] for _, _, coord in chain_coords(spaced, chain_id="B")
    )
    assert b_min == pytest.approx(a_max + 4.5, abs=1e-9)


def test_build_multi_chain_layout_origin_uses_built_coordinates():
    standalone_a = build_peptide("AG")
    standalone_b = build_peptide("K")
    origin = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "K"},
        ],
        layout="origin",
        spacing=100.0,
    )
    origin_tight = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "K"},
        ],
        layout="origin",
        spacing=0.0,
    )
    assert chain_coords(origin, chain_id="A") == chain_coords(
        standalone_a, chain_id="A"
    )
    assert chain_coords(origin, chain_id="B") == chain_coords(
        standalone_b, chain_id="A"
    )
    assert chain_coords(origin, chain_id="A") == chain_coords(
        origin_tight, chain_id="A"
    )
    assert chain_coords(origin, chain_id="B") == chain_coords(
        origin_tight, chain_id="B"
    )
    a_x = [
        coord[0] for _, _, coord in chain_coords(origin, chain_id="A")
    ]
    b_x = [
        coord[0] for _, _, coord in chain_coords(origin, chain_id="B")
    ]
    assert max(b_x) > min(a_x)
    assert min(b_x) < max(a_x)


def test_build_multi_chain_offset_after_origin_and_x_layout():
    standalone_a = build_peptide("AG")
    standalone_b = build_peptide("K")
    offset_a = [1.5, -2.25, 3.0]
    offset_b = (-4.0, 0.5, 2.0)
    origin_offset = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG", "offset": offset_a},
            {"chain_id": "B", "sequence": "K", "offset": offset_b},
        ],
        layout="origin",
    )
    assert_offset_coords(
        chain_coords(origin_offset, chain_id="A"),
        chain_coords(standalone_a, chain_id="A"),
        offset_a,
    )
    assert_offset_coords(
        chain_coords(origin_offset, chain_id="B"),
        chain_coords(standalone_b, chain_id="A"),
        offset_b,
    )

    base_x = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "K"},
        ],
        layout="x",
        spacing=7.5,
    )
    offset_x = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG", "offset": [5.0, 1.0, -2.0]},
            {"chain_id": "B", "sequence": "K", "offset": [0.0, -3.0, 4.0]},
        ],
        layout="x",
        spacing=7.5,
    )
    assert_offset_coords(
        chain_coords(offset_x, chain_id="A"),
        chain_coords(base_x, chain_id="A"),
        [5.0, 1.0, -2.0],
    )
    # B's auto-packed position is computed before A's offset is applied.
    assert_offset_coords(
        chain_coords(offset_x, chain_id="B"),
        chain_coords(base_x, chain_id="B"),
        [0.0, -3.0, 4.0],
    )


def test_build_multi_chain_layout_offset_multi_model_and_roundtrip(temp_dir):
    chains = [
        {"chain_id": "A", "sequence": "AG", "offset": [2.0, 0.0, -1.0]},
        {"chain_id": "B", "sequence": "K", "offset": [-3.0, 1.5, 0.5]},
    ]
    structure = build_multi_chain(chains, layout="origin", models=2)
    assert [model.id for model in structure] == [0, 1]
    assert [chain.id for chain in structure[0]] == ["A", "B"]
    for model in structure:
        assert [chain.id for chain in model] == ["A", "B"]
        assert chain_coords(
            structure, model.id, "A"
        ) == chain_coords(structure, 0, "A")
        assert chain_coords(
            structure, model.id, "B"
        ) == chain_coords(structure, 0, "B")

    atom_model0 = structure[0]["A"][(" ", 1, " ")]["CA"]
    atom_model1 = structure[1]["A"][(" ", 1, " ")]["CA"]
    assert atom_model0 is not atom_model1
    before_model1 = tuple(float(v) for v in atom_model1.coord)
    atom_model0.set_coord(atom_model0.coord + [1.0, 2.0, 3.0])
    assert tuple(float(v) for v in atom_model1.coord) == before_model1

    # Rebuild expected coordinates from a clean structure for roundtrips.
    expected = build_multi_chain(chains, layout="origin", models=2)
    for format_name, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
        path = temp_dir / ("layout_multi_model." + suffix)
        path.write_text(
            structure_to_text(expected, format_name), encoding="utf-8"
        )
        loaded = parse_structure(path)
        assert [model.id for model in loaded] == [0, 1]
        for model_id in (0, 1):
            assert [chain.id for chain in loaded[model_id]] == ["A", "B"]
            for chain_id in ("A", "B"):
                assert_close_coords(
                    chain_coords(loaded, model_id, chain_id),
                    chain_coords(expected, model_id, chain_id),
                )

    # Input mappings and offset lists are not mutated.
    chains_snapshot = copy.deepcopy(chains)
    build_multi_chain(chains, layout="origin")
    assert chains == chains_snapshot


@pytest.mark.parametrize(
    "layout",
    ["y", "none", "x y", "", None, 1, True, [], {}],
)
def test_build_multi_chain_rejects_invalid_layout(layout):
    with pytest.raises(ValueError, match="layout"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A"}], layout=layout
        )


@pytest.mark.parametrize(
    "offset",
    [
        "1,2,3",
        {"x": 1, "y": 2, "z": 3},
        None,
        [1.0, 2.0],
        [1.0, 2.0, 3.0, 4.0],
        [True, 0.0, 0.0],
        [1.0, False, 0.0],
        [float("nan"), 0.0, 0.0],
        [0.0, float("inf"), 0.0],
        [0.0, 0.0, float("-inf")],
        [1.0, "2", 3.0],
        [[1.0], 2.0, 3.0],
    ],
)
def test_build_multi_chain_rejects_invalid_offset(offset):
    with pytest.raises(ValueError, match="offset"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "offset": offset}]
        )


def test_build_multi_chain_origin_still_validates_spacing_and_unknown_keys():
    with pytest.raises(ValueError, match="spacing"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A"}],
            layout="origin",
            spacing=-1.0,
        )
    with pytest.raises(ValueError, match="unknown key"):
        build_multi_chain(
            [{"chain_id": "A", "sequence": "A", "unknown": 1}]
        )


# ---------------------------------------------------------------------------
# Altloc behavior in append/insertion and roundtrips
# ---------------------------------------------------------------------------


def test_append_c_terminal_preserves_altlocs_and_roundtrips(temp_dir):
    source = build_peptide("AG")
    pdb_text = altloc_pdb_text(
        source,
        [
            ("ALA", 1, "CB", (0.0, 0.0, 0.5)),
            ("GLY", 2, "O", (0.0, 0.0, 0.5)),
        ],
    )
    path = temp_dir / "alt_source.pdb"
    path.write_text(pdb_text, encoding="utf-8")
    structure = parse_structure(path)
    ala = structure[0]["A"][(" ", 1, " ")]
    gly = structure[0]["A"][(" ", 2, " ")]
    assert ala["CB"].disordered_get_id_list() == ["A", "B"]
    assert gly["O"].disordered_get_id_list() == ["A", "B"]
    cb_before = altloc_coords(ala, "CB")
    gly_o_before = altloc_coords(gly, "O")
    assert ala["CB"].get_altloc() == "A"
    assert gly["O"].get_altloc() == "A"

    append_residue(structure, "K")
    residues = list(structure[0]["A"])
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "LYS",
    ]
    ala = structure[0]["A"][(" ", 1, " ")]
    gly = structure[0]["A"][(" ", 2, " ")]
    lys = structure[0]["A"][(" ", 3, " ")]
    assert altloc_coords(ala, "CB") == cb_before
    gly_o_after = altloc_coords(gly, "O")
    assert gly_o_after["B"] == gly_o_before["B"]
    assert gly_o_after["A"] != gly_o_before["A"]
    assert gly["O"].get_altloc() == "A"
    assert gly["O"].disordered_get_id_list() == ["A", "B"]
    assert lys.is_disordered() == 0
    assert all(atom.altloc == " " for atom in lys.get_atoms())
    assert infer_sequence_tokens(structure) == ["A", "G", "K"]
    report = validate_structure(structure, sequence="AGK")
    assert report.ok, report.summary()

    expected_cb = altloc_coords(ala, "CB")
    expected_o = gly_o_after
    for format_name, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
        out_path = temp_dir / ("append_alt." + suffix)
        out_path.write_text(
            structure_to_text(structure, format_name), encoding="utf-8"
        )
        loaded = parse_structure(out_path)
        assert [residue.get_resname() for residue in loaded[0]["A"]] == [
            "ALA",
            "GLY",
            "LYS",
        ]
        loaded_ala = loaded[0]["A"][(" ", 1, " ")]
        loaded_gly = loaded[0]["A"][(" ", 2, " ")]
        loaded_lys = loaded[0]["A"][(" ", 3, " ")]
        assert loaded_ala["CB"].disordered_get_id_list() == ["A", "B"]
        assert loaded_gly["O"].disordered_get_id_list() == ["A", "B"]
        assert_coord_dict_close(altloc_coords(loaded_ala, "CB"), expected_cb)
        assert_coord_dict_close(altloc_coords(loaded_gly, "O"), expected_o)
        assert loaded_lys.is_disordered() == 0
        assert infer_sequence_tokens(loaded) == ["A", "G", "K"]


def test_append_n_terminal_preserves_existing_altlocs(temp_dir):
    source = build_peptide("AG")
    path = temp_dir / "nterm_alt.pdb"
    path.write_text(
        altloc_pdb_text(
            source, [("ALA", 1, "CB", (0.0, 0.0, 0.5))]
        ),
        encoding="utf-8",
    )
    structure = parse_structure(path)
    before = chain_signature(structure)
    append_residue(structure, "K", terminus="N")
    residues = list(structure[0]["A"])
    assert [residue.get_resname() for residue in residues] == [
        "LYS",
        "ALA",
        "GLY",
    ]
    assert all(
        atom.altloc == " " for atom in residues[0].get_atoms()
    )
    assert residues[0].is_disordered() == 0
    assert chain_signature(structure)[1:] == before
    report = validate_structure(structure, sequence="KAG")
    assert report.ok, report.summary()


def test_insert_residue_relocates_all_altloc_suffix_atoms_and_roundtrips(
    temp_dir,
):
    source = build_peptide("AG")
    path = temp_dir / "insert_alt_source.pdb"
    path.write_text(
        altloc_pdb_text(
            source,
            [
                ("GLY", 2, "CA", (0.0, 0.0, 0.5)),
                ("GLY", 2, "O", (0.0, 0.0, 0.5)),
            ],
        ),
        encoding="utf-8",
    )
    structure = parse_structure(path)
    gly = structure[0]["A"][(" ", 2, " ")]
    ca_before = altloc_coords(gly, "CA")
    o_before = altloc_coords(gly, "O")
    ca_ab_before = math.dist(ca_before["A"], ca_before["B"])
    o_ab_before = math.dist(o_before["A"], o_before["B"])
    ca_o_a_before = math.dist(ca_before["A"], o_before["A"])
    ca_o_b_before = math.dist(ca_before["B"], o_before["B"])

    insert_residue(structure, "K", 1)
    residues = list(structure[0]["A"])
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "LYS",
        "GLY",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 1, "A"),
        (" ", 2, " "),
    ]
    new_residue = structure[0]["A"][(" ", 1, "A")]
    assert new_residue.is_disordered() == 0
    assert all(atom.altloc == " " for atom in new_residue.get_atoms())

    gly = structure[0]["A"][(" ", 2, " ")]
    assert gly["CA"].disordered_get_id_list() == ["A", "B"]
    assert gly["O"].disordered_get_id_list() == ["A", "B"]
    assert gly["CA"].get_altloc() == "A"
    assert gly["O"].get_altloc() == "A"
    ca_after = altloc_coords(gly, "CA")
    o_after = altloc_coords(gly, "O")
    # Every altloc child moves with the same rigid transform, preserving all
    # inter-atom distances within and between altloc conformers.
    assert math.dist(ca_after["A"], ca_after["B"]) == pytest.approx(
        ca_ab_before, abs=1e-6
    )
    assert math.dist(o_after["A"], o_after["B"]) == pytest.approx(
        o_ab_before, abs=1e-6
    )
    assert math.dist(ca_after["A"], o_after["A"]) == pytest.approx(
        ca_o_a_before, abs=1e-4
    )
    assert math.dist(ca_after["B"], o_after["B"]) == pytest.approx(
        ca_o_b_before, abs=1e-4
    )
    assert ca_after["A"] != ca_before["A"]
    assert ca_after["B"] != ca_before["B"]
    assert o_after["A"] != o_before["A"]
    assert o_after["B"] != o_before["B"]
    assert infer_sequence_tokens(structure) == ["A", "K", "G"]
    report = validate_structure(structure, sequence="AKG")
    assert report.ok, report.summary()

    expected_ca = altloc_coords(gly, "CA")
    expected_o = altloc_coords(gly, "O")
    for format_name, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
        out_path = temp_dir / ("insert_alt." + suffix)
        out_path.write_text(
            structure_to_text(structure, format_name), encoding="utf-8"
        )
        loaded = parse_structure(out_path)
        assert [residue.get_resname() for residue in loaded[0]["A"]] == [
            "ALA",
            "LYS",
            "GLY",
        ]
        loaded_gly = loaded[0]["A"][(" ", 2, " ")]
        assert loaded_gly["CA"].disordered_get_id_list() == ["A", "B"]
        assert loaded_gly["O"].disordered_get_id_list() == ["A", "B"]
        assert_coord_dict_close(
            altloc_coords(loaded_gly, "CA"), expected_ca
        )
        assert_coord_dict_close(altloc_coords(loaded_gly, "O"), expected_o)
        assert "OXT" in loaded_gly


def test_insert_updates_selected_prefix_o_and_preserves_other_altloc(
    temp_dir,
):
    source = build_peptide("AG")
    path = temp_dir / "prefix_alt.pdb"
    path.write_text(
        altloc_pdb_text(source, [("ALA", 1, "O", (0.0, 1.0, 0.0))]),
        encoding="utf-8",
    )
    structure = parse_structure(path)
    ala = structure[0]["A"][(" ", 1, " ")]
    o_before = altloc_coords(ala, "O")
    assert ala["O"].get_altloc() == "A"

    insert_residue(structure, "K", 1)
    ala = structure[0]["A"][(" ", 1, " ")]
    o_after = altloc_coords(ala, "O")
    assert o_after["B"] == o_before["B"]
    assert o_after["A"] != o_before["A"]
    assert ala["O"].disordered_get_id_list() == ["A", "B"]
    report = validate_structure(structure, sequence="AKG")
    assert report.ok, report.summary()

    for format_name, suffix in (("pdb", "pdb"), ("mmcif", "cif")):
        out_path = temp_dir / ("prefix_alt_out." + suffix)
        out_path.write_text(
            structure_to_text(structure, format_name), encoding="utf-8"
        )
        loaded = parse_structure(out_path)
        loaded_ala = loaded[0]["A"][(" ", 1, " ")]
        assert loaded_ala["O"].disordered_get_id_list() == ["A", "B"]
        assert_coord_dict_close(altloc_coords(loaded_ala, "O"), o_after)


def test_insert_relocates_disordered_residue_suffix_conformers(temp_dir):
    source = build_peptide("AA")
    path = temp_dir / "point_mutation.pdb"
    path.write_text(disordered_residue_pdb_text(source), encoding="utf-8")
    structure = parse_structure(path)
    suffix = structure[0]["A"].child_list[1]
    assert suffix.is_disordered() == 2
    conformers_before = {
        conformer.get_resname(): {
            atom.get_id(): tuple(float(v) for v in atom.get_coord())
            for atom in conformer.get_unpacked_list()
        }
        for conformer in suffix.disordered_get_list()
    }
    assert set(conformers_before) == {"ALA", "SER"}
    n_sep_before = math.dist(
        conformers_before["ALA"]["N"],
        conformers_before["SER"]["N"],
    )
    ca_o_ala_before = math.dist(
        conformers_before["ALA"]["CA"],
        conformers_before["ALA"]["O"],
    )
    ca_o_ser_before = math.dist(
        conformers_before["SER"]["CA"],
        conformers_before["SER"]["O"],
    )

    insert_residue(structure, "K", 1)
    assert [
        type(residue).__name__
        for residue in structure[0]["A"].child_list
    ] == ["Residue", "Residue", "DisorderedResidue"]
    suffix = structure[0]["A"].child_list[2]
    assert suffix.is_disordered() == 2
    conformers_after = {
        conformer.get_resname(): {
            atom.get_id(): tuple(float(v) for v in atom.get_coord())
            for atom in conformer.get_unpacked_list()
        }
        for conformer in suffix.disordered_get_list()
    }
    assert set(conformers_after) == {"ALA", "SER"}
    assert conformers_after != conformers_before
    assert math.dist(
        conformers_after["ALA"]["N"],
        conformers_after["SER"]["N"],
    ) == pytest.approx(n_sep_before, abs=1e-4)
    assert math.dist(
        conformers_after["ALA"]["CA"],
        conformers_after["ALA"]["O"],
    ) == pytest.approx(ca_o_ala_before, abs=1e-4)
    assert math.dist(
        conformers_after["SER"]["CA"],
        conformers_after["SER"]["O"],
    ) == pytest.approx(ca_o_ser_before, abs=1e-4)

    expected = conformers_after
    for format_name, suffix_name in (("pdb", "pdb"), ("mmcif", "cif")):
        out_path = temp_dir / ("point_mutation_out." + suffix_name)
        out_path.write_text(
            structure_to_text(structure, format_name), encoding="utf-8"
        )
        loaded = parse_structure(out_path)
        loaded_suffix = loaded[0]["A"].child_list[2]
        assert loaded_suffix.is_disordered() == 2
        loaded_map = {
            conformer.get_resname(): {
                atom.get_id(): tuple(float(v) for v in atom.get_coord())
                for atom in conformer.get_unpacked_list()
            }
            for conformer in loaded_suffix.disordered_get_list()
        }
        assert set(loaded_map) == {"ALA", "SER"}
        for resname in ("ALA", "SER"):
            for atom_name in ("N", "CA", "C", "O"):
                for axis in range(3):
                    expected_value = expected[resname][atom_name][axis]
                    assert loaded_map[resname][atom_name][axis] == (
                        pytest.approx(expected_value, abs=1e-3)
                    )


def test_append_c_terminal_on_disordered_residue_removes_all_oxt(temp_dir):
    source = build_peptide("AA")
    path = temp_dir / "point_mutation_append.pdb"
    path.write_text(disordered_residue_pdb_text(source), encoding="utf-8")
    structure = parse_structure(path)
    suffix = structure[0]["A"].child_list[1]
    assert suffix.is_disordered() == 2
    conformers = {
        conformer.get_resname(): conformer
        for conformer in suffix.disordered_get_list()
    }
    assert "OXT" in conformers["ALA"]
    assert "OXT" in conformers["SER"]
    ala_o_before = tuple(float(v) for v in conformers["ALA"]["O"].coord)
    ser_o_before = tuple(float(v) for v in conformers["SER"]["O"].coord)

    append_residue(structure, "K")
    assert [
        type(residue).__name__ for residue in structure[0]["A"].child_list
    ] == ["Residue", "DisorderedResidue", "Residue"]
    suffix = structure[0]["A"].child_list[1]
    conformers = {
        conformer.get_resname(): conformer
        for conformer in suffix.disordered_get_list()
    }
    assert set(conformers) == {"ALA", "SER"}
    assert "OXT" not in conformers["ALA"]
    assert "OXT" not in conformers["SER"]
    # The selected SER conformer's carbonyl O is updated for the new peptide
    # bond; the non-selected ALA altloc child is preserved verbatim.
    assert tuple(float(v) for v in conformers["ALA"]["O"].coord) == (
        ala_o_before
    )
    assert tuple(float(v) for v in conformers["SER"]["O"].coord) != (
        ser_o_before
    )
    new_residue = structure[0]["A"].child_list[2]
    assert new_residue.get_resname() == "LYS"
    assert new_residue.is_disordered() == 0
    assert new_residue.get_id() == (" ", 3, " ")
    assert "OXT" in new_residue
    assert all(atom.altloc == " " for atom in new_residue.get_atoms())

    for format_name, suffix_name in (("pdb", "pdb"), ("mmcif", "cif")):
        out_path = temp_dir / ("point_mutation_append." + suffix_name)
        out_path.write_text(
            structure_to_text(structure, format_name), encoding="utf-8"
        )
        loaded = parse_structure(out_path)
        assert [
            type(residue).__name__
            for residue in loaded[0]["A"].child_list
        ] == ["Residue", "DisorderedResidue", "Residue"]
        loaded_suffix = loaded[0]["A"].child_list[1]
        loaded_conformers = {
            conformer.get_resname(): conformer
            for conformer in loaded_suffix.disordered_get_list()
        }
        assert set(loaded_conformers) == {"ALA", "SER"}
        assert "OXT" not in loaded_conformers["ALA"]
        assert "OXT" not in loaded_conformers["SER"]
        loaded_new = loaded[0]["A"].child_list[2]
        assert loaded_new.get_resname() == "LYS"
        assert "OXT" in loaded_new


# ---------------------------------------------------------------------------
# Multi-model append/insertion and validation completeness
# ---------------------------------------------------------------------------


def test_multi_model_append_insert_per_model_and_mmcif_header_roundtrip(
    temp_dir,
):
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL", "offset": [0.0, 0.0, 0.0]},
            {"chain_id": "B", "sequence": "AGVL", "offset": [5.0, 1.0, -2.0]},
        ],
        layout="origin",
        models=2,
    )
    before = {
        (model_id, chain_id): chain_signature(structure, model_id, chain_id)
        for model_id in (0, 1)
        for chain_id in ("A", "B")
    }

    returned = append_residue(
        structure, "K", model_id=1, chain_id="B", terminus="C"
    )
    assert returned is structure
    assert chain_signature(structure, 0, "A") == before[(0, "A")]
    assert chain_signature(structure, 0, "B") == before[(0, "B")]
    assert chain_signature(structure, 1, "A") == before[(1, "A")]
    assert [
        residue.get_resname()
        for residue in structure[1]["B"].get_residues()
    ] == ["ALA", "GLY", "VAL", "LEU", "LYS"]
    assert [
        residue.get_id()[1]
        for residue in structure[1]["B"].get_residues()
    ] == [1, 2, 3, 4, 5]

    model1_b_after_append = chain_signature(structure, 1, "B")
    returned = insert_residues(
        structure, "SK", 2, model_id=0, chain_id="A"
    )
    assert returned is structure
    assert chain_signature(structure, 1, "A") == before[(1, "A")]
    assert chain_signature(structure, 1, "B") == model1_b_after_append
    assert chain_signature(structure, 0, "B") == before[(0, "B")]
    assert [
        residue.get_resname()
        for residue in structure[0]["A"].get_residues()
    ] == ["ALA", "GLY", "SER", "LYS", "VAL", "LEU"]
    assert [
        residue.get_id()
        for residue in structure[0]["A"].get_residues()
    ] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 2, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]

    report0 = validate_structure(
        structure, sequence="AGSKVL", model_id=0, chain_id="A"
    )
    assert report0.ok, report0.summary()
    report1 = validate_structure(
        structure, sequence="AGVLK", model_id=1, chain_id="B"
    )
    assert report1.ok, report1.summary()

    headers = [
        "REMARK   1 MULTI MODEL APPEND\n",
        "USER  Sequence : 2chains \n",
    ]
    cif_path = temp_dir / "multi_model_appended.cif"
    cif_path.write_text(
        structure_to_text(structure, "mmcif", header_lines=headers),
        encoding="utf-8",
    )
    assert read_structure_header_lines(cif_path) == headers
    loaded = parse_structure(cif_path)
    assert [model.id for model in loaded] == [0, 1]
    assert [
        residue.get_resname() for residue in loaded[0]["A"].get_residues()
    ] == ["ALA", "GLY", "SER", "LYS", "VAL", "LEU"]
    assert [
        residue.get_resname() for residue in loaded[1]["B"].get_residues()
    ] == ["ALA", "GLY", "VAL", "LEU", "LYS"]
    loaded_report = validate_structure(
        loaded, sequence="AGVLK", model_id=1, chain_id="B"
    )
    assert loaded_report.ok, loaded_report.summary()


def test_append_insert_model_and_chain_errors_leave_structure_unchanged():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "AG"},
        ],
        models=2,
        layout="origin",
    )
    before = {
        (model_id, chain_id): chain_signature(structure, model_id, chain_id)
        for model_id in (0, 1)
        for chain_id in ("A", "B")
    }
    with pytest.raises(ValueError, match="Model 9 not found"):
        append_residue(structure, "K", model_id=9, chain_id="A")
    with pytest.raises(ValueError, match="Model 9 not found"):
        insert_residue(structure, "K", 1, model_id=9, chain_id="A")
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        append_residue(structure, "K", model_id=1, chain_id="Z")
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        insert_residue(structure, "K", 1, model_id=1, chain_id="Z")
    for key, signature in before.items():
        assert chain_signature(structure, *key) == signature


def test_infer_sequence_tokens_selected_model_chain_and_altloc_selection(
    temp_dir,
):
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "KA"},
        ],
        models=2,
        layout="origin",
    )
    assert infer_sequence_tokens(
        structure, chain_id="A", model_id=0
    ) == ["A", "G"]
    assert infer_sequence_tokens(
        structure, chain_id="B", model_id=1
    ) == ["K", "A"]

    source = build_peptide("AG")
    alt_path = temp_dir / "selected_alt.pdb"
    alt_path.write_text(
        altloc_pdb_text(
            source,
            [
                ("ALA", 1, "CB", (0.0, 0.0, 0.5)),
                ("GLY", 2, "CA", (0.0, 0.0, 0.5)),
            ],
        ),
        encoding="utf-8",
    )
    alt_structure = parse_structure(alt_path)
    assert alt_structure[0]["A"][(" ", 2, " ")]["CA"].get_altloc() == "A"
    assert infer_sequence_tokens(alt_structure) == ["A", "G"]

    # Distorting the non-selected altloc child does not affect validation or
    # sequence inference, which read the Bio.PDB-selected altloc child.
    ca = alt_structure[0]["A"][(" ", 2, " ")]["CA"]
    ca.disordered_get("B").set_coord([100.0, 100.0, 100.0])
    assert infer_sequence_tokens(alt_structure) == ["A", "G"]
    assert validate_structure(alt_structure, sequence="AG").ok


def test_insert_altloc_only_in_requested_model(temp_dir):
    source = build_peptide("AG")
    alt_path = temp_dir / "multi_model_altloc.pdb"
    alt_path.write_text(
        altloc_pdb_text(
            source,
            [
                ("GLY", 2, "CA", (0.0, 0.0, 0.5)),
                ("GLY", 2, "O", (0.0, 0.0, 0.5)),
            ],
        ),
        encoding="utf-8",
    )
    structure = parse_structure(alt_path)
    model_one = Model(1, serial_num=2)
    for chain in structure[0]:
        model_one.add(chain.copy())
    structure.add(model_one)
    model_zero_before = {
        atom_name: altloc_coords(
            structure[0]["A"][(" ", 2, " ")], atom_name
        )
        for atom_name in ("CA", "O")
    }
    model_one_gly_before = {
        atom_name: altloc_coords(
            structure[1]["A"][(" ", 2, " ")], atom_name
        )
        for atom_name in ("CA", "O")
    }
    ca_ab_before = math.dist(
        model_one_gly_before["CA"]["A"], model_one_gly_before["CA"]["B"]
    )

    insert_residue(structure, "K", 1, model_id=1, chain_id="A")
    assert [
        residue.get_resname()
        for residue in structure[0]["A"].get_residues()
    ] == ["ALA", "GLY"]
    for atom_name, coords in model_zero_before.items():
        assert altloc_coords(
            structure[0]["A"][(" ", 2, " ")], atom_name
        ) == coords
    model_one_gly = structure[1]["A"][(" ", 2, " ")]
    for atom_name in ("CA", "O"):
        moved = altloc_coords(model_one_gly, atom_name)
        assert set(moved) == {"A", "B"}
        assert moved != model_one_gly_before[atom_name]
    assert math.dist(
        altloc_coords(model_one_gly, "CA")["A"],
        altloc_coords(model_one_gly, "CA")["B"],
    ) == pytest.approx(ca_ab_before, abs=1e-6)
    assert [
        residue.get_resname()
        for residue in structure[1]["A"].get_residues()
    ] == ["ALA", "LYS", "GLY"]


def test_validation_helpers_with_layout_offset_and_models():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL", "offset": [0.0, 0.0, 0.0]},
            {"chain_id": "B", "sequence": "AGVL", "offset": [5.0, 1.0, -2.0]},
        ],
        layout="origin",
        models=2,
    )
    model_reports = validate_structure_models(
        structure, sequence="AGVL", chain_id="A"
    )
    assert list(model_reports) == [0, 1]
    assert all(report.ok for report in model_reports.values())

    chain_reports = validate_structure_chains(
        structure,
        {"A": "AGVL", "B": "AGVL"},
        model_id=1,
    )
    assert list(chain_reports) == ["A", "B"]
    assert all(report.ok for report in chain_reports.values())

    separated = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL"},
            {"chain_id": "B", "sequence": "AGVL"},
        ],
        spacing=10.0,
        models=2,
    )
    clean_clashes = check_interchain_clashes(
        separated, model_id=1, chain_ids=["A", "B"]
    )
    assert clean_clashes.ok
    assert clean_clashes.warnings == []

    overlapping = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL"},
            {"chain_id": "B", "sequence": "AGVL"},
        ],
        layout="origin",
    )
    clash_report = check_interchain_clashes(
        overlapping, chain_ids=["A", "B"]
    )
    assert any(issue.code == "clash" for issue in clash_report.warnings)
