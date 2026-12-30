"""Tests for the high-level peptide building API.

Every test builds structures in memory; no files are written.
"""

import math

import pytest
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import calc_dihedral

from PeptideConstructor import Geometry, PeptideBuilder, build_peptide
from PeptideConstructor.PCcli import seq2pep

PRESETS = {
    "a": (-60.0, -50.0),
    "la": (60.0, 50.0),
    "b": (-140.0, 130.0),
    "lb": (140.0, -130.0),
}

CAPPED_SEQUENCES = {
    0: ["A", "V"],
    1: ["ACE", "A", "V", "NME"],
    2: ["ACE", "A", "V"],
    3: ["A", "V", "NME"],
}


def chain_residues(structure):
    return list(structure[0]["A"])


def structures_identical(left, right):
    left_residues = chain_residues(left)
    right_residues = chain_residues(right)
    if len(left_residues) != len(right_residues):
        return False

    for left_residue, right_residue in zip(left_residues, right_residues):
        if left_residue.get_resname() != right_residue.get_resname():
            return False
        left_atoms = list(left_residue.get_atoms())
        right_atoms = list(right_residue.get_atoms())
        if len(left_atoms) != len(right_atoms):
            return False
        for left_atom, right_atom in zip(left_atoms, right_atoms):
            if left_atom.get_name() != right_atom.get_name():
                return False
            if not (abs(left_atom.coord - right_atom.coord) < 1e-9).all():
                return False
    return True


def assert_structures_identical(left, right):
    assert structures_identical(left, right)


def manual_structure(geos, add_oxt=False):
    structure = PeptideBuilder.make_structure_from_geos(geos)
    if add_oxt:
        PeptideBuilder.add_terminal_OXT(structure)
    return structure


def default_geometries(sequence):
    return [Geometry.geometry(amino_acid) for amino_acid in sequence]


def capped_geometries(sequence, cap):
    geos = default_geometries(sequence)
    if cap == 1:
        return [Geometry.geometry("ACE")] + geos + [Geometry.geometry("NME")]
    if cap == 2:
        return [Geometry.geometry("ACE")] + geos
    if cap == 3:
        return geos + [Geometry.geometry("NME")]
    return geos


def capped_residues(sequence, cap):
    residues = list(sequence)
    if cap == 1:
        return ["ACE"] + residues + ["NME"]
    if cap == 2:
        return ["ACE"] + residues
    if cap == 3:
        return residues + ["NME"]
    return residues


def legacy_manual_structure(sequence, ss, cap):
    """Recreate the legacy seq2pep path, including presets on the caps."""
    geos = []
    for residue in capped_residues(sequence, cap):
        geo = Geometry.geometry(residue)
        if ss in PRESETS:
            geo.phi, geo.psi_im1 = PRESETS[ss]
        geos.append(geo)
    return manual_structure(geos, add_oxt=cap in (0, 2))


def terminal_psi(structure):
    """Return the psi dihedral of the last input residue (NME-capped)."""
    residues = chain_residues(structure)
    last_input = residues[-2]
    nme = residues[-1]
    dihedral = calc_dihedral(
        last_input["N"].get_vector(),
        last_input["CA"].get_vector(),
        last_input["C"].get_vector(),
        nme["N"].get_vector(),
    )
    return math.degrees(dihedral)


@pytest.mark.parametrize("cap", [0, 1, 2, 3])
@pytest.mark.parametrize("ss", ["l", "a", "b", "la", "lb"])
def test_build_peptide_matches_seq2pep(cap, ss):
    built = build_peptide("AV", secondary_structure=ss, cap=cap)
    legacy, capped = seq2pep("AV", cap=cap, ss=ss)

    assert isinstance(built, Structure)
    assert isinstance(legacy, Structure)
    assert capped == CAPPED_SEQUENCES[cap]
    assert_structures_identical(built, legacy)


@pytest.mark.parametrize("cap", [0, 1, 2, 3])
def test_default_build_matches_manual_builder(cap):
    built = build_peptide("AV", cap=cap)
    manual = manual_structure(
        capped_geometries("AV", cap), add_oxt=cap in (0, 2)
    )

    assert_structures_identical(built, manual)


@pytest.mark.parametrize("ss", ["a", "b", "la", "lb"])
def test_global_preset_matches_manual_geometries(ss):
    built = build_peptide("AV", secondary_structure=ss)
    geos = default_geometries("AV")
    for geo in geos:
        geo.phi, geo.psi_im1 = PRESETS[ss]
    manual = manual_structure(geos, add_oxt=True)

    assert_structures_identical(built, manual)


def test_per_residue_angles_match_manual_geometries():
    entries = [(-60, -50), (-140, 130)]
    built = build_peptide("AA", secondary_structure=entries)

    geos = default_geometries("AA")
    for geo, (phi, psi_im1) in zip(geos, entries):
        geo.phi = phi
        geo.psi_im1 = psi_im1
    manual = manual_structure(geos, add_oxt=True)

    assert_structures_identical(built, manual)


def test_per_residue_angles_accept_lists():
    from_lists = build_peptide("AA", secondary_structure=[[-60, -50], [140, -130]])
    from_tuples = build_peptide(
        "AA", secondary_structure=[(-60, -50), (140, -130)]
    )

    assert_structures_identical(from_lists, from_tuples)


def test_per_residue_presets_match_global_presets():
    assert_structures_identical(
        build_peptide("AA", secondary_structure=["a", "b"]),
        build_peptide("AA", secondary_structure="b"),
    )
    assert_structures_identical(
        build_peptide("AA", secondary_structure=["b", "a"]),
        build_peptide("AA", secondary_structure="a"),
    )


def test_per_residue_l_keeps_geometry_defaults():
    built = build_peptide("AA", secondary_structure=["l", "b"])
    geos = default_geometries("AA")
    geos[1].phi, geos[1].psi_im1 = PRESETS["b"]
    manual = manual_structure(geos, add_oxt=True)

    assert_structures_identical(built, manual)


@pytest.mark.parametrize("cap", [1, 3])
@pytest.mark.parametrize("sequence", ["A", "AKlsDe"])
@pytest.mark.parametrize("ss", ["a", "b", "la", "lb"])
def test_capped_global_preset_matches_legacy_builder(cap, sequence, ss):
    built = build_peptide(sequence, secondary_structure=ss, cap=cap)
    legacy = legacy_manual_structure(sequence, ss, cap)

    assert_structures_identical(built, legacy)
    assert terminal_psi(built) == pytest.approx(PRESETS[ss][1])


@pytest.mark.parametrize("cap", [1, 3])
def test_capped_default_l_matches_legacy_for_l_ending_sequence(cap):
    built = build_peptide("AV", cap=cap)
    legacy = legacy_manual_structure("AV", "l", cap)

    assert_structures_identical(built, legacy)
    assert terminal_psi(built) == pytest.approx(140.0)


@pytest.mark.parametrize("cap", [1, 3])
def test_capped_default_d_terminus_uses_d_psi(cap):
    built = build_peptide("Aa", cap=cap)
    legacy = legacy_manual_structure("Aa", "l", cap)

    assert terminal_psi(built) == pytest.approx(-140.0)
    assert terminal_psi(legacy) == pytest.approx(140.0)
    assert not structures_identical(built, legacy)

    geos = []
    for residue in capped_residues("Aa", cap):
        geos.append(Geometry.geometry(residue))
    geos[-1].psi_im1 = geos[-2].psi_im1
    manual = manual_structure(geos)
    assert_structures_identical(built, manual)


@pytest.mark.parametrize("cap", [1, 3])
def test_per_residue_last_psi_is_carried_by_nme(cap):
    entries = [(-60, -50), (-140, 130)]
    built = build_peptide("AA", secondary_structure=entries, cap=cap)

    geos = []
    offset = 1 if cap in (1, 2) else 0
    for position, residue in enumerate(capped_residues("AA", cap)):
        geo = Geometry.geometry(residue)
        index = position - offset
        if 0 <= index < len(entries):
            geo.phi, geo.psi_im1 = entries[index]
        geos.append(geo)
    geos[-1].psi_im1 = entries[-1][1]
    manual = manual_structure(geos)

    assert_structures_identical(built, manual)
    assert terminal_psi(built) == pytest.approx(entries[-1][1])


@pytest.mark.parametrize("cap", [0, 1])
def test_rotamers_match_manual_input(cap):
    values = [70.0, -170.5]
    built = build_peptide("AV", cap=cap, rotamers={1: values})

    geos = capped_geometries("AV", cap)
    if cap == 0:
        val_geo = geos[1]
    else:
        val_geo = geos[2]
    val_geo.inputRotamers(values)
    manual = manual_structure(geos, add_oxt=cap == 0)

    assert_structures_identical(built, manual)


def test_rotamers_accept_tuples():
    from_list = build_peptide("AV", rotamers={1: [70.0, -170.5]})
    from_tuple = build_peptide("AV", rotamers={1: (70.0, -170.5)})

    assert_structures_identical(from_list, from_tuple)


def test_rotamers_change_the_structure():
    default = build_peptide("AV")
    rotated = build_peptide("AV", rotamers={1: [70.0, -170.5]})

    assert not structures_identical(default, rotated)


def test_rotamers_reject_inconsistent_shared_axis_values():
    with pytest.raises(ValueError):
        build_peptide("AV", rotamers={1: [70.0, -170.0]})


@pytest.mark.parametrize("rotamers", [{2: [10.0]}, {-1: [10.0]}])
def test_rotamers_index_out_of_range(rotamers):
    with pytest.raises(ValueError, match="out of range"):
        build_peptide("AV", rotamers=rotamers)


def test_rotamers_must_be_dict():
    with pytest.raises(ValueError, match="dict"):
        build_peptide("AV", rotamers=[[10.0], [20.0]])


def test_rotamers_value_must_be_sequence():
    with pytest.raises(ValueError, match="list or tuple"):
        build_peptide("AV", rotamers={1: 10.0})


@pytest.mark.parametrize("sequence", ["A", "G", "P"])
def test_residues_without_rotamers_are_rejected(sequence):
    with pytest.raises(ValueError, match="does not support rotamers"):
        build_peptide(sequence, rotamers={0: [10.0]})


def test_empty_sequence_raises_value_error():
    with pytest.raises(ValueError, match="must not be empty"):
        build_peptide("")


def test_non_string_sequence_raises_value_error():
    with pytest.raises(ValueError, match="must be a string"):
        build_peptide(123)


@pytest.mark.parametrize("cap", [-1, 4, "1", None])
def test_invalid_cap_raises_value_error(cap):
    with pytest.raises(ValueError, match="cap must be one of"):
        build_peptide("A", cap=cap)


@pytest.mark.parametrize("ss", ["", "alpha", "A", None, 1])
def test_invalid_ss_raises_value_error(ss):
    with pytest.raises(ValueError, match="ss must be one of"):
        build_peptide("A", secondary_structure=ss)


def test_ss_list_length_must_match_sequence():
    with pytest.raises(ValueError, match="one entry per"):
        build_peptide("AV", secondary_structure=["a"])


@pytest.mark.parametrize(
    "entries",
    [
        ["a", "x"],
        ["a", (1.0,)],
        ["a", (1.0, "b")],
        ["a", 5],
    ],
)
def test_invalid_ss_entries_raise_value_error(entries):
    with pytest.raises(ValueError, match="secondary_structure\\["):
        build_peptide("AV", secondary_structure=entries)


def test_global_alpha_preset_warns_for_d_residues(capsys):
    build_peptide("aA", secondary_structure="a")
    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err.count("D-rich peptides") == 1
    assert "'la' or 'lb'" in captured.err


def test_per_residue_alpha_preset_warns_for_d_residues(capsys):
    build_peptide("aA", secondary_structure=["la", "a"])
    captured = capsys.readouterr()

    assert captured.out == ""
    assert captured.err.count("D-rich peptides") == 1
    assert "'la' or 'lb'" in captured.err


def test_alpha_preset_without_d_residues_does_not_warn(capsys):
    build_peptide("AA", secondary_structure="a")

    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err


def test_linear_d_sequence_does_not_warn(capsys):
    build_peptide("aA")

    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err


def test_per_residue_linear_does_not_warn(capsys):
    build_peptide("aA", secondary_structure=["l", "l"])

    captured = capsys.readouterr()
    assert "D-rich peptides" not in captured.out
    assert "D-rich peptides" not in captured.err


def test_public_imports():
    from PeptideConstructor import build_peptide as package_build_peptide
    from PeptideConstructor import api
    from PeptideConstructor.PCcli import seq2pep as cli_seq2pep

    assert package_build_peptide is build_peptide
    assert cli_seq2pep is api.seq2pep
    assert callable(cli_seq2pep)
