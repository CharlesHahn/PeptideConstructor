"""Tests for strictly internal residue insertion with rigid suffix relocation.

All temporary files are created in an auto-cleaned directory inside the
tests directory.
"""

import copy
import math
import pathlib
import tempfile

import numpy as np
import pytest
from Bio.PDB import MMCIFIO, MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import calc_angle, calc_dihedral

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_multi_chain,
    build_peptide,
    insert_residue,
    insert_residues,
    io as structure_io,
    validate_structure,
)
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec

TESTS_DIR = pathlib.Path(__file__).resolve().parent
CCD_FIXTURES = TESTS_DIR / "ccd_fixtures"
OREF_ATOMS = (
    AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.686),
    AtomSpec("X1", "C", ("CA", "C", "O"), 1.4, 110.0, 180.0),
    AtomSpec("X2", "C", ("O", "X1", "C"), 1.5, 109.5, 120.0),
)


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield pathlib.Path(directory)


@pytest.fixture
def oref_spec():
    return ResidueSpec(
        key="custom:OREF",
        pdb_name="ORE",
        parent="A",
        chirality="L",
        method="custom",
        site="O",
        atoms=OREF_ATOMS,
    )


@pytest.fixture
def oref_catalog(oref_spec):
    return ResidueCatalog(custom_specs={"OREF": oref_spec})


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id].child_list)


def atoms_by_name(residue):
    return {
        atom.get_name(): tuple(float(value) for value in atom.coord)
        for atom in residue.get_atoms()
    }


def structure_signature(structure):
    return [
        (
            model.id,
            chain.id,
            tuple(
                (
                    residue.get_id(),
                    residue.get_resname(),
                    tuple(
                        (
                            atom.get_name(),
                            atom.element,
                            tuple(float(v) for v in atom.coord),
                        )
                        for atom in residue.get_atoms()
                    ),
                )
                for residue in chain.child_list
            ),
        )
        for model in structure
        for chain in model
    ]


def chain_signature(structure, model_id=0, chain_id="A"):
    return tuple(
        (
            residue.get_id(),
            residue.get_resname(),
            tuple(
                (
                    atom.get_name(),
                    atom.element,
                    tuple(float(v) for v in atom.coord),
                )
                for atom in residue.get_atoms()
            ),
        )
        for residue in chain_residues(structure, model_id, chain_id)
    )


def distance(atom_a, atom_b):
    delta = np.asarray(atom_a.coord, dtype=float) - np.asarray(
        atom_b.coord, dtype=float
    )
    return float(np.linalg.norm(delta))


def angle_degrees(atom_a, atom_b, atom_c):
    return math.degrees(
        calc_angle(
            atom_a.get_vector(),
            atom_b.get_vector(),
            atom_c.get_vector(),
        )
    )


def dihedral_degrees(atom_a, atom_b, atom_c, atom_d):
    return math.degrees(
        calc_dihedral(
            atom_a.get_vector(),
            atom_b.get_vector(),
            atom_c.get_vector(),
            atom_d.get_vector(),
        )
    )


def angular_difference(left, right):
    return abs((left - right + 180.0) % 360.0 - 180.0)


def set_residue_ids(structure, ids, model_id=0, chain_id="A"):
    chain = structure[model_id][chain_id]
    residues = chain_residues(structure, model_id, chain_id)
    assert len(residues) == len(ids)
    for residue in residues:
        chain.detach_child(residue.get_id())
    for residue, residue_id in zip(residues, ids):
        residue.id = residue_id
        chain.add(residue)


def kabsch(source, target):
    source_array = np.asarray(source, dtype=float)
    target_array = np.asarray(target, dtype=float)
    source_centroid = source_array.mean(axis=0)
    target_centroid = target_array.mean(axis=0)
    covariance = (source_array - source_centroid).T @ (
        target_array - target_centroid
    )
    u, _s, vt = np.linalg.svd(covariance)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0:
        vt = vt.copy()
        vt[-1] *= -1.0
        rotation = vt.T @ u.T
    translation = target_centroid - rotation @ source_centroid
    transformed = source_array @ rotation.T + translation
    residual = float(np.max(np.abs(transformed - target_array)))
    return rotation, translation, residual


def assert_peptide_bond(
    previous,
    current,
    *,
    bond=1.33,
    ca_c_n_angle=116.642992978143,
    c_n_ca_angle=121.382215820277,
):
    assert distance(previous["C"], current["N"]) == pytest.approx(
        bond, abs=1e-6
    )
    assert angle_degrees(
        previous["CA"], previous["C"], current["N"]
    ) == pytest.approx(ca_c_n_angle, abs=1e-6)
    assert angle_degrees(
        previous["C"], current["N"], current["CA"]
    ) == pytest.approx(c_n_ca_angle, abs=1e-6)
    omega = dihedral_degrees(
        previous["CA"], previous["C"], current["N"], current["CA"]
    )
    assert min(abs(omega), abs(abs(omega) - 180.0)) == pytest.approx(
        0.0, abs=1e-6
    )
    planarity = dihedral_degrees(
        previous["O"], previous["C"], current["N"], current["CA"]
    )
    assert min(abs(planarity), abs(abs(planarity) - 180.0)) == (
        pytest.approx(0.0, abs=1e-5)
    )


def assert_inserted_residue_backbone(residue, key):
    geo = Geometry.geometry(key)
    assert distance(residue["N"], residue["CA"]) == pytest.approx(
        geo.CA_N_length, abs=1e-6
    )
    assert distance(residue["CA"], residue["C"]) == pytest.approx(
        geo.CA_C_length, abs=1e-6
    )
    assert angle_degrees(
        residue["N"], residue["CA"], residue["C"]
    ) == pytest.approx(geo.N_CA_C_angle, abs=1e-6)
    assert distance(residue["C"], residue["O"]) == pytest.approx(
        geo.C_O_length, abs=1e-6
    )
    assert angle_degrees(
        residue["CA"], residue["C"], residue["O"]
    ) == pytest.approx(geo.CA_C_O_angle, abs=1e-6)


def test_insert_residue_middle_preserves_prefix_and_builds_geometry():
    structure = build_peptide("AGVL")
    original_residues = chain_residues(structure)
    original_prefix = [
        copy.deepcopy(original_residues[0]),
        copy.deepcopy(original_residues[1]),
    ]
    old_psi = dihedral_degrees(
        original_residues[1]["N"],
        original_residues[1]["CA"],
        original_residues[1]["C"],
        original_residues[2]["N"],
    )
    old_phi = dihedral_degrees(
        original_residues[1]["C"],
        original_residues[2]["N"],
        original_residues[2]["CA"],
        original_residues[2]["C"],
    )
    original_suffix_ids = [
        residue.get_id() for residue in original_residues[2:]
    ]
    original_suffix = [
        residue.copy() for residue in original_residues[2:]
    ]
    original_suffix_objects = list(original_residues[2:])
    prefix_oxt_before = "OXT" in original_residues[-1]

    returned = insert_residue(structure, "K", 2)

    assert returned is structure
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "LYS",
        "VAL",
        "LEU",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    # Prefix residues 0..position-2 are bit-for-bit identical; the prefix
    # terminal residue keeps every atom except its repositioned carbonyl O.
    assert atoms_by_name(residues[0]) == atoms_by_name(original_prefix[0])
    prefix_terminal = atoms_by_name(residues[1])
    original_terminal = atoms_by_name(original_prefix[1])
    assert prefix_terminal.keys() == original_terminal.keys()
    assert prefix_terminal["O"] != original_terminal["O"]
    for atom_name in original_terminal:
        if atom_name == "O":
            continue
        assert prefix_terminal[atom_name] == original_terminal[atom_name]

    # Suffix residue objects and IDs are preserved (moved in place).
    for residue, original, original_id in zip(
        residues[3:], original_suffix_objects, original_suffix_ids
    ):
        assert residue is original
        assert residue.get_id() == original_id
    assert ("OXT" in residues[-1]) is prefix_oxt_before

    inserted = residues[2]
    assert_inserted_residue_backbone(inserted, "K")
    assert_peptide_bond(residues[1], inserted)
    assert_peptide_bond(inserted, residues[3])
    # Deterministic rigid-transform convention: the new psi of the inserted
    # terminal residue and the new phi of the suffix first residue preserve
    # the original backbone torsions adjacent to the replaced peptide bond.
    assert dihedral_degrees(
        inserted["N"], inserted["CA"], inserted["C"], residues[3]["N"]
    ) == pytest.approx(old_psi, abs=1e-5)
    assert dihedral_degrees(
        inserted["C"],
        residues[3]["N"],
        residues[3]["CA"],
        residues[3]["C"],
    ) == pytest.approx(old_phi, abs=1e-5)
    # The prefix terminal O follows normal append planarity: anti to the new N
    # around the prefix CA-C bond.
    assert abs(
        abs(
            dihedral_degrees(
                inserted["N"],
                residues[1]["CA"],
                residues[1]["C"],
                residues[1]["O"],
            )
        )
        - 180.0
    ) == pytest.approx(0.0, abs=1e-5)

    report = validate_structure(structure, sequence="AGKVL")
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_residue_rigid_suffix_transform_preserves_internal_geometry():
    structure = build_peptide("AGVL", secondary_structure="b")
    original_residues = chain_residues(structure)
    prefix_terminal_atoms = atoms_by_name(original_residues[0])
    suffix_residues = list(original_residues[1:])
    suffix_objects = list(suffix_residues)
    suffix_ids = [residue.get_id() for residue in suffix_residues]
    suffix_atom_layout = [
        [(atom.get_name(), atom.element) for atom in residue.get_atoms()]
        for residue in suffix_residues
    ]
    source_coords = np.vstack(
        [
            np.asarray(
                [atom.coord for atom in residue.get_atoms()], dtype=float
            )
            for residue in suffix_residues
        ]
    )
    pair_distances_before = np.linalg.norm(
        source_coords[:, None, :] - source_coords[None, :, :], axis=-1
    )
    backbone_dihedrals_before = [
        (
            dihedral_degrees(
                suffix_residues[0]["N"],
                suffix_residues[0]["CA"],
                suffix_residues[0]["C"],
                suffix_residues[0]["O"],
            ),
        )
    ]
    if len(suffix_residues) > 1:
        backbone_dihedrals_before.append(
            (
                dihedral_degrees(
                    suffix_residues[0]["N"],
                    suffix_residues[0]["CA"],
                    suffix_residues[0]["C"],
                    suffix_residues[1]["N"],
                ),
                dihedral_degrees(
                    suffix_residues[0]["CA"],
                    suffix_residues[0]["C"],
                    suffix_residues[1]["N"],
                    suffix_residues[1]["CA"],
                ),
                dihedral_degrees(
                    suffix_residues[0]["C"],
                    suffix_residues[1]["N"],
                    suffix_residues[1]["CA"],
                    suffix_residues[1]["C"],
                ),
            )
        )

    insert_residue(structure, "K", 1)

    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "LYS",
        "GLY",
        "VAL",
        "LEU",
    ]
    assert atoms_by_name(residues[0])["O"] != prefix_terminal_atoms["O"]
    for atom_name in ("N", "CA", "C", "CB"):
        assert (
            atoms_by_name(residues[0])[atom_name]
            == prefix_terminal_atoms[atom_name]
        )

    moved_suffix = residues[2:]
    assert len(moved_suffix) == len(suffix_objects)
    for residue, original, original_id, layout in zip(
        moved_suffix, suffix_objects, suffix_ids, suffix_atom_layout
    ):
        assert residue is original
        assert residue.get_id() == original_id
        assert [
            (atom.get_name(), atom.element)
            for atom in residue.get_atoms()
        ] == layout
    target_coords = np.vstack(
        [
            np.asarray(
                [atom.coord for atom in residue.get_atoms()], dtype=float
            )
            for residue in moved_suffix
        ]
    )
    rotation, translation, residual = kabsch(source_coords, target_coords)
    assert np.linalg.det(rotation) == pytest.approx(1.0, abs=1e-9)
    assert residual < 1e-9
    # One proper rigid transform moves the whole suffix, so every pairwise
    # distance is preserved.
    pair_distances_after = np.linalg.norm(
        target_coords[:, None, :] - target_coords[None, :, :], axis=-1
    )
    assert np.max(
        np.abs(pair_distances_before - pair_distances_after)
    ) < 1e-8
    assert np.max(np.abs(source_coords - target_coords)) > 1e-3

    moved_dihedrals = [
        (
            dihedral_degrees(
                moved_suffix[0]["N"],
                moved_suffix[0]["CA"],
                moved_suffix[0]["C"],
                moved_suffix[0]["O"],
            ),
        )
    ]
    if len(moved_suffix) > 1:
        moved_dihedrals.append(
            (
                dihedral_degrees(
                    moved_suffix[0]["N"],
                    moved_suffix[0]["CA"],
                    moved_suffix[0]["C"],
                    moved_suffix[1]["N"],
                ),
                dihedral_degrees(
                    moved_suffix[0]["CA"],
                    moved_suffix[0]["C"],
                    moved_suffix[1]["N"],
                    moved_suffix[1]["CA"],
                ),
                dihedral_degrees(
                    moved_suffix[0]["C"],
                    moved_suffix[1]["N"],
                    moved_suffix[1]["CA"],
                    moved_suffix[1]["C"],
                ),
            )
        )
    for before_group, after_group in zip(
        backbone_dihedrals_before, moved_dihedrals
    ):
        for before, after in zip(before_group, after_group):
            assert angular_difference(before, after) < 1e-7

    # The new peptide bond to the suffix uses standard trans geometry.
    assert_peptide_bond(residues[1], residues[2])
    report = validate_structure(structure, sequence="AKGVL")
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_residues_multiple_order_ss_rotamers_and_validation():
    structure = build_peptide("AGVL")
    ss_entries = [(-60.0, -50.0), (-140.0, 130.0)]
    rotamers = {0: [60.0], 1: [70.0, -170.0, 60.0, -60.0]}

    returned = insert_residues(
        structure,
        "SK",
        2,
        secondary_structure=ss_entries,
        rotamers=rotamers,
    )

    assert returned is structure
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "SER",
        "LYS",
        "VAL",
        "LEU",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 2, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    ser, lys = residues[2], residues[3]
    # Secondary-structure entries govern the inserted residues' phi values
    # and the preceding residue's psi (builder convention).
    assert dihedral_degrees(
        residues[1]["C"], ser["N"], ser["CA"], ser["C"]
    ) == pytest.approx(-60.0, abs=1e-6)
    assert dihedral_degrees(
        ser["N"], ser["CA"], ser["C"], lys["N"]
    ) == pytest.approx(130.0, abs=1e-6)
    assert dihedral_degrees(
        ser["C"], lys["N"], lys["CA"], lys["C"]
    ) == pytest.approx(-140.0, abs=1e-6)
    assert_peptide_bond(residues[1], ser)
    assert_peptide_bond(ser, lys)
    assert_peptide_bond(lys, residues[4])

    default_structure = build_peptide("AGVL")
    insert_residues(default_structure, "SK", 2)
    assert chain_signature(structure) != chain_signature(default_structure)
    report = validate_structure(structure, sequence="AGSKVL")
    assert report.ok, report.summary()
    assert report.issues == []

    # secondary_structure=None and "l" both keep geometry defaults.
    none_structure = build_peptide("AGVL")
    insert_residues(none_structure, "SK", 2, secondary_structure=None)
    default_letter = build_peptide("AGVL")
    insert_residues(default_letter, "SK", 2, secondary_structure="l")
    assert chain_signature(none_structure) == chain_signature(default_letter)

    # Reject invalid secondary-structure and rotamer inputs without mutation.
    for bad_ss in ("x", [(-60.0,)], [("a", 1.0)]):
        before = chain_signature(structure)
        with pytest.raises(ValueError):
            insert_residues(
                structure, "A", 1, secondary_structure=bad_ss
            )
        assert chain_signature(structure) == before
    for bad_rotamers in (
        {0: [10.0, 20.0]},
        {1: [10.0]},
        {2: [70.0, -170.0, 60.0, -60.0]},
        "rotamers",
        {0: [70.0, -170.0, 60.0]},
    ):
        before = chain_signature(structure)
        with pytest.raises(ValueError):
            insert_residues(
                structure, "SK", 1, rotamers=bad_rotamers
            )
        assert chain_signature(structure) == before


def test_insert_residues_library_custom_and_ccd_keys(oref_catalog):
    library = build_peptide("AG")
    insert_residues(library, ["S:phosphorylation"], 1)
    assert [residue.get_resname() for residue in chain_residues(library)] == [
        "ALA",
        "Q3W",
        "GLY",
    ]
    report = validate_structure(
        library, sequence=["A", "S:phosphorylation", "G"]
    )
    assert report.ok, report.summary()

    rotated = build_peptide("AG")
    insert_residues(
        rotated,
        ["S:phosphorylation"],
        1,
        rotamers={0: [60.0]},
    )
    assert chain_signature(rotated) != chain_signature(library)
    assert validate_structure(
        rotated,
        sequence=["A", "S:phosphorylation", "G"],
    ).issues == []

    custom = build_peptide("AG")
    insert_residues(
        custom,
        ["custom:OREF", "A"],
        1,
        catalog=oref_catalog,
    )
    assert [residue.get_resname() for residue in chain_residues(custom)] == [
        "ALA",
        "ORE",
        "ALA",
        "GLY",
    ]
    report = validate_structure(
        custom,
        sequence=["A", "custom:OREF", "A", "G"],
        catalog=oref_catalog,
    )
    assert report.ok, report.summary()
    assert report.issues == []

    single_custom = build_peptide("AA")
    insert_residue(
        single_custom, "custom:OREF", 1, catalog=oref_catalog
    )
    report = validate_structure(
        single_custom,
        sequence=["A", "custom:OREF", "A"],
        catalog=oref_catalog,
    )
    assert report.ok, report.summary()
    assert report.issues == []

    ccd_catalog = ResidueCatalog(
        ccd_provider=CCDProvider(
            cache_dir=CCD_FIXTURES, offline=True
        )
    )
    ccd_structure = build_peptide("AG")
    insert_residue(
        ccd_structure, "ccd:SEP", 1, catalog=ccd_catalog
    )
    assert [
        residue.get_resname() for residue in chain_residues(ccd_structure)
    ] == ["ALA", "SEP", "GLY"]
    report = validate_structure(
        ccd_structure,
        sequence=["A", "ccd:SEP", "G"],
        catalog=ccd_catalog,
    )
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_before_terminal_residue_moves_oxt_rigidly():
    structure = build_peptide("AGVL")
    original_last = chain_residues(structure)[-1]
    assert "OXT" in original_last
    original_atoms = {
        name: np.asarray(coord, dtype=float)
        for name, coord in atoms_by_name(original_last).items()
    }
    original_names = [
        (atom.get_name(), atom.element)
        for atom in original_last.get_atoms()
    ]

    insert_residue(structure, "K", 3)

    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "VAL",
        "LYS",
        "LEU",
    ]
    assert residues[-1] is original_last
    assert "OXT" in residues[-1]
    assert [
        (atom.get_name(), atom.element)
        for atom in residues[-1].get_atoms()
    ] == original_names
    assert all(
        "OXT" not in residue for residue in residues[:-1]
    )
    moved_atoms = atoms_by_name(residues[-1])
    assert moved_atoms["OXT"] != tuple(original_atoms["OXT"])
    rotation, translation, residual = kabsch(
        np.vstack(
            [original_atoms[name] for name, _ in original_names]
        ),
        np.vstack(
            [
                np.asarray(moved_atoms[name], dtype=float)
                for name, _ in original_names
            ]
        ),
    )
    assert residual < 1e-9
    assert np.linalg.det(rotation) == pytest.approx(1.0, abs=1e-9)
    assert_peptide_bond(residues[3], residues[4])
    report = validate_structure(structure, sequence="AGVKL")
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_inside_capped_chain_preserves_caps_and_validation():
    structure = build_peptide("AG", cap=1)
    chain = structure[0]["A"]
    ace_before = atoms_by_name(chain_residues(structure)[0])
    nme_before = atoms_by_name(chain_residues(structure)[-1])

    insert_residue(structure, "K", 2)

    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ACE",
        "ALA",
        "LYS",
        "GLY",
        "NME",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    # ACE is in the untouched prefix; NME is moved rigidly as part of the
    # suffix, so its internal geometry relative to GLY is preserved.
    assert atoms_by_name(residues[0]) == ace_before
    nme_after = atoms_by_name(residues[-1])
    assert nme_after.keys() == nme_before.keys()
    assert_peptide_bond(residues[2], residues[3])
    report = validate_structure(structure, sequence="AKG")
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_numbering_gap_case_and_dict_keys(temp_dir):
    structure = build_peptide("AAA")
    set_residue_ids(
        structure,
        [(" ", 10, " "), (" ", 20, " "), (" ", 30, " ")],
    )
    insert_residues(structure, "KV", 1)

    residues = chain_residues(structure)
    assert [residue.get_id() for residue in residues] == [
        (" ", 10, " "),
        (" ", 11, " "),
        (" ", 12, " "),
        (" ", 20, " "),
        (" ", 30, " "),
    ]
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "LYS",
        "VAL",
        "ALA",
        "ALA",
    ]
    chain = structure[0]["A"]
    assert chain[(" ", 11, " ")] is residues[1]
    assert chain[12] is residues[2]
    assert set(chain.child_dict) == {
        (" ", 10, " "),
        (" ", 11, " "),
        (" ", 12, " "),
        (" ", 20, " "),
        (" ", 30, " "),
    }
    assert validate_structure(
        structure, sequence="AKVAA"
    ).issues == []

    pdb_path = temp_dir / "gap.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(pdb_path))
    pdb_loaded = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(pdb_loaded)
    ] == [
        (residue.get_id(), residue.get_resname())
        for residue in residues
    ]
    cif_path = temp_dir / "gap.cif"
    cif_writer = MMCIFIO()
    cif_writer.set_structure(structure)
    cif_writer.save(str(cif_path))
    cif_loaded = MMCIFParser(QUIET=True).get_structure(
        "x", str(cif_path)
    )
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(cif_loaded)
    ] == [
        (residue.get_id(), residue.get_resname())
        for residue in residues
    ]

    # Occupied residue numbers inside the integer interval are skipped.
    structure = build_peptide("AAA")
    set_residue_ids(
        structure,
        [(" ", 3, " "), (" ", 1, " "), (" ", 5, " ")],
    )
    insert_residues(structure, "KV", 2)
    assert [residue.get_id() for residue in chain_residues(structure)] == [
        (" ", 3, " "),
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 4, " "),
        (" ", 5, " "),
    ]

    # A gap too small for all inserted residues falls back to insertion codes
    # at the prefix number for the whole inserted block.
    structure = build_peptide("AAA")
    set_residue_ids(
        structure,
        [(" ", 1, " "), (" ", 3, " "), (" ", 4, " ")],
    )
    insert_residues(structure, "KV", 1)
    assert [residue.get_id() for residue in chain_residues(structure)] == [
        (" ", 1, " "),
        (" ", 1, "A"),
        (" ", 1, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]


def test_insert_numbering_no_gap_insertion_codes_roundtrip(temp_dir):
    structure = build_peptide("AGVL")
    insert_residues(structure, "SK", 2)
    residues = chain_residues(structure)
    expected_ids = [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 2, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    expected_names = ["ALA", "GLY", "SER", "LYS", "VAL", "LEU"]
    assert [residue.get_id() for residue in residues] == expected_ids
    assert [residue.get_resname() for residue in residues] == expected_names
    chain = structure[0]["A"]
    assert chain[(" ", 2, "A")] is residues[2]
    assert chain[(" ", 2, "B")] is residues[3]
    assert set(chain.child_dict) == set(expected_ids)

    pdb_path = temp_dir / "no_gap.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(pdb_path))
    pdb_loaded = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(pdb_loaded)
    ] == list(zip(expected_ids, expected_names))
    assert validate_structure(
        pdb_loaded, sequence="AGSKVL"
    ).issues == []

    cif_path = temp_dir / "no_gap.cif"
    cif_writer = MMCIFIO()
    cif_writer.set_structure(structure)
    cif_writer.save(str(cif_path))
    cif_loaded = MMCIFParser(QUIET=True).get_structure(
        "x", str(cif_path)
    )
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(cif_loaded)
    ] == list(zip(expected_ids, expected_names))
    assert validate_structure(
        cif_loaded, sequence="AGSKVL"
    ).issues == []

    text_path = temp_dir / "no_gap_io.pdb"
    text_path.write_text(
        structure_io.structure_to_text(structure, "pdb"),
        encoding="utf-8",
    )
    loaded_io = structure_io.parse_structure(text_path)
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(loaded_io)
    ] == list(zip(expected_ids, expected_names))


def test_insert_numbering_same_number_insertion_code_gaps(temp_dir):
    structure = build_peptide("AG")
    set_residue_ids(
        structure, [(" ", 1, "A"), (" ", 1, "C")]
    )
    insert_residue(structure, "K", 1)
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(structure)
    ] == [
        ((" ", 1, "A"), "ALA"),
        ((" ", 1, "B"), "LYS"),
        ((" ", 1, "C"), "GLY"),
    ]
    assert validate_structure(
        structure, sequence="AKG"
    ).issues == []
    pdb_path = temp_dir / "same_number.pdb"
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(str(pdb_path))
    loaded = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    assert [residue.get_id() for residue in chain_residues(loaded)] == [
        (" ", 1, "A"),
        (" ", 1, "B"),
        (" ", 1, "C"),
    ]

    # No insertion code between (" ", 1, "A") and (" ", 1, "B"): explicit
    # error before mutation, existing IDs are never renumbered.
    structure = build_peptide("AG")
    set_residue_ids(
        structure, [(" ", 1, "A"), (" ", 1, "B")]
    )
    before = chain_signature(structure)
    with pytest.raises(ValueError, match="residue ID|insertion code"):
        insert_residue(structure, "K", 1)
    assert chain_signature(structure) == before


def test_insert_geo_rotamers_caps_and_malformed_geometry():
    geometry = Geometry.geometry("K")
    original_attributes = copy.deepcopy(geometry.__dict__)
    structure = build_peptide("AG")
    insert_residue(
        structure,
        geometry,
        1,
        rotamers=[70.0, -170.0, 60.0, -60.0],
    )
    assert geometry.__dict__ == original_attributes
    assert validate_structure(
        structure, sequence="AKG"
    ).issues == []

    mapping_structure = build_peptide("AG")
    insert_residue(
        mapping_structure,
        "K",
        1,
        rotamers={0: [70.0, -170.0, 60.0, -60.0]},
    )
    list_structure = build_peptide("AG")
    insert_residue(
        list_structure,
        "K",
        1,
        rotamers=[70.0, -170.0, 60.0, -60.0],
    )
    assert chain_signature(mapping_structure) == chain_signature(
        list_structure
    )

    for bad_rotamers in (
        {1: [70.0, -170.0, 60.0, -60.0]},
        {0: [10.0]},
        "not-rotamers",
    ):
        fresh = build_peptide("AG")
        before = chain_signature(fresh)
        with pytest.raises(ValueError):
            insert_residue(
                fresh,
                "K",
                1,
                rotamers=bad_rotamers,
            )
        assert chain_signature(fresh) == before

    ala_geometry = Geometry.geometry("A")
    fresh = build_peptide("AG")
    before = chain_signature(fresh)
    with pytest.raises(ValueError, match="does not support rotamers"):
        insert_residue(
            fresh,
            ala_geometry,
            1,
            rotamers=[10.0],
        )
    assert chain_signature(fresh) == before

    for key in ("ACE", "NME"):
        fresh = build_peptide("AG")
        before = chain_signature(fresh)
        with pytest.raises(ValueError, match="cap"):
            insert_residue(fresh, key, 1)
        assert chain_signature(fresh) == before
        with pytest.raises(ValueError, match="cap"):
            insert_residue(
                fresh,
                Geometry.geometry(key),
                1,
            )
        assert chain_signature(fresh) == before

    malformed = Geometry.geometry("K")
    malformed.C_O_length = float("nan")
    fresh = build_peptide("AG")
    before = chain_signature(fresh)
    with pytest.raises(ValueError):
        insert_residue(fresh, malformed, 1)
    assert chain_signature(fresh) == before


def test_insert_failure_atomicity_boundaries_positions_and_inputs(
    oref_catalog,
):
    def assert_fails(structure, error_match, action):
        before = structure_signature(structure)
        with pytest.raises(ValueError, match=error_match):
            action()
        assert structure_signature(structure) == before

    structure = build_peptide("AG")
    for position in (0, -1, 2, 3, "1", True, 1.0, None):
        assert_fails(
            structure,
            "position|strictly internal|integer",
            lambda position=position: insert_residue(
                structure, "K", position
            ),
        )
    assert_fails(
        structure,
        "prepend|terminus='N'",
        lambda: insert_residue(structure, "K", 0),
    )
    assert_fails(
        structure,
        "C terminus|append",
        lambda: insert_residue(structure, "K", 2),
    )

    # Capped, hetero, nonstandard and incomplete boundary residues.
    capped = build_peptide("AG", cap=1)
    assert_fails(
        capped,
        "cap",
        lambda: insert_residue(capped, "K", 1),
    )
    assert_fails(
        capped,
        "cap",
        lambda: insert_residue(capped, "K", 3),
    )
    for cap in (2, 3):
        capped_structure = build_peptide("AG", cap=cap)
        position = 1 if cap == 2 else 2
        assert_fails(
            capped_structure,
            "cap",
            lambda capped_structure=capped_structure, position=position: (
                insert_residue(
                    capped_structure, "K", position
                )
            ),
        )

    hetero = build_peptide("AG")
    chain_residues(hetero)[0].id = ("H_ALA", 1, " ")
    assert_fails(
        hetero,
        "hetero",
        lambda: insert_residue(hetero, "K", 1),
    )

    nonstandard = build_peptide(["S:phosphorylation", "A"])
    assert_fails(
        nonstandard,
        "standard",
        lambda: insert_residue(nonstandard, "K", 1),
    )
    custom_boundary = build_peptide(
        ["A", "custom:OREF", "G"], catalog=oref_catalog
    )
    assert_fails(
        custom_boundary,
        "standard",
        lambda: insert_residue(
            custom_boundary, "K", 2, catalog=oref_catalog
        ),
    )

    for atom_name in ("N", "CA", "C", "O"):
        prefix_missing = build_peptide("AG")
        del chain_residues(prefix_missing)[0][atom_name]
        assert_fails(
            prefix_missing,
            "missing atom",
            lambda prefix_missing=prefix_missing: insert_residue(
                prefix_missing, "K", 1
            ),
        )
        suffix_missing = build_peptide("AG")
        del chain_residues(suffix_missing)[1][atom_name]
        assert_fails(
            suffix_missing,
            "missing atom",
            lambda suffix_missing=suffix_missing: insert_residue(
                suffix_missing, "K", 1
            ),
        )

    degenerate_prefix = build_peptide("AG")
    prefix_residue = chain_residues(degenerate_prefix)[0]
    prefix_residue["N"].coord = prefix_residue["CA"].coord.copy()
    assert_fails(
        degenerate_prefix,
        "degenerate",
        lambda: insert_residue(degenerate_prefix, "K", 1),
    )
    degenerate_suffix = build_peptide("AG")
    suffix_residue = chain_residues(degenerate_suffix)[1]
    suffix_residue["CA"].coord = suffix_residue["C"].coord.copy()
    assert_fails(
        degenerate_suffix,
        "degenerate",
        lambda: insert_residue(degenerate_suffix, "K", 1),
    )

    # Invalid inserted residue/sequence inputs.
    valid_structure = build_peptide("AG")
    for key in ("ACE", "NME", "unknown-key", 5):
        assert_fails(
            valid_structure,
            "Invalid residue argument|cap|Unknown residue key",
            lambda key=key: insert_residue(
                valid_structure, key, 1
            ),
        )
    for sequence in (
        "",
        "AZ",
        ["A", "unknown"],
        ["A", "ACE"],
        ["A", "NME"],
        5,
        [1],
    ):
        assert_fails(
            valid_structure,
            "sequence|residue",
            lambda sequence=sequence: insert_residues(
                valid_structure, sequence, 1
            ),
        )
    assert_fails(
        valid_structure,
        "Unknown residue key",
        lambda: insert_residue(
            valid_structure, "custom:MISSING", 1
        ),
    )
    assert_fails(
        valid_structure,
        "Unknown residue key",
        lambda: insert_residue(
            valid_structure,
            "custom:MISSING",
            1,
            catalog=ResidueCatalog(),
        ),
    )

    # Non-finite suffix coordinates are rejected before any change.
    non_finite = build_peptide("AG")
    chain_residues(non_finite)[1]["CA"].coord = np.array(
        [float("nan"), 0.0, 0.0]
    )
    finite_before = chain_signature(non_finite)
    with pytest.raises(ValueError, match="non-finite"):
        insert_residue(non_finite, "K", 1)
    finite_after = chain_signature(non_finite)
    assert len(finite_after) == len(finite_before)
    assert math.isnan(
        chain_residues(non_finite)[1]["CA"].coord[0]
    )
    assert [
        (residue.get_id(), residue.get_resname())
        for residue in chain_residues(non_finite)
    ] == [
        ((" ", 1, " "), "ALA"),
        ((" ", 2, " "), "GLY"),
    ]
    assert np.isfinite(
        chain_residues(non_finite)[1]["N"].coord
    ).all()

    # Missing model/chain.
    assert_fails(
        valid_structure,
        "Model 9 not found",
        lambda: insert_residue(valid_structure, "K", 1, model_id=9),
    )
    assert_fails(
        valid_structure,
        "Chain 'Z' not found",
        lambda: insert_residue(valid_structure, "K", 1, chain_id="Z"),
    )

    # Numbering exhaustion leaves the structure unchanged.
    full_codes = build_peptide("AG")
    set_residue_ids(
        full_codes, [(" ", 1, "A"), (" ", 1, "B")]
    )
    assert_fails(
        full_codes,
        "residue ID|insertion code",
        lambda: insert_residue(full_codes, "K", 1),
    )


def test_insert_sequential_positions_and_chain_order_roundtrip(temp_dir):
    structure = build_peptide("AGVL")
    insert_residue(structure, "K", 2)
    insert_residue(structure, "D", 3)
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "LYS",
        "ASP",
        "VAL",
        "LEU",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 2, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    report = validate_structure(structure, sequence="AGKDVL")
    assert report.ok, report.summary()
    assert report.issues == []

    # Insertion before the old terminal residue works at position n-1 too.
    structure = build_peptide("AGVL")
    insert_residues(structure, ["A", "K"], 3)
    residues = chain_residues(structure)
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "VAL",
        "ALA",
        "LYS",
        "LEU",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 3, " "),
        (" ", 3, "A"),
        (" ", 3, "B"),
        (" ", 4, " "),
    ]
    report = validate_structure(structure, sequence="AGVAKL")
    assert report.ok, report.summary()
    assert report.issues == []


def test_insert_residues_operate_on_requested_model_and_preserve_others():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL"},
            {"chain_id": "B", "sequence": "AGVL"},
        ],
        models=2,
    )
    model0_a_before = chain_signature(structure, 0, "A")
    model1_a_before = chain_signature(structure, 1, "A")

    returned = insert_residues(
        structure,
        "SK",
        2,
        chain_id="B",
        model_id=1,
    )

    assert returned is structure
    assert chain_signature(structure, 0, "A") == model0_a_before
    assert chain_signature(structure, 1, "A") == model1_a_before
    residues = chain_residues(structure, model_id=1, chain_id="B")
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "SER",
        "LYS",
        "VAL",
        "LEU",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 2, "A"),
        (" ", 2, "B"),
        (" ", 3, " "),
        (" ", 4, " "),
    ]
    report = validate_structure(
        structure,
        sequence="AGSKVL",
        model_id=1,
        chain_id="B",
    )
    assert report.ok, report.summary()

    # Insert on model 0 chain A only; model 1 B keeps its insertion.
    model1_b_after_first = chain_signature(structure, 1, "B")
    insert_residue(
        structure, "A", 1, chain_id="A", model_id=0
    )
    assert chain_signature(structure, 1, "B") == model1_b_after_first
    assert [
        residue.get_resname()
        for residue in chain_residues(structure, 0, "A")
    ] == ["ALA", "ALA", "GLY", "VAL", "LEU"]


def test_append_operates_on_requested_model_and_preserves_others():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AGVL"},
            {"chain_id": "B", "sequence": "AGVL"},
        ],
        models=2,
    )
    model0_a_before = chain_signature(structure, 0, "A")
    model0_b_before = chain_signature(structure, 0, "B")
    model1_a_before = chain_signature(structure, 1, "A")

    append_residue(structure, "K", model_id=1, chain_id="B")
    assert chain_signature(structure, 0, "A") == model0_a_before
    assert chain_signature(structure, 0, "B") == model0_b_before
    assert chain_signature(structure, 1, "A") == model1_a_before
    residues = chain_residues(structure, 1, "B")
    assert [residue.get_resname() for residue in residues] == [
        "ALA",
        "GLY",
        "VAL",
        "LEU",
        "LYS",
    ]
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
        (" ", 3, " "),
        (" ", 4, " "),
        (" ", 5, " "),
    ]
    assert "OXT" in residues[-1]
    assert all("OXT" not in residue for residue in residues[:-1])

    model1_b_before = chain_signature(structure, 1, "B")
    append_residues(
        structure,
        "VK",
        terminus="N",
        model_id=1,
        chain_id="B",
    )
    assert chain_signature(structure, 0, "A") == model0_a_before
    assert chain_signature(structure, 0, "B") == model0_b_before
    assert chain_signature(structure, 1, "A") == model1_a_before
    residues = chain_residues(structure, 1, "B")
    assert [residue.get_resname() for residue in residues] == [
        "VAL",
        "LYS",
        "ALA",
        "GLY",
        "VAL",
        "LEU",
        "LYS",
    ]
    assert [residue.get_id()[1] for residue in residues] == [
        -1,
        0,
        1,
        2,
        3,
        4,
        5,
    ]
    assert chain_signature(structure, 1, "B")[2:] == model1_b_before
    report = validate_structure(
        structure,
        sequence="VKAGVLK",
        model_id=1,
        chain_id="B",
    )
    assert report.ok, report.summary()
    assert report.issues == []


def test_get_reference_residue_and_model_id_errors():
    structure = build_multi_chain(
        [{"chain_id": "A", "sequence": "AG"}], models=2
    )
    model0_first = PeptideBuilder.getReferenceResidue(
        structure, 0, model_id=0, chain_id="A"
    )
    model1_last = PeptideBuilder.getReferenceResidue(
        structure, -1, model_id=1, chain_id="A"
    )
    assert model0_first is structure[0]["A"].child_list[0]
    assert model1_last is structure[1]["A"].child_list[-1]
    assert model0_first.get_resname() == "ALA"
    assert model1_last.get_resname() == "GLY"

    with pytest.raises(ValueError, match="Model 7 not found"):
        PeptideBuilder.getReferenceResidue(
            structure, 0, model_id=7, chain_id="A"
        )
    with pytest.raises(ValueError, match="Chain 'Z' not found"):
        PeptideBuilder.getReferenceResidue(
            structure, 0, model_id=1, chain_id="Z"
        )

    # Model 1 can carry a chain that model 0 does not have.
    structure = build_peptide("AG")
    model1 = Model(1, serial_num=2)
    chain_b = Chain("B")
    for residue in chain_residues(structure):
        chain_b.add(residue.copy())
    model1.add(chain_b)
    structure.add(model1)
    model0_before = chain_signature(structure, 0, "A")
    append_residue(
        structure, "K", model_id=1, chain_id="B"
    )
    insert_residue(
        structure, "A", 1, model_id=1, chain_id="B"
    )
    assert chain_signature(structure, 0, "A") == model0_before
    assert [
        residue.get_resname()
        for residue in chain_residues(structure, 1, "B")
    ] == ["ALA", "ALA", "GLY", "LYS"]
    with pytest.raises(ValueError, match="Chain 'B' not found in model 0"):
        PeptideBuilder.getReferenceResidue(
            structure, 0, model_id=0, chain_id="B"
        )
