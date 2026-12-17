"""Tests for appending residues to an existing peptide structure.

Every test works in memory; the PDB files under ``tests/pdbs`` are read-only
inputs and no files are written.
"""

import pathlib

import pytest
from Bio.PDB import PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    append_residue,
    append_residues,
    build_peptide,
    validate_structure,
)

PDB_DIR = pathlib.Path(__file__).parent / "pdbs"
EXTENDED_SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"
BACKBONE_AND_CB = {"N", "CA", "C", "O", "CB"}


def load_structure(filename):
    return PDBParser(QUIET=True).get_structure(filename, str(PDB_DIR / filename))


def chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


def atoms_by_name(residue):
    return {atom.get_name(): tuple(atom.coord) for atom in residue.get_atoms()}


def structure_signature(structure, model_id=0, chain_id="A"):
    signature = []
    for residue in chain_residues(structure, model_id, chain_id):
        atoms = tuple(
            (atom.get_name(), tuple(atom.coord)) for atom in residue.get_atoms()
        )
        signature.append((residue.get_id(), residue.get_resname(), atoms))
    return signature


def single_residue_structure(model_id=0, chain_id="B", residue_id=(" ", 1, " ")):
    residue = PeptideBuilder.initialize_res("A")[0]["A"].child_list[0]
    residue.id = residue_id
    structure = Structure("X")
    model = Model(model_id)
    chain = Chain(chain_id)
    chain.add(residue)
    model.add(chain)
    structure.add(model)
    return structure


def test_append_single_residue():
    structure = load_structure("extended.pdb")

    returned = append_residue(structure, "A")

    assert returned is structure
    residues = chain_residues(structure)
    assert len(residues) == 21
    assert [residue.get_id() for residue in residues[:20]] == [
        (" ", number, " ") for number in range(1, 21)
    ]
    new_residue = residues[-1]
    assert new_residue.get_id() == (" ", 21, " ")
    assert new_residue.get_resname() == "ALA"
    assert set(atoms_by_name(new_residue)) >= BACKBONE_AND_CB
    assert "OXT" not in new_residue

    report = validate_structure(structure, sequence=EXTENDED_SEQUENCE + "A")
    assert report.ok, report.summary()


def test_append_single_residue_preserves_existing_coordinates():
    structure = load_structure("extended.pdb")
    original = {
        residue.get_id()[1]: atoms_by_name(residue)
        for residue in chain_residues(structure)
    }

    append_residue(structure, "A")

    residues = chain_residues(structure)
    for residue in residues[:20]:
        number = residue.get_id()[1]
        expected = dict(original[number])
        current = atoms_by_name(residue)
        if number == 20:
            # Only the original terminal carbonyl O is recomputed.
            assert current["O"] != expected["O"]
            current.pop("O")
            expected.pop("O")
        assert current == expected


def test_append_multiple_residues_with_global_preset():
    structure = load_structure("extended.pdb")

    returned = append_residues(structure, "AK", secondary_structure="a")

    assert returned is structure
    residues = chain_residues(structure)
    assert len(residues) == 22
    assert [residue.get_id() for residue in residues[-2:]] == [
        (" ", 21, " "),
        (" ", 22, " "),
    ]
    assert [residue.get_resname() for residue in residues[-2:]] == ["ALA", "LYS"]

    manual = load_structure("extended.pdb")
    for code in ("A", "K"):
        geo = Geometry.geometry(code)
        geo.phi, geo.psi_im1 = -60.0, -50.0
        PeptideBuilder.add_residue(manual, geo)
    assert structure_signature(structure) == structure_signature(manual)


def test_append_multiple_residues_with_per_residue_structure():
    structure = load_structure("extended.pdb")
    append_residues(structure, "AK", secondary_structure=[(-140.0, 130.0), "l"])

    manual = load_structure("extended.pdb")
    geo_a = Geometry.geometry("A")
    geo_a.phi, geo_a.psi_im1 = -140.0, 130.0
    PeptideBuilder.add_residue(manual, geo_a)
    PeptideBuilder.add_residue(manual, Geometry.geometry("K"))

    assert structure_signature(structure) == structure_signature(manual)


def test_append_residues_default_geometry_matches_explicit_l():
    default = load_structure("extended.pdb")
    append_residues(default, "AG")
    explicit = load_structure("extended.pdb")
    append_residues(explicit, "AG", secondary_structure="l")

    assert structure_signature(default) == structure_signature(explicit)


def test_append_residues_rotamers_match_manual():
    values = [70.0, -170.0, 60.0, -60.0]
    structure = load_structure("extended.pdb")
    append_residues(structure, "AK", rotamers={1: values})

    manual = load_structure("extended.pdb")
    PeptideBuilder.add_residue(manual, "A")
    geo_k = Geometry.geometry("K")
    geo_k.inputRotamers(values)
    PeptideBuilder.add_residue(manual, geo_k)

    assert structure_signature(structure) == structure_signature(manual)


def test_append_moves_oxt_to_new_terminus():
    structure = load_structure("extended_OXT.pdb")
    append_residue(structure, "A")

    residues = chain_residues(structure)
    assert len(residues) == 21
    assert "OXT" not in residues[19]
    assert "OXT" in residues[20]
    oxt_atoms = [
        atom
        for residue in residues
        for atom in residue.get_atoms()
        if atom.get_name() == "OXT"
    ]
    assert len(oxt_atoms) == 1


def test_append_without_preserving_oxt():
    structure = load_structure("extended_OXT.pdb")
    append_residue(structure, "A", preserve_oxt=False)

    residues = chain_residues(structure)
    assert len(residues) == 21
    assert all("OXT" not in residue for residue in residues)


def test_append_residues_moves_oxt_to_last_new_residue():
    structure = load_structure("extended_OXT.pdb")
    append_residues(structure, "AK")

    residues = chain_residues(structure)
    assert len(residues) == 22
    assert "OXT" not in residues[19]
    assert "OXT" not in residues[20]
    assert "OXT" in residues[21]


def test_append_without_original_oxt_adds_none():
    structure = load_structure("extended.pdb")
    append_residue(structure, "A", preserve_oxt=True)

    assert all("OXT" not in residue for residue in chain_residues(structure))


def test_append_rejects_capped_terminus():
    with pytest.raises(ValueError, match="capped C terminus"):
        append_residue(build_peptide("A", cap=1), "A")
    with pytest.raises(ValueError, match="capped C terminus"):
        append_residue(PeptideBuilder.initialize_res("ACE"), "A")


def test_append_rejects_missing_backbone_atom():
    for atom_name in ("N", "CA", "C", "O"):
        structure = load_structure("extended.pdb")
        del structure[0]["A"][20][atom_name]
        with pytest.raises(ValueError, match="missing atom"):
            append_residue(structure, "A")
        assert len(chain_residues(structure)) == 20


def test_append_rejects_empty_or_missing_chain_or_model():
    empty = Structure("X")
    model = Model(0)
    model.add(Chain("A"))
    empty.add(model)
    with pytest.raises(ValueError, match="no residues"):
        append_residue(empty, "A")
    with pytest.raises(ValueError, match="no residues"):
        append_residues(empty, "A")

    structure = load_structure("extended.pdb")
    with pytest.raises(ValueError, match="Chain 'B' not found"):
        append_residue(structure, "A", chain_id="B")
    with pytest.raises(ValueError, match="Model 1 not found"):
        append_residue(structure, "A", model_id=1)


def test_append_rejects_hetero_terminal_residue():
    structure = load_structure("extended.pdb")
    structure[0]["A"].add(Residue(("H_XYZ", 21, " "), "XYZ", "    "))

    with pytest.raises(ValueError, match="standard amino acids"):
        append_residue(structure, "A")


def test_append_residues_rejects_invalid_sequence():
    for sequence in ("", "AZ", "A1"):
        structure = load_structure("extended.pdb")
        with pytest.raises(ValueError):
            append_residues(structure, sequence)
        assert len(chain_residues(structure)) == 20


def test_append_residues_rejects_invalid_secondary_structure():
    for secondary_structure in ("x", ["a"], ["a", "unknown"]):
        structure = load_structure("extended.pdb")
        with pytest.raises(ValueError):
            append_residues(
                structure, "AK", secondary_structure=secondary_structure
            )
        assert len(chain_residues(structure)) == 20


def test_append_residues_rejects_invalid_rotamers():
    for rotamers in ({2: [70.0, -170.0]}, {"x": [70.0]}, {0: [1.0, 2.0]}):
        structure = load_structure("extended.pdb")
        with pytest.raises(ValueError):
            append_residues(structure, "AK", rotamers=rotamers)
        assert len(chain_residues(structure)) == 20


def test_append_rejects_ace_residue():
    structure = load_structure("extended.pdb")
    with pytest.raises(ValueError, match="ACE"):
        append_residue(structure, "ACE")
    with pytest.raises(ValueError, match="ACE"):
        append_residue(structure, Geometry.geometry("ACE"))
    assert len(chain_residues(structure)) == 20


def test_append_nme_rejects_preserving_oxt():
    structure = load_structure("extended_OXT.pdb")
    with pytest.raises(ValueError, match="OXT"):
        append_residue(structure, "NME")

    residues = chain_residues(structure)
    assert len(residues) == 20
    assert "OXT" in residues[-1]


def test_append_nme_without_oxt_or_without_preserving():
    structure = load_structure("extended.pdb")
    append_residue(structure, "NME")
    residues = chain_residues(structure)
    assert len(residues) == 21
    assert residues[-1].get_resname() == "NME"
    assert "C" not in residues[-1] and "O" not in residues[-1]

    with_oxt = load_structure("extended_OXT.pdb")
    append_residue(with_oxt, "NME", preserve_oxt=False)
    residues = chain_residues(with_oxt)
    assert len(residues) == 21
    assert residues[-1].get_resname() == "NME"
    assert all("OXT" not in residue for residue in residues)


def test_append_residue_accepts_string_or_geometry():
    from_string = load_structure("extended.pdb")
    append_residue(from_string, "A")
    from_geo = load_structure("extended.pdb")
    append_residue(from_geo, Geometry.geometry("A"))

    assert structure_signature(from_string) == structure_signature(from_geo)


def test_append_residue_explicit_angles_only_apply_to_strings():
    explicit = load_structure("extended.pdb")
    append_residue(explicit, "A", phi=-140.0, psi_im1=130.0, omega=180.0)

    manual = load_structure("extended.pdb")
    geo = Geometry.geometry("A")
    geo.phi, geo.psi_im1, geo.omega = -140.0, 130.0, 180.0
    PeptideBuilder.add_residue(manual, geo)
    assert structure_signature(explicit) == structure_signature(manual)

    ignored = load_structure("extended.pdb")
    append_residue(
        ignored, Geometry.geometry("A"), phi=-140.0, psi_im1=130.0, omega=0.0
    )
    default = load_structure("extended.pdb")
    append_residue(default, "A")
    assert structure_signature(ignored) == structure_signature(default)


def test_append_on_non_default_chain_and_model():
    structure = single_residue_structure(model_id=1, chain_id="B")
    append_residue(structure, "G", chain_id="B", model_id=1)

    residues = list(structure[1]["B"])
    assert [residue.get_id() for residue in residues] == [
        (" ", 1, " "),
        (" ", 2, " "),
    ]
    assert [residue.get_resname() for residue in residues] == ["ALA", "GLY"]


def test_append_uses_sequential_numbering_with_empty_insertion_code():
    structure = single_residue_structure(
        model_id=0, chain_id="B", residue_id=(" ", 7, "A")
    )
    append_residue(structure, "G", chain_id="B")

    residues = list(structure[0]["B"])
    assert [residue.get_id() for residue in residues] == [
        (" ", 7, "A"),
        (" ", 8, " "),
    ]


def test_append_rejects_duplicate_residue_number():
    terminal = PeptideBuilder.initialize_res("A")[0]["A"].child_list[0]
    structure = Structure("X")
    model = Model(0)
    chain = Chain("A")
    chain.add(Residue((" ", 2, " "), "ALA", "    "))
    chain.add(terminal)
    model.add(chain)
    structure.add(model)

    with pytest.raises(ValueError, match="already uses"):
        append_residue(structure, "A")
    assert len(chain_residues(structure)) == 2


def test_append_leaves_other_chains_and_models_untouched():
    structure = load_structure("extended.pdb")
    other = single_residue_structure(model_id=1, chain_id="C")
    other_model = other[1]
    structure.add(other_model)
    other_before = structure_signature(structure, model_id=1, chain_id="C")

    append_residues(structure, "AG")

    assert len(chain_residues(structure)) == 22
    assert structure_signature(structure, model_id=1, chain_id="C") == other_before
    assert len(list(structure[1]["C"])) == 1
