import math
from pathlib import Path

import pytest
from Bio.PDB.Polypeptide import PPBuilder
from Bio.PDB import PDBParser
from Bio.PDB.Residue import Residue
from Bio.PDB.vectors import calc_dihedral

from PeptideConstructor import PeptideBuilder
from PeptideConstructor import Geometry
from PeptideConstructor import build_peptide


def compare_residues(r1, r2) -> bool:
    if not r1 == r2:
        return False
    if not r1.get_resname() == r2.get_resname():
        return False
    if not len(list(r1.get_atoms())) == len(list(r2.get_atoms())):
        return False

    result = True
    for a1, a2 in zip(r1, r2):
        result = result and a1.get_name() == a2.get_name()
        result = result and (abs(a1.coord - a2.coord) < 0.001).all()

    return result


def compare_to_reference(structure, ref_file) -> bool:
    parser = PDBParser()
    ref_structure = parser.get_structure("test", str(Path("tests", "pdbs", ref_file)))

    res = list(list(structure[0])[0])
    ref_res = list(list(ref_structure[0])[0])
    if not len(res) == len(ref_res):
        return False

    result = True
    for r1, r2 in zip(res, ref_res):
        result = result and compare_residues(r1, r2)

    return result


def test_add_residue():
    """
    Build a peptide containing all 20 amino acids
    """
    structure = PeptideBuilder.initialize_res("A")
    for aa in "CDEFGHIKLMNPQRSTVWY":
        PeptideBuilder.add_residue(structure, aa)

    # extract peptide from structure and compare to expected
    ppb = PPBuilder()
    pp = next(iter(ppb.build_peptides(structure)))
    assert pp.get_sequence() == "ACDEFGHIKLMNPQRSTVWY"

    assert compare_to_reference(structure, "extended.pdb")


def test_add_residue2():
    """
    Build a helix containing all 20 amino acids, with slowly varying backbone angles
    """
    phi = -60
    psi_im1 = -40
    geo = Geometry.geometry("A")
    geo.phi = phi
    geo.psi_im1 = psi_im1
    structure = PeptideBuilder.initialize_res(geo)

    for aa in "CDEFGHIKLMNPQRSTVWY":
        phi += 1
        psi_im1 -= 1
        geo = Geometry.geometry(aa)
        geo.phi = phi
        geo.psi_im1 = psi_im1
        PeptideBuilder.add_residue(structure, geo)

    assert compare_to_reference(structure, "helix.pdb")


def test_make_structure_from_geos():
    """Build a helix containing all 20 amino acids from list of geometries.
    The structure should be identical to `extended.pdb`
    """
    geos = [Geometry.geometry(aa) for aa in "ACDEFGHIKLMNPQRSTVWY"]
    structure = PeptideBuilder.make_structure_from_geos(geos)
    assert compare_to_reference(structure, "extended.pdb")


def test_make_extended_structure():
    """
    Build a peptide containing all 20 amino acids in extended conformation.
    The structure should be identical to `extended.pdb`
    """
    structure = PeptideBuilder.make_extended_structure("ACDEFGHIKLMNPQRSTVWY")
    assert compare_to_reference(structure, "extended.pdb")

    # test unit tests by comparing structures that don't match
    structure = PeptideBuilder.make_extended_structure("ACDEFGHIKLMNPQRSTVW")
    assert not compare_to_reference(structure, "extended.pdb")
    structure = PeptideBuilder.make_extended_structure("ACDEFGHIKLMNPQRSTVWW")
    assert not compare_to_reference(structure, "extended.pdb")


def test_make_structure_from_geos2():
    """
    Build a peptide containing all 20 amino acids from list of geometries.
    The structure should be identical to `extended.pdb`
    """
    geos = [Geometry.geometry(aa) for aa in "ACDEFGHIKLMNPQRSTVWY"]
    structure = PeptideBuilder.make_structure_from_geos(geos)
    assert compare_to_reference(structure, "extended.pdb")


def test_make_structure():
    """
    Build a helix containing all 20 amino acids, with slowly varying
    backbone angles, using make_structure().
    The resulting structure should be identical to `helix.pdb`
    """
    phi_list = []
    psi_im1_list = []

    for i in range(1, 20):
        phi_list.append(-60 + i)
        psi_im1_list.append(-40 - i)
    structure = PeptideBuilder.make_structure(
        "ACDEFGHIKLMNPQRSTVWY", phi_list, psi_im1_list
    )
    assert compare_to_reference(structure, "helix.pdb")


def test_make_structure2():
    """
    Build a helix containing all 20 amino acids, with slowly varying
    backbone angles, using make_structure(). Now we're changing omega also.
    The first half of the resulting structure should be identical to
    `helix.pdb`, while the second half should be slightly different.
    """
    phi_list = []
    psi_im1_list = []
    omega_list = []

    for i in range(1, 20):
        phi_list.append(-60 + i)
        psi_im1_list.append(-40 - i)
        omega_list.append(180)

    for i in range(9, 19):
        omega_list[i] = -178

    structure = PeptideBuilder.make_structure(
        "ACDEFGHIKLMNPQRSTVWY", phi_list, psi_im1_list, omega_list
    )
    assert compare_to_reference(structure, "helix2.pdb")


def test_add_terminal_OXT():
    """
    Build a peptide with terminal OXT
    """
    structure = PeptideBuilder.initialize_res("A")
    for aa in "CDEFGHIKLMNPQRSTVWY":
        PeptideBuilder.add_residue(structure, aa)
    PeptideBuilder.add_terminal_OXT(structure)
    assert compare_to_reference(structure, "extended_OXT.pdb")
    # check that presence of OXT is tested
    assert not compare_to_reference(structure, "extended.pdb")


def get_atom_names(residue):
    return [atom.get_name() for atom in residue.get_atoms()]


def assert_structures_identical(structure1, structure2):
    residues1 = list(structure1[0]["A"])
    residues2 = list(structure2[0]["A"])
    assert len(residues1) == len(residues2)

    for residue1, residue2 in zip(residues1, residues2):
        assert residue1.get_resname() == residue2.get_resname()
        atoms1 = list(residue1.get_atoms())
        atoms2 = list(residue2.get_atoms())
        assert len(atoms1) == len(atoms2)
        for atom1, atom2 in zip(atoms1, atoms2):
            assert atom1.get_name() == atom2.get_name()
            assert (abs(atom1.coord - atom2.coord) < 1e-6).all()


def terminal_psi(structure):
    """Return the terminal psi dihedral of an NME-capped structure."""
    residues = list(structure[0]["A"])
    last_input = residues[-2]
    nme = residues[-1]
    dihedral = calc_dihedral(
        last_input["N"].get_vector(),
        last_input["CA"].get_vector(),
        last_input["C"].get_vector(),
        nme["N"].get_vector(),
    )
    return math.degrees(dihedral)


def manual_capped_structure(sequence, nme_psi=None):
    """Build ACE + peptide + NME by hand, optionally overriding the NME psi."""
    structure = PeptideBuilder.initialize_res("ACE")
    for aa in sequence:
        PeptideBuilder.add_residue(structure, Geometry.geometry(aa))
    nme_geo = Geometry.geometry("NME")
    if nme_psi is not None:
        nme_geo.psi_im1 = nme_psi
    PeptideBuilder.add_residue(structure, nme_geo)
    return structure


def test_make_extended_structure_capping():
    """ACE and NME caps must end up with the correct atom sets."""
    structure = PeptideBuilder.make_extended_structure("A", capping=True)
    residues = list(structure[0]["A"])

    assert [residue.get_resname() for residue in residues] == ["ACE", "ALA", "NME"]
    assert set(get_atom_names(residues[0])) == {"CH3", "C", "O"}
    assert set(get_atom_names(residues[1])) == {"N", "CA", "C", "O", "CB"}
    assert set(get_atom_names(residues[2])) == {"N", "CH3"}


def test_make_extended_structure_capping_d_terminus_psi():
    """A D terminus must give NME the D terminal psi (-140), not +140."""
    structure = PeptideBuilder.make_extended_structure("Aa", capping=True)

    assert terminal_psi(structure) == pytest.approx(-140.0)
    manual = manual_capped_structure("Aa", Geometry.geometry("a").psi_im1)
    assert_structures_identical(structure, manual)
    # build_peptide() implements the same rule for its NME cap.
    assert_structures_identical(structure, build_peptide("Aa", cap=1))


def test_make_extended_structure_capping_keeps_l_terminal_psi():
    """An L terminus keeps the legacy NME terminal psi (+140)."""
    structure = PeptideBuilder.make_extended_structure("A", capping=True)

    assert terminal_psi(structure) == pytest.approx(140.0)
    assert_structures_identical(structure, manual_capped_structure("A"))
    assert_structures_identical(structure, build_peptide("A", cap=1))


def test_initialize_res_rejects_nme():
    """NME is a C-terminal cap and can never start a peptide."""
    with pytest.raises(ValueError, match="NME is a C-terminal cap"):
        PeptideBuilder.initialize_res("NME")
    with pytest.raises(ValueError, match="NME is a C-terminal cap"):
        PeptideBuilder.initialize_res(Geometry.geometry("NME"))


def test_add_terminal_OXT_single_residue():
    """A single residue can carry a terminal OXT."""
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_terminal_OXT(structure)

    assert get_atom_names(structure[0]["A"][1]) == [
        "N",
        "CA",
        "C",
        "O",
        "CB",
        "OXT",
    ]


def test_add_terminal_OXT_rejects_caps():
    """Capping residues cannot receive an OXT."""
    with pytest.raises(ValueError, match="capped residue"):
        PeptideBuilder.add_terminal_OXT(PeptideBuilder.initialize_res("ACE"))
    with pytest.raises(ValueError, match="capped residue"):
        PeptideBuilder.add_terminal_OXT(
            PeptideBuilder.make_extended_structure("A", capping=True)
        )


def test_add_terminal_OXT_rejects_duplicate():
    """Adding OXT twice must fail instead of silently duplicating it."""
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_terminal_OXT(structure)
    with pytest.raises(ValueError, match="already has an OXT atom"):
        PeptideBuilder.add_terminal_OXT(structure)


def test_add_terminal_OXT_rejects_missing_atoms():
    """A residue without the atoms needed for OXT placement is rejected."""
    for atom_name in ("N", "CA", "C", "O"):
        structure = PeptideBuilder.initialize_res("A")
        del structure[0]["A"][1][atom_name]
        with pytest.raises(ValueError, match="missing atom"):
            PeptideBuilder.add_terminal_OXT(structure)


def test_ace_cap_removes_template_nitrogen():
    """The ACE template N disappears after the first peptide bond."""
    structure = PeptideBuilder.initialize_res("ACE")
    PeptideBuilder.add_residue(structure, "A")
    residues = list(structure[0]["A"])

    assert [residue.get_resname() for residue in residues] == ["ACE", "ALA"]
    assert get_atom_names(residues[0]) == ["CH3", "C", "O"]
    assert "N" not in get_atom_names(residues[0])


def test_add_residue_string_uses_geometry_defaults():
    """The string "a" must keep the D-amino-acid default angles, like a Geo object."""
    string_structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(string_structure, "a")

    geo_structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(geo_structure, Geometry.geometry("a"))

    assert_structures_identical(string_structure, geo_structure)


def test_add_residue_explicit_omega():
    """An explicitly passed omega is used as given."""
    default_structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(default_structure, "A")

    omega_structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(omega_structure, "A", omega=0)

    geo = Geometry.geometry("A")
    geo.omega = 0
    geo_structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(geo_structure, geo)

    assert_structures_identical(omega_structure, geo_structure)
    assert not compare_residues(
        list(default_structure[0]["A"])[1], list(omega_structure[0]["A"])[1]
    )


def test_make_structure_rejects_invalid_input():
    """Empty chains and short angle lists are rejected."""
    with pytest.raises(ValueError):
        PeptideBuilder.make_structure("", [], [])
    with pytest.raises(ValueError):
        PeptideBuilder.make_structure("AC", [], [])
    with pytest.raises(ValueError):
        PeptideBuilder.make_structure("AC", [-60], [])
    with pytest.raises(ValueError):
        PeptideBuilder.make_structure("ACD", [-60, -60], [-40, -40], omega=[180])

    # one residue requires no backbone angle, two residues require one each
    structure = PeptideBuilder.make_structure("A", [], [])
    assert [residue.get_resname() for residue in structure[0]["A"]] == ["ALA"]
    structure = PeptideBuilder.make_structure("AC", [-60], [140])
    assert [residue.get_resname() for residue in structure[0]["A"]] == ["ALA", "CYS"]


def test_make_structure_from_geos_rejects_empty():
    with pytest.raises(ValueError):
        PeptideBuilder.make_structure_from_geos([])


def test_make_extended_structure_rejects_empty_chain():
    with pytest.raises(ValueError):
        PeptideBuilder.make_extended_structure("")
    with pytest.raises(ValueError):
        PeptideBuilder.make_extended_structure("", capping=True)


def test_add_residue_rejects_cap_ordering():
    """Nothing can follow NME, and ACE cannot be appended to a chain."""
    with pytest.raises(ValueError, match="after NME"):
        PeptideBuilder.add_residue(
            PeptideBuilder.make_extended_structure("A", capping=True), "A"
        )
    with pytest.raises(ValueError, match="N-terminal cap"):
        PeptideBuilder.add_residue(PeptideBuilder.initialize_res("A"), "ACE")


def test_make_res_of_type_rejects_unsupported_geometry():
    """An unknown geometry must not silently become Glycine."""
    residue = list(PeptideBuilder.initialize_res("A")[0]["A"])[0]
    with pytest.raises(TypeError, match="Unsupported geometry type"):
        PeptideBuilder.make_res_of_type(
            2, residue["N"], residue["CA"], residue["C"], residue["O"], Geometry.Geo()
        )


def test_get_reference_residue_rejects_non_amino_acid():
    structure = PeptideBuilder.initialize_res("A")
    structure[0]["A"].add(Residue(("H_XYZ", 2, " "), "XYZ", "    "))
    with pytest.raises(ValueError, match="not an amino acid"):
        PeptideBuilder.getReferenceResidue(structure, -1)


def test_public_api_exports():
    """__all__ must expose exactly the 33 public builder functions."""
    expected = {
        "calculateCoordinates",
        "makeGly",
        "makeAce",
        "makeNme",
        "makeAla",
        "makeSer",
        "makeCys",
        "makeVal",
        "makeIle",
        "makeLeu",
        "makeThr",
        "makeArg",
        "makeLys",
        "makeAsp",
        "makeAsn",
        "makeGlu",
        "makeGln",
        "makeMet",
        "makeHis",
        "makePro",
        "makePhe",
        "makeTyr",
        "makeTrp",
        "make_res_of_type",
        "initialize_res",
        "getReferenceResidue",
        "add_residue_from_geo",
        "make_extended_structure",
        "add_residue",
        "make_structure",
        "make_structure_from_geos",
        "add_terminal_OXT",
        "recompute_o_dependent_sidechain",
    }
    assert len(PeptideBuilder.__all__) == len(set(PeptideBuilder.__all__)) == 33
    assert set(PeptideBuilder.__all__) == expected
