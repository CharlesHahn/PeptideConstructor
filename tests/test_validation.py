"""Tests for the peptide geometry and stereochemistry validation module.

Every test builds and inspects structures in memory; no files are written.
"""

from dataclasses import FrozenInstanceError

import pytest
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

from PeptideConstructor import PeptideBuilder, build_peptide, validate_structure
from PeptideConstructor.validation import (
    THREE_TO_ONE,
    PeptideValidationError,
    ValidationIssue,
    ValidationReport,
)


def chain_residues(structure):
    return list(structure[0]["A"])


def move_ca(structure, residue_index, offset=0.3):
    ca = chain_residues(structure)[residue_index]["CA"]
    coord = ca.coord.copy()
    coord[0] += offset
    ca.set_coord(coord)


def build_nonplanar_peptide(omega=90.0):
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(structure, "C", omega=omega)
    PeptideBuilder.add_residue(structure, "D")
    PeptideBuilder.add_residue(structure, "E")
    return structure


def test_three_to_one_covers_the_standard_amino_acids():
    assert len(THREE_TO_ONE) == 20
    assert THREE_TO_ONE["ALA"] == "A"
    assert THREE_TO_ONE["GLY"] == "G"
    assert THREE_TO_ONE["PRO"] == "P"
    assert THREE_TO_ONE["TRP"] == "W"
    assert sorted(THREE_TO_ONE.values()) == list("ACDEFGHIKLMNPQRSTVWY")


def test_validate_structure_is_exported_by_the_package():
    import PeptideConstructor

    assert PeptideConstructor.validate_structure is validate_structure


def test_ideal_l_peptide_is_valid():
    report = validate_structure(build_peptide("ACDE"), sequence="ACDE")

    assert report.ok
    assert report.errors == []
    # The ideal builder output matches the reference geometry exactly.
    assert report.warnings == []
    assert report.summary().startswith("Validation: 0 error(s), 0 warning(s).")


def test_ideal_d_peptide_matches_lowercase_sequence():
    report = validate_structure(build_peptide("acde"), sequence="acde")

    assert report.ok
    assert report.issues == []


def test_d_peptide_flagged_against_uppercase_sequence():
    report = validate_structure(build_peptide("acde"), sequence="ACDE")

    assert not report.ok
    assert [issue.code for issue in report.errors] == [
        "chirality_mismatch"
    ] * 4
    assert [issue.residue_id for issue in report.errors] == [1, 2, 3, 4]


@pytest.mark.parametrize("cap", [0, 1, 2, 3])
def test_capped_peptide_is_valid(cap):
    report = validate_structure(build_peptide("AK", cap=cap), sequence="AK")

    assert report.ok
    assert report.issues == []


def test_single_residue_with_terminal_oxt_is_valid():
    structure = build_peptide("A", cap=0)
    assert "OXT" in chain_residues(structure)[0]

    report = validate_structure(structure, sequence="A")

    assert report.ok
    assert report.issues == []


def test_nme_capped_peptide_without_oxt_is_valid():
    structure = build_peptide("A", cap=3)
    residues = chain_residues(structure)
    assert residues[-1].get_resname() == "NME"
    assert not any("OXT" in residue for residue in residues)

    report = validate_structure(structure, sequence="A")

    assert report.ok
    assert report.issues == []


def test_missing_backbone_atom_is_an_error():
    structure = build_peptide("ACDE")
    chain_residues(structure)[0].detach_child("O")

    report = validate_structure(structure)

    assert not report.ok
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("missing_atom", 1)
    ]


def test_strict_raises_on_errors_and_default_does_not():
    structure = build_peptide("ACDE")
    chain_residues(structure)[0].detach_child("O")

    report = validate_structure(structure, strict=False)
    assert isinstance(report, ValidationReport)
    assert not report.ok

    with pytest.raises(PeptideValidationError, match="missing_atom"):
        validate_structure(structure, strict=True)


def test_missing_chirality_atom_is_skipped_by_the_chirality_check():
    structure = build_peptide("ACDE")
    chain_residues(structure)[0].detach_child("N")

    report = validate_structure(structure, sequence="ACDE")

    assert [issue.code for issue in report.errors] == ["missing_atom"]
    assert report.errors[0].residue_id == 1


def test_raise_if_invalid_is_a_no_op_for_clean_reports():
    report = validate_structure(build_peptide("A"), sequence="A")

    report.raise_if_invalid()


def test_moved_ca_reports_bond_length_warning():
    structure = build_peptide("ACDE")
    move_ca(structure, 0)

    report = validate_structure(structure)
    warnings = [issue for issue in report.warnings if issue.code == "bond_length"]

    assert report.ok
    assert report.errors == []
    assert warnings
    assert {issue.residue_id for issue in warnings} == {1}
    assert all(
        issue.value is not None and issue.expected is not None
        for issue in warnings
    )


def test_bond_tolerance_controls_bond_length_warnings():
    structure = build_peptide("ACDE")
    move_ca(structure, 0, offset=0.3)

    assert any(
        issue.code == "bond_length"
        for issue in validate_structure(structure).issues
    )
    assert not any(
        issue.code == "bond_length"
        for issue in validate_structure(structure, bond_tolerance=1.0).issues
    )


def test_nonplanar_peptide_bond_reports_omega_warning():
    report = validate_structure(build_nonplanar_peptide(omega=90.0))

    assert report.ok
    assert [issue.code for issue in report.warnings] == ["omega_nonplanar"]
    warning = report.warnings[0]
    assert warning.residue_id == 2
    assert warning.value == pytest.approx(90.0, abs=1.0)
    assert warning.expected == pytest.approx(180.0)


def test_cis_peptide_bond_is_accepted():
    structure = PeptideBuilder.initialize_res("A")
    PeptideBuilder.add_residue(structure, "P", omega=0.0)

    report = validate_structure(structure)

    assert report.ok
    assert not any(
        issue.code == "omega_nonplanar" for issue in report.issues
    )


def test_clashing_side_chains_report_warning():
    structure = build_peptide("ACDE")
    residues = chain_residues(structure)
    coord = residues[0]["CB"].coord.copy()
    coord[1] -= 1.0
    residues[2]["CB"].set_coord(coord)

    report = validate_structure(structure)
    clashes = [issue for issue in report.warnings if issue.code == "clash"]

    assert report.ok
    assert len(clashes) == 1
    assert clashes[0].residue_id == 1
    assert clashes[0].value is not None
    assert clashes[0].value < 1.8
    assert not any(
        issue.code == "clash"
        for issue in validate_structure(
            structure, check_clashes=False
        ).issues
    )


def test_unsupported_residue_is_reported_and_skipped():
    structure = build_peptide("AG")
    chain_residues(structure)[1].resname = "MSE"

    report = validate_structure(structure)
    warnings = [
        issue
        for issue in report.warnings
        if issue.code == "unsupported_residue"
    ]

    assert report.ok
    assert report.errors == []
    assert len(warnings) == 1
    assert warnings[0].residue_id == 2


def test_misplaced_caps_report_cap_position_errors():
    structure = build_peptide("AK", cap=1)
    chain = structure[0]["A"]
    nme = list(chain)[-1]
    chain.child_list.remove(nme)
    chain.child_list.insert(0, nme)

    report = validate_structure(structure)
    positions = [
        issue for issue in report.errors if issue.code == "cap_position"
    ]

    assert not report.ok
    assert len(positions) == 2
    assert {issue.residue_id for issue in positions} == {1, 4}


def test_cap_atom_errors():
    structure = build_peptide("AK", cap=1)
    residues = chain_residues(structure)
    ace, nme = residues[0], residues[-1]
    ace.add(Atom("N", ace["CH3"].coord.copy(), 0.0, 1.0, " ", " N", 0, "N"))
    nme.add(Atom("C", nme["CH3"].coord.copy(), 0.0, 1.0, " ", " C", 0, "C"))

    report = validate_structure(structure)

    assert not report.ok
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("cap_atoms", 1),
        ("cap_atoms", 4),
    ]


def test_missing_cap_atom_is_an_error():
    structure = build_peptide("AK", cap=2)
    chain_residues(structure)[0].detach_child("CH3")

    report = validate_structure(structure)

    assert not report.ok
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("missing_atom", 1)
    ]


def test_oxt_on_non_terminal_residue_is_an_error():
    structure = build_peptide("AK", cap=1)
    residue = chain_residues(structure)[1]
    residue.add(
        Atom("OXT", residue["O"].coord.copy(), 0.0, 1.0, " ", "OXT", 0, "O")
    )

    report = validate_structure(structure)

    assert not report.ok
    assert [issue.code for issue in report.errors] == ["oxt_position"]
    assert report.errors[0].residue_id == 2


def test_oxt_on_nme_cap_is_an_error():
    structure = build_peptide("A", cap=3)
    nme = chain_residues(structure)[-1]
    coord = nme["N"].coord.copy()
    coord[0] += 0.5
    nme.add(Atom("OXT", coord, 0.0, 1.0, " ", "OXT", 0, "O"))

    report = validate_structure(structure)

    assert not report.ok
    assert "oxt_position" in [issue.code for issue in report.errors]
    assert [issue.residue_id for issue in report.errors] == [2]


def test_sequence_mismatch_reports_errors():
    structure = build_peptide("ACDE")

    too_short = validate_structure(structure, sequence="ACD")
    assert [(issue.code, issue.residue_id) for issue in too_short.errors] == [
        ("sequence_mismatch", None)
    ]

    wrong_letter = validate_structure(structure, sequence="ACDF")
    assert [
        (issue.code, issue.residue_id) for issue in wrong_letter.errors
    ] == [("sequence_mismatch", 4)]


def test_duplicate_atom_is_an_error():
    structure = build_peptide("ACDE")
    residue = chain_residues(structure)[0]
    residue.child_list.append(residue["CB"])

    report = validate_structure(structure)

    assert not report.ok
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("duplicate_atom", 1)
    ]


def test_missing_model_or_chain_raises_value_error():
    structure = build_peptide("AK")

    with pytest.raises(ValueError, match="Chain 'B'"):
        validate_structure(structure, chain_id="B")
    with pytest.raises(ValueError, match="Model 5"):
        validate_structure(structure, model_id=5)


def test_empty_chain_is_an_error():
    structure = Structure("empty")
    model = Model(0)
    chain = Chain("A")
    model.add(chain)
    structure.add(model)

    report = validate_structure(structure)

    assert not report.ok
    assert [(issue.code, issue.residue_id) for issue in report.errors] == [
        ("empty_chain", None)
    ]
    assert "empty_chain" in report.summary()

    with pytest.raises(PeptideValidationError, match="empty_chain"):
        validate_structure(structure, strict=True)


def test_sequence_must_be_a_string():
    with pytest.raises(ValueError, match="sequence must be a string"):
        validate_structure(build_peptide("AK"), sequence=123)


def test_issue_is_frozen_and_report_summary_is_not_empty():
    issue = ValidationIssue("error", "missing_atom", 1, "missing O atom")
    assert issue.value is None
    assert issue.expected is None
    with pytest.raises(FrozenInstanceError):
        issue.code = "other"

    report = ValidationReport([issue])
    assert not report.ok
    assert report.errors == [issue]
    assert report.warnings == []
    assert report.summary()
    assert "missing_atom" in report.summary()
