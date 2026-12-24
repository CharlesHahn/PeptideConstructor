"""Tests for side-chain bond-length and bond-angle validation.

Custom residue files are written to a temporary directory created inside the
tests directory and cleaned up automatically by :mod:`tempfile`.
"""

import json
import tempfile
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser

from PeptideConstructor import (
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    append_residues,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec
from PeptideConstructor.validation import PeptideValidationError


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
        yield Path(directory)


def chain_residues(structure):
    return list(structure[0]["A"])


def custom_document():
    return {
        "schema_version": 1,
        "residues": {
            "FULLA": {
                "pdb_name": "FUL",
                "parent": "A",
                "chirality": "L",
                "method": "custom",
                "site": "CB",
                "atoms": [
                    {
                        "name": "CB",
                        "element": "C",
                        "refs": ["N", "C", "CA"],
                        "length": 1.52,
                        "angle": 109.5,
                        "dihedral": 122.5,
                    },
                    {
                        "name": "C1",
                        "element": "C",
                        "refs": ["N", "CA", "CB"],
                        "length": 1.46,
                        "angle": 112.0,
                        "dihedral": 180.0,
                    },
                ],
                "provenance": {"mode": "user", "notes": "full tree test"},
            },
            "DELTAK": {
                "pdb_name": "DLK",
                "parent": "K",
                "chirality": "L",
                "method": "custom",
                "site": "NZ",
                "atoms": [
                    {
                        "name": "C1",
                        "element": "C",
                        "refs": ["CD", "CE", "NZ"],
                        "length": 1.46,
                        "angle": 112.0,
                        "dihedral": 180.0,
                    }
                ],
                "provenance": {"mode": "user", "notes": "delta test"},
            },
        },
    }


def make_catalog(temp_dir):
    path = temp_dir / "custom_sidechain.json"
    path.write_text(json.dumps(custom_document()), encoding="utf-8")
    return ResidueCatalog.from_files([path])


def test_clean_standard_library_and_custom_have_no_sidechain_warnings(
    temp_dir,
):
    standard = build_peptide("ACDE")
    assert validate_structure(standard, sequence="ACDE").issues == []

    library = build_peptide(["A", "S:phosphorylation", "K"])
    sequence = ["A", "S:phosphorylation", "K"]
    report = validate_structure(library, sequence=sequence)
    assert report.ok
    assert report.issues == []
    assert validate_structure(library).issues == []

    catalog = make_catalog(temp_dir)
    custom = build_peptide(
        ["A", "custom:FULLA", "custom:DELTAK"], catalog=catalog
    )
    custom_sequence = ["A", "custom:FULLA", "custom:DELTAK"]
    report = validate_structure(
        custom, sequence=custom_sequence, catalog=catalog
    )
    assert report.ok
    assert report.issues == []
    assert validate_structure(custom, catalog=catalog).issues == []
    assert validate_structure(custom).issues == []


def test_appended_library_and_custom_residues_validate_cleanly(temp_dir):
    catalog = make_catalog(temp_dir)

    library = build_peptide("A")
    append_residue(library, "S:phosphorylation")
    report = validate_structure(
        library, sequence=["A", "S:phosphorylation"]
    )
    assert report.ok
    assert report.issues == []

    custom = build_peptide("A")
    append_residues(
        custom, ["custom:FULLA", "custom:DELTAK"], catalog=catalog
    )
    report = validate_structure(
        custom,
        sequence=["A", "custom:FULLA", "custom:DELTAK"],
        catalog=catalog,
    )
    assert report.ok
    assert report.issues == []


def test_pdb_roundtrip_library_and_custom_structures_validate_cleanly(
    temp_dir,
):
    catalog = make_catalog(temp_dir)
    parser = PDBParser(QUIET=True)
    cases = [
        (
            build_peptide(["A", "S:phosphorylation", "K"]),
            ["A", "S:phosphorylation", "K"],
            None,
            temp_dir / "library_roundtrip.pdb",
        ),
        (
            build_peptide(
                ["A", "custom:FULLA", "custom:DELTAK"], catalog=catalog
            ),
            ["A", "custom:FULLA", "custom:DELTAK"],
            catalog,
            temp_dir / "custom_roundtrip.pdb",
        ),
    ]
    for structure, sequence, effective_catalog, path in cases:
        writer = PDBIO()
        writer.set_structure(structure)
        writer.save(str(path))
        loaded = parser.get_structure("roundtrip", str(path))

        report = validate_structure(
            loaded, sequence=sequence, catalog=effective_catalog
        )
        assert report.ok, report.summary()
        assert report.issues == [], report.summary()
        assert (
            validate_structure(
                loaded, catalog=effective_catalog
            ).issues
            == []
        )


def test_library_sidechain_bond_length_warning_without_sequence():
    spec = residue_library.get_residue_spec("S:phosphorylation")
    atom_spec = next(atom for atom in spec.atoms if atom.name == "O3")
    structure = build_peptide(["S:phosphorylation"])
    residue = chain_residues(structure)[0]

    ref_c = residue[atom_spec.refs[2]]
    atom = residue[atom_spec.name]
    direction = atom.coord - ref_c.coord
    direction = direction / np.linalg.norm(direction)
    atom.set_coord(
        ref_c.coord + direction * (atom_spec.length + 0.3)
    )

    report = validate_structure(structure)
    assert report.ok
    assert report.errors == []
    warnings = [
        issue for issue in report.warnings if issue.code == "bond_length"
    ]
    assert len(warnings) == 1
    warning = warnings[0]
    assert warning.residue_id == residue.id[1]
    assert warning.message == (
        "Bond O3-P1 deviates from the reference length"
    )
    assert warning.value == pytest.approx(atom_spec.length + 0.3, abs=1e-6)
    assert warning.expected == pytest.approx(atom_spec.length)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert not any(
        issue.code == "bond_angle" for issue in report.warnings
    )

    assert validate_structure(structure, bond_tolerance=1.0).warnings == []
    assert validate_structure(structure, strict=True).ok
    payload = report.to_dict()
    assert payload["ok"] is True
    assert payload["warnings"] == 1
    assert json.dumps(payload, allow_nan=False)


def test_library_sidechain_angle_warning_respects_tolerance():
    spec = residue_library.get_residue_spec("S:phosphorylation")
    atom_spec = next(atom for atom in spec.atoms if atom.name == "O3")
    structure = build_peptide(["S:phosphorylation"])
    residue = chain_residues(structure)[0]

    coordinate = PeptideBuilder.calculateCoordinates(
        residue[atom_spec.refs[0]],
        residue[atom_spec.refs[1]],
        residue[atom_spec.refs[2]],
        atom_spec.length,
        atom_spec.angle + 15.0,
        atom_spec.dihedral,
    )
    residue[atom_spec.name].set_coord(np.asarray(coordinate, dtype=float))

    report = validate_structure(structure)
    assert report.ok
    assert report.errors == []
    warnings = [
        issue for issue in report.warnings if issue.code == "bond_angle"
    ]
    # Moving O3 also changes the two sibling angles at the phosphate P1
    # centre (O1-P1-O3 and O2-P1-O3); the target AtomSpec angle is still the
    # one reported against the declared reference value.
    assert len(warnings) == 3
    warning = next(
        issue
        for issue in warnings
        if issue.message
        == "Angle OG-P1-O3 deviates from the reference value"
    )
    assert warning.residue_id == residue.id[1]
    assert warning.value == pytest.approx(atom_spec.angle + 15.0, abs=1e-4)
    assert warning.expected == pytest.approx(atom_spec.angle)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    sibling_messages = {
        issue.message for issue in warnings if issue is not warning
    }
    assert sibling_messages == {
        "Angle O1-P1-O3 deviates from the reference value",
        "Angle O2-P1-O3 deviates from the reference value",
    }
    assert all(
        issue.residue_id == residue.id[1] and issue.value is not None
        for issue in warnings
    )
    assert not any(
        issue.code == "bond_length" for issue in report.issues
    )

    assert validate_structure(structure, strict=True).ok
    tolerant = validate_structure(structure, angle_tolerance=30.0)
    assert not any(
        issue.code == "bond_angle" for issue in tolerant.issues
    )
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_custom_delta_and_full_sidechain_geometry_checks(temp_dir):
    catalog = make_catalog(temp_dir)
    for key in ("custom:FULLA", "custom:DELTAK"):
        spec = catalog.get_residue_spec(key)
        atom_spec = spec.atoms[-1]

        clean_structure = build_peptide([key], catalog=catalog)
        clean_report = validate_structure(
            clean_structure, catalog=catalog
        )
        assert clean_report.ok
        assert clean_report.issues == []

        structure = build_peptide([key], catalog=catalog)
        residue = chain_residues(structure)[0]
        coordinate = PeptideBuilder.calculateCoordinates(
            residue[atom_spec.refs[0]],
            residue[atom_spec.refs[1]],
            residue[atom_spec.refs[2]],
            atom_spec.length + 0.3,
            atom_spec.angle + 20.0,
            atom_spec.dihedral,
        )
        residue[atom_spec.name].set_coord(
            np.asarray(coordinate, dtype=float)
        )

        report = validate_structure(structure, catalog=catalog)
        assert report.ok
        assert report.errors == []
        length_warnings = [
            issue
            for issue in report.warnings
            if issue.code == "bond_length"
        ]
        angle_warnings = [
            issue for issue in report.warnings if issue.code == "bond_angle"
        ]
        assert len(length_warnings) == 1
        assert len(angle_warnings) == 1
        length_warning = length_warnings[0]
        angle_warning = angle_warnings[0]
        assert length_warning.residue_id == residue.id[1]
        assert angle_warning.residue_id == residue.id[1]
        assert atom_spec.name in length_warning.message
        assert atom_spec.refs[2] in length_warning.message
        assert atom_spec.name in angle_warning.message
        assert atom_spec.refs[1] in angle_warning.message
        assert atom_spec.refs[2] in angle_warning.message
        assert length_warning.value == pytest.approx(
            atom_spec.length + 0.3, abs=1e-6
        )
        assert length_warning.expected == pytest.approx(atom_spec.length)
        assert angle_warning.value == pytest.approx(
            atom_spec.angle + 20.0, abs=1e-4
        )
        assert angle_warning.expected == pytest.approx(atom_spec.angle)
        assert type(length_warning.value) is float
        assert type(angle_warning.value) is float
        assert json.dumps(report.to_dict(), allow_nan=False)

        marker_report = validate_structure(structure)
        assert marker_report.ok
        assert [issue.code for issue in marker_report.warnings] == [
            issue.code for issue in report.warnings
        ]

        sequence_report = validate_structure(
            structure, sequence=[key], catalog=catalog
        )
        assert sequence_report.ok
        assert [issue.code for issue in sequence_report.warnings] == [
            issue.code for issue in report.warnings
        ]


def test_standard_and_alias_residue_sidechains_are_not_newly_checked():
    # Standard side chains are now validated against the parent build trees
    # with the same bond/angle checks as spec residues. Clean standard and D
    # residues (standard PDB names) and aliases resolving to their equivalent
    # standard residue remain clean; a shifted standard side-chain atom is
    # reported instead of being silently ignored.
    structure = build_peptide("A")
    residue = chain_residues(structure)[0]
    coord = residue["CB"].coord.copy()
    coord[0] += 0.4
    residue["CB"].set_coord(coord)
    report = validate_structure(structure)
    assert report.ok
    assert report.errors == []
    assert {issue.code for issue in report.warnings} == {
        "bond_length",
        "bond_angle",
    }
    assert all(issue.residue_id == 1 for issue in report.warnings)

    clean_standard = build_peptide("A")
    assert validate_structure(clean_standard, sequence="A").issues == []
    clean_d = build_peptide("a")
    assert validate_structure(clean_d, sequence="a").issues == []

    alias = build_peptide(["A", "N:deamidation", "K"])
    report = validate_structure(
        alias, sequence=["A", "N:deamidation", "K"]
    )
    assert report.ok
    assert report.issues == []


def test_non_finite_sidechain_coordinates_skip_geometry_checks(temp_dir):
    structure = build_peptide(["S:phosphorylation"])
    residue = chain_residues(structure)[0]
    residue["P1"].set_coord(
        np.array([np.nan, 0.0, 0.0], dtype=np.float32)
    )

    report = validate_structure(structure)
    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("non_finite_coordinate", 1)]
    assert "P1" in report.errors[0].message
    assert report.warnings == []
    assert not any(
        issue.code in ("bond_length", "bond_angle")
        for issue in report.issues
    )
    assert json.dumps(report.to_dict(), allow_nan=False)
    with pytest.raises(
        PeptideValidationError, match="non_finite_coordinate"
    ):
        validate_structure(structure, strict=True)

    catalog = make_catalog(temp_dir)
    custom = build_peptide(["A", "custom:FULLA"], catalog=catalog)
    custom_residue = chain_residues(custom)[1]
    custom_residue["C1"].set_coord(
        np.array([np.inf, 0.0, 0.0], dtype=np.float32)
    )
    custom_report = validate_structure(custom, catalog=catalog)
    assert not custom_report.ok
    assert [
        (issue.code, issue.residue_id)
        for issue in custom_report.errors
    ] == [("non_finite_coordinate", 2)]
    assert custom_report.warnings == []


def test_missing_sidechain_atom_skips_dependent_geometry_without_warnings(
    temp_dir,
):
    structure = build_peptide(["S:phosphorylation"])
    residue = chain_residues(structure)[0]
    residue.detach_child("OG")

    report = validate_structure(structure)
    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("missing_atom", 1)]
    assert "OG" in report.errors[0].message
    assert report.warnings == []

    catalog = make_catalog(temp_dir)
    custom = build_peptide(["custom:FULLA"], catalog=catalog)
    custom_residue = chain_residues(custom)[0]
    custom_residue.detach_child("C1")
    report = validate_structure(custom, catalog=catalog)
    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("missing_atom", 1)]
    assert "C1" in report.errors[0].message
    assert report.warnings == []


def test_malformed_spec_sidechain_entries_are_skipped_gracefully():
    structure = build_peptide("A")
    residue = chain_residues(structure)[0]
    residue.resname = "BAD"
    residue._peptideconstructor_residue_spec = ResidueSpec(
        key="custom:BAD",
        pdb_name="BAD",
        parent="A",
        chirality="L",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), float("nan"), 109.5, 122.5),
            AtomSpec("XX", "C", ("CA", "CB", "MISSING"), "bad", 109.5, 0.0),
            AtomSpec("YY", "C", ("N", "CA"), 1.5, 109.5, 0.0),
            AtomSpec("C1", "C", ("N", "CA", "CA"), 1.5, 109.5, 0.0),
        ),
    )

    report = validate_structure(structure)
    assert not report.ok
    assert {issue.code for issue in report.errors} == {"missing_atom"}
    assert not any(
        issue.code in ("bond_length", "bond_angle")
        for issue in report.issues
    )
