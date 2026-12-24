"""Tests for standard side-chain, ring, multi-model and multi-chain validation.

All structures are built or inspected in memory; any temporary files are
created in an auto-cleaned temporary directory inside the tests directory.
"""

from __future__ import annotations

import copy
import json
import tempfile
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from PeptideConstructor import (
    PeptideBuilder,
    ResidueCatalog,
    append_residue,
    build_multi_chain,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.residue_library import get_parent_sidechain_atoms
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec
from PeptideConstructor.validation import (
    RING_PLANARITY_TOLERANCE,
    ValidationIssue,
    ValidationReport,
    check_interchain_clashes,
    validate_structure_chains,
    validate_structure_models,
)

TESTS_DIR = Path(__file__).resolve().parent
L_SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"
D_SEQUENCE = "acdefhiklmnpqrstvwy"

# Expected tree-omitted ring-closure lengths documented in validation.py.
RING_CLOSURE_CASES = [
    ("F", "CZ", "CE2", 1.39, 20.0, "CE2-CZ"),
    ("Y", "CZ", "CE2", 1.39, 20.0, "CE2-CZ"),
    ("H", "NE2", "CE1", 1.3528, 20.0, "CE1-NE2"),
    ("W", "CH2", "CZ3", 1.39, 20.0, "CH2-CZ3"),
    ("W", "NE1", "CE2", 1.3818, 20.0, "NE1-CE2"),
    ("P", "CD", "N", 1.4802, 45.0, "N-CD"),
]

AROMATIC_RINGS = {
    "F": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "Y": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "H": (("CG", "ND1", "CE1", "NE2", "CD2"),),
    "W": (
        ("CG", "CD1", "NE1", "CE2", "CD2"),
        ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),
    ),
}

PLANARITY_CASES = [
    ("F", "CZ", 0),
    ("Y", "CZ", 0),
    ("H", "NE2", 0),
    ("W", "CH2", 1),
]


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory(dir=str(TESTS_DIR)) as directory:
        yield Path(directory)


def _chain_residues(structure, model_id=0, chain_id="A"):
    return list(structure[model_id][chain_id])


def _residue_coords(residue):
    return {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }


def _distance_atoms(atom_a, atom_b):
    return float(
        np.linalg.norm(
            np.asarray(atom_a.get_coord(), dtype=float)
            - np.asarray(atom_b.get_coord(), dtype=float)
        )
    )


def _plane_deviation(coords, ring):
    points = np.asarray([coords[name] for name in ring], dtype=float)
    centered = points - points.mean(axis=0)
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    normal = vh[-1]
    return float(np.max(np.abs(centered @ normal))), normal


def _atom_spec(atom_specs, name):
    return next(
        atom_spec for atom_spec in atom_specs if atom_spec.name == name
    )


def _perturb_dihedral(residue, atom_spec, delta):
    coordinate = PeptideBuilder.calculateCoordinates(
        residue[atom_spec.refs[0]],
        residue[atom_spec.refs[1]],
        residue[atom_spec.refs[2]],
        atom_spec.length,
        atom_spec.angle,
        atom_spec.dihedral + delta,
    )
    residue[atom_spec.name].set_coord(np.asarray(coordinate, dtype=float))


def _set_library_path(monkeypatch, path):
    monkeypatch.setattr(residue_library, "DATA_PATH", path)
    monkeypatch.setattr(residue_library, "_CATALOG", None)
    monkeypatch.setattr(residue_library, "_SPECS", None)
    monkeypatch.setattr(residue_library, "_PDB_NAME_MAP", None)


# ---------------------------------------------------------------------------
# Public parent side-chain AtomSpec access helper
# ---------------------------------------------------------------------------


def test_get_parent_sidechain_atoms_standard_l_and_d():
    l_atoms = {}
    for key in L_SEQUENCE:
        atoms = get_parent_sidechain_atoms(key)
        assert isinstance(atoms, tuple)
        assert all(isinstance(atom, AtomSpec) for atom in atoms)
        if key == "G":
            assert atoms == ()
        else:
            assert atoms[0].name == "CB"
            assert all(
                atom.element.strip().upper() != "H" for atom in atoms
            )
        l_atoms[key] = atoms

    assert [atom.name for atom in l_atoms["F"]] == [
        "CB",
        "CG",
        "CD1",
        "CE1",
        "CD2",
        "CE2",
        "CZ",
    ]
    assert [atom.name for atom in l_atoms["P"]] == ["CB", "CG", "CD"]
    assert [atom.name for atom in l_atoms["W"]] == [
        "CB",
        "CG",
        "CD1",
        "CD2",
        "NE1",
        "CE2",
        "CE3",
        "CZ2",
        "CZ3",
        "CH2",
    ]

    for key in D_SEQUENCE:
        atoms = get_parent_sidechain_atoms(key)
        assert isinstance(atoms, tuple)
        if key == "g":
            assert atoms == ()
            continue
        reference = l_atoms[key.upper()]
        assert [atom.name for atom in atoms] == [
            atom.name for atom in reference
        ]
        for d_atom, l_atom in zip(atoms, reference):
            assert d_atom.length == pytest.approx(l_atom.length, abs=1e-6)
            assert d_atom.angle == pytest.approx(l_atom.angle, abs=1e-6)

    assert get_parent_sidechain_atoms("g") == ()


@pytest.mark.parametrize(
    "key",
    [
        "ACE",
        "NME",
        "S:phosphorylation",
        "custom:MYRES",
        "",
        "AA",
        "B",
        "z",
        "1",
    ],
)
def test_get_parent_sidechain_atoms_rejects_non_standard_keys(key):
    with pytest.raises(ValueError):
        get_parent_sidechain_atoms(key)


@pytest.mark.parametrize("key", [3, None, ["A"]])
def test_get_parent_sidechain_atoms_rejects_non_string_keys(key):
    with pytest.raises(ValueError, match="must be a string"):
        get_parent_sidechain_atoms(key)


def test_get_parent_sidechain_atoms_missing_data_and_recovery(monkeypatch):
    original_path = residue_library.DATA_PATH
    missing = TESTS_DIR / "missing_library_data_extensions.json"
    assert not missing.exists()
    _set_library_path(monkeypatch, missing)

    with pytest.raises(FileNotFoundError) as excinfo:
        get_parent_sidechain_atoms("A")
    assert str(missing) in str(excinfo.value)
    with pytest.raises(FileNotFoundError):
        get_parent_sidechain_atoms("G")
    with pytest.raises(FileNotFoundError):
        get_parent_sidechain_atoms("g")

    # Missing-file failures are not cached by the helper.
    monkeypatch.setattr(residue_library, "DATA_PATH", original_path)
    assert [atom.name for atom in get_parent_sidechain_atoms("A")] == ["CB"]


def test_get_parent_sidechain_atoms_malformed_parent_entry(
    monkeypatch, temp_dir
):
    bad_data = temp_dir / "bad_parent_library.json"
    bad_data.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "parents": {
                    "A": {
                        "sidechain_atoms": [
                            {
                                "name": "CB",
                                "element": "C",
                                "refs": ["N", "C"],
                                "length": 1.52,
                                "angle": 109.5,
                                "dihedral": 0.0,
                            }
                        ]
                    }
                },
                "methods": {},
                "products": {},
            }
        ),
        encoding="utf-8",
    )
    _set_library_path(monkeypatch, bad_data)
    with pytest.raises(ValueError, match="invalid"):
        get_parent_sidechain_atoms("A")


# ---------------------------------------------------------------------------
# Standard side-chain length / angle checks
# ---------------------------------------------------------------------------


def test_clean_standard_sidechains_rings_rotamers_and_aliases():
    l_report = validate_structure(
        build_peptide(L_SEQUENCE), sequence=L_SEQUENCE
    )
    assert l_report.ok
    assert l_report.issues == []

    d_report = validate_structure(
        build_peptide(D_SEQUENCE), sequence=D_SEQUENCE
    )
    assert d_report.ok
    assert d_report.issues == []

    capped = build_peptide("FYHWP", cap=1)
    assert validate_structure(capped, sequence="FYHWP").issues == []

    rotamer_cases = [
        ("F", [70.0, -170.0]),
        ("Y", [70.0, -170.0]),
        ("H", [70.0, -170.0]),
        # [70, -170] folds the indole ring onto the terminal OXT
        # (CE3-OXT ~1.21 A), a genuine intra-residue clash; [70, 60] is
        # clash-free and keeps the same declared rotamer count.
        ("W", [70.0, 60.0]),
        # Leu exposes both CB-CG methyl dihedrals; they must describe one
        # rigid rotation from the geometry defaults (179.9853, -59.9229):
        # shifting CD1 to -170 rotates CD2 to -49.9082 as well.
        ("L", [70.0, -170.0, -49.9082]),
        ("K", [70.0, -170.0, 60.0, -60.0]),
    ]
    for letter, angles in rotamer_cases:
        structure = build_peptide([letter], rotamers={0: angles})
        report = validate_structure(structure, sequence=[letter])
        assert report.ok
        assert report.issues == []

    alias = build_peptide(["A", "N:deamidation", "K"])
    report = validate_structure(
        alias, sequence=["A", "N:deamidation", "K"]
    )
    assert report.ok
    assert report.issues == []


@pytest.mark.parametrize("key", ["A", "a"])
def test_standard_sidechain_bond_length_warning_and_tolerance(key):
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    cb_spec = get_parent_sidechain_atoms("A")[0]
    ca = np.asarray(residue["CA"].coord, dtype=float)
    cb = np.asarray(residue["CB"].coord, dtype=float)
    direction = (cb - ca) / np.linalg.norm(cb - ca)
    residue["CB"].set_coord(ca + direction * (cb_spec.length + 0.2))

    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    assert len(report.warnings) == 1
    warning = report.warnings[0]
    assert warning.code == "bond_length"
    assert warning.residue_id == 1
    assert warning.message == (
        "Bond CB-CA deviates from the reference length"
    )
    assert warning.value == pytest.approx(cb_spec.length + 0.2, abs=1e-6)
    assert warning.expected == pytest.approx(cb_spec.length)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)

    assert validate_structure(structure, bond_tolerance=0.3).warnings == []


@pytest.mark.parametrize("key", ["A", "a"])
def test_standard_sidechain_bond_angle_warning_and_tolerance(key):
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    cb_spec = get_parent_sidechain_atoms(key)[0]
    coordinate = PeptideBuilder.calculateCoordinates(
        residue["N"],
        residue["C"],
        residue["CA"],
        cb_spec.length,
        cb_spec.angle + 15.0,
        cb_spec.dihedral,
    )
    residue["CB"].set_coord(np.asarray(coordinate, dtype=float))

    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    # Changing the declared C-CA-CB angle also changes the sibling
    # N-CA-CB angle at CA; both are genuine bond-angle deviations.
    assert [warning.code for warning in report.warnings] == [
        "bond_angle",
        "bond_angle",
    ]
    warning = report.warnings[0]
    assert warning.residue_id == 1
    assert warning.message == (
        "Angle C-CA-CB deviates from the reference value"
    )
    assert warning.value == pytest.approx(cb_spec.angle + 15.0, abs=1e-4)
    assert warning.expected == pytest.approx(cb_spec.angle)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    sibling = report.warnings[1]
    assert sibling.residue_id == 1
    assert sibling.message == (
        "Angle N-CA-CB deviates from the reference value"
    )
    assert sibling.value == pytest.approx(102.222, abs=1e-2)
    assert sibling.expected == pytest.approx(110.796, abs=1e-2)
    assert json.dumps(report.to_dict(), allow_nan=False)

    assert (
        validate_structure(structure, angle_tolerance=30.0).warnings == []
    )


@pytest.mark.parametrize(
    "key",
    [key for key in L_SEQUENCE if key != "G"]
    + [key for key in D_SEQUENCE if key != "g"],
)
def test_all_standard_residue_tree_sidechains_are_validated(key):
    parent_atoms = get_parent_sidechain_atoms(key)
    last_atom = parent_atoms[-1]
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    anchor = np.asarray(residue[last_atom.refs[2]].coord, dtype=float)
    atom_coord = np.asarray(residue[last_atom.name].coord, dtype=float)
    direction = atom_coord - anchor
    direction = direction / np.linalg.norm(direction)
    residue[last_atom.name].set_coord(
        anchor + direction * (last_atom.length + 0.2)
    )

    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    expected_message = (
        "Bond {}-{} deviates from the reference length".format(
            last_atom.name, last_atom.refs[2]
        )
    )
    tree_warnings = [
        warning
        for warning in report.warnings
        if warning.code == "bond_length"
        and warning.message == expected_message
    ]
    assert len(tree_warnings) == 1
    warning = tree_warnings[0]
    assert warning.residue_id == 1
    assert warning.value == pytest.approx(last_atom.length + 0.2, abs=1e-6)
    assert warning.expected == pytest.approx(last_atom.length)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    ring_closure_last = last_atom.name in {
        atom
        for ring_key, atom, _partner, _expected, _delta, _label in (
            RING_CLOSURE_CASES
        )
        if ring_key == key.upper()
    }
    sibling_warnings = [
        warning
        for warning in report.warnings
        if warning.code == "bond_angle"
    ]
    if ring_closure_last:
        # Extending a ring-closure atom along its tree bond also changes
        # sibling ring angles at that atom and its closure partner.
        assert sibling_warnings
        assert all(
            warning.residue_id == 1
            and warning.value is not None
            and warning.expected is not None
            for warning in sibling_warnings
        )
    else:
        assert sibling_warnings == []
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_standard_missing_and_nonfinite_sidechain_atoms_skip_cleanly():
    for key, atom_name in (
        ("A", "CB"),
        ("F", "CB"),
        ("F", "CZ"),
        ("P", "CD"),
    ):
        structure = build_peptide([key])
        residue = _chain_residues(structure)[0]
        residue.detach_child(atom_name)
        report = validate_structure(structure)
        assert not report.ok
        assert [
            (issue.code, issue.residue_id) for issue in report.errors
        ] == [("missing_atom", 1)]
        assert atom_name in report.errors[0].message
        assert report.warnings == []

    # Glycine has no side-chain atoms; terminal OXT and backbone checks are
    # unaffected by the parent side-chain missing-atom check.
    assert validate_structure(build_peptide("G"), sequence="G").issues == []

    structure = build_peptide("F")
    residue = _chain_residues(structure)[0]
    residue["CZ"].set_coord(
        np.asarray([np.nan, 0.0, 0.0], dtype=np.float32)
    )
    report = validate_structure(structure)
    assert not report.ok
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("non_finite_coordinate", 1)]
    assert "CZ" in report.errors[0].message
    assert report.warnings == []
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_standard_validation_without_library_data_skips_sidechains(
    monkeypatch, temp_dir
):
    cz_spec = _atom_spec(get_parent_sidechain_atoms("F"), "CZ")
    clean = build_peptide(L_SEQUENCE)
    shifted = build_peptide("A")
    residue = _chain_residues(shifted)[0]
    coordinate = residue["CB"].coord.copy()
    coordinate[0] += 0.4
    residue["CB"].set_coord(coordinate)
    ring = build_peptide("F")
    _perturb_dihedral(_chain_residues(ring)[0], cz_spec, 20.0)

    missing = temp_dir / "missing_library.json"
    _set_library_path(monkeypatch, missing)
    report = validate_structure(clean, sequence=L_SEQUENCE)
    assert report.ok
    assert report.issues == []

    skipped = validate_structure(shifted)
    assert skipped.ok
    assert skipped.issues == []

    # Without built-in parent AtomSpecs, missing standard side-chain atoms
    # are not reported as false errors; the missing-data policy skips the
    # side-chain checks gracefully.
    missing_sidechain = build_peptide("A")
    _chain_residues(missing_sidechain)[0].detach_child("CB")
    missing_sidechain_report = validate_structure(missing_sidechain)
    assert missing_sidechain_report.ok
    assert missing_sidechain_report.issues == []

    # Ring checks use documented constants, not catalog data, and still run.
    still_checked = validate_structure(ring)
    assert still_checked.ok
    assert any(
        issue.code == "ring_nonplanar" for issue in still_checked.warnings
    )
    assert any(
        issue.message.startswith("Ring-closure bond")
        for issue in still_checked.warnings
    )

    corrupt = temp_dir / "corrupt_library.json"
    corrupt.write_text("{not valid json", encoding="utf-8")
    _set_library_path(monkeypatch, corrupt)
    report = validate_structure(build_peptide("F"), sequence="F")
    assert report.ok
    assert report.issues == []
    corrupt_sidechain = validate_structure(missing_sidechain)
    assert corrupt_sidechain.ok
    assert corrupt_sidechain.issues == []


# ---------------------------------------------------------------------------
# Ring-closure and aromatic ring planarity checks
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "key,atom,partner,expected,delta,label",
    RING_CLOSURE_CASES
    + [
        (key.lower(), atom, partner, expected, delta, label)
        for key, atom, partner, expected, delta, label in RING_CLOSURE_CASES
    ],
)
def test_standard_ring_closure_bond_warnings(
    key, atom, partner, expected, delta, label
):
    atom_spec = _atom_spec(get_parent_sidechain_atoms(key), atom)
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    _perturb_dihedral(residue, atom_spec, delta)

    report = validate_structure(structure)
    assert report.ok
    assert report.errors == []
    closure_warnings = [
        issue
        for issue in report.warnings
        if issue.code == "bond_length"
        and issue.message.startswith("Ring-closure bond")
    ]
    assert len(closure_warnings) == 1
    warning = closure_warnings[0]
    assert warning.residue_id == 1
    assert warning.message == (
        "Ring-closure bond {} deviates from the reference "
        "length".format(label)
    )
    measured = _distance_atoms(residue[atom], residue[partner])
    assert warning.value == pytest.approx(measured, abs=1e-6)
    assert warning.expected == pytest.approx(expected)
    assert abs(warning.value - expected) > 0.05
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)

    tolerated = validate_structure(structure, bond_tolerance=1.0)
    assert not any(
        issue.message.startswith("Ring-closure bond")
        for issue in tolerated.warnings
    )


@pytest.mark.parametrize(
    "key,atom,ring_index",
    PLANARITY_CASES
    + [
        (key.lower(), atom, ring_index)
        for key, atom, ring_index in PLANARITY_CASES
    ],
)
def test_standard_aromatic_ring_planarity_warning_and_tolerance(
    key, atom, ring_index
):
    ring = AROMATIC_RINGS[key.upper()][ring_index]
    baseline = build_peptide([key])
    baseline_residue = _chain_residues(baseline)[0]
    baseline_coords = _residue_coords(baseline_residue)
    clean_deviation, normal = _plane_deviation(baseline_coords, ring)
    assert clean_deviation < 1e-4
    assert validate_structure(baseline).issues == []

    small = build_peptide([key])
    small_residue = _chain_residues(small)[0]
    small_residue[atom].set_coord(
        baseline_coords[atom] + normal * 0.05
    )
    assert not any(
        issue.code == "ring_nonplanar"
        for issue in validate_structure(small).issues
    )

    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    residue[atom].set_coord(baseline_coords[atom] + normal * 0.4)
    expected_deviation, _ = _plane_deviation(_residue_coords(residue), ring)
    assert expected_deviation > RING_PLANARITY_TOLERANCE

    report = validate_structure(structure)
    assert report.ok
    assert report.errors == []
    planarity = [
        issue for issue in report.warnings if issue.code == "ring_nonplanar"
    ]
    assert len(planarity) == 1
    warning = planarity[0]
    assert warning.residue_id == 1
    assert "Aromatic ring" in warning.message
    assert "-".join(ring) in warning.message
    assert "not planar" in warning.message
    assert warning.value == pytest.approx(expected_deviation, abs=1e-6)
    assert warning.expected == 0.0
    assert warning.value > RING_PLANARITY_TOLERANCE
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_proline_ring_is_checked_for_closure_but_not_planarity():
    ring = ("N", "CA", "CB", "CG", "CD")
    structure = build_peptide("P")
    residue = _chain_residues(structure)[0]
    coords = _residue_coords(residue)
    deviation, normal = _plane_deviation(coords, ring)
    assert deviation > 0.05
    residue["CD"].set_coord(coords["CD"] + normal * 0.4)
    report = validate_structure(structure)
    assert report.ok
    assert not any(
        issue.code == "ring_nonplanar" for issue in report.issues
    )


@pytest.mark.parametrize(
    "key,atom,partner,expected,delta,label",
    [
        ("F:hydroxylation", "CZ", "CE2", 1.39, 20.0, "CE2-CZ"),
        ("Y:phosphorylation", "CZ", "CE2", 1.39, 20.0, "CE2-CZ"),
        ("H:acetylation", "NE2", "CE1", 1.3528, 20.0, "CE1-NE2"),
        ("W:methylation", "CH2", "CZ3", 1.39, 20.0, "CH2-CZ3"),
        ("P:hydroxylation", "CD", "N", 1.4802, 45.0, "N-CD"),
        ("y:phosphorylation", "CZ", "CE2", 1.39, 20.0, "CE2-CZ"),
    ],
)
def test_spec_residue_parent_ring_closure_warnings(
    key, atom, partner, expected, delta, label
):
    spec = residue_library.get_residue_spec(key)
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    assert validate_structure(structure, sequence=[key]).issues == []

    atom_spec = _atom_spec(spec.atoms, atom)
    _perturb_dihedral(residue, atom_spec, delta)
    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    closure_warnings = [
        issue
        for issue in report.warnings
        if issue.code == "bond_length"
        and issue.message.startswith("Ring-closure bond")
    ]
    assert len(closure_warnings) == 1
    warning = closure_warnings[0]
    assert warning.residue_id == 1
    assert warning.message == (
        "Ring-closure bond {} deviates from the reference "
        "length".format(label)
    )
    assert warning.value == pytest.approx(
        _distance_atoms(residue[atom], residue[partner]), abs=1e-6
    )
    assert warning.expected == pytest.approx(expected)
    assert type(warning.value) is float
    assert type(warning.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_spec_residue_parent_ring_planarity_warning():
    key = "Y:phosphorylation"
    ring = AROMATIC_RINGS["Y"][0]
    structure = build_peptide([key])
    residue = _chain_residues(structure)[0]
    assert validate_structure(structure, sequence=[key]).issues == []
    coords = _residue_coords(residue)
    clean_deviation, normal = _plane_deviation(coords, ring)
    assert clean_deviation < 1e-4

    residue["CZ"].set_coord(coords["CZ"] + normal * 0.4)
    expected_deviation, _ = _plane_deviation(_residue_coords(residue), ring)
    report = validate_structure(structure, sequence=[key])
    assert report.ok
    assert report.errors == []
    planarity = [
        issue for issue in report.warnings if issue.code == "ring_nonplanar"
    ]
    assert len(planarity) == 1
    assert planarity[0].residue_id == 1
    assert planarity[0].value == pytest.approx(expected_deviation, abs=1e-6)
    assert planarity[0].expected == 0.0
    assert json.dumps(report.to_dict(), allow_nan=False)


def test_spec_missing_and_nonfinite_ring_atoms_skip_cleanly():
    structure = build_peptide(["Y:phosphorylation"])
    residue = _chain_residues(structure)[0]
    residue["CZ"].set_coord(
        np.asarray([np.inf, 0.0, 0.0], dtype=np.float32)
    )
    report = validate_structure(structure)
    assert not report.ok
    assert [issue.code for issue in report.errors] == [
        "non_finite_coordinate"
    ]
    assert "CZ" in report.errors[0].message
    assert report.warnings == []

    structure = build_peptide(["Y:phosphorylation"])
    residue = _chain_residues(structure)[0]
    residue.detach_child("CZ")
    report = validate_structure(structure)
    assert [
        (issue.code, issue.residue_id) for issue in report.errors
    ] == [("missing_atom", 1)]
    assert "CZ" in report.errors[0].message
    assert report.warnings == []


def test_custom_full_tree_parent_ring_checks_and_partial_spec_skip():
    parent_atoms = get_parent_sidechain_atoms("Y")
    extra = AtomSpec("F1", "F", ("CG", "CD1", "CE1"), 1.35, 120.0, -180.0)
    spec = ResidueSpec(
        key="custom:RINGY",
        pdb_name="RGY",
        parent="Y",
        chirality="L",
        method="custom",
        site="CE1",
        atoms=parent_atoms + (extra,),
    )
    catalog = ResidueCatalog(custom_specs={"RINGY": spec})
    sequence = ["custom:RINGY"]
    built = build_peptide(sequence, catalog=catalog)
    report = validate_structure(built, sequence=sequence, catalog=catalog)
    assert report.ok
    assert report.issues == []

    appended = build_peptide("A")
    append_residue(appended, "custom:RINGY", catalog=catalog)
    appended_report = validate_structure(
        appended, sequence=["A", "custom:RINGY"], catalog=catalog
    )
    assert appended_report.ok
    assert appended_report.issues == []

    perturbed = build_peptide(sequence, catalog=catalog)
    residue = _chain_residues(perturbed)[0]
    _perturb_dihedral(residue, _atom_spec(spec.atoms, "CZ"), 20.0)
    report = validate_structure(
        perturbed, sequence=sequence, catalog=catalog
    )
    closure_warnings = [
        issue
        for issue in report.warnings
        if issue.message.startswith("Ring-closure bond")
    ]
    assert len(closure_warnings) == 1
    assert closure_warnings[0].expected == pytest.approx(1.39)

    partial = ResidueSpec(
        key="custom:MINIF",
        pdb_name="MNF",
        parent="F",
        chirality="L",
        method="custom",
        site="CB",
        atoms=(
            AtomSpec("CB", "C", ("N", "C", "CA"), 1.52, 109.5, 122.6054),
        ),
    )
    partial_catalog = ResidueCatalog(custom_specs={"MINIF": partial})
    partial_structure = build_peptide(
        ["custom:MINIF"], catalog=partial_catalog
    )
    partial_report = validate_structure(
        partial_structure,
        sequence=["custom:MINIF"],
        catalog=partial_catalog,
    )
    assert partial_report.ok
    assert partial_report.issues == []


def test_clean_library_ccd_append_and_pdb_roundtrip(temp_dir):
    for key in (
        "F:hydroxylation",
        "Y:phosphorylation",
        "H:acetylation",
        "W:methylation",
        "P:hydroxylation",
    ):
        structure = build_peptide([key])
        report = validate_structure(structure, sequence=[key])
        assert report.ok, report.summary()
        assert report.issues == [], report.summary()

    appended = build_peptide("A")
    append_residue(appended, "Y:phosphorylation")
    appended_report = validate_structure(
        appended, sequence=["A", "Y:phosphorylation"]
    )
    assert appended_report.ok, appended_report.summary()
    assert appended_report.issues == []

    provider = CCDProvider(cache_dir=TESTS_DIR / "ccd_fixtures", offline=True)
    ccd_catalog = ResidueCatalog(ccd_provider=provider)
    ccd_sequence = ["A", "ccd:SEP", "K"]
    ccd_built = build_peptide(ccd_sequence, catalog=ccd_catalog)
    ccd_report = validate_structure(
        ccd_built, sequence=ccd_sequence, catalog=ccd_catalog
    )
    assert ccd_report.ok, ccd_report.summary()
    assert ccd_report.issues == []

    parser = PDBParser(QUIET=True)
    cases = [
        (build_peptide("FYHWPACDE"), "FYHWPACDE", "rings_roundtrip.pdb"),
        (build_peptide("acdef"), "acdef", "d_roundtrip.pdb"),
        (
            build_peptide(["A", "Y:phosphorylation", "K"]),
            ["A", "Y:phosphorylation", "K"],
            "library_ring_roundtrip.pdb",
        ),
    ]
    for structure, sequence, name in cases:
        path = temp_dir / name
        writer = PDBIO()
        writer.set_structure(structure)
        writer.save(str(path))
        loaded = parser.get_structure(name, str(path))
        report = validate_structure(loaded, sequence=sequence)
        assert report.ok, report.summary()
        assert report.issues == [], report.summary()


# ---------------------------------------------------------------------------
# Multi-model and inter-chain validation helpers
# ---------------------------------------------------------------------------


def _three_model_structure():
    structure = build_peptide("A")
    for model_id in (1, 2):
        model = copy.deepcopy(structure[0])
        model.id = model_id
        structure.add(model)
    return structure


def test_validate_structure_models_reports_ordered_models():
    structure = _three_model_structure()
    residue = _chain_residues(structure, model_id=1)[0]
    ca = np.asarray(residue["CA"].coord, dtype=float)
    cb = np.asarray(residue["CB"].coord, dtype=float)
    direction = (cb - ca) / np.linalg.norm(cb - ca)
    residue["CB"].set_coord(ca + direction * 1.72)

    reports = validate_structure_models(structure, sequence="A")
    assert list(reports.keys()) == [0, 1, 2]
    assert all(
        isinstance(report, ValidationReport) for report in reports.values()
    )
    assert reports[0].issues == []
    assert reports[2].issues == []
    assert reports[0].to_dict() == validate_structure(
        structure, sequence="A", model_id=0
    ).to_dict()
    assert reports[1].to_dict() == validate_structure(
        structure, sequence="A", model_id=1
    ).to_dict()
    warnings = reports[1].warnings
    assert [warning.code for warning in warnings] == ["bond_length"]
    assert warnings[0].residue_id == 1
    assert warnings[0].value == pytest.approx(1.72, abs=1e-6)
    assert warnings[0].expected == pytest.approx(1.52)
    assert json.dumps(
        {model_id: report.to_dict() for model_id, report in reports.items()},
        allow_nan=False,
    )

    subset = validate_structure_models(
        structure, sequence=["A"], model_ids=[2, 0]
    )
    assert list(subset.keys()) == [2, 0]
    assert subset[0].issues == []
    assert subset[2].issues == []

    duplicate = validate_structure_models(structure, model_ids=[1, 1])
    assert list(duplicate.keys()) == [1]
    assert [warning.code for warning in duplicate[1].warnings] == [
        "bond_length"
    ]
    assert validate_structure_models(structure, model_ids=[]) == {}
    assert (
        validate_structure_models(structure, model_ids=[0])[0].issues == []
    )


@pytest.mark.parametrize(
    "model_ids", [[9], ["0"], [None], [1.5], [True]]
)
def test_validate_structure_models_rejects_missing_or_invalid_ids(model_ids):
    structure = _three_model_structure()
    with pytest.raises(ValueError, match="model|Model"):
        validate_structure_models(structure, model_ids=model_ids)


def test_validate_structure_models_argument_errors():
    structure = _three_model_structure()
    for bad in ("0", 5, {"a": 0}):
        with pytest.raises(ValueError):
            validate_structure_models(structure, model_ids=bad)
    with pytest.raises(ValueError, match="sequence must be a string"):
        validate_structure_models(structure, sequence=123)
    with pytest.raises(ValueError, match="Chain 'B'"):
        validate_structure_models(structure, sequence="A", chain_id="B")
    with pytest.raises(ValueError) as excinfo:
        validate_structure_models(structure, model_ids=[9])
    message = str(excinfo.value)
    assert "Model 9" in message
    assert "available models" in message
    assert "[0, 1, 2]" in message


def test_validate_structure_chains_per_chain_sequences_and_ordering():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "AK"},
            {
                "chain_id": "C",
                "sequence": ["A", "S:phosphorylation", "K"],
            },
        ]
    )
    sequences = {
        "A": "AG",
        "B": "AK",
        "C": ["A", "S:phosphorylation", "K"],
    }
    reports = validate_structure_chains(structure, sequences)
    assert list(reports.keys()) == ["A", "B", "C"]
    assert all(
        isinstance(report, ValidationReport) for report in reports.values()
    )
    for chain_id, report in reports.items():
        assert report.ok
        assert report.issues == []
        assert report.to_dict() == validate_structure(
            structure,
            sequence=sequences[chain_id],
            chain_id=chain_id,
        ).to_dict()
    assert json.dumps(
        {chain_id: report.to_dict() for chain_id, report in reports.items()},
        allow_nan=False,
    )

    subset = validate_structure_chains(
        structure, {"A": "AG"}, chain_ids=["B", "A"]
    )
    assert list(subset.keys()) == ["B", "A"]
    assert subset["A"].issues == []
    assert subset["B"].issues == []

    duplicate = validate_structure_chains(
        structure, chain_ids=["B", "B", "A"]
    )
    assert list(duplicate.keys()) == ["B", "A"]
    assert validate_structure_chains(structure, chain_ids=[]) == {}

    mismatch = validate_structure_chains(
        structure, {"A": "AG", "B": "AA"}
    )
    assert mismatch["A"].ok
    assert mismatch["A"].issues == []
    assert not mismatch["B"].ok
    assert [issue.code for issue in mismatch["B"].errors] == [
        "sequence_mismatch"
    ]


def test_validate_structure_chains_argument_and_chain_errors():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "AK"},
        ]
    )
    with pytest.raises(ValueError, match="Model 5"):
        validate_structure_chains(structure, model_id=5)
    with pytest.raises(ValueError, match="Chain 'Z'"):
        validate_structure_chains(structure, chain_ids=["A", "Z"])
    with pytest.raises(ValueError, match="chain_ids must be a sequence"):
        validate_structure_chains(structure, chain_ids="AB")
    with pytest.raises(ValueError, match="Invalid chain id"):
        validate_structure_chains(structure, chain_ids=[1])
    with pytest.raises(ValueError, match="sequences must be a mapping"):
        validate_structure_chains(structure, sequences=["AG"])
    with pytest.raises(ValueError, match="Chain 'Z' in sequences"):
        validate_structure_chains(structure, sequences={"Z": "AG"})
    with pytest.raises(ValueError, match="sequence must be a string"):
        validate_structure_chains(structure, sequences={"A": 123})


def test_check_interchain_clashes_overlapping_and_separated_chains():
    structure = build_multi_chain(
        [
            {"chain_id": "A", "sequence": "AG"},
            {"chain_id": "B", "sequence": "AG"},
        ],
        spacing=7.5,
    )
    report = check_interchain_clashes(structure)
    assert report.ok
    assert report.issues == []

    for residue_b, residue_a in zip(
        structure[0]["B"], structure[0]["A"]
    ):
        for atom_b, atom_a in zip(residue_b, residue_a):
            atom_b.set_coord(
                np.asarray(atom_a.coord, dtype=float).copy()
            )

    report = check_interchain_clashes(structure)
    assert report.ok
    assert report.errors == []
    clashes = report.warnings
    assert clashes
    assert all(
        issue.code == "clash" and issue.severity == "warning"
        for issue in clashes
    )
    first = clashes[0]
    assert first.residue_id == 1
    assert "chain A" in first.message
    assert "chain B" in first.message
    assert "residue 1" in first.message
    assert " at 0.000 A" in first.message
    assert first.value == pytest.approx(0.0, abs=1e-6)
    assert first.expected == pytest.approx(1.8)
    assert type(first.value) is float
    assert type(first.expected) is float
    assert json.dumps(report.to_dict(), allow_nan=False)

    assert check_interchain_clashes(
        structure, chain_ids=["A"]
    ).issues == []
    subset = check_interchain_clashes(structure, chain_ids=["B", "A"])
    assert subset.issues
    assert subset.issues[0].message.index(
        "chain B"
    ) < subset.issues[0].message.index("chain A")

    base = ValidationReport()
    returned = check_interchain_clashes(
        structure, chain_ids=["A", "B"], report=base
    )
    assert returned is base
    assert base.issues == report.issues


def _two_chain_clash_structure():
    structure = Structure("clash_test")
    model = Model(0)
    structure.add(model)
    chain_a = Chain("A")
    residue_a = Residue((" ", 1, " "), "ALA", "    ")
    residue_a.add(
        Atom("CA", np.array([0.0, 0.0, 0.0]), 0.0, 1.0, " ", " CA", 1, "C")
    )
    residue_a.add(
        Atom("HA", np.array([0.0, 0.0, 0.0]), 0.0, 1.0, " ", " HA", 2, "H")
    )
    chain_a.add(residue_a)
    model.add(chain_a)

    chain_b = Chain("B")
    residue_b = Residue((" ", 2, " "), "ALA", "    ")
    residue_b.add(
        Atom("CA", np.array([1.5, 0.0, 0.0]), 0.0, 1.0, " ", " CA", 3, "C")
    )
    residue_b.add(
        Atom("CB", np.array([0.5, 0.0, 0.0]), 0.0, 1.0, " ", " CB", 4, "C")
    )
    residue_b.add(
        Atom("H1", np.array([0.0, 0.0, 0.0]), 0.0, 1.0, " ", " H1", 5, "H")
    )
    chain_b.add(residue_b)
    model.add(chain_b)
    return structure


def test_check_interchain_clashes_filters_hydrogen_nonfinite_and_cutoff():
    structure = _two_chain_clash_structure()
    report = check_interchain_clashes(structure)
    assert len(report.issues) == 2
    for issue in report.issues:
        assert issue.code == "clash"
        assert issue.residue_id == 1
        assert "chain A" in issue.message
        assert "chain B" in issue.message
        assert "residue 2" in issue.message
        assert "atom HA" not in issue.message
        assert "atom H1" not in issue.message
        assert type(issue.value) is float
        assert type(issue.expected) is float
    assert sorted(round(issue.value, 6) for issue in report.issues) == [
        0.5,
        1.5,
    ]
    assert [
        round(issue.value, 6)
        for issue in check_interchain_clashes(
            structure, clash_cutoff=1.0
        ).issues
    ] == [0.5]
    assert (
        check_interchain_clashes(structure, clash_cutoff=0.4).issues == []
    )
    assert json.dumps(report.to_dict(), allow_nan=False)

    residue_b = next(iter(structure[0]["B"]))
    residue_b["CB"].set_coord(
        np.asarray([np.nan, 0.0, 0.0], dtype=np.float32)
    )
    nonfinite = check_interchain_clashes(structure)
    assert [round(issue.value, 6) for issue in nonfinite.issues] == [1.5]
    assert nonfinite.errors == []

    residue_b["CA"].set_coord(
        np.asarray([np.inf, 0.0, 0.0], dtype=np.float32)
    )
    assert check_interchain_clashes(structure).issues == []

    hydrogen_only = _two_chain_clash_structure()
    residue_b = next(iter(hydrogen_only[0]["B"]))
    residue_b["CA"].set_coord(np.asarray([20.0, 0.0, 0.0], dtype=float))
    residue_b["CB"].set_coord(np.asarray([20.0, 0.0, 0.0], dtype=float))
    residue_b["H1"].set_coord(np.asarray([0.0, 0.0, 0.0], dtype=float))
    assert check_interchain_clashes(hydrogen_only).issues == []


def test_check_interchain_clashes_errors_and_report_contract():
    structure = _two_chain_clash_structure()
    with pytest.raises(ValueError, match="Model 5"):
        check_interchain_clashes(structure, model_id=5)
    with pytest.raises(ValueError, match="Chain 'C'"):
        check_interchain_clashes(structure, chain_ids=["A", "C"])
    with pytest.raises(ValueError, match="chain_ids must be a sequence"):
        check_interchain_clashes(structure, chain_ids="AB")
    with pytest.raises(ValueError, match="Invalid chain id"):
        check_interchain_clashes(structure, chain_ids=[1])
    with pytest.raises(TypeError, match="ValidationReport"):
        check_interchain_clashes(structure, report="bad")

    existing = ValidationReport(
        [
            ValidationIssue(
                "warning", "other", None, "pre-existing issue"
            )
        ]
    )
    returned = check_interchain_clashes(structure, report=existing)
    assert returned is existing
    assert existing.issues[0].message == "pre-existing issue"
    assert any(issue.code == "clash" for issue in existing.issues)

    duplicates = check_interchain_clashes(
        structure, chain_ids=["A", "A", "B"]
    )
    assert len(duplicates.issues) == len(
        check_interchain_clashes(structure, chain_ids=["A", "B"]).issues
    )
