"""Round-2 scientific regression tests for rigid rotamer application.

These tests verify the corrected parent-mapped and explicit rotamer paths:

* all 390 library products (372 rotamer-capable products and the 18
  zero-rotamer Ala/Pro halogenation/hydroxylation products) across all
  library methods;
* all 34 L/D standard rotamer-bearing residues and the shared-axis
  consistency guard in ``Geometry.inputRotamers``;
* ``R/r:citrullination`` (parent ``NH1`` replaced by ``O1``) and urea
  planarity;
* ring-bond rejection for Pro, aromatic and benzyl rings with acyclic
  acceptance;
* the CA chirality check comparing pre-rotation and final coordinates;
* D/L mirror consistency of all 183 mapped product pairs;
* alternate stereoisomer + rotamer combinations;
* named sibling-angle/distance regressions for K/D/N/E/I/M/R/T/L products.
"""

import itertools
import json
import math
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pytest

from PeptideConstructor import (
    Geometry,
    PeptideBuilder,
    ResidueCatalog,
    build_peptide,
    residue_library,
    stereochemistry,
    validate_structure,
)
from PeptideConstructor import validation
from PeptideConstructor.residue_spec import (
    ResidueSpec,
    SpecGeo,
    atom_spec_from_dict,
    normalize_rotamer_dihedrals,
    residue_spec_from_dict,
)
from PeptideConstructor.rotamers import (
    apply_rotamers,
    expected_rotamer_count,
)

TESTS_DIR = Path(__file__).resolve().parent

# Angle-list attribute order documented by each standard geometry's
# inputRotamers method. The derivation of default values below therefore uses
# only public Geometry attributes and does not depend on private rotamers
# helpers.
PARENT_ROTAMER_ANGLE_ATTRS = {
    "S": ("N_CA_CB_OG_diangle",),
    "C": ("N_CA_CB_SG_diangle",),
    "V": ("N_CA_CB_CG1_diangle", "N_CA_CB_CG2_diangle"),
    "T": ("N_CA_CB_OG1_diangle", "N_CA_CB_CG2_diangle"),
    "I": (
        "N_CA_CB_CG1_diangle",
        "N_CA_CB_CG2_diangle",
        "CA_CB_CG1_CD1_diangle",
    ),
    "L": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD1_diangle",
        "CA_CB_CG_CD2_diangle",
    ),
    "R": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_NE_diangle",
        "CG_CD_NE_CZ_diangle",
        "CD_NE_CZ_NH1_diangle",
        "CD_NE_CZ_NH2_diangle",
    ),
    "K": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_CE_diangle",
        "CG_CD_CE_NZ_diangle",
    ),
    "Q": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ),
    "E": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ),
    "N": ("N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"),
    "D": ("N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"),
    "H": ("N_CA_CB_CG_diangle", "CA_CB_CG_ND1_diangle"),
    "F": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
    "Y": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
    "W": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
    "M": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_SD_diangle",
        "CB_CG_SD_CE_diangle",
    ),
}

# Deterministic deltas per independent rotation bond. The first two depend on
# the order in which bonds appear in the parent angle list.
GROUP_DELTAS = (25.0, -25.0, 30.0, -30.0, 20.0, -20.0)
STANDARD_ROTAMER_LETTERS = "SCVTILRKDNEQMHFYW"
BENZYL_RING_ATOMS = ("C2", "C3", "C4", "C5", "C6", "C7")


@pytest.fixture
def temp_dir():
    path = Path(
        tempfile.mkdtemp(prefix="pc_rotamer_r2_", dir=str(TESTS_DIR))
    )
    try:
        yield path
    finally:
        shutil.rmtree(str(path), ignore_errors=True)


def _bond_group(attribute_name):
    parts = attribute_name[: -len("_diangle")].split("_")
    assert len(parts) == 4
    return (parts[1], parts[2])


def _parent_key_for(key):
    kind, value = residue_library.resolve_key(key)
    if kind == "spec":
        return value.parent
    if kind == "standard":
        return value
    raise AssertionError((key, kind))


def _product_atom_specs(key):
    kind, value = residue_library.resolve_key(key)
    if kind == "spec":
        return value.atoms
    if kind == "standard":
        return residue_library.get_parent_sidechain_atoms(value)
    raise AssertionError((key, kind))


def _parent_rotamer_attributes(parent_key):
    attrs = PARENT_ROTAMER_ANGLE_ATTRS[parent_key.upper()]
    count = Geometry.geometry(parent_key).rotamer_count()
    assert count == len(attrs), (parent_key, count, attrs)
    return attrs


def _parent_default_angles(parent_key):
    geom = Geometry.geometry(parent_key)
    attrs = _parent_rotamer_attributes(parent_key)
    return [float(getattr(geom, name)) for name in attrs]


def _group_deltas(parent_key):
    attrs = _parent_rotamer_attributes(parent_key)
    groups = []
    for name in attrs:
        group = _bond_group(name)
        if group not in groups:
            groups.append(group)
    return {
        group: GROUP_DELTAS[index % len(GROUP_DELTAS)]
        for index, group in enumerate(groups)
    }


def _rotated_angles(parent_key):
    defaults = _parent_default_angles(parent_key)
    attrs = _parent_rotamer_attributes(parent_key)
    deltas = _group_deltas(parent_key)
    return [
        value + deltas[_bond_group(name)]
        for name, value in zip(attrs, defaults)
    ]


def _angles_for_key(key, *, mirror=False):
    parent_key = _parent_key_for(key)
    if mirror:
        # Reflection reverses every signed dihedral; D products are exact
        # mirrors of their L counterparts, so negating the L target angle list
        # gives the mirrored rigid-rotation targets.
        return [-value for value in _rotated_angles(parent_key.upper())]
    return _rotated_angles(parent_key)


def _shared_axis_indices(parent_key):
    attrs = _parent_rotamer_attributes(parent_key)
    by_group = {}
    for index, name in enumerate(attrs):
        by_group.setdefault(_bond_group(name), []).append(index)
    for indices in by_group.values():
        if len(indices) >= 2:
            return indices
    raise AssertionError("no shared-axis group for {}".format(parent_key))


def _inconsistent_angles(parent_key):
    defaults = _parent_default_angles(parent_key)
    indices = _shared_axis_indices(parent_key)
    bad = list(defaults)
    bad[indices[1]] += 10.0
    return bad


def _single_residue(structure):
    return list(structure[0]["A"])[0]


def _residue_coords(residue):
    return {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }


def _distance(coords, first, second):
    return float(np.linalg.norm(coords[first] - coords[second]))


def _angle_degrees(coords, first, center, third):
    u = coords[first] - coords[center]
    v = coords[third] - coords[center]
    cosine = float(
        np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    )
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _signed_volume(coords, center, first, second, third):
    u = coords[first] - coords[center]
    v = coords[second] - coords[center]
    w = coords[third] - coords[center]
    return float(np.dot(np.cross(u, v), w))


def _ca_volume(coords, sidechain_atom):
    return _signed_volume(
        coords, "CA", "N", "C", sidechain_atom
    )


def _chemical_bonds(parent_key, atom_specs, atom_names):
    edges = [("N", "CA"), ("CA", "C"), ("C", "O"), ("C", "OXT")]
    for atom_spec in atom_specs:
        edges.append((atom_spec.name, atom_spec.refs[2]))
    for atom_a, atom_b, *_rest in validation._RING_CLOSURE_BONDS.get(
        parent_key.upper(), ()
    ):
        edges.append((atom_a, atom_b))
    if all(name in atom_names for name in BENZYL_RING_ATOMS):
        edges.append(("C2", "C7"))
    return frozenset(
        tuple(sorted((first, second)))
        for first, second in edges
        if first in atom_names and second in atom_names
    )


def _assert_rigid_invariants(
    default_residue, rotated_residue, parent_key, atom_specs
):
    default = _residue_coords(default_residue)
    rotated = _residue_coords(rotated_residue)
    assert set(default) == set(rotated)
    bonds = _chemical_bonds(parent_key, atom_specs, set(default))

    for first, second in bonds:
        assert abs(
            _distance(default, first, second)
            - _distance(rotated, first, second)
        ) <= 1e-4, (first, second)

    neighbors = {name: set() for name in default}
    for first, second in bonds:
        neighbors[first].add(second)
        neighbors[second].add(first)
    for center, bonded in neighbors.items():
        for first, third in itertools.combinations(sorted(bonded), 2):
            assert abs(
                _angle_degrees(default, first, center, third)
                - _angle_degrees(rotated, first, center, third)
            ) <= 1e-4, (first, center, third)

    for center, bonded in neighbors.items():
        ordered = sorted(bonded)
        if len(ordered) < 3:
            continue
        for triple in itertools.combinations(ordered, 3):
            before = _signed_volume(default, center, *triple)
            after = _signed_volume(rotated, center, *triple)
            if abs(before) <= 1e-4:
                continue
            assert before * after > 0.0, (center, triple, before, after)
            assert abs(before - after) <= 1e-3, (
                center,
                triple,
                before,
                after,
            )

    if atom_specs:
        sidechain_atom = atom_specs[0].name
        if sidechain_atom in default:
            before = _ca_volume(default, sidechain_atom)
            after = _ca_volume(rotated, sidechain_atom)
            if abs(before) > 1e-4:
                assert before * after > 0.0, (sidechain_atom, before, after)
                assert abs(before - after) <= 1e-3


def _assert_contact_safety(default, rotated, bonds):
    names = sorted(default)
    pairs = [
        (first, second)
        for first, second in itertools.combinations(names, 2)
        if tuple(sorted((first, second))) not in bonds
    ]
    default_min = min(
        _distance(default, first, second) for first, second in pairs
    )
    rotated_min = min(
        _distance(rotated, first, second) for first, second in pairs
    )
    assert rotated_min >= 1.8
    assert rotated_min >= default_min - 0.4
    for first, second in pairs:
        default_distance = _distance(default, first, second)
        rotated_distance = _distance(rotated, first, second)
        if default_distance < 2.8:
            assert rotated_distance >= default_distance - 0.4, (
                first,
                second,
                default_distance,
                rotated_distance,
            )


def _atom_dicts(atom_specs):
    return [
        {
            "name": atom.name,
            "element": atom.element,
            "refs": list(atom.refs),
            "length": atom.length,
            "angle": atom.angle,
            "dihedral": atom.dihedral,
        }
        for atom in atom_specs
    ]


# ---------------------------------------------------------------------------
# All library products
# ---------------------------------------------------------------------------


def test_all_library_products_rotamers_scientific_regression():
    keys = list(residue_library.product_keys())
    assert len(keys) == 390
    applied = 0
    zero_rotamer = 0
    methods = set()
    for key in keys:
        default_structure = build_peptide([key])
        default_residue = _single_residue(default_structure)
        default_report = validate_structure(default_structure, sequence=[key])
        assert default_report.ok and default_report.issues == [], (
            key,
            [(issue.code, issue.message) for issue in default_report.issues],
        )

        count = expected_rotamer_count(key)
        if count == 0:
            zero_rotamer += 1
            with pytest.raises(ValueError, match="does not support rotamers"):
                build_peptide([key], rotamers={0: [60.0]})
            continue

        applied += 1
        kind, value = residue_library.resolve_key(key)
        if kind == "spec":
            methods.add(value.method)
        parent_key = _parent_key_for(key)
        atom_specs = _product_atom_specs(key)
        default_coords = _residue_coords(default_residue)

        defaults = _parent_default_angles(parent_key)
        noop_structure = build_peptide([key], rotamers={0: defaults})
        noop_coords = _residue_coords(_single_residue(noop_structure))
        assert set(noop_coords) == set(default_coords)
        for atom_name in default_coords:
            assert np.array_equal(
                noop_coords[atom_name], default_coords[atom_name]
            ), (key, atom_name)

        targets = _angles_for_key(key)
        rotated_structure = build_peptide([key], rotamers={0: targets})
        rotated_residue = _single_residue(rotated_structure)
        rotated_report = validate_structure(
            rotated_structure, sequence=[key]
        )
        assert rotated_report.ok and rotated_report.issues == [], (
            key,
            [(issue.code, issue.message) for issue in rotated_report.issues],
        )

        rotated_coords = _residue_coords(rotated_residue)
        assert set(rotated_coords) == set(default_coords)
        assert max(
            float(
                np.linalg.norm(rotated_coords[name] - default_coords[name])
            )
            for name in default_coords
        ) > 1e-3, key

        _assert_rigid_invariants(
            default_residue, rotated_residue, parent_key, atom_specs
        )
        bonds = _chemical_bonds(parent_key, atom_specs, set(default_coords))
        _assert_contact_safety(default_coords, rotated_coords, bonds)

    assert zero_rotamer == 18
    assert applied == 372
    # Every library method except deamidation (which is represented only by
    # the standard-equivalent N/Q deamidation aliases) has novel products.
    assert methods == set(residue_library.method_keys()) - {"deamidation"}
    assert any(key.endswith("deamidation") for key in keys)


# ---------------------------------------------------------------------------
# Standard residues and Geometry shared-axis guard
# ---------------------------------------------------------------------------


def test_standard_residue_consistent_rotamers_and_geometry_guard():
    for key in (
        list(STANDARD_ROTAMER_LETTERS)
        + list(STANDARD_ROTAMER_LETTERS.lower())
    ):
        defaults = _parent_default_angles(key)
        targets = _rotated_angles(key)
        atom_specs = residue_library.get_parent_sidechain_atoms(key)
        default_structure = build_peptide([key])
        default_residue = _single_residue(default_structure)
        noop_structure = build_peptide([key], rotamers={0: defaults})
        noop_coords = _residue_coords(_single_residue(noop_structure))
        default_coords = _residue_coords(default_residue)
        assert set(noop_coords) == set(default_coords)
        for atom_name in default_coords:
            # Standard Tyr stores CD2 as 273.1 while inputRotamers rewrites it
            # as -86.9 (same angle modulo 360), giving <=2e-8 coordinate
            # round-off; library products are checked bitwise above.
            assert np.allclose(
                noop_coords[atom_name],
                default_coords[atom_name],
                atol=1e-6,
                rtol=0.0,
            ), (key, atom_name)

        rotated_structure = build_peptide([key], rotamers={0: targets})
        rotated_residue = _single_residue(rotated_structure)
        report = validate_structure(rotated_structure, sequence=[key])
        assert report.ok and report.issues == [], (
            key,
            [(issue.code, issue.message) for issue in report.issues],
        )
        _assert_rigid_invariants(
            default_residue, rotated_residue, key, atom_specs
        )
        bonds = _chemical_bonds(key, atom_specs, set(default_coords))
        _assert_contact_safety(
            default_coords, _residue_coords(rotated_residue), bonds
        )

    for key in list("VTILR") + list("vtilr"):
        bad = _inconsistent_angles(key)
        with pytest.raises(ValueError, match="share one rotation axis"):
            Geometry.geometry(key).inputRotamers(list(bad))
        with pytest.raises(ValueError, match="share one rotation axis"):
            build_peptide([key], rotamers={0: bad})

    for key in (
        "V:fluorination",
        "T:phosphorylation",
        "I:fluorination",
        "L:hydroxylation",
        "R:methylation",
        "r:citrullination",
    ):
        parent_key = _parent_key_for(key)
        bad = _inconsistent_angles(parent_key)
        with pytest.raises(ValueError) as excinfo:
            build_peptide([key], rotamers={0: bad})
        message = str(excinfo.value)
        assert key in message
        assert "rotation axis" in message


# ---------------------------------------------------------------------------
# Citrullination
# ---------------------------------------------------------------------------


def test_citrullination_six_rotamers_urea_planarity_and_parent_match():
    assert expected_rotamer_count("R:citrullination") == 6
    assert expected_rotamer_count("r:citrullination") == 6
    spec = residue_library.get_residue_spec("R:citrullination")
    names = {atom.name for atom in spec.atoms}
    assert "O1" in names and "NH2" in names and "NH1" not in names

    targets = _rotated_angles("R")
    default_structure = build_peptide(["R:citrullination"])
    rotated_structure = build_peptide(
        ["R:citrullination"], rotamers={0: targets}
    )
    for structure in (default_structure, rotated_structure):
        report = validate_structure(
            structure, sequence=["R:citrullination"]
        )
        assert report.ok and report.issues == []

    default_coords = _residue_coords(_single_residue(default_structure))
    rotated_coords = _residue_coords(_single_residue(rotated_structure))
    standard_structure = build_peptide(["R"], rotamers={0: targets})
    standard_coords = _residue_coords(
        _single_residue(standard_structure)
    )
    for name in ("N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH2"):
        assert np.allclose(
            rotated_coords[name], standard_coords[name], atol=1e-5
        ), name

    assert np.linalg.norm(
        rotated_coords["O1"] - default_coords["O1"]
    ) > 0.5
    assert np.linalg.norm(
        rotated_coords["NH2"] - default_coords["NH2"]
    ) > 0.5

    for first, center, third, expected in (
        ("NE", "CZ", "NH2", 119.63),
        ("NE", "CZ", "O1", 119.988),
        ("NH2", "CZ", "O1", 120.382),
    ):
        before = _angle_degrees(default_coords, first, center, third)
        after = _angle_degrees(rotated_coords, first, center, third)
        assert before == pytest.approx(expected, abs=0.05)
        assert after == pytest.approx(before, abs=1e-4)
    for first, second, expected in (
        ("CZ", "NH2", 1.33),
        ("CZ", "O1", 1.215),
        ("NE", "CZ", 1.33),
    ):
        before = _distance(default_coords, first, second)
        after = _distance(rotated_coords, first, second)
        assert before == pytest.approx(expected, abs=0.01)
        assert after == pytest.approx(before, abs=1e-4)

    def plane_deviation(coords):
        points = np.array(
            [coords[name] for name in ("NE", "CZ", "NH2", "O1")]
        )
        centered = points - points.mean(axis=0)
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        normal = vh[-1]
        return float(np.max(np.abs(centered @ normal)))

    default_planarity = plane_deviation(default_coords)
    rotated_planarity = plane_deviation(rotated_coords)
    assert default_planarity <= 5e-3
    assert abs(default_planarity - rotated_planarity) <= 1e-5

    lowercase_structure = build_peptide(
        ["r:citrullination"], rotamers={0: _angles_for_key("r:citrullination")}
    )
    lowercase_report = validate_structure(
        lowercase_structure, sequence=["r:citrullination"]
    )
    assert lowercase_report.ok and lowercase_report.issues == []

    bad = _inconsistent_angles("R")
    with pytest.raises(ValueError) as excinfo:
        build_peptide(["R:citrullination"], rotamers={0: bad})
    message = str(excinfo.value)
    assert "R:citrullination" in message
    assert "rotation axis" in message


# ---------------------------------------------------------------------------
# Ring-bond rejection
# ---------------------------------------------------------------------------


def _pro_nonring_spec():
    pro_atoms = residue_library.get_parent_sidechain_atoms("P")
    extras = (
        atom_spec_from_dict(
            {
                "name": "O1",
                "element": "O",
                "refs": ["CA", "CB", "CD"],
                "length": 1.43,
                "angle": 109.5,
                "dihedral": 60.0,
            }
        ),
        atom_spec_from_dict(
            {
                "name": "C1",
                "element": "C",
                "refs": ["CB", "CD", "O1"],
                "length": 1.52,
                "angle": 109.5,
                "dihedral": 60.0,
            }
        ),
        atom_spec_from_dict(
            {
                "name": "C2",
                "element": "C",
                "refs": ["CD", "O1", "C1"],
                "length": 1.52,
                "angle": 109.5,
                "dihedral": 180.0,
            }
        ),
    )
    return ResidueSpec(
        key="custom:MYPRO2",
        pdb_name="MP2",
        parent="P",
        chirality="L",
        atoms=tuple(pro_atoms) + extras,
        rotamer_dihedrals=(("CD", "O1", "C1", "C2"),),
    )


def test_custom_ring_bond_rotamers_rejected_and_acyclic_accepted(temp_dir):
    pro_atoms = residue_library.get_parent_sidechain_atoms("P")
    pro_atom_dicts = _atom_dicts(pro_atoms)
    for dihedral in (
        ("CA", "CB", "CG", "CD"),
        ("N", "CA", "CB", "CG"),
    ):
        for parent in ("P", "p"):
            with pytest.raises(ValueError, match="chemical ring"):
                normalize_rotamer_dihedrals(
                    [dihedral],
                    pro_atoms,
                    context="Pro custom",
                    parent=parent,
                )
        # Without an explicit parent, CB/CG/CD atom names are not treated
        # as a proline ring (acyclic custom/CCD chains must stay accepted).
        assert normalize_rotamer_dihedrals(
            [dihedral],
            pro_atoms,
            context="Pro custom",
            parent=None,
        ) == (dihedral,)

    with pytest.raises(ValueError, match="chemical ring"):
        residue_spec_from_dict(
            {
                "pdb_name": "MYP",
                "parent": "P",
                "chirality": "L",
                "atoms": pro_atom_dicts,
                "rotamer_dihedrals": [["CA", "CB", "CG", "CD"]],
            },
            key="custom:MYPRO",
        )

    ring_spec = ResidueSpec(
        key="custom:MYPRO",
        pdb_name="MYP",
        parent="P",
        chirality="L",
        atoms=pro_atoms,
        rotamer_dihedrals=(("CA", "CB", "CG", "CD"),),
    )
    with pytest.raises(ValueError, match="chemical ring"):
        ResidueCatalog(custom_specs={"MYPRO": ring_spec})
    geo = SpecGeo(ring_spec, Geometry.geometry("P"))
    original_spec = geo.spec
    with pytest.raises(ValueError, match="chemical ring"):
        apply_rotamers(geo, [60.0])
    assert geo.spec is original_spec

    payload = {
        "schema_version": 1,
        "residues": {
            "MYPRO": {
                "pdb_name": "MYP",
                "parent": "P",
                "chirality": "L",
                "atoms": pro_atom_dicts,
                "rotamer_dihedrals": [["CA", "CB", "CG", "CD"]],
            }
        },
    }
    path = temp_dir / "ring_pro.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ValueError, match="chemical ring"):
        ResidueCatalog.from_files([path])

    # Proline derivative with an acyclic exocyclic substituent chain is valid.
    pro_chain_spec = _pro_nonring_spec()
    catalog = ResidueCatalog(custom_specs={"MYPRO2": pro_chain_spec})
    default_structure = build_peptide(
        ["custom:MYPRO2"], catalog=catalog
    )
    rotated_structure = build_peptide(
        ["custom:MYPRO2"], rotamers={0: [70.0]}, catalog=catalog
    )
    for structure in (default_structure, rotated_structure):
        report = validate_structure(
            structure, sequence=["custom:MYPRO2"], catalog=catalog
        )
        assert report.ok and report.issues == []
    default_coords = _residue_coords(_single_residue(default_structure))
    rotated_coords = _residue_coords(_single_residue(rotated_structure))
    assert _distance(default_coords, "N", "CD") == pytest.approx(
        _distance(rotated_coords, "N", "CD"), abs=1e-6
    )
    assert np.linalg.norm(
        default_coords["C2"] - rotated_coords["C2"]
    ) > 0.5

    # Aromatic ring closure: ring bonds reject, exocyclic CB-CG accepts.
    y_atoms = residue_library.get_parent_sidechain_atoms("Y")
    for parent in ("Y", "y"):
        with pytest.raises(ValueError, match="chemical ring"):
            normalize_rotamer_dihedrals(
                [("CB", "CG", "CD1", "CE1")],
                y_atoms,
                context="Tyr custom",
                parent=parent,
            )
        assert normalize_rotamer_dihedrals(
            [("CA", "CB", "CG", "CD1")],
            y_atoms,
            context="Tyr custom",
            parent=parent,
        ) == (("CA", "CB", "CG", "CD1"),)
    # As with proline, no parent closure is inferred from atom names alone.
    assert normalize_rotamer_dihedrals(
        [("CB", "CG", "CD1", "CE1")],
        y_atoms,
        context="Tyr custom",
        parent=None,
    ) == (("CB", "CG", "CD1", "CE1"),)

    y_spec = ResidueSpec(
        key="custom:MYY",
        pdb_name="MYY",
        parent="Y",
        chirality="L",
        atoms=y_atoms,
        rotamer_dihedrals=(("CA", "CB", "CG", "CD1"),),
    )
    y_catalog = ResidueCatalog(custom_specs={"MYY": y_spec})
    y_default = build_peptide(["custom:MYY"], catalog=y_catalog)
    y_rotated = build_peptide(
        ["custom:MYY"], rotamers={0: [70.0]}, catalog=y_catalog
    )
    y_report = validate_structure(
        y_rotated, sequence=["custom:MYY"], catalog=y_catalog
    )
    assert y_report.ok and y_report.issues == []
    y_default_coords = _residue_coords(_single_residue(y_default))
    y_rotated_coords = _residue_coords(_single_residue(y_rotated))
    assert _distance(y_default_coords, "CE2", "CZ") == pytest.approx(
        _distance(y_rotated_coords, "CE2", "CZ"), abs=1e-6
    )

    # Benzyl phenyl closure C2-C7: ring bonds reject, exocyclic C1-C2 accepts.
    benzyl_atoms = residue_library.get_residue_spec(
        "C:benzylation"
    ).atoms
    with pytest.raises(ValueError, match="chemical ring"):
        normalize_rotamer_dihedrals(
            [("C4", "C5", "C6", "C7")],
            benzyl_atoms,
            context="Benzyl custom",
        )
    assert normalize_rotamer_dihedrals(
        [("SG", "C1", "C2", "C3")],
        benzyl_atoms,
        context="Benzyl custom",
    ) == (("SG", "C1", "C2", "C3"),)
    benzyl_spec = ResidueSpec(
        key="custom:MYBZ",
        pdb_name="MBZ",
        parent="C",
        chirality="L",
        atoms=benzyl_atoms,
        rotamer_dihedrals=(("SG", "C1", "C2", "C3"),),
    )
    benzyl_catalog = ResidueCatalog(custom_specs={"MYBZ": benzyl_spec})
    benzyl_default = _residue_coords(
        _single_residue(
            build_peptide(["custom:MYBZ"], catalog=benzyl_catalog)
        )
    )
    benzyl_rotated = _residue_coords(
        _single_residue(
            build_peptide(
                ["custom:MYBZ"],
                rotamers={0: [70.0]},
                catalog=benzyl_catalog,
            )
        )
    )
    assert _distance(benzyl_default, "C2", "C7") == pytest.approx(
        _distance(benzyl_rotated, "C2", "C7"), abs=1e-6
    )
    assert np.linalg.norm(
        benzyl_default["C3"] - benzyl_rotated["C3"]
    ) > 0.5

    # K full side chain shares CB/CG/CD names with Pro but is not mistaken
    # for a proline ring.
    k_atoms = residue_library.get_parent_sidechain_atoms("K")
    for parent in ("K", None):
        assert normalize_rotamer_dihedrals(
            [("CA", "CB", "CG", "CD")],
            k_atoms,
            context="Lys custom",
            parent=parent,
        ) == (("CA", "CB", "CG", "CD"),)


# ---------------------------------------------------------------------------
# CA chirality check
# ---------------------------------------------------------------------------


def test_ca_chirality_check_compares_pre_rotation_and_final_coordinates():
    from PeptideConstructor.rotamers import _verify_ca_chirality

    original = {
        "N": np.array([0.0, 1.0, 0.0]),
        "CA": np.array([0.0, 0.0, 0.0]),
        "C": np.array([1.0, 0.0, 0.0]),
        "CB": np.array([0.0, 0.0, 1.0]),
    }
    corrupted = {name: value.copy() for name, value in original.items()}
    corrupted["CB"] = np.array([0.0, 0.0, -1.0])
    # The old check compared reconstructed coordinates against themselves and
    # saw the same flipped sign twice; the fixed check compares the original
    # pre-rotation coordinates with the final rotated coordinates.
    assert _ca_volume(original, "CB") * _ca_volume(
        corrupted, "CB"
    ) < 0.0
    with pytest.raises(ValueError, match="chirality at CA changed"):
        _verify_ca_chirality(
            original, corrupted, corrupted, "CB", "residue 'X' at index 0"
        )

    rotated = {name: value.copy() for name, value in original.items()}
    angle = math.radians(30.0)
    rotation = np.array(
        [
            [math.cos(angle), -math.sin(angle), 0.0],
            [math.sin(angle), math.cos(angle), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    rotated["CB"] = rotation @ rotated["CB"]
    _verify_ca_chirality(
        original, rotated, rotated, "CB", "residue 'X' at index 0"
    )


# ---------------------------------------------------------------------------
# D/L mirror consistency
# ---------------------------------------------------------------------------


def test_d_l_mirror_consistency_all_mapped_product_pairs():
    pairs = 0
    for key in residue_library.product_keys():
        kind, spec = residue_library.resolve_key(key)
        if (
            kind != "spec"
            or spec.rotamer_dihedrals
            or expected_rotamer_count(key) == 0
        ):
            continue
        parent = spec.parent
        if not parent.isupper() or ":" not in key:
            continue
        prefix, method = key.split(":", 1)
        d_key = "{}:{}".format(prefix.lower(), method)
        assert d_key in residue_library.product_keys()
        targets = _angles_for_key(key)
        mirror_angles = _angles_for_key(key, mirror=True)
        default_l = _residue_coords(
            _single_residue(build_peptide([key]))
        )
        default_d = _residue_coords(
            _single_residue(build_peptide([d_key]))
        )
        rotated_l = _residue_coords(
            _single_residue(
                build_peptide([key], rotamers={0: targets})
            )
        )
        rotated_d = _residue_coords(
            _single_residue(
                build_peptide([d_key], rotamers={0: mirror_angles})
            )
        )
        for left, right in ((default_l, default_d), (rotated_l, rotated_d)):
            assert set(left) == set(right)
            for atom_name in left:
                mirrored = np.array(
                    [left[atom_name][0], left[atom_name][1], -left[atom_name][2]]
                )
                assert np.allclose(
                    right[atom_name], mirrored, atol=1e-5
                ), (key, d_key, atom_name)
        pairs += 1
    assert pairs == 183


# ---------------------------------------------------------------------------
# Alternate stereoisomers + rotamers
# ---------------------------------------------------------------------------


def test_alternate_stereoisomer_rotamers_preserve_alternate_chirality():
    cases = (
        "K:fluorination",
        "k:fluorination",
        "L:hydroxylation",
        "l:hydroxylation",
        "M:ethylation",
        "m:ethylation",
        "D:hydroxylation",
        "d:hydroxylation",
        "R:hydroxylation",
        "r:hydroxylation",
    )
    for key in cases:
        assert stereochemistry.has_alternate_stereoisomer(key)
        parent_key = _parent_key_for(key)
        targets = _angles_for_key(key)
        atom_specs = _product_atom_specs(key)
        parent_names = {
            atom.name
            for atom in residue_library.get_parent_sidechain_atoms(
                parent_key
            )
        }
        extra_names = [
            atom.name for atom in atom_specs if atom.name not in parent_names
        ]
        assert extra_names

        alternate_default = build_peptide(
            [key], stereoisomers={0: "alternate"}
        )
        alternate_rotated = build_peptide(
            [key],
            stereoisomers={0: "alternate"},
            rotamers={0: targets},
        )
        default_variant_rotated = build_peptide(
            [key], rotamers={0: targets}
        )
        for structure in (alternate_default, alternate_rotated):
            report = validate_structure(structure, sequence=[key])
            assert report.ok and report.issues == [], (
                key,
                [(issue.code, issue.message) for issue in report.issues],
            )

        alternate_default_coords = _residue_coords(
            _single_residue(alternate_default)
        )
        alternate_rotated_coords = _residue_coords(
            _single_residue(alternate_rotated)
        )
        default_rotated_coords = _residue_coords(
            _single_residue(default_variant_rotated)
        )
        _assert_rigid_invariants(
            _single_residue(alternate_default),
            _single_residue(alternate_rotated),
            parent_key,
            atom_specs,
        )
        assert set(alternate_default_coords) == set(
            alternate_rotated_coords
        ) == set(default_rotated_coords)
        for atom_name in alternate_default_coords:
            if atom_name in extra_names:
                assert not np.allclose(
                    alternate_rotated_coords[atom_name],
                    default_rotated_coords[atom_name],
                    atol=0.01,
                ), (key, atom_name)
            else:
                assert np.allclose(
                    alternate_rotated_coords[atom_name],
                    default_rotated_coords[atom_name],
                    atol=1e-5,
                ), (key, atom_name)
        assert np.linalg.norm(
            alternate_rotated_coords["CA"]
            - alternate_default_coords["CA"]
        ) < 1e-9


# ---------------------------------------------------------------------------
# Named sibling-angle/distance regressions
# ---------------------------------------------------------------------------


NAMED_PRODUCT_CASES = (
    (
        "K:fluorination",
        (
            ("angle", ("CG", "CB", "F1"), 109.471, 0.5),
            ("dist", ("CG", "F1"), 2.377, 0.02),
        ),
    ),
    (
        "K:hydroxylation",
        (
            ("angle", ("CG", "CB", "O1"), 109.471, 0.5),
            ("dist", ("CG", "O1"), 2.401, 0.02),
        ),
    ),
    (
        "D:fluorination",
        (
            ("angle", ("CG", "CB", "F1"), 109.471, 0.5),
            ("dist", ("CG", "F1"), 2.377, 0.02),
        ),
    ),
    (
        "N:fluorination",
        (
            ("angle", ("CG", "CB", "F1"), 109.471, 0.5),
            ("dist", ("CG", "F1"), 2.377, 0.02),
        ),
    ),
    (
        "E:fluorination",
        (
            ("angle", ("CG", "CB", "F1"), 109.471, 0.5),
            ("dist", ("CG", "F1"), 2.377, 0.02),
        ),
    ),
    (
        "I:fluorination",
        (
            ("angle", ("CG1", "CB", "F1"), 109.003, 0.5),
            ("angle", ("CG2", "CB", "F1"), 109.311, 0.5),
        ),
    ),
    (
        "L:hydroxylation",
        (
            ("angle", ("CG", "CB", "O1"), 109.471, 0.5),
            ("dist", ("CG", "O1"), 2.410, 0.02),
        ),
    ),
    (
        "M:oxidation",
        (
            ("angle", ("CE", "SD", "O1"), 113.695, 0.5),
            ("dist", ("CE", "O1"), 2.696, 0.02),
        ),
    ),
    (
        "M:methylation",
        (
            ("angle", ("CG", "SD", "C1"), 104.0, 0.5),
            ("dist", ("SD", "C1"), 1.82, 0.02),
        ),
    ),
    (
        "M:ethylation",
        (
            ("angle", ("CG", "SD", "C1"), 104.0, 0.5),
            ("dist", ("C1", "C2"), 1.52, 0.02),
        ),
    ),
    (
        "R:acetylation",
        (
            ("angle", ("NE", "CZ", "NH1"), 120.64, 0.5),
            ("angle", ("NH1", "CZ", "NH2"), 119.73, 0.5),
            ("angle", ("CZ", "NH1", "C1"), 132.0, 0.5),
            ("dist", ("NH1", "C1"), 1.35, 0.02),
        ),
    ),
    (
        "R:methylation",
        (
            ("angle", ("NE", "CZ", "NH1"), 120.64, 0.5),
            ("angle", ("NH1", "CZ", "NH2"), 119.73, 0.5),
            ("angle", ("CZ", "NH1", "C1"), 120.0, 0.5),
            ("dist", ("NH1", "C1"), 1.46, 0.02),
        ),
    ),
    (
        "R:citrullination",
        (
            ("angle", ("NE", "CZ", "NH2"), 119.63, 0.5),
            ("angle", ("NE", "CZ", "O1"), 119.988, 0.5),
            ("angle", ("NH2", "CZ", "O1"), 120.382, 0.5),
            ("dist", ("CZ", "O1"), 1.215, 0.02),
            ("dist", ("CZ", "NH2"), 1.33, 0.02),
        ),
    ),
    (
        "T:phosphorylation",
        (
            ("angle", ("OG1", "CB", "CG2"), 109.029, 0.5),
            ("dist", ("CB", "P1"), 2.442, 0.02),
            ("dist", ("OG1", "P1"), 1.609, 0.02),
        ),
    ),
    (
        "T:methylation",
        (
            ("angle", ("OG1", "CB", "CG2"), 109.029, 0.5),
            ("dist", ("OG1", "C1"), 1.43, 0.02),
        ),
    ),
    (
        "S:phosphorylation",
        (
            ("angle", ("CB", "OG", "P1"), 106.837, 0.5),
            ("dist", ("OG", "P1"), 1.609, 0.02),
        ),
    ),
    (
        "Y:fluorination",
        (
            ("angle", ("CD1", "CE1", "F1"), 120.0, 0.5),
            ("dist", ("CE1", "F1"), 1.35, 0.02),
        ),
    ),
    (
        "H:benzylation",
        (
            ("angle", ("CG", "ND1", "C1"), 125.75, 0.5),
            ("dist", ("ND1", "C1"), 1.47, 0.02),
        ),
    ),
    (
        "C:benzylation",
        (
            ("angle", ("CB", "SG", "C1"), 100.0, 0.5),
            ("dist", ("SG", "C1"), 1.82, 0.02),
        ),
    ),
    (
        "K:benzylation",
        (
            ("angle", ("CE", "NZ", "C1"), 112.0, 0.5),
            ("dist", ("NZ", "C1"), 1.47, 0.02),
        ),
    ),
)


def test_named_product_sibling_angle_and_distance_regressions():
    for key, checks in NAMED_PRODUCT_CASES:
        targets = _angles_for_key(key)
        default_coords = _residue_coords(
            _single_residue(build_peptide([key]))
        )
        rotated_coords = _residue_coords(
            _single_residue(
                build_peptide([key], rotamers={0: targets})
            )
        )
        for kind, atoms, nominal, tolerance in checks:
            if kind == "angle":
                before = _angle_degrees(default_coords, *atoms)
                after = _angle_degrees(rotated_coords, *atoms)
            else:
                before = _distance(default_coords, *atoms)
                after = _distance(rotated_coords, *atoms)
            assert before == pytest.approx(nominal, abs=tolerance), (
                key,
                kind,
                atoms,
                before,
            )
            assert after == pytest.approx(before, abs=1e-4), (
                key,
                kind,
                atoms,
                before,
                after,
            )


# ---------------------------------------------------------------------------
# Direct parent-mapped no-op/revert and non-mutation
# ---------------------------------------------------------------------------


def test_parent_mapped_direct_apply_noop_revert_exact_and_non_mutating():
    for key in (
        "K:fluorination",
        "R:citrullination",
        "R:acetylation",
        "M:oxidation",
    ):
        spec = residue_library.get_residue_spec(key)
        geo = SpecGeo(spec, Geometry.geometry(spec.parent))
        original_spec = geo.spec
        defaults = _parent_default_angles(spec.parent)
        targets = _angles_for_key(key)

        apply_rotamers(geo, targets)
        rotated_built = _residue_coords(
            _single_residue(
                PeptideBuilder.initialize_res(geo)
            )
        )
        expected_rotated = _residue_coords(
            _single_residue(
                build_peptide([key], rotamers={0: targets})
            )
        )
        assert set(rotated_built) <= set(expected_rotated)
        for atom_name in rotated_built:
            assert np.allclose(
                rotated_built[atom_name],
                expected_rotated[atom_name],
                atol=1e-6,
            ), (key, atom_name)
        assert geo.spec is not original_spec

        # Failing application is non-mutating.
        before_spec = geo.spec
        before_parent = geo.parent_geo
        before_attrs = {
            name: value
            for name, value in geo.__dict__.items()
            if name not in ("spec", "parent_geo")
        }
        with pytest.raises(ValueError):
            apply_rotamers(geo, list(targets[:-1]))
        assert geo.spec is before_spec
        assert geo.parent_geo is before_parent
        assert set(geo.__dict__) == set(before_attrs) | {
            "spec",
            "parent_geo",
        }
        for name, value in before_attrs.items():
            assert geo.__dict__[name] == value

        apply_rotamers(geo, defaults)
        assert geo.spec is original_spec
        assert geo.spec == original_spec
        reverted_built = _residue_coords(
            _single_residue(PeptideBuilder.initialize_res(geo))
        )
        default_built = _residue_coords(
            _single_residue(build_peptide([key]))
        )
        assert set(reverted_built) <= set(default_built)
        for atom_name in reverted_built:
            assert np.array_equal(
                reverted_built[atom_name], default_built[atom_name]
            ), (key, atom_name)


def test_parent_mapped_duplicate_same_axis_guard_without_geometry_guard(
    monkeypatch,
):
    from PeptideConstructor import rotamers as rotamers_module

    class UncheckedThrGeo(Geometry.ThrGeo):
        def inputRotamers(self, rotamers):
            if len(rotamers) < 2:
                return
            self.N_CA_CB_OG1_diangle = rotamers[0]
            self.N_CA_CB_CG2_diangle = rotamers[1]

    real_geometry = Geometry.geometry
    monkeypatch.setattr(
        rotamers_module,
        "geometry",
        lambda key: (
            UncheckedThrGeo() if key == "T" else real_geometry(key)
        ),
    )
    spec = residue_library.get_residue_spec("T:phosphorylation")
    geo = SpecGeo(spec, Geometry.geometry("T"))
    original_spec = geo.spec
    with pytest.raises(ValueError) as excinfo:
        apply_rotamers(geo, [70.0, -170.0])
    message = str(excinfo.value)
    assert "T:phosphorylation" in message
    assert "equal rotation deltas" in message
    assert geo.spec is original_spec
