"""Tests for stereoisomer enumeration and optional chemistry post-processing.

Covers the new :mod:`PeptideConstructor.stereochemistry` alternate
stereoisomer API and the :mod:`PeptideConstructor.chemistry` optional RDKit
backend, pluggable post-processor contract and chemistry metadata helper.
RDKit is optional; RDKit-dependent tests are skipped when it is unavailable,
while the lazy-import and missing-RDKit error paths are always exercised.
"""

from __future__ import annotations

import copy
import io
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom

from PeptideConstructor import (
    ResidueCatalog,
    build_peptide,
    residue_library,
    validate_structure,
)
from PeptideConstructor import chemistry, stereochemistry
from PeptideConstructor.ccd_provider import CCDProvider
from PeptideConstructor.Geometry import geometry
from PeptideConstructor.PeptideBuilder import initialize_res
from PeptideConstructor.residue_spec import AtomSpec, ResidueSpec, SpecGeo

REPO_ROOT = Path(__file__).resolve().parents[1]
TESTS_DIR = Path(__file__).resolve().parent
FIXTURES = TESTS_DIR / "ccd_fixtures"

CH_METHODS = (
    "hydroxylation",
    "fluorination",
    "chlorination",
    "bromination",
    "iodination",
)
CH_ELIGIBLE_RESIDUES = ("D", "E", "K", "L", "M", "N", "P", "Q", "R")
EXPECTED_ELIGIBLE = {
    "{}:{}".format(residue, method)
    for residue in CH_ELIGIBLE_RESIDUES
    for method in CH_METHODS
}


def _expected_eligible_keys():
    keys = set()
    for residue in CH_ELIGIBLE_RESIDUES:
        for parent in (residue, residue.lower()):
            for method in CH_METHODS:
                keys.add("{}:{}".format(parent, method))
    keys.update({"M:oxidation", "m:oxidation", "M:ethylation", "m:ethylation"})
    return keys


EXPECTED_ELIGIBLE = _expected_eligible_keys()


@pytest.fixture
def provider():
    return CCDProvider(cache_dir=FIXTURES, offline=True)


@pytest.fixture
def ccd_catalog(provider):
    return ResidueCatalog(ccd_provider=provider)


@pytest.fixture
def require_rdkit():
    pytest.importorskip("rdkit")


def _residue_from_spec(spec):
    structure = initialize_res(SpecGeo(spec, geometry(spec.parent)))
    return list(list(structure[0])[0])[0]


def _coords(spec):
    residue = _residue_from_spec(spec)
    return {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }


def _angle(point_a, point_b, point_c):
    u = np.asarray(point_a, dtype=float) - np.asarray(point_b, dtype=float)
    v = np.asarray(point_c, dtype=float) - np.asarray(point_b, dtype=float)
    cosine = float(
        np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    )
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _chiral_volume(coords, site, ligand_a, ligand_b, ligand_c):
    center = np.asarray(coords[site], dtype=float)
    u = np.asarray(coords[ligand_a], dtype=float) - center
    v = np.asarray(coords[ligand_b], dtype=float) - center
    w = np.asarray(coords[ligand_c], dtype=float) - center
    return float(np.dot(np.cross(u, v), w))


def _plane_normal(coords, site, first, second):
    normal = np.cross(
        np.asarray(coords[first], dtype=float)
        - np.asarray(coords[site], dtype=float),
        np.asarray(coords[second], dtype=float)
        - np.asarray(coords[site], dtype=float),
    )
    return normal / np.linalg.norm(normal)


def _signed_plane_distance(coords, point, site, first, second):
    normal = _plane_normal(coords, site, first, second)
    return float(
        np.dot(
            np.asarray(coords[point], dtype=float)
            - np.asarray(coords[site], dtype=float),
            normal,
        )
    )


def _reflect(coords, point, site, first, second):
    normal = _plane_normal(coords, site, first, second)
    center = np.asarray(coords[site], dtype=float)
    value = np.asarray(coords[point], dtype=float)
    return value - 2.0 * float(np.dot(value - center, normal)) * normal


def _json_safe(value):
    json.dumps(value, allow_nan=False)


def _atom_map(residue):
    return {atom.get_name().strip(): atom for atom in residue.get_atoms()}


def _residue_snapshot(structure):
    return [
        (
            residue.get_resname(),
            tuple(residue.id),
            [
                (
                    atom.get_name(),
                    tuple(float(value) for value in atom.get_coord()),
                    atom.element,
                    atom.get_occupancy(),
                    atom.get_bfactor(),
                )
                for atom in residue.get_atoms()
            ],
        )
        for residue in structure[0]["A"]
    ]


def _subject_residue(structure):
    return list(list(structure[0])[0])[0]


# ===========================================================================
# Deliverable A: stereoisomer enumeration
# ===========================================================================


def test_eligibility_matches_structurally_verified_library_set():
    products = list(residue_library.product_keys())
    eligible = set()
    for key in products:
        info = stereochemistry.stereoisomer_eligibility(key)
        _json_safe(info)
        assert set(info) == {
            "key",
            "pdb_name",
            "kind",
            "eligible",
            "variants",
            "category",
            "site_atom",
            "reference_atoms",
            "new_atoms",
            "reflected_atoms",
            "reason",
        }
        if info["eligible"]:
            eligible.add(key)
            assert info["variants"] == ["default", "alternate"]
            assert info["category"] in {
                "c_h_substitution",
                "sulfoxide",
                "sulfonium",
            }
            assert info["site_atom"]
            assert len(info["reference_atoms"]) == 2
            assert info["new_atoms"]
            assert set(info["reflected_atoms"]) <= set(info["new_atoms"])
            assert info["kind"] == "library_product"
            assert info["reason"].startswith("Eligible:")
        else:
            assert info["variants"] == []
            assert isinstance(info["reason"], str) and info["reason"]
            assert info["category"] is None or isinstance(info["category"], str)
            assert stereochemistry.stereoisomer_variants(key) == ()
            assert not stereochemistry.has_alternate_stereoisomer(key)
    assert eligible == EXPECTED_ELIGIBLE
    assert len(eligible) == 94
    assert len(eligible) == 90 + 4


@pytest.mark.parametrize(
    "key,kind,reason_fragment",
    [
        ("F:fluorination", "library_product", "planar"),
        ("F:hydroxylation", "library_product", "planar"),
        ("H:fluorination", "library_product", "planar"),
        ("W:fluorination", "library_product", "planar"),
        ("Y:hydroxylation", "library_product", "planar"),
        ("A:fluorination", "library_product", "parent heavy neighbour"),
        ("T:fluorination", "library_product", "parent heavy neighbour"),
        ("V:fluorination", "library_product", "3 parent heavy neighbour"),
        ("C:oxidation", "library_product", "parent heavy neighbour"),
        ("M:methylation", "library_product", "not stereogenic"),
        ("m:methylation", "library_product", "not stereogenic"),
        ("K:phosphorylation", "library_product", "not supported"),
        ("A:hydroxylation", "alias", "alias"),
        ("a:hydroxylation", "alias", "alias"),
        ("A", "standard", "Standard residue"),
        ("a", "standard", "Standard residue"),
        ("ACE", "cap", "Standard residue"),
        ("NME", "cap", "Standard residue"),
    ],
)
def test_ineligible_residues_explained_and_rejected(key, kind, reason_fragment):
    info = stereochemistry.stereoisomer_eligibility(key)
    assert info["eligible"] is False
    assert info["kind"] == kind
    assert info["variants"] == []
    assert reason_fragment.lower() in info["reason"].lower()
    assert stereochemistry.stereoisomer_variants(key) == ()
    with pytest.raises(ValueError) as excinfo:
        stereochemistry.alternate_stereoisomer_spec(key)
    message = str(excinfo.value)
    assert key in message
    assert reason_fragment.lower() in message.lower()


def test_ineligible_alias_methylation_and_oxidation_details():
    alias = stereochemistry.stereoisomer_eligibility("A:hydroxylation")
    assert "built as standard residue 'S'" in alias["reason"]
    methyl = stereochemistry.stereoisomer_eligibility("M:methylation")
    assert "CE and C1" in methyl["reason"]
    assert "terminal methyl" in methyl["reason"]
    assert "achiral" in methyl["reason"]
    oxidation = stereochemistry.stereoisomer_eligibility("C:oxidation")
    assert "sulfoxide" in oxidation["reason"]
    assert "SG" in oxidation["reason"]
    standard = stereochemistry.stereoisomer_eligibility("G")
    assert "Standard residue" in standard["reason"]
    geometry_info = stereochemistry.stereoisomer_eligibility(geometry("A"))
    assert geometry_info["eligible"] is False
    assert geometry_info["kind"] == "standard"


def test_eligibility_custom_ccd_unknown_and_invalid_arguments(
    ccd_catalog, provider
):
    custom_spec = ResidueSpec(
        key="custom:MYR",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=residue_library.get_parent_sidechain_atoms("A"),
    )
    custom_catalog = ResidueCatalog({"custom:MYR": custom_spec})
    custom = stereochemistry.stereoisomer_eligibility(
        "custom:MYR", catalog=custom_catalog
    )
    assert custom["eligible"] is False
    assert custom["kind"] == "custom"
    assert "custom" in custom["reason"].lower()
    assert stereochemistry.stereoisomer_variants(
        "custom:MYR", catalog=custom_catalog
    ) == ()
    with pytest.raises(ValueError, match="custom"):
        stereochemistry.alternate_stereoisomer_spec(
            "custom:MYR", catalog=custom_catalog
        )

    ccd = stereochemistry.stereoisomer_eligibility(
        "ccd:HYP", catalog=ccd_catalog
    )
    assert ccd["eligible"] is False
    assert ccd["kind"] == "ccd"
    assert ccd["pdb_name"] == "HYP"
    assert "CCD" in ccd["reason"]
    with pytest.raises(ValueError, match="CCD"):
        stereochemistry.alternate_stereoisomer_spec(
            "ccd:HYP", catalog=ccd_catalog
        )
    # Direct CCD ResidueSpec input is also rejected.
    hyp_spec = provider.resolve_spec("HYP")
    direct = stereochemistry.stereoisomer_eligibility(hyp_spec)
    assert direct["eligible"] is False
    assert direct["kind"] == "ccd"

    with pytest.raises(ValueError, match="Unknown residue key"):
        stereochemistry.stereoisomer_eligibility("NOT_A_KEY")
    with pytest.raises(ValueError, match="Unknown residue key"):
        stereochemistry.stereoisomer_variants("NOT_A_KEY")
    with pytest.raises(ValueError, match="Residue must be"):
        stereochemistry.stereoisomer_eligibility(123)
    with pytest.raises(ValueError, match="Residue must be"):
        stereochemistry.alternate_stereoisomer_spec(["D", "fluorination"])
    with pytest.raises(ValueError, match="requires a ResidueCatalog"):
        stereochemistry.stereoisomer_eligibility("custom:MYR")


def test_alternate_spec_is_verified_for_all_94_eligible_products():
    for key in sorted(EXPECTED_ELIGIBLE):
        default_spec = residue_library.get_residue_spec(key)
        default_snapshot = copy.deepcopy(dict(default_spec.provenance))
        default_atoms_snapshot = tuple(default_spec.atoms)
        info = stereochemistry.stereoisomer_eligibility(key)
        assert info["eligible"] is True
        assert stereochemistry.stereoisomer_variants(key) == (
            "default",
            "alternate",
        )
        assert stereochemistry.has_alternate_stereoisomer(key) is True
        alt_spec = stereochemistry.alternate_stereoisomer_spec(key)

        # Identity and atom ordering preserved.
        assert isinstance(alt_spec, ResidueSpec)
        assert alt_spec is not default_spec
        assert alt_spec != default_spec
        assert alt_spec.key == default_spec.key == key
        assert alt_spec.pdb_name == default_spec.pdb_name
        assert alt_spec.parent == default_spec.parent
        assert alt_spec.chirality == default_spec.chirality
        assert alt_spec.method == default_spec.method
        assert alt_spec.site == default_spec.site
        assert alt_spec.equivalent_to is None
        assert alt_spec.rotamer_dihedrals == default_spec.rotamer_dihedrals
        assert len(alt_spec.atoms) == len(default_spec.atoms)
        for alt_atom, default_atom in zip(
            alt_spec.atoms, default_spec.atoms
        ):
            assert alt_atom.name == default_atom.name
            assert alt_atom.element == default_atom.element
            assert alt_atom.refs == default_atom.refs
            assert (
                abs(alt_atom.length - default_atom.length) <= 1e-5
            ), (key, alt_atom.name)
            assert abs(alt_atom.angle - default_atom.angle) <= 1e-5, (
                key,
                alt_atom.name,
            )
        reflected_names = set(info["reflected_atoms"])
        changed_dihedrals = [
            (alt_atom.name, alt_atom.dihedral - default_atom.dihedral)
            for alt_atom, default_atom in zip(
                alt_spec.atoms, default_spec.atoms
            )
            if alt_atom.name in reflected_names
        ]
        assert any(abs(delta) > 1e-3 for _, delta in changed_dihedrals), key
        for alt_atom, default_atom in zip(
            alt_spec.atoms, default_spec.atoms
        ):
            if alt_atom.name not in reflected_names:
                assert alt_atom == default_atom

        # Original spec/provenance untouched; provenance copy + stereo data.
        assert dict(default_spec.provenance) == default_snapshot
        assert tuple(default_spec.atoms) == default_atoms_snapshot
        assert "stereoisomer" not in default_spec.provenance
        for original_key, original_value in default_snapshot.items():
            assert alt_spec.provenance[original_key] == original_value
        metadata = alt_spec.provenance["stereoisomer"]
        assert metadata["variant"] == "alternate"
        assert metadata["method"] == "reflection_across_plane"
        assert metadata["site_atom"] == info["site_atom"]
        assert metadata["reference_atoms"] == info["reference_atoms"]
        assert metadata["reflected_atoms"] == info["reflected_atoms"]
        assert metadata["original_variant"] == "default"
        assert metadata["original_key"] == key
        assert metadata["original_pdb_name"] == default_spec.pdb_name
        assert metadata["category"] == info["category"]
        assert metadata["min_nonbonded_distance_angstrom"] >= 1.8
        assert metadata["max_length_change_angstrom"] <= 1e-5
        assert metadata["max_angle_change_degrees"] <= 1e-5
        assert metadata["reconstruction_max_error_angstrom"] <= 1e-4
        notes_lower = metadata["notes"].lower()
        assert "no absolute r/s" in notes_lower
        assert (
            "not derived from experimental" in notes_lower
            or "no experimental or biological assignment" in notes_lower
        )
        _json_safe(alt_spec.provenance)

        # Geometry verification from built Cartesian coordinates.
        default_coords = _coords(default_spec)
        alt_coords = _coords(alt_spec)
        site = info["site_atom"]
        first, second = info["reference_atoms"]
        for name, default_coord in default_coords.items():
            if name in reflected_names:
                expected = _reflect(
                    default_coords, name, site, first, second
                )
                assert np.linalg.norm(alt_coords[name] - expected) <= 1e-4, (
                    key,
                    name,
                )
                assert np.linalg.norm(
                    alt_coords[name] - default_coord
                ) > 0.1, (key, name)
            else:
                assert np.linalg.norm(
                    alt_coords[name] - default_coord
                ) <= 1e-4, (key, name)

        root = info["new_atoms"][0]
        volume_before = _chiral_volume(
            default_coords, site, first, second, root
        )
        volume_after = _chiral_volume(alt_coords, site, first, second, root)
        assert abs(volume_before) >= 0.1
        assert volume_before * volume_after < 0.0
        assert abs(volume_after + volume_before) <= 1e-3
        assert abs(metadata["chiral_volume_before_angstrom3"] - volume_before) < 1e-5
        assert abs(metadata["chiral_volume_after_angstrom3"] - volume_after) < 1e-5

        ca_before = _chiral_volume(
            default_coords, "CA", "N", "C", "CB"
        )
        ca_after = _chiral_volume(alt_coords, "CA", "N", "C", "CB")
        assert ca_before * ca_after > 0.0
        assert abs(ca_before - ca_after) <= 1e-4

        # Alternate validation is clean (single-residue built geometry).
        report = stereochemistry.validate_stereoisomer_variant(
            key, "alternate"
        )
        assert report.ok
        assert not report.errors
        assert not report.warnings


@pytest.mark.parametrize(
    "key",
    ["P:hydroxylation", "K:fluorination", "M:oxidation", "M:ethylation"],
)
def test_representative_reflection_geometry_and_clashes(key):
    default_spec = residue_library.get_residue_spec(key)
    alt_spec = stereochemistry.alternate_stereoisomer_spec(key)
    info = stereochemistry.stereoisomer_eligibility(key)
    default_coords = _coords(default_spec)
    alt_coords = _coords(alt_spec)
    site = info["site_atom"]
    first, second = info["reference_atoms"]
    reflected = info["reflected_atoms"]

    # Plane side inversion and reflection law.
    for name in reflected:
        before = _signed_plane_distance(
            default_coords, name, site, first, second
        )
        after = _signed_plane_distance(
            alt_coords, name, site, first, second
        )
        assert abs(before) > 0.2
        assert before * after < 0.0
        assert abs(after + before) <= 1e-4
        assert np.linalg.norm(
            alt_coords[name]
            - _reflect(default_coords, name, site, first, second)
        ) <= 1e-4

    # Bond lengths and angles of every side-chain atom are invariant.
    for default_atom, alt_atom in zip(
        default_spec.atoms, alt_spec.atoms
    ):
        refs = default_atom.refs
        for coords, atom, expected_length, expected_angle in (
            (default_coords, default_atom, default_atom.length, default_atom.angle),
            (alt_coords, alt_atom, default_atom.length, default_atom.angle),
        ):
            distance = float(
                np.linalg.norm(coords[atom.name] - coords[refs[2]])
            )
            angle = _angle(
                coords[refs[1]], coords[refs[2]], coords[atom.name]
            )
            assert distance == pytest.approx(expected_length, abs=1e-4)
            assert angle == pytest.approx(expected_angle, abs=1e-2)

    # Distinct configurations at the intended center, same CA chirality.
    root = info["new_atoms"][0]
    volume_default = _chiral_volume(
        default_coords, site, first, second, root
    )
    volume_alternate = _chiral_volume(
        alt_coords, site, first, second, root
    )
    assert volume_default * volume_alternate < 0.0
    assert abs(volume_default) > 0.5
    assert abs(volume_alternate + volume_default) <= 1e-3
    ca_default = _chiral_volume(default_coords, "CA", "N", "C", "CB")
    ca_alternate = _chiral_volume(alt_coords, "CA", "N", "C", "CB")
    assert ca_default * ca_alternate > 0.0
    assert abs(ca_default - ca_alternate) <= 1e-4

    # New substituent atoms do not approach non-bonded atoms.
    bonded = set()
    for atom in alt_spec.atoms:
        bonded.add((atom.name, atom.refs[2]))
        bonded.add((atom.refs[2], atom.name))
    for name in reflected:
        for other in alt_coords:
            if other == name or (name, other) in bonded:
                continue
            distance = float(
                np.linalg.norm(alt_coords[name] - alt_coords[other])
            )
            assert distance >= 1.8, (key, name, other, distance)
    metadata = alt_spec.provenance["stereoisomer"]
    assert metadata["min_nonbonded_distance_angstrom"] >= 1.8


def test_representative_product_specific_geometry():
    # P:hydroxylation: C-O 1.42 A, CG tetrahedral angles 109.4712 deg.
    p_default = residue_library.get_residue_spec("P:hydroxylation")
    p_alt = stereochemistry.alternate_stereoisomer_spec("P:hydroxylation")
    p_default_coords = _coords(p_default)
    p_alt_coords = _coords(p_alt)
    assert p_alt.atoms[-1].name == "O1"
    assert p_alt.atoms[-1].length == pytest.approx(1.42, abs=1e-6)
    assert p_alt.atoms[-1].angle == pytest.approx(109.4712, abs=1e-6)
    assert np.linalg.norm(p_alt_coords["CG"] - p_alt_coords["O1"]) == pytest.approx(
        1.42, abs=1e-3
    )
    assert _angle(
        p_alt_coords["CB"], p_alt_coords["CG"], p_alt_coords["O1"]
    ) == pytest.approx(109.4712, abs=0.05)
    assert _angle(
        p_alt_coords["CD"], p_alt_coords["CG"], p_alt_coords["O1"]
    ) == pytest.approx(109.4712, abs=0.05)
    # Dihedral about the ring CB-CG bond moves to the other side.
    from Bio.PDB.vectors import calc_dihedral

    default_res = _residue_from_spec(p_default)
    alt_res = _residue_from_spec(p_alt)
    default_atoms = _atom_map(default_res)
    alt_atoms = _atom_map(alt_res)
    dihedral_default = math.degrees(
        calc_dihedral(
            default_atoms["CA"].get_vector(),
            default_atoms["CB"].get_vector(),
            default_atoms["CG"].get_vector(),
            default_atoms["O1"].get_vector(),
        )
    )
    dihedral_alt = math.degrees(
        calc_dihedral(
            alt_atoms["CA"].get_vector(),
            alt_atoms["CB"].get_vector(),
            alt_atoms["CG"].get_vector(),
            alt_atoms["O1"].get_vector(),
        )
    )
    assert dihedral_default == pytest.approx(-152.2523, abs=1e-3)
    assert abs(dihedral_alt - dihedral_default) > 10.0

    # K:fluorination: C-F 1.39 A preserved, angle CA-CB-F 109.4712 deg.
    k_default = residue_library.get_residue_spec("K:fluorination")
    k_alt = stereochemistry.alternate_stereoisomer_spec("K:fluorination")
    k_alt_coords = _coords(k_alt)
    assert k_alt.atoms[-1].name == "F1"
    assert k_alt.atoms[-1].length == pytest.approx(1.39, abs=1e-6)
    assert np.linalg.norm(k_alt_coords["F1"] - k_alt_coords["CB"]) == pytest.approx(
        1.39, abs=1e-3
    )
    assert _angle(
        k_alt_coords["CA"], k_alt_coords["CB"], k_alt_coords["F1"]
    ) == pytest.approx(109.4712, abs=0.05)

    # M:oxidation: S=O 1.421 A, CG-SD-O 109.489 deg preserved.
    mox_default = residue_library.get_residue_spec("M:oxidation")
    mox_alt = stereochemistry.alternate_stereoisomer_spec("M:oxidation")
    mox_alt_coords = _coords(mox_alt)
    assert mox_alt.atoms[-1].name == "O1"
    assert mox_alt.atoms[-1].length == pytest.approx(1.421, abs=1e-6)
    assert mox_alt.atoms[-1].angle == pytest.approx(109.489, abs=1e-6)
    assert np.linalg.norm(mox_alt_coords["O1"] - mox_alt_coords["SD"]) == pytest.approx(
        1.421, abs=1e-3
    )
    assert _angle(
        mox_alt_coords["CG"], mox_alt_coords["SD"], mox_alt_coords["O1"]
    ) == pytest.approx(109.489, abs=0.05)
    assert _angle(
        mox_alt_coords["CE"], mox_alt_coords["SD"], mox_alt_coords["O1"]
    ) == pytest.approx(113.6949, abs=0.05)
    # CG-SD-CE geometry is left untouched.
    assert _angle(
        mox_alt_coords["CG"], mox_alt_coords["SD"], mox_alt_coords["CE"]
    ) == pytest.approx(100.61, abs=0.01)
    assert mox_alt.provenance["stereoisomer"]["reflected_atoms"] == ["O1"]

    # M:ethylation: both C1 and C2 reflected; ethyl bond/angles preserved.
    met_alt = stereochemistry.alternate_stereoisomer_spec("M:ethylation")
    met_default = residue_library.get_residue_spec("M:ethylation")
    met_default_coords = _coords(met_default)
    met_alt_coords = _coords(met_alt)
    assert met_alt.provenance["stereoisomer"]["reflected_atoms"] == [
        "C1",
        "C2",
    ]
    assert met_alt.atoms[-2].name == "C1"
    assert met_alt.atoms[-1].name == "C2"
    assert met_alt.atoms[-2].length == pytest.approx(1.82, abs=1e-6)
    assert met_alt.atoms[-1].length == pytest.approx(1.52, abs=1e-6)
    assert np.linalg.norm(
        met_alt_coords["C1"] - met_alt_coords["SD"]
    ) == pytest.approx(1.82, abs=1e-3)
    assert np.linalg.norm(
        met_alt_coords["C2"] - met_alt_coords["C1"]
    ) == pytest.approx(1.52, abs=1e-3)
    assert _angle(
        met_alt_coords["CG"], met_alt_coords["SD"], met_alt_coords["C1"]
    ) == pytest.approx(104.0, abs=0.05)
    assert _angle(
        met_alt_coords["SD"], met_alt_coords["C1"], met_alt_coords["C2"]
    ) == pytest.approx(112.0, abs=0.05)
    # C2 moves with the reflected C1 subtree (both coordinates distinct).
    for name in ("C1", "C2"):
        assert np.linalg.norm(
            met_alt_coords[name] - met_default_coords[name]
        ) > 0.1, name
    # Reflected C2 lies on the opposite side of the CG-SD-CE plane.
    for name in ("C1", "C2"):
        before = _signed_plane_distance(
            met_default_coords, name, "SD", "CG", "CE"
        )
        after = _signed_plane_distance(
            met_alt_coords, name, "SD", "CG", "CE"
        )
        assert before * after < 0.0
        assert abs(after + before) <= 1e-4


def test_d_stereoisomer_alternates_are_exact_enantiomeric_mirrors():
    # The library builds D products by mirroring L products (z -> -z in the
    # builder's local frame); alternate generation must preserve this.
    for left_key, right_key in (
        ("K:fluorination", "k:fluorination"),
        ("D:hydroxylation", "d:hydroxylation"),
        ("M:oxidation", "m:oxidation"),
        ("M:ethylation", "m:ethylation"),
    ):
        mirror = np.array([1.0, 1.0, -1.0])
        left_default = _coords(residue_library.get_residue_spec(left_key))
        right_default = _coords(residue_library.get_residue_spec(right_key))
        left_alt = _coords(
            stereochemistry.alternate_stereoisomer_spec(left_key)
        )
        right_alt = _coords(
            stereochemistry.alternate_stereoisomer_spec(right_key)
        )
        assert set(left_default) == set(right_default) == set(left_alt)
        for name in left_default:
            assert np.allclose(
                right_default[name],
                left_default[name] * mirror,
                atol=1e-5,
            ), (left_key, right_key, name, "default")
            assert np.allclose(
                right_alt[name],
                left_alt[name] * mirror,
                atol=1e-5,
            ), (left_key, right_key, name, "alternate")

        info_left = stereochemistry.stereoisomer_eligibility(left_key)
        info_right = stereochemistry.stereoisomer_eligibility(right_key)
        site = info_left["site_atom"]
        first, second = info_left["reference_atoms"]
        root = info_left["new_atoms"][0]
        # Triple-product sign is opposite between L and D, for both default
        # and alternate; alternate is opposite to default within each series.
        left_default_volume = _chiral_volume(
            left_default, site, first, second, root
        )
        right_default_volume = _chiral_volume(
            right_default, site, first, second, root
        )
        left_alt_volume = _chiral_volume(
            left_alt, site, first, second, root
        )
        right_alt_volume = _chiral_volume(
            right_alt, site, first, second, root
        )
        assert left_default_volume * right_default_volume < 0.0
        assert left_alt_volume * right_alt_volume < 0.0
        assert left_default_volume * left_alt_volume < 0.0
        assert left_default_volume == pytest.approx(
            -right_default_volume, abs=1e-3
        )
        assert left_alt_volume == pytest.approx(
            -right_alt_volume, abs=1e-3
        )
        assert _chiral_volume(
            left_default, "CA", "N", "C", "CB"
        ) * _chiral_volume(right_default, "CA", "N", "C", "CB") < 0.0
        assert _chiral_volume(
            left_alt, "CA", "N", "C", "CB"
        ) * _chiral_volume(right_alt, "CA", "N", "C", "CB") < 0.0
        # Expose unused info to make intent explicit.
        assert info_right["site_atom"] == site


def test_hyp_reference_handedness_vs_proline_hydroxylation_epimers(provider):
    # CCD fixture HYP (4-hydroxyproline, trans-4-hydroxy-L-proline) carries
    # an explicit CG stereo configuration in the CIF. P:hydroxylation default
    # shares the same handedness sign at CG relative to ligands CB, CD, O;
    # the generated alternate has the opposite sign.
    hyp_spec = provider.resolve_spec("HYP")
    hyp_coords = _coords(hyp_spec)
    hyp_volume = _chiral_volume(
        hyp_coords, "CG", "CB", "CD", "OD1"
    )
    assert hyp_volume > 0.5
    p_default_spec = residue_library.get_residue_spec("P:hydroxylation")
    p_alt_spec = stereochemistry.alternate_stereoisomer_spec(
        "P:hydroxylation"
    )
    p_default_coords = _coords(p_default_spec)
    p_alt_coords = _coords(p_alt_spec)
    p_default_volume = _chiral_volume(
        p_default_coords, "CG", "CB", "CD", "O1"
    )
    p_alt_volume = _chiral_volume(
        p_alt_coords, "CG", "CB", "CD", "O1"
    )
    assert p_default_volume > 0.5
    assert p_alt_volume < -0.5
    assert p_default_volume * hyp_volume > 0.0
    assert p_alt_volume * hyp_volume < 0.0
    assert p_alt_volume == pytest.approx(-p_default_volume, abs=1e-3)
    # The default library product is a single template epimer with a
    # different CG-O1 conformation from HYP; the alternate is its epimer,
    # not a claim of matching a particular experimental rotamer.
    assert not np.allclose(
        p_default_coords["O1"], hyp_coords["OD1"], atol=0.1
    )
    assert not np.allclose(
        p_alt_coords["O1"], hyp_coords["OD1"], atol=0.1
    )


def test_alternate_spec_provenance_only_adds_stereoisomer_metadata():
    key = "M:ethylation"
    default_spec = residue_library.get_residue_spec(key)
    provenance_before = copy.deepcopy(dict(default_spec.provenance))
    default_atoms_before = tuple(default_spec.atoms)
    alt_spec = stereochemistry.alternate_stereoisomer_spec(key)
    assert dict(default_spec.provenance) == provenance_before
    assert tuple(default_spec.atoms) == default_atoms_before
    assert set(alt_spec.provenance) == set(provenance_before) | {
        "stereoisomer"
    }
    for original_key, original_value in provenance_before.items():
        assert alt_spec.provenance[original_key] == original_value
    metadata = alt_spec.provenance["stereoisomer"]
    assert metadata["variant"] == "alternate"
    assert metadata["method"] == "reflection_across_plane"
    assert metadata["site_atom"] == "SD"
    assert metadata["reference_atoms"] == ["CG", "CE"]
    assert metadata["reflected_atoms"] == ["C1", "C2"]
    assert metadata["original_variant"] == "default"
    assert metadata["category"] == "sulfonium"
    assert metadata["chiral_volume_before_angstrom3"] * (
        metadata["chiral_volume_after_angstrom3"]
    ) < 0.0
    assert "C1/C2" in metadata["notes"]
    notes_lower = metadata["notes"].lower()
    assert "no absolute r/s" in notes_lower
    assert "no biological" in notes_lower or (
        "biological assignment" in notes_lower
    )
    _json_safe(alt_spec.provenance)
    # Original provenance dict itself is not shared/mutated.
    assert "stereoisomer" not in default_spec.provenance
    assert default_spec.key == alt_spec.key
    assert default_spec.pdb_name == alt_spec.pdb_name


def test_stereoisomer_geo_apply_helpers_and_validation():
    default_spec = residue_library.get_residue_spec("K:fluorination")
    alt_spec = stereochemistry.alternate_stereoisomer_spec("K:fluorination")

    geo_default = stereochemistry.stereoisomer_geo("K:fluorination", "default")
    assert isinstance(geo_default, SpecGeo)
    assert geo_default.spec == default_spec
    assert "stereoisomer" not in geo_default.spec.provenance

    geo_alt = stereochemistry.stereoisomer_geo("K:fluorination", "alternate")
    assert isinstance(geo_alt, SpecGeo)
    assert geo_alt.spec == alt_spec
    assert geo_alt.residue_name == "K:fluorination"
    assert stereochemistry.alternate_stereoisomer_spec(default_spec) == alt_spec
    assert (
        stereochemistry.alternate_stereoisomer_spec(
            SpecGeo(default_spec, geometry(default_spec.parent))
        )
        == alt_spec
    )

    source_geo = SpecGeo(default_spec, geometry(default_spec.parent))
    applied = stereochemistry.apply_stereoisomer(source_geo, "alternate")
    assert applied is not source_geo
    assert applied.spec == alt_spec
    assert source_geo.spec == default_spec
    assert "stereoisomer" not in source_geo.spec.provenance

    # Switching an alternate geometry back to default maps to the built-in
    # default spec without mutating the alternate input.
    back = stereochemistry.apply_stereoisomer(geo_alt, "default")
    assert back.spec == default_spec
    assert geo_alt.spec == alt_spec
    assert (
        stereochemistry.stereoisomer_geo(alt_spec, "default").spec
        == default_spec
    )

    with pytest.raises(ValueError, match="already carries alternate"):
        stereochemistry.stereoisomer_geo(geo_alt, "alternate")
    with pytest.raises(ValueError, match="Unknown stereoisomer variant"):
        stereochemistry.stereoisomer_geo("K:fluorination", "bogus")
    with pytest.raises(ValueError, match="Unknown stereoisomer variant"):
        stereochemistry.apply_stereoisomer("K:fluorination", "epimer")
    with pytest.raises(ValueError, match="not a built-in library product"):
        stereochemistry.stereoisomer_geo("A", "alternate")
    with pytest.raises(ValueError, match="not a built-in library product"):
        stereochemistry.stereoisomer_geo("A:hydroxylation", "alternate")
    with pytest.raises(ValueError, match="not a built-in library product"):
        stereochemistry.stereoisomer_geo(geometry("A"), "alternate")

    # Default geometry can still be materialised for any novel built-in
    # product (including ineligible ones), while alternate is rejected.
    geo_methyl_default = stereochemistry.stereoisomer_geo(
        "K:methylation", "default"
    )
    assert geo_methyl_default.spec.key == "K:methylation"
    with pytest.raises(ValueError, match="not supported"):
        stereochemistry.stereoisomer_geo("K:methylation", "alternate")

    # Alternate spec marker and validation helper.
    geo_alt = stereochemistry.stereoisomer_geo("M:oxidation", "alternate")
    structure = initialize_res(geo_alt)
    residue = _subject_residue(structure)
    assert residue.get_resname() == geo_alt.spec.pdb_name
    assert (
        getattr(residue, "_peptideconstructor_residue_spec", None)
        == geo_alt.spec
    )
    report = validate_structure(structure, sequence=["M:oxidation"])
    assert report.ok
    assert not report.errors
    assert not report.warnings
    report_helper = stereochemistry.validate_stereoisomer_variant(
        "M:oxidation", "alternate"
    )
    assert report_helper.ok
    assert not report_helper.errors
    assert not report_helper.warnings
    default_report = stereochemistry.validate_stereoisomer_variant(
        "M:oxidation", "default"
    )
    assert default_report.ok
    with pytest.raises(ValueError, match="planar"):
        stereochemistry.validate_stereoisomer_variant(
            "F:fluorination", "alternate"
        )
    with pytest.raises(ValueError, match="Unknown stereoisomer variant"):
        stereochemistry.validate_stereoisomer_variant(
            "K:fluorination", "bogus"
        )


# ===========================================================================
# Deliverable B: chemistry.py
# ===========================================================================


def test_chemistry_import_is_lazy_and_missing_rdkit_error():
    env = os.environ.copy()
    python_path = [str(REPO_ROOT)]
    if env.get("PYTHONPATH"):
        python_path.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(python_path)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    lazy_code = (
        "import sys\n"
        "import PeptideConstructor.chemistry as chemistry\n"
        "assert 'rdkit' not in sys.modules, 'rdkit imported at module import'\n"
        "assert callable(chemistry.postprocess_structure)\n"
        "print('lazy-ok')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", lazy_code],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert "lazy-ok" in completed.stdout

    missing_code = (
        "import sys\n"
        "sys.modules['rdkit'] = None\n"
        "from PeptideConstructor import build_peptide, chemistry\n"
        "assert chemistry.rdkit_available() is False\n"
        "structure = build_peptide('AK', secondary_structure='l', cap=0)\n"
        "try:\n"
        "    chemistry.postprocess_structure(structure)\n"
        "except ImportError as error:\n"
        "    message = str(error)\n"
        "    assert 'RDKit' in message and 'postprocess' in message.lower()\n"
        "    print('missing-ok')\n"
        "else:\n"
        "    raise SystemExit('expected ImportError when RDKit is unavailable')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", missing_code],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert "missing-ok" in completed.stdout


def test_rdkit_hydrogenation_preserves_heavy_atoms_and_input(require_rdkit):
    assert chemistry.rdkit_available() is True
    structure = build_peptide("AK", secondary_structure="l", cap=0)
    snapshot = _residue_snapshot(structure)
    new_structure, report = chemistry.postprocess_structure_with_report(
        structure,
        backend="rdkit",
        add_hydrogens=True,
        optimize=False,
        force_field="MMFF94",
        max_iters=200,
        model_id=0,
        chain_id="A",
    )
    assert isinstance(new_structure, type(structure))
    assert new_structure is not structure
    # Input is never mutated.
    assert _residue_snapshot(structure) == snapshot
    assert report["backend"] == "rdkit"
    assert isinstance(report["rdkit_version"], str)
    assert report["rdkit_version"]
    assert report["model_id"] == 0
    assert report["chain_id"] == "A"
    assert report["residue_count"] == 2
    assert report["heavy_atom_count"] == 15
    assert report["add_hydrogens"] is True
    assert report["optimize"] is False
    assert report["force_field"] == "MMFF94"
    assert report["max_iters"] is None
    assert report["energy_before"] is None
    assert report["energy_after"] is None
    assert report["energy_delta"] is None
    assert report["energy_unit"] is None
    assert report["converged"] is None
    assert report["optimization_return_code"] is None
    assert report["hydrogens_added"] == 19
    assert report["hydrogens_added"] > 0
    assert "selected standard 20-amino-acid chain only" in report["restriction"]
    assert "not a validation" in report["notes"].lower()
    _json_safe(report)

    old_residues = list(structure[0]["A"])
    new_residues = list(new_structure[0]["A"])
    assert len(new_residues) == len(old_residues)
    for old_residue, new_residue in zip(old_residues, new_residues):
        assert new_residue.id == old_residue.id
        assert new_residue.get_resname() == old_residue.get_resname()
        old_atoms = list(old_residue.get_atoms())
        new_atoms = list(new_residue.get_atoms())
        assert len(new_atoms) > len(old_atoms)
        # Original heavy atoms keep order, names, elements, occupancy,
        # B-factor and exact coordinates.
        for old_atom, new_atom in zip(old_atoms, new_atoms[: len(old_atoms)]):
            assert new_atom.get_name() == old_atom.get_name()
            assert new_atom.element == old_atom.element
            assert new_atom.get_occupancy() == pytest.approx(
                old_atom.get_occupancy()
            )
            assert new_atom.get_bfactor() == pytest.approx(
                old_atom.get_bfactor()
            )
            assert np.allclose(new_atom.coord, old_atom.coord, atol=1e-12)
        hydrogen_atoms = new_atoms[len(old_atoms) :]
        hydrogen_names = [atom.get_name() for atom in hydrogen_atoms]
        assert len(hydrogen_atoms) > 0
        assert len(set(hydrogen_names)) == len(hydrogen_names)
        assert not set(hydrogen_names) & {
            atom.get_name() for atom in old_atoms
        }
        assert all(name.startswith("H") for name in hydrogen_names)
        for atom in hydrogen_atoms:
            assert atom.element == "H"
            assert atom.get_occupancy() == pytest.approx(1.0)
            assert atom.get_bfactor() == pytest.approx(0.0)
            assert np.isfinite(atom.coord).all()
            # Hydrogen atoms are placed near their parent heavy atoms.
            distances = [
                float(np.linalg.norm(atom.coord - heavy.coord))
                for heavy in old_atoms
            ]
            assert min(distances) > 0.5
            assert min(distances) < 1.5

    summary = chemistry.validate_postprocessed_structure(
        structure, new_structure
    )
    assert summary["model_ids"] == [0]
    assert summary["models"] == [{"model_id": 0, "chain_ids": ["A"]}]
    assert summary["residue_count"] == 2
    assert summary["original_atom_count"] == 15
    assert summary["processed_atom_count"] == 34
    assert summary["new_atom_count"] == 19
    assert summary["new_hydrogen_count"] == 19
    _json_safe(summary)

    # Light geometry validation and PDB serialization round-trip.
    validation = validate_structure(new_structure, sequence="AK")
    assert validation.ok
    assert not validation.errors
    assert not validation.warnings
    buffer = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(new_structure)
    pdb_io.save(buffer)
    reparsed = PDBParser(QUIET=True).get_structure(
        "postprocessed", io.StringIO(buffer.getvalue())
    )
    assert [residue.get_resname() for residue in reparsed[0]["A"]] == [
        "ALA",
        "LYS",
    ]
    reparsed_residues = list(reparsed[0]["A"])
    for old_residue, parsed_residue in zip(new_residues, reparsed_residues):
        assert [atom.get_name() for atom in parsed_residue.get_atoms()] == [
            atom.get_name() for atom in old_residue.get_atoms()
        ]
        for old_atom, parsed_atom in zip(
            old_residue.get_atoms(), parsed_residue.get_atoms()
        ):
            assert np.allclose(
                old_atom.coord, parsed_atom.coord, atol=2e-3
            )

    wrapper_result = chemistry.postprocess_structure(
        structure, add_hydrogens=True, optimize=False
    )
    assert isinstance(wrapper_result, type(structure))
    assert _residue_snapshot(structure) == snapshot


def test_rdkit_optimization_report_and_chirality_preservation(require_rdkit):
    structure = build_peptide("AK", secondary_structure="a", cap=0)
    snapshot = _residue_snapshot(structure)
    original_coords = {
        name: np.asarray(atom.get_coord(), dtype=float)
        for residue in structure[0]["A"]
        for name, atom in _atom_map(residue).items()
    }
    original_volumes = [
        _chiral_volume(
            {
                name: np.asarray(atom.get_coord(), dtype=float)
                for name, atom in _atom_map(residue).items()
            },
            "CA",
            "N",
            "C",
            "CB",
        )
        for residue in structure[0]["A"]
    ]
    new_structure, report = chemistry.postprocess_structure_with_report(
        structure,
        add_hydrogens=True,
        optimize=True,
        force_field="MMFF94",
        max_iters=200,
    )
    assert _residue_snapshot(structure) == snapshot
    assert report["optimize"] is True
    assert report["force_field"] == "MMFF94"
    assert report["max_iters"] == 200
    assert report["energy_unit"] == "kcal/mol"
    for field in ("energy_before", "energy_after", "energy_delta"):
        assert report[field] is not None
        assert math.isfinite(report[field])
    assert report["energy_delta"] == pytest.approx(
        report["energy_after"] - report["energy_before"], abs=1e-9
    )
    assert report["energy_after"] <= report["energy_before"] + 1e-6
    assert isinstance(report["converged"], bool)
    assert report["converged"] is True
    assert report["optimization_return_code"] == 0
    assert report["hydrogens_added"] == 19
    _json_safe(report)

    new_residues = list(new_structure[0]["A"])
    assert len(new_residues) == 2
    assert [r.get_resname() for r in new_residues] == ["ALA", "LYS"]
    # Heavy atom count/order preserved; coordinates moved by minimisation.
    max_displacement = 0.0
    for old_residue, new_residue, old_volume in zip(
        structure[0]["A"], new_residues, original_volumes
    ):
        old_atoms = list(old_residue.get_atoms())
        new_atoms = list(new_residue.get_atoms())
        assert [atom.get_name() for atom in new_atoms[: len(old_atoms)]] == [
            atom.get_name() for atom in old_atoms
        ]
        new_map = {
            atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
            for atom in new_atoms[: len(old_atoms)]
        }
        for old_atom in old_atoms:
            displacement = float(
                np.linalg.norm(
                    new_map[old_atom.get_name()]
                    - np.asarray(old_atom.get_coord(), dtype=float)
                )
            )
            max_displacement = max(max_displacement, displacement)
        new_volume = _chiral_volume(
            new_map, "CA", "N", "C", "CB"
        )
        assert old_volume * new_volume > 0.0
    assert max_displacement > 0.05

    # Light geometry validation must not crash; optimisation may introduce
    # small warning-level bond deviations, so only errors are rejected.
    validation = validate_structure(new_structure, sequence="AK")
    assert not validation.errors

    # UFF backend path.
    new_uff, report_uff = chemistry.postprocess_structure_with_report(
        structure,
        add_hydrogens=True,
        optimize=True,
        force_field="uff",
        max_iters=200,
    )
    assert report_uff["force_field"] == "UFF"
    assert report_uff["energy_before"] is not None
    assert report_uff["energy_after"] is not None
    assert report_uff["energy_after"] <= report_uff["energy_before"] + 1e-6
    assert report_uff["energy_unit"] == "kcal/mol"
    assert isinstance(report_uff["converged"], bool)
    assert _residue_snapshot(structure) == snapshot
    assert len(list(new_uff[0]["A"])) == 2

    # D stereochemistry is defined by coordinates; CA chirality signs are
    # preserved through optimisation and residue names stay standard.
    d_structure = build_peptide(["K", "k"], secondary_structure="l", cap=0)
    d_snapshot = _residue_snapshot(d_structure)
    d_volumes_before = []
    for residue in d_structure[0]["A"]:
        coords = {
            name: np.asarray(atom.get_coord(), dtype=float)
            for name, atom in _atom_map(residue).items()
        }
        d_volumes_before.append(
            _chiral_volume(coords, "CA", "N", "C", "CB")
        )
    assert d_volumes_before[0] * d_volumes_before[1] < 0.0
    optimized_d, report_d = chemistry.postprocess_structure_with_report(
        d_structure, optimize=True, force_field="MMFF94", max_iters=200
    )
    assert _residue_snapshot(d_structure) == d_snapshot
    assert report_d["converged"] is True
    assert report_d["energy_after"] <= report_d["energy_before"] + 1e-6
    assert report_d["hydrogens_added"] > 0
    d_residues = list(optimized_d[0]["A"])
    assert [r.get_resname() for r in d_residues] == ["LYS", "LYS"]
    for old_residue, new_residue, old_volume in zip(
        d_structure[0]["A"], d_residues, d_volumes_before
    ):
        new_coords = {
            name: np.asarray(atom.get_coord(), dtype=float)
            for name, atom in _atom_map(new_residue).items()
            if atom.element != "H"
        }
        new_volume = _chiral_volume(
            new_coords, "CA", "N", "C", "CB"
        )
        assert old_volume * new_volume > 0.0
    assert (
        _chiral_volume(
            {
                name: np.asarray(atom.get_coord(), dtype=float)
                for name, atom in _atom_map(d_residues[0]).items()
                if atom.element != "H"
            },
            "CA",
            "N",
            "C",
            "CB",
        )
        * _chiral_volume(
            {
                name: np.asarray(atom.get_coord(), dtype=float)
                for name, atom in _atom_map(d_residues[1]).items()
                if atom.element != "H"
            },
            "CA",
            "N",
            "C",
            "CB",
        )
        < 0.0
    )


def test_rdkit_no_hydrogen_mode_and_option_validation(require_rdkit):
    structure = build_peptide("AK", secondary_structure="l", cap=0)
    snapshot = _residue_snapshot(structure)
    new_structure, report = chemistry.postprocess_structure_with_report(
        structure, add_hydrogens=False, optimize=False
    )
    assert _residue_snapshot(structure) == snapshot
    assert _residue_snapshot(new_structure) == snapshot
    assert new_structure is not structure
    assert report["hydrogens_added"] == 0
    assert report["energy_before"] is None
    assert report["converged"] is None

    with pytest.raises(ValueError, match="requires add_hydrogens=True"):
        chemistry.postprocess_structure(
            structure, add_hydrogens=False, optimize=True
        )
    with pytest.raises(ValueError, match="Unsupported post-processing backend"):
        chemistry.postprocess_structure(structure, backend="other")
    with pytest.raises(ValueError, match="backend must be one of"):
        chemistry.postprocess_structure(structure, backend=123)
    with pytest.raises(ValueError, match="Unsupported force_field"):
        chemistry.postprocess_structure(structure, force_field="AMBER")
    with pytest.raises(ValueError, match="force_field must be one of"):
        chemistry.postprocess_structure(structure, force_field=None)
    with pytest.raises(ValueError, match="max_iters must be >= 1"):
        chemistry.postprocess_structure(structure, max_iters=0)
    with pytest.raises(ValueError, match="max_iters must be an integer"):
        chemistry.postprocess_structure(structure, max_iters=True)
    with pytest.raises(ValueError, match="add_hydrogens must be a bool"):
        chemistry.postprocess_structure(structure, add_hydrogens="yes")
    with pytest.raises(ValueError, match="optimize must be a bool"):
        chemistry.postprocess_structure(structure, optimize=1)
    with pytest.raises(ValueError, match="model_id must be an integer"):
        chemistry.postprocess_structure(structure, model_id="0")
    with pytest.raises(ValueError, match="chain_id must be a non-empty"):
        chemistry.postprocess_structure(structure, chain_id="")
    with pytest.raises(ValueError, match="Model 99 not found"):
        chemistry.postprocess_structure(structure, model_id=99)
    with pytest.raises(ValueError, match="Chain 'B' not found"):
        chemistry.postprocess_structure(structure, chain_id="B")
    with pytest.raises(ValueError, match="must be a Bio.PDB Structure"):
        chemistry.postprocess_structure(object())
    assert _residue_snapshot(structure) == snapshot


def test_rdkit_rejects_nonstandard_residues_atoms_and_topology(
    require_rdkit, ccd_catalog
):
    def expect_error(structure, fragment, **kwargs):
        with pytest.raises(ValueError) as excinfo:
            chemistry.postprocess_structure(structure, **kwargs)
        message = str(excinfo.value)
        assert fragment.lower() in message.lower(), message
        return message

    base = build_peptide("AK", secondary_structure="l", cap=0)
    snapshot = _residue_snapshot(base)

    library_product = build_peptide(
        ["K:fluorination"], secondary_structure="l", cap=0
    )
    expect_error(library_product, "Q1V")
    expect_error(library_product, "standard PDB amino-acid")

    ccd_structure = build_peptide(
        ["ccd:HYP"], secondary_structure="l", cap=0, catalog=ccd_catalog
    )
    expect_error(ccd_structure, "HYP")

    custom_spec = ResidueSpec(
        key="custom:MYR",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=residue_library.get_parent_sidechain_atoms("A"),
    )
    custom_catalog = ResidueCatalog({"custom:MYR": custom_spec})
    custom_structure = build_peptide(
        ["custom:MYR"],
        secondary_structure="l",
        cap=0,
        catalog=custom_catalog,
    )
    expect_error(custom_structure, "MYR")

    capped_n = build_peptide("AK", secondary_structure="l", cap=1)
    expect_error(capped_n, "ACE")
    capped_c = build_peptide("AK", secondary_structure="l", cap=3)
    expect_error(capped_c, "NME")

    no_oxt = copy.deepcopy(base)
    last = list(no_oxt[0]["A"])[-1]
    last.detach_child("OXT")
    expect_error(no_oxt, "OXT")
    expect_error(no_oxt, "C-terminal")

    missing_atom = copy.deepcopy(base)
    first = list(missing_atom[0]["A"])[0]
    first.detach_child("CB")
    expect_error(missing_atom, "missing")
    expect_error(missing_atom, "standard heavy-atom atom set")

    extra_atom = copy.deepcopy(base)
    first = list(extra_atom[0]["A"])[0]
    first.add(
        Atom(
            "ZZ",
            np.array([9.0, 9.0, 9.0]),
            0.0,
            1.0,
            " ",
            " ZZ",
            0,
            "C",
        )
    )
    expect_error(extra_atom, "unexpected")

    wrong_element = copy.deepcopy(base)
    first = list(wrong_element[0]["A"])[0]
    first["CB"].element = "N"
    expect_error(wrong_element, "expected 'C'")

    input_h = copy.deepcopy(base)
    first = list(input_h[0]["A"])[0]
    first.add(
        Atom(
            "H1",
            np.array([0.0, 0.0, 2.0]),
            0.0,
            1.0,
            " ",
            " H1",
            0,
            "H",
        )
    )
    expect_error(input_h, "hydrogen")

    altloc = copy.deepcopy(base)
    first = list(altloc[0]["A"])[0]
    first["CB"].set_altloc("A")
    expect_error(altloc, "alternate location")

    nonfinite = copy.deepcopy(base)
    first = list(nonfinite[0]["A"])[0]
    first["CB"].coord = np.array([np.nan, 0.0, 0.0])
    expect_error(nonfinite, "non-finite")

    # Hetero/water residue in the selected chain.
    from Bio.PDB.Residue import Residue

    hetero = copy.deepcopy(base)
    water = Residue(("W", 99, " "), "HOH", "    ")
    water.add(
        Atom(
            "O",
            np.array([20.0, 20.0, 20.0]),
            0.0,
            1.0,
            " ",
            " O",
            0,
            "O",
        )
    )
    hetero[0]["A"].add(water)
    expect_error(hetero, "HOH")

    # Peptide chain without a connected chain (removed peptide-bonded atom)
    # is rejected with a clear message.
    broken = copy.deepcopy(base)
    second = list(broken[0]["A"])[1]
    second.detach_child("N")
    expect_error(broken, "missing")

    assert _residue_snapshot(base) == snapshot


def test_rdkit_multichain_scope_preserves_other_chains(require_rdkit):
    structure = build_peptide(
        "AK", secondary_structure="l", cap=0
    )
    # Build a second chain by copying the first chain into a second chain.
    multi = copy.deepcopy(structure)
    second_chain = copy.deepcopy(structure[0]["A"])
    second_chain.id = "B"
    multi[0].add(second_chain)
    chain_b_before = [
        (residue.get_resname(), len(list(residue.get_atoms())))
        for residue in multi[0]["B"]
    ]
    with pytest.raises(ValueError, match="contains multiple chains"):
        chemistry.postprocess_structure(multi)
    new_structure, report = chemistry.postprocess_structure_with_report(
        multi, chain_id="A", optimize=False
    )
    assert report["chain_id"] == "A"
    assert report["residue_count"] == 2
    assert [
        (residue.get_resname(), len(list(residue.get_atoms())))
        for residue in new_structure[0]["B"]
    ] == chain_b_before
    # Chain B is untouched (identical coordinates/atoms).
    for old_residue, new_residue in zip(
        multi[0]["B"], new_structure[0]["B"]
    ):
        assert [atom.get_name() for atom in old_residue.get_atoms()] == [
            atom.get_name() for atom in new_residue.get_atoms()
        ]
        for old_atom, new_atom in zip(
            old_residue.get_atoms(), new_residue.get_atoms()
        ):
            assert np.allclose(old_atom.coord, new_atom.coord, atol=1e-12)
    # Chain A received hydrogens while chain B remains heavy-atom only.
    assert all(
        any(atom.element == "H" for atom in residue.get_atoms())
        for residue in new_structure[0]["A"]
    )
    assert all(
        all(atom.element != "H" for atom in residue.get_atoms())
        for residue in new_structure[0]["B"]
    )
    # Processing chain B explicitly also works.
    new_b = chemistry.postprocess_structure(
        multi, chain_id="B", add_hydrogens=True, optimize=False
    )
    assert all(
        any(atom.element == "H" for atom in residue.get_atoms())
        for residue in new_b[0]["B"]
    )


def test_postprocessor_contract_validation():
    structure = build_peptide("AK", secondary_structure="l", cap=0)
    snapshot = _residue_snapshot(structure)
    shift = np.array([0.01, -0.02, 0.03])

    def shift_postprocessor(working):
        for residue in working[0]["A"]:
            for atom in residue.get_atoms():
                atom.coord = np.asarray(atom.coord, dtype=float) + shift
        return working

    result = chemistry.run_postprocessor(structure, shift_postprocessor)
    assert result is not structure
    assert _residue_snapshot(structure) == snapshot
    for old_residue, new_residue in zip(structure[0]["A"], result[0]["A"]):
        for old_atom, new_atom in zip(
            old_residue.get_atoms(), new_residue.get_atoms()
        ):
            assert np.allclose(
                new_atom.coord, old_atom.coord + shift, atol=1e-12
            )
    summary = chemistry.validate_postprocessed_structure(structure, result)
    assert summary["residue_count"] == 2
    assert summary["original_atom_count"] == 15
    assert summary["processed_atom_count"] == 15
    assert summary["new_atom_count"] == 0
    assert summary["new_hydrogen_count"] == 0

    # Object with postprocess method; appends a new uniquely named H atom.
    class AddingPostprocessor:
        def postprocess(self, working):
            residue = list(working[0]["A"])[0]
            residue.add(
                Atom(
                    "H99",
                    np.array([5.0, 5.0, 5.0]),
                    0.0,
                    1.0,
                    " ",
                    " H99",
                    0,
                    "H",
                )
            )
            return working

    added = chemistry.run_postprocessor(structure, AddingPostprocessor())
    summary = chemistry.validate_postprocessed_structure(structure, added)
    assert summary["new_atom_count"] == 1
    assert summary["new_hydrogen_count"] == 1
    assert _residue_snapshot(structure) == snapshot

    # Invalid post-processor objects/returns.
    with pytest.raises(ValueError, match="postprocessor must be callable"):
        chemistry.run_postprocessor(structure, 123)
    with pytest.raises(ValueError, match="returned None"):
        chemistry.run_postprocessor(structure, lambda working: None)
    with pytest.raises(ValueError, match="must return a Bio.PDB Structure"):
        chemistry.run_postprocessor(structure, lambda working: 42)
    with pytest.raises(ValueError, match="validate must be a bool"):
        chemistry.run_postprocessor(
            structure, shift_postprocessor, validate="yes"
        )

    def expect_invalid(postprocessor, fragment):
        with pytest.raises(ValueError) as excinfo:
            chemistry.run_postprocessor(structure, postprocessor)
        assert fragment.lower() in str(excinfo.value).lower()
        assert _residue_snapshot(structure) == snapshot

    def drop_residue(working):
        chain = working[0]["A"]
        last_residue = list(chain)[-1]
        chain.detach_child(last_residue.id)
        return working

    expect_invalid(drop_residue, "residue count")

    def rename_residue(working):
        list(list(working[0]["A"]))[0].resname = "GLY"
        return working

    expect_invalid(rename_residue, "residue name")

    def remove_original_atom(working):
        list(list(working[0]["A"]))[0].detach_child("CB")
        return working

    expect_invalid(remove_original_atom, "lost or reordered")

    def rename_original_atom(working):
        residue = list(list(working[0]["A"]))[0]
        residue["CB"].name = "XX"
        return working

    expect_invalid(rename_original_atom, "lost or reordered")

    def change_element(working):
        list(list(working[0]["A"]))[0]["CB"].element = "N"
        return working

    expect_invalid(change_element, "changed element")

    def duplicate_atom_name(working):
        residue = list(list(working[0]["A"]))[0]
        residue["CA"].name = residue["N"].get_name()
        return working

    expect_invalid(duplicate_atom_name, "duplicate atom name")

    def nonfinite_coord(working):
        list(list(working[0]["A"]))[0]["CA"].coord = np.array(
            [np.nan, 0.0, 0.0]
        )
        return working

    expect_invalid(nonfinite_coord, "non-finite")

    def empty_element(working):
        list(list(working[0]["A"]))[0]["CB"].element = ""
        return working

    expect_invalid(empty_element, "changed element")

    def new_empty_element(working):
        residue = list(list(working[0]["A"]))[0]
        added = Atom(
            "H97",
            np.array([4.0, 4.0, 4.0]),
            0.0,
            1.0,
            " ",
            " H97",
            0,
            "H",
        )
        residue.add(added)
        added.element = ""
        return working

    expect_invalid(new_empty_element, "empty element")

    def change_chain(working):
        working[0]["A"].id = "Z"
        return working

    expect_invalid(change_chain, "chain IDs")

    def change_model(working):
        working[0].id = 7
        return working

    expect_invalid(change_model, "model IDs")

    # validate=False skips contract checks but still enforces return type.
    dropped = chemistry.run_postprocessor(
        structure, drop_residue, validate=False
    )
    assert len(list(dropped[0]["A"])) == 1
    assert _residue_snapshot(structure) == snapshot


def test_chemistry_metadata_helper_standard_library_custom_and_ccd(
    ccd_catalog, provider
):
    # Standard, D standard, cap, alias.
    standard = chemistry.chemistry_metadata_for_key("A")
    assert standard["kind"] == "standard"
    assert standard["pdb_name"] == "ALA"
    assert standard["chirality"] == "L"
    assert standard["chem_comp_metadata"] is None
    assert standard["formal_charges"] is None
    assert standard["heavy_atom_model"] is True
    assert "heavy-atom" in standard["notes"]
    assert chemistry.chemistry_metadata_for_key("a")["chirality"] == "D"
    cap = chemistry.chemistry_metadata_for_key("ACE")
    assert cap["kind"] == "cap"
    assert cap["pdb_name"] == "ACE"
    assert cap["chirality"] is None
    alias = chemistry.chemistry_metadata_for_key("A:hydroxylation")
    assert alias["kind"] == "alias"
    assert alias["pdb_name"] == "SER"
    assert alias["equivalent_to"] == "S"
    for payload in (standard, cap, alias):
        _json_safe(payload)

    # Built-in library products have no chemistry metadata in provenance.
    library = chemistry.chemistry_metadata_for_key("K:fluorination")
    assert library["kind"] == "library_product"
    assert library["pdb_name"] == "Q1V"
    assert library["parent"] == "K"
    assert library["method"] == "fluorination"
    assert library["site"] == "CB"
    assert library["chirality"] == "L"
    assert library["chem_comp_metadata"] is None
    assert library["formal_charges"] is None
    assert library["bond_order_counts"] is None
    assert library["aromatic_bonds"] is None
    assert library["heavy_atom_model"] is True
    assert "heavy-atom" in library["notes"]
    _json_safe(library)
    ccd_reference_library = chemistry.chemistry_metadata_for_key(
        "K:acetylation"
    )
    assert ccd_reference_library["kind"] == "library_product"
    assert ccd_reference_library["provenance_mode"] == "ccd_reference"
    assert ccd_reference_library["chem_comp_metadata"] is None
    _json_safe(ccd_reference_library)

    # Custom residue without metadata.
    custom_spec = ResidueSpec(
        key="custom:MYR",
        pdb_name="MYR",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=residue_library.get_parent_sidechain_atoms("A"),
    )
    custom_catalog = ResidueCatalog({"custom:MYR": custom_spec})
    custom = chemistry.chemistry_metadata_for_key(
        "custom:MYR", catalog=custom_catalog
    )
    assert custom["kind"] == "custom"
    assert custom["pdb_name"] == "MYR"
    assert custom["parent"] == "A"
    assert custom["chem_comp_metadata"] is None
    assert "no formal-charge" in custom["notes"]
    assert custom["heavy_atom_model"] is True
    _json_safe(custom)

    # Custom residue with user-supplied provenance chem_comp_metadata.
    custom_with_metadata_spec = ResidueSpec(
        key="custom:MET1",
        pdb_name="CM1",
        parent="A",
        chirality="L",
        method="custom",
        site="",
        atoms=residue_library.get_parent_sidechain_atoms("A"),
        provenance={
            "mode": "user",
            "notes": "test custom metadata",
            "chem_comp_metadata": {
                "formal_charges": {"CA": 1},
                "bond_order_counts": {"SING": 4, "DOUB": 1},
                "aromatic_bonds": [],
            },
        },
    )
    custom_meta_catalog = ResidueCatalog(
        {"custom:MET1": custom_with_metadata_spec}
    )
    custom_meta = chemistry.chemistry_metadata_for_key(
        "custom:MET1", catalog=custom_meta_catalog
    )
    assert custom_meta["kind"] == "custom"
    assert custom_meta["chem_comp_metadata"] == {
        "formal_charges": {"CA": 1},
        "bond_order_counts": {"SING": 4, "DOUB": 1},
        "aromatic_bonds": [],
    }
    assert custom_meta["formal_charges"] == {"CA": 1}
    assert "user-supplied" in custom_meta["notes"]
    _json_safe(custom_meta)
    # Returned metadata is a deep copy; mutating it must not touch the spec.
    custom_meta["chem_comp_metadata"]["formal_charges"]["CA"] = 99
    assert (
        custom_with_metadata_spec.provenance["chem_comp_metadata"][
            "formal_charges"
        ]["CA"]
        == 1
    )

    # CCD fixture HYP via catalog: parsed chem_comp_metadata exposed.
    ccd = chemistry.chemistry_metadata_for_key(
        "ccd:HYP", catalog=ccd_catalog
    )
    assert ccd["kind"] == "ccd"
    assert ccd["pdb_name"] == "HYP"
    assert ccd["parent"] == "A"
    assert ccd["method"] == "ccd"
    assert ccd["site"] == ""
    metadata = ccd["chem_comp_metadata"]
    assert isinstance(metadata, dict)
    assert metadata["formal_charges"]["N"] == 0
    assert metadata["formal_charges"]["CA"] == 0
    assert metadata["charged_atoms"] == []
    assert "OXT" in metadata["leaving_atoms"]
    assert metadata["bond_order_counts"]["SING"] > 0
    assert metadata["bond_order_counts"]["DOUB"] == 1
    assert metadata["heavy_bond_orders"]["C-O"] == "DOUB"
    assert metadata["heavy_bond_orders"]["CA-N"] == "SING"
    assert metadata["aromatic_bonds"] == []
    assert ccd["formal_charges"] == metadata["formal_charges"]
    assert ccd["bond_order_counts"] == metadata["bond_order_counts"]
    assert ccd["aromatic_bonds"] == metadata["aromatic_bonds"]
    assert ccd["provenance_mode"] == "ccd"
    assert ccd["heavy_atom_model"] is True
    assert "no protonation" in ccd["notes"]
    _json_safe(ccd)
    original_sing_count = provider.resolve_spec("HYP").provenance[
        "chem_comp_metadata"
    ]["bond_order_counts"]["SING"]
    assert original_sing_count > 0
    # Deep copy: mutate result and check provider spec provenance untouched.
    ccd["chem_comp_metadata"]["bond_order_counts"]["SING"] = 0
    assert provider.resolve_spec("HYP").provenance[
        "chem_comp_metadata"
    ]["bond_order_counts"]["SING"] == original_sing_count
    fresh_metadata = chemistry.chemistry_metadata_for_key(
        "ccd:HYP", catalog=ccd_catalog
    )["chem_comp_metadata"]
    assert fresh_metadata["bond_order_counts"]["SING"] == original_sing_count

    # Direct ResidueSpec input.
    hyp_spec = provider.resolve_spec("HYP")
    direct = chemistry.chemistry_metadata_for_key(hyp_spec)
    assert direct["kind"] == "ccd"
    assert direct["chem_comp_metadata"]["bond_order_counts"]["DOUB"] == 1
    _json_safe(direct)

    # Catalog-backed standard/alias keys still resolve.
    assert (
        chemistry.chemistry_metadata_for_key(
            "A", catalog=custom_catalog
        )["kind"]
        == "standard"
    )
    assert (
        chemistry.chemistry_metadata_for_key(
            "A:hydroxylation", catalog=custom_catalog
        )["kind"]
        == "alias"
    )

    # Error cases.
    with pytest.raises(ValueError, match="Unknown residue key"):
        chemistry.chemistry_metadata_for_key("NOT_A_KEY")
    with pytest.raises(ValueError, match="requires a ResidueCatalog"):
        chemistry.chemistry_metadata_for_key("ccd:HYP")
    with pytest.raises(ValueError, match="requires a ResidueCatalog"):
        chemistry.chemistry_metadata_for_key("custom:MYR")
    with pytest.raises(ValueError, match="non-empty string or ResidueSpec"):
        chemistry.chemistry_metadata_for_key(123)
    with pytest.raises(ValueError, match="non-empty string or ResidueSpec"):
        chemistry.chemistry_metadata_for_key("")
