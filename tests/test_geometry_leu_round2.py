"""Regression tests for the round-2 Leu geometry and shared-axis rotamers.

These tests cover the CCD-consistent Leu parent side-chain geometry (including
the relieved N...CD2 contact and exact D/L mirror), the residue-library Leu
parent/product inheritance, and the ``inputRotamers`` shared-axis rigid
rotation rule for Val, Thr, Ile, Leu and Arg.
"""

from __future__ import annotations

import json
import math
import random
from pathlib import Path

import numpy as np
import pytest

from PeptideConstructor import PeptideBuilder
from PeptideConstructor.Geometry import geometry


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
CH_METHODS = ("hydroxylation", "fluorination", "chlorination", "bromination", "iodination")
SHARED_AXIS_INDICES = {
    "V": (0, 1),
    "T": (0, 1),
    "I": (0, 1),
    "L": (1, 2),
    "R": (4, 5),
}
ROTAMER_ATTRIBUTES = {
    "S": ("N_CA_CB_OG_diangle",),
    "C": ("N_CA_CB_SG_diangle",),
    "V": ("N_CA_CB_CG1_diangle", "N_CA_CB_CG2_diangle"),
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
    "T": ("N_CA_CB_OG1_diangle", "N_CA_CB_CG2_diangle"),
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
    "D": ("N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"),
    "N": ("N_CA_CB_CG_diangle", "CA_CB_CG_OD1_diangle"),
    "E": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ),
    "Q": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_CD_diangle",
        "CB_CG_CD_OE1_diangle",
    ),
    "M": (
        "N_CA_CB_CG_diangle",
        "CA_CB_CG_SD_diangle",
        "CB_CG_SD_CE_diangle",
    ),
    "H": ("N_CA_CB_CG_diangle", "CA_CB_CG_ND1_diangle"),
    "F": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
    "Y": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
    "W": ("N_CA_CB_CG_diangle", "CA_CB_CG_CD1_diangle"),
}


def _residue_coords(letter_or_geo) -> dict[str, np.ndarray]:
    structure = PeptideBuilder.initialize_res(letter_or_geo)
    residue = list(list(structure[0])[0])[0]
    return {
        atom.get_name(): np.array(atom.get_coord(), dtype=float)
        for atom in residue
    }


def _distance(coords, a, b) -> float:
    return float(np.linalg.norm(coords[a] - coords[b]))


def _angle(coords, a, b, c) -> float:
    u = np.asarray(coords[a], dtype=float) - np.asarray(coords[b], dtype=float)
    v = np.asarray(coords[c], dtype=float) - np.asarray(coords[b], dtype=float)
    return math.degrees(
        math.acos(float(np.clip(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)), -1.0, 1.0)))
    )


def _wrap_dihedral(deg: float) -> float:
    return (float(deg) + 180.0) % 360.0 - 180.0


def test_leu_parent_geometry_relieves_n_cd2_and_mirrors_exactly():
    l_geo = geometry("L")
    d_geo = geometry("l")
    assert l_geo.CB_CG_CD1_angle == 109.5
    assert l_geo.CB_CG_CD2_angle == 109.5008
    assert d_geo.CB_CG_CD1_angle == 109.5
    assert d_geo.CB_CG_CD2_angle == 109.5008
    assert l_geo.CA_CB_CG_CD1_diangle == 179.9853
    assert l_geo.CA_CB_CG_CD2_diangle == -59.9229
    assert d_geo.CA_CB_CG_CD1_diangle == -179.9853
    assert d_geo.CA_CB_CG_CD2_diangle == 59.9229

    coords_l = _residue_coords("L")
    coords_d = _residue_coords("l")
    assert _distance(coords_l, "N", "CD2") == pytest.approx(3.4994, abs=1e-3)
    assert _distance(coords_l, "N", "CD2") > 3.4
    assert _distance(coords_l, "N", "CD1") == pytest.approx(4.3083, abs=1e-3)
    assert _angle(coords_l, "CD1", "CG", "CD2") == pytest.approx(109.5169, abs=1e-3)
    assert _angle(coords_l, "CA", "CB", "CG") == pytest.approx(109.5, abs=1e-3)

    for name, coord in coords_l.items():
        mirrored = coord * np.array([1.0, 1.0, -1.0])
        assert float(np.linalg.norm(coords_d[name] - mirrored)) <= 1e-5, name
    assert _distance(coords_d, "N", "CD2") == pytest.approx(3.4994, abs=1e-3)
    assert _angle(coords_d, "CD1", "CG", "CD2") == pytest.approx(109.5169, abs=1e-3)

    for attr, value_l in l_geo.__dict__.items():
        if attr == "residue_name":
            continue
        value_d = d_geo.__dict__[attr]
        if attr.endswith("_length") or attr.endswith("_angle"):
            assert value_d == pytest.approx(value_l, abs=1e-12), attr
        elif attr.endswith("_diangle") or attr in {"phi", "psi_im1", "omega"}:
            assert _wrap_dihedral(value_d) == pytest.approx(
                _wrap_dihedral(-value_l), abs=1e-6
            ), attr


def test_library_leu_parents_and_products_match_clean_geometry():
    catalog = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    parent_l = {spec["name"]: spec for spec in catalog["parents"]["L"]["sidechain_atoms"]}
    parent_d = {spec["name"]: spec for spec in catalog["parents"]["l"]["sidechain_atoms"]}
    for name, expected_l, expected_d in (
        ("CD1", 179.9853, -179.9853),
        ("CD2", -59.9229, 59.9229),
    ):
        assert parent_l[name]["dihedral"] == pytest.approx(expected_l, abs=1e-6)
        assert parent_d[name]["dihedral"] == pytest.approx(expected_d, abs=1e-6)
        assert parent_l[name]["angle"] == pytest.approx(
            109.5 if name == "CD1" else 109.5008, abs=1e-6
        )
        assert parent_d[name]["angle"] == pytest.approx(
            109.5 if name == "CD1" else 109.5008, abs=1e-6
        )

    for parent, expected_parent in (("L", parent_l), ("l", parent_d)):
        for method in CH_METHODS:
            product = catalog["products"][f"{parent}:{method}"]
            specs = {spec["name"]: spec for spec in product["atoms"]}
            for name in ("CD1", "CD2"):
                assert specs[name] == expected_parent[name], (parent, method, name)


def test_rotamer_input_shared_axis_rigid_rotation_accepts_consistent_values():
    for key in ("V", "T", "I", "L", "R"):
        for variant in (key, key.lower()):
            defaults = geometry(variant)
            attrs = ROTAMER_ATTRIBUTES[key]
            defaults_list = [float(getattr(defaults, attr)) for attr in attrs]
            delta = -13.7
            targets = [value + delta for value in defaults_list]
            geo = geometry(variant)
            geo.inputRotamers(targets)
            for attr, target in zip(attrs, targets):
                assert getattr(geo, attr) == pytest.approx(target), (variant, attr)


def test_rotamer_input_shared_axis_rejects_inconsistent_values_atomically():
    for key in ("V", "T", "I", "L", "R"):
        for variant in (key, key.lower()):
            attrs = ROTAMER_ATTRIBUTES[key]
            defaults = geometry(variant)
            defaults_list = [float(getattr(defaults, attr)) for attr in attrs]
            first, second = SHARED_AXIS_INDICES[key]
            targets = list(defaults_list)
            targets[second] += 25.0
            geo = geometry(variant)
            with pytest.raises(ValueError) as excinfo:
                geo.inputRotamers(targets)
            message = str(excinfo.value)
            assert "share one rotation axis" in message, (variant, message)
            assert "equal rotation deltas modulo 360" in message, (variant, message)
            assert attrs[first] in message and attrs[second] in message, (variant, message)
            assert type(geo).__name__ in message, (variant, message)
            # Rejection is atomic: no dihedral was modified.
            for attr, value in zip(attrs, defaults_list):
                assert getattr(geo, attr) == pytest.approx(value), (variant, attr)


def test_rotamer_input_shared_axis_prompt_examples():
    val = geometry("V")
    with pytest.raises(ValueError, match="share one rotation axis"):
        val.inputRotamers([70.0, -170.0])
    val.inputRotamers([70.0, -170.5])
    assert val.N_CA_CB_CG1_diangle == 70.0
    assert val.N_CA_CB_CG2_diangle == -170.5

    thr = geometry("T")
    with pytest.raises(ValueError, match="share one rotation axis"):
        thr.inputRotamers([50.0, 70.0])
    thr.inputRotamers([50.0, -70.3])
    assert thr.N_CA_CB_OG1_diangle == 50.0
    assert thr.N_CA_CB_CG2_diangle == -70.3

    ile = geometry("I")
    with pytest.raises(ValueError, match="share one rotation axis"):
        ile.inputRotamers([60.0, 180.0, -60.0])
    ile.inputRotamers([60.0, -61.3, -60.0])
    assert ile.N_CA_CB_CG1_diangle == 60.0
    assert ile.N_CA_CB_CG2_diangle == -61.3
    assert ile.CA_CB_CG1_CD1_diangle == -60.0

    leu = geometry("L")
    with pytest.raises(ValueError, match="share one rotation axis"):
        leu.inputRotamers([-60.0, 180.0, 60.0])
    delta = -10.0
    leu.inputRotamers([-60.0, 179.9853 + delta, -59.9229 + delta])
    assert leu.N_CA_CB_CG_diangle == -60.0
    assert leu.CA_CB_CG_CD1_diangle == pytest.approx(169.9853)
    assert leu.CA_CB_CG_CD2_diangle == pytest.approx(-69.9229)

    arg = geometry("R")
    with pytest.raises(ValueError, match="share one rotation axis"):
        arg.inputRotamers([-65.2, -179.2, -179.3, -178.7, 120.0, 120.0])
    arg.inputRotamers([-65.2, -179.2, -179.3, -178.7, 120.0, 300.0])
    assert arg.CD_NE_CZ_NH1_diangle == 120.0
    assert arg.CD_NE_CZ_NH2_diangle == 300.0


def test_rotamer_input_short_lists_keep_legacy_defaults():
    for key in ("V", "T", "I", "L", "R"):
        attrs = ROTAMER_ATTRIBUTES[key]
        for variant in (key, key.lower()):
            geo = geometry(variant)
            expected = {attr: float(getattr(geo, attr)) for attr in attrs}
            geo.inputRotamers([10.0] * (len(attrs) - 1))
            for attr, value in expected.items():
                assert getattr(geo, attr) == pytest.approx(value), (variant, attr)


@pytest.mark.parametrize(
    "key",
    sorted(ROTAMER_ATTRIBUTES)
    + [key.lower() for key in sorted(ROTAMER_ATTRIBUTES)],
)
def test_all_standard_geometries_accept_consistent_rotamer_lists(key):
    attrs = ROTAMER_ATTRIBUTES[key.upper()]
    geo = geometry(key)
    assert geo.rotamer_count() == len(attrs)
    defaults = geometry(key)
    delta = -17.5
    targets = [float(getattr(defaults, attr)) + delta for attr in attrs]
    geo.inputRotamers(targets)
    for attr, target in zip(attrs, targets):
        assert getattr(geo, attr) == pytest.approx(target), attr


@pytest.mark.parametrize("key", ["A", "G", "P", "a", "g", "p"])
def test_geometries_without_rotamers_stay_unchanged(key):
    geo = geometry(key)
    assert geo.rotamer_count() == 0
    assert getattr(geo, "inputRotamers", None) is None


def test_distinct_bond_rotamers_remain_independently_adjustable():
    lys = geometry("K")
    values = [-64.5, -170.0, -179.0, 170.0]
    lys.inputRotamers(values)
    for attr, value in zip(ROTAMER_ATTRIBUTES["K"], values):
        assert getattr(lys, attr) == value
    asp = geometry("D")
    asp.inputRotamers([-50.0, 40.0])
    assert asp.N_CA_CB_CG_diangle == -50.0
    assert asp.CA_CB_CG_OD1_diangle == 40.0
    assert asp.CA_CB_CG_OD2_diangle == pytest.approx(-140.0)


def test_legacy_random_rotamers_stay_consistent_for_leu_and_arg():
    state = random.getstate()
    try:
        random.seed(20261223)
        for variant in ("L", "l"):
            for _ in range(8):
                geo = geometry(variant)
                geo.generateRandomRotamers()
                coords = _residue_coords(geo)
                assert 108.5 <= _angle(coords, "CD1", "CG", "CD2") <= 110.5
        for variant in ("R", "r"):
            for _ in range(8):
                geo = geometry(variant)
                geo.generateRandomRotamers()
                coords = _residue_coords(geo)
                assert 115.0 <= _angle(coords, "NH1", "CZ", "NH2") <= 125.0
    finally:
        random.setstate(state)
