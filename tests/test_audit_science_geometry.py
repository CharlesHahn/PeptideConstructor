"""Regression tests for the corrected Lys/Tyr/Trp/Leu scientific geometry.

These tests exercise the geometry actually produced by
``PeptideConstructor.PeptideBuilder`` and the regenerated residue-library
catalog.  They cover the corrected parent side chains, D/L mirror symmetry,
ring closures/planarity of the standard L parents, and inheritance of the
corrected geometry by the affected library products.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import Vector

from PeptideConstructor import Geometry
from PeptideConstructor import PeptideBuilder as PB
from PeptideConstructor.Geometry import geometry
from PeptideConstructor.PeptideBuilder import calculateCoordinates


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
BACKBONE_NAMES = ("N", "CA", "C", "O")
L_KEYS = list("ACDEFGHIKLMNPQRSTVWY")
AFFECTED_PARENT_COUNTS = {"K": 30, "Y": 32, "W": 28, "L": 10}

TYR_RING = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
TRP_FIVE_RING = ("CG", "CD1", "NE1", "CE2", "CD2")
TRP_SIX_RING = ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3")
HIS_RING = ("CG", "ND1", "CE1", "NE2", "CD2")
PRO_RING = ("N", "CA", "CB", "CG", "CD")


class _RefAtom:
    def __init__(self, coord) -> None:
        self._vector = Vector(float(coord[0]), float(coord[1]), float(coord[2]))

    def get_vector(self):
        return self._vector


def _residue_coords(letter_or_geo) -> dict[str, np.ndarray]:
    structure = PB.initialize_res(letter_or_geo)
    residue = list(list(structure[0])[0])[0]
    return {
        atom.get_name(): np.array(atom.get_coord(), dtype=float)
        for atom in residue
    }


def _distance(coords: dict[str, np.ndarray], a: str, b: str) -> float:
    return float(np.linalg.norm(coords[a] - coords[b]))


def _angle(coords: dict[str, np.ndarray], a: str, b: str, c: str) -> float:
    u = np.asarray(coords[a], dtype=float) - np.asarray(coords[b], dtype=float)
    v = np.asarray(coords[c], dtype=float) - np.asarray(coords[b], dtype=float)
    denom = float(np.linalg.norm(u) * np.linalg.norm(v))
    assert denom > 1e-12
    return math.degrees(math.acos(float(np.clip(np.dot(u, v) / denom, -1.0, 1.0))))


def _ring_bonds(coords: dict[str, np.ndarray], ring: tuple[str, ...]) -> list[float]:
    return [
        _distance(coords, ring[i], ring[(i + 1) % len(ring)])
        for i in range(len(ring))
    ]


def _ring_angles(coords: dict[str, np.ndarray], ring: tuple[str, ...]) -> list[float]:
    return [
        _angle(coords, ring[i - 1], ring[i], ring[(i + 1) % len(ring)])
        for i in range(len(ring))
    ]


def _plane_max_deviation(coords: dict[str, np.ndarray], ring: tuple[str, ...]) -> float:
    points = np.array([coords[name] for name in ring], dtype=float)
    centered = points - points.mean(axis=0)
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    normal = vh[-1]
    return float(np.max(np.abs(centered @ normal)))


def _wrap_dihedral(deg: float) -> float:
    return (float(deg) + 180.0) % 360.0 - 180.0


def _check_lys(coords: dict[str, np.ndarray], context: str = "") -> None:
    assert _distance(coords, "CE", "NZ") == pytest.approx(1.469, abs=0.002), context
    assert _angle(coords, "CD", "CE", "NZ") == pytest.approx(109.5, abs=0.2), context
    assert _distance(coords, "CD", "CE") == pytest.approx(1.529, abs=0.002), context


def _check_tyr(coords: dict[str, np.ndarray], context: str = "") -> None:
    assert _distance(coords, "CZ", "CE2") == pytest.approx(1.39, abs=0.005), context
    assert _distance(coords, "CZ", "OH") == pytest.approx(1.36, abs=0.005), context
    for bond in _ring_bonds(coords, TYR_RING):
        assert bond == pytest.approx(1.39, abs=0.005), context
    for angle in _ring_angles(coords, TYR_RING):
        assert angle == pytest.approx(120.0, abs=0.2), context
    assert _plane_max_deviation(coords, TYR_RING) <= 1e-5, context


def _check_trp(coords: dict[str, np.ndarray], context: str = "") -> None:
    closure_5 = _distance(coords, "NE1", "CE2")
    closure_6 = _distance(coords, "CH2", "CZ3")
    assert 1.388 <= closure_6 <= 1.40, (context, closure_6)
    assert closure_5 == pytest.approx(1.38, abs=0.01), (context, closure_5)
    assert _plane_max_deviation(coords, TRP_FIVE_RING) <= 1e-4, context
    assert _plane_max_deviation(coords, TRP_SIX_RING) <= 1e-4, context

    six_bonds = _ring_bonds(coords, TRP_SIX_RING)
    for bond in six_bonds:
        assert bond == pytest.approx(1.39, abs=0.005), context
    six_angles = _ring_angles(coords, TRP_SIX_RING)
    for angle in six_angles:
        assert angle == pytest.approx(120.0, abs=0.5), context

    five_angles = _ring_angles(coords, TRP_FIVE_RING)
    for angle in five_angles:
        assert 104.0 <= angle <= 112.0, (context, angle)
    assert sum(five_angles) == pytest.approx(540.0, abs=0.05), context


def _check_leu(coords: dict[str, np.ndarray], context: str = "") -> None:
    assert _angle(coords, "CA", "CB", "CG") == pytest.approx(109.5, abs=0.2), context
    assert _angle(coords, "CD1", "CG", "CD2") == pytest.approx(109.5, abs=0.2), context
    assert _angle(coords, "CB", "CG", "CD1") == pytest.approx(109.5, abs=0.2), context
    assert _angle(coords, "CB", "CG", "CD2") == pytest.approx(109.5008, abs=0.2), context
    assert _distance(coords, "N", "CD1") > 4.0, context
    assert _distance(coords, "N", "CD2") > 3.4, context


def test_lys_sidechain_geometry_matches_ccd_ideal():
    for letter in ("K", "k"):
        _check_lys(_residue_coords(letter), letter)
    g = geometry("K")
    gd = geometry("k")
    assert isinstance(g, Geometry.LysGeo)
    assert isinstance(gd, Geometry.DLysGeo)
    assert g.CE_NZ_length == gd.CE_NZ_length == 1.469
    assert g.CD_CE_length == gd.CD_CE_length == 1.529
    assert g.CD_CE_NZ_angle == gd.CD_CE_NZ_angle == 109.5


def test_tyr_aromatic_ring_closure_and_planarity():
    for letter in ("Y", "y"):
        _check_tyr(_residue_coords(letter), letter)
    g = geometry("Y")
    gd = geometry("y")
    assert isinstance(g, Geometry.TyrGeo)
    assert isinstance(gd, Geometry.DTyrGeo)
    assert g.CB_CG_CD1_angle == gd.CB_CG_CD1_angle == 120.0
    assert g.CB_CG_CD2_angle == gd.CB_CG_CD2_angle == 120.0
    assert g.CZ_OH_length == gd.CZ_OH_length == 1.36


def test_trp_fused_indole_ring_closure_and_planarity():
    for letter in ("W", "w"):
        _check_trp(_residue_coords(letter), letter)
    g = geometry("W")
    gd = geometry("w")
    assert isinstance(g, Geometry.TrpGeo)
    assert isinstance(gd, Geometry.DTrpGeo)
    assert g.CG_CD1_length == gd.CG_CD1_length == 1.3426
    assert g.CG_CD2_length == gd.CG_CD2_length == 1.4639
    assert g.CD1_NE1_length == gd.CD1_NE1_length == 1.3686


def test_leu_tetrahedral_geometry_and_rotamer_api():
    for letter in ("L", "l"):
        _check_leu(_residue_coords(letter), letter)
    g = geometry("L")
    gd = geometry("l")
    assert isinstance(g, Geometry.LeuGeo)
    assert isinstance(gd, Geometry.DLeuGeo)
    assert g.CA_CB_CG_angle == gd.CA_CB_CG_angle == 109.5
    assert g.CB_CG_CD1_angle == gd.CB_CG_CD1_angle == 109.5
    assert g.CB_CG_CD2_angle == gd.CB_CG_CD2_angle == 109.5008
    assert g.CA_CB_CG_CD1_diangle == 179.9853
    assert gd.CA_CB_CG_CD1_diangle == -179.9853
    assert g.CA_CB_CG_CD2_diangle == -59.9229
    assert gd.CA_CB_CG_CD2_diangle == 59.9229

    delta = -10.0
    g.inputRotamers([-60.0, 179.9853 + delta, -59.9229 + delta])
    assert g.N_CA_CB_CG_diangle == -60.0
    assert g.CA_CB_CG_CD1_diangle == pytest.approx(169.9853)
    assert g.CA_CB_CG_CD2_diangle == pytest.approx(-69.9229)

    with pytest.raises(ValueError, match="share one rotation axis"):
        geometry("L").inputRotamers([-60.0, 180.0, 60.0])

    untouched = geometry("L")
    untouched.inputRotamers([10.0, 20.0])
    assert untouched.N_CA_CB_CG_diangle == -60.1
    assert untouched.CA_CB_CG_CD1_diangle == 179.9853
    assert untouched.CA_CB_CG_CD2_diangle == -59.9229


def test_corrected_geometries_have_exact_d_l_mirrors():
    for l_key, d_key in (("K", "k"), ("L", "l"), ("Y", "y"), ("W", "w")):
        coords_l = _residue_coords(l_key)
        coords_d = _residue_coords(d_key)
        assert set(coords_l) == set(coords_d)
        for name in coords_l:
            mirrored = np.array([coords_l[name][0], coords_l[name][1], -coords_l[name][2]])
            error = float(np.linalg.norm(coords_d[name] - mirrored))
            assert error <= 1e-5, f"{l_key}/{d_key}:{name} mirror error {error:.3e}"

    for l_key, d_key in (("K", "k"), ("L", "l"), ("Y", "y"), ("W", "w")):
        g_l = geometry(l_key)
        g_d = geometry(d_key)
        assert g_d.residue_name == l_key.lower()
        for attr, value_l in g_l.__dict__.items():
            if attr == "residue_name":
                continue
            assert attr in g_d.__dict__, f"{d_key} missing attribute {attr}"
            value_d = g_d.__dict__[attr]
            if attr.endswith("_length") or attr.endswith("_angle"):
                assert value_d == pytest.approx(value_l, abs=1e-12), f"{l_key}/{d_key}:{attr}"
            elif attr.endswith("_diangle") or attr in {"phi", "psi_im1", "omega"}:
                assert _wrap_dihedral(value_d) == pytest.approx(
                    _wrap_dihedral(-value_l), abs=1e-6
                ), f"{l_key}/{d_key}:{attr}"


def test_all_20_l_parent_ring_closures_and_planarity():
    ring_specs = {
        "F": (TYR_RING,),
        "Y": (TYR_RING,),
        "W": (TRP_FIVE_RING, TRP_SIX_RING),
        "H": (HIS_RING,),
        "P": (PRO_RING,),
    }
    for letter in L_KEYS:
        coords = _residue_coords(letter)
        assert all(np.all(np.isfinite(coord)) for coord in coords.values()), letter
        names = list(coords)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                assert _distance(coords, names[i], names[j]) >= 0.6, (
                    letter,
                    names[i],
                    names[j],
                )
        for ring in ring_specs.get(letter, ()):
            bonds = _ring_bonds(coords, ring)
            angles = _ring_angles(coords, ring)
            assert all(1.2 <= bond <= 1.6 for bond in bonds), (letter, ring, bonds)
            if letter in "FYWH":
                assert _plane_max_deviation(coords, ring) <= 1e-4, (letter, ring)
            if letter in "FY":
                assert all(bond == pytest.approx(1.39, abs=0.01) for bond in bonds)
                assert all(angle == pytest.approx(120.0, abs=0.5) for angle in angles)
            elif letter == "W":
                if ring == TRP_SIX_RING:
                    assert all(bond == pytest.approx(1.39, abs=0.01) for bond in bonds)
                    assert all(angle == pytest.approx(120.0, abs=0.5) for angle in angles)
                else:
                    assert all(104.0 <= angle <= 112.0 for angle in angles)
                    assert sum(angles) == pytest.approx(540.0, abs=0.05)
                    assert 1.35 <= _distance(coords, "NE1", "CE2") <= 1.40
            elif letter == "H":
                assert all(1.30 <= bond <= 1.42 for bond in bonds)
                assert all(104.0 <= angle <= 113.0 for angle in angles)
                assert sum(angles) == pytest.approx(540.0, abs=0.05)
            elif letter == "P":
                # Proline is a saturated five-membered ring and stays puckered.
                assert _plane_max_deviation(coords, PRO_RING) > 0.05


@pytest.fixture(scope="module")
def catalog() -> dict:
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def _spec_map(parent: dict) -> dict[str, dict]:
    return {spec["name"]: spec for spec in parent["sidechain_atoms"]}


def test_library_parent_specs_embed_corrected_geometry(catalog):
    parents = catalog["parents"]
    for key in ("K", "k"):
        specs = _spec_map(parents[key])
        assert specs["NZ"]["length"] == pytest.approx(1.469, abs=1e-6)
        assert specs["CE"]["length"] == pytest.approx(1.529, abs=1e-6)
        assert specs["NZ"]["angle"] == pytest.approx(109.5, abs=1e-6)
    for key in ("Y", "y"):
        specs = _spec_map(parents[key])
        assert specs["CD1"]["angle"] == pytest.approx(120.0, abs=1e-6)
        assert specs["CD2"]["angle"] == pytest.approx(120.0, abs=1e-6)
        assert specs["OH"]["length"] == pytest.approx(1.36, abs=1e-6)
    for key in ("W", "w"):
        specs = _spec_map(parents[key])
        expected = {
            "CD1": (1.3426, 126.50),
            "CD2": (1.4639, 126.51),
            "NE1": (1.3686, 109.93),
            "CE2": (1.39, 106.08),
            "CE3": (1.39, 133.92),
            "CZ2": (1.39, 120.0),
            "CZ3": (1.39, 120.0),
            "CH2": (1.39, 120.0),
        }
        for atom_name, (length, angle) in expected.items():
            assert specs[atom_name]["length"] == pytest.approx(length, abs=1e-6)
            assert specs[atom_name]["angle"] == pytest.approx(angle, abs=1e-6)
    for key in ("L", "l"):
        specs = _spec_map(parents[key])
        sign = 1.0 if key == "L" else -1.0
        assert specs["CG"]["angle"] == pytest.approx(109.5, abs=1e-6)
        assert specs["CD1"]["angle"] == pytest.approx(109.5, abs=1e-6)
        assert specs["CD2"]["angle"] == pytest.approx(109.5008, abs=1e-6)
        assert specs["CD1"]["dihedral"] == pytest.approx(sign * 179.9853, abs=1e-6)
        assert specs["CD2"]["dihedral"] == pytest.approx(sign * -59.9229, abs=1e-6)

    for key in ("K:acetylation", "K:methylation"):
        notes = catalog["products"][key]["provenance"]["notes"].lower()
        assert "parent" in notes and "retained" in notes
        assert "1.469" in notes and "1.529" in notes and "109.5" in notes


def _build_product_coords(catalog: dict, product: dict) -> dict[str, np.ndarray]:
    parent_coords = _residue_coords(product["parent"])
    coords = {name: parent_coords[name].copy() for name in BACKBONE_NAMES}
    atoms = {name: _RefAtom(coords[name]) for name in BACKBONE_NAMES}
    for spec in product["atoms"]:
        refs = spec["refs"]
        assert all(ref in atoms for ref in refs)
        new_coord = calculateCoordinates(
            atoms[refs[0]],
            atoms[refs[1]],
            atoms[refs[2]],
            float(spec["length"]),
            float(spec["angle"]),
            float(spec["dihedral"]),
        )
        new_coord = np.asarray(new_coord, dtype=float)
        coords[spec["name"]] = new_coord
        atoms[spec["name"]] = _RefAtom(new_coord)
    return coords


def test_affected_products_inherit_corrected_geometry(catalog):
    products = catalog["products"]
    parents = catalog["parents"]
    counts: dict[str, int] = {}
    l_coords: dict[str, dict[str, np.ndarray]] = {}
    d_coords: dict[str, dict[str, np.ndarray]] = {}

    for key, product in products.items():
        parent_upper = product["parent"].upper()
        if parent_upper not in AFFECTED_PARENT_COUNTS:
            continue
        if product["equivalent_to"] is not None:
            continue
        counts[parent_upper] = counts.get(parent_upper, 0) + 1
        parent_specs = _spec_map(parents[product["parent"]])
        product_specs = {spec["name"]: spec for spec in product["atoms"]}
        assert set(parent_specs) <= set(product_specs)
        for name, parent_spec in parent_specs.items():
            assert product_specs[name] == parent_spec, f"{key}:{name} parent spec changed"
        coords = _build_product_coords(catalog, product)
        if parent_upper == "K":
            _check_lys(coords, key)
        elif parent_upper == "Y":
            _check_tyr(coords, key)
        elif parent_upper == "W":
            _check_trp(coords, key)
        elif parent_upper == "L":
            _check_leu(coords, key)
        if product["chirality"] == "L":
            l_coords[key] = coords
        else:
            d_coords[key] = coords

    assert counts == AFFECTED_PARENT_COUNTS

    pairs = 0
    for key_l, coords_l in l_coords.items():
        product_l = products[key_l]
        key_d = f"{product_l['parent'].lower()}:{product_l['method']}"
        assert key_d in d_coords, key_d
        coords_d = d_coords[key_d]
        assert set(coords_l) == set(coords_d)
        for name in coords_l:
            mirrored = np.array(
                [coords_l[name][0], coords_l[name][1], -coords_l[name][2]]
            )
            error = float(np.linalg.norm(coords_d[name] - mirrored))
            assert error <= 1e-5, f"{key_l}/{key_d}:{name} mirror error {error:.3e}"
        pairs += 1
    assert pairs == 50
