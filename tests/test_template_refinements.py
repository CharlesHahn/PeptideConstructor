"""Regression tests for refined template product geometry.

These tests cover the localized Asp/Glu O-linked carboxyl geometry, the
malonyl terminal-carboxyl torsion, template anchor torsion/angle choices,
Met sulfonium geometry, and the twisted Tyr nitro group.  All checks rebuild
coordinates from the JSON AtomSpecs and the standard builder.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import Vector

from PeptideConstructor import PeptideBuilder


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
BACKBONE_NAMES = ("N", "CA", "C", "O")

PARENT_RING_BONDS = {
    "F": [("CG", "CD1"), ("CD1", "CE1"), ("CE1", "CZ"), ("CZ", "CE2"), ("CE2", "CD2"), ("CD2", "CG")],
    "Y": [("CG", "CD1"), ("CD1", "CE1"), ("CE1", "CZ"), ("CZ", "CE2"), ("CE2", "CD2"), ("CD2", "CG")],
    "H": [("CG", "ND1"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2"), ("CD2", "CG")],
    "W": [
        ("CG", "CD1"), ("CD1", "NE1"), ("NE1", "CE2"), ("CE2", "CD2"), ("CD2", "CG"),
        ("CE2", "CZ2"), ("CZ2", "CH2"), ("CH2", "CZ3"), ("CZ3", "CE3"), ("CE3", "CD2"),
    ],
    "P": [("N", "CA"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "N")],
}


@pytest.fixture(scope="module")
def catalog() -> dict:
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


class _RefAtom:
    def __init__(self, coord) -> None:
        self._vector = Vector(float(coord[0]), float(coord[1]), float(coord[2]))

    def get_vector(self):
        return self._vector


def _rebuild(parent_key: str, specs: list) -> dict:
    structure = PeptideBuilder.initialize_res(parent_key)
    residue = list(list(structure[0])[0])[0]
    coords = {
        atom.get_name(): np.array(atom.get_coord(), dtype=float)
        for atom in residue
        if atom.get_name() in BACKBONE_NAMES
    }
    atoms = {name: _RefAtom(coord) for name, coord in coords.items()}
    for spec in specs:
        refs = spec["refs"]
        new_coord = PeptideBuilder.calculateCoordinates(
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


def _angle(a, b, c) -> float:
    u = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    v = np.asarray(c, dtype=float) - np.asarray(b, dtype=float)
    return math.degrees(
        math.acos(float(np.clip(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)), -1.0, 1.0)))
    )


def _distance(coords: dict, a: str, b: str) -> float:
    return float(np.linalg.norm(coords[a] - coords[b]))


def _plane_max_deviation(points: list, tol: float = 1e-4) -> None:
    array = np.asarray(points, dtype=float)
    centered = array - array.mean(axis=0)
    assert float(np.linalg.svd(centered, compute_uv=False)[-1]) <= tol


def _nonbonded_entries(catalog: dict, product: dict, coords: dict) -> list:
    """Return (distance, atom_a, atom_b) for non-1-2/1-3 heavy-atom pairs."""
    parent_upper = product["parent"].upper()
    adjacency: dict[str, set] = {}

    def add_bond(a: str, b: str) -> None:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)

    for a, b in (("N", "CA"), ("CA", "C"), ("C", "O")):
        add_bond(a, b)
    for spec in product["atoms"]:
        add_bond(spec["name"], spec["refs"][2])
    for a, b in PARENT_RING_BONDS.get(parent_upper, []):
        add_bond(a, b)
    if product["method"] == "benzylation":
        add_bond("C2", "C7")

    return _entries_from_adjacency(coords, adjacency)


def _entries_from_adjacency(coords: dict, adjacency: dict) -> list:
    names = list(coords)

    def graph_distances(start: str) -> dict[str, int]:
        distances = {start: 0}
        frontier = [start]
        while frontier:
            next_frontier = []
            for node in frontier:
                for neighbor in adjacency.get(node, ()):
                    if neighbor not in distances:
                        distances[neighbor] = distances[node] + 1
                        next_frontier.append(neighbor)
            frontier = next_frontier
        return distances

    distance_maps = {name: graph_distances(name) for name in names}
    entries = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if distance_maps[a].get(b, 99) <= 2:
                continue
            entries.append((float(np.linalg.norm(coords[a] - coords[b])), a, b))
    return entries


def _product_contacts(catalog: dict, product: dict, coords: dict, cutoff: float = 2.5) -> list:
    entries = _nonbonded_entries(catalog, product, coords)
    contacts = [(dist, a, b) for dist, a, b in entries if dist < cutoff]
    return sorted(contacts)


def _specs_by_name(record: dict) -> dict:
    specs = record["atoms"] if "atoms" in record else record["sidechain_atoms"]
    return {spec["name"]: spec for spec in specs}


@pytest.mark.parametrize("parent_key", ["D", "E", "d", "e"])
@pytest.mark.parametrize("method", ["methylation", "ethylation", "phosphorylation", "sulfation"])
def test_asp_glu_o_linked_carboxyl_localization(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    parent = catalog["parents"][parent_key]
    specs = _specs_by_name(product)
    parent_specs = _specs_by_name(parent)
    coords = _rebuild(parent_key, product["atoms"])

    if parent_key.upper() == "D":
        carbonyl_o, ester_o, carboxyl_c = "OD1", "OD2", "CG"
        attached_new = product["site"]  # OD2
    else:
        carbonyl_o, ester_o, carboxyl_c = "OE1", "OE2", "CD"
        attached_new = product["site"]  # OE2

    assert product["provenance"]["mode"] == "template"
    assert "localizes the product carboxyl group" in product["provenance"]["notes"]
    assert specs[carbonyl_o]["length"] == pytest.approx(1.23, abs=1e-9)
    assert specs[ester_o]["length"] == pytest.approx(1.35, abs=1e-9)
    assert specs[carbonyl_o]["angle"] == pytest.approx(125.0, abs=1e-9)
    assert specs[ester_o]["angle"] == pytest.approx(112.0, abs=1e-9)
    # Refs, elements and dihedrals of the localized parent atoms are preserved.
    for atom_name in (carbonyl_o, ester_o):
        assert specs[atom_name]["refs"] == parent_specs[atom_name]["refs"]
        assert specs[atom_name]["element"] == parent_specs[atom_name]["element"]
        assert specs[atom_name]["dihedral"] == parent_specs[atom_name]["dihedral"]
    assert _distance(coords, carboxyl_c, carbonyl_o) == pytest.approx(1.23, abs=1e-3)
    assert _distance(coords, carboxyl_c, ester_o) == pytest.approx(1.35, abs=1e-3)
    assert _angle(coords[carbonyl_o], coords[carboxyl_c], coords[ester_o]) == pytest.approx(
        123.0, abs=1e-2
    )
    # Carboxyl group is planar (sum of the three angles at the sp2 carbon is 360).
    neighbor = "CB" if parent_key.upper() == "D" else "CG"
    assert _angle(coords[neighbor], coords[carboxyl_c], coords[carbonyl_o]) == pytest.approx(
        125.0, abs=1e-2
    )
    assert _angle(coords[neighbor], coords[carboxyl_c], coords[ester_o]) == pytest.approx(
        112.0, abs=1e-2
    )
    _plane_max_deviation(
        [coords[neighbor], coords[carbonyl_o], coords[ester_o], coords[carboxyl_c]]
    )
    # The first new atom is still attached to the localized substituted O.
    first_new = next(s for s in product["atoms"] if s["name"] not in parent_specs)
    assert first_new["refs"][2] == attached_new
    assert _distance(coords, attached_new, first_new["name"]) == pytest.approx(
        first_new["length"], abs=1e-3
    )
    assert _angle(coords[carboxyl_c], coords[attached_new], coords[first_new["name"]]) == (
        pytest.approx(first_new["angle"], abs=1e-2)
    )
    contacts = _product_contacts(catalog, product, coords)
    assert contacts == []


def test_standard_asp_glu_parent_and_other_products_unchanged(catalog):
    for parent_key, oxygen_names, carbon in (
        ("D", ("OD1", "OD2"), "CG"),
        ("d", ("OD1", "OD2"), "CG"),
        ("E", ("OE1", "OE2"), "CD"),
        ("e", ("OE1", "OE2"), "CD"),
    ):
        parent_specs = _specs_by_name(catalog["parents"][parent_key])
        for oxygen in oxygen_names:
            assert parent_specs[oxygen]["length"] == pytest.approx(1.25, abs=1e-9)
        builder_coords = _rebuild(parent_key, catalog["parents"][parent_key]["sidechain_atoms"])
        for oxygen in oxygen_names:
            assert _distance(builder_coords, carbon, oxygen) == pytest.approx(1.25, abs=1e-3)
    # Non-O-linked products keep the unmodified carboxylate parent specs.
    for key in ("D:hydroxylation", "E:fluorination"):
        product = catalog["products"][key]
        parent_specs = _specs_by_name(catalog["parents"][product["parent"]])
        product_specs = _specs_by_name(product)
        for oxygen in (n for n in parent_specs if n.startswith(("OD", "OE"))):
            assert product_specs[oxygen] == parent_specs[oxygen]


@pytest.mark.parametrize("parent_key", list("STYKHWNQC"))
def test_malonyl_terminal_carboxyl_rotation_and_clearance(catalog, parent_key):
    for product_parent in (parent_key, parent_key.lower()):
        key = f"{product_parent}:malonylation"
        product = catalog["products"][key]
        specs = _specs_by_name(product)
        coords = _rebuild(product_parent, product["atoms"])
        l_side = product["chirality"] == "L"
        assert specs["O2"]["dihedral"] == pytest.approx(90.0 if l_side else -90.0, abs=1e-6)
        assert specs["O3"]["dihedral"] == pytest.approx(-90.0 if l_side else 90.0, abs=1e-6)
        assert specs["O1"]["length"] == pytest.approx(1.22, abs=1e-9)
        assert specs["C1"]["length"] == pytest.approx(1.35 if product_parent.upper() != "C" else 1.78, abs=1e-9)
        for atom_name in ("C2", "C3"):
            assert specs[atom_name]["length"] == pytest.approx(1.52, abs=1e-9)
        for oxygen in ("O2", "O3"):
            assert specs[oxygen]["length"] == pytest.approx(1.25, abs=1e-9)
        assert _distance(coords, "O1", "O2") >= 2.6
        assert _distance(coords, "O1", "O3") >= 2.6
        assert _distance(coords, "C1", "O1") == pytest.approx(1.22, abs=1e-3)
        assert _distance(coords, "C2", "C3") == pytest.approx(1.52, abs=1e-3)
        assert _distance(coords, "C3", "O2") == pytest.approx(1.25, abs=1e-3)
        assert _distance(coords, "C3", "O3") == pytest.approx(1.25, abs=1e-3)
        # Carbonyl (anchor, C1, O1, C2) and terminal carboxyl (C2, C3, O2, O3)
        # groups are planar.
        _plane_max_deviation([coords["C1"], coords["O1"], coords["C2"], coords["C3"]])
        _plane_max_deviation([coords["C2"], coords["C3"], coords["O2"], coords["O3"]])
        assert _angle(coords["C2"], coords["C3"], coords["O2"]) == pytest.approx(120.0, abs=1e-2)
        assert _angle(coords["C2"], coords["C3"], coords["O3"]) == pytest.approx(120.0, abs=1e-2)
        assert _angle(coords["O2"], coords["C3"], coords["O3"]) == pytest.approx(120.0, abs=1e-2)
        contacts = _product_contacts(catalog, product, coords, cutoff=2.5)
        assert contacts == []
        assert "O2/O3 dihedrals relative to C1-C2-C3 are 90.0/-90.0 deg" in (
            product["provenance"]["notes"]
        )


def test_other_template_torsion_and_angle_refinements(catalog):
    def check_clearance(key: str) -> dict:
        product = catalog["products"][key]
        coords = _rebuild(product["parent"], product["atoms"])
        contacts = _product_contacts(catalog, product, coords, cutoff=2.5)
        assert contacts == [], (key, contacts)
        return coords

    # Tyr OH acyl/malonyl: anchor torsion 90 deg and flipped O1/C2(or N1).
    for method in ("formylation", "acetylation", "carbamoylation", "malonylation"):
        for parent_key in ("Y", "y"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs_by_name(product)
            l_side = product["chirality"] == "L"
            assert specs["C1"]["dihedral"] == pytest.approx(90.0 if l_side else -90.0, abs=1e-6)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            partner = "C2" if method in {"acetylation", "malonylation"} else "N1"
            if method != "formylation":
                assert specs[partner]["dihedral"] == pytest.approx(0.0, abs=1e-6)
            coords = check_clearance(key)
            assert _distance(coords, "O1", "CE2") >= 2.5
            assert "Tyr OH" in product["provenance"]["notes"]

    # His ND1 benzyl/carboxymethyl: C1-C2 torsion 120 deg.
    for method in ("benzylation", "carboxymethylation"):
        for parent_key in ("H", "h"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs_by_name(product)
            l_side = product["chirality"] == "L"
            assert specs["C2"]["dihedral"] == pytest.approx(120.0 if l_side else -120.0, abs=1e-6)
            coords = check_clearance(key)
            if method == "benzylation":
                assert _distance(coords, "C3", "CE1") >= 2.5
            else:
                assert _distance(coords, "O1", "CE1") >= 2.5
            assert "His ND1" in product["provenance"]["notes"]

    # Lys NZ template acyl products: anchor angle 120 deg, O1 at 180 deg.
    for method in ("formylation", "carbamoylation", "malonylation"):
        for parent_key in ("K", "k"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs_by_name(product)
            assert specs["C1"]["angle"] == pytest.approx(120.0, abs=1e-9)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            coords = check_clearance(key)
            assert _distance(coords, "O1", "CE") >= 2.5

    # Asn/Gln imide acyl products: anchor C-N-C angle 130 deg, O1 at 180 deg.
    for parent_key in ("N", "Q", "n", "q"):
        for method in ("formylation", "acetylation", "carbamoylation", "malonylation"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs_by_name(product)
            assert specs["C1"]["angle"] == pytest.approx(130.0, abs=1e-9)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            coords = check_clearance(key)
            parent_oxygen = "OD1" if parent_key.upper() == "N" else "OE1"
            assert _distance(coords, "O1", parent_oxygen) >= 2.5

    # Arg NH1 acyl products: anchor angle 132 deg, O1 at 180 deg.
    for parent_key in ("R", "r"):
        for method in ("formylation", "acetylation", "carbamoylation"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs_by_name(product)
            assert specs["C1"]["angle"] == pytest.approx(132.0, abs=1e-9)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            coords = check_clearance(key)
            assert _distance(coords, "O1", "NH2") >= 2.5


@pytest.mark.parametrize("parent_key", ["M", "m"])
@pytest.mark.parametrize("method", ["methylation", "ethylation"])
def test_met_sulfonium_geometry(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    coords = _rebuild(parent_key, product["atoms"])
    cg_sd_ce = _angle(coords["CG"], coords["SD"], coords["CE"])
    cg_sd_c1 = _angle(coords["CG"], coords["SD"], coords["C1"])
    ce_sd_c1 = _angle(coords["CE"], coords["SD"], coords["C1"])
    assert cg_sd_ce == pytest.approx(100.61, abs=0.02)
    assert cg_sd_c1 == pytest.approx(104.0, abs=0.05)
    assert ce_sd_c1 == pytest.approx(106.36, abs=0.05)
    assert 100.0 <= ce_sd_c1 <= 109.5
    assert _distance(coords, "SD", "C1") == pytest.approx(1.82, abs=1e-3)
    assert _distance(coords, "SD", "CE") == pytest.approx(1.79, abs=1e-3)
    contacts = _product_contacts(catalog, product, coords, cutoff=2.5)
    assert contacts == []
    assert "106.36" in product["provenance"]["notes"]


def test_tyr_nitration_nitro_twist_and_local_planarity(catalog):
    for parent_key, method in (
        ("F", "nitration"), ("f", "nitration"), ("Y", "nitration"), ("y", "nitration"),
        ("W", "nitration"), ("w", "nitration"), ("H", "nitration"), ("h", "nitration"),
    ):
        product = catalog["products"][f"{parent_key}:{method}"]
        coords = _rebuild(parent_key, product["atoms"])
        specs = _specs_by_name(product)
        site = product["site"]
        assert specs["N1"]["length"] == pytest.approx(1.47, abs=1e-9)
        assert specs["O1"]["length"] == pytest.approx(1.22, abs=1e-9)
        assert specs["O2"]["length"] == pytest.approx(1.22, abs=1e-9)
        assert _angle(coords["O1"], coords["N1"], coords["O2"]) == pytest.approx(124.0, abs=0.05)
        assert _angle(coords[site], coords["N1"], coords["O1"]) == pytest.approx(118.0, abs=0.05)
        assert _angle(coords[site], coords["N1"], coords["O2"]) == pytest.approx(118.0, abs=0.05)
        _plane_max_deviation(
            [coords["N1"], coords["O1"], coords["O2"], coords[site]]
        )
        refs = specs["N1"]["refs"]
        ring_normal = np.cross(coords[refs[1]] - coords[refs[0]], coords[site] - coords[refs[1]])
        nitro_normal = np.cross(coords["O1"] - coords["N1"], coords["O2"] - coords["N1"])
        ring_normal = ring_normal / np.linalg.norm(ring_normal)
        nitro_normal = nitro_normal / np.linalg.norm(nitro_normal)
        twist = math.degrees(math.acos(min(1.0, abs(float(np.dot(ring_normal, nitro_normal))))))
        if parent_key.upper() == "Y":
            assert twist == pytest.approx(45.0, abs=0.1)
            assert _distance(coords, "O1", "OH") >= 2.6
            assert "twisted 45.0 deg" in product["provenance"]["notes"]
        else:
            assert twist == pytest.approx(0.0, abs=0.1)


def test_global_nonbonded_heavy_atom_contacts(catalog):
    """All nonbonded heavy-atom contacts are >= 2.5 A after the Leu fix."""
    global_min = float("inf")
    min_modified = float("inf")
    residual = []
    localized_atoms = {"OD1", "OD2", "OE1", "OE2"}
    for key, product in catalog["products"].items():
        if product["equivalent_to"] is not None:
            continue
        coords = _rebuild(product["parent"], product["atoms"])
        parent_names = {
            s["name"] for s in catalog["parents"][product["parent"]]["sidechain_atoms"]
        }
        new_names = {s["name"] for s in product["atoms"]} - parent_names
        modified_names = set(new_names)
        if product["parent"].upper() in {"D", "E"} and product["method"] in {
            "methylation", "ethylation", "phosphorylation", "sulfation"
        }:
            modified_names |= localized_atoms
        for dist, a, b in _nonbonded_entries(catalog, product, coords):
            global_min = min(global_min, dist)
            if a in modified_names or b in modified_names:
                min_modified = min(min_modified, dist)
            if dist < 2.5:
                residual.append((key, dist, a, b))
    assert min_modified >= 2.5
    # The former parent-inherited Leu N...CD2 contact is relieved to
    # ~3.50 A, so no nonbonded contact remains below 2.5 A.  The global
    # minimum is now the CCD-reference Y:sulfation CZ...O2 1-4 contact.
    assert global_min == pytest.approx(2.6237, abs=1e-3)
    assert residual == []
