"""Second-round regression tests for template product geometry refinements.

These tests cover the second template refinement pass: planar s-trans
Ser/Thr O-acyl esters, 90 deg twisted His/Trp N-acyl groups, widened
Tyr/imide/acylguanidine anchor angles, sulfate rotation about the Arg
NH1-S1 bond, carboxymethyl terminal-carboxyl rotation, the alternate
Asp/Asn/Glu CB epimer for C-H substitution, and the remaining nonbonded
contacts across all 390 catalog products.

All coordinates are rebuilt from the JSON AtomSpecs and the standard
``PeptideConstructor.PeptideBuilder``; graph-based contact definitions
exclude 1-2 and 1-3 pairs (and therefore also 1-4 nonbonded pairs are
included, matching the first-round contact definition).
"""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import Vector

from PeptideConstructor import PeptideBuilder


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
SCRIPT_PATH = ROOT / "scripts" / "build_residue_library.py"
BACKBONE_NAMES = ("N", "CA", "C", "O")

CH_METHODS = ("hydroxylation", "fluorination", "chlorination", "bromination", "iodination")
ACYL_METHODS = ("formylation", "acetylation", "carbamoylation", "malonylation")
CARBOXYMETHYL_PARENTS = tuple("STYKHWNQRC") + tuple("stykhwnqrc")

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

CCD_PRODUCT_REFERENCES = {
    "S:phosphorylation": "SEP", "s:phosphorylation": "SEP",
    "T:phosphorylation": "TPO", "t:phosphorylation": "TPO",
    "Y:phosphorylation": "PTR", "y:phosphorylation": "PTR",
    "Y:sulfation": "TYS", "y:sulfation": "TYS",
    "K:acetylation": "ALY", "k:acetylation": "ALY",
    "K:methylation": "MLY", "k:methylation": "MLY",
    "C:oxidation": "CSO", "c:oxidation": "CSO",
    "R:citrullination": "CIR", "r:citrullination": "CIR",
}

CCD_LABEL_TO_PRODUCT_ATOM = {
    "P": "P1",
    "O1P": "O1", "O2P": "O2", "O3P": "O3",
    "S": "S1", "O1": "O1", "O2": "O2", "O3": "O3",
    "CH": "C1", "OH": "O1", "CH3": "C2",
    "CH1": "C1",
    "OD": "O1",
    "O7": "O1",
}

# CIR N8 maps to the retained parent Arg NH2 atom (not a new atom); the
# product note records that mapping while the parent NH2 spec is retained.
CCD_RETAINED_PARENT_ATOMS = {("CIR", "N8"): "NH2"}


@pytest.fixture(scope="module")
def catalog() -> dict:
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def generator_module():
    spec = importlib.util.spec_from_file_location("_build_residue_library_refinement2", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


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


def _adjacency(product: dict) -> dict:
    adjacency: dict[str, set] = {}

    def add_bond(a: str, b: str) -> None:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)

    for a, b in (("N", "CA"), ("CA", "C"), ("C", "O")):
        add_bond(a, b)
    for spec in product["atoms"]:
        add_bond(spec["name"], spec["refs"][2])
    for a, b in PARENT_RING_BONDS.get(product["parent"].upper(), []):
        add_bond(a, b)
    if product["method"] == "benzylation":
        add_bond("C2", "C7")
    return adjacency


def _graph_distances(adjacency: dict, start: str) -> dict:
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


def _nonbonded_contacts(product: dict, coords: dict) -> list:
    """Return sorted (distance, atom_a, atom_b, graph_distance) entries.

    Pairs separated by one or two bonds (1-2 and 1-3) are excluded; 1-4
    (graph distance 3, e.g. CB...O1 in an ester) and longer pairs are kept.
    """
    adjacency = _adjacency(product)
    names = list(coords)
    distance_maps = {name: _graph_distances(adjacency, name) for name in names}
    entries = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            graph_distance = distance_maps[a].get(b, 99)
            if graph_distance <= 2:
                continue
            entries.append((float(np.linalg.norm(coords[a] - coords[b])), a, b, graph_distance))
    return sorted(entries)


def _pair(a: str, b: str) -> tuple:
    return tuple(sorted((a, b)))


def _new_atom_names(catalog: dict, product: dict) -> set:
    parent_names = {
        spec["name"] for spec in catalog["parents"][product["parent"]]["sidechain_atoms"]
    }
    return {spec["name"] for spec in product["atoms"]} - parent_names


def _modified_atom_names(catalog: dict, product: dict) -> set:
    modified = set(_new_atom_names(catalog, product))
    if product["parent"].upper() in {"D", "E"} and product["method"] in {
        "methylation", "ethylation", "phosphorylation", "sulfation"
    }:
        modified |= {"OD1", "OD2"} if product["parent"].upper() == "D" else {"OE1", "OE2"}
    return modified


def _specs(product: dict) -> dict:
    return {spec["name"]: spec for spec in product["atoms"]}


def _new_atom_contacts(product: dict, coords: dict, new_names: set) -> list:
    return [
        distance
        for distance, a, b, _ in _nonbonded_contacts(product, coords)
        if a in new_names or b in new_names
    ]


@pytest.fixture(scope="module")
def all_product_contacts(catalog):
    result = {}
    for key, product in catalog["products"].items():
        if product["equivalent_to"] is not None:
            continue
        coords = _rebuild(product["parent"], product["atoms"])
        result[key] = (coords, _nonbonded_contacts(product, coords))
    return result


# ---------------------------------------------------------------------------
# Second-round template refinements
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("parent_key", ["S", "T", "s", "t"])
@pytest.mark.parametrize("method", ACYL_METHODS)
def test_ser_thr_o_acyl_s_trans_geometry(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    parent_upper = parent_key.upper()
    anchor = "OG" if parent_upper == "S" else "OG1"
    specs = _specs(product)
    coords = _rebuild(product["parent"], product["atoms"])

    assert product["provenance"]["mode"] == "template"
    assert specs["C1"]["angle"] == pytest.approx(118.0, abs=1e-9)
    assert specs["C1"]["length"] == pytest.approx(1.35, abs=1e-9)
    assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
    if method != "formylation":
        partner = "C2" if method in {"acetylation", "malonylation"} else "N1"
        assert specs[partner]["dihedral"] == pytest.approx(0.0, abs=1e-6)
        _plane_max_deviation([coords[anchor], coords["C1"], coords["O1"], coords[partner]])
        assert _angle(coords["O1"], coords["C1"], coords[partner]) == pytest.approx(120.0, abs=1e-2)
        new_names = {"C1", "O1", partner}
    else:
        new_names = {"C1", "O1"}

    assert _distance(coords, "C1", "O1") == pytest.approx(1.22, abs=1e-3)
    # The former CB...O1 / Thr CG2...O1 contacts are relieved.
    assert _distance(coords, "CB", "O1") >= 3.4
    if parent_upper == "T":
        assert _distance(coords, "CG2", "O1") >= 3.9

    contacts = _new_atom_contacts(product, coords, new_names)
    assert contacts
    if method == "carbamoylation":
        assert min(contacts) >= 2.6
        expected = 2.6821 if parent_upper == "S" else 2.6886
        assert _distance(coords, "CB", "N1") == pytest.approx(expected, abs=5e-3)
    else:
        assert min(contacts) >= 2.7
    notes = product["provenance"]["notes"]
    assert "118.0 deg" in notes
    assert "s-trans" in notes


@pytest.mark.parametrize("parent_key", ["H", "W", "h", "w"])
@pytest.mark.parametrize("method", ACYL_METHODS)
def test_his_trp_n_acyl_twist(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    parent_upper = parent_key.upper()
    specs = _specs(product)
    coords = _rebuild(product["parent"], product["atoms"])
    l_side = product["chirality"] == "L"
    anchor = specs["C1"]["refs"][2]
    site = product["site"]

    assert product["provenance"]["mode"] == "template"
    assert specs["O1"]["dihedral"] == pytest.approx(90.0 if l_side else -90.0, abs=1e-6)
    if method != "formylation":
        partner = "C2" if method in {"acetylation", "malonylation"} else "N1"
        assert specs[partner]["dihedral"] == pytest.approx(-90.0 if l_side else 90.0, abs=1e-6)
        _plane_max_deviation([coords[anchor], coords["C1"], coords["O1"], coords[partner]])
        assert _angle(coords["O1"], coords["C1"], coords[partner]) == pytest.approx(120.0, abs=1e-2)
        new_names = {"C1", "O1", partner}
    else:
        new_names = {"C1", "O1"}

    assert _distance(coords, "C1", "O1") == pytest.approx(1.22, abs=1e-3)
    contacts = _new_atom_contacts(product, coords, new_names)
    assert contacts and min(contacts) >= 2.7
    if parent_upper == "H":
        assert _distance(coords, "CB", "O1") >= 3.4
        assert _distance(coords, "CG", "O1") >= 3.0
    else:
        assert _distance(coords, "CD1", "O1") >= 3.0
        assert _distance(coords, "CE2", "O1") >= 3.0
    notes = product["provenance"]["notes"]
    assert "twisted 90.0 deg" in notes
    assert (f"His {site}" if parent_upper == "H" else f"Trp {site}") in notes


@pytest.mark.parametrize("parent_key", ["Y", "y"])
@pytest.mark.parametrize("method", ACYL_METHODS)
def test_tyr_oh_acyl_anchor_geometry(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    specs = _specs(product)
    coords = _rebuild(product["parent"], product["atoms"])
    l_side = product["chirality"] == "L"

    assert product["provenance"]["mode"] == "template"
    assert specs["C1"]["angle"] == pytest.approx(121.0, abs=1e-9)
    assert specs["C1"]["dihedral"] == pytest.approx(90.0 if l_side else -90.0, abs=1e-6)
    assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
    if method != "formylation":
        partner = "C2" if method in {"acetylation", "malonylation"} else "N1"
        assert specs[partner]["dihedral"] == pytest.approx(0.0, abs=1e-6)
        _plane_max_deviation([coords["OH"], coords["C1"], coords["O1"], coords[partner]])
        assert _angle(coords["O1"], coords["C1"], coords[partner]) == pytest.approx(120.0, abs=1e-2)
        new_names = {"C1", "O1", partner}
    else:
        new_names = {"C1", "O1"}

    assert _distance(coords, "O1", "CE2") >= 3.0
    contacts = _new_atom_contacts(product, coords, new_names)
    assert contacts and min(contacts) >= 2.7
    notes = product["provenance"]["notes"]
    assert "Tyr OH" in notes
    assert "121.0 deg" in notes


def test_imide_acyl_anchor_angle(catalog):
    for parent_key in ("N", "Q", "n", "q"):
        parent_upper = parent_key.upper()
        parent_oxygen = "OD1" if parent_upper == "N" else "OE1"
        for method in ACYL_METHODS:
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs(product)
            coords = _rebuild(product["parent"], product["atoms"])
            anchor = "ND2" if parent_upper == "N" else "NE2"

            assert product["provenance"]["mode"] == "template"
            assert specs["C1"]["angle"] == pytest.approx(130.0, abs=1e-9)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            if method != "formylation":
                partner = "C2" if method in {"acetylation", "malonylation"} else "N1"
                assert specs[partner]["dihedral"] == pytest.approx(0.0, abs=1e-6)
                _plane_max_deviation([coords[anchor], coords["C1"], coords["O1"], coords[partner]])
                assert _angle(coords["O1"], coords["C1"], coords[partner]) == pytest.approx(
                    120.0, abs=1e-2
                )
                new_names = {"C1", "O1", partner}
            else:
                new_names = {"C1", "O1"}

            assert _distance(coords, "O1", parent_oxygen) >= 3.0
            contacts = _new_atom_contacts(product, coords, new_names)
            assert contacts and min(contacts) >= 2.7
            notes = product["provenance"]["notes"]
            assert "130.0 deg" in notes


def test_acylguanidine_anchor_angle(catalog):
    for parent_key in ("R", "r"):
        for method in ("formylation", "acetylation", "carbamoylation"):
            key = f"{parent_key}:{method}"
            product = catalog["products"][key]
            specs = _specs(product)
            coords = _rebuild(product["parent"], product["atoms"])

            assert product["provenance"]["mode"] == "template"
            assert specs["C1"]["angle"] == pytest.approx(132.0, abs=1e-9)
            assert abs(specs["O1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)
            if method != "formylation":
                partner = "C2" if method == "acetylation" else "N1"
                assert specs[partner]["dihedral"] == pytest.approx(0.0, abs=1e-6)
                _plane_max_deviation([coords["NH1"], coords["C1"], coords["O1"], coords[partner]])
                assert _angle(coords["O1"], coords["C1"], coords[partner]) == pytest.approx(
                    120.0, abs=1e-2
                )
                new_names = {"C1", "O1", partner}
            else:
                new_names = {"C1", "O1"}

            assert _distance(coords, "O1", "NH2") >= 3.0
            contacts = _new_atom_contacts(product, coords, new_names)
            assert contacts and min(contacts) >= 2.7
            notes = product["provenance"]["notes"]
            assert "132.0 deg" in notes


@pytest.mark.parametrize("parent_key", ["R", "r"])
def test_arg_sulfation_sulfate_rotation_and_tys_geometry(catalog, parent_key):
    key = f"{parent_key}:sulfation"
    product = catalog["products"][key]
    specs = _specs(product)
    coords = _rebuild(product["parent"], product["atoms"])
    l_side = product["chirality"] == "L"

    assert product["provenance"]["mode"] == "template"
    expected = (-66.465, 66.518, -179.958) if l_side else (66.465, -66.518, 179.958)
    for atom_name, dihedral in zip(("O1", "O2", "O3"), expected):
        assert specs[atom_name]["dihedral"] == pytest.approx(dihedral, abs=1e-3)
    assert specs["S1"]["length"] == pytest.approx(1.65, abs=1e-9)
    assert specs["S1"]["angle"] == pytest.approx(120.0, abs=1e-9)
    assert abs(specs["S1"]["dihedral"]) == pytest.approx(180.0, abs=1e-6)

    assert _distance(coords, "NH2", "O2") >= 2.9
    assert _distance(coords, "NH2", "S1") >= 2.8
    contacts = _new_atom_contacts(product, coords, {"S1", "O1", "O2", "O3"})
    assert contacts and min(contacts) >= 2.8
    notes = product["provenance"]["notes"]
    assert "105.0 deg" in notes
    assert "NH1-S1" in notes
    assert "TYS" in notes

    # The sulfate group keeps the TYS-derived internal S-O / O-S-O geometry
    # (same lengths, angles and O...O distances as Y:sulfation); only its
    # rotation about the NH1-S1 bond differs.
    reference_key = "Y:sulfation" if l_side else "y:sulfation"
    reference = catalog["products"][reference_key]
    reference_specs = _specs(reference)
    reference_coords = _rebuild(reference["parent"], reference["atoms"])
    for atom_name in ("O1", "O2", "O3"):
        assert specs[atom_name]["length"] == pytest.approx(reference_specs[atom_name]["length"], abs=1e-9)
        assert specs[atom_name]["angle"] == pytest.approx(reference_specs[atom_name]["angle"], abs=1e-9)
        assert _distance(coords, "S1", atom_name) == pytest.approx(
            _distance(reference_coords, "S1", atom_name), abs=1e-4
        )
    for a, b in (("O1", "O2"), ("O1", "O3"), ("O2", "O3")):
        assert _angle(coords[a], coords["S1"], coords[b]) == pytest.approx(
            _angle(reference_coords[a], reference_coords["S1"], reference_coords[b]), abs=1e-4
        )
        assert _distance(coords, a, b) == pytest.approx(
            _distance(reference_coords, a, b), abs=1e-4
        )


@pytest.mark.parametrize("parent_key", CARBOXYMETHYL_PARENTS)
def test_carboxymethylation_terminal_carboxyl_twist(catalog, parent_key):
    key = f"{parent_key}:carboxymethylation"
    product = catalog["products"][key]
    specs = _specs(product)
    coords = _rebuild(product["parent"], product["atoms"])
    l_side = product["chirality"] == "L"

    assert product["provenance"]["mode"] == "template"
    assert specs["O1"]["dihedral"] == pytest.approx(90.0 if l_side else -90.0, abs=1e-6)
    assert specs["O2"]["dihedral"] == pytest.approx(-90.0 if l_side else 90.0, abs=1e-6)
    _plane_max_deviation([coords["C1"], coords["C2"], coords["O1"], coords["O2"]])
    assert _angle(coords["O1"], coords["C2"], coords["O2"]) == pytest.approx(120.0, abs=1e-2)
    assert _distance(coords, "C2", "O1") == pytest.approx(1.25, abs=1e-3)
    assert _distance(coords, "C2", "O2") == pytest.approx(1.25, abs=1e-3)

    anchor = product["site"]
    assert _distance(coords, anchor, "O1") >= 3.0
    contacts = _new_atom_contacts(product, coords, {"C1", "C2", "O1", "O2"})
    assert contacts and min(contacts) >= 2.7
    assert "90.0/-90.0" in product["provenance"]["notes"]


@pytest.mark.parametrize("parent_key", ["D", "N", "E", "d", "n", "e"])
@pytest.mark.parametrize("method", CH_METHODS)
def test_asp_asn_glu_ch2_alternate_epimer(catalog, parent_key, method):
    key = f"{parent_key}:{method}"
    product = catalog["products"][key]
    parent_upper = parent_key.upper()
    l_side = product["chirality"] == "L"
    parent_names = {
        spec["name"] for spec in catalog["parents"][product["parent"]]["sidechain_atoms"]
    }
    new_specs = [spec for spec in product["atoms"] if spec["name"] not in parent_names]
    assert len(new_specs) == 1
    new_spec = new_specs[0]
    name = new_spec["name"]
    coords = _rebuild(product["parent"], product["atoms"])

    assert product["provenance"]["mode"] == "template"
    if l_side:
        assert new_spec["dihedral"] > 0.0
    else:
        assert new_spec["dihedral"] < 0.0
    expected_length = {
        "hydroxylation": 1.42,
        "fluorination": 1.39,
        "chlorination": 1.77,
        "bromination": 1.94,
        "iodination": 2.14,
    }[method]
    assert new_spec["length"] == pytest.approx(expected_length, abs=1e-9)
    assert _distance(coords, "CB", name) == pytest.approx(expected_length, abs=1e-3)
    assert _angle(coords["CA"], coords["CB"], coords[name]) == pytest.approx(109.4712, abs=1e-2)

    heteroatom = {"D": "OD2", "N": "ND2", "E": "OE1"}[parent_upper]
    assert _distance(coords, heteroatom, name) >= 2.7
    contacts = _new_atom_contacts(product, coords, {name})
    assert contacts and min(contacts) >= 2.7
    assert "opposite" in product["provenance"]["notes"]


def test_other_ch2_sites_keep_default_epimer(catalog):
    for parent_key in ("P", "R", "Q", "L", "K", "M", "p", "r", "q", "l", "k", "m"):
        key = f"{parent_key}:fluorination"
        product = catalog["products"][key]
        l_side = product["chirality"] == "L"
        parent_names = {
            spec["name"] for spec in catalog["parents"][product["parent"]]["sidechain_atoms"]
        }
        new_specs = [spec for spec in product["atoms"] if spec["name"] not in parent_names]
        assert len(new_specs) == 1
        if l_side:
            assert new_specs[0]["dihedral"] < 0.0
        else:
            assert new_specs[0]["dihedral"] > 0.0
        assert "opposite" not in product["provenance"]["notes"]


# ---------------------------------------------------------------------------
# Global residual contacts and prior requirements
# ---------------------------------------------------------------------------
def test_global_residual_contacts_below_2_7(catalog, all_product_contacts):
    min_global = (float("inf"), None)
    min_modified = (float("inf"), None)
    min_template_modified = (float("inf"), None)
    rows = []
    for key, (coords, entries) in all_product_contacts.items():
        product = catalog["products"][key]
        modified = _modified_atom_names(catalog, product)
        for distance, a, b, graph_distance in entries:
            if distance < min_global[0]:
                min_global = (distance, (key, _pair(a, b), graph_distance))
            if a in modified or b in modified:
                if distance < min_modified[0]:
                    min_modified = (distance, (key, _pair(a, b), graph_distance))
                if (
                    product["provenance"]["mode"] == "template"
                    and distance < min_template_modified[0]
                ):
                    min_template_modified = (distance, (key, _pair(a, b), graph_distance))
            if distance < 2.7:
                rows.append(
                    (
                        key,
                        distance,
                        _pair(a, b),
                        graph_distance,
                        product["provenance"]["mode"],
                        a in modified or b in modified,
                    )
                )

    # Global minimum is now the CCD-reference Y:sulfation CZ...O2 1-4
    # contact; the former parent-inherited Leu N...CD2 contact is relieved
    # to ~3.50 A.
    assert min_global[0] == pytest.approx(2.6237, abs=1e-3)
    assert min_global[1][0] == "Y:sulfation"
    assert min_global[1][1] == _pair("CZ", "O2")
    assert min_global[1][2] == 3
    below_2_5 = [row for row in rows if row[1] < 2.5]
    leu_keys = {f"{parent}:{method}" for parent in ("L", "l") for method in CH_METHODS}
    assert below_2_5 == []
    for key in leu_keys:
        leu_n_cd2 = [
            entry
            for entry in all_product_contacts[key][1]
            if {entry[1], entry[2]} == {"N", "CD2"}
        ]
        assert len(leu_n_cd2) == 1
        assert leu_n_cd2[0][3] == 4
        assert leu_n_cd2[0][0] > 3.4
    assert not any(row[0] in leu_keys for row in rows)
    assert min_modified[0] == pytest.approx(2.6237, abs=1e-3)
    assert min_template_modified[0] == pytest.approx(2.6801, abs=1e-3)

    # Template residuals (<2.7 A): only the s-cis Asp/Glu methyl/ethyl ester
    # OD1/OE1...C1 1-4 contact and the Ser/Thr carbamoyl CB...N1 1-4 contact.
    template_rows = [row for row in rows if row[4] == "template"]
    assert all(row[5] for row in template_rows)
    expected_template_modified = {}
    for parent in ("D", "E", "d", "e"):
        for method in ("methylation", "ethylation"):
            oxygen = "OD1" if parent.upper() == "D" else "OE1"
            expected_template_modified[(f"{parent}:{method}", _pair(oxygen, "C1"))] = 2.6801
    for parent in ("S", "T", "s", "t"):
        expected_template_modified[(f"{parent}:carbamoylation", _pair("CB", "N1"))] = (
            2.6821 if parent.upper() == "S" else 2.6886
        )
    actual_template_modified = {
        (row[0], row[2]): row[1]
        for row in template_rows
        if row[5]
    }
    assert set(actual_template_modified) == set(expected_template_modified)
    for pair, expected in expected_template_modified.items():
        assert actual_template_modified[pair] == pytest.approx(expected, abs=1e-3)
    assert len(template_rows) == len(expected_template_modified) == 12

    # CCD-reference residuals (<2.7 A) are unchanged extracted CCD geometry.
    ccd_rows = [row for row in rows if row[4] == "ccd_reference"]
    expected_ccd = {
        ("Y:sulfation", _pair("CZ", "O2")): 2.6237,
        ("y:sulfation", _pair("CZ", "O2")): 2.6237,
        ("K:acetylation", _pair("CE", "O1")): 2.6974,
        ("k:acetylation", _pair("CE", "O1")): 2.6974,
    }
    assert {(row[0], row[2]): row[1] for row in ccd_rows}.keys() == expected_ccd.keys()
    for row in ccd_rows:
        assert row[1] == pytest.approx(expected_ccd[(row[0], row[2])], abs=1e-3)
    assert len(rows) == len(template_rows) + len(ccd_rows) == 16


def test_ccd_reference_products_keep_extracted_constants(catalog, generator_module):
    products = catalog["products"]
    ccd_keys = {
        key for key, product in products.items()
        if product["provenance"]["mode"] == "ccd_reference"
    }
    assert ccd_keys == set(CCD_PRODUCT_REFERENCES)
    for key, ccd_id in CCD_PRODUCT_REFERENCES.items():
        product = products[key]
        provenance = product["provenance"]
        assert provenance["reference"] == ccd_id
        assert generator_module.CCD_RETRIEVED in provenance["notes"]
        assert ccd_id in provenance["notes"]
        specs = _specs(product)
        parent_specs = {
            spec["name"]: spec
            for spec in catalog["parents"][product["parent"]]["sidechain_atoms"]
        }
        mapped_names = set()
        for label, (_, _, _, _, exp_length, exp_angle, exp_dihedral) in (
            generator_module.CCD_REFERENCE_VALUES[ccd_id]["atoms"].items()
        ):
            retained = CCD_RETAINED_PARENT_ATOMS.get((ccd_id, label))
            if retained is not None:
                assert specs[retained] == parent_specs[retained]
                assert f"{label}~{retained}" in provenance["notes"]
                continue
            atom_name = CCD_LABEL_TO_PRODUCT_ATOM[label]
            mapped_names.add(atom_name)
            spec = specs[atom_name]
            assert spec["length"] == pytest.approx(exp_length, abs=1e-6)
            assert spec["angle"] == pytest.approx(exp_angle, abs=1e-6)
            expected_dihedral = exp_dihedral if product["chirality"] == "L" else -exp_dihedral
            diff = abs((spec["dihedral"] - expected_dihedral + 180.0) % 360.0 - 180.0)
            assert diff <= 1e-4, (key, atom_name, spec["dihedral"], expected_dihedral)
        assert _new_atom_names(catalog, product) == mapped_names


def test_previous_refinements_and_counts_retained(catalog):
    products = catalog["products"]
    novel = [product for product in products.values() if product["equivalent_to"] is None]
    assert len(products) == 390
    assert len(novel) == 384
    assert sum(product["chirality"] == "L" for product in novel) == 192
    assert sum(product["chirality"] == "D" for product in novel) == 192
    assert sum(product["equivalent_to"] is not None for product in products.values()) == 6
    assert sum(product["method"] == "phosphorylation" for product in products.values()) == 16
    assert len(catalog["parents"]) == 39
    assert len(catalog["methods"]) == 20

    # D/E O-linked carboxyl localization (C=O 1.23, C-O 1.35, planar).
    for parent_key in ("D", "E", "d", "e"):
        parent_upper = parent_key.upper()
        if parent_upper == "D":
            carbonyl, ester, carboxyl_c, neighbor = "OD1", "OD2", "CG", "CB"
        else:
            carbonyl, ester, carboxyl_c, neighbor = "OE1", "OE2", "CD", "CG"
        for method in ("methylation", "ethylation", "phosphorylation", "sulfation"):
            key = f"{parent_key}:{method}"
            product = products[key]
            specs = _specs(product)
            coords = _rebuild(product["parent"], product["atoms"])
            assert specs[carbonyl]["length"] == pytest.approx(1.23, abs=1e-9)
            assert specs[ester]["length"] == pytest.approx(1.35, abs=1e-9)
            assert specs[carbonyl]["angle"] == pytest.approx(125.0, abs=1e-9)
            assert specs[ester]["angle"] == pytest.approx(112.0, abs=1e-9)
            assert _angle(coords[carbonyl], coords[carboxyl_c], coords[ester]) == pytest.approx(
                123.0, abs=1e-2
            )
            _plane_max_deviation(
                [coords[neighbor], coords[carboxyl_c], coords[carbonyl], coords[ester]]
            )

    # Malonyl terminal carboxyl: O1...O2/O3 stay at about 3.263 A.
    for key, product in products.items():
        if product["method"] != "malonylation" or product["equivalent_to"] is not None:
            continue
        coords = _rebuild(product["parent"], product["atoms"])
        assert _distance(coords, "O1", "O2") == pytest.approx(3.2629, abs=2e-3)
        assert _distance(coords, "O1", "O3") == pytest.approx(3.2629, abs=2e-3)

    # Tyr nitro twist and locally planar nitro geometry.
    for key, product in products.items():
        if product["method"] != "nitration":
            continue
        coords = _rebuild(product["parent"], product["atoms"])
        specs = _specs(product)
        site = product["site"]
        assert specs["N1"]["length"] == pytest.approx(1.47, abs=1e-9)
        assert specs["O1"]["length"] == pytest.approx(1.22, abs=1e-9)
        assert specs["O2"]["length"] == pytest.approx(1.22, abs=1e-9)
        assert _angle(coords["O1"], coords["N1"], coords["O2"]) == pytest.approx(124.0, abs=0.05)
        assert _angle(coords[site], coords["N1"], coords["O1"]) == pytest.approx(118.0, abs=0.05)
        assert _angle(coords[site], coords["N1"], coords["O2"]) == pytest.approx(118.0, abs=0.05)
        _plane_max_deviation(
            [coords["N1"], coords["O1"], coords["O2"], coords[site]], tol=1e-3
        )

    # Met sulfonium geometry unchanged (C-S-C angles 100.61/104.0/106.36 deg).
    for parent_key in ("M", "m"):
        for method in ("methylation", "ethylation"):
            key = f"{parent_key}:{method}"
            product = products[key]
            coords = _rebuild(product["parent"], product["atoms"])
            assert _angle(coords["CG"], coords["SD"], coords["CE"]) == pytest.approx(
                100.61, abs=0.02
            )
            assert _angle(coords["CG"], coords["SD"], coords["C1"]) == pytest.approx(
                104.0, abs=0.05
            )
            assert _angle(coords["CE"], coords["SD"], coords["C1"]) == pytest.approx(
                106.36, abs=0.05
            )
