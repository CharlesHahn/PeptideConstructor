"""Data-layer tests for the modified-residue library catalog.

These tests are deterministic and offline: they read
``PeptideConstructor/data/residue_library.json`` and verify geometry against
the existing ``PeptideConstructor.PeptideBuilder`` standard builder.  The
generator script embeds all CCD-derived reference constants, so no network
access is required here.
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB.vectors import Vector

from PeptideConstructor import PeptideBuilder


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "PeptideConstructor" / "data" / "residue_library.json"
SCRIPT_PATH = ROOT / "scripts" / "build_residue_library.py"

L_KEYS = list("ACDEFGHIKLMNPQRSTVWY")
D_KEYS = list("acdefhiklmnpqrstvwy")
ALL_PARENT_KEYS = L_KEYS + D_KEYS
BACKBONE_NAMES = ("N", "CA", "C", "O")
ALLOWED_ELEMENTS = {"C", "N", "O", "P", "S", "F", "CL", "BR", "I"}

STANDARD_PDB_NAMES = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
    "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
    "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
    "W": "TRP", "Y": "TYR",
}

METHOD_ORDER = [
    "methylation",
    "ethylation",
    "formylation",
    "acetylation",
    "carboxymethylation",
    "carbamoylation",
    "phosphorylation",
    "sulfation",
    "malonylation",
    "benzylation",
    "hydroxylation",
    "fluorination",
    "chlorination",
    "bromination",
    "iodination",
    "nitration",
    "deamidation",
    "citrullination",
    "oxidation",
    "sulfhydration",
]

CH_LIKE_SITES = {
    "F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1", "P": "CG", "T": "CG2",
    "A": "CB", "R": "CB", "N": "CB", "D": "CB", "Q": "CB", "E": "CB",
    "I": "CB", "L": "CB", "K": "CB", "M": "CB", "V": "CB",
}

EXPECTED_SITES_L = {
    "methylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "D": "OD2", "E": "OE2",
        "K": "NZ", "R": "NH1", "H": "ND1", "W": "NE1",
        "N": "ND2", "Q": "NE2", "C": "SG", "M": "SD",
    },
    "ethylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "D": "OD2", "E": "OE2",
        "K": "NZ", "R": "NH1", "H": "ND1", "W": "NE1",
        "N": "ND2", "Q": "NE2", "C": "SG", "M": "SD",
    },
    "formylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "acetylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "carboxymethylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "carbamoylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "phosphorylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "D": "OD2", "E": "OE2", "C": "SG",
    },
    "sulfation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "R": "NH1",
        "H": "ND1", "D": "OD2", "E": "OE2",
    },
    "malonylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "benzylation": {
        "S": "OG", "T": "OG1", "Y": "OH", "K": "NZ", "H": "ND1",
        "W": "NE1", "N": "ND2", "Q": "NE2", "C": "SG",
    },
    "hydroxylation": CH_LIKE_SITES,
    "fluorination": CH_LIKE_SITES,
    "chlorination": CH_LIKE_SITES,
    "bromination": CH_LIKE_SITES,
    "iodination": CH_LIKE_SITES,
    "nitration": {"F": "CE1", "Y": "CE1", "W": "CZ2", "H": "CE1"},
    "deamidation": {"N": "ND2", "Q": "NE2"},
    "citrullination": {"R": "NH1"},
    "oxidation": {"C": "SG", "M": "SD"},
    "sulfhydration": {"C": "SG"},
}

EXPECTED_COUNTS_L = {
    "methylation": 13,
    "ethylation": 13,
    "formylation": 10,
    "acetylation": 10,
    "carboxymethylation": 10,
    "carbamoylation": 10,
    "phosphorylation": 8,
    "sulfation": 8,
    "malonylation": 9,
    "benzylation": 9,
    "hydroxylation": 17,
    "fluorination": 17,
    "chlorination": 17,
    "bromination": 17,
    "iodination": 17,
    "nitration": 4,
    "deamidation": 2,
    "citrullination": 1,
    "oxidation": 2,
    "sulfhydration": 1,
}

EXPECTED_ALIASES = {
    "N:deamidation": ("D", "ASP"),
    "n:deamidation": ("d", "ASP"),
    "Q:deamidation": ("E", "GLU"),
    "q:deamidation": ("e", "GLU"),
    "A:hydroxylation": ("S", "SER"),
    "a:hydroxylation": ("s", "SER"),
}

EXPECTED_CCD_COMPONENTS = {"SEP", "TPO", "PTR", "TYS", "ALY", "MLY", "CSO", "MHO", "CIR"}

EXPECTED_NEW_ATOMS = {
    "methylation": [("C1", "C")],
    "ethylation": [("C1", "C"), ("C2", "C")],
    "formylation": [("C1", "C"), ("O1", "O")],
    "acetylation": [("C1", "C"), ("O1", "O"), ("C2", "C")],
    "carboxymethylation": [("C1", "C"), ("C2", "C"), ("O1", "O"), ("O2", "O")],
    "carbamoylation": [("C1", "C"), ("O1", "O"), ("N1", "N")],
    "phosphorylation": [("P1", "P"), ("O1", "O"), ("O2", "O"), ("O3", "O")],
    "sulfation": [("S1", "S"), ("O1", "O"), ("O2", "O"), ("O3", "O")],
    "malonylation": [
        ("C1", "C"), ("O1", "O"), ("C2", "C"), ("C3", "C"), ("O2", "O"), ("O3", "O"),
    ],
    "benzylation": [
        ("C1", "C"), ("C2", "C"), ("C3", "C"), ("C4", "C"),
        ("C5", "C"), ("C6", "C"), ("C7", "C"),
    ],
    "hydroxylation": [("O1", "O")],
    "fluorination": [("F1", "F")],
    "chlorination": [("CL1", "CL")],
    "bromination": [("BR1", "BR")],
    "iodination": [("I1", "I")],
    "nitration": [("N1", "N"), ("O1", "O"), ("O2", "O")],
    "citrullination": [("O1", "O")],
    "oxidation": [("O1", "O")],
    "sulfhydration": [("S1", "S")],
}

SPEC_KEYS = {"name", "element", "refs", "length", "angle", "dihedral"}


def _load_catalog_without_nan() -> dict:
    def reject_constant(token: str):
        raise ValueError(f"Invalid JSON constant: {token}")

    text = DATA_PATH.read_text(encoding="utf-8")
    return json.loads(text, parse_constant=reject_constant)


@pytest.fixture(scope="module")
def catalog() -> dict:
    return _load_catalog_without_nan()


@pytest.fixture(scope="module")
def rebuilt_cache(catalog):
    """Return rebuilt coordinates for every parent and non-alias product."""
    parents = catalog["parents"]
    products = catalog["products"]
    parent_coords = {}
    for key, parent in parents.items():
        parent_coords[key] = _rebuild_sidechain(key, parent["sidechain_atoms"])
    product_coords = {}
    for key, product in products.items():
        if product["equivalent_to"] is not None:
            continue
        product_coords[key] = _rebuild_sidechain(product["parent"], product["atoms"])
    return parent_coords, product_coords


class _RefAtom:
    def __init__(self, coord):
        self._vector = Vector(float(coord[0]), float(coord[1]), float(coord[2]))

    def get_vector(self):
        return self._vector


def _initialize_coords(letter: str) -> dict:
    structure = PeptideBuilder.initialize_res(letter)
    residue = list(list(structure[0])[0])[0]
    return {atom.get_name(): np.array(atom.get_coord(), dtype=float) for atom in residue}


def _rebuild_sidechain(letter: str, specs: list) -> dict:
    coords = {
        name: coord.copy()
        for name, coord in _initialize_coords(letter).items()
        if name in BACKBONE_NAMES
    }
    atoms = {name: _RefAtom(coord) for name, coord in coords.items()}
    for spec in specs:
        refs = spec["refs"]
        for ref in refs:
            assert ref in atoms, f"Reference {ref!r} not placed before {spec['name']!r}"
        new_coord = PeptideBuilder.calculateCoordinates(
            atoms[refs[0]],
            atoms[refs[1]],
            atoms[refs[2]],
            spec["length"],
            spec["angle"],
            spec["dihedral"],
        )
        new_coord = np.asarray(new_coord, dtype=float)
        coords[spec["name"]] = new_coord
        atoms[spec["name"]] = _RefAtom(new_coord)
    return coords


def _angle_deg(a, b, c) -> float:
    u = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    v = np.asarray(c, dtype=float) - np.asarray(b, dtype=float)
    denom = float(np.linalg.norm(u) * np.linalg.norm(v))
    assert denom > 1e-12
    return math.degrees(math.acos(float(np.clip(np.dot(u, v) / denom, -1.0, 1.0))))


def _dihedral_deg(a, b, c, d) -> float:
    pa, pb, pc, pd = (np.asarray(p, dtype=float) for p in (a, b, c, d))
    b0 = pa - pb
    b1 = pc - pb
    b2 = pd - pc
    axis = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, axis) * axis
    w = b2 - np.dot(b2, axis) * axis
    return math.degrees(math.atan2(float(np.dot(np.cross(axis, v), w)), float(np.dot(v, w))))


def _dihedral_matches(actual: float, expected: float, tol: float = 0.05) -> bool:
    diff = abs((actual - expected + 180.0) % 360.0 - 180.0)
    return diff <= tol


def _min_pair_distance(coords: dict) -> float:
    names = list(coords)
    minimum = float("inf")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            distance = float(np.linalg.norm(coords[names[i]] - coords[names[j]]))
            minimum = min(minimum, distance)
    return minimum


def _parent_names(catalog: dict, parent_key: str) -> set:
    return {spec["name"] for spec in catalog["parents"][parent_key]["sidechain_atoms"]}


def _new_atoms(catalog: dict, product: dict) -> list:
    parent_names = _parent_names(catalog, product["parent"])
    return [spec for spec in product["atoms"] if spec["name"] not in parent_names]


def _check_spec_list(specs: list, context: str) -> None:
    placed = set(BACKBONE_NAMES)
    for spec in specs:
        assert set(spec.keys()) == SPEC_KEYS, f"{context}: bad AtomSpec keys"
        name = spec["name"]
        assert isinstance(name, str) and 1 <= len(name) <= 4, f"{context}: atom name {name!r}"
        assert re.fullmatch(r"[A-Z0-9]{1,4}", name), f"{context}: atom name must be uppercase: {name!r}"
        assert name not in BACKBONE_NAMES, f"{context}: backbone collision {name!r}"
        assert name not in placed, f"{context}: duplicate atom name {name!r}"
        assert isinstance(spec["element"], str) and spec["element"] in ALLOWED_ELEMENTS
        assert spec["element"] == spec["element"].upper()
        refs = spec["refs"]
        assert isinstance(refs, list) and len(refs) == 3
        for ref in refs:
            assert ref in placed, f"{context}: ref {ref!r} not placed before {name!r}"
            assert ref not in (name,), f"{context}: self-reference"
        for attr in ("length", "angle", "dihedral"):
            value = spec[attr]
            assert isinstance(value, (int, float)) and math.isfinite(value)
        assert 0.9 <= spec["length"] <= 2.6, f"{context}: length {spec['length']} for {name}"
        assert 60.0 <= spec["angle"] <= 180.0, f"{context}: angle {spec['angle']} for {name}"
        assert -180.0 <= spec["dihedral"] <= 180.0, f"{context}: dihedral {spec['dihedral']} for {name}"
        placed.add(name)


def _base36_code(prefix: str, index: int) -> str:
    digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    return prefix + digits[index // 36] + digits[index % 36]


def test_top_level_schema_and_provenance_metadata(catalog):
    assert set(catalog.keys()) == {
        "schema_version", "generated_at", "sources", "parents", "methods", "products",
    }
    assert catalog["schema_version"] == 1
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", catalog["generated_at"])
    assert catalog["generated_at"] == "2026-12-18"
    sources = catalog["sources"]
    assert isinstance(sources, dict)
    assert sources["ccd_reference_url_template"] == "https://files.rcsb.org/ligands/view/{ccd_id}.cif"
    assert sources["ccd_reference_retrieved"] == "2026-12-18"
    assert set(sources["ccd_reference_components"]) == EXPECTED_CCD_COMPONENTS
    assert "parent_geometry" in sources
    assert "parent_connectivity" in sources
    assert "ccd_reference_usage" in sources
    assert "standard_geometry_note" in sources


def test_parents_completeness_and_metadata(catalog):
    parents = catalog["parents"]
    assert len(parents) == 39
    assert set(parents) == set(ALL_PARENT_KEYS)
    assert "g" not in parents and "G" in parents
    for key in ALL_PARENT_KEYS:
        parent = parents[key]
        assert set(parent.keys()) == {"key", "letter", "chirality", "pdb_name", "sidechain_atoms"}
        upper = key.upper()
        expected_chirality = "L" if key.isupper() else "D"
        assert parent["key"] == key
        assert parent["letter"] == key
        assert parent["chirality"] == expected_chirality
        assert parent["pdb_name"] == STANDARD_PDB_NAMES[upper]
        specs = parent["sidechain_atoms"]
        assert isinstance(specs, list)
        if upper == "G":
            assert specs == []
        else:
            assert len(specs) > 0
            assert all(spec["name"] not in BACKBONE_NAMES for spec in specs)
        _check_spec_list(specs, f"parent {key}")
    # D parent specs are exact mirrors (same names/refs/length/angle, negated dihedral).
    for l_key in L_KEYS:
        if l_key == "G":
            continue
        l_specs = parents[l_key]["sidechain_atoms"]
        d_specs = parents[l_key.lower()]["sidechain_atoms"]
        assert len(l_specs) == len(d_specs)
        for ls, ds in zip(l_specs, d_specs):
            assert ls["name"] == ds["name"]
            assert ls["element"] == ds["element"]
            assert ls["refs"] == ds["refs"]
            assert ls["length"] == ds["length"]
            assert ls["angle"] == ds["angle"]
            assert _dihedral_matches(ds["dihedral"], -ls["dihedral"], tol=1e-6)


def test_methods_completeness_and_provenance_consistency(catalog):
    methods = catalog["methods"]
    products = catalog["products"]
    assert len(methods) == 20
    assert set(methods) == set(METHOD_ORDER)
    allowed_sources = {"ccd_reference", "standard_geometry", "mixed"}
    for method in METHOD_ORDER:
        meta = methods[method]
        assert set(meta.keys()) == {"key", "description", "source", "reference_ccd", "notes"}
        assert meta["key"] == method
        assert isinstance(meta["description"], str) and meta["description"]
        assert meta["source"] in allowed_sources
        assert isinstance(meta["notes"], str) and meta["notes"]
        ref = meta["reference_ccd"]
        if meta["source"] == "standard_geometry":
            assert ref is None
        else:
            assert isinstance(ref, str) and ref in EXPECTED_CCD_COMPONENTS
        method_products = [p for p in products.values() if p["method"] == method]
        assert method_products
        modes = {p["provenance"]["mode"] for p in method_products}
        if meta["source"] == "ccd_reference":
            assert modes == {"ccd_reference"}
        elif meta["source"] == "mixed":
            assert modes == {"ccd_reference", "template"}
        else:
            assert modes <= {"template", "standard_alias"}
        # every product's mode/reference are honest/consistent
        for product in method_products:
            prov = product["provenance"]
            assert set(prov.keys()) == {"mode", "reference", "notes"}
            assert prov["mode"] in {"template", "ccd_reference", "standard_alias"}
            assert isinstance(prov["reference"], str) and prov["reference"]
            assert isinstance(prov["notes"], str) and prov["notes"]
            if prov["mode"] == "ccd_reference":
                assert prov["reference"] in EXPECTED_CCD_COMPONENTS
            if prov["mode"] == "standard_alias":
                assert product["equivalent_to"] is not None


def test_exact_product_matrix_counts_and_aliases(catalog):
    products = catalog["products"]
    expected_keys = set()
    for method in METHOD_ORDER:
        assert len(EXPECTED_SITES_L[method]) == EXPECTED_COUNTS_L[method]
        for parent_key, site in EXPECTED_SITES_L[method].items():
            l_key = f"{parent_key}:{method}"
            d_key = f"{parent_key.lower()}:{method}"
            expected_keys.add(l_key)
            expected_keys.add(d_key)
            assert l_key in products and d_key in products
            for key, parent, chirality in ((l_key, parent_key, "L"), (d_key, parent_key.lower(), "D")):
                product = products[key]
                assert set(product.keys()) == {
                    "key", "parent", "method", "chirality", "site",
                    "pdb_name", "atoms", "equivalent_to", "provenance",
                }
                assert product["key"] == key
                assert product["parent"] == parent
                assert product["method"] == method
                assert product["chirality"] == chirality
                assert product["site"] == site
    assert set(products) == expected_keys
    assert len(products) == 390
    l_products = [p for p in products.values() if p["chirality"] == "L"]
    d_products = [p for p in products.values() if p["chirality"] == "D"]
    assert len(l_products) == 195
    assert len(d_products) == 195
    for method in METHOD_ORDER:
        assert sum(1 for p in l_products if p["method"] == method) == EXPECTED_COUNTS_L[method]
        assert sum(1 for p in d_products if p["method"] == method) == EXPECTED_COUNTS_L[method]
    assert all(p["parent"].upper() != "G" for p in products.values())
    aliases = {k: p for k, p in products.items() if p["equivalent_to"] is not None}
    assert len(aliases) == 6
    assert set(aliases) == set(EXPECTED_ALIASES)
    for key, (equiv, pdb_name) in EXPECTED_ALIASES.items():
        p = products[key]
        assert p["equivalent_to"] == equiv
        assert p["pdb_name"] == pdb_name
        assert p["atoms"] == []
        assert p["provenance"]["mode"] == "standard_alias"
    novel = [p for p in products.values() if p["equivalent_to"] is None]
    assert len(novel) == 384
    assert sum(1 for p in novel if p["chirality"] == "L") == 192
    assert sum(1 for p in novel if p["chirality"] == "D") == 192


def test_pdb_names_unique_and_base36_scheme(catalog):
    products = catalog["products"]
    novel_l = sorted(
        k for k, p in products.items() if p["chirality"] == "L" and p["equivalent_to"] is None
    )
    novel_d = sorted(
        k for k, p in products.items() if p["chirality"] == "D" and p["equivalent_to"] is None
    )
    assert len(novel_l) == 192 and len(novel_d) == 192
    for index, key in enumerate(novel_l):
        assert products[key]["pdb_name"] == _base36_code("Q", index)
    for index, key in enumerate(novel_d):
        assert products[key]["pdb_name"] == _base36_code("R", index)
    assert products[novel_l[0]]["pdb_name"] == "Q00"
    assert products[novel_l[-1]]["pdb_name"] == "Q5B"
    assert products[novel_d[0]]["pdb_name"] == "R00"
    assert products[novel_d[-1]]["pdb_name"] == "R5B"
    names = [p["pdb_name"] for p in products.values() if p["equivalent_to"] is None]
    assert len(names) == 384 and len(set(names)) == 384
    assert all(len(name) == 3 and re.fullmatch(r"[QR][0-9A-Z]{2}", name) for name in names)
    for key, p in products.items():
        if p["equivalent_to"] is not None:
            assert p["pdb_name"] in {"ASP", "GLU", "SER"}
            assert p["pdb_name"] == EXPECTED_ALIASES[key][1]
        else:
            assert len(p["pdb_name"]) == 3
            assert p["pdb_name"][0] == ("Q" if p["chirality"] == "L" else "R")


def test_atom_spec_schema_refs_and_parent_prefix_preservation(catalog):
    parents = catalog["parents"]
    products = catalog["products"]
    for key in ALL_PARENT_KEYS:
        _check_spec_list(parents[key]["sidechain_atoms"], f"parent {key}")
    for key, product in products.items():
        if product["equivalent_to"] is not None:
            assert product["atoms"] == []
            continue
        _check_spec_list(product["atoms"], f"product {key}")
        parent_specs = parents[product["parent"]]["sidechain_atoms"]
        if product["method"] == "citrullination":
            parent_specs = [s for s in parent_specs if s["name"] != "NH1"]
            assert "NH1" not in {s["name"] for s in product["atoms"]}
        prefix = product["atoms"][: len(parent_specs)]
        if product["parent"].upper() in {"D", "E"} and product["method"] in {
            "methylation", "ethylation", "phosphorylation", "sulfation"
        }:
            # O-linked Asp/Glu products intentionally localize the carboxyl
            # group (carbonyl 1.23 A, ester/anhydride C-O 1.35 A); every other
            # parent spec field is still checked for exact preservation.
            overrides = (
                {"OD1": (1.23, 125.0), "OD2": (1.35, 112.0)}
                if product["parent"].upper() == "D"
                else {"OE1": (1.23, 125.0), "OE2": (1.35, 112.0)}
            )
            assert len(prefix) == len(parent_specs)
            for parent_spec, product_spec in zip(parent_specs, prefix):
                expected = dict(parent_spec)
                if parent_spec["name"] in overrides:
                    length, angle = overrides[parent_spec["name"]]
                    expected["length"] = length
                    expected["angle"] = angle
                assert product_spec == expected, (
                    f"Parent atom {parent_spec['name']} not preserved in {key}"
                )
        else:
            assert prefix == parent_specs, f"Parent atoms not preserved in {key}"
        # Product atoms must be unique and include all parent atoms.
        product_names = [s["name"] for s in product["atoms"]]
        assert len(product_names) == len(set(product_names))
        assert {s["name"] for s in parent_specs} <= set(product_names)


def test_parent_reconstruction_matches_existing_builder(catalog, rebuilt_cache):
    parent_coords, _ = rebuilt_cache
    parents = catalog["parents"]
    max_error_l = 0.0
    max_error_d = 0.0
    for key in ALL_PARENT_KEYS:
        reference = _initialize_coords(key)
        rebuilt = parent_coords[key]
        for spec in parents[key]["sidechain_atoms"]:
            name = spec["name"]
            assert name in reference, f"Builder residue {key} lacks atom {name}"
            error = float(np.linalg.norm(rebuilt[name] - reference[name]))
            if key.isupper():
                max_error_l = max(max_error_l, error)
            else:
                max_error_d = max(max_error_d, error)
            assert error <= 1e-6, f"Parent {key}:{name} reconstruction error {error:.3e} A"
    assert max_error_l <= 1e-6
    assert max_error_d <= 1e-6
    # Gly has only backbone atoms in the builder and an empty sidechain spec.
    gly_reference = _initialize_coords("G")
    assert set(gly_reference) == set(BACKBONE_NAMES)
    # D parent sidechains are coordinate mirrors of L parent sidechains across z=0.
    for l_key in L_KEYS:
        if l_key == "G":
            continue
        d_key = l_key.lower()
        for spec in parents[l_key]["sidechain_atoms"]:
            name = spec["name"]
            l_coord = parent_coords[l_key][name]
            d_coord = parent_coords[d_key][name]
            mirrored = np.array([l_coord[0], l_coord[1], -l_coord[2]])
            assert float(np.linalg.norm(d_coord - mirrored)) <= 1e-5, (
                f"D/L parent mirror mismatch for {l_key}:{name}"
            )


def test_products_rebuild_valid_geometry_and_no_clash(catalog, rebuilt_cache):
    _, product_coords = rebuilt_cache
    products = catalog["products"]
    min_dist_overall = float("inf")
    for key, product in products.items():
        if product["equivalent_to"] is not None:
            assert product["atoms"] == []
            continue
        coords = product_coords[key]
        for name, coord in coords.items():
            assert np.all(np.isfinite(coord)), f"{key}:{name} is not finite"
        # No two atoms closer than 0.6 A (including backbone and all sidechain atoms).
        minimum = _min_pair_distance(coords)
        min_dist_overall = min(min_dist_overall, minimum)
        assert minimum >= 0.6, f"Atom clash in {key}: min distance {minimum:.3f} A"
        # Rebuilt geometry must reproduce each AtomSpec's internal coordinates.
        for spec in product["atoms"]:
            a, b, c = spec["refs"]
            name = spec["name"]
            length = float(np.linalg.norm(coords[name] - coords[c]))
            angle = _angle_deg(coords[b], coords[c], coords[name])
            dihedral = _dihedral_deg(coords[a], coords[b], coords[c], coords[name])
            assert abs(length - spec["length"]) <= 1e-3, f"{key}:{name} length mismatch"
            assert abs(angle - spec["angle"]) <= 1e-2, f"{key}:{name} angle mismatch"
            assert _dihedral_matches(dihedral, spec["dihedral"], tol=0.05), (
                f"{key}:{name} dihedral mismatch"
            )
    assert min_dist_overall >= 0.6


def test_d_mirror_relationship_all_novel_products(catalog, rebuilt_cache):
    _, product_coords = rebuilt_cache
    products = catalog["products"]
    max_error = 0.0
    pairs = 0
    for l_key, l_product in products.items():
        if l_product["chirality"] != "L" or l_product["equivalent_to"] is not None:
            continue
        d_key = f"{l_product['parent'].lower()}:{l_product['method']}"
        assert d_key in products, f"Missing D partner for {l_key}"
        d_product = products[d_key]
        assert d_product["chirality"] == "D"
        assert d_product["parent"] == l_product["parent"].lower()
        assert d_product["method"] == l_product["method"]
        assert d_product["site"] == l_product["site"]
        assert l_product["atoms"] and d_product["atoms"]
        assert len(l_product["atoms"]) == len(d_product["atoms"])
        for ls, ds in zip(l_product["atoms"], d_product["atoms"]):
            assert ls["name"] == ds["name"]
            assert ls["element"] == ds["element"]
            assert ls["refs"] == ds["refs"]
            assert ls["length"] == ds["length"]
            assert ls["angle"] == ds["angle"]
            assert _dihedral_matches(ds["dihedral"], -ls["dihedral"], tol=1e-6)
        coords_l = product_coords[l_key]
        coords_d = product_coords[d_key]
        for spec in l_product["atoms"]:
            name = spec["name"]
            l_coord = coords_l[name]
            mirrored = np.array([l_coord[0], l_coord[1], -l_coord[2]])
            error = float(np.linalg.norm(coords_d[name] - mirrored))
            max_error = max(max_error, error)
            assert error <= 1e-3, f"D/L product mirror mismatch for {l_key}/{d_key}:{name} {error:.3e}"
        pairs += 1
    assert pairs == 192
    assert max_error <= 1e-3


def test_known_chemistry_spot_checks(catalog, rebuilt_cache):
    _, product_coords = rebuilt_cache
    products = catalog["products"]
    parents = catalog["parents"]

    # General new-atom composition per method (all L and D non-alias products).
    for method in METHOD_ORDER:
        if method == "deamidation":
            continue
        for key, product in products.items():
            if product["method"] != method or product["equivalent_to"] is not None:
                continue
            new = _new_atoms(catalog, product)
            expected = list(EXPECTED_NEW_ATOMS[method])
            if method == "citrullination":
                # Citrullination removes Arg NH1 and adds O1; net atom count unchanged.
                assert [(s["name"], s["element"]) for s in new] == expected
                assert "NH1" not in {s["name"] for s in product["atoms"]}
                assert [s["name"] for s in product["atoms"]].count("O1") == 1
            else:
                assert [(s["name"], s["element"]) for s in new] == expected

    # Aliases exact mapping.
    assert {k for k, p in products.items() if p["method"] == "deamidation" and p["equivalent_to"]} == {
        "N:deamidation", "n:deamidation", "Q:deamidation", "q:deamidation",
    }
    assert {k for k, p in products.items() if p["method"] == "hydroxylation" and p["equivalent_to"]} == {
        "A:hydroxylation", "a:hydroxylation",
    }

    # Phosphorylation: P + 3 O, plausible P-O lengths, and provenance pattern.
    for key in ("S:phosphorylation", "s:phosphorylation"):
        assert products[key]["provenance"]["mode"] == "ccd_reference"
        assert products[key]["provenance"]["reference"] == "SEP"
    for key in ("T:phosphorylation", "Y:phosphorylation"):
        mode_ref = products[key]["provenance"]
        assert mode_ref["mode"] == "ccd_reference"
        assert mode_ref["reference"] == ("TPO" if key.startswith("T") else "PTR")
    for key, product in products.items():
        if product["method"] != "phosphorylation" or product["equivalent_to"] is not None:
            continue
        elements = [s["element"] for s in _new_atoms(catalog, product)]
        assert elements.count("P") == 1 and elements.count("O") == 3
        coords = product_coords[key]
        for o_name in ("O1", "O2", "O3"):
            d = float(np.linalg.norm(coords["P1"] - coords[o_name]))
            assert 1.40 <= d <= 1.65
        if product["parent"].upper() not in {"S", "T", "Y"}:
            assert product["provenance"]["mode"] == "template"

    # Sulfation: S + 3 O; Tyr uses TYS CCD reference, others template.
    for key in ("Y:sulfation", "y:sulfation"):
        assert products[key]["provenance"]["mode"] == "ccd_reference"
        assert products[key]["provenance"]["reference"] == "TYS"
    for key, product in products.items():
        if product["method"] != "sulfation" or product["equivalent_to"] is not None:
            continue
        elements = [s["element"] for s in _new_atoms(catalog, product)]
        assert elements.count("S") == 1 and elements.count("O") == 3
        assert all(1.35 <= s["length"] <= 1.60 for s in _new_atoms(catalog, product) if s["element"] == "O")
        if product["parent"].upper() != "Y":
            assert product["provenance"]["mode"] == "template"

    # Halogenation elements/names.
    for method, name, elem in (
        ("fluorination", "F1", "F"),
        ("chlorination", "CL1", "CL"),
        ("bromination", "BR1", "BR"),
        ("iodination", "I1", "I"),
    ):
        for key, product in products.items():
            if product["method"] != method:
                continue
            new = _new_atoms(catalog, product)
            assert len(new) == 1
            assert new[0]["name"] == name and new[0]["element"] == elem
            assert new[0]["length"] <= 2.6

    # Hydroxylation: non-alias products add one oxygen; A/a are aliases.
    for key, product in products.items():
        if product["method"] == "hydroxylation" and product["equivalent_to"] is None:
            new = _new_atoms(catalog, product)
            assert len(new) == 1 and new[0]["element"] == "O"
            assert product["parent"].upper() not in {"G", "S", "C"}

    # Nitration: N + 2 O, planar nitro geometry.
    for key, product in products.items():
        if product["method"] != "nitration":
            continue
        new = _new_atoms(catalog, product)
        assert [(s["name"], s["element"]) for s in new] == [("N1", "N"), ("O1", "O"), ("O2", "O")]
        coords = product_coords[key]
        site = product["site"]
        assert abs(_angle_deg(coords["O1"], coords["N1"], coords["O2"]) - 124.0) <= 0.5
        assert abs(_angle_deg(coords[site], coords["N1"], coords["O1"]) - 118.0) <= 0.5
        assert abs(_angle_deg(coords[site], coords["N1"], coords["O2"]) - 118.0) <= 0.5
        # The nitro group N1/O1/O2 plus the aromatic site must remain locally
        # planar; F/W/H nitro groups lie in the ring plane, while Tyr CE1 is
        # twisted 45 deg about CE1-N1 to avoid the ortho-OH close contact.
        ring = [s["refs"] for s in new if s["name"] == "N1"][0]
        nitro_points = np.array([coords[name] for name in ("N1", "O1", "O2", site)])
        centered = nitro_points - nitro_points.mean(axis=0)
        assert np.linalg.svd(centered, compute_uv=False)[-1] <= 1e-3
        ring_normal = np.cross(
            coords[ring[1]] - coords[ring[0]], coords[site] - coords[ring[1]]
        )
        nitro_normal = np.cross(
            coords["O1"] - coords["N1"], coords["O2"] - coords["N1"]
        )
        ring_normal = ring_normal / np.linalg.norm(ring_normal)
        nitro_normal = nitro_normal / np.linalg.norm(nitro_normal)
        plane_twist = math.degrees(
            math.acos(min(1.0, abs(float(np.dot(ring_normal, nitro_normal)))))
        )
        expected_twist = 45.0 if product["parent"].upper() == "Y" else 0.0
        assert abs(plane_twist - expected_twist) <= 0.5

    # Carbonyl/acyl-like groups have planar carbonyl geometry.
    for method, cname, oname in (
        ("formylation", "C1", "O1"),
        ("acetylation", "C1", "O1"),
        ("carbamoylation", "C1", "O1"),
        ("malonylation", "C1", "O1"),
    ):
        for key, product in products.items():
            if product["method"] != method or product["equivalent_to"] is not None:
                continue
            specs = {s["name"]: s for s in product["atoms"]}
            assert cname in specs and oname in specs
            coords = product_coords[key]
            # C=O length 1.20-1.25 A
            assert 1.20 <= specs[oname]["length"] <= 1.25
            assert 1.20 <= float(np.linalg.norm(coords[cname] - coords[oname])) <= 1.25

    # Benzylation: 7 new carbons forming a planar regular phenyl ring.
    for key, product in products.items():
        if product["method"] != "benzylation":
            continue
        new = _new_atoms(catalog, product)
        assert len(new) == 7 and all(s["element"] == "C" for s in new)
        coords = product_coords[key]
        ring_names = ["C2", "C3", "C4", "C5", "C6", "C7"]
        for i in range(6):
            a = ring_names[i]
            b = ring_names[(i + 1) % 6]
            dist = float(np.linalg.norm(coords[a] - coords[b]))
            assert abs(dist - 1.395) <= 0.01, f"{key} phenyl bond {a}-{b} = {dist:.3f}"
        # Ring is planar: all six ring atoms coplanar within 0.05 A of best plane.
        ring_coords = np.array([coords[name] for name in ring_names])
        centroid = ring_coords.mean(axis=0)
        centered = ring_coords - centroid
        _, singular_values, _ = np.linalg.svd(centered)
        assert singular_values[-1] <= 1e-3

    # Acetylation/methylation reference provenance.
    for key in ("K:acetylation", "k:acetylation"):
        assert products[key]["provenance"]["mode"] == "ccd_reference"
        assert products[key]["provenance"]["reference"] == "ALY"
    for key in ("K:methylation", "k:methylation"):
        assert products[key]["provenance"]["mode"] == "ccd_reference"
        assert products[key]["provenance"]["reference"] == "MLY"
    for key, product in products.items():
        if product["method"] == "acetylation" and product["parent"].upper() != "K":
            assert product["provenance"]["mode"] == "template"
        if product["method"] == "methylation" and product["parent"].upper() != "K":
            assert product["provenance"]["mode"] == "template"

    # Oxidation: Cys sulfenic acid (+O, CSO reference), Met sulfoxide (+O, adapted MHO template).
    for key in ("C:oxidation", "c:oxidation"):
        assert products[key]["provenance"]["mode"] == "ccd_reference"
        assert products[key]["provenance"]["reference"] == "CSO"
    for key in ("M:oxidation", "m:oxidation"):
        assert products[key]["provenance"]["mode"] == "template"
        assert "MHO" in products[key]["provenance"]["reference"]
        coords = product_coords[key]
        assert float(np.linalg.norm(coords["SD"] - coords["O1"])) <= 1.45
        # Adapted dihedral avoids a clash with the parent CE atom.
        assert float(np.linalg.norm(coords["CE"] - coords["O1"])) >= 2.0

    # Sulfhydration: Cys persulfide (+S, S-S length ~2.05 A).
    for key in ("C:sulfhydration", "c:sulfhydration"):
        product = products[key]
        new = _new_atoms(catalog, product)
        assert len(new) == 1 and new[0]["name"] == "S1" and new[0]["element"] == "S"
        coords = product_coords[key]
        assert abs(float(np.linalg.norm(coords["SG"] - coords["S1"])) - 2.05) <= 0.01

    # Citrullination: O1 replaces NH1; CCD CIR reference; CZ-O1 ~1.215 A.
    for key in ("R:citrullination", "r:citrullination"):
        product = products[key]
        assert product["equivalent_to"] is None
        assert product["provenance"]["mode"] == "ccd_reference"
        assert product["provenance"]["reference"] == "CIR"
        coords = product_coords[key]
        assert "NH1" not in {s["name"] for s in product["atoms"]}
        assert abs(float(np.linalg.norm(coords["CZ"] - coords["O1"])) - 1.215) <= 0.005
        assert abs(_angle_deg(coords["NE"], coords["CZ"], coords["O1"]) - 119.988) <= 0.05

    # Deamidation alias notes/structure.
    for key in ("N:deamidation", "Q:deamidation"):
        assert products[key]["provenance"]["mode"] == "standard_alias"
        assert products[key]["atoms"] == []
        assert products[key]["pdb_name"] in {"ASP", "GLU"}

    # C-H substitution sites match the exact 17/4 parent maps.
    c_h_methods = ["hydroxylation", "fluorination", "chlorination", "bromination", "iodination"]
    for method in c_h_methods:
        expected_parents = set(EXPECTED_SITES_L[method])
        actual_parents = {p["parent"].upper() for p in products.values() if p["method"] == method}
        assert actual_parents == expected_parents
        assert "S" not in expected_parents and "C" not in expected_parents and "G" not in expected_parents
    nitration_parents = {p["parent"].upper() for p in products.values() if p["method"] == "nitration"}
    assert nitration_parents == {"F", "Y", "W", "H"}
    assert _new_atoms(catalog, products["F:nitration"])[0]["name"] == "N1"
    assert parents["G"]["sidechain_atoms"] == []


def test_provenance_ccd_product_matrix(catalog):
    products = catalog["products"]
    ccd_products = {
        k for k, p in products.items() if p["provenance"]["mode"] == "ccd_reference"
    }
    expected_ccd_products = {
        "S:phosphorylation", "s:phosphorylation",
        "T:phosphorylation", "t:phosphorylation",
        "Y:phosphorylation", "y:phosphorylation",
        "Y:sulfation", "y:sulfation",
        "K:acetylation", "k:acetylation",
        "K:methylation", "k:methylation",
        "C:oxidation", "c:oxidation",
        "R:citrullination", "r:citrullination",
    }
    assert ccd_products == expected_ccd_products
    # D products explicitly state they are mirrored from the L template.
    for key, product in products.items():
        if product["chirality"] == "D" and product["equivalent_to"] is None:
            assert "mirror" in product["provenance"]["notes"].lower()
        if product["provenance"]["mode"] == "template":
            assert product["provenance"]["reference"] != ""


def test_catalog_is_reproducible_from_generator_script(catalog):
    assert SCRIPT_PATH.is_file()
    script_text = SCRIPT_PATH.read_text(encoding="utf-8")
    assert "residue_library.json" in script_text
    assert "--verify-ccd" in script_text
    spec = importlib.util.spec_from_file_location("_build_residue_library", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    regenerated = module.build_catalog()
    assert regenerated == catalog
    summary = module.validate_catalog(regenerated)
    assert summary["products"] == 390
    assert summary["novel_l"] == 192
    assert summary["novel_d"] == 192
    assert summary["aliases"] == 6
    assert summary["parent_max_error_l"] <= 1e-6
    assert summary["parent_max_error_d"] <= 1e-6
    assert summary["max_mirror_error"] <= 1e-3
