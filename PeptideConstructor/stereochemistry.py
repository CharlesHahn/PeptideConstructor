"""Alternate stereoisomer enumeration for built-in modified-residue products.

This module adds rigorous, data-driven generation of the *alternate*
stereoisomer of built-in library products whose modification creates a single
new tetrahedral stereocenter with four distinct ligands. It is deliberately
separate from the builder/API/CLI wiring: callers ask which variants exist,
obtain an alternate :class:`~PeptideConstructor.residue_spec.ResidueSpec`, and
materialise a :class:`~PeptideConstructor.residue_spec.SpecGeo` for the chosen
variant.

Supported product classes (verified structurally from the library spec data)
----------------------------------------------------------------------------
1. C-H substitution (``hydroxylation``, ``fluorination``, ``chlorination``,
   ``bromination``, ``iodination``) at aliphatic CH2 side-chain carbon sites
   whose parent heavy-atom graph has exactly two distinct heavy neighbours and
   whose product adds exactly one terminal substituent atom attached to that
   site. In the built-in library this is Pro CG and the CB of Arg, Asn, Asp,
   Gln, Glu, Leu, Lys and Met (both L and D; 90 products in total). Each
   product replaces one of the two hydrogens at a CH2 site (diastereotopic in
   an already chiral residue) and is therefore a stereocenter with three
   distinct heavy substituents plus one implied hydrogen.
2. Methionine oxidation (``M:oxidation``, ``m:oxidation``): the product is a
   sulfoxide whose sulfur SD carries two distinct carbon substituents (CG and
   CE), one terminal oxygen (O1) and a lone pair, so SD is a stereogenic
   sulfur center. The alternate configuration reflects the terminal O across
   the plane through CG-SD-CE.
3. Methionine ethylation (``M:ethylation``, ``m:ethylation``): the product is
   a sulfonium whose sulfur SD carries three distinct carbon substituents
   (CG, CE and the ethyl C1-C2 group) plus a lone pair. The alternate
   configuration reflects the whole C1-C2 subtree across the plane through
   CG-SD-CE.

Products that are explicitly **not** eligible (and why, verified from spec
data rather than key-name assumptions)
---------------------------------------------------------------------------
* Aromatic C-H substitution (Phe CE1, His CE1, Trp CZ2, Tyr CE1): the new
  substituent lies in the plane of the aromatic ring (out-of-plane distance
  ~0.00 A, bond angles ~120-126 deg); reflecting it across the neighbour
  plane would leave it unchanged, so no tetrahedral stereocenter can be
  inverted.
* Ala CB and Thr CG2 C-H substitution: only one parent heavy neighbour (CH3
  carbon); the substituted site has two identical hydrogens and is not
  stereogenic.
* Val CB C-H substitution: three parent heavy neighbours and two identical
  methyl groups (CG1/CG2); not an alternate epimer at a new center.
* Ile CB C-H substitution products do exist in the built-in library, but
  their CB is a CH with three parent heavy neighbours (CA, CG1, CG2) that
  becomes a quaternary substituted center. They are outside the two-parent-
  neighbour CH2 policy used here: reflecting the new substituent across a
  plane defined by only two of the three parent neighbours would not keep
  the bond angle to the third parent neighbour invariant, and this module
  does not generate an alternate for them. (Chemically the substituted Ile
  CB is a stereocenter; it is simply not supported by this construction.)
* Ala hydroxylation (``A:hydroxylation``, ``a:hydroxylation``) is a
  standard-equivalent alias for Ser and has no novel spec atoms.
* Cys oxidation (``C:oxidation``, ``c:oxidation``) is a sulfenic acid whose
  sulfur SG has only one parent heavy neighbour (CB); not stereogenic.
* Met methylation (``M:methylation``, ``m:methylation``): the sulfur SD has
  three heavy substituents, but CE and the new C1 are both terminal methyl
  carbons (constitutionally identical), so the sulfonium center is achiral.
* All other built-in modification methods (acylation, phosphorylation,
  methylation, etc.), standard residues, caps, aliases, custom residues and
  CCD components do not admit an alternate stereoisomer under these rules.

Method and checks
-----------------
For an eligible product in its default configuration, coordinates are built
in the standard builder local frame from ``SpecGeo(spec, geometry(parent))``.
Parent connectivity is taken from the parent AtomSpec placement tree plus
backbone bonds and ring-closure bonds inferred from the parent heavy-atom
coordinates (covalent-radii proximity), so cyclic sites such as Pro CG are
evaluated on the true heavy-atom graph.

The alternate is produced by pointing every target atom (the new substituent
root and all of its downstream new atoms) across the reflection plane defined
by the site atom and its two parent heavy neighbours, keeping all bond
lengths/angles/internal geometry. Only the reflected atoms' ``AtomSpec``
length/angle/dihedral values are recomputed from the reflected Cartesian
coordinates (same reference atoms and order), rounded to 6 decimals; all
other ``AtomSpec`` entries are copied unchanged. The alternate spec is then
validated before it is returned:

* reconstruction through ``initialize_res(SpecGeo(alt_spec))`` reproduces the
  reflected coordinates within 1e-4 A and fixed atoms within 1e-4 A;
* bond lengths and angles are invariant within 1e-4 (A/deg) for every atom;
* the signed triple-product volume at the stereocenter flips sign and
  matches the negated default volume; the volume is non-degenerate;
* CA chirality (signed volume ``N-CA-C-CB``) is unchanged;
* no nonbonded heavy-atom pair (graph distance >= 3) is closer than the
  1.8 A near-overlap guard (this guard only rejects essentially overlapping
  atoms; it is **not** a physical clash-free guarantee);
* the alternate spec differs from the default in coordinates/dihedrals while
  preserving key, pdb_name, parent, chirality, method, site, rotamer
  dihedrals and atom order/elements/refs.

The generated spec carries ``provenance["stereoisomer"]`` with honest
metadata (method, site atom, reference atoms, reflected atoms, chiral
volumes, reconstruction/geometry preservation errors, notes, and full steric
contact audits for both the alternate and default variants in
``steric_contacts`` / ``default_steric_contacts``). Each steric contact audit
includes all product heavy atoms (backbone N/CA/C/O plus every side-chain
atom) and excludes bonded 1-2 and 1-3 pairs (heavy-atom graph distance >= 3
bonds, matching the existing ``min_nonbonded_distance_angstrom`` definition).
Element-pair vdW ratios use Bondi radii. Short contacts below 2.7 A or with a
vdW ratio below 0.85 are reported explicitly (``clash_warning`` /
``default_clash_warning``) rather than silently rejected: the fixed-template
reflected epimer is not energy-minimized and may retain short heavy-atom
contacts from the parent template or from the reflection. The 1.8 A
generation cutoff is only a near-overlap guard, not a physical clash-free
guarantee. No absolute R/S descriptor or biological stereospecificity is
claimed. The key and PDB residue name are unchanged, so downstream
manifest/CLI/API integration must record the selected variant explicitly;
this module only provides the stereochemistry data and helpers.

Limitations
-----------
* Built-in novel library products only. Standard residues, caps, aliases,
  custom ``"custom:<ID>"`` residues and CCD ``"ccd:<ID>"`` components are
  rejected (clear ``ValueError`` / ineligible explanation).
* Only the stereocenter classes described above are supported. No attempt is
  made to invert pre-existing chiral centers elsewhere in a residue.
* The reflected epimer shares the default backbone and parent side-chain
  conformation; no conformational search, rotamer optimisation, force-field
  treatment or experimental validation is performed. Alternate geometries
  can differ in conformation from CCD/experimental reference structures even
  when they have the opposite configuration at the target center. In
  particular, the fixed-template reflected epimer is not energy-minimized
  and can contain short nonbonded heavy-atom contacts that are reported
  honestly in provenance; the 1.8 A guard is only a near-overlap guard, not
  a clash-free guarantee.
* Stereocenter detection relies on heavy-atom connectivity and the library's
  tetrahedral geometry templates; the geometry library does not store bond
  orders or formal charges (for example sulfoxide/sulfonium charge states),
  so no charge-based or CIP-based stereochemical assignment is attempted.
* This module has no dependency on RDKit and does not import it.
"""

from __future__ import annotations

import copy
import json
import math
from dataclasses import replace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from . import residue_library
from .constants import BACKBONE_ATOM_NAMES, CAP_RESIDUES
from .Geometry import Geo, geometry
from .PeptideBuilder import initialize_res
from .residue_spec import AtomSpec, ResidueSpec, SpecGeo

__all__ = [
    "ALTERNATE_VARIANT",
    "DEFAULT_VARIANT",
    "STEREOISOMER_VARIANTS",
    "alternate_stereoisomer_spec",
    "apply_stereoisomer",
    "has_alternate_stereoisomer",
    "stereoisomer_eligibility",
    "stereoisomer_geo",
    "stereoisomer_variants",
    "validate_stereoisomer_variant",
]

DEFAULT_VARIANT = "default"
ALTERNATE_VARIANT = "alternate"
STEREOISOMER_VARIANTS = (DEFAULT_VARIANT, ALTERNATE_VARIANT)

_BACKBONE_ATOMS = BACKBONE_ATOM_NAMES
_CH_METHODS = (
    "hydroxylation",
    "fluorination",
    "chlorination",
    "bromination",
    "iodination",
)
_CH_EXPECTED_ELEMENTS = {
    "hydroxylation": "O",
    "fluorination": "F",
    "chlorination": "CL",
    "bromination": "BR",
    "iodination": "I",
}
_COVALENT_RADII = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}
_RING_BOND_TOLERANCE = 0.4

_GEOMETRY_DECIMALS = 6
_LENGTH_RANGE = (0.5, 3.5)
_ANGLE_RANGE = (30.0, 180.0)
_DIHEDRAL_RANGE = (-360.0, 360.0)

_MIN_OUT_OF_PLANE_DISTANCE = 0.2
_TETRAHEDRAL_ANGLE_RANGE = (95.0, 118.0)
_CHIRAL_VOLUME_MIN = 0.1
_RECONSTRUCTION_TOLERANCE = 1e-4
_GEOMETRY_PRESERVATION_TOLERANCE = 1e-4
_CHIRAL_VOLUME_TOLERANCE = 1e-3
# Near-overlap guard only: rejects atoms essentially on top of each other.
# It is NOT a physical clash-free criterion; physical short contacts are
# reported via _SHORT_CONTACT_DISTANCE_CUTOFF/_SHORT_CONTACT_VDW_RATIO_CUTOFF
# in provenance instead of rejecting otherwise valid alternates.
_CLASH_CUTOFF = 1.8

# Honest steric-contact reporting thresholds (Bondi/vdW radii in angstrom).
_SHORT_CONTACT_DISTANCE_CUTOFF = 2.7
_SHORT_CONTACT_VDW_RATIO_CUTOFF = 0.85
_VDW_RADII = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
}
_VDW_RADIUS_FALLBACK = 1.70
_STERIC_CONTACT_DEFINITION = (
    "Nonbonded heavy-atom contacts are evaluated on the isolated residue "
    "geometry in the standard builder local frame "
    "(initialize_res(SpecGeo(spec, geometry(parent)))), the same frame used "
    "for geometry verification and min_nonbonded_distance_angstrom; backbone "
    "O is the initial local carbonyl O before peptide-embedded repositioning. "
    "Heavy atoms are backbone N/CA/C/O plus every product side-chain atom. "
    "A pair is nonbonded when its shortest-path heavy-atom graph distance is "
    ">= 3 bonds (1-2 and 1-3 pairs excluded; 1-4 and longer pairs included); "
    "graph edges are backbone N-CA, CA-C and C-O, every AtomSpec refs[2]-atom "
    "edge, and parent ring-closure/benzyl edges inferred from covalent-radii "
    "proximity. vdW ratio = distance / (r_i + r_j) with Bondi radii "
    "(angstrom) C 1.70, N 1.55, O 1.52, S 1.80, P 1.80, F 1.47, Cl 1.75, "
    "Br 1.85, I 1.98; other elements fall back to 1.70 A. Short contacts "
    "are flagged when distance < 2.7 A or vdW ratio < 0.85. The 1.8 A "
    "generation cutoff is only a near-overlap guard, not a physical "
    "clash-free guarantee."
)

_CATEGORY_CH = "c_h_substitution"
_CATEGORY_OXIDATION = "sulfoxide"
_CATEGORY_ETHYLATION = "sulfonium"


# ---------------------------------------------------------------------------
# Small geometry helpers (same conventions as the builder/rotamers)
# ---------------------------------------------------------------------------


def _angle_degrees(point_a, point_b, point_c) -> float:
    u = np.asarray(point_a, dtype=float) - np.asarray(point_b, dtype=float)
    v = np.asarray(point_c, dtype=float) - np.asarray(point_b, dtype=float)
    norm_u = float(np.linalg.norm(u))
    norm_v = float(np.linalg.norm(v))
    if norm_u <= 0.0 or norm_v <= 0.0:
        raise ValueError("degenerate angle: coincident atoms")
    cosine = float(np.dot(u, v) / (norm_u * norm_v))
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _dihedral_degrees(point_a, point_b, point_c, point_d) -> float:
    p0 = np.asarray(point_a, dtype=float)
    p1 = np.asarray(point_b, dtype=float)
    p2 = np.asarray(point_c, dtype=float)
    p3 = np.asarray(point_d, dtype=float)
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    norm_b1 = float(np.linalg.norm(b1))
    if norm_b1 <= 0.0:
        raise ValueError("degenerate dihedral: coincident atoms")
    b1_unit = b1 / norm_b1
    v = b0 - float(np.dot(b0, b1_unit)) * b1_unit
    w = b2 - float(np.dot(b2, b1_unit)) * b1_unit
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1_unit, v), w))
    if abs(x) < 1e-15 and abs(y) < 1e-15:
        raise ValueError("degenerate dihedral: undefined torsion angle")
    return math.degrees(math.atan2(y, x))


def _chiral_volume(site, ligand_a, ligand_b, ligand_c, coords) -> float:
    center = np.asarray(coords[site], dtype=float)
    u = np.asarray(coords[ligand_a], dtype=float) - center
    v = np.asarray(coords[ligand_b], dtype=float) - center
    w = np.asarray(coords[ligand_c], dtype=float) - center
    return float(np.dot(np.cross(u, v), w))


def _plane_normal(point_site, point_a, point_b) -> np.ndarray:
    site = np.asarray(point_site, dtype=float)
    first = np.asarray(point_a, dtype=float) - site
    second = np.asarray(point_b, dtype=float) - site
    normal = np.cross(first, second)
    norm = float(np.linalg.norm(normal))
    if norm <= 1e-8:
        raise ValueError(
            "reference atoms are collinear with the site atom; reflection "
            "plane is undefined"
        )
    return normal / norm


def _signed_plane_distance(point, point_site, point_a, point_b) -> float:
    normal = _plane_normal(point_site, point_a, point_b)
    return float(
        np.dot(np.asarray(point, dtype=float) - np.asarray(point_site, dtype=float), normal)
    )


def _reflect_point(point, point_site, point_a, point_b) -> np.ndarray:
    normal = _plane_normal(point_site, point_a, point_b)
    site = np.asarray(point_site, dtype=float)
    value = np.asarray(point, dtype=float)
    distance = float(np.dot(value - site, normal))
    reflected = value - 2.0 * distance * normal
    if not np.isfinite(reflected).all():
        raise ValueError("reflection produced non-finite coordinates")
    return reflected


def _round_geometry_value(value, label, bounds) -> float:
    if not math.isfinite(value):
        raise ValueError("{} must be finite, got {!r}".format(label, value))
    rounded = round(float(value), _GEOMETRY_DECIMALS)
    if rounded == 0.0:
        rounded = 0.0
    low, high = bounds
    if rounded < low or rounded > high:
        raise ValueError(
            "{} value {!r} is outside supported range [{}, {}]".format(
                label, rounded, low, high
            )
        )
    return float(rounded)


# ---------------------------------------------------------------------------
# Resolution and structural helpers
# ---------------------------------------------------------------------------


def _provenance_mode(spec: ResidueSpec) -> Optional[str]:
    provenance = spec.provenance
    if isinstance(provenance, Mapping):
        mode = provenance.get("mode")
        if isinstance(mode, str):
            return mode
    return None


def _has_stereoisomer_metadata(spec: ResidueSpec) -> bool:
    provenance = spec.provenance
    return isinstance(provenance, Mapping) and "stereoisomer" in provenance


def _is_alternate_spec(spec: ResidueSpec) -> bool:
    if not isinstance(spec.provenance, Mapping):
        return False
    metadata = spec.provenance.get("stereoisomer")
    return isinstance(metadata, Mapping) and metadata.get("variant") == ALTERNATE_VARIANT


def _standard_pdb_name(key: str) -> Optional[str]:
    try:
        return residue_library.pdb_name_for_key(key)
    except (ValueError, KeyError):
        return None


def _spec_kind(spec: ResidueSpec, key: Optional[str] = None) -> str:
    lookup_key = key if key is not None else spec.key
    if isinstance(lookup_key, str):
        if lookup_key.startswith("ccd:"):
            return "ccd"
        if lookup_key.startswith("custom:"):
            return "custom"
    mode = _provenance_mode(spec)
    if mode == "ccd":
        return "ccd"
    if mode in ("user", "custom"):
        return "custom"
    if spec.equivalent_to is not None:
        return "alias"
    if residue_library.is_library_key(spec.key):
        return "library_product"
    return "custom"


def _resolve_residue_argument(residue, catalog=None) -> Dict[str, Any]:
    """Resolve a key/spec/SpecGeo into a normalized description dict."""
    if isinstance(residue, SpecGeo):
        spec = residue.spec
        kind = _spec_kind(spec)
        return {
            "spec": spec,
            "kind": kind,
            "key": spec.key,
            "pdb_name": spec.pdb_name,
            "already_alternate": _is_alternate_spec(spec),
        }
    if isinstance(residue, ResidueSpec):
        kind = _spec_kind(residue)
        return {
            "spec": residue,
            "kind": kind,
            "key": residue.key,
            "pdb_name": residue.pdb_name,
            "already_alternate": _is_alternate_spec(residue),
        }
    if isinstance(residue, Geo):
        key = getattr(residue, "residue_name", None)
        return {
            "spec": None,
            "kind": "standard",
            "key": key,
            "pdb_name": _standard_pdb_name(key) if isinstance(key, str) else None,
            "already_alternate": False,
            "geometry_object": True,
        }
    if not isinstance(residue, str) or not residue:
        raise ValueError(
            "Residue must be a non-empty residue key string, ResidueSpec or "
            "SpecGeo, got {!r}".format(residue)
        )
    key = residue
    effective_catalog = residue_library if catalog is None else catalog
    if catalog is None:
        if residue_library.is_standard_key(key):
            kind = "cap" if key in CAP_RESIDUES else "standard"
            return {
                "spec": None,
                "kind": kind,
                "key": key,
                "pdb_name": _standard_pdb_name(key),
                "already_alternate": False,
            }
        if residue_library.is_alias_key(key):
            equivalent = residue_library.resolve_key(key)[1]
            return {
                "spec": None,
                "kind": "alias",
                "key": key,
                "pdb_name": _standard_pdb_name(key),
                "already_alternate": False,
                "equivalent_to": equivalent,
            }
        if key.startswith("custom:") or key.startswith("ccd:"):
            raise ValueError(
                "Residue key {!r} requires a ResidueCatalog with custom/"
                "CCD support; only built-in library products support "
                "alternate stereoisomer enumeration".format(key)
            )
        try:
            spec = residue_library.get_residue_spec(key)
        except ValueError as error:
            raise ValueError(
                "Unknown residue key {!r}: {}".format(key, error)
            ) from error
        return {
            "spec": spec,
            "kind": "library_product",
            "key": spec.key,
            "pdb_name": spec.pdb_name,
            "already_alternate": _is_alternate_spec(spec),
        }
    try:
        resolved_kind, resolved_value = effective_catalog.resolve_key(key)
    except ValueError as error:
        raise ValueError(
            "Unknown residue key {!r}: {}".format(key, error)
        ) from error
    if resolved_kind == "standard":
        is_alias = False
        is_alias_fn = getattr(effective_catalog, "is_alias_key", None)
        if callable(is_alias_fn):
            try:
                is_alias = bool(is_alias_fn(key))
            except Exception:
                is_alias = False
        else:
            is_alias = residue_library.is_alias_key(key)
        if is_alias:
            kind = "alias"
        elif key in CAP_RESIDUES or resolved_value in CAP_RESIDUES:
            kind = "cap"
        else:
            kind = "standard"
        pdb_name = _standard_pdb_name(key)
        if pdb_name is None:
            pdb_name = _standard_pdb_name(resolved_value)
        return {
            "spec": None,
            "kind": kind,
            "key": key,
            "pdb_name": pdb_name,
            "already_alternate": False,
        }
    spec = resolved_value
    kind = _spec_kind(spec, key)
    return {
        "spec": spec,
        "kind": kind,
        "key": spec.key,
        "pdb_name": spec.pdb_name,
        "already_alternate": _is_alternate_spec(spec),
    }


def _validate_spec_tree(spec: ResidueSpec) -> None:
    placed = set(_BACKBONE_ATOMS)
    seen = set()
    for index, atom in enumerate(spec.atoms):
        if not isinstance(atom, AtomSpec):
            raise ValueError(
                "Residue {!r} atom index {} is not an AtomSpec".format(
                    spec.key, index
                )
            )
        if not atom.name:
            raise ValueError(
                "Residue {!r} atom index {} has an empty atom name".format(
                    spec.key, index
                )
            )
        if atom.name in seen or atom.name in placed:
            raise ValueError(
                "Residue {!r} has duplicate atom name {!r}".format(
                    spec.key, atom.name
                )
            )
        refs = tuple(atom.refs)
        if len(refs) != 3:
            raise ValueError(
                "Residue {!r} atom {!r} must reference exactly three "
                "already placed atoms".format(spec.key, atom.name)
            )
        missing = [ref for ref in refs if ref not in placed]
        if missing:
            raise ValueError(
                "Residue {!r} atom {!r} references unplaced atom(s) "
                "{}".format(spec.key, atom.name, missing)
            )
        for field_name in ("length", "angle", "dihedral"):
            value = getattr(atom, field_name)
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise ValueError(
                    "Residue {!r} atom {!r} has non-numeric {} {!r}".format(
                        spec.key, atom.name, field_name, value
                    )
                )
            if not math.isfinite(float(value)):
                raise ValueError(
                    "Residue {!r} atom {!r} has non-finite {} {!r}".format(
                        spec.key, atom.name, field_name, value
                    )
                )
        if not isinstance(atom.element, str) or not atom.element.strip():
            raise ValueError(
                "Residue {!r} atom {!r} has invalid element {!r}".format(
                    spec.key, atom.name, atom.element
                )
            )
        seen.add(atom.name)
        placed.add(atom.name)


def _build_spec_coordinates(spec: ResidueSpec) -> Dict[str, np.ndarray]:
    """Build default coordinates for a spec in the standard local frame."""
    try:
        parent_geo = geometry(spec.parent)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Residue {!r} has unsupported parent geometry {!r}: {}".format(
                spec.key, spec.parent, error
            )
        ) from error
    structure = initialize_res(SpecGeo(spec, parent_geo))
    residue = list(list(structure[0])[0])[0]
    coords = {
        atom.get_name(): np.asarray(atom.get_coord(), dtype=float)
        for atom in residue.get_atoms()
    }
    expected = list(_BACKBONE_ATOMS) + [atom.name for atom in spec.atoms]
    if list(coords) != expected:
        raise ValueError(
            "Residue {!r} built coordinates do not match its atom list".format(
                spec.key
            )
        )
    for name, coord in coords.items():
        if not np.isfinite(coord).all():
            raise ValueError(
                "Residue {!r} atom {!r} has non-finite coordinates".format(
                    spec.key, name
                )
            )
    return coords


def _parent_atom_specs(spec: ResidueSpec) -> Tuple[AtomSpec, ...]:
    try:
        return tuple(residue_library.get_parent_sidechain_atoms(spec.parent))
    except (ValueError, FileNotFoundError) as error:
        raise ValueError(
            "Residue {!r} has unsupported parent {!r}: {}".format(
                spec.key, spec.parent, error
            )
        ) from error


def _canonical_edge(a: str, b: str) -> Tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def _build_parent_graph(
    parent_atoms: Sequence[AtomSpec],
    coords: Dict[str, np.ndarray],
):
    edges = set()
    for pair in (("N", "CA"), ("CA", "C"), ("C", "O")):
        edges.add(_canonical_edge(*pair))
    for atom in parent_atoms:
        edges.add(_canonical_edge(atom.name, atom.refs[2]))
    elements = {"N": "N", "CA": "C", "C": "C", "O": "O"}
    for atom in parent_atoms:
        elements[atom.name] = atom.element.strip().upper()
    order = list(_BACKBONE_ATOMS) + [atom.name for atom in parent_atoms]
    known = [name for name in order if name in coords]
    for index, first in enumerate(known):
        for second in known[index + 1 :]:
            if _canonical_edge(first, second) in edges:
                continue
            distance = float(
                np.linalg.norm(coords[first] - coords[second])
            )
            threshold = (
                _COVALENT_RADII.get(elements[first], 0.0)
                + _COVALENT_RADII.get(elements[second], 0.0)
                + _RING_BOND_TOLERANCE
            )
            if distance <= threshold:
                edges.add(_canonical_edge(first, second))
    return edges, elements, order


def _adjacency(edges, nodes: Sequence[str]) -> Dict[str, List[str]]:
    adjacency = {name: [] for name in nodes}
    for first, second in edges:
        if first in adjacency and second in adjacency:
            adjacency[first].append(second)
            adjacency[second].append(first)
    return adjacency


def _wl_colors(
    nodes: Sequence[str], elements: Mapping[str, str], adjacency
) -> Dict[str, int]:
    """Conservative Weisfeiler-Lehman color refinement on the heavy graph."""
    signatures = {
        node: (elements[node], len(adjacency[node])) for node in nodes
    }
    unique = sorted({signature for signature in signatures.values()})
    color_map = {signature: index for index, signature in enumerate(unique)}
    colors = {node: color_map[signatures[node]] for node in nodes}
    previous_classes = {
        tuple(sorted(node for node in nodes if colors[node] == color))
        for color in set(colors.values())
    }
    for _ in range(len(nodes) + 1):
        refined = {
            node: (
                colors[node],
                tuple(
                    sorted(
                        colors[neighbor]
                        for neighbor in adjacency[node]
                    )
                ),
            )
            for node in nodes
        }
        unique = sorted(set(refined.values()))
        color_map = {signature: index for index, signature in enumerate(unique)}
        new_colors = {node: color_map[refined[node]] for node in nodes}
        classes = {
            tuple(sorted(node for node in nodes if new_colors[node] == color))
            for color in set(new_colors.values())
        }
        colors = new_colors
        if classes == previous_classes:
            return colors
        previous_classes = classes
    return colors


def _graph_distances(
    nodes: Sequence[str], adjacency: Mapping[str, Sequence[str]]
) -> Dict[str, Dict[str, int]]:
    distances: Dict[str, Dict[str, int]] = {}
    for source in nodes:
        local = {source: 0}
        frontier = [source]
        while frontier:
            next_frontier = []
            for current in frontier:
                for neighbor in adjacency[current]:
                    if neighbor not in local:
                        local[neighbor] = local[current] + 1
                        next_frontier.append(neighbor)
            frontier = next_frontier
        distances[source] = local
    return distances


def _vdw_radius(element: str) -> float:
    """Return the Bondi/vdW radius in angstrom for an element symbol."""
    if not isinstance(element, str):
        return _VDW_RADIUS_FALLBACK
    return _VDW_RADII.get(element.strip().upper(), _VDW_RADIUS_FALLBACK)


def _steric_contact_audit(
    coords: Mapping[str, np.ndarray],
    nodes: Sequence[str],
    elements: Mapping[str, str],
    graph_distances: Mapping[str, Mapping[str, int]],
    *,
    label: str,
) -> Dict[str, Any]:
    """Return a JSON-safe nonbonded heavy-atom contact audit for one variant.

    Pairs are included when their heavy-atom graph distance is >= 3 bonds
    (1-2 and 1-3 pairs excluded, matching the existing
    ``min_nonbonded_distance_angstrom`` definition). Distances are measured
    in the isolated template coordinates used for geometry verification.
    """
    raw_entries = []
    for index, first in enumerate(nodes):
        for second in nodes[index + 1 :]:
            graph_distance = int(graph_distances[first].get(second, 99))
            if graph_distance <= 2:
                continue
            distance = float(
                np.linalg.norm(coords[first] - coords[second])
            )
            if not math.isfinite(distance):
                raise ValueError(
                    "Residue {!r}: non-finite nonbonded distance between {} "
                    "and {}".format(label, first, second)
                )
            radius_sum = _vdw_radius(elements.get(first, "")) + _vdw_radius(
                elements.get(second, "")
            )
            raw_entries.append(
                {
                    "atoms": [first, second],
                    "distance": distance,
                    "vdw_ratio": distance / radius_sum,
                    "graph_distance": graph_distance,
                }
            )
    if not raw_entries:
        raise ValueError(
            "Residue {!r}: no nonbonded atom pairs available for steric "
            "contact audit".format(label)
        )

    def _rounded(entry: Mapping[str, Any]) -> Dict[str, Any]:
        return {
            "atoms": list(entry["atoms"]),
            "distance": round(entry["distance"], 6),
            "vdw_ratio": round(entry["vdw_ratio"], 6),
            "graph_distance": entry["graph_distance"],
        }

    distance_sorted = sorted(
        raw_entries,
        key=lambda entry: (
            entry["distance"],
            entry["atoms"][0],
            entry["atoms"][1],
        ),
    )
    ratio_sorted = sorted(
        raw_entries,
        key=lambda entry: (
            entry["vdw_ratio"],
            entry["distance"],
            entry["atoms"][0],
            entry["atoms"][1],
        ),
    )
    below_distance = [
        _rounded(entry)
        for entry in distance_sorted
        if entry["distance"] < _SHORT_CONTACT_DISTANCE_CUTOFF
    ]
    below_ratio = [
        _rounded(entry)
        for entry in ratio_sorted
        if entry["vdw_ratio"] < _SHORT_CONTACT_VDW_RATIO_CUTOFF
    ]
    short_entries = [
        _rounded(entry)
        for entry in distance_sorted
        if entry["distance"] < _SHORT_CONTACT_DISTANCE_CUTOFF
        or entry["vdw_ratio"] < _SHORT_CONTACT_VDW_RATIO_CUTOFF
    ]
    return {
        "definition": _STERIC_CONTACT_DEFINITION,
        "min_distance_angstrom": round(
            distance_sorted[0]["distance"], 6
        ),
        "min_distance_pair": _rounded(distance_sorted[0]),
        "min_vdw_ratio": round(ratio_sorted[0]["vdw_ratio"], 6),
        "min_vdw_ratio_pair": _rounded(ratio_sorted[0]),
        "nonbonded_pair_count": len(raw_entries),
        "distance_warning_cutoff_angstrom": _SHORT_CONTACT_DISTANCE_CUTOFF,
        "vdw_ratio_warning_cutoff": _SHORT_CONTACT_VDW_RATIO_CUTOFF,
        "pairs_below_2_7_angstrom_count": len(below_distance),
        "pairs_below_2_7_angstrom": below_distance,
        "pairs_below_vdw_ratio_0_85_count": len(below_ratio),
        "pairs_below_vdw_ratio_0_85": below_ratio,
        "short_contacts_count": len(short_entries),
        "short_contacts": short_entries,
        "has_short_contacts": bool(short_entries),
    }


def _clash_warning_message(
    label: str, contacts: Mapping[str, Any]
) -> str:
    """Return a clear honest warning message for a steric contact audit."""
    if contacts["has_short_contacts"]:
        worst = contacts["short_contacts"][0]
        return (
            "{} has {} nonbonded heavy-atom contact(s) flagged by the steric "
            "audit ({} below {:.1f} A, {} below vdW ratio {:.2f}; shortest "
            "flagged pair {}-{} at {:.4f} A, vdW ratio {:.4f}). The 1.8 A "
            "generation cutoff is only a near-overlap guard, not a physical "
            "clash-free guarantee; the fixed-template reflected epimer is "
            "not energy-minimized."
        ).format(
            label,
            contacts["short_contacts_count"],
            contacts["pairs_below_2_7_angstrom_count"],
            _SHORT_CONTACT_DISTANCE_CUTOFF,
            contacts["pairs_below_vdw_ratio_0_85_count"],
            _SHORT_CONTACT_VDW_RATIO_CUTOFF,
            worst["atoms"][0],
            worst["atoms"][1],
            worst["distance"],
            worst["vdw_ratio"],
        )
    return (
        "{} has no nonbonded heavy-atom contact below {:.1f} A or vdW ratio "
        "{:.2f} under the defined contact model; the 1.8 A generation cutoff "
        "is only a near-overlap guard, not a physical clash-free guarantee, "
        "and this geometric audit is not an energetic or experimental "
        "validation. The fixed-template reflected epimer is not "
        "energy-minimized."
    ).format(
        label,
        _SHORT_CONTACT_DISTANCE_CUTOFF,
        _SHORT_CONTACT_VDW_RATIO_CUTOFF,
    )


def _ineligible_result(
    resolved: Dict[str, Any],
    reason: str,
    *,
    category: Optional[str] = None,
    site_atom: Optional[str] = None,
    reference_atoms: Sequence[str] = (),
    new_atoms: Sequence[str] = (),
    reflected_atoms: Sequence[str] = (),
) -> Dict[str, Any]:
    return {
        "key": resolved.get("key"),
        "pdb_name": resolved.get("pdb_name"),
        "kind": resolved.get("kind"),
        "eligible": False,
        "variants": [],
        "category": category,
        "site_atom": site_atom,
        "reference_atoms": list(reference_atoms),
        "new_atoms": list(new_atoms),
        "reflected_atoms": list(reflected_atoms),
        "reason": reason,
    }


def _analyze_residue(residue, catalog=None) -> Dict[str, Any]:
    """Return eligibility plus private construction data for an eligible key."""
    resolved = _resolve_residue_argument(residue, catalog=catalog)
    kind = resolved["kind"]
    key = resolved.get("key")
    if resolved.get("already_alternate"):
        return _ineligible_result(
            resolved,
            "Input already carries alternate stereoisomer metadata "
            "(provenance['stereoisomer']['variant'] == 'alternate'); pass "
            "the default library product key or default spec instead.",
        )
    if kind in ("standard", "cap"):
        return _ineligible_result(
            resolved,
            "Standard residue/cap {!r} is not a built-in library product; "
            "alternate stereoisomer enumeration only applies to built-in "
            "library modification products.".format(key),
        )
    if kind == "alias":
        return _ineligible_result(
            resolved,
            "Residue {!r} is a standard-equivalent library alias (built as "
            "standard residue {!r}) with no novel spec atoms; alternate "
            "stereoisomer enumeration does not apply.".format(
                key, resolved.get("equivalent_to")
            ),
        )
    if kind == "custom":
        return _ineligible_result(
            resolved,
            "Residue {!r} is a custom residue; alternate stereoisomer "
            "enumeration supports built-in library products only.".format(key),
        )
    if kind == "ccd":
        return _ineligible_result(
            resolved,
            "Residue {!r} is a CCD-derived component; alternate "
            "stereoisomer enumeration supports built-in library products "
            "only (use CCD provider data directly for CCD stereochemistry)."
            .format(key),
        )
    if resolved.get("geometry_object"):
        return _ineligible_result(
            resolved,
            "Geometry object {!r} does not carry a built-in library "
            "ResidueSpec; alternate stereoisomer enumeration does not "
            "apply.".format(key),
        )

    spec: ResidueSpec = resolved["spec"]
    if not residue_library.is_library_key(spec.key):
        return _ineligible_result(
            resolved,
            "Residue spec {!r} is not a built-in library product; alternate "
            "stereoisomer enumeration supports built-in library products "
            "only.".format(spec.key),
        )
    if _has_stereoisomer_metadata(spec):
        return _ineligible_result(
            resolved,
            "Residue spec {!r} already carries provenance stereoisomer "
            "metadata; pass the default built-in library key or a clean "
            "default spec.".format(spec.key),
        )
    if spec.equivalent_to is not None:
        return _ineligible_result(
            resolved,
            "Residue {!r} is an alias (equivalent_to={!r}); alias products "
            "have no novel stereocenter atoms.".format(
                spec.key, spec.equivalent_to
            ),
        )

    method = spec.method
    analyzed_methods = set(_CH_METHODS) | {
        "oxidation",
        "ethylation",
        "methylation",
    }
    if method not in analyzed_methods:
        return _ineligible_result(
            resolved,
            "Modification method {!r} is not supported for alternate "
            "stereoisomer enumeration; supported classes are C-H "
            "substitution at aliphatic CH2 sites, methionine sulfoxide "
            "oxidation and methionine sulfonium ethylation.".format(method),
        )

    parent_atoms = _parent_atom_specs(spec)
    parent_names = list(_BACKBONE_ATOMS) + [atom.name for atom in parent_atoms]
    parent_name_set = set(parent_names)
    _validate_spec_tree(spec)

    # Additive products must retain every parent side-chain atom unchanged.
    product_by_name = {atom.name: atom for atom in spec.atoms}
    parent_by_name = {atom.name: atom for atom in parent_atoms}
    for parent_atom in parent_atoms:
        product_atom = product_by_name.get(parent_atom.name)
        if product_atom is None:
            return _ineligible_result(
                resolved,
                "Product atom list does not retain parent side-chain atom "
                "{!r}; only additive substitution products are supported."
                .format(parent_atom.name),
            )
        if product_atom != parent_atom:
            return _ineligible_result(
                resolved,
                "Product modifies existing parent atom {!r} (placement "
                "geometry or references changed); only additive substitution "
                "products with unchanged parent atoms are supported.".format(
                    parent_atom.name
                ),
            )

    site = spec.site
    if not isinstance(site, str) or not site:
        return _ineligible_result(
            resolved,
            "Residue {!r} has no valid modification site atom.".format(
                spec.key
            ),
        )
    if site not in parent_by_name:
        return _ineligible_result(
            resolved,
            "Modification site {!r} is not a heavy side-chain atom of the "
            "parent residue {!r}.".format(site, spec.parent),
        )

    new_atoms = [
        atom
        for atom in spec.atoms
        if atom.name not in parent_name_set
    ]
    new_names = [atom.name for atom in new_atoms]
    if not new_names:
        return _ineligible_result(
            resolved,
            "Residue {!r} has no new side-chain atoms; no new stereocenter "
            "is introduced.".format(spec.key),
            site_atom=site,
        )

    coords = _build_spec_coordinates(spec)
    parent_edges, elements, parent_order = _build_parent_graph(
        parent_atoms, coords
    )
    parent_adjacency = _adjacency(parent_edges, parent_names)
    # Keep deterministic order: backbone then parent side-chain build order.
    parent_neighbors = [
        name
        for name in parent_order
        if name in set(parent_adjacency.get(site, ()))
    ]

    product_edges = set(parent_edges)
    for atom in new_atoms:
        product_edges.add(_canonical_edge(atom.name, atom.refs[2]))
    nodes = list(_BACKBONE_ATOMS) + [
        atom.name for atom in parent_atoms
    ] + new_names
    for atom in new_atoms:
        elements[atom.name] = atom.element.strip().upper()
    product_adjacency = _adjacency(product_edges, nodes)

    roots = [
        atom.name for atom in new_atoms if atom.refs[2] == site
    ]
    if len(roots) != 1:
        return _ineligible_result(
            resolved,
            "Expected exactly one new substituent root attached to site "
            "{!r}, found {} ({}).".format(
                site, len(roots), ", ".join(roots) or "none"
            ),
            site_atom=site,
            new_atoms=new_names,
        )
    root = roots[0]

    # All new atoms must form a single subtree rooted at root.
    parent_of = {atom.name: atom.refs[2] for atom in spec.atoms}
    subtree_new = []
    for name in new_names:
        current = name
        reached = name == root
        guard = set()
        while not reached:
            if current in guard:
                return _ineligible_result(
                    resolved,
                    "Cyclic placement parent chain involving new atom {!r}."
                    .format(name),
                    site_atom=site,
                    new_atoms=new_names,
                )
            guard.add(current)
            parent = parent_of.get(current)
            if parent == root:
                reached = True
            elif parent in new_names:
                current = parent
            else:
                break
        if reached:
            subtree_new.append(name)
    if set(subtree_new) != set(new_names):
        return _ineligible_result(
            resolved,
            "New atoms {} do not all descend from the single root {!r} "
            "attached to site {!r}; disconnected/multiple new substituents "
            "are not supported.".format(new_names, root, site),
            site_atom=site,
            new_atoms=new_names,
            reflected_atoms=subtree_new,
        )
    reflected_atoms = [
        name for name in new_names if name in set(subtree_new)
    ]
    root_children_new = [
        atom.name
        for atom in new_atoms
        if atom.refs[2] == root and atom.name != root
    ]

    # Any existing (non-new) atom whose placement refs include a reflected
    # atom would move on reconstruction; reject this unsupported case.
    reflected_set = set(reflected_atoms)
    for atom in spec.atoms:
        if atom.name in reflected_set:
            continue
        if any(ref in reflected_set for ref in atom.refs):
            return _ineligible_result(
                resolved,
                "Existing atom {!r} references new atom(s) in its placement "
                "refs; reflecting the substituent would move existing atoms, "
                "which is not supported.".format(atom.name),
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )

    # Common geometry checks for the stereocenter plane and new root.
    try:
        colors = _wl_colors(nodes, elements, product_adjacency)
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            "Residue {!r}: could not classify heavy-atom connectivity: {}"
            .format(spec.key, error)
        ) from error
    site_element = elements.get(site, "")
    root_element = elements.get(root, "")
    duplicate_ligands = []
    if len(parent_neighbors) == 2:
        names_for_colors = [parent_neighbors[0], parent_neighbors[1], root]
        if len(set(colors[name] for name in names_for_colors)) < 3:
            for index, first in enumerate(names_for_colors):
                for second in names_for_colors[index + 1 :]:
                    if colors[first] == colors[second]:
                        duplicate_ligands.append((first, second))
    if method == "methylation":
        if (
            site_element == "S"
            and len(parent_neighbors) == 2
            and duplicate_ligands
        ):
            pairs = ", ".join(
                "{} and {}".format(first, second)
                for first, second in duplicate_ligands
            )
            return _ineligible_result(
                resolved,
                "Site {!r} is not stereogenic: substituent(s) {} are "
                "constitutionally identical (both terminal methyl carbons); "
                "no alternate stereoisomer can be generated for this achiral "
                "center.".format(site, pairs),
                site_atom=site,
                new_atoms=new_names,
                reference_atoms=parent_neighbors,
            )
        return _ineligible_result(
            resolved,
            "Modification method 'methylation' is not supported for "
            "alternate stereoisomer enumeration; only C-H substitution at "
            "aliphatic CH2 sites, methionine sulfoxide oxidation and "
            "methionine sulfonium ethylation are supported.",
            site_atom=site,
            new_atoms=new_names,
        )

    if method in _CH_METHODS:
        category = _CATEGORY_CH
        expected_element = _CH_EXPECTED_ELEMENTS[method]
        if site_element != "C":
            return _ineligible_result(
                resolved,
                "C-H substitution site {!r} has element {!r}, not carbon; no "
                "tetrahedral carbon stereocenter.".format(
                    site, site_element or "?"
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if len(new_names) != 1 or root != new_names[0]:
            return _ineligible_result(
                resolved,
                "C-H substitution product must add exactly one terminal "
                "substituent atom attached to site {!r}; found new atoms {}."
                .format(site, new_names),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if root_children_new:
            return _ineligible_result(
                resolved,
                "C-H substitution substituent {!r} is not terminal (it has "
                "downstream new atoms {}).".format(
                    root, root_children_new
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        if root_element != expected_element:
            return _ineligible_result(
                resolved,
                "Method {!r} expects new substituent element {!r}, but atom "
                "{!r} has element {!r}.".format(
                    method, expected_element, root, root_element
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        if len(parent_neighbors) != 2:
            return _ineligible_result(
                resolved,
                "Site {!r} has {} parent heavy neighbour(s) ({}); a "
                "tetrahedral CH2 stereocenter requires exactly two distinct "
                "parent heavy neighbours.".format(
                    site, len(parent_neighbors), ", ".join(parent_neighbors)
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reference_atoms=parent_neighbors,
            )
    elif method == "oxidation":
        category = _CATEGORY_OXIDATION
        if site_element != "S":
            return _ineligible_result(
                resolved,
                "Oxidation site {!r} has element {!r}, not sulfur; supported "
                "oxidation stereochemistry is limited to Met SD sulfoxide."
                .format(site, site_element or "?"),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if len(new_names) != 1 or root != new_names[0]:
            return _ineligible_result(
                resolved,
                "Oxidation product must add exactly one terminal oxygen "
                "attached to site {!r}; found new atoms {}.".format(
                    site, new_names
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if root_children_new:
            return _ineligible_result(
                resolved,
                "Oxidation substituent {!r} is not terminal.".format(root),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        if root_element != "O":
            return _ineligible_result(
                resolved,
                "Oxidation of {!r} adds element {!r}; supported sulfoxide "
                "oxidation requires a terminal oxygen.".format(
                    site, root_element or "?"
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        if len(parent_neighbors) != 2:
            return _ineligible_result(
                resolved,
                "Site {!r} has {} parent heavy neighbour(s) ({}); a "
                "stereogenic sulfoxide sulfur requires exactly two parent "
                "carbon substituents plus the terminal oxygen.".format(
                    site, len(parent_neighbors), ", ".join(parent_neighbors)
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reference_atoms=parent_neighbors,
            )
    elif method == "ethylation":
        category = _CATEGORY_ETHYLATION
        if site_element != "S":
            return _ineligible_result(
                resolved,
                "Ethylation site {!r} has element {!r}, not sulfur; supported "
                "ethylation stereochemistry is limited to Met SD sulfonium."
                .format(site, site_element or "?"),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if len(new_names) != 2 or any(
            elements.get(name) != "C" for name in new_names
        ):
            return _ineligible_result(
                resolved,
                "Ethylation must add a two-carbon ethyl group; found new "
                "atoms {} with elements {}.".format(
                    new_names, [elements.get(name) for name in new_names]
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
            )
        if len(root_children_new) != 1:
            return _ineligible_result(
                resolved,
                "Ethylation root {!r} must carry exactly one downstream "
                "carbon (found {}).".format(root, root_children_new),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        child = root_children_new[0]
        if [
            other.name for other in new_atoms if other.refs[2] == child
        ]:
            return _ineligible_result(
                resolved,
                "Ethylation terminal carbon {!r} is not terminal.".format(
                    child
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reflected_atoms=reflected_atoms,
            )
        if len(parent_neighbors) != 2:
            return _ineligible_result(
                resolved,
                "Site {!r} has {} parent heavy neighbour(s) ({}); a "
                "stereogenic sulfonium sulfur requires exactly two parent "
                "carbon substituents plus the new ethyl group.".format(
                    site, len(parent_neighbors), ", ".join(parent_neighbors)
                ),
                category=category,
                site_atom=site,
                new_atoms=new_names,
                reference_atoms=parent_neighbors,
            )
    else:  # pragma: no cover - guarded above
        return _ineligible_result(
            resolved,
            "Modification method {!r} is not supported.".format(method),
            site_atom=site,
            new_atoms=new_names,
        )

    # Common structural checks once site/parent neighbours/root are fixed.
    if len(parent_neighbors) != 2:
        return _ineligible_result(
            resolved,
            "Site {!r} has {} parent heavy neighbour(s) ({}); two distinct "
            "parent heavy neighbours are required.".format(
                site, len(parent_neighbors), ", ".join(parent_neighbors)
            ),
            category=category,
            site_atom=site,
            new_atoms=new_names,
            reference_atoms=parent_neighbors,
            reflected_atoms=reflected_atoms,
        )
    first_neighbor, second_neighbor = parent_neighbors
    if duplicate_ligands:
        pairs = ", ".join(
            "{} and {}".format(first, second)
            for first, second in duplicate_ligands
        )
        return _ineligible_result(
            resolved,
            "Site {!r} has constitutionally identical substituent(s) {}; "
            "no stereogenic center is present.".format(site, pairs),
            category=category,
            site_atom=site,
            new_atoms=new_names,
            reference_atoms=parent_neighbors,
            reflected_atoms=reflected_atoms,
        )

    try:
        root_plane_distance = _signed_plane_distance(
            coords[root],
            coords[site],
            coords[first_neighbor],
            coords[second_neighbor],
        )
        angle_first = _angle_degrees(
            coords[first_neighbor], coords[site], coords[root]
        )
        angle_second = _angle_degrees(
            coords[second_neighbor], coords[site], coords[root]
        )
    except ValueError as error:
        return _ineligible_result(
            resolved,
            "Cannot evaluate tetrahedral geometry at site {!r}: {}".format(
                site, error
            ),
            category=category,
            site_atom=site,
            new_atoms=new_names,
            reference_atoms=parent_neighbors,
            reflected_atoms=reflected_atoms,
        )

    if abs(root_plane_distance) < _MIN_OUT_OF_PLANE_DISTANCE:
        return _ineligible_result(
            resolved,
            "Site {!r} is planar: new substituent {!r} lies {:.4f} A from "
            "the plane through {} and {} (threshold {:.2f} A, bond angles "
            "{:.1f}/{:.1f} deg). Aromatic/sp2 sites are not tetrahedral "
            "stereocenters and reflection across the neighbour plane would "
            "be degenerate.".format(
                site,
                root,
                root_plane_distance,
                first_neighbor,
                second_neighbor,
                _MIN_OUT_OF_PLANE_DISTANCE,
                angle_first,
                angle_second,
            ),
            category=category,
            site_atom=site,
            new_atoms=new_names,
            reference_atoms=parent_neighbors,
            reflected_atoms=reflected_atoms,
        )
    low_angle, high_angle = _TETRAHEDRAL_ANGLE_RANGE
    if not (
        low_angle <= angle_first <= high_angle
        and low_angle <= angle_second <= high_angle
    ):
        return _ineligible_result(
            resolved,
            "Bond angles at site {!r} ({:.2f} and {:.2f} deg for {} and {}) "
            "are outside the tetrahedral range [{:.0f}, {:.0f}] deg; no "
            "tetrahedral stereocenter is present.".format(
                site,
                angle_first,
                angle_second,
                first_neighbor,
                second_neighbor,
                low_angle,
                high_angle,
            ),
            category=category,
            site_atom=site,
            new_atoms=new_names,
            reference_atoms=parent_neighbors,
            reflected_atoms=reflected_atoms,
        )

    return {
        "key": spec.key,
        "pdb_name": spec.pdb_name,
        "kind": "library_product",
        "eligible": True,
        "variants": [DEFAULT_VARIANT, ALTERNATE_VARIANT],
        "category": category,
        "site_atom": site,
        "reference_atoms": list(parent_neighbors),
        "new_atoms": list(new_names),
        "reflected_atoms": list(reflected_atoms),
        "reason": "Eligible: {} at site {} with parent heavy neighbours {} "
        "and new substituent atom(s) {}.".format(
            category,
            site,
            "/".join(parent_neighbors),
            "/".join(new_names),
        ),
        "_private": {
            "spec": spec,
            "coords": coords,
            "parent_atoms": parent_atoms,
            "parent_edges": parent_edges,
            "product_edges": product_edges,
            "nodes": nodes,
            "elements": elements,
            "product_adjacency": product_adjacency,
            "root": root,
            "reflected_atoms": list(reflected_atoms),
        },
    }


def _public_eligibility(result: Dict[str, Any]) -> Dict[str, Any]:
    payload = {
        key: value
        for key, value in result.items()
        if not key.startswith("_")
    }
    payload["variants"] = list(payload.get("variants") or ())
    payload["reference_atoms"] = list(payload.get("reference_atoms") or ())
    payload["new_atoms"] = list(payload.get("new_atoms") or ())
    payload["reflected_atoms"] = list(payload.get("reflected_atoms") or ())
    return payload


# ---------------------------------------------------------------------------
# Alternate generation and verification
# ---------------------------------------------------------------------------


def _build_alternate_spec(analysis: Dict[str, Any]) -> ResidueSpec:
    spec: ResidueSpec = analysis["_private"]["spec"]
    coords: Dict[str, np.ndarray] = analysis["_private"]["coords"]
    site: str = analysis["site_atom"]
    reference_atoms: List[str] = list(analysis["reference_atoms"])
    reflected_atoms: List[str] = list(analysis["reflected_atoms"])
    root: str = analysis["_private"]["root"]
    category: str = analysis["category"]

    if len(reference_atoms) != 2:
        raise ValueError(
            "Residue {!r}: reflection requires exactly two parent heavy "
            "neighbours at site {!r}".format(spec.key, site)
        )
    first_neighbor, second_neighbor = reference_atoms
    if not all(
        name in coords for name in (site, first_neighbor, second_neighbor, root)
    ):
        raise ValueError(
            "Residue {!r}: reflection plane atoms are missing coordinates"
            .format(spec.key)
        )

    # Ensure non-reflected atoms do not depend on reflected atoms.
    reflected_set = set(reflected_atoms)
    if root not in reflected_set:
        raise ValueError(
            "Residue {!r}: new substituent root {!r} is not among reflected "
            "atoms".format(spec.key, root)
        )
    for atom in spec.atoms:
        if atom.name in reflected_set:
            continue
        if any(ref in reflected_set for ref in atom.refs):
            raise ValueError(
                "Residue {!r}: existing atom {!r} references reflected atom "
                "(s) {} in its placement refs; reflection would move existing "
                "atoms".format(
                    spec.key,
                    atom.name,
                    [ref for ref in atom.refs if ref in reflected_set],
                )
            )

    reflected_coords = dict(coords)
    default_plane_distances = {}
    for name in reflected_atoms:
        default_plane_distances[name] = _signed_plane_distance(
            coords[name],
            coords[site],
            coords[first_neighbor],
            coords[second_neighbor],
        )
        reflected_coords[name] = _reflect_point(
            coords[name],
            coords[site],
            coords[first_neighbor],
            coords[second_neighbor],
        )

    if abs(default_plane_distances[root]) < _MIN_OUT_OF_PLANE_DISTANCE:
        raise ValueError(
            "Residue {!r}: reflection would not invert site {!r} because "
            "new substituent {!r} lies near the neighbour plane".format(
                spec.key, site, root
            )
        )
    for name, distance in default_plane_distances.items():
        new_distance = _signed_plane_distance(
            reflected_coords[name],
            coords[site],
            coords[first_neighbor],
            coords[second_neighbor],
        )
        if abs(new_distance + distance) > 1e-6:
            raise ValueError(
                "Residue {!r}: reflected atom {!r} plane distance did not "
                "invert ({} -> {})".format(spec.key, name, distance, new_distance)
            )

    new_atoms = []
    for atom in spec.atoms:
        if atom.name not in reflected_set:
            new_atoms.append(atom)
            continue
        refs = tuple(atom.refs)
        if any(ref not in reflected_coords for ref in refs):
            raise ValueError(
                "Residue {!r}: atom {!r} references unplaced atom(s)".format(
                    spec.key, atom.name
                )
            )
        atom_label = "Residue {!r} atom {!r}".format(spec.key, atom.name)
        length = float(
            np.linalg.norm(reflected_coords[atom.name] - reflected_coords[refs[2]])
        )
        angle = _angle_degrees(
            reflected_coords[refs[1]],
            reflected_coords[refs[2]],
            reflected_coords[atom.name],
        )
        dihedral = _dihedral_degrees(
            reflected_coords[refs[0]],
            reflected_coords[refs[1]],
            reflected_coords[refs[2]],
            reflected_coords[atom.name],
        )
        new_atoms.append(
            replace(
                atom,
                length=_round_geometry_value(
                    length, atom_label + " length", _LENGTH_RANGE
                ),
                angle=_round_geometry_value(
                    angle, atom_label + " angle", _ANGLE_RANGE
                ),
                dihedral=_round_geometry_value(
                    dihedral, atom_label + " dihedral", _DIHEDRAL_RANGE
                ),
            )
        )

    # Geometry invariance and distinctness for reflected atoms.
    if tuple(new_atoms) == tuple(spec.atoms):
        raise ValueError(
            "Residue {!r}: reflection produced an identical atom "
            "specification".format(spec.key)
        )
    for original_atom, new_atom in zip(spec.atoms, new_atoms):
        if original_atom.name != new_atom.name:
            raise ValueError(
                "Residue {!r}: atom order changed during reflection".format(
                    spec.key
                )
            )
        if original_atom.element != new_atom.element:
            raise ValueError(
                "Residue {!r}: atom {!r} element changed during reflection"
                .format(spec.key, new_atom.name)
            )
        if original_atom.refs != new_atom.refs:
            raise ValueError(
                "Residue {!r}: atom {!r} references changed during reflection"
                .format(spec.key, new_atom.name)
            )
        if original_atom.name in reflected_set:
            if (
                abs(new_atom.length - original_atom.length)
                > _GEOMETRY_PRESERVATION_TOLERANCE
            ):
                raise ValueError(
                    "Residue {!r}: bond length for atom {!r} changed from "
                    "{!r} to {!r} during reflection".format(
                        spec.key,
                        new_atom.name,
                        original_atom.length,
                        new_atom.length,
                    )
                )
            if (
                abs(new_atom.angle - original_atom.angle)
                > _GEOMETRY_PRESERVATION_TOLERANCE
            ):
                raise ValueError(
                    "Residue {!r}: bond angle for atom {!r} changed from "
                    "{!r} to {!r} during reflection".format(
                        spec.key,
                        new_atom.name,
                        original_atom.angle,
                        new_atom.angle,
                    )
                )
        elif new_atom != original_atom:
            raise ValueError(
                "Residue {!r}: non-reflected atom {!r} changed during "
                "reflection".format(spec.key, new_atom.name)
            )
    max_length_change = max(
        abs(new_atom.length - original_atom.length)
        for original_atom, new_atom in zip(spec.atoms, new_atoms)
    )
    max_angle_change = max(
        abs(new_atom.angle - original_atom.angle)
        for original_atom, new_atom in zip(spec.atoms, new_atoms)
    )

    root_dihedral_change = max(
        abs(
            new_atom.dihedral - original_atom.dihedral
        )
        for original_atom, new_atom in zip(spec.atoms, new_atoms)
        if original_atom.name in reflected_set
    )
    if root_dihedral_change <= 1e-3:
        raise ValueError(
            "Residue {!r}: reflected atom dihedrals did not change; "
            "alternate geometry is not distinct".format(spec.key)
        )

    alt_spec = replace(spec, atoms=tuple(new_atoms))
    # Validate reconstruction in the standard builder frame.
    try:
        alt_coords = _build_spec_coordinates(alt_spec)
    except ValueError as error:
        raise ValueError(
            "Residue {!r}: alternate spec failed reconstruction: {}".format(
                spec.key, error
            )
        ) from error

    max_reflected_error = max(
        float(np.linalg.norm(alt_coords[name] - reflected_coords[name]))
        for name in reflected_atoms
    )
    fixed_names = [name for name in coords if name not in reflected_set]
    max_fixed_error = max(
        float(np.linalg.norm(alt_coords[name] - coords[name]))
        for name in fixed_names
    )
    if max_reflected_error > _RECONSTRUCTION_TOLERANCE:
        raise ValueError(
            "Residue {!r}: reconstructed alternate atom deviates from "
            "reflected coordinates by {:.6g} A (tolerance {:.3g} A)".format(
                spec.key, max_reflected_error, _RECONSTRUCTION_TOLERANCE
            )
        )
    if max_fixed_error > _RECONSTRUCTION_TOLERANCE:
        raise ValueError(
            "Residue {!r}: reconstructed fixed atom deviates from default "
            "coordinates by {:.6g} A (tolerance {:.3g} A)".format(
                spec.key, max_fixed_error, _RECONSTRUCTION_TOLERANCE
            )
        )

    # Chirality volume at the modified site must flip and be non-degenerate.
    volume_before = _chiral_volume(
        site, first_neighbor, second_neighbor, root, coords
    )
    volume_reflected = _chiral_volume(
        site, first_neighbor, second_neighbor, root, reflected_coords
    )
    volume_after = _chiral_volume(
        site, first_neighbor, second_neighbor, root, alt_coords
    )
    if abs(volume_before) < _CHIRAL_VOLUME_MIN:
        raise ValueError(
            "Residue {!r}: signed volume at site {!r} is degenerate "
            "({:.6g} A^3)".format(spec.key, site, volume_before)
        )
    if volume_before * volume_reflected >= 0.0:
        raise ValueError(
            "Residue {!r}: reflection did not invert chirality volume at "
            "site {!r} ({:.6g} -> {:.6g} A^3)".format(
                spec.key, site, volume_before, volume_reflected
            )
        )
    if abs(volume_reflected + volume_before) > 1e-6:
        raise ValueError(
            "Residue {!r}: reflected chirality volume is not the exact "
            "negative of the default volume ({:.6g} -> {:.6g} A^3)".format(
                spec.key, volume_before, volume_reflected
            )
        )
    if volume_after * volume_reflected <= 0.0 or (
        abs(volume_after - volume_reflected) > _CHIRAL_VOLUME_TOLERANCE
    ):
        raise ValueError(
            "Residue {!r}: reconstructed alternate chirality volume {:.6g} "
            "A^3 does not match reflected volume {:.6g} A^3".format(
                spec.key, volume_after, volume_reflected
            )
        )

    # CA chirality (N-CA-C-CB) must be unchanged.
    if "CB" not in coords:
        raise ValueError(
            "Residue {!r}: missing CB atom for CA chirality check".format(
                spec.key
            )
        )
    ca_volume_before = _chiral_volume(
        "CA", "N", "C", "CB", coords
    )
    ca_volume_after = _chiral_volume(
        "CA", "N", "C", "CB", alt_coords
    )
    if abs(ca_volume_before) >= 1e-3:
        if ca_volume_before * ca_volume_after <= 0.0 or (
            abs(ca_volume_after - ca_volume_before) > 1e-4
        ):
            raise ValueError(
                "Residue {!r}: CA chirality changed during reflection "
                "({:.6g} -> {:.6g} A^3)".format(
                    spec.key, ca_volume_before, ca_volume_after
                )
            )

    # Nonbonded heavy-atom contact audit for both variants. The 1.8 A guard
    # only rejects essentially overlapping atoms; physical short contacts
    # are recorded honestly in provenance instead of rejecting alternates.
    nodes = list(analysis["_private"]["nodes"])
    product_adjacency = analysis["_private"]["product_adjacency"]
    elements = analysis["_private"]["elements"]
    distances = _graph_distances(nodes, product_adjacency)
    default_contacts = _steric_contact_audit(
        coords,
        nodes,
        elements,
        distances,
        label=spec.key,
    )
    alternate_contacts = _steric_contact_audit(
        alt_coords,
        nodes,
        elements,
        distances,
        label=spec.key,
    )
    min_nonbonded = alternate_contacts["min_distance_angstrom"]
    min_pair = alternate_contacts["min_distance_pair"]
    if min_nonbonded < _CLASH_CUTOFF:
        raise ValueError(
            "Residue {!r}: alternate stereoisomer has a nonbonded heavy-atom "
            "near-overlap {}-{} at {:.4f} A (graph distance {}, "
            "near-overlap guard {:.2f} A); the 1.8 A guard is not a physical "
            "clash-free guarantee".format(
                spec.key,
                min_pair["atoms"][0],
                min_pair["atoms"][1],
                min_nonbonded,
                min_pair["graph_distance"],
                _CLASH_CUTOFF,
            )
        )

    notes = {
        _CATEGORY_CH: (
            "Alternate configuration at the new substituted side-chain "
            "tetrahedral carbon {site} ({method}); generated by reflecting "
            "the new substituent {root} across the plane through {site} and "
            "parent heavy neighbours {n1}/{n2}. Bond lengths/angles and CA "
            "chirality are preserved; the signed volume at the stereocenter "
            "is inverted. This is a pure geometric epimer construction: it "
            "is not derived from experimental or CCD coordinates, no "
            "absolute R/S descriptor is assigned, and no biological "
            "stereospecificity is implied."
        ).format(
            site=site, method=spec.method, root=root,
            n1=first_neighbor, n2=second_neighbor,
        ),
        _CATEGORY_OXIDATION: (
            "Alternate sulfoxide configuration at sulfur {site}; generated "
            "by reflecting terminal oxygen {root} across the plane through "
            "{site} and its two carbon neighbours {n1}/{n2}. The S-O bond "
            "length/angles and CA chirality are preserved; the signed volume "
            "at SD is inverted. No absolute R/S descriptor is assigned and "
            "no experimental or biological assignment is implied."
        ).format(site=site, root=root, n1=first_neighbor, n2=second_neighbor),
        _CATEGORY_ETHYLATION: (
            "Alternate sulfonium configuration at sulfur {site}; generated "
            "by reflecting the ethyl group subtree {reflected} across the "
            "plane through {site} and its two carbon neighbours {n1}/{n2}. "
            "Bond lengths/angles and CA chirality are preserved; the signed "
            "volume at SD is inverted. No absolute R/S descriptor is "
            "assigned and no experimental or biological assignment is "
            "implied."
        ).format(
            site=site,
            reflected="/".join(reflected_atoms),
            n1=first_neighbor,
            n2=second_neighbor,
        ),
    }[category]
    notes += (
        " Steric honesty: this fixed-template reflected epimer is not "
        "energy-minimized and may contain short nonbonded heavy-atom "
        "contacts (reported in steric_contacts/clash_warning); the 1.8 A "
        "generation cutoff is only a near-overlap guard, not a physical "
        "clash-free guarantee."
    )

    stereoisomer_metadata = {
        "variant": ALTERNATE_VARIANT,
        "method": "reflection_across_plane",
        "site_atom": site,
        "reference_atoms": [first_neighbor, second_neighbor],
        "reflected_atoms": list(reflected_atoms),
        "original_variant": DEFAULT_VARIANT,
        "category": category,
        "original_key": spec.key,
        "original_pdb_name": spec.pdb_name,
        "chiral_volume_before_angstrom3": round(volume_before, 6),
        "chiral_volume_after_angstrom3": round(volume_after, 6),
        "ca_chiral_volume_before_angstrom3": round(ca_volume_before, 6),
        "ca_chiral_volume_after_angstrom3": round(ca_volume_after, 6),
        "reconstruction_max_error_angstrom": round(max_reflected_error, 8),
        "fixed_atom_max_error_angstrom": round(max_fixed_error, 8),
        "max_length_change_angstrom": round(max_length_change, 8),
        "max_angle_change_degrees": round(max_angle_change, 8),
        "min_nonbonded_distance_angstrom": min_nonbonded,
        "clash_cutoff_angstrom": _CLASH_CUTOFF,
        "clash_cutoff_note": (
            "1.8 A is only a near-overlap guard applied during alternate "
            "generation; it is not a physical clash-free guarantee. Honest "
            "short-contact audits (2.7 A and vdW ratio 0.85 thresholds) are "
            "recorded in steric_contacts and default_steric_contacts."
        ),
        "steric_contacts": alternate_contacts,
        "default_steric_contacts": default_contacts,
        "clash_warning": alternate_contacts["has_short_contacts"],
        "clash_warning_message": _clash_warning_message(
            "Residue {!r} alternate variant".format(spec.key),
            alternate_contacts,
        ),
        "default_clash_warning": default_contacts["has_short_contacts"],
        "default_clash_warning_message": _clash_warning_message(
            "Residue {!r} default library variant".format(spec.key),
            default_contacts,
        ),
        "notes": notes,
    }
    try:
        json.dumps(stereoisomer_metadata, allow_nan=False)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Residue {!r}: stereoisomer metadata is not JSON-safe: {}".format(
                spec.key, error
            )
        ) from error

    original_provenance = spec.provenance
    if isinstance(original_provenance, Mapping):
        provenance = copy.deepcopy(dict(original_provenance))
    else:
        provenance = {}
    provenance["stereoisomer"] = stereoisomer_metadata
    try:
        json.dumps(provenance, allow_nan=False)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Residue {!r}: updated provenance is not JSON-safe: {}".format(
                spec.key, error
            )
        ) from error

    return replace(spec, atoms=tuple(new_atoms), provenance=provenance)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def stereoisomer_eligibility(residue, catalog=None) -> Dict[str, Any]:
    """Return a JSON-safe eligibility record for alternate stereoisomers.

    Parameters
    ----------
    residue : str, ResidueSpec or SpecGeo
        Built-in library product key, default ``ResidueSpec``, or a
        ``SpecGeo`` wrapping one. Standard residues, caps, aliases, custom
        and CCD specs are accepted and reported as ineligible with an
        explanation. Unknown keys raise ``ValueError``.
    catalog : ResidueCatalog, optional
        Optional catalog used to resolve key strings (needed for custom/CCD
        namespaces). Built-in keys resolve without a catalog.

    Returns
    -------
    dict
        JSON-safe dictionary with keys ``key``, ``pdb_name``, ``kind``,
        ``eligible``, ``variants`` (``["default", "alternate"]`` when
        eligible, empty otherwise), ``category``, ``site_atom``,
        ``reference_atoms``, ``new_atoms``, ``reflected_atoms`` and
        ``reason``.
    """
    analysis = _analyze_residue(residue, catalog=catalog)
    return _public_eligibility(analysis)


def stereoisomer_variants(residue, catalog=None) -> Tuple[str, ...]:
    """Return the available stereoisomer variant names for a residue.

    Eligible built-in library products return ``("default", "alternate")``;
    every resolvable but ineligible residue (standard, cap, alias, custom,
    CCD, or a structurally ineligible product) returns an empty tuple.
    Unknown keys raise ``ValueError``. Use :func:`stereoisomer_eligibility`
    for the detailed ineligibility reason.
    """
    analysis = _analyze_residue(residue, catalog=catalog)
    if analysis.get("eligible"):
        return (DEFAULT_VARIANT, ALTERNATE_VARIANT)
    return ()


def has_alternate_stereoisomer(residue, catalog=None) -> bool:
    """Return whether ``residue`` has a supported alternate stereoisomer."""
    return bool(stereoisomer_variants(residue, catalog=catalog))


def alternate_stereoisomer_spec(residue, catalog=None) -> ResidueSpec:
    """Build and verify the alternate stereoisomer :class:`ResidueSpec`.

    Parameters
    ----------
    residue : str, ResidueSpec or SpecGeo
        Default built-in library product key/spec (for example
        ``"P:hydroxylation"``, ``"K:fluorination"``, ``"M:oxidation"`` or
        ``"M:ethylation"``). Alternate specs already carrying
        ``provenance["stereoisomer"]`` are rejected; pass the default key
        instead.
    catalog : ResidueCatalog, optional
        Optional catalog used to resolve key strings.

    Returns
    -------
    ResidueSpec
        Immutable alternate spec with the same ``key``, ``pdb_name``,
        ``parent``, ``chirality``, ``method``, ``site``, atom order,
        elements and placement ``refs``; only the reflected atoms'
        length/angle/dihedral parameters change (rounded to 6 decimals) and
        ``provenance`` gains a ``"stereoisomer"`` entry containing the
        verification data plus honest steric contact audits for both the
        alternate and default variants (``steric_contacts`` and
        ``default_steric_contacts``; short contacts below 2.7 A or with vdW
        ratio below 0.85 are reported and flagged, not silently rejected).
        The original spec is never mutated.

    Raises
    ------
    ValueError
        If the residue is not an eligible built-in library product, or if
        reconstruction/geometry/chirality/near-overlap verification fails
        (the 1.8 A cutoff is only a near-overlap guard, not a physical
        clash-free guarantee).
    """
    analysis = _analyze_residue(residue, catalog=catalog)
    if not analysis.get("eligible"):
        raise ValueError(
            "Cannot generate alternate stereoisomer for {!r}: {}".format(
                analysis.get("key"), analysis.get("reason")
            )
        )
    return _build_alternate_spec(analysis)


def stereoisomer_geo(
    residue,
    variant: str = ALTERNATE_VARIANT,
    catalog=None,
) -> SpecGeo:
    """Return a fresh :class:`SpecGeo` for the requested variant.

    ``variant`` must be ``"default"`` or ``"alternate"``. The input may be a
    built-in library product key, a default ``ResidueSpec`` or a
    ``SpecGeo``. For ``variant="default"`` any novel built-in library
    product spec is accepted and the default spec geometry is returned (an
    alternate spec input is mapped back to the built-in default spec of the
    same key). For ``variant="alternate"`` the residue must be eligible and
    not already an alternate spec. Standard residues, caps, aliases, custom
    and CCD residues are rejected with ``ValueError``. The returned
    ``SpecGeo`` is new; inputs are never mutated.
    """
    if variant not in STEREOISOMER_VARIANTS:
        raise ValueError(
            "Unknown stereoisomer variant {!r}; expected one of {}".format(
                variant, ", ".join(repr(item) for item in STEREOISOMER_VARIANTS)
            )
        )
    resolved = _resolve_residue_argument(residue, catalog=catalog)
    kind = resolved.get("kind")
    if resolved.get("already_alternate") and variant == DEFAULT_VARIANT:
        # Map an alternate spec back to its built-in default product spec.
        spec_key = resolved.get("key")
        if not isinstance(spec_key, str) or not residue_library.is_library_key(
            spec_key
        ):
            raise ValueError(
                "Residue {!r} is an alternate spec that does not map to a "
                "built-in library product key".format(spec_key)
            )
        default_spec = residue_library.get_residue_spec(spec_key)
        return SpecGeo(default_spec, geometry(default_spec.parent))
    if kind not in ("library_product", "standard", "cap", "alias", "custom", "ccd"):
        raise ValueError(
            "Cannot materialise stereoisomer geometry for {!r}".format(
                resolved.get("key")
            )
        )
    if kind != "library_product":
        if kind == "standard" and resolved.get("geometry_object"):
            raise ValueError(
                "Geometry object {!r} is not a built-in library product "
                "SpecGeo".format(resolved.get("key"))
            )
        raise ValueError(
            "Cannot materialise stereoisomer geometry for {!r}: {} residue "
            "is not a built-in library product supporting alternate "
            "stereoisomers.".format(
                resolved.get("key"),
                {
                    "standard": "standard",
                    "cap": "cap",
                    "alias": "alias",
                    "custom": "custom",
                    "ccd": "CCD",
                }.get(kind, kind),
            )
        )

    spec = resolved.get("spec")
    if spec is None:
        raise ValueError(
            "Residue {!r} does not carry a built-in library ResidueSpec"
            .format(resolved.get("key"))
        )
    if variant == ALTERNATE_VARIANT:
        if resolved.get("already_alternate"):
            raise ValueError(
                "Input for {!r} already carries alternate stereoisomer "
                "metadata; use variant='default' to obtain the default "
                "spec or pass the default library key.".format(
                    resolved.get("key")
                )
            )
        analysis = _analyze_residue(residue, catalog=catalog)
        if not analysis.get("eligible"):
            raise ValueError(
                "Cannot generate alternate stereoisomer for {!r}: {}".format(
                    analysis.get("key"), analysis.get("reason")
                )
            )
        alt_spec = _build_alternate_spec(analysis)
        return SpecGeo(alt_spec, geometry(alt_spec.parent))
    # variant == "default"
    return SpecGeo(spec, geometry(spec.parent))


def apply_stereoisomer(
    geo_or_key,
    variant: str = ALTERNATE_VARIANT,
    *,
    catalog=None,
) -> SpecGeo:
    """Return a new ``SpecGeo`` for ``variant`` without mutating the input.

    This convenience wrapper accepts a built-in library product key, a
    default or alternate ``ResidueSpec`` or ``SpecGeo`` and returns the
    requested variant geometry. It is intended for later API/CLI integration
    where a selected residue key plus a variant name must be materialised
    before building. Standard residues, caps, aliases, custom/CCD specs and
    non-eligible products raise ``ValueError``.
    """
    if variant not in STEREOISOMER_VARIANTS:
        raise ValueError(
            "Unknown stereoisomer variant {!r}; expected one of {}".format(
                variant, ", ".join(repr(item) for item in STEREOISOMER_VARIANTS)
            )
        )
    return stereoisomer_geo(geo_or_key, variant, catalog=catalog)


def validate_stereoisomer_variant(
    residue,
    variant: str = ALTERNATE_VARIANT,
    catalog=None,
    *,
    check_clashes: bool = True,
    clash_cutoff: float = 1.8,
):
    """Build one residue from a variant spec and validate it.

    The structure is built with ``initialize_res(stereoisomer_geo(...))``
    and checked with :func:`PeptideConstructor.validation.validate_structure`
    using the residue key as the expected sequence item. Validation side-chain
    bond-length/angle checks use the catalog's default spec for that PDB name;
    because alternate generation preserves all bond lengths and angles and CA
    chirality, the report is expected to be clean. Returns the
    ``ValidationReport``; raises ``ValueError`` for ineligible/non-built-in
    residues and propagates validation ``ValueError`` for invalid variant
    names. The single-residue structure is not modified.
    """
    if variant not in STEREOISOMER_VARIANTS:
        raise ValueError(
            "Unknown stereoisomer variant {!r}; expected one of {}".format(
                variant, ", ".join(repr(item) for item in STEREOISOMER_VARIANTS)
            )
        )
    geo = stereoisomer_geo(residue, variant, catalog=catalog)
    spec = geo.spec
    structure = initialize_res(geo)
    from .validation import validate_structure

    return validate_structure(
        structure,
        sequence=[spec.key],
        check_clashes=check_clashes,
        clash_cutoff=clash_cutoff,
        catalog=catalog,
    )
