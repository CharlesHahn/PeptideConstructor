"""Geometry and stereochemistry checks for built peptide structures.

The checks are deliberately limited to geometry and stereochemistry. They
compare backbone bond lengths and angles against the reference constants in
:mod:`PeptideConstructor.Geometry`, compare standard-residue side-chain bond
lengths and angles against the parent build trees in the residue library, and
compare spec-residue side-chain bond lengths and angles against the residue
spec. Reference builder geometry is used to check every bonded neighbour-pair
sibling angle (including ring-closure bonds for Phe, Tyr, His, Trp, Pro and
benzylation products), terminal C-OXT geometry, aromatic ring planarity and
intra-residue nonbonded heavy-atom clashes; missing standard side-chain atoms
are reported when the parent build tree is available. The implicit benzyl
phenyl ring closure is recognized from the spec atom graph, not only from the
``benzylation`` method name, so custom benzyl-like specs use the same
reference bond graph; ring closures of other custom or CCD specs are not
inferred unless declared by the parent table or CCD provenance. The module
also checks peptide-bond planarity, cap and OXT placement, CA chirality
against a supplied (optionally D/L) sequence, and inter-residue heavy-atom
clashes. Passing these checks says nothing about energetics or stability: no
force field is evaluated, no energy is computed, and no coordinate is
modified.

Multi-model, per-chain and inter-chain helpers
(:func:`validate_structure_models`, :func:`validate_structure_chains`,
:func:`check_interchain_clashes`) are provided for callers that validate
larger structures.

Standard residues and caps validate without the optional built-in parent
side-chain data file (missing/unreadable data skips the optional standard
side-chain checks gracefully).  In contrast, resolving a library product or
CCD PDB name through the built-in residue library propagates missing/corrupt
library data errors (``FileNotFoundError``/``ValueError`` naming the data
path) instead of reporting a false ``unsupported_residue`` warning.

Only ``validate_structure(..., strict=True)`` raises
``PeptideValidationError`` for reported validation issues; invalid parameters
raise ``ValueError`` and missing/corrupt built-in library data needed to
resolve a library/CCD residue raises ``FileNotFoundError``/``ValueError``.
The default behaviour is to report issues and leave the structure untouched.
"""

import math
import numbers
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations
from typing import Dict, List, Mapping, Optional, Sequence, Tuple, Union

from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import calc_angle, calc_dihedral
import numpy as np

from . import PeptideBuilder, residue_library
from .constants import (
    BACKBONE_ATOM_NAMES,
    CAP_RESIDUES,
    ONE_TO_THREE,
    THREE_TO_ONE,
)
from .Geometry import Geo, geometry
from .structure_utils import get_chain

__all__ = [
    "THREE_TO_ONE",
    "RING_PLANARITY_TOLERANCE",
    "PeptideValidationError",
    "ValidationIssue",
    "ValidationReport",
    "check_interchain_clashes",
    "validate_structure",
    "validate_structure_chains",
    "validate_structure_models",
]

# Backward-compatible aliases for the shared symbol tables in
# :mod:`PeptideConstructor.constants`.
_CAP_RESIDUES = CAP_RESIDUES
_STANDARD_BACKBONE = BACKBONE_ATOM_NAMES
_ONE_TO_THREE = ONE_TO_THREE

# Maximum allowed out-of-plane deviation of aromatic ring atoms from their
# best-fit plane, in Angstrom. Aromatic rings are essentially planar; 0.1 A
# flags significant puckering while tolerating PDB coordinate rounding
# (0.001 A) and tiny builder round-off.
RING_PLANARITY_TOLERANCE = 0.1

# Ring-closure bonds omitted from the side-chain build trees of the standard
# aromatic/cyclic parents (F, Y, H, W, P). Expected lengths are derived from
# the corrected standard reference geometry in Geometry.py (and the built-in
# parent catalog generated from it): PHE/TYR regular benzene ring CE2-CZ
# 1.39 A; HIS imidazole closure CE1-NE2 1.3528 A; TRP fused indole five-ring
# closure NE1-CE2 1.3818 A and regular benzene ring CH2-CZ3 1.39 A; PRO
# pyrrolidine ring closure N-CD 1.4802 A (computed from Geometry.ProGeo; the
# wwPDB CCD HYP fixture's pyrrolidine N-CD ideal length is about 1.486 A).
# Lowercase D parents use the same mirror-invariant lengths and angles.
_RING_CLOSURE_BONDS: Dict[str, Tuple[Tuple[str, str, float], ...]] = {
    "F": (("CE2", "CZ", 1.39),),
    "Y": (("CE2", "CZ", 1.39),),
    "H": (("CE1", "NE2", 1.3528),),
    "W": (("NE1", "CE2", 1.3818), ("CH2", "CZ3", 1.39)),
    "P": (("N", "CD", 1.4802),),
}

# Benzylation products build a six-membered phenyl ring C2-C3-C4-C5-C6-C7
# from the placement tree; the final ring-closure bond C2-C7 (ideal aromatic
# C-C length 1.395 A) is implicit in the tree and added to the reference bond
# graph for sibling-angle and intra-residue clash checks. The phenyl placement
# chain (C3 anchored on C2, C4 on C3, ..., C7 on C6; C2 may anchor on the
# benzylic C1 or another atom) is recognized from the spec atom graph so
# custom specs cloned from a benzyl product (method None) get the same
# closure; specs with method "benzylation" keep the closure as before.
_BENZYL_RING_CLOSURE_BONDS: Tuple[Tuple[str, str], ...] = (("C2", "C7"),)
_BENZYL_RING_PLACEMENT_CHAIN: Tuple[Tuple[str, str], ...] = (
    ("C3", "C2"),
    ("C4", "C3"),
    ("C5", "C4"),
    ("C6", "C5"),
    ("C7", "C6"),
)

# Aromatic rings validated for planarity for standard and spec parents.
# Proline is a saturated, puckered five-membered ring, so it is checked for
# closure only.
_AROMATIC_RINGS: Dict[str, Tuple[Tuple[str, ...], ...]] = {
    "F": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "Y": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "H": (("CG", "ND1", "CE1", "NE2", "CD2"),),
    "W": (
        ("CG", "CD1", "NE1", "CE2", "CD2"),
        ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),
    ),
}

# Terminal carboxylate OXT reference geometry used by the builder
# (``PeptideBuilder.add_terminal_OXT`` defaults to a 1.23 A C-OXT bond and
# places OXT at the reference CA-C-O angle opposite the carbonyl oxygen).
_OXT_LENGTH = 1.23
_ATOM_SPECS_UNSET = object()


@dataclass(frozen=True)
class ValidationIssue:
    """One reported geometry or stereochemistry problem."""

    severity: str
    code: str
    residue_id: Optional[int]
    message: str
    value: Optional[float] = None
    expected: Optional[float] = None


@dataclass(frozen=True)
class _ResidueReferenceGeometry:
    """Immutable reference geometry derived from the builder for one residue.

    ``coords`` maps atom names to finite reference coordinates; ``edges`` is
    the reference heavy-atom bond graph (backbone, side-chain placement tree,
    ring-closure bonds and, for CCD specs, parsed CCD heavy bonds); ``angles``
    lists every bonded neighbour-pair triplet with its reference angle in
    degrees. Only immutable tuples are cached, never mutable Bio.PDB objects.
    """

    coords: Tuple[Tuple[str, float, float, float], ...]
    edges: Tuple[Tuple[str, str], ...]
    angles: Tuple[Tuple[str, str, str, float], ...]

    def coord_map(self) -> Dict[str, Tuple[float, float, float]]:
        return {
            name: (x, y, z) for name, x, y, z in self.coords
        }


@dataclass
class ValidationReport:
    """Collection of issues found by :func:`validate_structure`."""

    issues: List[ValidationIssue] = field(default_factory=list)

    @property
    def errors(self) -> List[ValidationIssue]:
        return [
            issue for issue in self.issues if issue.severity == "error"
        ]

    @property
    def warnings(self) -> List[ValidationIssue]:
        return [
            issue for issue in self.issues if issue.severity == "warning"
        ]

    @property
    def ok(self) -> bool:
        """True when no error was reported; warnings do not invalidate."""
        return not self.errors

    def summary(self) -> str:
        """Return a human-readable multi-line summary of all issues."""
        lines = [
            "Validation: {} error(s), {} warning(s).".format(
                len(self.errors), len(self.warnings)
            )
        ]
        for issue in self.issues:
            location = (
                "residue {}".format(issue.residue_id)
                if issue.residue_id is not None
                else "structure"
            )
            detail = ""
            if issue.value is not None and issue.expected is not None:
                detail = " (value={:.3f}, expected={:.3f})".format(
                    issue.value, issue.expected
                )
            lines.append(
                "- [{}] {} @ {}: {}{}".format(
                    issue.severity,
                    issue.code,
                    location,
                    issue.message,
                    detail,
                )
            )
        return "\n".join(lines)

    def to_dict(self) -> Dict[str, object]:
        """Return a JSON-serializable dictionary representation."""
        return {
            "ok": self.ok,
            "summary": self.summary(),
            "errors": len(self.errors),
            "warnings": len(self.warnings),
            "issues": [
                {
                    "severity": issue.severity,
                    "code": issue.code,
                    "residue_id": issue.residue_id,
                    "message": issue.message,
                    "value": _normalize_issue_number(issue.value),
                    "expected": _normalize_issue_number(issue.expected),
                }
                for issue in self.issues
            ],
        }

    def raise_if_invalid(self) -> None:
        """Raise :class:`PeptideValidationError` when the report has errors."""
        if not self.ok:
            raise PeptideValidationError(self.summary())


class PeptideValidationError(ValueError):
    """Raised when structural validation finds one or more errors."""


def _get_chain(structure: Structure, model_id: int, chain_id: str) -> Chain:
    """Compatibility wrapper around :func:`structure_utils.get_chain`."""
    return get_chain(structure, model_id, chain_id)


def _atom(residue: Residue, name: str) -> Optional[Atom]:
    """Return an atom by name, or ``None`` when the atom is missing."""
    return residue[name] if name in residue else None


def _atoms(residue: Residue, names: Sequence[str]) -> Optional[Tuple[Atom, ...]]:
    """Return all requested atoms, or ``None`` if any of them is missing."""
    atoms = []
    for name in names:
        atom = _atom(residue, name)
        if atom is None:
            return None
        atoms.append(atom)
    return tuple(atoms)


def _distance(atom_a: Atom, atom_b: Atom) -> float:
    a = atom_a.coord
    b = atom_b.coord
    return float(
        math.sqrt(
            (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        )
    )


def _angle_degrees(atom_a: Atom, atom_b: Atom, atom_c: Atom) -> float:
    return float(
        math.degrees(
            calc_angle(
                atom_a.get_vector(), atom_b.get_vector(), atom_c.get_vector()
            )
        )
    )


def _dihedral_degrees(
    atom_a: Atom, atom_b: Atom, atom_c: Atom, atom_d: Atom
) -> float:
    return float(
        math.degrees(
            calc_dihedral(
                atom_a.get_vector(),
                atom_b.get_vector(),
                atom_c.get_vector(),
                atom_d.get_vector(),
            )
        )
    )


def _signed_volume(
    point_a: Sequence[float],
    point_b: Sequence[float],
    point_c: Sequence[float],
    point_d: Sequence[float],
) -> float:
    """Return ``dot(cross(b - a, c - a), d - a)`` for four points."""
    b = (point_b[0] - point_a[0], point_b[1] - point_a[1], point_b[2] - point_a[2])
    c = (point_c[0] - point_a[0], point_c[1] - point_a[1], point_c[2] - point_a[2])
    d = (point_d[0] - point_a[0], point_d[1] - point_a[1], point_d[2] - point_a[2])
    normal = (
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    )
    return float(normal[0] * d[0] + normal[1] * d[1] + normal[2] * d[2])


def _chirality_volume(residue: Residue) -> float:
    """Signed volume of N, CA, C and CB around CA."""
    return float(
        _signed_volume(
            residue["N"].coord,
            residue["CA"].coord,
            residue["C"].coord,
            residue["CB"].coord,
        )
    )


@lru_cache(maxsize=None)
def _l_chirality_sign() -> float:
    """Sign of the CA chirality volume expected for an L residue.

    The reference is computed once from the builder's own L-alanine geometry
    so the sign convention stays tied to the code that generates peptides.
    """
    alanine = next(iter(PeptideBuilder.initialize_res("A")[0]["A"]))
    return 1.0 if _chirality_volume(alanine) > 0 else -1.0


def _normalize_issue_number(value):
    """Return a built-in finite Python float/int (or ``None``) for an issue."""
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if type(value) is int:
        return value
    if type(value) is float:
        return value if math.isfinite(value) else None
    try:
        converted = float(value)
    except (TypeError, ValueError, OverflowError):
        return value
    return converted if math.isfinite(converted) else None


def _add_issue(
    report: ValidationReport,
    severity: str,
    code: str,
    residue_id: Optional[int],
    message: str,
    value: Optional[float] = None,
    expected: Optional[float] = None,
) -> None:
    report.issues.append(
        ValidationIssue(
            severity=severity,
            code=code,
            residue_id=residue_id,
            message=message,
            value=_normalize_issue_number(value),
            expected=_normalize_issue_number(expected),
        )
    )


def _validate_real_parameter(
    name: str, value: object, *, allow_zero: bool
) -> float:
    """Validate a finite real tolerance/cutoff parameter."""
    qualifier = "non-negative" if allow_zero else "positive"
    message = (
        "{} must be a finite {} real number, got {!r}".format(
            name, qualifier, value
        )
    )
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, numbers.Real
    ):
        raise ValueError(message)
    try:
        numeric = float(value)
    except (OverflowError, TypeError, ValueError) as error:
        raise ValueError(message) from error
    if not math.isfinite(numeric):
        raise ValueError(message)
    if allow_zero:
        if numeric < 0.0:
            raise ValueError(message)
    elif numeric <= 0.0:
        raise ValueError(message)
    return numeric


def _validate_bool_parameter(name: str, value: object) -> bool:
    """Validate a boolean flag parameter without accepting truthy non-bools."""
    if not isinstance(value, bool):
        raise ValueError(
            "{} must be a bool, got {!r}".format(name, value)
        )
    return value


def _normalized_edge(atom_a: str, atom_b: str) -> Tuple[str, str]:
    if atom_a <= atom_b:
        return (atom_a, atom_b)
    return (atom_b, atom_a)


def _triplet_key(atom_a: str, center: str, atom_c: str) -> Tuple[str, str, str]:
    if atom_a <= atom_c:
        return (atom_a, center, atom_c)
    return (atom_c, center, atom_a)


def _vector_angle_degrees(
    point_a: Sequence[float],
    point_b: Sequence[float],
    point_c: Sequence[float],
) -> float:
    u = (
        point_a[0] - point_b[0],
        point_a[1] - point_b[1],
        point_a[2] - point_b[2],
    )
    v = (
        point_c[0] - point_b[0],
        point_c[1] - point_b[1],
        point_c[2] - point_b[2],
    )
    norm_u = math.sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2])
    norm_v = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    if norm_u <= 1e-12 or norm_v <= 1e-12:
        raise ValueError("degenerate angle: coincident reference atoms")
    cosine = (
        u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
    ) / (norm_u * norm_v)
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _builder_residue_coords(residue: Residue) -> Dict[str, Tuple[float, float, float]]:
    coords: Dict[str, Tuple[float, float, float]] = {}
    for atom in residue.get_atoms():
        name = atom.get_name()
        if not isinstance(name, str) or not name:
            continue
        try:
            raw = atom.get_coord()
            values = (
                float(raw[0]),
                float(raw[1]),
                float(raw[2]),
            )
        except (AttributeError, IndexError, TypeError, ValueError):
            continue
        if all(math.isfinite(value) for value in values):
            coords[name] = values
    return coords


def _build_reference_geometry(
    coords_map: Mapping[str, Tuple[float, float, float]],
    edges: Sequence[Tuple[str, str]],
) -> Optional[_ResidueReferenceGeometry]:
    if not {"N", "CA", "C"} <= set(coords_map):
        return None
    valid_edges = set()
    ordered_edges: List[Tuple[str, str]] = []
    for atom_a, atom_b in edges:
        if (
            not isinstance(atom_a, str)
            or not isinstance(atom_b, str)
            or not atom_a
            or not atom_b
            or atom_a == atom_b
        ):
            continue
        if atom_a not in coords_map or atom_b not in coords_map:
            continue
        edge = _normalized_edge(atom_a, atom_b)
        if edge in valid_edges:
            continue
        valid_edges.add(edge)
        ordered_edges.append(edge)
    adjacency: Dict[str, List[str]] = {}
    for atom_a, atom_b in ordered_edges:
        adjacency.setdefault(atom_a, []).append(atom_b)
        adjacency.setdefault(atom_b, []).append(atom_a)
    angles: List[Tuple[str, str, str, float]] = []
    for center in sorted(adjacency):
        neighbors = list(dict.fromkeys(adjacency[center]))
        for atom_a, atom_b in combinations(neighbors, 2):
            try:
                expected = _vector_angle_degrees(
                    coords_map[atom_a],
                    coords_map[center],
                    coords_map[atom_b],
                )
            except (ArithmeticError, IndexError, TypeError, ValueError):
                continue
            if math.isfinite(expected):
                angles.append((atom_a, center, atom_b, expected))
    coords_tuple = tuple(
        (name, coords_map[name][0], coords_map[name][1], coords_map[name][2])
        for name in sorted(coords_map)
    )
    return _ResidueReferenceGeometry(
        coords=coords_tuple,
        edges=tuple(sorted(valid_edges)),
        angles=tuple(angles),
    )


def _atom_specs_signature(atom_specs: Sequence[object]):
    parts = []
    for atom_spec in atom_specs:
        try:
            name = atom_spec.name
            element = atom_spec.element
            refs = tuple(atom_spec.refs)
            length = float(atom_spec.length)
            angle = float(atom_spec.angle)
            dihedral = float(atom_spec.dihedral)
        except (AttributeError, TypeError, ValueError, OverflowError):
            return None
        if not isinstance(name, str) or not name:
            return None
        if (
            len(refs) != 3
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != 3
            or name in refs
        ):
            return None
        if not all(
            math.isfinite(value) for value in (length, angle, dihedral)
        ):
            return None
        parts.append(
            (
                name,
                element if isinstance(element, str) else str(element),
                refs,
                length,
                angle,
                dihedral,
            )
        )
    return tuple(parts)


_STANDARD_REFERENCE_CACHE: Dict[
    object, _ResidueReferenceGeometry
] = {}
_SPEC_REFERENCE_CACHE: Dict[object, _ResidueReferenceGeometry] = {}


def _standard_parent_sidechain_atoms(parent_key):
    if not isinstance(parent_key, str) or not parent_key:
        return None
    try:
        return residue_library.get_parent_sidechain_atoms(parent_key)
    except (FileNotFoundError, OSError, TypeError, ValueError):
        return None


def _get_standard_reference_geometry(
    parent_key: str,
) -> Optional[_ResidueReferenceGeometry]:
    if not isinstance(parent_key, str) or not parent_key:
        return None
    parent_atoms = _standard_parent_sidechain_atoms(parent_key)
    if parent_atoms is None:
        return None
    signature = _atom_specs_signature(parent_atoms)
    if signature is None:
        return None
    canonical = parent_key.upper()
    cache_key = ("standard", canonical, signature)
    cached = _STANDARD_REFERENCE_CACHE.get(cache_key)
    if cached is not None:
        return cached
    from . import PeptideBuilder as builder_module

    try:
        structure = builder_module.initialize_res(canonical)
        reference_residue = next(iter(structure[0]["A"]))
    except (
        ArithmeticError,
        AttributeError,
        FileNotFoundError,
        IndexError,
        KeyError,
        OSError,
        OverflowError,
        TypeError,
        ValueError,
    ):
        return None
    coords = _builder_residue_coords(reference_residue)
    if not {"N", "CA", "C"} <= set(coords):
        return None
    edges: List[Tuple[str, str]] = [("N", "CA"), ("CA", "C"), ("C", "O")]
    for name, _element, refs, _length, _angle, _dihedral in signature:
        edges.append((name, refs[2]))
    for atom_a, atom_b, _expected_length in _RING_CLOSURE_BONDS.get(
        canonical, ()
    ):
        edges.append((atom_a, atom_b))
    reference = _build_reference_geometry(coords, edges)
    if reference is not None:
        _STANDARD_REFERENCE_CACHE[cache_key] = reference
    return reference


def _spec_ccd_extra_bonds(spec) -> Tuple[Tuple[str, str], ...]:
    """Return parsed CCD heavy-atom bonds beyond the placement tree."""
    if getattr(spec, "method", None) != "ccd":
        return ()
    provenance = getattr(spec, "provenance", None)
    if not isinstance(provenance, Mapping):
        return ()
    metadata = provenance.get("chem_comp_metadata")
    if not isinstance(metadata, Mapping):
        return ()
    heavy_bond_orders = metadata.get("heavy_bond_orders")
    if not isinstance(heavy_bond_orders, Mapping):
        return ()
    edges = set()
    for key in heavy_bond_orders:
        if not isinstance(key, str):
            continue
        parts = key.split("-")
        if len(parts) != 2:
            continue
        atom_a, atom_b = parts
        if not atom_a or not atom_b or atom_a == atom_b:
            continue
        edges.add(_normalized_edge(atom_a, atom_b))
    return tuple(sorted(edges))


def _spec_has_benzyl_ring_chain(spec) -> bool:
    """Return whether the spec atom graph contains the benzyl ring chain."""
    try:
        atoms = tuple(getattr(spec, "atoms"))
    except (AttributeError, TypeError):
        return False
    parent_of = {}
    for atom in atoms:
        try:
            name = atom.name
            refs = tuple(atom.refs)
        except (AttributeError, TypeError):
            return False
        if not isinstance(name, str) or not name or len(refs) != 3:
            return False
        parent_of[name] = refs[2]
    if "C2" not in parent_of:
        return False
    return all(
        parent_of.get(child) == parent
        for child, parent in _BENZYL_RING_PLACEMENT_CHAIN
    )


def _spec_extra_bonds(spec) -> Tuple[Tuple[str, str], ...]:
    """Return heavy-atom bonds beyond the placement tree.

    Includes parent ring-closure bonds for the spec parent, parsed CCD
    heavy-atom bonds (from ``chem_comp_metadata`` for CCD specs) and the
    implicit benzyl phenyl ring closure C2-C7, recognized from the atom
    placement chain or an explicit ``method == "benzylation"``. All returned
    edges are part of the reference cache signature, so specs with different
    effective closure graphs never share a cached reference. Ring closures of
    arbitrary custom specs (and custom specs cloned from CCD specs without
    CCD provenance) are not inferred.
    """
    edges = set()
    parent = getattr(spec, "parent", None)
    if isinstance(parent, str) and parent:
        for atom_a, atom_b, _expected_length in _RING_CLOSURE_BONDS.get(
            parent.upper(), ()
        ):
            edges.add(_normalized_edge(atom_a, atom_b))
    edges.update(_spec_ccd_extra_bonds(spec))
    if getattr(spec, "method", None) == "benzylation" or (
        _spec_has_benzyl_ring_chain(spec)
    ):
        for atom_a, atom_b in _BENZYL_RING_CLOSURE_BONDS:
            edges.add(_normalized_edge(atom_a, atom_b))
    return tuple(sorted(edges))


def _spec_reference_signature(spec):
    parent = getattr(spec, "parent", None)
    if not isinstance(parent, str) or not parent:
        return None
    try:
        atoms = tuple(getattr(spec, "atoms"))
    except (AttributeError, TypeError):
        return None
    placed = {"N", "CA", "C", "O"}
    parts = []
    for atom_spec in atoms:
        try:
            name = atom_spec.name
            element = atom_spec.element
            refs = tuple(atom_spec.refs)
            length = float(atom_spec.length)
            angle = float(atom_spec.angle)
            dihedral = float(atom_spec.dihedral)
        except (AttributeError, TypeError, ValueError, OverflowError):
            return None
        if not isinstance(name, str) or not name or name in placed:
            return None
        if (
            len(refs) != 3
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != 3
            or name in refs
        ):
            return None
        if any(ref not in placed for ref in refs):
            return None
        if not all(
            math.isfinite(value) for value in (length, angle, dihedral)
        ):
            return None
        parts.append(
            (
                name,
                element if isinstance(element, str) else str(element),
                refs,
                length,
                angle,
                dihedral,
            )
        )
        placed.add(name)
    return (parent, tuple(parts), _spec_extra_bonds(spec))


def _get_spec_reference_geometry(
    spec,
) -> Optional[_ResidueReferenceGeometry]:
    signature = _spec_reference_signature(spec)
    if signature is None:
        return None
    cached = _SPEC_REFERENCE_CACHE.get(signature)
    if cached is not None:
        return cached
    parent = signature[0]
    from . import PeptideBuilder as builder_module
    from .residue_spec import SpecGeo

    try:
        spec_geo = SpecGeo(spec, geometry(parent))
        structure = builder_module.initialize_res(spec_geo)
        reference_residue = next(iter(structure[0]["A"]))
    except (
        ArithmeticError,
        AttributeError,
        FileNotFoundError,
        IndexError,
        KeyError,
        OSError,
        OverflowError,
        TypeError,
        ValueError,
    ):
        return None
    coords = _builder_residue_coords(reference_residue)
    if not {"N", "CA", "C"} <= set(coords):
        return None
    edges: List[Tuple[str, str]] = [("N", "CA"), ("CA", "C"), ("C", "O")]
    for name, _element, refs, _length, _angle, _dihedral in signature[1]:
        edges.append((name, refs[2]))
    edges.extend(signature[2])
    reference = _build_reference_geometry(coords, edges)
    if reference is not None:
        _SPEC_REFERENCE_CACHE[signature] = reference
    return reference


def _backbone_prechecked_triplets() -> set:
    return {
        _triplet_key("N", "CA", "C"),
        _triplet_key("CA", "C", "O"),
    }


def _atom_spec_prechecked_triplets(atom_specs) -> set:
    checked = set()
    if not atom_specs:
        return checked
    for atom_spec in atom_specs:
        try:
            name = atom_spec.name
            refs = tuple(atom_spec.refs)
            expected_length = float(atom_spec.length)
            expected_angle = float(atom_spec.angle)
        except (AttributeError, OverflowError, TypeError, ValueError):
            continue
        if (
            not isinstance(name, str)
            or not name
            or len(refs) != 3
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != 3
            or name in refs
        ):
            continue
        if not (
            math.isfinite(expected_length)
            and math.isfinite(expected_angle)
        ):
            continue
        checked.add(_triplet_key(refs[1], refs[2], name))
    return checked


def _check_reference_sibling_angles(
    report: ValidationReport,
    residue: Residue,
    reference: _ResidueReferenceGeometry,
    angle_tolerance: float,
    prechecked_triplets,
    non_finite_residues=None,
) -> None:
    if reference is None:
        return
    if id(residue) in (non_finite_residues or ()):
        return
    residue_id = residue.id[1]
    for atom_a, center, atom_b, expected in reference.angles:
        if _triplet_key(atom_a, center, atom_b) in prechecked_triplets:
            continue
        atoms = _atoms(residue, (atom_a, center, atom_b))
        if atoms is None:
            continue
        if not all(
            _atom_has_finite_coordinates(atom) for atom in atoms
        ):
            continue
        if not math.isfinite(expected):
            continue
        try:
            value = _angle_degrees(atoms[0], atoms[1], atoms[2])
        except (
            ArithmeticError,
            AttributeError,
            IndexError,
            TypeError,
            ValueError,
        ):
            continue
        if not math.isfinite(value):
            continue
        if abs(value - expected) > angle_tolerance:
            _add_issue(
                report,
                "warning",
                "bond_angle",
                residue_id,
                "Angle {}-{}-{} deviates from the reference value".format(
                    atom_a, center, atom_b
                ),
                value=value,
                expected=expected,
            )


def _check_intra_residue_clashes(
    report: ValidationReport,
    residue: Residue,
    reference: _ResidueReferenceGeometry,
    clash_cutoff: Optional[float],
    non_finite_residues=None,
) -> None:
    """Report nonbonded heavy-atom pairs closer than ``clash_cutoff``.

    Directly bonded heavy-atom pairs from the reference bond graph (plus the
    terminal C-OXT bond when OXT is present) are excluded; 1-3 and longer
    nonbonded pairs are checked so collapsed bond angles and steric overlaps
    are still reported. Hydrogens and non-finite residues are skipped.
    """
    if reference is None or clash_cutoff is None:
        return
    if id(residue) in (non_finite_residues or ()):
        return
    residue_id = residue.id[1]
    heavy_atoms = []
    for atom in residue.get_atoms():
        element = (getattr(atom, "element", "") or "").strip().upper()
        if element in ("H", "D", "T"):
            continue
        heavy_atoms.append(atom)
    if len(heavy_atoms) < 2:
        return
    bonded = set()
    for atom_a, atom_b in reference.edges:
        bonded.add((atom_a, atom_b))
        bonded.add((atom_b, atom_a))
    if "OXT" in residue and "C" in residue:
        bonded.add(("C", "OXT"))
        bonded.add(("OXT", "C"))
    for first_index in range(len(heavy_atoms)):
        atom_a = heavy_atoms[first_index]
        name_a = atom_a.get_name()
        if not _atom_has_finite_coordinates(atom_a):
            continue
        for second_index in range(first_index + 1, len(heavy_atoms)):
            atom_b = heavy_atoms[second_index]
            name_b = atom_b.get_name()
            if (name_a, name_b) in bonded:
                continue
            if not _atom_has_finite_coordinates(atom_b):
                continue
            try:
                distance = _distance(atom_a, atom_b)
            except (
                ArithmeticError,
                AttributeError,
                IndexError,
                TypeError,
                ValueError,
            ):
                continue
            if not math.isfinite(distance):
                continue
            if distance < clash_cutoff:
                _add_issue(
                    report,
                    "warning",
                    "intra_residue_clash",
                    residue_id,
                    "Intra-residue clash: atom {} clashes with atom {} of "
                    "residue {} at {:.3f} A".format(
                        name_a, name_b, residue_id, distance
                    ),
                    value=distance,
                    expected=clash_cutoff,
                )


def _check_residue_reference_checks(
    report: ValidationReport,
    residue: Residue,
    reference: Optional[_ResidueReferenceGeometry],
    angle_tolerance: float,
    clash_cutoff: Optional[float],
    prechecked_triplets,
    non_finite_residues=None,
) -> None:
    if reference is None:
        return
    if id(residue) in (non_finite_residues or ()):
        return
    _check_reference_sibling_angles(
        report,
        residue,
        reference,
        angle_tolerance,
        prechecked_triplets,
        non_finite_residues,
    )
    if clash_cutoff is not None:
        _check_intra_residue_clashes(
            report,
            residue,
            reference,
            clash_cutoff,
            non_finite_residues,
        )


def _check_oxt_geometry(
    report: ValidationReport,
    residue: Residue,
    expected_angle: Optional[float],
    bond_tolerance: float,
    angle_tolerance: float,
    non_finite_residues=None,
) -> None:
    if "OXT" not in residue:
        return
    if id(residue) in (non_finite_residues or ()):
        return
    atoms = _atoms(residue, ("CA", "C", "O", "OXT"))
    if atoms is None:
        return
    if not all(_atom_has_finite_coordinates(atom) for atom in atoms):
        return
    ca_atom, c_atom, _o_atom, oxt_atom = atoms
    residue_id = residue.id[1]
    try:
        length = _distance(c_atom, oxt_atom)
    except (
        ArithmeticError,
        AttributeError,
        IndexError,
        TypeError,
        ValueError,
    ):
        length = None
    if (
        length is not None
        and math.isfinite(length)
        and abs(length - _OXT_LENGTH) > bond_tolerance
    ):
        _add_issue(
            report,
            "warning",
            "bond_length",
            residue_id,
            "Bond C-OXT deviates from the reference length",
            value=length,
            expected=_OXT_LENGTH,
        )
    if expected_angle is None:
        return
    try:
        expected = float(expected_angle)
    except (TypeError, ValueError, OverflowError):
        return
    if not math.isfinite(expected):
        return
    try:
        actual = _angle_degrees(ca_atom, c_atom, oxt_atom)
    except (
        ArithmeticError,
        AttributeError,
        IndexError,
        TypeError,
        ValueError,
    ):
        return
    if not math.isfinite(actual):
        return
    if abs(actual - expected) > angle_tolerance:
        _add_issue(
            report,
            "warning",
            "bond_angle",
            residue_id,
            "Angle CA-C-OXT deviates from the reference value",
            value=actual,
            expected=expected,
        )


def _oxt_reference_angle(parent_key) -> Optional[float]:
    if not isinstance(parent_key, str) or not parent_key:
        return None
    try:
        return float(geometry(parent_key).CA_C_O_angle)
    except (AttributeError, TypeError, ValueError):
        return None


def _check_duplicate_atoms(
    report: ValidationReport, residue: Residue
) -> None:
    counts: Dict[str, int] = {}
    for atom in residue.get_atoms():
        name = atom.get_name()
        counts[name] = counts.get(name, 0) + 1
    for name in sorted(counts):
        if counts[name] > 1:
            _add_issue(
                report,
                "error",
                "duplicate_atom",
                residue.id[1],
                "Atom {} appears {} times".format(name, counts[name]),
            )


def _check_missing_atoms(
    report: ValidationReport, residue: Residue, required: Sequence[str]
) -> None:
    for name in required:
        if name not in residue:
            _add_issue(
                report,
                "error",
                "missing_atom",
                residue.id[1],
                "Missing required atom {}".format(name),
            )


def _check_oxt_position(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
    is_cap: bool,
) -> None:
    """Check OXT placement; a missing OXT is not an error."""
    if not any(atom.get_name() == "OXT" for atom in residue.get_atoms()):
        return
    if position == n_residues - 1 and not is_cap:
        return
    _add_issue(
        report,
        "error",
        "oxt_position",
        residue.id[1],
        "OXT is only allowed on the last residue of a chain and "
        "must not be placed on an ACE/NME cap",
    )


def _check_standard_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
    parent_key: Optional[str] = None,
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    non_finite_residues=None,
    clash_cutoff: Optional[float] = None,
) -> None:
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=False)
    _check_missing_atoms(report, residue, _STANDARD_BACKBONE)
    parent_atoms = (
        _standard_parent_sidechain_atoms(parent_key)
        if parent_key is not None
        else None
    )
    if parent_atoms:
        _check_missing_atoms(
            report,
            residue,
            tuple(atom_spec.name for atom_spec in parent_atoms),
        )
    if parent_key is not None:
        _check_standard_sidechain_geometry(
            report,
            residue,
            parent_key,
            bond_tolerance,
            angle_tolerance,
            non_finite_residues,
            atom_specs=parent_atoms,
        )
        if position == n_residues - 1:
            _check_oxt_geometry(
                report,
                residue,
                _oxt_reference_angle(parent_key),
                bond_tolerance,
                angle_tolerance,
                non_finite_residues,
            )
        _check_parent_ring_geometry(
            report,
            residue,
            parent_key,
            bond_tolerance,
            non_finite_residues,
        )
        if parent_atoms is not None:
            reference = _get_standard_reference_geometry(parent_key)
            prechecked = _backbone_prechecked_triplets() | (
                _atom_spec_prechecked_triplets(parent_atoms)
            )
            _check_residue_reference_checks(
                report,
                residue,
                reference,
                angle_tolerance,
                clash_cutoff,
                prechecked,
                non_finite_residues,
            )


def _check_library_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
    spec,
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    non_finite_residues=None,
    clash_cutoff: Optional[float] = None,
) -> None:
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=False)
    required = _STANDARD_BACKBONE + tuple(
        atom.name for atom in spec.atoms
    )
    _check_missing_atoms(report, residue, required)
    _check_sidechain_geometry(
        report,
        residue,
        spec,
        bond_tolerance,
        angle_tolerance,
        non_finite_residues,
    )
    parent = getattr(spec, "parent", None)
    _check_parent_ring_geometry(
        report,
        residue,
        parent,
        bond_tolerance,
        non_finite_residues,
    )
    if position == n_residues - 1:
        _check_oxt_geometry(
            report,
            residue,
            _oxt_reference_angle(parent),
            bond_tolerance,
            angle_tolerance,
            non_finite_residues,
        )
    reference = _get_spec_reference_geometry(spec)
    prechecked = _backbone_prechecked_triplets() | (
        _atom_spec_prechecked_triplets(getattr(spec, "atoms", ()))
    )
    _check_residue_reference_checks(
        report,
        residue,
        reference,
        angle_tolerance,
        clash_cutoff,
        prechecked,
        non_finite_residues,
    )


def _atom_has_finite_coordinates(atom: Atom) -> bool:
    raw_coord = atom.get_coord()
    try:
        coords = tuple(float(raw_coord[index]) for index in range(3))
    except (TypeError, ValueError, IndexError):
        return False
    return all(math.isfinite(value) for value in coords)


def _check_sidechain_geometry(
    report: ValidationReport,
    residue: Residue,
    spec,
    bond_tolerance: float,
    angle_tolerance: float,
    non_finite_residues=None,
) -> None:
    """Check spec side-chain bond lengths and angles against the reference.

    Each spec atom is placed from its three references, so the bond
    ``atom -- refs[2]`` is compared with ``length`` and the angle
    ``refs[1] -- refs[2] -- atom`` with ``angle``. Atoms whose own or
    reference coordinates are missing or non-finite, or whose spec fields are
    malformed, are skipped: their structural problems are reported by the
    atom-presence and non-finite-coordinate checks instead of generating
    misleading geometry warnings.
    """
    atom_specs = getattr(spec, "atoms", None)
    _check_atom_specs_geometry(
        report,
        residue,
        atom_specs,
        bond_tolerance,
        angle_tolerance,
        non_finite_residues,
    )


def _check_atom_specs_geometry(
    report: ValidationReport,
    residue: Residue,
    atom_specs,
    bond_tolerance: float,
    angle_tolerance: float,
    non_finite_residues=None,
) -> None:
    """Check AtomSpecs (spec or standard parent) geometrically."""
    if id(residue) in (non_finite_residues or ()):
        return
    if not atom_specs:
        return
    residue_id = residue.id[1]
    for atom_spec in atom_specs:
        try:
            name = atom_spec.name
            refs = tuple(atom_spec.refs)
            expected_length = float(atom_spec.length)
            expected_angle = float(atom_spec.angle)
        except (AttributeError, OverflowError, TypeError, ValueError):
            continue
        if (
            not isinstance(name, str)
            or not name
            or len(refs) != 3
            or not all(isinstance(ref, str) and ref for ref in refs)
            or len(set(refs)) != 3
            or name in refs
        ):
            continue
        if not (
            math.isfinite(expected_length)
            and math.isfinite(expected_angle)
        ):
            continue

        atom = _atom(residue, name)
        ref_atoms = _atoms(residue, refs)
        if atom is None or ref_atoms is None:
            continue
        if not all(
            _atom_has_finite_coordinates(item)
            for item in (atom,) + ref_atoms
        ):
            continue

        _, ref_b, ref_c = ref_atoms
        try:
            _check_distance(
                report,
                residue_id,
                atom,
                ref_c,
                "{}-{}".format(name, refs[2]),
                expected_length,
                bond_tolerance,
            )
            _check_angle(
                report,
                residue_id,
                ref_b,
                ref_c,
                atom,
                "{}-{}-{}".format(refs[1], refs[2], name),
                expected_angle,
                angle_tolerance,
            )
        except (
            ArithmeticError,
            AttributeError,
            IndexError,
            TypeError,
            ValueError,
        ):
            continue


def _check_standard_sidechain_geometry(
    report: ValidationReport,
    residue: Residue,
    parent_key: str,
    bond_tolerance: float,
    angle_tolerance: float,
    non_finite_residues=None,
    atom_specs=_ATOM_SPECS_UNSET,
) -> None:
    """Check a standard residue side chain against its L parent build tree.

    The same AtomSpec tree is used for L and D coordinates because bond
    lengths and angles are invariant under mirror inversion; PDB standard
    residue names do not encode chirality, so the L parent key is used for
    both. If the built-in residue library data is missing or unreadable the
    side-chain check is skipped gracefully: standard validation must keep
    working without the optional catalog data.
    """
    if not isinstance(parent_key, str) or not parent_key:
        return
    if atom_specs is _ATOM_SPECS_UNSET:
        atom_specs = _standard_parent_sidechain_atoms(parent_key)
    if atom_specs is None:
        return
    _check_atom_specs_geometry(
        report,
        residue,
        atom_specs,
        bond_tolerance,
        angle_tolerance,
        non_finite_residues,
    )


def _ring_plane_max_deviation(ring_atoms: Sequence[Atom]) -> float:
    """Return the maximum distance of ring atoms from their best-fit plane."""
    points = np.array(
        [
            [float(atom.get_coord()[index]) for index in range(3)]
            for atom in ring_atoms
        ],
        dtype=float,
    )
    centered = points - points.mean(axis=0)
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    normal = vh[-1]
    return float(np.max(np.abs(centered @ normal)))


def _check_parent_ring_geometry(
    report: ValidationReport,
    residue: Residue,
    parent,
    bond_tolerance: float,
    non_finite_residues=None,
) -> None:
    """Check parent ring-closure bonds and aromatic ring planarity.

    Standard side-chain build trees place ``CZ``/``NE2``/``CH2``/``CD`` from
    three earlier atoms, leaving the final ring-closure bond implicit. The
    known closure bonds of parents F, Y, H, W and P are checked against the
    corrected reference constants in ``_RING_CLOSURE_BONDS``; aromatic rings
    of F, Y, H and W are checked for planarity against
    ``RING_PLANARITY_TOLERANCE``. Proline is a saturated puckered ring and is
    checked for closure only. Checks run only when all required ring atoms
    exist with finite coordinates, so partial custom specs and non-finite
    residues are skipped gracefully; novel rings added by custom/CCD residues
    are not inferred from the parent.
    """
    if not isinstance(parent, str) or not parent:
        return
    if id(residue) in (non_finite_residues or ()):
        return
    parent_key = parent.upper()
    residue_id = residue.id[1]

    for atom_a, atom_b, expected_length in _RING_CLOSURE_BONDS.get(
        parent_key, ()
    ):
        pair = _atoms(residue, (atom_a, atom_b))
        if pair is None:
            continue
        if not all(_atom_has_finite_coordinates(atom) for atom in pair):
            continue
        try:
            value = _distance(pair[0], pair[1])
        except (ArithmeticError, TypeError, ValueError):
            continue
        if not math.isfinite(value):
            continue
        if abs(value - expected_length) > bond_tolerance:
            _add_issue(
                report,
                "warning",
                "bond_length",
                residue_id,
                "Ring-closure bond {}-{} deviates from the reference "
                "length".format(atom_a, atom_b),
                value=value,
                expected=expected_length,
            )

    for ring in _AROMATIC_RINGS.get(parent_key, ()):
        ring_atoms = _atoms(residue, ring)
        if ring_atoms is None:
            continue
        if not all(
            _atom_has_finite_coordinates(atom) for atom in ring_atoms
        ):
            continue
        try:
            deviation = _ring_plane_max_deviation(ring_atoms)
        except (
            ArithmeticError,
            TypeError,
            ValueError,
            np.linalg.LinAlgError,
        ):
            continue
        if not math.isfinite(deviation):
            continue
        if deviation > RING_PLANARITY_TOLERANCE:
            _add_issue(
                report,
                "warning",
                "ring_nonplanar",
                residue_id,
                "Aromatic ring {} is not planar (max deviation {:.3f} A "
                "exceeds {:.3f} A)".format(
                    "-".join(ring),
                    deviation,
                    RING_PLANARITY_TOLERANCE,
                ),
                value=deviation,
                expected=0.0,
            )


def _check_cap_residue(
    report: ValidationReport,
    residue: Residue,
    position: int,
    n_residues: int,
) -> None:
    name = residue.get_resname().strip()
    residue_id = residue.id[1]
    _check_duplicate_atoms(report, residue)
    _check_oxt_position(report, residue, position, n_residues, is_cap=True)

    if name == "ACE":
        if position != 0:
            _add_issue(
                report,
                "error",
                "cap_position",
                residue_id,
                "ACE must be the first residue of the chain",
            )
        _check_missing_atoms(report, residue, ("CH3", "C", "O"))
        if "N" in residue:
            _add_issue(
                report,
                "error",
                "cap_atoms",
                residue_id,
                "ACE must not contain a backbone N atom",
            )
        return

    if position != n_residues - 1:
        _add_issue(
            report,
            "error",
            "cap_position",
            residue_id,
            "NME must be the last residue of the chain",
        )
    _check_missing_atoms(report, residue, ("N", "CH3"))
    for atom_name in ("C", "O"):
        if atom_name in residue:
            _add_issue(
                report,
                "error",
                "cap_atoms",
                residue_id,
                "NME must not contain a {} atom".format(atom_name),
            )


def _check_non_finite_coordinates(
    report: ValidationReport, chain: Chain
) -> set:
    """Report non-finite atom coordinates and return affected residue ids.

    The returned set contains ``id(residue)`` values so downstream geometry,
    chirality and clash checks can skip residues whose coordinates cannot be
    compared meaningfully.
    """
    affected = set()
    for residue in chain.get_residues():
        residue_id = residue.id[1]
        resname = residue.get_resname().strip()
        for atom in residue.get_atoms():
            raw_coord = atom.get_coord()
            try:
                coords = tuple(
                    float(raw_coord[index]) for index in range(3)
                )
            except (TypeError, ValueError, IndexError):
                coords = None
            finite = coords is not None and all(
                math.isfinite(value) for value in coords
            )
            if finite:
                continue
            affected.add(id(residue))
            if coords is not None:
                coords_text = "({}, {}, {})".format(*coords)
            else:
                coords_text = repr(raw_coord)
            _add_issue(
                report,
                "error",
                "non_finite_coordinate",
                residue_id,
                "Atom {} of residue {} {} has non-finite coordinates "
                "{}".format(
                    atom.get_name(), resname, residue_id, coords_text
                ),
            )
    return affected


def _check_distance(
    report: ValidationReport,
    residue_id: int,
    atom_a: Atom,
    atom_b: Atom,
    label: str,
    expected: float,
    tolerance: float,
) -> None:
    value = _distance(atom_a, atom_b)
    if abs(value - expected) > tolerance:
        _add_issue(
            report,
            "warning",
            "bond_length",
            residue_id,
            "Bond {} deviates from the reference length".format(label),
            value=value,
            expected=expected,
        )


def _check_angle(
    report: ValidationReport,
    residue_id: int,
    atom_a: Atom,
    atom_b: Atom,
    atom_c: Atom,
    label: str,
    expected: float,
    tolerance: float,
) -> None:
    value = _angle_degrees(atom_a, atom_b, atom_c)
    if abs(value - expected) > tolerance:
        _add_issue(
            report,
            "warning",
            "bond_angle",
            residue_id,
            "Angle {} deviates from the reference value".format(label),
            value=value,
            expected=expected,
        )


def _check_backbone_geometry(
    report: ValidationReport,
    standard: Sequence[Tuple[int, Residue, str]],
    bond_tolerance: float,
    angle_tolerance: float,
    omega_tolerance: float,
    non_finite_residues=None,
) -> None:
    bad_residues = non_finite_residues or ()
    for index, (position, residue, one_letter) in enumerate(standard):
        if id(residue) in bad_residues:
            continue
        residue_id = residue.id[1]
        geo = geometry(one_letter)

        n_ca = _atoms(residue, ("N", "CA"))
        if n_ca is not None:
            _check_distance(
                report,
                residue_id,
                n_ca[0],
                n_ca[1],
                "N-CA",
                geo.CA_N_length,
                bond_tolerance,
            )
        ca_c = _atoms(residue, ("CA", "C"))
        if ca_c is not None:
            _check_distance(
                report,
                residue_id,
                ca_c[0],
                ca_c[1],
                "CA-C",
                geo.CA_C_length,
                bond_tolerance,
            )
        c_o = _atoms(residue, ("C", "O"))
        if c_o is not None:
            _check_distance(
                report,
                residue_id,
                c_o[0],
                c_o[1],
                "C-O",
                geo.C_O_length,
                bond_tolerance,
            )

        n_ca_c = _atoms(residue, ("N", "CA", "C"))
        if n_ca_c is not None:
            _check_angle(
                report,
                residue_id,
                n_ca_c[0],
                n_ca_c[1],
                n_ca_c[2],
                "N-CA-C",
                geo.N_CA_C_angle,
                angle_tolerance,
            )
        ca_c_o = _atoms(residue, ("CA", "C", "O"))
        if ca_c_o is not None:
            _check_angle(
                report,
                residue_id,
                ca_c_o[0],
                ca_c_o[1],
                ca_c_o[2],
                "CA-C-O",
                geo.CA_C_O_angle,
                angle_tolerance,
            )

        if index + 1 >= len(standard):
            continue
        next_position, next_residue, next_letter = standard[index + 1]
        if id(next_residue) in bad_residues:
            continue
        if next_position == position + 1:
            _check_peptide_bond(
                report,
                residue,
                next_residue,
                geometry(next_letter),
                bond_tolerance,
                angle_tolerance,
                omega_tolerance,
            )


def _check_peptide_bond(
    report: ValidationReport,
    residue: Residue,
    next_residue: Residue,
    next_geo: Geo,
    bond_tolerance: float,
    angle_tolerance: float,
    omega_tolerance: float,
) -> None:
    """Check the peptide bond between two consecutive standard residues."""
    residue_id = next_residue.id[1]
    previous_ca = _atom(residue, "CA")
    previous_c = _atom(residue, "C")
    next_n = _atom(next_residue, "N")
    next_ca = _atom(next_residue, "CA")

    if previous_c is not None and next_n is not None:
        _check_distance(
            report,
            residue_id,
            previous_c,
            next_n,
            "C-N",
            next_geo.peptide_bond,
            bond_tolerance,
        )
    if previous_ca is not None and previous_c is not None and next_n is not None:
        _check_angle(
            report,
            residue_id,
            previous_ca,
            previous_c,
            next_n,
            "CA-C-N",
            next_geo.CA_C_N_angle,
            angle_tolerance,
        )
    if previous_c is not None and next_n is not None and next_ca is not None:
        _check_angle(
            report,
            residue_id,
            previous_c,
            next_n,
            next_ca,
            "C-N-CA",
            next_geo.C_N_CA_angle,
            angle_tolerance,
        )
    if (
        previous_ca is not None
        and previous_c is not None
        and next_n is not None
        and next_ca is not None
    ):
        omega = _dihedral_degrees(previous_ca, previous_c, next_n, next_ca)
        deviation = min(abs(omega), abs(abs(omega) - 180.0))
        if deviation > omega_tolerance:
            _add_issue(
                report,
                "warning",
                "omega_nonplanar",
                residue_id,
                "Peptide bond deviates from planarity (0 or 180 degrees)",
                value=omega,
                expected=180.0,
            )


def _library_spec_for_pdb_name(name: str, catalog=None):
    """Return the catalog-resolved spec for a non-standard PDB residue name.

    Genuine unknown names return ``None`` and are reported as unsupported
    residues by the caller.  Missing or corrupt built-in library data (and
    corrupt cached CCD components) must not be masked as unknown/unsupported:
    ``FileNotFoundError`` and ``ValueError`` from catalog resolution
    propagate unchanged with their data-path context.  Standard/cap names are
    handled before this lookup, and self-contained custom definitions resolve
    without reading the built-in library, so they remain unaffected when the
    optional data file is absent.
    """
    effective_catalog = residue_library if catalog is None else catalog
    try:
        return effective_catalog.spec_for_pdb_name(name)
    except ValueError as error:
        if effective_catalog is residue_library:
            try:
                path_text = str(residue_library.DATA_PATH)
            except Exception:
                path_text = repr(
                    getattr(residue_library, "DATA_PATH", "<unknown>")
                )
            if path_text not in str(error):
                raise ValueError(
                    "Could not read residue library data from {}: {}".format(
                        path_text, error
                    )
                ) from error
        raise


def _resolve_expected_sequence(
    sequence: Sequence[str],
    catalog=None,
) -> List[Tuple[str, str, str]]:
    """Resolve a list/tuple sequence into expected PDB names and chirality."""
    effective_catalog = residue_library if catalog is None else catalog
    expected = []
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "sequence[{}] must be a string residue key, got {}".format(
                    index, type(key).__name__
                )
            )
        if key in _CAP_RESIDUES:
            raise ValueError(
                "sequence must not contain ACE or NME caps; caps are not "
                "part of the uncapped sequence"
            )
        try:
            kind, value = effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error
        if kind == "standard":
            if value in _CAP_RESIDUES:
                raise ValueError(
                    "sequence must not contain ACE or NME caps; caps are "
                    "not part of the uncapped sequence"
                )
            expected.append(
                (
                    key,
                    _ONE_TO_THREE[value.upper()],
                    "L" if value.isupper() else "D",
                )
            )
        else:
            spec = value
            expected.append((key, spec.pdb_name, spec.chirality))
    return expected


def _check_sequence_and_chirality(
    report: ValidationReport,
    records: Sequence[Tuple[int, Residue, Optional[str], Optional[object]]],
    sequence: str,
    non_finite_residues=None,
) -> None:
    if len(records) != len(sequence):
        _add_issue(
            report,
            "error",
            "sequence_mismatch",
            None,
            "Sequence has {} residue(s) but the structure has {} standard "
            "residue(s)".format(len(sequence), len(records)),
        )
        return

    bad_residues = non_finite_residues or ()
    expected_sign = _l_chirality_sign()
    for (_, residue, one_letter, spec), letter in zip(records, sequence):
        if spec is not None:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence letter "
                "{!r}".format(
                    residue.get_resname().strip(), spec.parent, letter
                ),
            )
            continue
        if letter.upper() != one_letter:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence letter "
                "{!r}".format(residue.get_resname().strip(), one_letter, letter),
            )
            continue
        if id(residue) in bad_residues:
            continue
        if one_letter == "G" or "CB" not in residue:
            continue
        if _atoms(residue, ("N", "CA", "C")) is None:
            continue
        sign = expected_sign if letter.isupper() else -expected_sign
        volume = _chirality_volume(residue)
        if volume * sign < 0:
            configuration = "L" if letter.isupper() else "D"
            _add_issue(
                report,
                "error",
                "chirality_mismatch",
                residue.id[1],
                "CA chirality does not match the {} configuration given by "
                "the sequence".format(configuration),
                value=volume,
            )


def _check_sequence_and_chirality_keys(
    report: ValidationReport,
    records: Sequence[Tuple[int, Residue, Optional[str], Optional[object]]],
    expected_items: Sequence[Tuple[str, str, str]],
    non_finite_residues=None,
) -> None:
    if len(records) != len(expected_items):
        _add_issue(
            report,
            "error",
            "sequence_mismatch",
            None,
            "Sequence has {} residue(s) but the structure has {} "
            "residue(s)".format(len(expected_items), len(records)),
        )
        return

    bad_residues = non_finite_residues or ()
    expected_sign = _l_chirality_sign()
    for (_, residue, one_letter, _), (
        key,
        expected_pdb,
        expected_chirality,
    ) in zip(records, expected_items):
        actual_name = residue.get_resname().strip()
        if actual_name != expected_pdb:
            _add_issue(
                report,
                "error",
                "sequence_mismatch",
                residue.id[1],
                "Structure residue {} ({}) does not match sequence residue "
                "{!r}".format(
                    actual_name,
                    one_letter if one_letter is not None else actual_name,
                    key,
                ),
            )
            continue
        if id(residue) in bad_residues:
            continue
        if expected_pdb == "GLY" or "CB" not in residue:
            continue
        if _atoms(residue, ("N", "CA", "C")) is None:
            continue
        sign = expected_sign if expected_chirality == "L" else -expected_sign
        volume = _chirality_volume(residue)
        if volume * sign < 0:
            _add_issue(
                report,
                "error",
                "chirality_mismatch",
                residue.id[1],
                "CA chirality does not match the {} configuration given by "
                "the sequence".format(expected_chirality),
                value=volume,
            )


def _check_clashes(
    report: ValidationReport,
    residues: Sequence[Residue],
    clash_cutoff: float,
    non_finite_residues=None,
) -> None:
    """Report heavy-atom clashes between non-adjacent chain residues.

    Adjacent residues in chain/polymeric order (index difference 1) are
    skipped because they are covalently linked; adjacency is based on order,
    not residue numbers, so numbering gaps do not create false peptide-bond
    clashes and non-adjacent residues that share numbers/insertion codes are
    still checked.
    """
    bad_residues = non_finite_residues or ()
    heavy_atoms = []
    for residue in residues:
        atoms = [
            atom
            for atom in residue.get_atoms()
            if atom.element.strip().upper() != "H"
        ]
        heavy_atoms.append((residue, atoms))

    for index, (residue, atoms) in enumerate(heavy_atoms):
        if id(residue) in bad_residues:
            continue
        for other_index in range(index + 1, len(heavy_atoms)):
            if other_index == index + 1:
                continue
            other_residue, other_atoms = heavy_atoms[other_index]
            if id(other_residue) in bad_residues:
                continue
            for atom in atoms:
                for other in other_atoms:
                    distance = _distance(atom, other)
                    if distance < clash_cutoff:
                        _add_issue(
                            report,
                            "warning",
                            "clash",
                            residue.id[1],
                            "Atom {} of residue {} clashes with atom {} of "
                            "residue {} at {:.3f} A".format(
                                atom.get_name(),
                                residue.id[1],
                                other.get_name(),
                                other_residue.id[1],
                                distance,
                            ),
                            value=distance,
                            expected=clash_cutoff,
                        )


def validate_structure(
    structure: Structure,
    sequence: Optional[Union[str, Sequence[str]]] = None,
    strict: bool = False,
    *,
    model_id: int = 0,
    chain_id: str = "A",
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    omega_tolerance: float = 30.0,
    check_clashes: bool = True,
    clash_cutoff: float = 1.8,
    catalog=None,
) -> ValidationReport:
    """Check a built peptide for geometry and stereochemistry problems.

    The structure is inspected but never modified. Non-finite atom
    coordinates, missing standard/spec side-chain atoms, bond lengths, bond
    angles (including sibling bond angles at every multi-neighbour heavy
    atom), peptide-bond planarity, OXT geometry, cap/OXT placement, CA
    chirality, heavy-atom clashes (between non-adjacent residues and
    intra-residue nonbonded pairs), and side-chain bond lengths/angles of
    standard residues (against the standard L parent build trees) and spec
    residues (novel library, custom and CCD) are reported as warnings or
    errors. Tree-omitted ring-closure bonds, parent/CCD ring geometry and
    aromatic ring planarity of standard and spec residues whose parent is F,
    Y, H, W or P are also checked when the required ring atoms are present
    (proline is checked for ring closure only because its saturated ring is
    puckered). If the built-in residue library data file is missing or
    unreadable, standard side-chain checks are skipped gracefully without
    raising.
    A clean report is not evidence of energetic or conformational stability.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to validate.
    sequence : str or list/tuple of str, optional
        Uncapped sequence of residues, in structure order. A string is a
        standard one-letter sequence (uppercase L, lowercase D). A list/tuple
        may contain standard one-letter keys and/or library product/alias
        keys such as ``"S:phosphorylation"`` (and custom keys such as
        ``"custom:MYRES"`` or catalog-resolved CCD keys such as
        ``"ccd:SEP"`` when ``catalog`` is supplied); aliases expect their
        equivalent standard residue. When given, the residue count, residue
        names and CA chirality are checked. When omitted, sequence and
        chirality are not checked (recognized spec residues are still
        validated for atoms, backbone geometry and side-chain geometry when
        their spec is available).
    strict : bool, optional
        When True, raise :class:`PeptideValidationError` if the report
        contains an error. When False (default), only report issues.
    model_id : int, optional
        Model index to validate (default 0).
    chain_id : str, optional
        Chain id to validate (default ``"A"``).
    bond_tolerance : float, optional
        Maximum absolute deviation of a backbone, standard side-chain, spec
        side-chain, ring-closure or C-OXT bond length from the reference
        value, in Angstrom (default 0.05). Must be a finite real number >= 0
        (booleans are rejected).
    angle_tolerance : float, optional
        Maximum absolute deviation of a backbone, standard side-chain, spec
        side-chain, sibling bond or CA-C-OXT angle from the reference value,
        in degrees (default 5.0). Must be a finite real number >= 0 (booleans
        are rejected).
    omega_tolerance : float, optional
        Maximum deviation of the peptide-bond dihedral from planarity, in
        degrees (default 30.0). Both 0 (cis) and 180 (trans) are accepted, so
        proline cis bonds are not flagged. Must be a finite real number >= 0
        (booleans are rejected).
    check_clashes : bool, optional
        Whether to check heavy-atom clashes between non-adjacent residues
        and intra-residue nonbonded heavy-atom pairs (default True). Must be
        a bool.
    clash_cutoff : float, optional
        Distance below which two nonbonded heavy atoms are reported as a
        clash, in Angstrom (default 1.8). Inter-residue checks compare
        non-adjacent residues in chain order (adjacent residue pairs with
        index difference 1 are skipped regardless of residue numbering);
        intra-residue checks compare nonbonded heavy-atom pairs within each
        residue (directly bonded pairs from the reference bond graph are
        excluded, hydrogens are ignored). Must be a finite real number > 0
        (booleans are rejected).
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` residue
        keys, custom PDB names and resolved CCD keys/PDB names in addition to
        the built-in residue library. When omitted, only standard residues/
        caps and the built-in library are recognized.

    Returns
    -------
    ValidationReport
        Issues found, with convenient ``errors``, ``warnings`` and ``ok``
        accessors.

    Raises
    ------
    ValueError
        If the requested model or chain does not exist, or if ``sequence``
        is not a string, list/tuple, or ``None``, or if a tolerance/cutoff/
        boolean parameter is invalid, or if built-in residue library data
        needed to resolve a library/CCD residue is corrupt/invalid (the
        message includes the data path).
    FileNotFoundError
        If a non-standard residue requires the built-in residue library to
        resolve its PDB name and the data file (``residue_library.DATA_PATH``)
        does not exist; the message includes the attempted path.  Standard
        residues and caps still validate in that case (optional standard
        side-chain checks are skipped gracefully).
    PeptideValidationError
        If ``strict`` is True and the report contains at least one error.
    """
    if sequence is not None and not isinstance(
        sequence, (str, list, tuple)
    ):
        raise ValueError(
            "sequence must be a string or a list/tuple of residue keys, or "
            "None"
        )
    bond_tolerance = _validate_real_parameter(
        "bond_tolerance", bond_tolerance, allow_zero=True
    )
    angle_tolerance = _validate_real_parameter(
        "angle_tolerance", angle_tolerance, allow_zero=True
    )
    omega_tolerance = _validate_real_parameter(
        "omega_tolerance", omega_tolerance, allow_zero=True
    )
    clash_cutoff = _validate_real_parameter(
        "clash_cutoff", clash_cutoff, allow_zero=False
    )
    check_clashes = _validate_bool_parameter(
        "check_clashes", check_clashes
    )
    strict = _validate_bool_parameter("strict", strict)
    effective_catalog = residue_library if catalog is None else catalog
    expected_items = None
    if isinstance(sequence, (list, tuple)):
        expected_items = _resolve_expected_sequence(
            sequence, effective_catalog
        )

    chain = _get_chain(structure, model_id, chain_id)
    report = ValidationReport()
    non_finite_residues = _check_non_finite_coordinates(report, chain)
    residues = [residue for residue in chain if residue.id[0] == " "]
    if not residues:
        _add_issue(
            report,
            "error",
            "empty_chain",
            None,
            "Chain {!r} contains no residues".format(chain_id),
        )

    # (position in the chain, residue, geometry reference key)
    backbone_records: List[Tuple[int, Residue, str]] = []
    # (position in the chain, residue, standard one-letter or None, spec)
    recognized: List[
        Tuple[int, Residue, Optional[str], Optional[object]]
    ] = []
    polymeric: List[Residue] = []
    intra_clash_cutoff = clash_cutoff if check_clashes else None
    for position, residue in enumerate(residues):
        name = residue.get_resname().strip()
        if name in THREE_TO_ONE:
            one_letter = THREE_TO_ONE[name]
            _check_standard_residue(
                report,
                residue,
                position,
                len(residues),
                one_letter,
                bond_tolerance,
                angle_tolerance,
                non_finite_residues,
                intra_clash_cutoff,
            )
            backbone_records.append((position, residue, one_letter))
            recognized.append((position, residue, one_letter, None))
            polymeric.append(residue)
        elif name in _CAP_RESIDUES:
            _check_cap_residue(report, residue, position, len(residues))
            polymeric.append(residue)
        else:
            spec = _library_spec_for_pdb_name(name, effective_catalog)
            if spec is None:
                marker = getattr(
                    residue, "_peptideconstructor_residue_spec", None
                )
                if (
                    marker is not None
                    and getattr(marker, "pdb_name", None) == name
                ):
                    spec = marker
            if spec is not None:
                _check_library_residue(
                    report,
                    residue,
                    position,
                    len(residues),
                    spec,
                    bond_tolerance,
                    angle_tolerance,
                    non_finite_residues,
                    intra_clash_cutoff,
                )
                backbone_records.append((position, residue, spec.parent))
                recognized.append((position, residue, None, spec))
                polymeric.append(residue)
            else:
                _add_issue(
                    report,
                    "warning",
                    "unsupported_residue",
                    residue.id[1],
                    "Unsupported residue {} was skipped".format(name),
                )

    _check_backbone_geometry(
        report,
        backbone_records,
        bond_tolerance,
        angle_tolerance,
        omega_tolerance,
        non_finite_residues,
    )
    if isinstance(sequence, str):
        _check_sequence_and_chirality(
            report, recognized, sequence, non_finite_residues
        )
    elif expected_items is not None:
        _check_sequence_and_chirality_keys(
            report, recognized, expected_items, non_finite_residues
        )
    if check_clashes:
        _check_clashes(
            report, polymeric, clash_cutoff, non_finite_residues
        )

    if strict:
        report.raise_if_invalid()
    return report


def _structure_model_ids(structure: Structure) -> List[int]:
    """Return the model ids present in ``structure`` in structure order."""
    try:
        models = list(structure.get_models())
    except AttributeError:
        models = list(structure)
    return [model.id for model in models]


def _get_model(structure: Structure, model_id: int):
    """Return ``structure[model_id]`` with a clear error listing model ids."""
    try:
        return structure[model_id]
    except (KeyError, TypeError) as error:
        raise ValueError(
            "Model {} not found in the structure (available models: "
            "{})".format(model_id, _structure_model_ids(structure))
        ) from error


def validate_structure_models(
    structure: Structure,
    sequence: Optional[Union[str, Sequence[str]]] = None,
    *,
    model_ids: Optional[Sequence[int]] = None,
    chain_id: str = "A",
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    omega_tolerance: float = 30.0,
    check_clashes: bool = True,
    clash_cutoff: float = 1.8,
    catalog=None,
) -> Dict[int, ValidationReport]:
    """Validate one chain across several models of a multi-model structure.

    Each requested model is checked with :func:`validate_structure` using the
    same chain id, sequence and tolerances, and the per-model reports are
    returned in an insertion-ordered dictionary keyed by model id. This is a
    backend helper for callers (such as the CLI) that need to validate every
    model of an NMR ensemble or other multi-model structure; it does not
    change :func:`validate_structure` itself.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Multi-model structure to validate.
    sequence : str or list/tuple of str, optional
        Shared uncapped sequence for every model, with the same semantics as
        :func:`validate_structure`. ``None`` disables sequence/chirality
        checks.
    model_ids : sequence of int, optional
        Model ids to validate. ``None`` (default) validates every model
        present in the structure, in structure model order. Provided ids are
        validated in the given order; duplicates are validated once in their
        first position. An empty sequence returns an empty dictionary.
    chain_id : str, optional
        Chain id to validate in every model (default ``"A"``).
    bond_tolerance, angle_tolerance, omega_tolerance, check_clashes,
    clash_cutoff, catalog
        Forwarded unchanged to :func:`validate_structure`.

    Returns
    -------
    Dict[int, ValidationReport]
        Ordered mapping ``model_id -> ValidationReport``.

    Raises
    ------
    ValueError
        If ``sequence`` is invalid, ``model_ids`` is not a sequence of
        integer model ids, or a requested model id is not present in
        ``structure`` (the message lists the available model ids). Chain
        missing errors from :func:`validate_structure` propagate as
        ``ValueError``. Invalid tolerance/cutoff/boolean parameters are also
        rejected with ``ValueError`` naming the parameter.

    Examples
    --------
    >>> from PeptideConstructor.api import build_multi_chain
    >>> ensemble = build_multi_chain(
    ...     [{"chain_id": "A", "sequence": "ACDE"}], models=2
    ... )
    >>> reports = validate_structure_models(ensemble, sequence="ACDE")
    >>> sorted(reports)
    [0, 1]
    >>> all(report.ok for report in reports.values())
    True
    """
    if sequence is not None and not isinstance(
        sequence, (str, list, tuple)
    ):
        raise ValueError(
            "sequence must be a string or a list/tuple of residue keys, or "
            "None"
        )
    bond_tolerance = _validate_real_parameter(
        "bond_tolerance", bond_tolerance, allow_zero=True
    )
    angle_tolerance = _validate_real_parameter(
        "angle_tolerance", angle_tolerance, allow_zero=True
    )
    omega_tolerance = _validate_real_parameter(
        "omega_tolerance", omega_tolerance, allow_zero=True
    )
    clash_cutoff = _validate_real_parameter(
        "clash_cutoff", clash_cutoff, allow_zero=False
    )
    check_clashes = _validate_bool_parameter(
        "check_clashes", check_clashes
    )
    available_models = _structure_model_ids(structure)
    if model_ids is None:
        requested = list(available_models)
    else:
        if isinstance(model_ids, (str, bytes)):
            raise ValueError(
                "model_ids must be a sequence of integer model ids, or None"
            )
        try:
            raw_model_ids = list(model_ids)
        except TypeError as error:
            raise ValueError(
                "model_ids must be a sequence of integer model ids, or None"
            ) from error
        requested = []
        seen = set()
        for model_id in raw_model_ids:
            if not isinstance(model_id, int) or isinstance(model_id, bool):
                raise ValueError(
                    "Invalid model id {!r}: expected an integer model "
                    "id".format(model_id)
                )
            if model_id in seen:
                continue
            seen.add(model_id)
            requested.append(model_id)
    for model_id in requested:
        if model_id not in available_models:
            raise ValueError(
                "Model {} not found in the structure (available models: "
                "{})".format(model_id, available_models)
            )
    reports: Dict[int, ValidationReport] = {}
    for model_id in requested:
        reports[model_id] = validate_structure(
            structure,
            sequence=sequence,
            model_id=model_id,
            chain_id=chain_id,
            bond_tolerance=bond_tolerance,
            angle_tolerance=angle_tolerance,
            omega_tolerance=omega_tolerance,
            check_clashes=check_clashes,
            clash_cutoff=clash_cutoff,
            catalog=catalog,
        )
    return reports


def validate_structure_chains(
    structure: Structure,
    sequences: Optional[
        Mapping[str, Optional[Union[str, Sequence[str]]]]
    ] = None,
    *,
    model_id: int = 0,
    chain_ids: Optional[Sequence[str]] = None,
    bond_tolerance: float = 0.05,
    angle_tolerance: float = 5.0,
    omega_tolerance: float = 30.0,
    check_clashes: bool = True,
    clash_cutoff: float = 1.8,
    catalog=None,
) -> Dict[str, ValidationReport]:
    """Validate each chain of one model with an optional per-chain sequence.

    This is a convenience wrapper around :func:`validate_structure` for
    multi-chain models: each selected chain is validated independently with
    its own expected sequence and the resulting reports are returned in an
    insertion-ordered dictionary keyed by chain id. Inter-chain clashes are
    not checked here; use :func:`check_interchain_clashes` on the same
    structure/model when cross-chain overlap should be reported.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to validate.
    sequences : mapping of str to str/list/tuple/None, optional
        Per-chain expected sequences, with the same semantics as the
        ``sequence`` argument of :func:`validate_structure`. Chains absent
        from the mapping are validated without sequence/chirality checks.
        Mapping keys must name existing chains of the selected model.
    model_id : int, optional
        Model id to validate (default 0).
    chain_ids : sequence of str, optional
        Chain ids to validate. ``None`` (default) validates every chain in
        the model, in model order. Provided ids are validated in the given
        order; duplicate ids are ignored. Empty sequence ids / missing chains
        raise ``ValueError``.
    bond_tolerance, angle_tolerance, omega_tolerance, check_clashes,
    clash_cutoff, catalog
        Forwarded unchanged to :func:`validate_structure`.

    Returns
    -------
    Dict[str, ValidationReport]
        Ordered mapping ``chain_id -> ValidationReport``.

    Raises
    ------
    ValueError
        If the model or a requested chain is missing, ``chain_ids`` or
        ``sequences`` has an invalid type, ``sequences`` names a chain not
        present in the model, or a per-chain sequence is invalid (the
        corresponding :func:`validate_structure` error propagates), or if a
        tolerance/cutoff/boolean parameter is invalid.

    Examples
    --------
    >>> from PeptideConstructor.api import build_multi_chain
    >>> structure = build_multi_chain(
    ...     [
    ...         {"chain_id": "A", "sequence": "AG"},
    ...         {
    ...             "chain_id": "B",
    ...             "sequence": ["A", "S:phosphorylation", "K"],
    ...         },
    ...     ]
    ... )
    >>> reports = validate_structure_chains(
    ...     structure,
    ...     {"A": "AG", "B": ["A", "S:phosphorylation", "K"]},
    ... )
    >>> sorted(reports)
    ['A', 'B']
    >>> all(report.ok for report in reports.values())
    True
    """
    bond_tolerance = _validate_real_parameter(
        "bond_tolerance", bond_tolerance, allow_zero=True
    )
    angle_tolerance = _validate_real_parameter(
        "angle_tolerance", angle_tolerance, allow_zero=True
    )
    omega_tolerance = _validate_real_parameter(
        "omega_tolerance", omega_tolerance, allow_zero=True
    )
    clash_cutoff = _validate_real_parameter(
        "clash_cutoff", clash_cutoff, allow_zero=False
    )
    check_clashes = _validate_bool_parameter(
        "check_clashes", check_clashes
    )
    model = _get_model(structure, model_id)
    available_chains = [chain.id for chain in model.get_chains()]
    if chain_ids is None:
        selected = list(available_chains)
    else:
        if isinstance(chain_ids, (str, bytes)):
            raise ValueError(
                "chain_ids must be a sequence of chain id strings, or None"
            )
        try:
            raw_chain_ids = list(chain_ids)
        except TypeError as error:
            raise ValueError(
                "chain_ids must be a sequence of chain id strings, or None"
            ) from error
        selected = []
        seen = set()
        for chain_id in raw_chain_ids:
            if not isinstance(chain_id, str) or not chain_id:
                raise ValueError(
                    "Invalid chain id {!r}: expected a non-empty "
                    "string".format(chain_id)
                )
            if chain_id not in available_chains:
                raise ValueError(
                    "Chain {!r} not found in model {} (available chains: "
                    "{})".format(
                        chain_id, model_id, available_chains
                    )
                )
            if chain_id in seen:
                continue
            seen.add(chain_id)
            selected.append(chain_id)

    if sequences is None:
        sequence_map: Dict[str, Optional[Union[str, Sequence[str]]]] = {}
    else:
        if not isinstance(sequences, Mapping):
            raise ValueError(
                "sequences must be a mapping of chain ids to sequences, or "
                "None"
            )
        sequence_map = {}
        for chain_id, sequence in sequences.items():
            if not isinstance(chain_id, str) or not chain_id:
                raise ValueError(
                    "Invalid chain id {!r} in sequences: expected a "
                    "non-empty string".format(chain_id)
                )
            if chain_id not in available_chains:
                raise ValueError(
                    "Chain {!r} in sequences not found in model {} "
                    "(available chains: {})".format(
                        chain_id, model_id, available_chains
                    )
                )
            sequence_map[chain_id] = sequence

    reports: Dict[str, ValidationReport] = {}
    for chain_id in selected:
        reports[chain_id] = validate_structure(
            structure,
            sequence=sequence_map.get(chain_id),
            model_id=model_id,
            chain_id=chain_id,
            bond_tolerance=bond_tolerance,
            angle_tolerance=angle_tolerance,
            omega_tolerance=omega_tolerance,
            check_clashes=check_clashes,
            clash_cutoff=clash_cutoff,
            catalog=catalog,
        )
    return reports


def check_interchain_clashes(
    structure: Structure,
    *,
    model_id: int = 0,
    chain_ids: Optional[Sequence[str]] = None,
    clash_cutoff: float = 1.8,
    report: Optional[ValidationReport] = None,
) -> ValidationReport:
    """Check heavy-atom clashes between atoms of distinct chains.

    All heavy atoms of the selected chains in one model are compared pairwise
    across different chains. Hydrogen atoms (element ``H``) are excluded, as
    are atom pairs where either coordinate is non-finite (those are reported
    separately by :func:`validate_structure`). Unlike the intra-chain clash
    check in :func:`validate_structure`, no covalent cross-chain bonds are
    assumed, so every inter-chain atom pair is a candidate; a pair is reported
    as a warning with code ``"clash"`` when its distance is strictly below
    ``clash_cutoff``. Each warning message names both chain ids, atom names,
    residue sequence ids and the distance, and stores the measured distance
    and cutoff in ``value``/``expected``.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure containing the chains to check.
    model_id : int, optional
        Model containing the chains (default 0).
    chain_ids : sequence of str, optional
        Chain ids to compare. ``None`` (default) selects every chain in the
        model in model order. Duplicate ids are ignored; ids not present in
        the model raise ``ValueError``.
    clash_cutoff : float, optional
        Distance threshold in Angstrom; pairs strictly below it are reported
        (default 1.8).
    report : ValidationReport, optional
        Existing report to append warnings to. When omitted a new report is
        created. The returned report is the same object when supplied.

    Returns
    -------
    ValidationReport
        Report containing the inter-chain ``clash`` warnings.

    Raises
    ------
    ValueError
        If the model or a requested chain does not exist or ``chain_ids`` is
        not a sequence of non-empty chain id strings, or if ``clash_cutoff``
        is not a finite positive real number.
    TypeError
        If ``report`` is supplied but is not a :class:`ValidationReport`.

    Examples
    --------
    >>> from PeptideConstructor.api import build_multi_chain
    >>> complex_structure = build_multi_chain(
    ...     [
    ...         {"chain_id": "A", "sequence": "AG"},
    ...         {"chain_id": "B", "sequence": "AG"},
    ...     ],
    ...     layout="origin",
    ... )
    >>> report = check_interchain_clashes(
    ...     complex_structure, chain_ids=["A", "B"]
    ... )
    >>> clashes = [issue for issue in report.warnings
    ...            if issue.code == "clash"]
    >>> len(clashes) > 0
    True
    """
    if report is not None and not isinstance(report, ValidationReport):
        raise TypeError(
            "report must be a ValidationReport or None, got {}".format(
                type(report).__name__
            )
        )
    clash_cutoff = _validate_real_parameter(
        "clash_cutoff", clash_cutoff, allow_zero=False
    )
    effective_report = report if report is not None else ValidationReport()
    model = _get_model(structure, model_id)
    available_chains = [chain.id for chain in model.get_chains()]
    if chain_ids is None:
        selected = list(available_chains)
    else:
        if isinstance(chain_ids, (str, bytes)):
            raise ValueError(
                "chain_ids must be a sequence of chain id strings, or None"
            )
        try:
            raw_chain_ids = list(chain_ids)
        except TypeError as error:
            raise ValueError(
                "chain_ids must be a sequence of chain id strings, or None"
            ) from error
        selected = []
        seen = set()
        for chain_id in raw_chain_ids:
            if not isinstance(chain_id, str) or not chain_id:
                raise ValueError(
                    "Invalid chain id {!r}: expected a non-empty "
                    "string".format(chain_id)
                )
            if chain_id not in available_chains:
                raise ValueError(
                    "Chain {!r} not found in model {} (available chains: "
                    "{})".format(
                        chain_id, model_id, available_chains
                    )
                )
            if chain_id in seen:
                continue
            seen.add(chain_id)
            selected.append(chain_id)

    chain_atoms = []
    for chain_id in selected:
        atoms = []
        for residue in model[chain_id].get_residues():
            for atom in residue.get_atoms():
                if (
                    (getattr(atom, "element", "") or "").strip().upper()
                    == "H"
                ):
                    continue
                if not _atom_has_finite_coordinates(atom):
                    continue
                atoms.append((residue, atom))
        chain_atoms.append((chain_id, atoms))

    for first_index in range(len(chain_atoms)):
        chain_a_id, atoms_a = chain_atoms[first_index]
        for second_index in range(first_index + 1, len(chain_atoms)):
            chain_b_id, atoms_b = chain_atoms[second_index]
            for residue_a, atom_a in atoms_a:
                for residue_b, atom_b in atoms_b:
                    distance = _distance(atom_a, atom_b)
                    if distance < clash_cutoff:
                        _add_issue(
                            effective_report,
                            "warning",
                            "clash",
                            residue_a.id[1],
                            "Atom {} of chain {} residue {} clashes with "
                            "atom {} of chain {} residue {} at {:.3f} "
                            "A".format(
                                atom_a.get_name(),
                                chain_a_id,
                                residue_a.id[1],
                                atom_b.get_name(),
                                chain_b_id,
                                residue_b.id[1],
                                distance,
                            ),
                            value=distance,
                            expected=clash_cutoff,
                        )
    return effective_report
