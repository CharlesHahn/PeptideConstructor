"""Frozen descriptor dataclasses and geometry wrapper for modified residues.

A :class:`ResidueSpec` describes a non-standard residue in the data-driven
modified-residue library: its residue name, parent standard residue, expected
chirality and the complete heavy side-chain atom list in build order.
:class:`AtomSpec` and :class:`ResidueSpec` are frozen dataclasses whose
``atoms`` and ``rotamer_dihedrals`` fields are stored as tuples (attribute
rebinding is rejected, and ``AtomSpec.refs`` is normalized to a tuple).
``ResidueSpec.provenance`` is a mapping (a ``dict`` by default) that is not
deep-frozen and may be shared with cached library specs; treat it as
read-only and do not mutate it in place.
Modified residues may additionally declare explicit rotamer dihedrals as
4-atom tuples ``(A, B, C, D)`` that rotate the acyclic placement-tree bond
``B-C``; :class:`SpecGeo` uses those dihedrals generically when present and
otherwise falls back to its parent geometry's rotamer count.

Explicit rotamer dihedrals must rotate acyclic chemical bonds. Placement-tree
ancestry alone is not sufficient for cyclic residues: the product heavy-atom
graph is augmented with the implicit ring-closure bonds of the standard
aromatic/cyclic parent selected by an explicit ``parent`` key (Phe/Tyr
``CE2-CZ``, His ``CE1-NE2``, Trp ``NE1-CE2``/``CH2-CZ3``, Pro ``N-CD``) and
the benzyl phenyl closure (``C2-C7``; detected whenever the
``C2-C3-C4-C5-C6-C7`` placement chain is present with ``C3`` anchored on
``C2`` through ``C7`` anchored on ``C6``, regardless of whether ``C2`` hangs
from ``C1`` or another atom), and any bond that still connects its endpoints
through an alternate path is rejected as a ring bond. When ``parent`` is
``None`` no parent ring-closure bonds are inferred from side-chain atom
names, so acyclic custom/CCD side chains containing ``CB``/``CG``/``CD`` are
not falsely closed as proline rings. Duplicate canonical rotamer dihedral
tuples are rejected at normalization. Rotating a ring bond would open the
ring and distort its geometry. The parent ring-closure table mirrors
``validation._RING_CLOSURE_BONDS`` and is kept local to avoid import cycles.
:class:`SpecGeo` combines a spec with the parent's backbone geometry so the
generic builder and the rest of the package can treat it like a normal
:class:`PeptideConstructor.Geometry.Geo` object.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

from .constants import BACKBONE_ATOM_NAMES
from .Geometry import Geo, geometry

__all__ = [
    "AtomSpec",
    "ResidueSpec",
    "SpecGeo",
    "atom_spec_from_dict",
    "normalize_rotamer_dihedrals",
    "placement_parent_map",
    "residue_spec_from_dict",
]

_BACKBONE_ATOM_NAMES = BACKBONE_ATOM_NAMES

_BACKBONE_BOND_EDGES = (("N", "CA"), ("CA", "C"), ("C", "O"))

# Ring-closure bonds omitted from the parent side-chain build trees. These
# match ``validation._RING_CLOSURE_BONDS``; the bond lengths live in
# validation, while spec normalization only needs bond connectivity.
_PARENT_RING_CLOSURE_EDGES = {
    "F": (("CE2", "CZ"),),
    "Y": (("CE2", "CZ"),),
    "H": (("CE1", "NE2"),),
    "W": (("NE1", "CE2"), ("CH2", "CZ3")),
    "P": (("N", "CD"),),
}

# Benzyl products build the phenyl ring C2-C3-C4-C5-C6-C7 from the parent
# tree without an explicit closure record; the final C2-C7 bond is implicit.
_BENZYL_RING_ATOM_NAMES = ("C2", "C3", "C4", "C5", "C6", "C7")
_BENZYL_RING_CLOSURE = ("C2", "C7")


def placement_parent_map(
    atoms: Tuple[AtomSpec, ...], context: str
) -> Dict[str, Optional[str]]:
    """Return the AtomSpec placement tree over backbone and side-chain atoms.

    Backbone atoms are roots (``None`` parent); each side-chain atom's parent
    is its ``refs[2]`` anchor atom.
    """
    parent_of: Dict[str, Optional[str]] = {
        name: None for name in _BACKBONE_ATOM_NAMES
    }
    for index, atom in enumerate(atoms):
        name = getattr(atom, "name", None)
        if not isinstance(name, str) or not name:
            raise ValueError(
                "{}: atom index {} has an invalid atom name {!r}".format(
                    context, index, name
                )
            )
        if name in parent_of:
            raise ValueError(
                "{}: duplicate atom name {!r} in atom placement list".format(
                    context, name
                )
            )
        refs = getattr(atom, "refs", None)
        if not isinstance(refs, (list, tuple)) or len(refs) != 3:
            raise ValueError(
                "{}: atom {!r} must reference exactly three already placed "
                "atoms".format(context, name)
            )
        parent = refs[2]
        if not isinstance(parent, str) or parent not in parent_of:
            raise ValueError(
                "{}: atom {!r} has placement anchor refs[2]={!r} that is "
                "not an already placed backbone/side-chain atom".format(
                    context, name, parent
                )
            )
        parent_of[name] = parent
    return parent_of


# Backward-compatible private alias retained for existing imports.
_placement_parent_map = placement_parent_map


def _is_strict_ancestor(
    ancestor: str, node: str, parent_of: Mapping[str, Optional[str]]
) -> bool:
    """Return whether ``ancestor`` lies strictly above ``node`` in the tree."""
    seen = set()
    current = parent_of.get(node)
    while current is not None:
        if current == ancestor:
            return True
        if current in seen:
            raise ValueError(
                "cyclic AtomSpec placement tree involving atom {!r}".format(
                    current
                )
            )
        seen.add(current)
        current = parent_of.get(current)
    return False


def _inferred_parent_closure_edges(
    atoms: Tuple[AtomSpec, ...], parent: Optional[str]
) -> Tuple[Tuple[str, str], ...]:
    """Return parent ring-closure edges for an explicit ``parent`` key.

    No closure is inferred from ``atoms`` when ``parent`` is ``None``:
    atom-name subset heuristics falsely close acyclic custom/CCD side chains
    containing ``CB``/``CG``/``CD`` (for example norleucine, norvaline and
    ornithine) as proline rings. The benzyl ``C2-C7`` closure is recognized
    separately from the placement chain and is unaffected by this rule.
    ``atoms`` is accepted for backwards-compatible private call signatures.
    """
    if parent is None:
        return ()
    return _parent_ring_closure_table().get(str(parent).upper(), ())


def _parent_ring_closure_table() -> Dict[str, Tuple[Tuple[str, str], ...]]:
    """Return parent ring-closure edges, preferring validation's table."""
    table = dict(_PARENT_RING_CLOSURE_EDGES)
    try:
        from . import validation
    except Exception:
        return table
    validation_table = getattr(validation, "_RING_CLOSURE_BONDS", None)
    if isinstance(validation_table, Mapping):
        for parent_key, entries in validation_table.items():
            edges = []
            for entry in entries:
                if (
                    isinstance(entry, (list, tuple))
                    and len(entry) >= 2
                ):
                    edges.append((str(entry[0]), str(entry[1])))
            if edges:
                table[str(parent_key).upper()] = tuple(edges)
    return table


def _benzyl_ring_closure() -> Tuple[str, str]:
    """Return the implicit benzyl phenyl closure, preferring validation."""
    try:
        from . import validation
    except Exception:
        return _BENZYL_RING_CLOSURE
    entries = getattr(validation, "_BENZYL_RING_CLOSURE_BONDS", None)
    if isinstance(entries, (list, tuple)) and len(entries) == 1:
        entry = entries[0]
        if isinstance(entry, (list, tuple)) and len(entry) == 2:
            return (str(entry[0]), str(entry[1]))
    return _BENZYL_RING_CLOSURE


def _benzyl_closure_edge(
    parent_of: Mapping[str, Optional[str]],
) -> Optional[Tuple[str, str]]:
    """Return the implicit benzyl C2-C7 closure when the ring chain is present.

    The phenyl ring is built from the ``C2-C3-C4-C5-C6-C7`` placement chain:
    ``C3`` is anchored on ``C2``, ``C4`` on ``C3`` and so on through ``C7`` on
    ``C6``. ``C2`` may itself be anchored on ``C1`` (library benzylation) or on
    any other placed atom (shorthand custom/CCD-like products such as a ring
    attached directly to ``CB`` or ``SG``). The chain must be distinct and
    acyclic; unrelated or broken placement chains receive no closure.
    """
    first, second = _benzyl_ring_closure()
    ring_names = _BENZYL_RING_ATOM_NAMES
    if any(name not in parent_of for name in ring_names):
        return None
    if len(set(ring_names)) != len(ring_names):
        return None
    for previous, current in zip(ring_names, ring_names[1:]):
        if parent_of.get(current) != previous:
            return None
    for name in ring_names:
        current = parent_of.get(name)
        ancestors = set()
        while current is not None:
            if current in ancestors:
                return None
            ancestors.add(current)
            current = parent_of.get(current)
    return (first, second)


def chemical_ring_adjacency(
    atoms: Tuple[AtomSpec, ...],
    *,
    parent: Optional[str] = None,
    ring_closure_edges: Optional[Sequence[Tuple[str, str]]] = None,
    context: str = "residue",
) -> Dict[str, set]:
    """Build the undirected heavy-atom bond graph used for ring detection.

    Backbone bonds (``N-CA``, ``CA-C``, ``C-O``), side-chain placement edges
    (``atom.name - atom.refs[2]``), parent ring-closure bonds for the explicit
    ``parent`` key (none inferred when ``parent`` is ``None``) and the
    implicit benzyl ``C2-C7`` closure (when the ``C2-C3-C4-C5-C6-C7``
    placement chain is present, regardless of ``C2``'s anchor) are included.
    ``ring_closure_edges`` overrides the parent table when provided.
    """
    parent_of = placement_parent_map(atoms, context)
    adjacency = {name: set() for name in parent_of}

    def add_edge(first: str, second: str) -> None:
        if first not in adjacency or second not in adjacency:
            return
        if first == second:
            return
        adjacency[first].add(second)
        adjacency[second].add(first)

    for first, second in _BACKBONE_BOND_EDGES:
        add_edge(first, second)
    for name, placement_parent in parent_of.items():
        if placement_parent is not None:
            add_edge(name, placement_parent)
    if ring_closure_edges is None:
        closure_edges = _inferred_parent_closure_edges(atoms, parent)
    else:
        closure_edges = tuple(
            (str(first), str(second))
            for first, second in ring_closure_edges
        )
    for first, second in closure_edges:
        add_edge(first, second)
    benzyl = _benzyl_closure_edge(parent_of)
    if benzyl is not None:
        add_edge(*benzyl)
    return adjacency


def bond_is_in_ring(
    atom_b: str, atom_c: str, adjacency: Mapping[str, set]
) -> bool:
    """Return True when removing bond ``atom_b-atom_c`` leaves a path."""
    if atom_b not in adjacency or atom_c not in adjacency:
        return False
    if atom_c not in adjacency[atom_b]:
        return False
    # Depth-first search from atom_b to atom_c without using the direct bond.
    stack = [atom_b]
    seen = {atom_b}
    while stack:
        node = stack.pop()
        for neighbor in adjacency.get(node, ()):
            if (node == atom_b and neighbor == atom_c) or (
                node == atom_c and neighbor == atom_b
            ):
                continue
            if neighbor == atom_c:
                return True
            if neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    return False


def normalize_rotamer_dihedrals(
    dihedrals: Any,
    atoms: Tuple[AtomSpec, ...],
    *,
    context: str = "residue",
    parent: Optional[str] = None,
    ring_closure_edges: Optional[Sequence[Tuple[str, str]]] = None,
) -> Tuple[Tuple[str, str, str, str], ...]:
    """Validate and canonicalize explicit rotamer dihedrals for a spec.

    Each entry is a 4-atom dihedral ``(A, B, C, D)`` rotating the bond
    ``B-C``. All four atom names must be distinct existing backbone
    (``N``, ``CA``, ``C``, ``O``) or side-chain atoms of ``atoms``. The
    ``B-C`` bond must be an acyclic placement-tree edge: one endpoint must
    be a strict ancestor of the other in the AtomSpec placement tree
    (``atom.refs[2]`` defines each side-chain atom's parent). The tuple is
    canonicalized so that ``B`` is the ancestor (toward the backbone) and
    ``C`` is the downstream child; a reversed input tuple
    ``(A, B, C, D)`` with ``C`` above ``B`` is converted to
    ``(D, C, B, A)`` (dihedral angle is invariant under reversal). For the
    subtree-rotation recomputation, reference atom ``A`` must lie on the
    ``B`` side (it must not be a descendant of ``C``) and ``D`` must be a
    strict descendant of ``C`` so that rotating the ``C`` subtree changes
    the torsion.

    In addition, the rotated chemical bond ``B-C`` must not belong to a ring
    in the product heavy-atom graph. The graph adds backbone bonds, placement
    edges, the parent ring-closure bonds for the explicit ``parent`` key (no
    parent closures are inferred when ``parent`` is ``None``) and the benzyl
    ``C2-C7`` closure when the ``C2-C3-C4-C5-C6-C7`` placement chain exists
    (regardless of the anchor of ``C2``); a bond whose endpoints remain
    connected after removing it is rejected because rotating it would open
    the ring. ``ring_closure_edges`` overrides the parent table when
    supplied.

    Returns a tuple of canonical 4-tuples of atom names. Raises
    :class:`ValueError` with ``context`` and dihedral index details for
    malformed entries, unknown or duplicate atoms, ring bonds, non-ancestor
    bonds, unsupported reference positions and duplicate canonical dihedral
    tuples.
    """
    if dihedrals is None:
        return ()
    if isinstance(dihedrals, (str, bytes)) or not isinstance(
        dihedrals, (list, tuple)
    ):
        raise ValueError(
            "{}: rotamer_dihedrals must be a list or tuple of 4-atom "
            "dihedrals, got {}".format(
                context, type(dihedrals).__name__
            )
        )
    parent_of = placement_parent_map(atoms, context)
    known_atoms = set(parent_of)
    if not dihedrals:
        return ()
    adjacency = chemical_ring_adjacency(
        atoms,
        parent=parent,
        ring_closure_edges=ring_closure_edges,
        context=context,
    )
    normalized = []
    seen_canonical: Dict[Tuple[str, str, str, str], int] = {}
    for index, entry in enumerate(dihedrals):
        label = "{}: rotamer_dihedrals[{}]".format(context, index)
        if isinstance(entry, (str, bytes)) or not isinstance(
            entry, (list, tuple)
        ):
            raise ValueError(
                "{} must be a list or tuple of four atom names, got "
                "{!r}".format(label, entry)
            )
        if len(entry) != 4:
            raise ValueError(
                "{} must contain exactly four atom names, got {}".format(
                    label, len(entry)
                )
            )
        names = []
        for position, name in enumerate(entry):
            if not isinstance(name, str) or not name:
                raise ValueError(
                    "{} atom {} name must be a non-empty string, got "
                    "{!r}".format(label, position, name)
                )
            if name not in known_atoms:
                raise ValueError(
                    "{} references unknown atom {!r}; available atoms are "
                    "backbone N/CA/C/O and side-chain atoms {}".format(
                        label,
                        name,
                        ", ".join(
                            atom.name for atom in atoms
                        )
                        or "(none)",
                    )
                )
            names.append(name)
        if len(set(names)) != 4:
            raise ValueError(
                "{} atom names must be four distinct atoms, got {!r}".format(
                    label, tuple(names)
                )
            )
        atom_a, atom_b, atom_c, atom_d = names
        if bond_is_in_ring(atom_b, atom_c, adjacency):
            raise ValueError(
                "{}: bond {}-{} is part of a chemical ring (removing it "
                "leaves an alternate path through the product heavy-atom "
                "graph, including implicit ring-closure bonds); ring bonds "
                "cannot be used as rotamer dihedrals because rotating the "
                "subtree would open and distort the ring".format(
                    label, atom_b, atom_c
                )
            )
        if _is_strict_ancestor(atom_b, atom_c, parent_of):
            canonical = (atom_a, atom_b, atom_c, atom_d)
        elif _is_strict_ancestor(atom_c, atom_b, parent_of):
            canonical = (atom_d, atom_c, atom_b, atom_a)
        else:
            raise ValueError(
                "{}: bond {}-{} is not an acyclic placement-tree bond "
                "(neither {!r} nor {!r} is an ancestor of the other in "
                "the AtomSpec placement tree); cyclic, sibling and "
                "backbone-backbone bonds cannot be used as rotamer "
                "dihedrals".format(
                    label, atom_b, atom_c, atom_b, atom_c
                )
            )
        canon_a, canon_b, canon_c, canon_d = canonical
        if _is_strict_ancestor(canon_c, canon_a, parent_of):
            raise ValueError(
                "{}: reference atom A={!r} must lie on the B side of "
                "bond {}-{}, not in the downstream subtree of C={!r} "
                "(otherwise rotating the C subtree would move A and D "
                "together and leave the dihedral unchanged)".format(
                    label, canon_a, canon_b, canon_c, canon_c
                )
            )
        if not _is_strict_ancestor(canon_c, canon_d, parent_of):
            raise ValueError(
                "{}: atom D={!r} must lie downstream of C={!r} in the "
                "AtomSpec placement tree (bond {}-{} oriented B={!r} "
                "toward backbone, C={!r} downstream)".format(
                    label, canon_d, canon_c, canon_b, canon_c, canon_b,
                    canon_c,
                )
            )
        if canonical in seen_canonical:
            raise ValueError(
                "{}: duplicate rotamer dihedral {!r} (canonically equal to "
                "rotamer_dihedrals[{}]); list each rotation dihedral at most "
                "once".format(
                    label, canonical, seen_canonical[canonical]
                )
            )
        seen_canonical[canonical] = index
        normalized.append(canonical)
    return tuple(normalized)


@dataclass(frozen=True)
class AtomSpec:
    """Placement parameters for one heavy side-chain atom.

    Frozen dataclass; ``refs`` is normalized to a tuple in ``__post_init__``.
    The atom is placed by
    ``calculateCoordinates(ref[0], ref[1], ref[2], length, angle, dihedral)``
    where every reference atom must already have been placed (backbone
    ``N``, ``CA``, ``C``, ``O`` or an earlier side-chain atom).
    """

    name: str
    element: str
    refs: Tuple[str, str, str]
    length: float
    angle: float
    dihedral: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "refs", tuple(self.refs))


@dataclass(frozen=True)
class ResidueSpec:
    """Descriptor of a library modified residue.

    ``atoms`` is the complete heavy side-chain atom list in build order; the
    backbone ``N``, ``CA``, ``C`` and ``O`` atoms come from the parent
    standard residue's geometry and are not listed in ``atoms``. Alias entries
    have ``equivalent_to`` set to a standard single-letter key and an empty
    ``atoms`` tuple; they are built as that standard residue.

    This is a frozen dataclass with tuple ``atoms`` and
    ``rotamer_dihedrals``. ``provenance`` is a mutable mapping (``dict`` by
    default) that is not deep-copied or deep-frozen and may be shared with
    cached library specs; callers must treat it as read-only.
    """

    key: str
    pdb_name: str
    parent: str
    chirality: str
    method: Optional[str] = None
    site: Optional[str] = None
    atoms: Tuple[AtomSpec, ...] = ()
    provenance: Mapping[str, Any] = field(default_factory=dict)
    equivalent_to: Optional[str] = None
    rotamer_dihedrals: Tuple[Tuple[str, str, str, str], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "atoms", tuple(self.atoms))
        if self.provenance is None:
            object.__setattr__(self, "provenance", {})
        raw_dihedrals = self.rotamer_dihedrals
        if raw_dihedrals is None:
            object.__setattr__(self, "rotamer_dihedrals", ())
        else:
            try:
                normalized = tuple(
                    entry
                    if isinstance(entry, tuple)
                    else tuple(entry)
                    for entry in raw_dihedrals
                )
            except (TypeError, ValueError):
                normalized = raw_dihedrals
            object.__setattr__(self, "rotamer_dihedrals", normalized)


class SpecGeo(Geo):
    """Backbone geometry of a standard residue plus a modified side-chain spec.

    All backbone attributes (bond lengths, angles, default dihedrals and
    ``residue_name``) are copied from ``parent_geo``. The copied attributes
    live in the instance ``__dict__``, so changing ``phi``/``psi_im1``/
    ``omega`` on a ``SpecGeo`` behaves exactly like on a standard geometry
    object. ``residue_name`` is set to the spec key; it is never ``ACE`` or
    ``NME``, so the cap checks in the builder are unaffected. Side-chain
    rotamer methods of the parent are intentionally not inherited.
    """

    def __init__(self, spec: ResidueSpec, parent_geo: Optional[Geo] = None):
        if not isinstance(spec, ResidueSpec):
            raise TypeError(
                "spec must be a ResidueSpec, got {}".format(
                    type(spec).__name__
                )
            )
        if parent_geo is None:
            parent_geo = geometry(spec.parent)
        if not isinstance(parent_geo, Geo):
            raise TypeError(
                "parent_geo must be a Geometry.Geo, got {}".format(
                    type(parent_geo).__name__
                )
            )
        self.__dict__.update(parent_geo.__dict__)
        self.spec = spec
        self.parent_geo = parent_geo
        self.residue_name = spec.key

    def rotamer_count(self) -> int:
        """Return the explicit rotamer dihedral count or parent fallback.

        A spec with non-empty ``rotamer_dihedrals`` uses
        ``len(rotamer_dihedrals)``; an empty tuple keeps the existing
        parent-geometry mapping fallback for built-in/custom library
        products.
        """
        spec = self.spec
        dihedrals = getattr(spec, "rotamer_dihedrals", ())
        if dihedrals is not None:
            if not isinstance(dihedrals, (list, tuple)):
                raise ValueError(
                    "residue {!r}: invalid rotamer_dihedrals type {}".format(
                        getattr(spec, "key", "<unknown>"),
                        type(dihedrals).__name__,
                    )
                )
            if dihedrals:
                return len(dihedrals)
        parent_geo = getattr(self, "parent_geo", None)
        if isinstance(parent_geo, Geo):
            return parent_geo.rotamer_count()
        return 0


def atom_spec_from_dict(data: Mapping[str, Any]) -> AtomSpec:
    """Build an :class:`AtomSpec` from a catalog dictionary entry."""
    try:
        name = data["name"]
        element = data["element"]
        refs = tuple(data["refs"])
        length = float(data["length"])
        angle = float(data["angle"])
        dihedral = float(data["dihedral"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            "Invalid atom specification entry: {!r}".format(data)
        ) from error
    if not isinstance(name, str) or not name:
        raise ValueError("Atom specification name must be a non-empty string")
    if not isinstance(element, str) or not element:
        raise ValueError(
            "Atom specification element must be a non-empty string"
        )
    if len(refs) != 3 or not all(isinstance(ref, str) for ref in refs):
        raise ValueError(
            "Atom {!r} must reference exactly three atom names".format(name)
        )
    return AtomSpec(
        name=name,
        element=element,
        refs=(refs[0], refs[1], refs[2]),
        length=length,
        angle=angle,
        dihedral=dihedral,
    )


def residue_spec_from_dict(
    data: Mapping[str, Any], *, key: Optional[str] = None
) -> ResidueSpec:
    """Build a :class:`ResidueSpec` from a catalog product dictionary entry.

    ``key`` overrides the entry's own ``"key"`` field when given (the catalog
    mapping key is authoritative). Required fields are ``pdb_name``,
    ``parent`` and ``chirality``; all others default to empty values.
    """
    if not isinstance(data, Mapping):
        raise ValueError(
            "Invalid residue specification entry: {!r}".format(data)
        )
    spec_key = key if key is not None else data.get("key")
    if not isinstance(spec_key, str) or not spec_key:
        raise ValueError("Residue specification requires a non-empty key")
    pdb_name = data.get("pdb_name")
    parent = data.get("parent")
    chirality = data.get("chirality")
    for field_name, value in (
        ("pdb_name", pdb_name),
        ("parent", parent),
        ("chirality", chirality),
    ):
        if not isinstance(value, str) or not value:
            raise ValueError(
                "Residue specification {!r} requires a non-empty {!r} "
                "string".format(spec_key, field_name)
            )
    if chirality not in ("L", "D"):
        raise ValueError(
            "Residue specification {!r} has invalid chirality {!r}".format(
                spec_key, chirality
            )
        )
    equivalent_to = data.get("equivalent_to")
    if equivalent_to is not None and (
        not isinstance(equivalent_to, str) or not equivalent_to
    ):
        raise ValueError(
            "Residue specification {!r} has invalid equivalent_to "
            "{!r}".format(spec_key, equivalent_to)
        )
    raw_atoms = data.get("atoms") or ()
    if not isinstance(raw_atoms, (list, tuple)):
        raise ValueError(
            "Residue specification {!r} atoms must be a list or tuple".format(
                spec_key
            )
        )
    atoms = tuple(atom_spec_from_dict(atom) for atom in raw_atoms)
    raw_rotamer_dihedrals = data.get("rotamer_dihedrals")
    if raw_rotamer_dihedrals is None:
        rotamer_dihedrals: Tuple[Tuple[str, str, str, str], ...] = ()
    else:
        rotamer_dihedrals = normalize_rotamer_dihedrals(
            raw_rotamer_dihedrals,
            atoms,
            context="Residue specification {!r}".format(spec_key),
            parent=parent,
        )
    provenance = data.get("provenance")
    if provenance is None:
        provenance = {}
    return ResidueSpec(
        key=spec_key,
        pdb_name=pdb_name,
        parent=parent,
        chirality=chirality,
        method=data.get("method"),
        site=data.get("site"),
        atoms=atoms,
        provenance=dict(provenance) if isinstance(provenance, dict) else provenance,
        equivalent_to=equivalent_to,
        rotamer_dihedrals=rotamer_dihedrals,
    )
