"""Immutable descriptors and geometry wrapper for modified residues.

A :class:`ResidueSpec` describes a non-standard residue in the data-driven
modified-residue library: its residue name, parent standard residue, expected
chirality and the complete heavy side-chain atom list in build order.
:class:`SpecGeo` combines a spec with the parent's backbone geometry so the
generic builder and the rest of the package can treat it like a normal
:class:`PeptideConstructor.Geometry.Geo` object.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, Mapping, Optional, Tuple

from .Geometry import Geo, geometry

__all__ = [
    "AtomSpec",
    "ResidueSpec",
    "SpecGeo",
    "atom_spec_from_dict",
    "residue_spec_from_dict",
]


@dataclass(frozen=True)
class AtomSpec:
    """Placement parameters for one heavy side-chain atom.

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

    def __post_init__(self) -> None:
        object.__setattr__(self, "atoms", tuple(self.atoms))
        if self.provenance is None:
            object.__setattr__(self, "provenance", {})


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
    )
