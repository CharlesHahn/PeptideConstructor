"""Rotamer introspection, validation and modified-residue mapping helpers.

Standard geometries expose the number of rotamer angles they accept and apply
them through their ``inputRotamers`` method. Modified residues built from a
:class:`~PeptideConstructor.residue_spec.SpecGeo` support rotamers in two
ways:

Standard-geometry ``inputRotamers`` failures (for example the shared-axis
consistency guard for Val/Thr/Ile/Leu/Arg or non-finite value validation) are
re-raised by :func:`apply_rotamers` with the residue token and index context
(``residue 'V' at index 1: ...``) while retaining the original Geometry
message and ``ValueError`` type. Parent-mapped SpecGeo failures already carry
the same location context.

1. If the spec declares explicit ``rotamer_dihedrals`` (4-atom tuples
   ``(A, B, C, D)`` rotating acyclic chemical bonds ``B-C``), the current
   side-chain coordinates are rebuilt from the parent backbone and
   ``AtomSpec`` placements, each target absolute dihedral is applied
   sequentially by a proper Rodrigues rotation of the downstream ``C``
   subtree, and every ``AtomSpec`` geometry value is recomputed from the
   rotated coordinates. Ring bonds (placement-tree cycles, parent aromatic/
   proline ring-closure bonds and the benzyl phenyl closure) are rejected at
   normalization/load/apply time because rotating them would open the ring.
   This is used by CCD-derived components and by custom specs that opt in
   explicitly.
2. Otherwise (built-in library products and existing custom specs) rotamer
   parameters are derived from the parent standard residue. The parent
   geometry's ``inputRotamers`` target is compared with a fresh default parent
   geometry, and the changed parent ``A_B_C_D_diangle`` attributes are
   grouped by rotation bond ``(B, C)``. Attributes sharing one bond must have
   equal rotation deltas modulo 360 degrees (tolerance ``1e-3`` degrees), as
   required for a rigid rotation; the parent's own consistency guard is also
   honored. Each independent bond is then rotated backbone-outward on the
   product's full default coordinate set by a proper Rodrigues rotation of
   the strict descendants of ``C`` around ``B->C``, so every downstream atom
   and every newly added substituent on the rotated side moves rigidly with
   its parent. Every ``AtomSpec`` length, angle and dihedral is recomputed
   from the rotated coordinates, reconstructed from the spec and verified.
   Atom ``D`` need not exist in the product (for example ``R:citrullination``
   replaces the parent ``NH1`` with ``O1``); only the rotation bond atoms
   ``A``, ``B`` and downstream ``C`` are required, with ``C`` placed as a
   child of ``B`` in the product placement tree. Applying the parent default
   angles restores the default product geometry exactly.
"""

import math
import numbers
from dataclasses import replace
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import residue_library
from .Geometry import Geo, geometry, rotamer_count
from .residue_spec import (
    ResidueSpec,
    SpecGeo,
    bond_is_in_ring,
    chemical_ring_adjacency,
    normalize_rotamer_dihedrals,
    placement_parent_map,
)

__all__ = [
    "apply_rotamers",
    "expected_rotamer_count",
    "is_finite_real_number",
    "normalize_rotamer_mapping",
    "rotamer_count",
    "validate_rotamer_mapping",
]

_MISSING = object()
_DIHEDRAL_SUFFIX = "_diangle"
_GEOMETRY_DECIMALS = 6
_LENGTH_RANGE = (0.5, 3.5)
_ANGLE_RANGE = (30.0, 180.0)
_DIHEDRAL_RANGE = (-360.0, 360.0)
_RECONSTRUCTION_TOLERANCE = 1e-3
_GEOMETRY_PRESERVATION_TOLERANCE = 1e-4
_DIHEDRAL_TARGET_TOLERANCE = 1e-3
_SAME_AXIS_TOLERANCE = 1e-3
_CONSISTENT_PROBE_DELTA = 37.5


def is_finite_real_number(value: object) -> bool:
    """Return True for finite built-in real numbers (not booleans)."""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    try:
        return math.isfinite(float(value))
    except (OverflowError, TypeError, ValueError):
        return False


def _effective_catalog(catalog):
    return residue_library if catalog is None else catalog


def expected_rotamer_count(geo_or_key, catalog=None) -> int:
    """Return the number of rotamer angles expected for a geo or residue key.

    ``geo_or_key`` may be a :class:`Geometry.Geo` (including a ``SpecGeo``),
    a standard one-letter key, an alias, a library product key or a custom
    ``"custom:<ID>"``/catalog-backed CCD key when ``catalog`` is supplied.
    Residues without rotamer support return 0.
    """
    if isinstance(geo_or_key, Geo):
        return geo_or_key.rotamer_count()
    if not isinstance(geo_or_key, str):
        raise ValueError(
            "Rotamer residue key must be a Geometry.Geo or string key, got "
            "{}".format(type(geo_or_key).__name__)
        )
    key = geo_or_key
    effective_catalog = _effective_catalog(catalog)
    kind, value = effective_catalog.resolve_key(key)
    if kind == "standard":
        return geometry(value).rotamer_count()
    spec = value
    dihedrals = getattr(spec, "rotamer_dihedrals", ())
    if dihedrals is not None:
        if not isinstance(dihedrals, (list, tuple)):
            raise ValueError(
                "Residue {!r} has invalid rotamer_dihedrals type {}".format(
                    key, type(dihedrals).__name__
                )
            )
        if dihedrals:
            return len(dihedrals)
    parent = spec.parent
    try:
        parent_geo = geometry(parent)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Residue {!r} has an unsupported parent geometry {!r}: {}".format(
                key, parent, error
            )
        ) from error
    return parent_geo.rotamer_count()


def _finite_float(value, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise ValueError("{} must be a finite number, got {!r}".format(label, value))
    try:
        number = float(value)
    except (OverflowError, TypeError, ValueError) as error:
        raise ValueError(
            "{} must be a finite number, got {!r}".format(label, value)
        ) from error
    if not math.isfinite(number):
        raise ValueError("{} must be a finite number, got {!r}".format(label, value))
    return number


class _VectorReference:
    """Minimal ``get_vector`` wrapper matching ``calculateCoordinates`` input."""

    __slots__ = ("_vector",)

    def __init__(self, coord):
        from Bio.PDB.vectors import Vector

        array = np.asarray(coord, dtype=float)
        if array.shape != (3,) or not np.isfinite(array).all():
            raise ValueError(
                "non-finite or malformed coordinate reference {!r}".format(
                    coord
                )
            )
        self._vector = Vector(
            float(array[0]), float(array[1]), float(array[2])
        )

    def get_vector(self):
        return self._vector


def _place_atom(
    ref_a,
    ref_b,
    ref_c,
    length: float,
    angle: float,
    dihedral: float,
) -> np.ndarray:
    """Place an atom using the builder's internal-coordinate convention."""
    from .PeptideBuilder import calculateCoordinates

    coord = calculateCoordinates(
        _VectorReference(ref_a),
        _VectorReference(ref_b),
        _VectorReference(ref_c),
        float(length),
        float(angle),
        float(dihedral),
    )
    array = np.asarray(coord, dtype=float)
    if array.shape != (3,) or not np.isfinite(array).all():
        raise ValueError(
            "internal-coordinate placement produced a non-finite coordinate"
        )
    return array


def _angle_degrees(point_a, point_b, point_c) -> float:
    a = np.asarray(point_a, dtype=float)
    b = np.asarray(point_b, dtype=float)
    c = np.asarray(point_c, dtype=float)
    u = a - b
    v = c - b
    norm_u = float(np.linalg.norm(u))
    norm_v = float(np.linalg.norm(v))
    if norm_u <= 0.0 or norm_v <= 0.0:
        raise ValueError("degenerate angle: coincident atoms")
    cosine = float(np.dot(u, v) / (norm_u * norm_v))
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _dihedral_degrees(
    point_a, point_b, point_c, point_d
) -> float:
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


def _signed_volume(point_a, point_b, point_c, point_d) -> float:
    a = np.asarray(point_a, dtype=float)
    b = np.asarray(point_b, dtype=float) - a
    c = np.asarray(point_c, dtype=float) - a
    d = np.asarray(point_d, dtype=float) - a
    return float(np.dot(np.cross(b, c), d))


def _local_backbone_coordinates(geo: Geo) -> Dict[str, np.ndarray]:
    """Return the local N/CA/C/O frame matching ``initialize_res(geo)``."""
    try:
        ca_n_length = _finite_float(geo.CA_N_length, "CA_N_length")
        ca_c_length = _finite_float(geo.CA_C_length, "CA_C_length")
        n_ca_c_angle = _finite_float(geo.N_CA_C_angle, "N_CA_C_angle")
        c_o_length = _finite_float(geo.C_O_length, "C_O_length")
        ca_c_o_angle = _finite_float(geo.CA_C_O_angle, "CA_C_O_angle")
        n_ca_c_o_dihedral = _finite_float(
            geo.N_CA_C_O_diangle, "N_CA_C_O_diangle"
        )
    except AttributeError as error:
        raise ValueError(
            "geometry {} lacks required backbone parameters: {}".format(
                type(geo).__name__, error
            )
        ) from error
    ca = np.zeros(3, dtype=float)
    c = np.array([ca_c_length, 0.0, 0.0], dtype=float)
    angle_rad = math.radians(n_ca_c_angle)
    n = np.array(
        [
            ca_n_length * math.cos(angle_rad),
            ca_n_length * math.sin(angle_rad),
            0.0,
        ],
        dtype=float,
    )
    o = _place_atom(
        n, ca, c, c_o_length, ca_c_o_angle, n_ca_c_o_dihedral
    )
    return {"N": n, "CA": ca, "C": c, "O": o}


def _build_spec_coordinates(
    geo: Geo, spec: ResidueSpec, location: str
) -> Dict[str, np.ndarray]:
    coords = _local_backbone_coordinates(geo)
    for index, atom in enumerate(spec.atoms):
        name = atom.name
        if name in coords:
            raise ValueError(
                "{}: duplicate atom name {!r} in atom placement list".format(
                    location, name
                )
            )
        refs = tuple(atom.refs)
        if len(refs) != 3:
            raise ValueError(
                "{}: atom {!r} must reference exactly three atoms".format(
                    location, name
                )
            )
        missing = [ref for ref in refs if ref not in coords]
        if missing:
            raise ValueError(
                "{}: atom {!r} references unplaced atom(s) {}".format(
                    location, name, ", ".join(repr(ref) for ref in missing)
                )
            )
        length = _finite_float(
            atom.length, "{} atom {!r} length".format(location, name)
        )
        angle = _finite_float(
            atom.angle, "{} atom {!r} angle".format(location, name)
        )
        dihedral = _finite_float(
            atom.dihedral, "{} atom {!r} dihedral".format(location, name)
        )
        coords[name] = _place_atom(
            coords[refs[0]],
            coords[refs[1]],
            coords[refs[2]],
            length,
            angle,
            dihedral,
        )
    return coords


def _strict_descendants(
    root: str, parent_of: Dict[str, Optional[str]]
) -> List[str]:
    descendants = []
    for name in parent_of:
        if name == root:
            continue
        current = parent_of.get(name)
        seen = set()
        while current is not None:
            if current == root:
                descendants.append(name)
                break
            if current in seen:
                raise ValueError(
                    "cyclic AtomSpec placement tree involving atom "
                    "{!r}".format(current)
                )
            seen.add(current)
            current = parent_of.get(current)
    return descendants


def _rotate_subtree(
    coords: Dict[str, np.ndarray],
    root: str,
    origin: np.ndarray,
    direction: np.ndarray,
    angle_radians: float,
    parent_of: Dict[str, Optional[str]],
) -> None:
    descendants = _strict_descendants(root, parent_of)
    axis_norm = float(np.linalg.norm(direction))
    if axis_norm <= 0.0:
        raise ValueError(
            "degenerate rotamer bond axis at atom {!r}".format(root)
        )
    axis = direction / axis_norm
    cosine = math.cos(angle_radians)
    sine = math.sin(angle_radians)
    for name in descendants:
        vector = coords[name] - origin
        parallel = float(np.dot(axis, vector))
        rotated = (
            origin
            + vector * cosine
            + np.cross(axis, vector) * sine
            + axis * parallel * (1.0 - cosine)
        )
        if not np.isfinite(rotated).all():
            raise ValueError(
                "rotating atom {!r} produced non-finite coordinates".format(
                    name
                )
            )
        coords[name] = rotated


def _round_geometry_value(
    value: float,
    label: str,
    bounds: Tuple[float, float],
) -> float:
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


def _degrees_difference(first: float, second: float) -> float:
    return (first - second + 180.0) % 360.0 - 180.0


def _snapshot_coordinates(
    coords: Dict[str, np.ndarray]
) -> Dict[str, np.ndarray]:
    return {
        name: np.array(value, dtype=float, copy=True)
        for name, value in coords.items()
    }


def _placement_depth(
    name: str, parent_of: Dict[str, Optional[str]]
) -> int:
    depth = 0
    seen = set()
    current = name
    while parent_of.get(current) is not None:
        current = parent_of[current]
        depth += 1
        if current in seen:
            raise ValueError(
                "cyclic AtomSpec placement tree involving atom {!r}".format(
                    current
                )
            )
        seen.add(current)
    return depth


def _recompute_spec_atoms(
    spec: ResidueSpec,
    coords: Dict[str, np.ndarray],
    location: str,
) -> Tuple[Tuple, ...]:
    """Recompute every ``AtomSpec`` parameter from the given coordinates."""
    new_atoms = []
    for atom in spec.atoms:
        refs = tuple(atom.refs)
        try:
            length = float(
                np.linalg.norm(coords[atom.name] - coords[refs[2]])
            )
            angle = _angle_degrees(
                coords[refs[1]], coords[refs[2]], coords[atom.name]
            )
            dihedral = _dihedral_degrees(
                coords[refs[0]],
                coords[refs[1]],
                coords[refs[2]],
                coords[atom.name],
            )
        except (KeyError, ValueError) as error:
            raise ValueError(
                "{}: cannot rebuild geometry for atom {!r} from rotated "
                "coordinates: {}".format(location, atom.name, error)
            ) from error
        atom_label = "{} atom {!r}".format(location, atom.name)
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
    return tuple(new_atoms)


def _verify_ca_chirality(
    original_coords: Dict[str, np.ndarray],
    rotated_coords: Dict[str, np.ndarray],
    reconstructed: Dict[str, np.ndarray],
    chiral_name: str,
    location: str,
) -> None:
    """Check CA stereochemistry against pre-rotation and final coordinates.

    The signed volume is measured with the actual first side-chain atom on the
    original coordinates built before any rotation and on the final rotated
    (and reconstructed) coordinates. This compares genuinely different states
    instead of two copies of the reconstructed geometry.
    """
    required = ("N", "CA", "C", chiral_name)
    if not all(name in original_coords for name in required):
        return
    if not all(name in rotated_coords for name in required):
        return
    before_volume = _signed_volume(
        original_coords["N"],
        original_coords["CA"],
        original_coords["C"],
        original_coords[chiral_name],
    )
    if abs(before_volume) <= 1e-3:
        return
    after_volume = _signed_volume(
        rotated_coords["N"],
        rotated_coords["CA"],
        rotated_coords["C"],
        rotated_coords[chiral_name],
    )
    if before_volume * after_volume <= 0.0:
        raise ValueError(
            "{}: chirality at CA changed during rotamer application "
            "(signed volume {:.6f} -> {:.6f} using atom {!r})".format(
                location,
                before_volume,
                after_volume,
                chiral_name,
            )
        )
    if all(name in reconstructed for name in required):
        reconstructed_volume = _signed_volume(
            reconstructed["N"],
            reconstructed["CA"],
            reconstructed["C"],
            reconstructed[chiral_name],
        )
        if before_volume * reconstructed_volume <= 0.0:
            raise ValueError(
                "{}: reconstructed chirality at CA changed during rotamer "
                "application (signed volume {:.6f} -> {:.6f} using atom "
                "{!r})".format(
                    location,
                    before_volume,
                    reconstructed_volume,
                    chiral_name,
                )
            )


def _verify_spec_geometry_preserved(
    geo: Geo,
    original_spec: ResidueSpec,
    new_spec: ResidueSpec,
    rotated_coords: Dict[str, np.ndarray],
    location: str,
) -> Dict[str, np.ndarray]:
    """Rebuild from the new spec and verify lengths, angles and coordinates."""
    reconstructed = _build_spec_coordinates(geo, new_spec, location)
    for atom, original_atom in zip(new_spec.atoms, original_spec.atoms):
        if abs(atom.length - original_atom.length) > (
            _GEOMETRY_PRESERVATION_TOLERANCE
        ):
            raise ValueError(
                "{}: bond length for atom {!r} changed from {!r} to "
                "{!r} during rotamer application".format(
                    location,
                    atom.name,
                    original_atom.length,
                    atom.length,
                )
            )
        if abs(atom.angle - original_atom.angle) > (
            _GEOMETRY_PRESERVATION_TOLERANCE
        ):
            raise ValueError(
                "{}: bond angle for atom {!r} changed from {!r} to "
                "{!r} during rotamer application".format(
                    location,
                    atom.name,
                    original_atom.angle,
                    atom.angle,
                )
            )
        error_value = float(
            np.linalg.norm(
                reconstructed[atom.name] - rotated_coords[atom.name]
            )
        )
        if error_value > _RECONSTRUCTION_TOLERANCE:
            raise ValueError(
                "{}: reconstructed atom {!r} deviates from rotated "
                "coordinates by {:.6g} Angstrom (tolerance {:.3g})".format(
                    location,
                    atom.name,
                    error_value,
                    _RECONSTRUCTION_TOLERANCE,
                )
            )
    return reconstructed


def _verify_dihedral_target(
    coords: Dict[str, np.ndarray],
    dihedral: Tuple[str, str, str, str],
    target: float,
    location: str,
    *,
    phase: str = "rotated",
) -> None:
    atom_a, atom_b, atom_c, atom_d = dihedral
    try:
        value = _dihedral_degrees(
            coords[atom_a], coords[atom_b], coords[atom_c], coords[atom_d]
        )
    except (KeyError, ValueError) as error:
        raise ValueError(
            "{}: cannot verify {} {}-{}-{}-{}: {}".format(
                location,
                phase,
                atom_a,
                atom_b,
                atom_c,
                atom_d,
                error,
            )
        ) from error
    difference = _degrees_difference(value, target)
    if abs(difference) > _DIHEDRAL_TARGET_TOLERANCE:
        raise ValueError(
            "{}: {} {}-{}-{}-{} is {:.6f} degrees instead of "
            "target {:.6f} degrees".format(
                location,
                phase,
                atom_a,
                atom_b,
                atom_c,
                atom_d,
                value,
                target,
            )
        )


def _apply_generic_spec_rotamers(
    geo: SpecGeo,
    values: Sequence[float],
    residue_label: str,
    index: Optional[int],
) -> SpecGeo:
    spec: ResidueSpec = geo.spec
    location = _location(residue_label, index)
    try:
        dihedrals = normalize_rotamer_dihedrals(
            spec.rotamer_dihedrals,
            spec.atoms,
            context=location,
            parent=spec.parent,
        )
    except ValueError as error:
        raise ValueError(
            "{} has invalid rotamer_dihedrals: {}".format(location, error)
        ) from error
    if len(dihedrals) != len(values):
        raise ValueError(
            "{}: expected {} rotamer angle(s), got {}".format(
                location, len(dihedrals), len(values)
            )
        )
    parent_of = placement_parent_map(spec.atoms, location)
    coords = _build_spec_coordinates(geo, spec, location)
    original_coords = _snapshot_coordinates(coords)
    targets = [float(value) for value in values]

    for dihedral_index, ((atom_a, atom_b, atom_c, atom_d), target) in (
        enumerate(zip(dihedrals, targets))
    ):
        label = (
            "{} rotamer dihedral[{}] {}-{}-{}-{}".format(
                location, dihedral_index, atom_a, atom_b, atom_c, atom_d
            )
        )
        try:
            current = _dihedral_degrees(
                coords[atom_a],
                coords[atom_b],
                coords[atom_c],
                coords[atom_d],
            )
        except ValueError as error:
            raise ValueError(
                "{}: cannot compute current dihedral: {}".format(
                    label, error
                )
            ) from error
        delta = _degrees_difference(target, current)
        if abs(delta) > 1e-12:
            try:
                _rotate_subtree(
                    coords,
                    atom_c,
                    coords[atom_b],
                    coords[atom_c] - coords[atom_b],
                    math.radians(delta),
                    parent_of,
                )
            except ValueError as error:
                raise ValueError(
                    "{}: cannot rotate subtree: {}".format(label, error)
                ) from error

    for dihedral_index, ((atom_a, atom_b, atom_c, atom_d), target) in (
        enumerate(zip(dihedrals, targets))
    ):
        try:
            final = _dihedral_degrees(
                coords[atom_a],
                coords[atom_b],
                coords[atom_c],
                coords[atom_d],
            )
        except ValueError as error:
            raise ValueError(
                "{}: cannot verify rotamer dihedral {} {}-{}-{}-{}: "
                "{}".format(
                    location,
                    dihedral_index,
                    atom_a,
                    atom_b,
                    atom_c,
                    atom_d,
                    error,
                )
            ) from error
        difference = _degrees_difference(final, target)
        if abs(difference) > _DIHEDRAL_TARGET_TOLERANCE:
            raise ValueError(
                "{}: rotamer dihedral[{}] {}-{}-{}-{} reached {:.6f} "
                "degrees instead of target {:.6f} degrees; list "
                "rotamer_dihedrals from the backbone outward in "
                "ancestor-to-descendant order".format(
                    location,
                    dihedral_index,
                    atom_a,
                    atom_b,
                    atom_c,
                    atom_d,
                    final,
                    target,
                )
            )

    new_atoms = _recompute_spec_atoms(spec, coords, location)
    new_spec = replace(spec, atoms=new_atoms)
    reconstructed = _verify_spec_geometry_preserved(
        geo, spec, new_spec, coords, location
    )

    for dihedral_index, (dihedral, target) in enumerate(
        zip(dihedrals, targets)
    ):
        _verify_dihedral_target(
            reconstructed,
            dihedral,
            target,
            location,
            phase="reconstructed rotamer dihedral[{}]".format(
                dihedral_index
            ),
        )

    if spec.atoms:
        _verify_ca_chirality(
            original_coords,
            coords,
            reconstructed,
            spec.atoms[0].name,
            location,
        )

    geo.spec = new_spec
    geo.residue_name = new_spec.key
    return geo


def normalize_rotamer_mapping(
    rotamers, length: int
) -> Dict[int, Tuple[float, ...]]:
    """Validate and normalize a rotamer mapping shape against a length.

    ``rotamers`` must be ``None`` (returns ``{}``) or a mapping from 0-based
    residue indices to lists/tuples of finite real numbers. Indices must be
    integers (booleans rejected) in ``[0, length)``. No residue-support or
    angle-count checks are performed here; see :func:`validate_rotamer_mapping`
    for those.
    """
    if not isinstance(rotamers, dict):
        raise ValueError("rotamers must be a dict or None")
    normalized: Dict[int, Tuple[float, ...]] = {}
    for index, values in rotamers.items():
        if not isinstance(index, int) or isinstance(index, bool):
            raise ValueError("rotamers keys must be integer residue indices")
        if index < 0 or index >= length:
            if length > 0:
                clarification = (
                    "indices are 0-based input residue indices, not 1-based "
                    "header/PDB residue numbers; valid indices 0..{}".format(
                        length - 1
                    )
                )
            else:
                clarification = (
                    "indices are 0-based input residue indices, not 1-based "
                    "header/PDB residue numbers; no valid residue indices"
                )
            raise ValueError(
                "rotamers index {} is out of range for a sequence of length "
                "{} ({})".format(index, length, clarification)
            )
        if not isinstance(values, (list, tuple)):
            raise ValueError(
                "rotamers[{}] must be a list or tuple of angles".format(index)
            )
        angles = []
        for angle_index, angle in enumerate(values):
            if not is_finite_real_number(angle):
                raise ValueError(
                    "rotamers[{}][{}] must be a finite number".format(
                        index, angle_index
                    )
                )
            angles.append(float(angle))
        normalized[index] = tuple(angles)
    return normalized


# Backward-compatible private alias retained for existing imports.
_validate_rotamer_shape = normalize_rotamer_mapping


def validate_rotamer_mapping(
    rotamers,
    sequence,
    catalog=None,
) -> Dict[int, Tuple[float, ...]]:
    """Validate a rotamer mapping against a sequence before building.

    Parameters
    ----------
    rotamers : dict or None
        Mapping from 0-based sequence index to a list/tuple of finite real
        angles. When None, an empty mapping is returned.
    sequence : str or list/tuple of str
        The uncapped residue sequence (one-letter string or residue keys).
    catalog : ResidueCatalog, optional
        Catalog used to resolve custom/library keys when provided.

    Returns
    -------
    dict
        A normalized mapping of index to a tuple of float angles.

    Raises
    ------
    ValueError
        If the mapping shape is invalid, an index is out of range, a residue
        does not support rotamers, or an angle count does not match the
        expected count for that residue.
    """
    if rotamers is None:
        return {}
    if isinstance(sequence, str):
        length = len(sequence)
        keys: List[object] = list(sequence)
    elif isinstance(sequence, (list, tuple)):
        length = len(sequence)
        keys = list(sequence)
    else:
        raise ValueError(
            "Peptide sequence must be a string or a list/tuple of residue keys"
        )
    normalized = normalize_rotamer_mapping(rotamers, length)
    for index in sorted(normalized):
        key = keys[index]
        if not isinstance(key, str):
            raise ValueError(
                "Invalid residue key at index {}: expected a string, got "
                "{}".format(index, type(key).__name__)
            )
        try:
            expected = expected_rotamer_count(key, catalog)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error
        if expected == 0:
            raise ValueError(
                "residue '{}' at index {} does not support rotamers".format(
                    key, index
                )
            )
        values = normalized[index]
        if len(values) != expected:
            raise ValueError(
                "rotamers[{}] for residue '{}': expected {} rotamer angle(s), "
                "got {}".format(index, key, expected, len(values))
            )
    return normalized


def _residue_label(residue, geo) -> str:
    if residue is not None:
        return str(residue)
    spec = getattr(geo, "spec", None)
    spec_key = getattr(spec, "key", None)
    if spec_key:
        return spec_key
    return str(getattr(geo, "residue_name", "<unknown>"))


def _location(residue, index) -> str:
    if index is None:
        return "residue '{}'".format(residue)
    return "residue '{}' at index {}".format(residue, index)


def _changed_attribute_names(before: Geo, after: Geo) -> List[str]:
    before_dict = vars(before)
    after_dict = vars(after)
    names = sorted(set(before_dict) | set(after_dict))
    changed = []
    for name in names:
        old = before_dict.get(name, _MISSING)
        new = after_dict.get(name, _MISSING)
        if old is _MISSING or new is _MISSING:
            changed.append(name)
            continue
        try:
            differs = bool(old != new)
        except Exception:
            differs = True
        if differs:
            changed.append(name)
    return changed


def _parse_dihedral_attribute(name: str) -> Optional[Tuple[str, str, str, str]]:
    if not name.endswith(_DIHEDRAL_SUFFIX):
        return None
    parts = name[: -len(_DIHEDRAL_SUFFIX)].split("_")
    if len(parts) != 4 or not all(parts):
        return None
    return (parts[0], parts[1], parts[2], parts[3])


def _changed_dihedral_attributes(
    before: Geo,
    after: Geo,
    tolerance: float = 1e-9,
) -> List[str]:
    """Return dihedral attribute names whose values changed materially."""
    before_dict = vars(before)
    after_dict = vars(after)
    changed = []
    for name in sorted(set(before_dict) | set(after_dict)):
        if _parse_dihedral_attribute(name) is None:
            continue
        old = before_dict.get(name, _MISSING)
        new = after_dict.get(name, _MISSING)
        if old is _MISSING or new is _MISSING:
            changed.append(name)
            continue
        if is_finite_real_number(old) and is_finite_real_number(new):
            if abs(
                _degrees_difference(float(new), float(old))
            ) > tolerance:
                changed.append(name)
        else:
            try:
                differs = bool(old != new)
            except Exception:
                differs = True
            if differs:
                changed.append(name)
    return changed


def _introspected_dihedral_attributes(
    input_rotamers, baseline: Geo
) -> List[str]:
    """Return ordered ``_diangle`` names referenced by ``inputRotamers``."""
    names: List[str] = []
    visited = set()

    def collect(func, depth: int) -> None:
        if depth > 3:
            return
        code = getattr(func, "__code__", None)
        if code is None or id(code) in visited:
            return
        visited.add(id(code))
        for name in code.co_names:
            if (
                isinstance(name, str)
                and name.endswith(_DIHEDRAL_SUFFIX)
                and name not in names
                and hasattr(baseline, name)
                and _parse_dihedral_attribute(name) is not None
            ):
                names.append(name)
        for const in code.co_consts:
            if (
                isinstance(const, str)
                and const.endswith(_DIHEDRAL_SUFFIX)
                and const not in names
                and hasattr(baseline, const)
                and _parse_dihedral_attribute(const) is not None
            ):
                names.append(const)
        for const in code.co_consts:
            if hasattr(const, "__code__"):
                collect(const, depth + 1)
        for name in code.co_names:
            try:
                attr = getattr(baseline, name, None)
            except Exception:
                attr = None
            if callable(attr):
                collect(getattr(attr, "__func__", attr), depth + 1)

    collect(getattr(input_rotamers, "__func__", input_rotamers), 0)
    return names


def _ordered_attributes(
    changed: Sequence[str], candidates: Sequence[str]
) -> List[str]:
    ordered = [name for name in candidates if name in changed]
    for name in changed:
        if name not in ordered:
            ordered.append(name)
    return ordered


def _default_angles_from_attributes(
    baseline: Geo, expected: int, candidates: Sequence[str]
) -> Optional[List[float]]:
    if expected <= 0 or len(candidates) < expected:
        return None
    values = []
    for name in candidates[:expected]:
        value = getattr(baseline, name, None)
        if not is_finite_real_number(value):
            return None
        values.append(float(value))
    return values


def _controlled_parent_attributes(
    parent_key: str, expected: int
) -> List[str]:
    """Discover parent dihedral attributes controlled by ``inputRotamers``.

    Shared-axis geometries (Val/Thr/Ile/Leu/Arg) reject arbitrary independent
    sentinel values, so a consistent probe derived from the geometry defaults
    is tried first; when that cannot be derived, an alternating sentinel is
    used, and source introspection of the ``inputRotamers`` method provides a
    final ordered fallback. Only parseable ``A_B_C_D_diangle`` attributes are
    reported.
    """
    baseline = geometry(parent_key)
    if expected <= 0:
        return []
    baseline_rotamers = getattr(baseline, "inputRotamers", None)
    if not callable(baseline_rotamers):
        return []
    candidates = _introspected_dihedral_attributes(
        baseline_rotamers, baseline
    )
    default_angles = _default_angles_from_attributes(
        baseline, expected, candidates
    )
    if default_angles is not None:
        try:
            check = geometry(parent_key)
            check.inputRotamers(list(default_angles))
            if not _changed_dihedral_attributes(baseline, check):
                probe = geometry(parent_key)
                probe.inputRotamers(
                    [
                        value + _CONSISTENT_PROBE_DELTA
                        for value in default_angles
                    ]
                )
                changed = _changed_dihedral_attributes(baseline, probe)
                if changed:
                    return [
                        name
                        for name in _ordered_attributes(changed, candidates)
                        if _parse_dihedral_attribute(name) is not None
                    ]
        except (ArithmeticError, OverflowError, TypeError, ValueError):
            pass

    probe = geometry(parent_key)
    input_rotamers = getattr(probe, "inputRotamers", None)
    if not callable(input_rotamers):
        return []
    sentinel = [
        (-1.0 if position % 2 else 1.0) * (19.37 + 13.11 * position)
        for position in range(expected)
    ]
    try:
        input_rotamers(sentinel)
    except ValueError:
        return [
            name
            for name in candidates
            if _parse_dihedral_attribute(name) is not None
        ]
    changed = _changed_dihedral_attributes(baseline, probe)
    if changed:
        return [
            name
            for name in _ordered_attributes(changed, candidates)
            if _parse_dihedral_attribute(name) is not None
        ]
    return [
        name
        for name in candidates
        if _parse_dihedral_attribute(name) is not None
    ]


def _apply_parent_mapped_spec_rotamers(
    geo: SpecGeo,
    values: Sequence[float],
    residue_label: str,
    index: Optional[int],
) -> None:
    """Apply parent rotamers to a spec by rigid subtree rotations.

    The parent's controlled dihedrals are mapped to rotation bonds ``(B, C)``;
    each bond group is rotated once by its common delta (backbone outward) on
    the product's default coordinate set, all descendants of ``C`` move
    rigidly, and the product ``AtomSpec`` list is recomputed from the rotated
    coordinates. See the module docstring for details.
    """
    spec: ResidueSpec = geo.spec
    location = _location(residue_label, index)
    parent_key = spec.parent
    try:
        base_parent = geometry(parent_key)
        target_parent = geometry(parent_key)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "{} does not support rotamers: parent geometry {!r} cannot be "
            "created ({})".format(location, parent_key, error)
        ) from error
    expected = target_parent.rotamer_count()
    if len(values) != expected:
        raise ValueError(
            "{}: expected {} rotamer angle(s), got {}".format(
                location, expected, len(values)
            )
        )
    input_rotamers = getattr(target_parent, "inputRotamers", None)
    if not callable(input_rotamers):
        raise ValueError(
            "{} does not support rotamers: parent geometry {!r} has no "
            "inputRotamers method".format(location, parent_key)
        )
    try:
        input_rotamers(list(values))
    except ValueError as error:
        raise ValueError(
            "{}: invalid rotamer angle(s) for parent geometry {!r}: "
            "{}".format(location, parent_key, error)
        ) from error

    controlled_attributes = _controlled_parent_attributes(
        parent_key, expected
    )
    for name in _changed_dihedral_attributes(base_parent, target_parent):
        if name not in controlled_attributes:
            controlled_attributes.append(name)
    if not controlled_attributes:
        raise ValueError(
            "{} does not support rotamers: could not determine rotamer "
            "attributes for parent geometry {!r}".format(location, parent_key)
        )

    parent_of = placement_parent_map(spec.atoms, location)
    known_atoms = set(parent_of)
    adjacency = chemical_ring_adjacency(
        spec.atoms, parent=parent_key, context=location
    )
    groups: Dict[Tuple[str, str], dict] = {}

    for attribute_name in controlled_attributes:
        parts = _parse_dihedral_attribute(attribute_name)
        if parts is None:
            raise ValueError(
                "{} does not support rotamers: parent rotamer side effect "
                "{!r} is not a supported A_B_C_D_diangle attribute".format(
                    location, attribute_name
                )
            )
        atom_a, atom_b, atom_c, atom_d = parts
        try:
            base_value = getattr(base_parent, attribute_name)
            target_value = getattr(target_parent, attribute_name)
        except AttributeError as error:
            raise ValueError(
                "{} does not support rotamers: parent geometry {!r} did not "
                "produce {!r}".format(location, parent_key, attribute_name)
            ) from error
        if not is_finite_real_number(base_value) or not is_finite_real_number(
            target_value
        ):
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "has non-finite value (default {!r}, target {!r})".format(
                    location, attribute_name, base_value, target_value
                )
            )
        target_float = float(target_value)
        delta = _degrees_difference(target_float, float(base_value))

        missing = [
            name
            for name in (atom_a, atom_b, atom_c)
            if name not in known_atoms
        ]
        if missing:
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "rotates bond {}-{} and requires atom {!r}, {!r} and {!r} "
                "(D reference {!r}) in this modified residue's atom "
                "specification; missing atom(s): {}".format(
                    location,
                    attribute_name,
                    atom_b,
                    atom_c,
                    atom_a,
                    atom_b,
                    atom_c,
                    atom_d,
                    ", ".join(repr(name) for name in missing),
                )
            )
        actual_parent = parent_of.get(atom_c)
        if actual_parent != atom_b:
            atom_spec = next(
                (item for item in spec.atoms if item.name == atom_c), None
            )
            product_refs = (
                tuple(atom_spec.refs) if atom_spec is not None else None
            )
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "rotates bond {}-{} with downstream atom {!r}, but this "
                "modified residue places atom {!r} from refs {} (placement "
                "parent {!r}) instead of refs {} (placement parent {!r}); "
                "atom {!r} must be placed from refs {} in the atom "
                "specification".format(
                    location,
                    attribute_name,
                    atom_b,
                    atom_c,
                    atom_c,
                    atom_c,
                    product_refs,
                    actual_parent,
                    (atom_a, atom_b, atom_c),
                    atom_b,
                    atom_c,
                    (atom_a, atom_b, atom_c),
                )
            )
        descendants = set(_strict_descendants(atom_c, parent_of))
        if atom_a in descendants:
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "reference atom {!r} lies downstream of rotation bond {}-{} "
                "and would rotate together with atom {!r}; it must lie on "
                "the {!r} side".format(
                    location,
                    attribute_name,
                    atom_a,
                    atom_b,
                    atom_c,
                    atom_d,
                    atom_b,
                )
            )
        if atom_d in parent_of and atom_d not in descendants:
            atom_spec = next(
                (item for item in spec.atoms if item.name == atom_d), None
            )
            product_refs = (
                tuple(atom_spec.refs) if atom_spec is not None else None
            )
            product_parent = parent_of.get(atom_d)
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "atom {!r} is not downstream of rotation bond {}-{} in this "
                "modified residue's placement tree; this residue places atom "
                "{!r} from refs {} (placement parent {!r}) instead of refs "
                "{} (placement parent {!r})".format(
                    location,
                    attribute_name,
                    atom_d,
                    atom_b,
                    atom_c,
                    atom_d,
                    product_refs,
                    product_parent,
                    (atom_a, atom_b, atom_c),
                    atom_c,
                )
            )
        if bond_is_in_ring(atom_b, atom_c, adjacency):
            raise ValueError(
                "{} does not support rotamers: parent rotamer bond {}-{} is "
                "part of a chemical ring; ring bonds cannot be rotated".format(
                    location, atom_b, atom_c
                )
            )

        group_key = (atom_b, atom_c)
        if group_key not in groups:
            groups[group_key] = {
                "b": atom_b,
                "c": atom_c,
                "delta": delta,
                "attributes": [(attribute_name, parts, target_float)],
                "order": len(groups),
            }
        else:
            group = groups[group_key]
            reference_delta = group["delta"]
            difference = abs(_degrees_difference(delta, reference_delta))
            if difference > _SAME_AXIS_TOLERANCE:
                reference_name = group["attributes"][0][0]
                raise ValueError(
                    "{}: parent rotamer dihedrals {!r} and {!r} rotate the "
                    "same bond {}-{} and must have equal rotation deltas "
                    "modulo 360 degrees from the parent defaults; targets "
                    "give deltas {:.6f} and {:.6f} degrees (difference "
                    "{:.6f} > {:g} degree tolerance); use one consistent "
                    "rigid rotation per bond".format(
                        location,
                        reference_name,
                        attribute_name,
                        atom_b,
                        atom_c,
                        reference_delta,
                        delta,
                        difference,
                        _SAME_AXIS_TOLERANCE,
                    )
                )
            group["attributes"].append(
                (attribute_name, parts, target_float)
            )

    ordered_groups = sorted(
        groups.values(),
        key=lambda group: (
            _placement_depth(group["c"], parent_of),
            group["order"],
        ),
    )

    stored_base = getattr(geo, "_rotamer_base_spec", None)
    base_spec = stored_base if isinstance(stored_base, ResidueSpec) else spec
    base_coords = _build_spec_coordinates(geo, base_spec, location)
    original_coords = _snapshot_coordinates(base_coords)
    coords = {
        name: np.array(value, dtype=float, copy=True)
        for name, value in base_coords.items()
    }

    zero_rotation = all(
        abs(_degrees_difference(group["delta"], 0.0)) <= 1e-12
        for group in ordered_groups
    )
    if zero_rotation:
        # Restore the pristine default spec exactly (no-op / revert path).
        geo._rotamer_base_spec = base_spec
        geo.spec = base_spec
        geo.residue_name = base_spec.key
        for attribute_name in controlled_attributes:
            setattr(
                geo, attribute_name, getattr(target_parent, attribute_name)
            )
        geo.parent_geo = target_parent
        return

    for group in ordered_groups:
        delta = group["delta"]
        if abs(_degrees_difference(delta, 0.0)) <= 1e-12:
            continue
        atom_b = group["b"]
        atom_c = group["c"]
        try:
            _rotate_subtree(
                coords,
                atom_c,
                coords[atom_b],
                coords[atom_c] - coords[atom_b],
                math.radians(delta),
                parent_of,
            )
        except ValueError as error:
            raise ValueError(
                "{}: cannot rotate parent rotamer bond {}-{} ({}): "
                "{}".format(
                    location,
                    atom_b,
                    atom_c,
                    group["attributes"][0][0],
                    error,
                )
            ) from error

    for group in ordered_groups:
        for attribute_name, parts, target_float in group["attributes"]:
            if all(name in coords for name in parts):
                _verify_dihedral_target(
                    coords,
                    parts,
                    target_float,
                    location,
                    phase="rotated parent rotamer dihedral {!r}".format(
                        attribute_name
                    ),
                )

    new_atoms = _recompute_spec_atoms(base_spec, coords, location)
    new_spec = replace(base_spec, atoms=new_atoms)
    reconstructed = _verify_spec_geometry_preserved(
        geo, base_spec, new_spec, coords, location
    )
    for group in ordered_groups:
        for attribute_name, parts, target_float in group["attributes"]:
            if all(name in reconstructed for name in parts):
                _verify_dihedral_target(
                    reconstructed,
                    parts,
                    target_float,
                    location,
                    phase=(
                        "reconstructed parent rotamer dihedral {!r}".format(
                            attribute_name
                        )
                    ),
                )
    if base_spec.atoms:
        _verify_ca_chirality(
            original_coords,
            coords,
            reconstructed,
            base_spec.atoms[0].name,
            location,
        )

    # Only copy the parent rotamer-controlled side-chain dihedral attributes.
    # Copying the whole parent __dict__ would overwrite backbone attributes
    # such as ``phi``/``psi_im1``/``omega`` that the caller (for example a
    # secondary-structure preset) already set on this SpecGeo.
    geo._rotamer_base_spec = base_spec
    for attribute_name in controlled_attributes:
        setattr(geo, attribute_name, getattr(target_parent, attribute_name))
    geo.spec = new_spec
    geo.parent_geo = target_parent
    geo.residue_name = new_spec.key


def _apply_spec_rotamers(
    geo: SpecGeo,
    values: Sequence[float],
    residue_label: str,
    index: Optional[int],
) -> None:
    spec: ResidueSpec = geo.spec
    dihedrals = getattr(spec, "rotamer_dihedrals", ())
    if dihedrals is not None and not (
        isinstance(dihedrals, (list, tuple)) and not dihedrals
    ):
        _apply_generic_spec_rotamers(
            geo, values, residue_label, index
        )
        return
    _apply_parent_mapped_spec_rotamers(
        geo, values, residue_label, index
    )


def apply_rotamers(
    geo,
    values,
    residue=None,
    index: Optional[int] = None,
):
    """Apply rotamer angles in place to a standard geometry or a ``SpecGeo``.

    A standard :class:`Geometry.Geo` delegates to its ``inputRotamers``
    method; parent geometries that expose several dihedrals on one rotation
    axis (Val/Thr/Ile/Leu/Arg) reject inconsistent full lists there.
    ``ValueError`` raised by ``inputRotamers`` (for example the shared-axis
    consistency guard or non-finite angle validation) is re-raised with the
    residue token and index context (``residue 'V' at index 1: ...``), while
    retaining the original Geometry message and error type.

    A :class:`SpecGeo` with explicit ``rotamer_dihedrals`` rebuilds the
    side-chain coordinates from the spec and applies each target absolute
    dihedral sequentially with a proper Rodrigues rotation of the downstream
    subtree, then recomputes and verifies every ``AtomSpec`` value. Explicit
    rotation bonds that belong to a chemical ring (placement-tree cycles,
    aromatic/proline ring closures or the benzyl ``C2-C7`` closure) are
    rejected before any mutation.

    A parent-mapped :class:`SpecGeo` (empty ``rotamer_dihedrals``) maps the
    parent geometry's controlled dihedral attributes onto rigid rotations of
    the product's default coordinates. All parent attributes sharing one
    rotation bond must describe the same delta modulo 360 degrees (tolerance
    ``1e-3`` degrees). Every descendant of the downstream atom, including
    newly added substituents, moves rigidly with its parent; all bond lengths
    and angles are preserved and every ``AtomSpec`` value is recomputed from
    the rotated coordinates. Parent reference atom ``D`` may be absent from
    the product (for example ``R/r:citrullination`` replaces ``NH1`` with
    ``O1`` and exposes six parent rotamers); only rotation-bond atoms
    ``A``, ``B`` and downstream child ``C`` are required. Applying the parent
    default rotamer values restores the default product geometry exactly.
    Expected rotamer counts come from :func:`expected_rotamer_count` (parent
    rotamer count for parent-mapped products, explicit dihedral count when
    declared, and 0 for residues without rotamers such as Pro or Ala/Pro
    halogenation/hydroxylation products).

    Parameters
    ----------
    geo : Geometry.Geo or SpecGeo
        Geometry object to modify.
    values : list/tuple of float
        Rotamer angles; the count must match ``rotamer_count(geo)``.
    residue : str, optional
        Residue key used in error messages (defaults to the spec key or
        ``geo.residue_name``).
    index : int, optional
        Sequence index used in error messages.

    Returns
    -------
    Geometry.Geo or SpecGeo
        The updated geometry object (modified in place).

    Raises
    ------
    ValueError
        If the residue does not support rotamers, values are invalid or have
        the wrong count, a modified-residue parent rotamer attribute cannot be
        mapped onto the spec's atom placements, parent dihedrals sharing a
        rotation bond have inconsistent deltas, or a rotamer bond belongs to a
        chemical ring.
    """
    if not isinstance(geo, Geo):
        raise TypeError(
            "geo must be a Geometry.Geo or SpecGeo, got {}".format(
                type(geo).__name__
            )
        )
    label = _residue_label(residue, geo)
    location = _location(label, index)
    expected = geo.rotamer_count()
    if expected == 0:
        raise ValueError("{} does not support rotamers".format(location))
    if not isinstance(values, (list, tuple)):
        raise ValueError(
            "{} rotamers must be a list or tuple of finite numbers".format(
                location
            )
        )
    checked = []
    for angle_index, angle in enumerate(values):
        if not is_finite_real_number(angle):
            raise ValueError(
                "{} rotamer angle {} must be a finite number".format(
                    location, angle_index
                )
            )
        checked.append(float(angle))
    if len(checked) != expected:
        raise ValueError(
            "{}: expected {} rotamer angle(s), got {}".format(
                location, expected, len(checked)
            )
        )
    if isinstance(geo, SpecGeo):
        _apply_spec_rotamers(geo, checked, label, index)
    else:
        input_rotamers = getattr(geo, "inputRotamers", None)
        if not callable(input_rotamers):
            raise ValueError(
                "{} does not support rotamers: geometry type {} has no "
                "inputRotamers method".format(location, type(geo).__name__)
            )
        try:
            input_rotamers(checked)
        except ValueError as exc:
            raise ValueError("{}: {}".format(location, exc)) from exc
    return geo
