"""Rotamer introspection, validation and modified-residue mapping helpers.

Standard geometries expose the number of rotamer angles they accept and apply
them through their ``inputRotamers`` method. Modified residues built from a
:class:`~PeptideConstructor.residue_spec.SpecGeo` derive their rotamer
parameters from their parent standard residue: changed parent
``A_B_C_D_diangle`` attributes are mapped onto the matching ``AtomSpec``
entries (atom ``D`` placed from references ``A``, ``B`` and ``C``) so rotated
parent side-chain atoms and any additional atoms attached to them move
consistently.
"""

import math
import numbers
from dataclasses import replace
from typing import Dict, List, Optional, Sequence, Tuple

from . import residue_library
from .Geometry import Geo, geometry, rotamer_count
from .residue_spec import ResidueSpec, SpecGeo

__all__ = [
    "apply_rotamers",
    "expected_rotamer_count",
    "is_finite_real_number",
    "rotamer_count",
    "validate_rotamer_mapping",
]

_MISSING = object()
_DIHEDRAL_SUFFIX = "_diangle"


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


def _validate_rotamer_shape(rotamers, length: int) -> Dict[int, Tuple[float, ...]]:
    if not isinstance(rotamers, dict):
        raise ValueError("rotamers must be a dict or None")
    normalized: Dict[int, Tuple[float, ...]] = {}
    for index, values in rotamers.items():
        if not isinstance(index, int) or isinstance(index, bool):
            raise ValueError("rotamers keys must be integer residue indices")
        if index < 0 or index >= length:
            raise ValueError(
                "rotamers index {} is out of range for a sequence of length "
                "{}".format(index, length)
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
    normalized = _validate_rotamer_shape(rotamers, length)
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


def _controlled_parent_attributes(
    parent_key: str, expected: int
) -> List[str]:
    baseline = geometry(parent_key)
    probe = geometry(parent_key)
    input_rotamers = getattr(probe, "inputRotamers", None)
    if not callable(input_rotamers):
        return []
    sentinel = [
        (-1.0 if position % 2 else 1.0) * (19.37 + 13.11 * position)
        for position in range(expected)
    ]
    input_rotamers(sentinel)
    return _changed_attribute_names(baseline, probe)


def _apply_spec_rotamers(
    geo: SpecGeo,
    values: Sequence[float],
    residue_label: str,
    index: Optional[int],
) -> None:
    spec: ResidueSpec = geo.spec
    location = _location(residue_label, index)
    parent_key = spec.parent
    try:
        target_parent = geometry(parent_key)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "{} does not support rotamers: parent geometry {!r} cannot be "
            "created ({})".format(location, parent_key, error)
        ) from error
    expected = target_parent.rotamer_count()
    input_rotamers = getattr(target_parent, "inputRotamers", None)
    if not callable(input_rotamers):
        raise ValueError(
            "{} does not support rotamers: parent geometry {!r} has no "
            "inputRotamers method".format(location, parent_key)
        )
    input_rotamers(list(values))
    controlled_attributes = _controlled_parent_attributes(parent_key, expected)
    if not controlled_attributes:
        raise ValueError(
            "{} does not support rotamers: could not determine rotamer "
            "attributes for parent geometry {!r}".format(location, parent_key)
        )

    atom_updates: Dict[int, float] = {}
    for attribute_name in controlled_attributes:
        parts = _parse_dihedral_attribute(attribute_name)
        if parts is None:
            raise ValueError(
                "{} does not support rotamers: parent rotamer side effect "
                "{!r} is not a supported A_B_C_D_diangle attribute".format(
                    location, attribute_name
                )
            )
        refs = parts[:3]
        atom_name = parts[3]
        matches = [
            atom_index
            for atom_index, atom_spec in enumerate(spec.atoms)
            if atom_spec.name == atom_name
        ]
        if not matches:
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "requires atom {!r} placed from refs {} in this modified "
                "residue's atom specification".format(
                    location, attribute_name, atom_name, refs
                )
            )
        if len(matches) > 1:
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "maps to multiple atoms named {!r}".format(
                    location, attribute_name, atom_name
                )
            )
        atom_index = matches[0]
        atom_spec = spec.atoms[atom_index]
        if tuple(atom_spec.refs) != refs:
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "requires atom {!r} placed from refs {}, but this modified "
                "residue places it from refs {}".format(
                    location,
                    attribute_name,
                    atom_name,
                    refs,
                    tuple(atom_spec.refs),
                )
            )
        try:
            new_dihedral = getattr(target_parent, attribute_name)
        except AttributeError as error:
            raise ValueError(
                "{} does not support rotamers: parent geometry {!r} did not "
                "produce {!r}".format(location, parent_key, attribute_name)
            ) from error
        if not is_finite_real_number(new_dihedral):
            raise ValueError(
                "{} does not support rotamers: parent rotamer dihedral {!r} "
                "produced non-finite value {!r}".format(
                    location, attribute_name, new_dihedral
                )
            )
        atom_updates[atom_index] = float(new_dihedral)

    updated_atoms = tuple(
        replace(atom_spec, dihedral=atom_updates[atom_index])
        if atom_index in atom_updates
        else atom_spec
        for atom_index, atom_spec in enumerate(spec.atoms)
    )
    updated_spec = replace(spec, atoms=updated_atoms)
    geo.__dict__.update(target_parent.__dict__)
    geo.spec = updated_spec
    geo.parent_geo = target_parent
    geo.residue_name = spec.key


def apply_rotamers(
    geo,
    values,
    residue=None,
    index: Optional[int] = None,
) -> None:
    """Apply rotamer angles in place to a standard geometry or a ``SpecGeo``.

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

    Raises
    ------
    ValueError
        If the residue does not support rotamers, values are invalid or have
        the wrong count, or a modified-residue parent rotamer attribute cannot
        be mapped onto the spec's atom placements.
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
        return
    input_rotamers = getattr(geo, "inputRotamers", None)
    if not callable(input_rotamers):
        raise ValueError(
            "{} does not support rotamers: geometry type {} has no "
            "inputRotamers method".format(location, type(geo).__name__)
        )
    input_rotamers(checked)
