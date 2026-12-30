"""Shared residue-geometry validation and modification helpers.

This module centralises the secondary-structure, stereoisomer and rotamer
validation and application logic used by both :mod:`PeptideConstructor.api`
(building new peptides) and :mod:`PeptideConstructor.append` (extending or
inserting into existing structures).  Keeping the helpers here guarantees
that both entry points apply modifications in the same order and with the
same error messages, and avoids cross-module imports of private helpers from
``api``.
"""

from __future__ import annotations

import sys
from collections.abc import Mapping
from typing import Dict, List, Optional, Sequence, Tuple, Union

from . import Geometry, residue_library
from . import rotamers as rotamer_support
from . import stereochemistry as stereochemistry_support
from .constants import CAP_RESIDUES
from .Geometry import Geo
from .rotamers import (
    expected_rotamer_count,
    is_finite_real_number,
    normalize_rotamer_mapping,
    validate_rotamer_mapping,
)

__all__ = [
    "NormalizedSecondaryStructure",
    "Rotamers",
    "SECONDARY_STRUCTURE_NAMES",
    "SECONDARY_STRUCTURE_PRESETS",
    "SecondaryStructureEntry",
    "Stereoisomers",
    "apply_rotamers_to_geometry",
    "apply_secondary_structure",
    "apply_stereoisomer_variant",
    "build_residue_geometries",
    "normalize_secondary_structure",
    "resolve_geometry",
    "validate_rotamers",
    "validate_stereoisomers_mapping",
    "warn_d_preset",
    "warn_proline",
]

SECONDARY_STRUCTURE_PRESETS: Dict[str, Tuple[float, float]] = {
    "a": (-60.0, -50.0),
    "la": (60.0, 50.0),
    "b": (-140.0, 130.0),
    "lb": (140.0, -130.0),
}
"""Dihedral presets mapping each non-default preset name to (phi, psi_im1)."""

SECONDARY_STRUCTURE_NAMES = ("l", "a", "b", "la", "lb")
"""Accepted secondary-structure preset names; ``"l"`` keeps geometry defaults."""

# A per-residue entry is either a preset name, "l" (keep the geometry
# default), or an explicit (phi, psi_im1) pair.
SecondaryStructureEntry = Union[str, Tuple[float, float]]
NormalizedSecondaryStructure = List[Optional[SecondaryStructureEntry]]
Rotamers = Dict[int, Sequence[float]]
Stereoisomers = Dict[int, str]


def _normalize_ss_entry(entry: object, index: int) -> Optional[SecondaryStructureEntry]:
    if isinstance(entry, str):
        if entry not in SECONDARY_STRUCTURE_NAMES:
            raise ValueError(
                "secondary_structure[{}] must be one of 'l', 'a', 'b', 'la' "
                "or 'lb', or a (phi, psi_im1) pair".format(index)
            )
        return None if entry == "l" else entry
    if isinstance(entry, (list, tuple)):
        if len(entry) != 2 or not all(
            is_finite_real_number(angle) for angle in entry
        ):
            raise ValueError(
                "secondary_structure[{}] must be a (phi, psi_im1) pair of "
                "numbers; both values must be finite numbers".format(index)
            )
        return (float(entry[0]), float(entry[1]))
    raise ValueError(
        "secondary_structure[{}] must be a preset string or a "
        "(phi, psi_im1) pair".format(index)
    )


def normalize_secondary_structure(
    secondary_structure,
    length: int,
) -> NormalizedSecondaryStructure:
    """Resolve ``secondary_structure`` into one entry per input residue.

    A preset string returns one entry per residue (``None`` for ``"l"``); a
    list/tuple must have one entry per residue, each a preset name or an
    explicit ``(phi, psi_im1)`` pair of finite numbers.
    """
    if isinstance(secondary_structure, str):
        if secondary_structure not in SECONDARY_STRUCTURE_NAMES:
            raise ValueError("ss must be one of 'l', 'a', 'b', 'la' or 'lb'")
        if secondary_structure == "l":
            return [None] * length
        return [secondary_structure] * length
    if isinstance(secondary_structure, (list, tuple)):
        if len(secondary_structure) != length:
            raise ValueError(
                "secondary_structure must contain one entry per input residue: "
                "expected {}, got {}".format(length, len(secondary_structure))
            )
        return [
            _normalize_ss_entry(entry, index)
            for index, entry in enumerate(secondary_structure)
        ]
    raise ValueError(
        "ss must be one of 'l', 'a', 'b', 'la' or 'lb', or a list/tuple "
        "with one entry per residue"
    )


def validate_rotamers(
    rotamers,
    length: int,
    sequence=None,
    catalog=None,
) -> Rotamers:
    """Validate and normalize rotamers before building or appending.

    When ``sequence`` is supplied, each mapped residue is checked for rotamer
    support and its expected angle count using ``catalog`` (or the built-in
    residue library when ``catalog`` is None). Without ``sequence`` only the
    mapping shape is validated.
    """
    if rotamers is None:
        return {}
    if sequence is None:
        return normalize_rotamer_mapping(rotamers, length)
    return validate_rotamer_mapping(rotamers, sequence, catalog)


def _stereoisomer_label(key) -> str:
    if isinstance(key, str):
        return key
    residue_name = getattr(key, "residue_name", None)
    if isinstance(residue_name, str) and residue_name:
        return residue_name
    return repr(key)


def validate_stereoisomers_mapping(
    stereoisomers,
    sequence,
    catalog=None,
) -> Stereoisomers:
    """Validate a per-residue stereoisomer variant mapping.

    ``stereoisomers`` is ``None`` or a mapping from 0-based residue index
    (integer, booleans rejected) to one of the exact lowercase variant names
    ``"default"`` or ``"alternate"``. Indices refer to the uncapped input
    residues for :func:`PeptideConstructor.api.build_peptide` and to the
    added residues for the append/insert helpers. Every mapped residue must
    be an eligible built-in library product (see
    :func:`PeptideConstructor.stereochemistry.stereoisomer_eligibility`);
    standard residues, caps, aliases, custom residues, CCD components and
    ineligible products raise ``ValueError`` naming the index, residue,
    variant and eligibility reason, even when the requested variant is
    ``"default"``. Returns a normalized mapping sorted by residue index;
    ``None`` returns ``{}``.
    """
    if stereoisomers is None:
        return {}
    if not isinstance(stereoisomers, Mapping):
        raise ValueError(
            "stereoisomers must be a mapping from 0-based residue indices "
            "to 'default' or 'alternate'"
        )
    if isinstance(sequence, str):
        length = len(sequence)
        keys = list(sequence)
    elif isinstance(sequence, (list, tuple)):
        length = len(sequence)
        keys = list(sequence)
    else:
        raise ValueError(
            "Peptide sequence must be a string or a list/tuple of residue keys"
        )
    variants = stereochemistry_support.STEREOISOMER_VARIANTS
    normalized: Stereoisomers = {}
    for index, variant in stereoisomers.items():
        if isinstance(index, bool) or not isinstance(index, int):
            raise ValueError(
                "stereoisomers keys must be integer residue indices"
            )
        if index < 0 or index >= length:
            if length > 0:
                clarification = (
                    "0-based input residue indices; not 1-based header/PDB "
                    "residue numbers; valid indices 0..{}".format(length - 1)
                )
            else:
                clarification = (
                    "0-based input residue indices; not 1-based header/PDB "
                    "residue numbers; no valid residue indices"
                )
            raise ValueError(
                "stereoisomers index {} is out of range for a sequence of "
                "length {} ({})".format(index, length, clarification)
            )
        residue_label = _stereoisomer_label(keys[index])
        if not isinstance(variant, str) or variant not in variants:
            raise ValueError(
                "stereoisomers[{}] for residue {!r}: unknown variant {!r}; "
                "expected one of {}".format(
                    index,
                    residue_label,
                    variant,
                    ", ".join(repr(item) for item in variants),
                )
            )
        normalized[index] = variant

    for index in sorted(normalized):
        variant = normalized[index]
        key = keys[index]
        residue_label = _stereoisomer_label(key)
        try:
            info = stereochemistry_support.stereoisomer_eligibility(
                key, catalog=catalog
            )
        except ValueError as error:
            raise ValueError(
                "stereoisomers[{}] for residue {!r} variant {!r}: {}".format(
                    index, residue_label, variant, error
                )
            ) from error
        if not info.get("eligible"):
            reason = info.get("reason") or (
                "alternate stereoisomers are not supported"
            )
            raise ValueError(
                "stereoisomers[{}] for residue {!r} variant {!r}: {}".format(
                    index, residue_label, variant, reason
                )
            )
    return {index: normalized[index] for index in sorted(normalized)}


def apply_stereoisomer_variant(geo, variant, *, catalog=None):
    """Apply a validated stereoisomer variant to a geometry before SS/rotamers."""
    if variant is None or variant == stereochemistry_support.DEFAULT_VARIANT:
        return geo
    updated = stereochemistry_support.apply_stereoisomer(
        geo, variant, catalog=catalog
    )
    # apply_stereoisomer materialises a fresh SpecGeo; carry over any explicit
    # backbone angle overrides so callers keep their phi/psi/omega.
    for attribute in ("phi", "psi_im1", "omega"):
        if hasattr(geo, attribute) and hasattr(updated, attribute):
            setattr(updated, attribute, getattr(geo, attribute))
    return updated


def apply_secondary_structure(geo, entry: SecondaryStructureEntry) -> None:
    """Apply one normalized secondary-structure entry in place to ``geo``."""
    if isinstance(entry, str):
        phi, psi_im1 = SECONDARY_STRUCTURE_PRESETS[entry]
    else:
        phi, psi_im1 = entry
    geo.phi = phi
    geo.psi_im1 = psi_im1


def apply_rotamers_to_geometry(
    geo,
    index: int,
    residue: str,
    values: Sequence[float],
    *,
    catalog=None,
) -> None:
    """Apply validated rotamer angles to ``geo`` in place.

    ``catalog`` is accepted for call-site symmetry with the other helpers and
    for backwards compatibility; the geometry itself carries the parent
    rotamer mapping needed by :func:`rotamers.apply_rotamers`.
    """
    rotamer_support.apply_rotamers(
        geo, values, residue=residue, index=index
    )


def resolve_geometry(key: str, catalog=None) -> Geo:
    """Return a fresh geometry for a standard, library, custom or CCD key."""
    effective_catalog = residue_library if catalog is None else catalog
    if effective_catalog.is_standard_key(key):
        return Geometry.geometry(key)
    return effective_catalog.geometry_for_key(key)


def build_residue_geometries(
    residues: Sequence[str],
    ss_entries: NormalizedSecondaryStructure,
    rotamers: Rotamers,
    *,
    catalog=None,
    stereoisomers: Optional[Stereoisomers] = None,
    index_offset: int = 0,
    modifier_count: Optional[int] = None,
) -> List[Geo]:
    """Build one geometry per residue and apply variants, SS presets, rotamers.

    ``ss_entries``, ``rotamers`` and ``stereoisomers`` are indexed by the
    0-based position in the uncapped input sequence: a residue at position
    ``position`` in ``residues`` maps to input index ``position -
    index_offset`` and is only modified when that index lies in
    ``[0, modifier_count)`` (defaults to ``len(ss_entries)``). This supports
    both building with ACE/NME caps and appending/inserting uncapped residues
    while keeping modification order identical: stereoisomer variant, then
    secondary-structure preset, then rotamers.
    """
    count = len(ss_entries) if modifier_count is None else modifier_count
    stereoisomer_map = stereoisomers or {}
    geos: List[Geo] = []
    for position, residue in enumerate(residues):
        geo = resolve_geometry(residue, catalog)
        index = position - index_offset
        if 0 <= index < count:
            variant = stereoisomer_map.get(index)
            if variant is not None:
                geo = apply_stereoisomer_variant(geo, variant, catalog=catalog)
            entry = ss_entries[index]
            if entry is not None:
                apply_secondary_structure(geo, entry)
            if index in rotamers:
                apply_rotamers_to_geometry(
                    geo, index, residue, rotamers[index], catalog=catalog
                )
        geos.append(geo)
    return geos


def _is_d_residue_key(key: str, catalog=None) -> bool:
    if key in CAP_RESIDUES:
        return False
    effective_catalog = residue_library if catalog is None else catalog
    if effective_catalog.is_standard_key(key):
        return key.islower()
    try:
        return effective_catalog.chirality_for_key(key) == "D"
    except (FileNotFoundError, ValueError):
        return False


def _sequence_has_d(
    sequence: Union[str, Sequence[str]], catalog=None
) -> bool:
    if isinstance(sequence, str):
        return any(residue.islower() for residue in sequence)
    return any(_is_d_residue_key(key, catalog) for key in sequence)


def warn_d_preset(
    sequence: Union[str, Sequence[str]],
    ss_entries: NormalizedSecondaryStructure,
    catalog=None,
) -> None:
    """Print the D-residue/right-handed-preset warning to stderr when applicable."""
    if not _sequence_has_d(sequence, catalog):
        return
    applied = []
    for entry in ss_entries:
        if isinstance(entry, str) and entry in ("a", "b") and entry not in applied:
            applied.append(entry)
    if not applied:
        return
    print(
        "\n=== Warning : the '{}' preset applies the same right-handed backbone "
        "dihedrals (phi/psi_im1) to every residue, including D amino acids. "
        "D-rich peptides are usually better built with the 'la' or 'lb' presets, "
        "or by setting phi/psi_im1 for each residue at the PeptideBuilder level. "
        "No dihedral angles have been changed automatically. ===\n".format(
            "/".join(applied)
        ),
        file=sys.stderr,
    )


def _key_is_proline(key: str, catalog=None) -> bool:
    effective_catalog = residue_library if catalog is None else catalog
    if key in ("P", "p"):
        return True
    if effective_catalog.is_standard_key(key):
        return False
    try:
        kind, value = effective_catalog.resolve_key(key)
    except (FileNotFoundError, ValueError):
        return False
    if kind == "standard":
        return value in ("P", "p")
    return value.parent in ("P", "p")


def warn_proline(
    sequence: Union[str, Sequence[str]],
    ss_entries: NormalizedSecondaryStructure,
    catalog=None,
) -> None:
    """Print the Proline/alpha-helix warning to stderr when applicable."""
    for residue, entry in zip(sequence, ss_entries):
        is_proline = (
            residue in ("P", "p")
            if isinstance(sequence, str)
            else _key_is_proline(residue, catalog)
        )
        if is_proline and entry in ("a", "la"):
            print(
                "\n=== Warning : Applying helix preset '{}' to Proline or "
                "D-Proline may cause coordinates conflicts. Structure Repair "
                "or Energy Minimization may be needed ! ===\n".format(entry),
                file=sys.stderr,
            )
            return
