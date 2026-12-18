"""High-level peptide building API.

This module is the single place that converts a one-letter peptide sequence
(or a list/tuple of standard and library residue keys), optionally capped,
into a Bio.PDB structure with secondary-structure presets and per-residue
rotamers. It is shared by the Python package and the command line interface.
"""

import math
import numbers
from typing import Dict, List, Optional, Sequence, Tuple, Union

from Bio.PDB.Structure import Structure

from . import Geometry, PeptideBuilder, residue_library
from .residue_spec import SpecGeo

_PRESETS = {
    "a": (-60.0, -50.0),
    "la": (60.0, 50.0),
    "b": (-140.0, 130.0),
    "lb": (140.0, -130.0),
}

_SECONDARY_STRUCTURES = ("l", "a", "b", "la", "lb")

# A per-residue entry is either a preset name, "l" (keep the geometry
# default), or an explicit (phi, psi_im1) pair.
_Entry = Union[str, Tuple[float, float]]
_NormalizedSS = List[Optional[_Entry]]
_Rotamers = Dict[int, Sequence[float]]


def _is_finite_real_number(value: object) -> bool:
    """Return True for finite built-in real numbers (not booleans)."""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    try:
        return math.isfinite(float(value))
    except (OverflowError, TypeError, ValueError):
        return False


def _capped_sequence(
    sequence: Union[str, Sequence[str]], cap: int
) -> List[str]:
    capped = list(sequence)
    if cap == 1:
        return ["ACE"] + capped + ["NME"]
    if cap == 2:
        return ["ACE"] + capped
    if cap == 3:
        return capped + ["NME"]
    return capped


def _normalize_ss_entry(entry: object, index: int) -> Optional[_Entry]:
    if isinstance(entry, str):
        if entry not in _SECONDARY_STRUCTURES:
            raise ValueError(
                "secondary_structure[{}] must be one of 'l', 'a', 'b', 'la' "
                "or 'lb', or a (phi, psi_im1) pair".format(index)
            )
        return None if entry == "l" else entry
    if isinstance(entry, (list, tuple)):
        if len(entry) != 2 or not all(
            _is_finite_real_number(angle) for angle in entry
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


def _normalized_ss(secondary_structure, length: int) -> _NormalizedSS:
    """Resolve ``secondary_structure`` into one entry per input residue."""
    if isinstance(secondary_structure, str):
        if secondary_structure not in _SECONDARY_STRUCTURES:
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


def _validate_rotamers(rotamers, length: int) -> _Rotamers:
    if rotamers is None:
        return {}
    if not isinstance(rotamers, dict):
        raise ValueError("rotamers must be a dict or None")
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
        for angle_index, angle in enumerate(values):
            if not _is_finite_real_number(angle):
                raise ValueError(
                    "rotamers[{}][{}] must be a finite number".format(
                        index, angle_index
                    )
                )
    return rotamers


def _apply_ss(geo, entry: _Entry) -> None:
    if isinstance(entry, str):
        phi, psi_im1 = _PRESETS[entry]
    else:
        phi, psi_im1 = entry
    geo.phi = phi
    geo.psi_im1 = psi_im1


def _apply_rotamers(geo, index: int, residue: str, values: Sequence[float]) -> None:
    if isinstance(geo, SpecGeo):
        raise ValueError(
            "residue '{}' at index {} does not support rotamers: Rotamers "
            "are only supported for standard amino acids".format(
                residue, index
            )
        )
    input_rotamers = getattr(geo, "inputRotamers", None)
    if not callable(input_rotamers):
        raise ValueError(
            "residue '{}' at index {} does not support rotamers".format(
                residue, index
            )
        )
    input_rotamers(values)


def _is_d_residue_key(key: str, catalog=None) -> bool:
    if key in ("ACE", "NME"):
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


def _warn_d_preset(
    sequence: Union[str, Sequence[str]],
    ss_entries: _NormalizedSS,
    catalog=None,
) -> None:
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
        )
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


def _warn_proline(
    sequence: Union[str, Sequence[str]],
    ss_entries: _NormalizedSS,
    catalog=None,
) -> None:
    for residue, entry in zip(sequence, ss_entries):
        is_proline = (
            residue in ("P", "p")
            if isinstance(sequence, str)
            else _key_is_proline(residue, catalog)
        )
        if is_proline and entry in ("a", "la"):
            print(
                "\n=== Warning : Appling Alpha Helix to Proline or D-Proline may "
                "cause coordinates conflicts. Structure Repair or Energy "
                "Minimization may be needed ! ===\n"
            )
            return


def _geometry_for_key(key: str, catalog=None):
    effective_catalog = residue_library if catalog is None else catalog
    if effective_catalog.is_standard_key(key):
        return Geometry.geometry(key)
    return effective_catalog.geometry_for_key(key)


def _build_geometries(
    capped: List[str],
    ss_entries: _NormalizedSS,
    cap: int,
    rotamers: _Rotamers,
    catalog=None,
) -> List[object]:
    n_residues = len(ss_entries)
    offset = 1 if cap in (1, 2) else 0
    geos = []
    for position, residue in enumerate(capped):
        geo = _geometry_for_key(residue, catalog)
        index = position - offset
        if 0 <= index < n_residues:
            entry = ss_entries[index]
            if entry is not None:
                _apply_ss(geo, entry)
            if index in rotamers:
                _apply_rotamers(geo, index, residue, rotamers[index])
        geos.append(geo)
    return geos


def _validate_sequence_keys(sequence: Sequence[str], catalog=None) -> None:
    effective_catalog = residue_library if catalog is None else catalog
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "Peptide sequence element at index {} must be a string "
                "residue key, got {}".format(
                    index, type(key).__name__
                )
            )
        if key in ("ACE", "NME"):
            raise ValueError(
                "ACE and NME are terminal caps and cannot be sequence "
                "residues; use the cap argument instead"
            )
        try:
            effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error


def build_peptide(
    sequence: Union[str, Sequence[str]],
    secondary_structure: Union[str, Sequence] = "l",
    cap: int = 0,
    rotamers: Optional[Dict[int, Sequence[float]]] = None,
    *,
    catalog=None,
) -> Structure:
    """Build a peptide structure from a sequence and return a ``Structure``.

    Parameters
    ----------
    sequence : str or list/tuple of str
        Either a one-letter amino acid sequence (uppercase L, lowercase D),
        or a list/tuple of residue keys. Each item may be a standard
        one-letter key or a library product/alias key such as
        ``"S:phosphorylation"``; when ``catalog`` is supplied, custom keys
        such as ``"custom:MYRES"`` are also accepted. ``ACE``/``NME`` caps are
        controlled by ``cap`` and are rejected as sequence items.
    secondary_structure : str or list/tuple, optional
        Backbone preset applied to the input residues. A string must be one of
        ``"l"`` (keep geometry defaults), ``"a"`` (alpha helix), ``"b"`` (beta
        sheet), ``"la"`` (left-handed helix) or ``"lb"`` (mirror beta sheet).
        A list/tuple must contain one entry per input residue; each entry is
        one of those preset strings or an explicit ``(phi, psi_im1)`` pair of
        numbers. Presets apply only to the residues from ``sequence``; the
        caps are not given preset angles. Following the builder's semantics,
        ``phi`` places a residue's own carbonyl carbon (the first residue's
        ``phi`` is unused because ``initialize_res`` places it), while
        ``psi_im1`` is the preceding residue's psi used to place this
        residue's N (for residues after the first). The last input residue's
        own psi is therefore carried by the NME cap's ``psi_im1`` when the
        peptide ends with NME; without an NME cap it is undefined.
    cap : int, optional
        0: no cap (adds terminal OXT); 1: ACE and NME caps; 2: ACE cap only
        (adds terminal OXT); 3: NME cap only.
    rotamers : dict, optional
        Mapping from 0-based input-residue index to a list/tuple of rotamer
        angles passed to that residue's ``inputRotamers``. Indices refer to
        the uncapped ``sequence``. Residues without rotamer support (for
        example Ala, Gly, Pro and novel library products) raise
        ``ValueError``. Aliases resolve to their equivalent standard residue
        and therefore support rotamers only when that standard residue does.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` residue
        keys in addition to standard and built-in library keys. When omitted,
        only standard residues/caps and the built-in residue library are
        available.

    Notes
    -----
    For capped peptides (``cap`` 1 and 3) the NME cap inherits ``psi_im1``
    from the last input residue's geometry. A default L residue therefore
    keeps the legacy terminal psi (140 degrees), while a default D residue
    now gets its D default (-140 degrees) instead of the legacy L-type +140
    degrees. This is an intentional correction so that capped D peptides
    keep a consistent terminal psi.
    """
    if not isinstance(sequence, (str, list, tuple)):
        raise ValueError(
            "Peptide sequence must be a string or a list/tuple of residue "
            "keys"
        )
    if not sequence:
        raise ValueError("Peptide sequence must not be empty")
    if (
        isinstance(cap, bool)
        or not isinstance(cap, int)
        or cap not in (0, 1, 2, 3)
    ):
        raise ValueError("cap must be one of 0, 1, 2 or 3")
    if isinstance(sequence, (list, tuple)):
        _validate_sequence_keys(sequence, catalog)

    ss_entries = _normalized_ss(secondary_structure, len(sequence))
    rotamer_map = _validate_rotamers(rotamers, len(sequence))

    _warn_d_preset(sequence, ss_entries, catalog)
    _warn_proline(sequence, ss_entries, catalog)

    capped = _capped_sequence(sequence, cap)
    geos = _build_geometries(capped, ss_entries, cap, rotamer_map, catalog)

    # In add_residue() a geometry's psi_im1 is the preceding residue's psi,
    # so the NME cap carries the terminal psi of the last input residue.
    if capped[-1] == "NME":
        geos[-1].psi_im1 = geos[-2].psi_im1

    structure = PeptideBuilder.initialize_res(geos[0])
    for geo in geos[1:]:
        PeptideBuilder.add_residue(structure, geo)

    if cap in (0, 2):
        PeptideBuilder.add_terminal_OXT(structure)

    return structure


def seq2pep(
    sequence: Union[str, Sequence[str]],
    cap: int = 0,
    ss: Union[str, Sequence] = "l",
    *,
    catalog=None,
) -> Tuple[Structure, list]:
    """Convert a sequence into a peptide structure and its capped residue list.

    This keeps the legacy ``(structure, sequence)`` return contract. It calls
    :func:`build_peptide` and returns the capped residue names exactly as the
    builder consumes them. ``sequence`` may be a one-letter string or a
    list/tuple of standard/library residue keys.
    ``catalog`` is forwarded to :func:`build_peptide` for custom residue
    keys.
    """
    structure = build_peptide(
        sequence, secondary_structure=ss, cap=cap, catalog=catalog
    )
    return structure, _capped_sequence(sequence, cap)
