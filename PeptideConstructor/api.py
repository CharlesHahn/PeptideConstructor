"""High-level peptide building API.

This module is the single place that converts a one-letter peptide sequence
(or a list/tuple of standard, library, custom or CCD residue keys),
optionally capped, into a Bio.PDB structure with secondary-structure presets
and per-residue rotamers. It is shared by the Python package and the command
line interface.
It also provides :func:`build_multi_chain` for building several independent
chains (and optional multiple models) into one structure.
"""

import copy
from collections.abc import Mapping
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

from . import Geometry, PeptideBuilder, residue_library
from . import rotamers as rotamer_support
from .rotamers import (
    _validate_rotamer_shape,
    expected_rotamer_count as expected_rotamer_count,
    is_finite_real_number as _is_finite_real_number,
    validate_rotamer_mapping,
)

_PRESETS = {
    "a": (-60.0, -50.0),
    "la": (60.0, 50.0),
    "b": (-140.0, 130.0),
    "lb": (140.0, -130.0),
}

_SECONDARY_STRUCTURES = ("l", "a", "b", "la", "lb")
_MULTI_CHAIN_KEYS = (
    "chain_id",
    "sequence",
    "secondary_structure",
    "cap",
    "rotamers",
)

# A per-residue entry is either a preset name, "l" (keep the geometry
# default), or an explicit (phi, psi_im1) pair.
_Entry = Union[str, Tuple[float, float]]
_NormalizedSS = List[Optional[_Entry]]
_Rotamers = Dict[int, Sequence[float]]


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


def _validate_rotamers(
    rotamers,
    length: int,
    sequence=None,
    catalog=None,
) -> _Rotamers:
    """Validate and normalize rotamers before building or appending.

    When ``sequence`` is supplied, each mapped residue is checked for rotamer
    support and its expected angle count using ``catalog`` (or the built-in
    residue library when ``catalog`` is None).
    """
    if rotamers is None:
        return {}
    if sequence is None:
        return _validate_rotamer_shape(rotamers, length)
    return validate_rotamer_mapping(rotamers, sequence, catalog)


def _apply_ss(geo, entry: _Entry) -> None:
    if isinstance(entry, str):
        phi, psi_im1 = _PRESETS[entry]
    else:
        phi, psi_im1 = entry
    geo.phi = phi
    geo.psi_im1 = psi_im1


def _apply_rotamers(
    geo,
    index: int,
    residue: str,
    values: Sequence[float],
    *,
    catalog=None,
) -> None:
    rotamer_support.apply_rotamers(
        geo, values, residue=residue, index=index
    )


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
                _apply_rotamers(
                    geo, index, residue, rotamers[index], catalog=catalog
                )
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
        such as ``"custom:MYRES"`` and catalog-backed CCD keys such as
        ``"ccd:SEP"`` are also accepted. ``ACE``/``NME`` caps are controlled
        by ``cap`` and are rejected as sequence items.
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
        angles. Indices refer to the uncapped ``sequence``. Standard residues
        with rotamer support use their geometry's ``inputRotamers`` method.
        Novel library products and custom residues (when ``catalog`` is
        supplied) remap their parent standard residue's rotamer dihedrals onto
        their side-chain atom specification when the required parent atom
        placements are present; otherwise ``ValueError`` is raised. Aliases
        resolve to their equivalent standard residue and use its rotamers.
        Residues without rotamer support (for example Ala, Gly, Pro and
        ACE/NME), wrong angle counts, non-finite or non-numeric angles,
        out-of-range indices and unsupported modified geometries raise
        ``ValueError`` before any structure is built.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` and
        catalog-backed CCD ``"ccd:<ID>"`` residue keys (and resolved CCD PDB
        names) in addition to standard and built-in library keys. When
        omitted, only standard residues/caps and the built-in residue library
        are available.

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
    rotamer_map = _validate_rotamers(
        rotamers, len(sequence), sequence, catalog
    )

    _warn_d_preset(sequence, ss_entries, catalog)
    _warn_proline(sequence, ss_entries, catalog)

    capped = _capped_sequence(sequence, cap)
    geos = _build_geometries(capped, ss_entries, cap, rotamer_map, catalog)

    # In add_residue() a geometry's psi_im1 is the preceding residue's psi,
    # so the NME cap carries the terminal psi of the last input residue.
    if capped[-1] == "NME":
        geos[-1].psi_im1 = geos[-2].psi_im1

    structure = PeptideBuilder.initialize_res(geos[0], catalog=catalog)
    for geo in geos[1:]:
        PeptideBuilder.add_residue(structure, geo, catalog=catalog)

    if cap in (0, 2):
        PeptideBuilder.add_terminal_OXT(structure, catalog=catalog)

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
    list/tuple of standard/library residue keys (custom and CCD keys with
    ``catalog``). ``catalog`` is forwarded to :func:`build_peptide` for
    custom and CCD residue keys.
    """
    structure = build_peptide(
        sequence, secondary_structure=ss, cap=cap, catalog=catalog
    )
    return structure, _capped_sequence(sequence, cap)


def _validate_chain_id(value, index: int) -> str:
    if not isinstance(value, str):
        raise ValueError(
            "chains[{}]['chain_id'] must be a one-character string, got "
            "{}".format(index, type(value).__name__)
        )
    if (
        len(value) != 1
        or value.isspace()
        or not value.isprintable()
        or ord(value) > 127
    ):
        raise ValueError(
            "chains[{}]['chain_id'] must be a single non-whitespace "
            "printable ASCII character suitable for a PDB chain ID, got "
            "{!r}".format(index, value)
        )
    return value


def _validate_spacing(spacing) -> float:
    if not _is_finite_real_number(spacing) or float(spacing) < 0.0:
        raise ValueError("spacing must be a finite real number >= 0")
    return float(spacing)


def _validate_models(models) -> int:
    if isinstance(models, bool) or not isinstance(models, int) or models < 1:
        raise ValueError("models must be an integer >= 1")
    return models


def _validate_multi_chain_entry(entry, index: int, seen_ids: set) -> dict:
    if not isinstance(entry, Mapping):
        raise ValueError(
            "chains[{}] must be a mapping with chain_id and sequence keys, "
            "got {}".format(index, type(entry).__name__)
        )
    unknown = [key for key in entry.keys() if key not in _MULTI_CHAIN_KEYS]
    if unknown:
        raise ValueError(
            "chains[{}] has unknown key(s): {}; allowed keys: {}".format(
                index,
                ", ".join(repr(key) for key in unknown),
                ", ".join(_MULTI_CHAIN_KEYS),
            )
        )
    if "chain_id" not in entry:
        raise ValueError(
            "chains[{}] is missing required key 'chain_id'".format(index)
        )
    chain_id = _validate_chain_id(entry["chain_id"], index)
    if chain_id in seen_ids:
        raise ValueError(
            "Duplicate chain_id {!r} in chains at index {}".format(
                chain_id, index
            )
        )
    if "sequence" not in entry:
        raise ValueError(
            "chains[{}] is missing required key 'sequence'".format(index)
        )
    cap = entry.get("cap", 0)
    if (
        isinstance(cap, bool)
        or not isinstance(cap, int)
        or cap not in (0, 1, 2, 3)
    ):
        raise ValueError(
            "chains[{}]['cap'] must be one of 0, 1, 2 or 3, got {!r}".format(
                index, cap
            )
        )
    return {
        "chain_id": chain_id,
        "sequence": entry["sequence"],
        "secondary_structure": entry.get("secondary_structure", "l"),
        "cap": cap,
        "rotamers": entry.get("rotamers"),
    }


def _translate_chain_along_x(chain: Chain, shift: float) -> None:
    shift_vector = np.array([shift, 0.0, 0.0], dtype=float)
    for residue in chain.get_residues():
        for atom in residue.get_atoms():
            atom.set_coord(atom.get_coord() + shift_vector)


def build_multi_chain(
    chains,
    *,
    catalog=None,
    spacing: float = 10.0,
    models: int = 1,
) -> Structure:
    """Build a multi-chain (and optionally multi-model) peptide structure.

    Parameters
    ----------
    chains : list or tuple of dict
        Non-empty sequence of chain mappings. Each mapping must contain
        ``chain_id`` (unique one-character non-whitespace printable ASCII
        string suitable for a PDB chain ID) and ``sequence`` (any sequence
        value accepted by :func:`build_peptide`), and may optionally contain
        ``secondary_structure``, ``cap`` and ``rotamers``, validated and
        applied by :func:`build_peptide` for that chain. Unknown keys,
        duplicate chain IDs, empty input and invalid types raise
        ``ValueError``.
    catalog : ResidueCatalog, optional
        Forwarded to :func:`build_peptide` for every chain.
    spacing : float, optional
        Finite real gap in Angstrom along +x between consecutive chains
        (default 10.0, must be >= 0). Chain 0 keeps its built coordinates.
        Each subsequent chain is translated along +x only (y and z unchanged)
        so that its minimum atom x coordinate equals the previous chain's
        maximum atom x coordinate plus ``spacing``. With ``spacing=0``
        consecutive chain bounding boxes touch in x without a gap.
    models : int, optional
        Number of models to create (default 1, must be an integer >= 1).
        Every model contains a deep-copied set of the laid-out chains in the
        same chain order with model IDs ``0 .. models-1``. Coordinates of the
        copies are independent between models. The Bio.PDB ``serial_num`` of
        model ``i`` is set to ``i + 1`` so multi-model mmCIF output round-trips
        through Biopython's ``MMCIFIO``/``MMCIFParser``.

    Returns
    -------
    Bio.PDB.Structure.Structure
        Structure whose models 0..models-1 contain the built chains. Chain
        order and chain IDs follow the input order. Input mappings and
        sequences are never mutated.
    """
    if not isinstance(chains, (list, tuple)):
        raise ValueError(
            "chains must be a non-empty list or tuple of chain mappings"
        )
    if not chains:
        raise ValueError("chains must contain at least one chain mapping")
    spacing_value = _validate_spacing(spacing)
    model_count = _validate_models(models)

    specs = []
    seen_ids = set()
    for index, entry in enumerate(chains):
        spec = _validate_multi_chain_entry(entry, index, seen_ids)
        seen_ids.add(spec["chain_id"])
        specs.append(spec)

    laid_out_chains = []
    previous_max_x = None
    for index, spec in enumerate(specs):
        try:
            chain_structure = build_peptide(
                spec["sequence"],
                secondary_structure=spec["secondary_structure"],
                cap=spec["cap"],
                rotamers=spec["rotamers"],
                catalog=catalog,
            )
        except ValueError as error:
            raise ValueError(
                "Invalid chain at index {} (chain_id={!r}): {}".format(
                    index, spec["chain_id"], error
                )
            ) from error
        chain = chain_structure[0]["A"]
        chain.id = spec["chain_id"]
        chain.parent = None
        x_coordinates = [
            float(atom.coord[0])
            for residue in chain.get_residues()
            for atom in residue.get_atoms()
        ]
        if not x_coordinates:
            raise ValueError(
                "Chain {!r} was built without atoms".format(spec["chain_id"])
            )
        if index == 0:
            shift = 0.0
        else:
            shift = previous_max_x + spacing_value - min(x_coordinates)
        if shift != 0.0:
            _translate_chain_along_x(chain, shift)
        x_coordinates = [value + shift for value in x_coordinates]
        previous_max_x = max(x_coordinates)
        laid_out_chains.append(chain)

    structure = Structure("X")
    for model_index in range(model_count):
        # Model IDs stay 0 .. models-1; serial_num is 1-based so Biopython's
        # MMCIFIO (which keys multi-model mmCIF on serial_num) round-trips
        # multiple models without colliding into one model.
        model = Model(model_index, serial_num=model_index + 1)
        for chain in laid_out_chains:
            model.add(copy.deepcopy(chain))
        structure.add(model)
    return structure
