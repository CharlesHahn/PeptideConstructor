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
import math
from collections.abc import Mapping
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

from . import PeptideBuilder, residue_library
from .constants import CAP_RESIDUES
from .io import MAX_COORDINATE_MAGNITUDE
from .modifications import (
    NormalizedSecondaryStructure as _NormalizedSS,
    Rotamers as _Rotamers,
    SECONDARY_STRUCTURE_NAMES as _SECONDARY_STRUCTURES,
    SECONDARY_STRUCTURE_PRESETS as _PRESETS,
    SecondaryStructureEntry as _Entry,
    Stereoisomers as _Stereoisomers,
    apply_rotamers_to_geometry,
    apply_secondary_structure,
    apply_stereoisomer_variant,
    build_residue_geometries,
    normalize_secondary_structure,
    resolve_geometry,
    validate_rotamers,
    validate_stereoisomers_mapping,
    warn_d_preset,
    warn_proline,
)
from .rotamers import (
    expected_rotamer_count as expected_rotamer_count,
    is_finite_real_number as _is_finite_real_number,
    validate_rotamer_mapping,
)

__all__ = [
    "build_multi_chain",
    "build_peptide",
    "expected_rotamer_count",
    "seq2pep",
    "validate_rotamer_mapping",
    "validate_stereoisomers_mapping",
]

# Backward-compatible private aliases: older callers and tests may still
# import these helpers from ``api``; implementations now live in the shared
# :mod:`PeptideConstructor.modifications` module.
_apply_stereoisomer = apply_stereoisomer_variant
_apply_ss = apply_secondary_structure
_apply_rotamers = apply_rotamers_to_geometry
_normalized_ss = normalize_secondary_structure
_validate_rotamers = validate_rotamers
_warn_d_preset = warn_d_preset
_warn_proline = warn_proline
_geometry_for_key = resolve_geometry


def _build_geometries(
    capped: List[str],
    ss_entries: _NormalizedSS,
    cap: int,
    rotamers: _Rotamers,
    catalog=None,
    stereoisomers: Optional[_Stereoisomers] = None,
) -> List[object]:
    """Compatibility wrapper around :func:`build_residue_geometries`."""
    offset = 1 if cap in (1, 2) else 0
    return build_residue_geometries(
        capped,
        ss_entries,
        rotamers,
        catalog=catalog,
        stereoisomers=stereoisomers,
        index_offset=offset,
        modifier_count=len(ss_entries),
    )

_MULTI_CHAIN_KEYS = (
    "chain_id",
    "sequence",
    "secondary_structure",
    "cap",
    "rotamers",
    "stereoisomers",
    "offset",
)
_MULTI_CHAIN_LAYOUTS = ("x", "origin")
_MAX_COORDINATE_TEXT = "{:.0f}".format(MAX_COORDINATE_MAGNITUDE)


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
        if key in CAP_RESIDUES:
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
    stereoisomers: Optional[Dict[int, str]] = None,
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
    stereoisomers : dict, optional
        Mapping from 0-based input-residue index (uncapped sequence, same
        index convention as ``rotamers``) to an exact lowercase variant name
        ``"default"`` or ``"alternate"``. ``"alternate"`` selects the
        generated alternate stereoisomer of an eligible built-in library
        product (for example ``"P:hydroxylation"``, ``"K:fluorination"``,
        ``"M:oxidation"``, ``"M:ethylation"``); ``"default"`` and omitted
        residues keep the default geometry. The alternate geometry is
        materialised before secondary-structure presets and rotamers are
        applied, so both combine with them. Standard residues, caps, aliases,
        custom residues, CCD components and ineligible products (including
        explicit ``"default"`` entries for them) raise ``ValueError`` naming
        the index, residue, variant and reason before the structure is
        built. Variant names are case-sensitive (strict lowercase).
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
    stereoisomer_map = validate_stereoisomers_mapping(
        stereoisomers, sequence, catalog
    )

    _warn_d_preset(sequence, ss_entries, catalog)
    _warn_proline(sequence, ss_entries, catalog)

    capped = _capped_sequence(sequence, cap)
    geos = _build_geometries(
        capped,
        ss_entries,
        cap,
        rotamer_map,
        catalog,
        stereoisomers=stereoisomer_map,
    )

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
    stereoisomers: Optional[Dict[int, str]] = None,
    *,
    rotamers: Optional[Dict[int, Sequence[float]]] = None,
    catalog=None,
) -> Tuple[Structure, list]:
    """Convert a sequence into a peptide structure and its capped residue list.

    This keeps the legacy ``(structure, sequence)`` return contract. It calls
    :func:`build_peptide` and returns the capped residue names exactly as the
    builder consumes them. ``sequence`` may be a one-letter string or a
    list/tuple of standard/library residue keys (custom and CCD keys with
    ``catalog``). ``catalog`` is forwarded to :func:`build_peptide` for
    custom and CCD residue keys. ``stereoisomers`` (optional mapping from
    0-based input-residue index to ``"default"``/``"alternate"``) and
    ``rotamers`` (optional mapping from 0-based input-residue index to
    rotamer angles; keyword-only) are forwarded to :func:`build_peptide`.
    """
    structure = build_peptide(
        sequence,
        secondary_structure=ss,
        cap=cap,
        rotamers=rotamers,
        stereoisomers=stereoisomers,
        catalog=catalog,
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
    if not _is_finite_real_number(spacing):
        raise ValueError(
            "spacing must be a finite real number >= 0 and <= {}, got "
            "{!r}".format(_MAX_COORDINATE_TEXT, spacing)
        )
    value = float(spacing)
    if value < 0.0 or value > MAX_COORDINATE_MAGNITUDE:
        raise ValueError(
            "spacing must be a finite real number >= 0 and <= {}, got "
            "{!r}".format(_MAX_COORDINATE_TEXT, spacing)
        )
    return value


def _validate_models(models) -> int:
    if isinstance(models, bool) or not isinstance(models, int) or models < 1:
        raise ValueError("models must be an integer >= 1")
    return models


def _validate_layout(layout) -> str:
    if not isinstance(layout, str):
        raise ValueError(
            "layout must be 'x' or 'origin', got {}".format(
                type(layout).__name__
            )
        )
    normalized = layout.strip().lower()
    if normalized not in _MULTI_CHAIN_LAYOUTS:
        raise ValueError(
            "layout must be 'x' or 'origin', got {!r}".format(layout)
        )
    return normalized


def _validate_offset(offset, index: int) -> Tuple[float, float, float]:
    if not isinstance(offset, (list, tuple)):
        raise ValueError(
            "chains[{}]['offset'] must be a list or tuple of 3 finite real "
            "numbers [dx, dy, dz], got {}".format(
                index, type(offset).__name__
            )
        )
    if len(offset) != 3:
        raise ValueError(
            "chains[{}]['offset'] must contain exactly 3 finite real numbers "
            "[dx, dy, dz], got length {}".format(index, len(offset))
        )
    values = []
    for axis, value in enumerate(offset):
        if not _is_finite_real_number(value):
            raise ValueError(
                "chains[{}]['offset'][{}] must be a finite real number with "
                "absolute value <= {}, got {!r}".format(
                    index, axis, _MAX_COORDINATE_TEXT, value
                )
            )
        numeric = float(value)
        if abs(numeric) > MAX_COORDINATE_MAGNITUDE:
            raise ValueError(
                "chains[{}]['offset'][{}] must be a finite real number with "
                "absolute value <= {}, got {!r}".format(
                    index, axis, _MAX_COORDINATE_TEXT, value
                )
            )
        values.append(numeric)
    return (values[0], values[1], values[2])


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
        "stereoisomers": entry.get("stereoisomers"),
        "offset": (
            _validate_offset(entry["offset"], index)
            if "offset" in entry
            else None
        ),
    }


def _translate_chain_by_vector(chain: Chain, translation) -> None:
    shift_vector = np.array(translation, dtype=float)
    if not np.any(shift_vector):
        return
    for residue in chain.get_residues():
        for atom in residue.get_atoms():
            atom.set_coord(atom.get_coord() + shift_vector)


def _translate_chain_along_x(chain: Chain, shift: float) -> None:
    _translate_chain_by_vector(chain, (shift, 0.0, 0.0))


def _validate_final_coordinates(structure: Structure) -> None:
    """Validate final atom coordinates after layout/offsets/models."""
    limit_text = _MAX_COORDINATE_TEXT
    for model in structure.get_models():
        model_id = getattr(model, "id", "?")
        for chain in model.get_chains():
            chain_id = getattr(chain, "id", "?")
            for residue in chain.get_residues():
                residue_name = residue.get_resname().strip()
                residue_id = tuple(residue.get_id())
                for atom in residue.get_atoms():
                    atom_name = atom.get_name().strip()
                    raw_coord = atom.get_coord()
                    try:
                        coords = [
                            float(raw_coord[axis]) for axis in range(3)
                        ]
                    except (
                        IndexError,
                        TypeError,
                        ValueError,
                        OverflowError,
                    ) as error:
                        raise ValueError(
                            "Final coordinate bound validation failed for "
                            "chain {!r} model {} residue {!r} (id={!r}) "
                            "atom {!r}: invalid coordinates (safe magnitude "
                            "limit {}); reduce spacing/offset".format(
                                chain_id,
                                model_id,
                                residue_name,
                                residue_id,
                                atom_name,
                                limit_text,
                            )
                        ) from error
                    for axis_name, value in zip(("x", "y", "z"), coords):
                        if not math.isfinite(value):
                            raise ValueError(
                                "Final coordinate bound validation failed "
                                "for chain {!r} model {} residue {!r} "
                                "(id={!r}) atom {!r}: coordinate {}={!r} is "
                                "not finite (safe magnitude limit {}); "
                                "reduce spacing/offset".format(
                                    chain_id,
                                    model_id,
                                    residue_name,
                                    residue_id,
                                    atom_name,
                                    axis_name,
                                    value,
                                    limit_text,
                                )
                            )
                        if abs(value) > MAX_COORDINATE_MAGNITUDE:
                            raise ValueError(
                                "Final coordinate bound exceeded for chain "
                                "{!r} model {} residue {!r} (id={!r}) atom "
                                "{!r}: coordinate {}={!r} exceeds the safe "
                                "magnitude limit {} "
                                "(MAX_COORDINATE_MAGNITUDE); reduce "
                                "spacing/offset".format(
                                    chain_id,
                                    model_id,
                                    residue_name,
                                    residue_id,
                                    atom_name,
                                    axis_name,
                                    value,
                                    limit_text,
                                )
                            )


def build_multi_chain(
    chains,
    *,
    catalog=None,
    spacing: float = 10.0,
    models: int = 1,
    layout: str = "x",
) -> Structure:
    """Build a multi-chain (and optionally multi-model) peptide structure.

    Parameters
    ----------
    chains : list or tuple of dict
        Non-empty sequence of chain mappings. Each mapping must contain
        ``chain_id`` (unique one-character non-whitespace printable ASCII
        string suitable for a PDB chain ID) and ``sequence`` (any sequence
        value accepted by :func:`build_peptide`), and may optionally contain
        ``secondary_structure``, ``cap``, ``rotamers``, ``stereoisomers`` and
        ``offset``. The optional ``stereoisomers`` mapping uses the same
        0-based uncapped-index and ``"default"``/``"alternate"`` variant
        convention as :func:`build_peptide`. ``secondary_structure``,
        ``cap``, ``rotamers`` and ``stereoisomers`` are validated and applied
        by :func:`build_peptide` for that chain. ``offset`` is an
        optional ``[dx, dy, dz]`` list/tuple of three finite real numbers
        (booleans are rejected; each component must have absolute value at
        most ``MAX_COORDINATE_MAGNITUDE`` = 1000000.0) added to every atom
        of that chain after the selected layout placement; offset
        translations do not affect the auto-packing positions computed for
        later chains. Unknown keys,
        duplicate chain IDs, empty input and invalid types raise
        ``ValueError``.
    catalog : ResidueCatalog, optional
        Forwarded to :func:`build_peptide` for every chain.
    spacing : float, optional
        Finite real gap in Angstrom along +x between consecutive chains
        (default 10.0, must be >= 0 and <=
        ``MAX_COORDINATE_MAGNITUDE`` = 1000000.0). Used only by the
        ``"x"`` layout. Chain
        0 keeps its built coordinates (before any per-chain ``offset``).
        Each subsequent chain is translated along +x only (y and z unchanged)
        so that its minimum atom x coordinate equals the previous chain's
        maximum atom x coordinate plus ``spacing`` (computed before applying
        any per-chain ``offset``). With ``spacing=0`` consecutive chain
        bounding boxes touch in x without a gap. The value must still be a
        finite real number >= 0 for all layouts even though the
        ``"origin"`` layout ignores it.
    models : int, optional
        Number of models to create (default 1, must be an integer >= 1).
        Every model contains a deep-copied set of the laid-out chains in the
        same chain order with model IDs ``0 .. models-1``. Coordinates of the
        copies are independent between models. The Bio.PDB ``serial_num`` of
        model ``i`` is set to ``i + 1`` so multi-model mmCIF output round-trips
        through Biopython's ``MMCIFIO``/``MMCIFParser``.
    layout : str, optional
        Chain placement mode (default ``"x"``). ``"x"`` is the original
        auto-packing layout described under ``spacing``. ``"origin"`` builds
        every chain independently at its built coordinates without any auto
        translation; chains may overlap at the origin. Per-chain ``offset``
        values are applied after either layout mode. Matching is
        case-insensitive and ignores surrounding whitespace; any other value
        raises ``ValueError``.

    Returns
    -------
    Bio.PDB.Structure.Structure
        Structure whose models 0..models-1 contain the built chains. Chain
        order and chain IDs follow the input order. Input mappings and
        sequences are never mutated.

    Notes
    -----
    The individual input bounds on ``spacing`` and ``offset`` (each at most
    ``MAX_COORDINATE_MAGNITUDE`` in magnitude) do not guarantee that the
    resulting atom coordinates stay within that bound, because built residue
    coordinates and multiple chain placements are added to them. After the
    chains are laid out, offsets applied and all models constructed, every
    atom coordinate is validated: each coordinate must be finite and have
    absolute value at most ``MAX_COORDINATE_MAGNITUDE`` (1000000.0).
    Violations raise a ``ValueError`` naming the chain, model, residue, atom,
    coordinate and limit before any output is written; for example,
    ``spacing=1000000`` with two chains or an ``offset`` near ``+-1000000``
    can exceed the bound even though each input value is individually valid.
    """
    if not isinstance(chains, (list, tuple)):
        raise ValueError(
            "chains must be a non-empty list or tuple of chain mappings"
        )
    if not chains:
        raise ValueError("chains must contain at least one chain mapping")
    spacing_value = _validate_spacing(spacing)
    model_count = _validate_models(models)
    layout_value = _validate_layout(layout)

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
                stereoisomers=spec["stereoisomers"],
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
        if layout_value == "x":
            if index == 0:
                shift = 0.0
            else:
                shift = previous_max_x + spacing_value - min(x_coordinates)
            x_coordinates = [value + shift for value in x_coordinates]
            previous_max_x = max(x_coordinates)
            translation = np.array([shift, 0.0, 0.0], dtype=float)
        else:
            translation = np.zeros(3, dtype=float)
        if spec["offset"] is not None:
            translation = translation + np.array(
                spec["offset"], dtype=float
            )
        _translate_chain_by_vector(chain, translation)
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
    _validate_final_coordinates(structure)
    return structure
