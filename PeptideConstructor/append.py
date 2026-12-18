"""Append residues to the C terminus of an existing peptide structure.

The structure is modified in place with the same peptide-bond geometry used
by :mod:`PeptideConstructor.PeptideBuilder`. Extending a chain re-places the
original terminal residue's carbonyl oxygen so that the new peptide bond is
planar; when the original terminus carries an ``OXT``, that atom is removed
before the append and optionally re-added to the new terminus. Every other
existing atom, residue number, chain and model is left untouched.

No energy minimization or geometry optimization is performed, and missing
atoms are never fabricated.
"""

from typing import Dict, List, Optional, Sequence, Union

from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from . import PeptideBuilder, residue_library
from .Geometry import Geo, geometry
from .api import (
    _apply_rotamers,
    _apply_ss,
    _normalized_ss,
    _validate_rotamers,
    _warn_d_preset,
    _warn_proline,
)
from .validation import THREE_TO_ONE

__all__ = ["append_residue", "append_residues"]

_BACKBONE_ATOMS = ("N", "CA", "C", "O")
_CAP_RESIDUES = ("ACE", "NME")
_VALID_RESIDUE_CODES = frozenset(THREE_TO_ONE.values()) | frozenset(
    code.lower() for code in THREE_TO_ONE.values()
)


def _get_chain(structure: Structure, model_id: int, chain_id: str) -> Chain:
    """Return ``structure[model_id][chain_id]`` with a clear error message."""
    try:
        model = structure[model_id]
    except KeyError as error:
        raise ValueError(
            "Model {} not found in the structure".format(model_id)
        ) from error
    try:
        return model[chain_id]
    except KeyError as error:
        available = [chain.id for chain in model.get_chains()]
        raise ValueError(
            "Chain {!r} not found in model {} (available chains: {})".format(
                chain_id, model_id, available
            )
        ) from error


def _terminal_residue(chain: Chain, chain_id: str) -> Residue:
    """Return the validated C-terminal residue of ``chain``.

    Only standard amino acids carrying the N, CA, C and O atoms can be
    extended; capped, hetero and incomplete terminal residues are rejected.
    """
    if not chain.child_list:
        raise ValueError(
            "Chain {!r} contains no residues to append to".format(chain_id)
        )
    residue = chain.child_list[-1]
    if residue.id[0] != " ":
        raise ValueError(
            "Cannot append to C-terminal residue {} {!r}: only the 20 "
            "standard amino acids can be extended".format(
                residue.get_resname(), residue.id
            )
        )
    name = residue.get_resname().strip()
    if name in _CAP_RESIDUES:
        raise ValueError(
            "Cannot append to a capped C terminus ({}): only the 20 standard "
            "amino acids can be extended".format(name)
        )
    if name not in THREE_TO_ONE:
        raise ValueError(
            "Cannot append to C-terminal residue {}: only the 20 standard "
            "amino acids can be extended".format(name)
        )
    missing = [atom for atom in _BACKBONE_ATOMS if atom not in residue]
    if missing:
        raise ValueError(
            "Cannot append to C-terminal residue {} {}: missing atom(s) "
            "{}".format(name, residue.get_id()[1], ", ".join(missing))
        )
    return residue


def _remove_oxt(residue: Residue) -> bool:
    """Remove ``OXT`` from ``residue`` when present; report whether it was there."""
    if "OXT" not in residue:
        return False
    del residue["OXT"]
    return True


def _validate_new_numbering(
    chain: Chain, terminal: Residue, count: int, chain_id: str
) -> None:
    """Ensure the ``count`` new residue numbers after ``terminal`` are free.

    New residues are numbered consecutively starting at the terminal residue
    number + 1 and always get an empty insertion code. Existing residue
    numbers, including insertion-code variants, are never reused.
    """
    occupied = {residue.get_id()[1] for residue in chain.child_list}
    start = terminal.get_id()[1] + 1
    for offset in range(count):
        number = start + offset
        if number in occupied:
            raise ValueError(
                "Cannot append residue number {}: chain {!r} already uses "
                "that residue number".format(number, chain_id)
            )


def _build_append_geometries(
    sequence: Union[str, Sequence[str]],
    ss_entries: Sequence,
    rotamers: Dict[int, Sequence[float]],
    catalog=None,
) -> List[Geo]:
    """Create one geometry per appended residue without touching a structure.

    ``ss_entries`` and ``rotamers`` are indexed by 0-based position in
    ``sequence``, exactly like :func:`PeptideConstructor.api.build_peptide`.
    """
    geos = []
    for index, residue in enumerate(sequence):
        geo = _resolve_geometry(residue, catalog)
        entry = ss_entries[index]
        if entry is not None:
            _apply_ss(geo, entry)
        if index in rotamers:
            _apply_rotamers(geo, index, residue, rotamers[index])
        geos.append(geo)
    return geos


def _resolve_geometry(key: str, catalog=None) -> Geo:
    effective_catalog = residue_library if catalog is None else catalog
    if effective_catalog.is_standard_key(key):
        return geometry(key)
    return effective_catalog.geometry_for_key(key)


def _validate_append_keys(sequence: Sequence[str], catalog=None) -> None:
    effective_catalog = residue_library if catalog is None else catalog
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "Peptide sequence element at index {} must be a string "
                "residue key, got {}".format(index, type(key).__name__)
            )
        if key in _CAP_RESIDUES:
            raise ValueError(
                "ACE and NME caps cannot be appended as a sequence; use "
                "append_residue() for NME"
            )
        try:
            effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error


def _append_geometries(
    structure: Structure,
    terminal: Residue,
    geos: Sequence[Geo],
    model_id: int,
    chain_id: str,
    preserve_oxt: bool,
) -> None:
    """Append prepared geometries after every validation has passed."""
    had_oxt = _remove_oxt(terminal)
    for geo in geos:
        PeptideBuilder.add_residue(
            structure, geo, model_id=model_id, chain_id=chain_id
        )
    if had_oxt and preserve_oxt:
        PeptideBuilder.add_terminal_OXT(
            structure, model_id=model_id, chain_id=chain_id
        )


def append_residue(
    structure: Structure,
    residue: Union[Geo, str],
    phi: Optional[float] = None,
    psi_im1: Optional[float] = None,
    omega: Optional[float] = None,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    preserve_oxt: bool = True,
    catalog=None,
) -> Structure:
    """Append one residue to the C terminus of a chain.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place.
    residue : Geo or str
        Residue to append, either a geometry object or a residue key string
        (a standard one-letter code, uppercase L / lowercase D, a library
        product/alias key such as ``"S:phosphorylation"``, or a custom
        ``"custom:<ID>"`` key when ``catalog`` is supplied). ``"NME"`` appends
        the ``NME`` C-terminal cap; ``"ACE"`` is rejected.
    phi, psi_im1, omega : float, optional
        Backbone angles overriding the geometry defaults. They are used only
        when ``residue`` is a string; with a :class:`Geo` object they are
        ignored, matching :func:`PeptideBuilder.add_residue`. Angles left as
        ``None`` keep the geometry defaults.
    chain_id : str, optional
        Chain to extend (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    preserve_oxt : bool, optional
        When the original terminal residue has an ``OXT``, remove it before
        appending and add a new ``OXT`` to the new terminus when True
        (default). When False, ``OXT`` is removed and not re-added. When the
        original terminus has no ``OXT``, none is added.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` residue
        keys in addition to standard and built-in library keys. When omitted,
        only standard residues/caps and the built-in residue library are
        available.

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        If the model or chain is missing or empty, if the C-terminal residue
        is not one of the 20 standard amino acids (including ``ACE``/``NME``
        caps, hetero residues, or residues missing N/CA/C/O), if ``residue``
        is ``ACE``, if the next residue number is already used, or if an
        ``OXT`` would have to be preserved on an ``NME`` cap.

    Notes
    -----
    Only the original terminal residue's carbonyl oxygen is recomputed, so
    that the new peptide bond stays planar. All other existing coordinates,
    residue numbers, chains and models are left unchanged.
    """
    chain = _get_chain(structure, model_id, chain_id)
    terminal = _terminal_residue(chain, chain_id)

    if isinstance(residue, Geo):
        geo = residue
    elif isinstance(residue, str):
        geo = _resolve_geometry(residue, catalog)
        if phi is not None:
            geo.phi = phi
        if psi_im1 is not None:
            geo.psi_im1 = psi_im1
        if omega is not None:
            geo.omega = omega
    else:
        raise ValueError("Invalid residue argument:", residue)

    if geo.residue_name == "ACE":
        raise ValueError(
            "ACE is an N-terminal cap and cannot be appended to the C "
            "terminus"
        )
    if "OXT" in terminal and preserve_oxt and geo.residue_name == "NME":
        raise ValueError(
            "Cannot preserve the terminal OXT on an NME cap: pass "
            "preserve_oxt=False to append NME to a terminus that has OXT"
        )
    _validate_new_numbering(chain, terminal, 1, chain_id)

    _append_geometries(
        structure, terminal, [geo], model_id, chain_id, preserve_oxt
    )
    return structure


def append_residues(
    structure: Structure,
    sequence: Union[str, Sequence[str]],
    secondary_structure: Union[str, Sequence] = "l",
    rotamers: Optional[Dict[int, Sequence[float]]] = None,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    preserve_oxt: bool = True,
    catalog=None,
) -> Structure:
    """Append a sequence of residues to the C terminus of a chain.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place.
    sequence : str or list/tuple of str
        One-letter amino acid sequence (uppercase L, lowercase D), or a
        list/tuple of standard and/or library residue keys such as
        ``["A", "S:phosphorylation", "K"]`` (or custom keys such as
        ``"custom:MYRES"`` when ``catalog`` is supplied). ``ACE``/``NME`` caps
        are not added automatically and are rejected as sequence items.
    secondary_structure : str or list/tuple, optional
        Backbone preset applied to the appended residues, with the same
        semantics as :func:`PeptideConstructor.api.build_peptide`: ``"l"``
        keeps the geometry defaults (default), ``"a"``/``"b"``/``"la"``/
        ``"lb"`` apply one preset to every appended residue, and a list/tuple
        must contain one entry per appended residue (a preset string or an
        explicit ``(phi, psi_im1)`` pair).
    rotamers : dict, optional
        Mapping from 0-based index in ``sequence`` to a list/tuple of
        rotamer angles for that appended residue. Residues without rotamer
        support raise ``ValueError``.
    chain_id : str, optional
        Chain to extend (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    preserve_oxt : bool, optional
        When the original terminal residue has an ``OXT``, remove it before
        appending and add a new ``OXT`` to the new terminus when True
        (default). When False, ``OXT`` is removed and not re-added. When the
        original terminus has no ``OXT``, none is added.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` residue
        keys in addition to standard and built-in library keys. When omitted,
        only standard residues/caps and the built-in residue library are
        available.

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        If the model or chain is missing or empty, if the C-terminal residue
        is not one of the 20 standard amino acids (including ``ACE``/``NME``
        caps, hetero residues, residues missing N/CA/C/O, library products or
        custom residues), if ``sequence`` is empty, if a one-letter string
        contains invalid amino-acid codes, if a list/tuple contains an
        unknown key, ``ACE``/``NME`` cap or a custom key not defined in
        ``catalog``, if ``secondary_structure`` or ``rotamers`` is invalid,
        or if any new residue number is already used.

    Notes
    -----
    Only the original terminal residue's carbonyl oxygen is recomputed, so
    that the first new peptide bond stays planar. All other existing
    coordinates, residue numbers, chains and models are left unchanged.
    """
    chain = _get_chain(structure, model_id, chain_id)
    terminal = _terminal_residue(chain, chain_id)

    if not isinstance(sequence, (str, list, tuple)):
        raise ValueError(
            "Peptide sequence must be a string or a list/tuple of residue "
            "keys"
        )
    if not sequence:
        raise ValueError("Peptide sequence must not be empty")
    if isinstance(sequence, str):
        invalid = sorted(
            {
                letter
                for letter in sequence
                if letter not in _VALID_RESIDUE_CODES
            }
        )
        if invalid:
            raise ValueError(
                "Invalid amino acid code(s) in sequence: {}".format(
                    ", ".join(repr(letter) for letter in invalid)
                )
            )
    else:
        _validate_append_keys(sequence, catalog)

    ss_entries = _normalized_ss(secondary_structure, len(sequence))
    rotamer_map = _validate_rotamers(rotamers, len(sequence))

    _warn_d_preset(sequence, ss_entries, catalog)
    _warn_proline(sequence, ss_entries, catalog)

    geos = _build_append_geometries(sequence, ss_entries, rotamer_map, catalog)
    _validate_new_numbering(chain, terminal, len(sequence), chain_id)

    _append_geometries(
        structure, terminal, geos, model_id, chain_id, preserve_oxt
    )
    return structure
