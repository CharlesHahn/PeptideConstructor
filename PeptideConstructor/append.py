"""Extend an existing peptide structure at its C or N terminus.

The structure is modified in place with the same peptide-bond geometry used
by :mod:`PeptideConstructor.PeptideBuilder`. Extending a chain re-places the
original C-terminal residue's carbonyl oxygen so that the new peptide bond is
planar; when the original C terminus carries an ``OXT``, that atom is removed
before the append and optionally re-added to the new terminus. Every other
existing atom, residue number, chain and model is left untouched.

For N-terminal extension the new residues are prepended before the existing
N terminus while keeping every atom, residue number, chain and model of the
existing chain unchanged (including any C-terminal ``OXT``). The new prefix
backbone is placed backwards from the existing first residue's fixed
``N``/``CA``/``C`` atoms using the standard peptide-bond constants and
geometry defaults (see :func:`append_residues`).

No energy minimization or geometry optimization is performed, and missing
atoms are never fabricated.
"""

from typing import Dict, List, Optional, Sequence, Union

import numpy as np
from Bio.PDB.Atom import Atom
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
from .residue_spec import SpecGeo
from .validation import THREE_TO_ONE

__all__ = ["append_residue", "append_residues"]

_BACKBONE_ATOMS = ("N", "CA", "C", "O")
_CAP_RESIDUES = ("ACE", "NME")
_VALID_RESIDUE_CODES = frozenset(THREE_TO_ONE.values()) | frozenset(
    code.lower() for code in THREE_TO_ONE.values()
)
_VALID_TERMINI = ("C", "N")


def _normalize_terminus(terminus) -> str:
    if not isinstance(terminus, str):
        raise ValueError(
            "terminus must be 'C' or 'N', got {}".format(
                type(terminus).__name__
            )
        )
    normalized = terminus.strip().upper()
    if normalized not in _VALID_TERMINI:
        raise ValueError(
            "terminus must be 'C' or 'N', got {!r}".format(terminus)
        )
    return normalized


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


def _n_terminal_residue(chain: Chain, chain_id: str) -> Residue:
    """Return the validated N-terminal residue of ``chain``.

    Only standard amino acids carrying the N, CA, C and O atoms can be
    prepended to; capped, hetero and incomplete terminal residues are
    rejected.
    """
    if not chain.child_list:
        raise ValueError(
            "Chain {!r} contains no residues to prepend to".format(chain_id)
        )
    residue = chain.child_list[0]
    if residue.id[0] != " ":
        raise ValueError(
            "Cannot prepend to N-terminal residue {} {!r}: only the 20 "
            "standard amino acids can be extended".format(
                residue.get_resname(), residue.id
            )
        )
    name = residue.get_resname().strip()
    if name in _CAP_RESIDUES:
        raise ValueError(
            "Cannot prepend to a capped N terminus ({}): only the 20 "
            "standard amino acids can be extended".format(name)
        )
    if name not in THREE_TO_ONE:
        raise ValueError(
            "Cannot prepend to N-terminal residue {}: only the 20 standard "
            "amino acids can be extended".format(name)
        )
    missing = [atom for atom in _BACKBONE_ATOMS if atom not in residue]
    if missing:
        raise ValueError(
            "Cannot prepend to N-terminal residue {} {}: missing atom(s) "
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


def _validate_prepend_numbering(
    chain: Chain, first: Residue, count: int, chain_id: str
):
    """Reserve consecutive numbers before the first residue.

    New N-terminal residues are numbered consecutively ending just before
    the existing first residue number, with empty insertion codes. Existing
    residue IDs are never changed. Returns the list of new residue numbers in
    final sequence order (the first new residue gets the smallest number).
    """
    first_number = first.get_id()[1]
    if not isinstance(first_number, int):
        raise ValueError(
            "Cannot prepend to chain {!r}: first residue {!r} has a "
            "non-integer residue number".format(chain_id, first.get_id())
        )
    occupied = {residue.get_id()[1] for residue in chain.child_list}
    numbers = [first_number - count + offset for offset in range(count)]
    for number in numbers:
        if number in occupied:
            raise ValueError(
                "Cannot prepend residue number {}: chain {!r} already uses "
                "that residue number".format(number, chain_id)
            )
    return numbers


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
            _apply_rotamers(
                geo, index, residue, rotamers[index], catalog=catalog
            )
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


def _validate_prepend_keys(sequence: Sequence[str], catalog=None) -> None:
    effective_catalog = residue_library if catalog is None else catalog
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "Peptide sequence element at index {} must be a string "
                "residue key, got {}".format(index, type(key).__name__)
            )
        if key in _CAP_RESIDUES:
            raise ValueError(
                "ACE and NME caps cannot be prepended as a sequence"
            )
        try:
            effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error


def _validate_append_sequence(
    sequence: Union[str, Sequence[str]], catalog, terminus: str
) -> None:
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
    elif terminus == "N":
        _validate_prepend_keys(sequence, catalog)
    else:
        _validate_append_keys(sequence, catalog)


def _append_geometries(
    structure: Structure,
    terminal: Residue,
    geos: Sequence[Geo],
    model_id: int,
    chain_id: str,
    preserve_oxt: bool,
    *,
    catalog=None,
) -> None:
    """Append prepared geometries after every validation has passed."""
    had_oxt = _remove_oxt(terminal)
    for geo in geos:
        PeptideBuilder.add_residue(
            structure,
            geo,
            model_id=model_id,
            chain_id=chain_id,
            catalog=catalog,
        )
    if had_oxt and preserve_oxt:
        PeptideBuilder.add_terminal_OXT(
            structure,
            model_id=model_id,
            chain_id=chain_id,
            catalog=catalog,
        )


def _backbone_atom(name: str, coord) -> Atom:
    array = np.asarray(coord, dtype=float)
    if array.shape != (3,) or not np.isfinite(array).all():
        raise ValueError(
            "Could not place prepended residue: non-finite {} "
            "coordinates".format(name)
        )
    if name == "N":
        element = "N"
    elif name == "O":
        element = "O"
    else:
        element = "C"
    return Atom(
        name, array, 0.0, 1.0, " ", " " + name, 0, element
    )


def _place_prepend_residue(
    geo: Geo,
    next_geo: Geo,
    next_N: Atom,
    next_CA: Atom,
    next_C: Atom,
    seg_id: int,
):
    """Place one residue immediately before an already placed residue.

    This is the exact inverse of the forward builder placement in
    :func:`PeptideBuilder.add_residue_from_geo`: the next residue's fixed
    ``N``/``CA``/``C`` frame and geometry define the new residue's peptide
    bond and peptide-plane placement, and the new residue's geometry defines
    its own internal backbone and carbonyl geometry. Existing atoms are only
    read, never moved.
    """
    C_coord = PeptideBuilder.calculateCoordinates(
        next_C,
        next_CA,
        next_N,
        next_geo.peptide_bond,
        next_geo.C_N_CA_angle,
        next_geo.phi,
    )
    C_atom = _backbone_atom("C", C_coord)
    CA_coord = PeptideBuilder.calculateCoordinates(
        next_CA,
        next_N,
        C_atom,
        geo.CA_C_length,
        next_geo.CA_C_N_angle,
        next_geo.omega,
    )
    CA_atom = _backbone_atom("CA", CA_coord)
    N_coord = PeptideBuilder.calculateCoordinates(
        next_N,
        C_atom,
        CA_atom,
        geo.CA_N_length,
        geo.N_CA_C_angle,
        next_geo.psi_im1,
    )
    N_atom = _backbone_atom("N", N_coord)
    # Side-chain AtomSpecs are defined relative to the same local geometry
    # that initialize_res uses (including N_CA_C_O_diangle for O), so exploit
    # that local O while building the residue; the final carbonyl O position
    # is set below and validation-relevant side-chain references are updated
    # by the builder helper afterwards.
    O_local_coord = PeptideBuilder.calculateCoordinates(
        N_atom,
        CA_atom,
        C_atom,
        geo.C_O_length,
        geo.CA_C_O_angle,
        geo.N_CA_C_O_diangle,
    )
    O_atom = _backbone_atom("O", O_local_coord)
    try:
        residue = PeptideBuilder.make_res_of_type(
            seg_id, N_atom, CA_atom, C_atom, O_atom, geo
        )
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Could not build prepended residue: {}".format(error)
        ) from error
    O_final_coord = PeptideBuilder.calculateCoordinates(
        next_N,
        CA_atom,
        C_atom,
        geo.C_O_length,
        geo.CA_C_O_angle,
        180.0,
    )
    O_final_array = np.asarray(O_final_coord, dtype=float)
    if O_final_array.shape != (3,) or not np.isfinite(O_final_array).all():
        raise ValueError(
            "Could not place prepended residue: non-finite O coordinates"
        )
    residue["O"].set_coord(O_final_array)
    if isinstance(geo, SpecGeo):
        PeptideBuilder._recompute_o_dependent_sidechain(residue, geo.spec)
    return residue, N_atom, CA_atom, C_atom


def _prepend_geometries(
    chain: Chain,
    first: Residue,
    geos: Sequence[Geo],
    chain_id: str,
) -> None:
    """Prepend prepared geometries before ``first`` after validation."""
    numbers = _validate_prepend_numbering(chain, first, len(geos), chain_id)
    old_name = first.get_resname().strip()
    next_geo = geometry(THREE_TO_ONE[old_name])
    next_N = first["N"]
    next_CA = first["CA"]
    next_C = first["C"]
    placed = [None] * len(geos)
    for offset in range(len(geos) - 1, -1, -1):
        geo = geos[offset]
        residue, N_atom, CA_atom, C_atom = _place_prepend_residue(
            geo,
            next_geo,
            next_N,
            next_CA,
            next_C,
            numbers[offset],
        )
        placed[offset] = residue
        next_geo = geo
        next_N, next_CA, next_C = N_atom, CA_atom, C_atom
    for position, residue in enumerate(placed):
        chain.insert(position, residue)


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
    terminus: str = "C",
) -> Structure:
    """Append one residue to the C or N terminus of a chain.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place.
    residue : Geo or str
        Residue to add, either a geometry object or a residue key string
        (a standard one-letter code, uppercase L / lowercase D, a library
        product/alias key such as ``"S:phosphorylation"``, or a custom
        ``"custom:<ID>"`` key when ``catalog`` is supplied; catalog-backed
        CCD keys are supported the same way). For the C terminus, ``"NME"``
        appends the ``NME`` C-terminal cap and ``"ACE"`` is rejected. For the
        N terminus, both ``ACE`` and ``NME`` caps are rejected; new residues
        must be standard, library, custom or catalog-backed residues.
    phi, psi_im1, omega : float, optional
        Backbone angles overriding the geometry defaults. They are used only
        when ``residue`` is a string; with a :class:`Geo` object they are
        ignored, matching :func:`PeptideBuilder.add_residue`. Angles left as
        ``None`` keep the geometry defaults. With ``terminus="N"`` the new
        residue becomes the first residue, so its own ``phi``/``psi_im1``/
        ``omega`` geometry fields are not used for the interface to the
        existing chain; that interface follows the existing first residue's
        standard geometry defaults (see :func:`append_residues`).
    chain_id : str, optional
        Chain to extend (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    preserve_oxt : bool, optional
        When the original terminal residue has an ``OXT``, remove it before
        appending and add a new ``OXT`` to the new terminus when True
        (default). When False, ``OXT`` is removed and not re-added. When the
        original terminus has no ``OXT``, none is added. This option only
        affects C-terminal extension; with ``terminus="N"`` no ``OXT`` atom
        is added, removed or moved.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` and
        catalog-backed CCD ``"ccd:<ID>"`` residue keys (and resolved CCD PDB
        names) in addition to standard and built-in library keys. When
        omitted, only standard residues/caps and the built-in residue library
        are available. The catalog is also forwarded to the builder helpers so
        catalog-backed PDB residue names (for example after a PDB reload) are
        recognized consistently.
    terminus : str, optional
        ``"C"`` (default) appends after the current C terminus; ``"N"``
        prepends before the current N terminus. Case-insensitive
        (``"c"``/``"n"`` accepted).

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        If ``terminus`` is not ``"C"``/``"N"``, if the model or chain is
        missing or empty, if the C-terminal residue (for ``terminus="C"``) or
        N-terminal residue (for ``terminus="N"``) is not one of the 20
        standard amino acids (including ``ACE``/``NME`` caps, hetero
        residues, or residues missing N/CA/C/O), if ``residue`` is not
        allowed for the requested terminus, if the next/prepend residue
        number is already used, or if an ``OXT`` would have to be preserved
        on an ``NME`` cap.

    Notes
    -----
    For the C terminus only the original terminal residue's carbonyl oxygen
    is recomputed, so that the new peptide bond stays planar (side-chain
    atoms of a spec residue whose bond/angle spec geometry references that
    oxygen are re-placed from the updated oxygen so their spec geometry
    stays consistent; atoms that reference oxygen only as a dihedral
    reference keep their placed coordinates so CCD-derived side-chain
    chirality is preserved). All other existing coordinates, residue
    numbers, chains and models are left unchanged.

    For the N terminus every existing atom coordinate, residue number,
    chain and model — including any C-terminal ``OXT`` — is left unchanged.
    The new residue is numbered one less than the existing first residue
    number with an empty insertion code; if that number is already used in
    the chain, ``ValueError`` is raised before any change. The structure
    header is not modified by this function.
    """
    terminus_value = _normalize_terminus(terminus)
    chain = _get_chain(structure, model_id, chain_id)
    if terminus_value == "N":
        first = _n_terminal_residue(chain, chain_id)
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
        if geo.residue_name in _CAP_RESIDUES:
            raise ValueError(
                "{} cap cannot be prepended to the N terminus".format(
                    geo.residue_name
                )
            )
        _prepend_geometries(chain, first, [geo], chain_id)
        return structure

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
        structure,
        terminal,
        [geo],
        model_id,
        chain_id,
        preserve_oxt,
        catalog=catalog,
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
    terminus: str = "C",
) -> Structure:
    """Append a sequence of residues to the C or N terminus of a chain.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place.
    sequence : str or list/tuple of str
        One-letter amino acid sequence (uppercase L, lowercase D), or a
        list/tuple of standard and/or library residue keys such as
        ``["A", "S:phosphorylation", "K"]`` (or custom keys such as
        ``"custom:MYRES"``, or catalog-backed CCD keys, when ``catalog`` is
        supplied). ``ACE``/``NME`` caps are not added automatically and are
        rejected as sequence items.
    secondary_structure : str or list/tuple, optional
        Backbone preset applied to the added residues, with the same
        semantics as :func:`PeptideConstructor.api.build_peptide`: ``"l"``
        keeps the geometry defaults (default), ``"a"``/``"b"``/``"la"``/
        ``"lb"`` apply one preset to every added residue, and a list/tuple
        must contain one entry per added residue (a preset string or an
        explicit ``(phi, psi_im1)`` pair).
    rotamers : dict, optional
        Mapping from 0-based index in ``sequence`` to a list/tuple of
        rotamer angles for that added residue. Novel library products and
        custom residues (when ``catalog`` is supplied) remap their parent
        standard residue's rotamer dihedrals when supported. Residues without
        rotamer support or with the wrong angle count raise ``ValueError``
        before the structure is modified.
    chain_id : str, optional
        Chain to extend (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    preserve_oxt : bool, optional
        When the original terminal residue has an ``OXT``, remove it before
        appending and add a new ``OXT`` to the new terminus when True
        (default). When False, ``OXT`` is removed and not re-added. When the
        original terminus has no ``OXT``, none is added. This option only
        affects C-terminal extension; with ``terminus="N"`` no ``OXT`` atom
        is added, removed or moved.
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` and
        catalog-backed CCD ``"ccd:<ID>"`` residue keys (and resolved CCD PDB
        names) in addition to standard and built-in library keys. When
        omitted, only standard residues/caps and the built-in residue library
        are available. The catalog is also forwarded to the builder helpers so
        catalog-backed PDB residue names (for example after a PDB reload) are
        recognized consistently.
    terminus : str, optional
        ``"C"`` (default) appends the sequence after the current C terminus;
        ``"N"`` prepends it before the current N terminus, so
        ``append_residues(structure, "AG", terminus="N")`` produces the order
        ``A-G-original``. Case-insensitive (``"c"``/``"n"`` accepted).

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        If ``terminus`` is not ``"C"``/``"N"``, if the model or chain is
        missing or empty, if the C-terminal residue (for ``terminus="C"``) or
        N-terminal residue (for ``terminus="N"``) is not one of the 20
        standard amino acids (including ``ACE``/``NME`` caps, hetero
        residues, residues missing N/CA/C/O, library products, custom or
        CCD residues), if ``sequence`` is empty, if a one-letter string
        contains invalid amino-acid codes, if a list/tuple contains an
        unknown key, ``ACE``/``NME`` cap or a custom/CCD key not defined or
        resolved in ``catalog``, if
        ``secondary_structure`` or ``rotamers`` is invalid, or if any new
        residue number is already used.

    Notes
    -----
    For ``terminus="C"`` only the original terminal residue's carbonyl
    oxygen is recomputed, so that the first new peptide bond stays planar
    (side-chain atoms of a spec residue whose bond/angle spec geometry
    references that oxygen are re-placed from the updated oxygen so their
    spec geometry stays consistent; atoms that reference oxygen only as a
    dihedral reference keep their placed coordinates so CCD-derived
    side-chain chirality is preserved). All other existing coordinates,
    residue numbers, chains and models are left unchanged.

    For ``terminus="N"`` the existing structure is strictly preserved: every
    existing atom coordinate, residue number, chain and model (including any
    C-terminal ``OXT``) is unchanged. New residues are numbered consecutively
    before the existing first residue number with empty insertion codes, so
    prepending ``n`` residues to a chain whose first residue is number ``k``
    assigns numbers ``k-n .. k-1`` (these may be zero or negative; PDB and
    mmCIF round-trips preserve them). Any existing residue number in that
    range, including insertion-code variants, raises ``ValueError`` before
    the structure is modified. The new prefix is placed backwards from the
    existing first residue's fixed N/CA/C atoms using the standard
    peptide-bond constants and geometry defaults: the new residue adjacent
    to the existing chain adopts the existing first residue's standard
    geometry defaults for its peptide bond (peptide bond length, CA-C-N and
    C-N-CA angles, trans omega), the existing first residue's standard
    default ``phi`` for the new terminal peptide bond, and the new residue's
    ``psi`` from the existing first residue's standard default ``psi_im1``.
    For multiple prepended residues, each new residue's own geometry
    (including ``secondary_structure`` and ``rotamers``) governs its internal
    backbone and side-chain geometry, with the builder's usual ``phi`` and
    ``psi_im1`` semantics; the very first new residue's ``phi`` is undefined
    exactly as for the first residue built by :func:`build_peptide`. The
    structure header is not modified. Spec residues (library, custom and
    CCD-derived) are built from the same local geometry as
    :func:`PeptideBuilder.initialize_res`, preserving AtomSpec geometry and
    chirality that reference backbone ``O``; only side-chain atoms whose
    bond/angle spec geometry references the final backbone ``O`` are updated
    after the final ``O`` is placed.
    """
    terminus_value = _normalize_terminus(terminus)
    chain = _get_chain(structure, model_id, chain_id)
    if terminus_value == "N":
        first = _n_terminal_residue(chain, chain_id)
        terminal = None
    else:
        terminal = _terminal_residue(chain, chain_id)
        first = None

    _validate_append_sequence(sequence, catalog, terminus_value)

    ss_entries = _normalized_ss(secondary_structure, len(sequence))
    rotamer_map = _validate_rotamers(
        rotamers, len(sequence), sequence, catalog
    )

    _warn_d_preset(sequence, ss_entries, catalog)
    _warn_proline(sequence, ss_entries, catalog)

    geos = _build_append_geometries(sequence, ss_entries, rotamer_map, catalog)
    if terminus_value == "N":
        _prepend_geometries(chain, first, geos, chain_id)
        return structure

    _validate_new_numbering(chain, terminal, len(sequence), chain_id)

    _append_geometries(
        structure,
        terminal,
        geos,
        model_id,
        chain_id,
        preserve_oxt,
        catalog=catalog,
    )
    return structure
