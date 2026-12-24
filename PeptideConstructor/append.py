"""Extend a peptide at its termini or insert residues inside a chain.

Terminal extension (:func:`append_residue`, :func:`append_residues`) modifies
the structure in place with the same peptide-bond geometry used by
:mod:`PeptideConstructor.PeptideBuilder`. Extending a chain at the C terminus
re-places the original C-terminal residue's carbonyl oxygen so that the new
peptide bond is planar; when the original C terminus carries an ``OXT``, that
atom is removed before the append and optionally re-added to the new terminus.
Every other existing atom, residue number, chain and model is left untouched.
For N-terminal extension the new residues are prepended before the existing N
terminus while keeping every atom, residue number, chain and model of the
existing chain unchanged (including any C-terminal ``OXT``). The new prefix
backbone is placed backwards from the existing first residue's fixed
``N``/``CA``/``C`` atoms using the standard peptide-bond constants and the
existing first residue's matching L or D geometry defaults (inferred from
coordinates / spec metadata, see :func:`append_residues`).

Internal insertion (:func:`insert_residue`, :func:`insert_residues`) is the
opt-in rigid-suffix relocation operation, and rigid-suffix relocation is the
only insertion mode. Inserted residues are built sequentially onto the fixed
prefix using the normal C-terminal builder geometry; the suffix at and after
the insertion position is then relocated as one rigid body (proper rotation
plus translation) so that the new peptide bond has the standard trans
geometry and planarity while every suffix internal distance, angle, dihedral,
atom name, residue ID, insertion code and ``OXT`` is preserved. Existing
residue numbers are never renumbered. All validation, numbering and geometry
construction happen before the input structure is modified, so a failed call
leaves the structure unchanged.

No energy minimization or geometry optimization is performed, and missing
atoms are never fabricated.

Disordered atoms and alternate locations
----------------------------------------
Bio.PDB represents alternate atom locations as ``DisorderedAtom`` and
alternate residue conformations (point mutations) as ``DisorderedResidue``.
Terminal extension and insertion use the Bio.PDB-selected child (normally the
highest-occupancy altloc) for boundary geometry, matching validation and
sequence inference. Terminal carbonyl ``O`` repositioning and spec side-chain
recomputation move only the selected altloc child; any other altloc children
of those atoms are preserved verbatim. Internal insertion relocates every
concrete atom of the suffix as one rigid body, including all altloc children
of disordered atoms and residues, so every altloc conformer keeps its
internal geometry relative to the suffix. Newly added residues always have a
blank altloc and are not disordered. Writing the modified structure with
``io.structure_to_text`` (or Biopython's ``PDBIO``/``MMCIFIO``) preserves all
existing altloc children and their altloc identifiers.
"""

import copy
import math
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.vectors import Vector, calc_angle, calc_dihedral

from . import PeptideBuilder, residue_library
from .constants import (
    BACKBONE_ATOM_NAMES,
    CAP_RESIDUES,
    STANDARD_LETTERS,
    THREE_TO_ONE,
)
from .Geometry import Geo, geometry
from .modifications import (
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
from .residue_spec import SpecGeo
from .rotamers import expected_rotamer_count
from .structure_utils import get_chain

__all__ = [
    "append_residue",
    "append_residues",
    "insert_residue",
    "insert_residues",
]

_BACKBONE_ATOMS = BACKBONE_ATOM_NAMES
_CAP_RESIDUES = CAP_RESIDUES
_VALID_RESIDUE_CODES = STANDARD_LETTERS
_VALID_TERMINI = ("C", "N")
_INSERTION_CODE_ALPHABET = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
)
_INSERTION_BOND_TOLERANCE = 1e-5
_INSERTION_ANGLE_TOLERANCE = 1e-3
_INSERTION_KABSCH_TOLERANCE = 1e-6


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
    """Compatibility wrapper around :func:`structure_utils.get_chain`."""
    return get_chain(structure, model_id, chain_id)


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
    """Remove ``OXT`` from ``residue`` when present; report whether it was there.

    For a ``DisorderedResidue`` (point-mutation altlocs) ``OXT`` is removed
    from every alternative conformer that carries it, since the old terminal
    carbonyl oxygen no longer belongs to the extended terminus. A plain
    disordered ``OXT`` atom is removed together with all its altloc children
    by ``Residue.__delitem__``.
    """
    is_disordered = getattr(residue, "is_disordered", None)
    if callable(is_disordered) and is_disordered() == 2:
        removed = False
        for conformer in residue.disordered_get_list():
            if "OXT" in conformer:
                del conformer["OXT"]
                removed = True
        return removed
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
    stereoisomers: Optional[Dict[int, str]] = None,
) -> List[Geo]:
    """Create one geometry per appended residue without touching a structure.

    ``ss_entries``, ``rotamers`` and ``stereoisomers`` are indexed by 0-based
    position in ``sequence``, exactly like
    :func:`PeptideConstructor.api.build_peptide`. The stereoisomer variant is
    applied first, then the secondary-structure preset, then rotamers.
    """
    return build_residue_geometries(
        list(sequence),
        list(ss_entries),
        rotamers,
        catalog=catalog,
        stereoisomers=stereoisomers,
        modifier_count=len(ss_entries),
    )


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


_CHIRALITY_VOLUME_EPSILON = 0.05


def _signed_volume(point_a, point_b, point_c, point_d) -> float:
    """Return ``dot(cross(b - a, c - a), d - a)``."""
    a = np.asarray(point_a, dtype=float)
    b = np.asarray(point_b, dtype=float)
    c = np.asarray(point_c, dtype=float)
    d = np.asarray(point_d, dtype=float)
    return float(np.dot(np.cross(b - a, c - a), d - a))


@lru_cache(maxsize=None)
def _l_chirality_sign() -> float:
    """Return the signed-volume sign of the builder's L-alanine CA center."""
    try:
        structure = PeptideBuilder.initialize_res("A")
        residue = structure[0]["A"].child_list[0]
        coords = {
            name: _coordinate_array(
                residue[name],
                "reference L-alanine atom {}".format(name),
            )
            for name in ("N", "CA", "C", "CB")
        }
    except (
        AttributeError,
        IndexError,
        KeyError,
        TypeError,
        ValueError,
    ) as error:
        raise ValueError(
            "Could not compute the L-alanine chirality reference: {}".format(
                error
            )
        ) from error
    volume = _signed_volume(
        coords["N"], coords["CA"], coords["C"], coords["CB"]
    )
    if (
        not math.isfinite(volume)
        or abs(volume) < _CHIRALITY_VOLUME_EPSILON
    ):
        raise ValueError(
            "Could not compute the L-alanine chirality reference: "
            "degenerate signed volume"
        )
    return 1.0 if volume > 0.0 else -1.0


def _spec_chirality_for_residue(
    first: Residue, pdb_name: str, catalog=None
) -> Optional[str]:
    """Return the L/D chirality declared by a first residue's spec, if any."""
    marker = getattr(first, "_peptideconstructor_residue_spec", None)
    chirality = getattr(marker, "chirality", None)
    if chirality in ("L", "D"):
        return chirality
    effective_catalog = residue_library if catalog is None else catalog
    lookup = getattr(effective_catalog, "spec_for_pdb_name", None)
    if callable(lookup):
        try:
            spec = lookup(pdb_name)
        except (FileNotFoundError, ValueError):
            spec = None
        chirality = getattr(spec, "chirality", None)
        if chirality in ("L", "D"):
            return chirality
    return None


def _first_residue_chirality(
    first: Residue, pdb_name: str, catalog=None
) -> str:
    """Infer the L/D configuration of an existing N-terminal residue.

    A residue carrying a resolved residue spec uses its declared chirality;
    otherwise the CA signed volume ``dot(cross(CA-N, C-N), CB-N)`` is compared
    with the builder's L-alanine reference (the same convention used by
    :mod:`PeptideConstructor.io` sequence inference). Glycine has no ``CB``
    atom and therefore no coordinate-detectable CA chirality; non-glycine
    residues missing ``CB`` or with a degenerate signed volume also fall back
    to ``"L"``.
    """
    spec_chirality = _spec_chirality_for_residue(first, pdb_name, catalog)
    if spec_chirality is not None:
        return spec_chirality
    if pdb_name == "GLY" or "CB" not in first:
        return "L"
    try:
        coords = {
            name: _coordinate_array(
                first[name],
                "N-terminal residue atom {}".format(name),
            )
            for name in ("N", "CA", "C", "CB")
        }
    except (AttributeError, KeyError, TypeError, ValueError):
        return "L"
    volume = _signed_volume(
        coords["N"], coords["CA"], coords["C"], coords["CB"]
    )
    if not math.isfinite(volume) or abs(volume) < _CHIRALITY_VOLUME_EPSILON:
        return "L"
    return "L" if volume * _l_chirality_sign() > 0.0 else "D"


def _first_residue_geometry(first: Residue, pdb_name: str, catalog=None) -> Geo:
    """Return L/D default geometry matching the existing first residue."""
    letter = THREE_TO_ONE[pdb_name]
    if _first_residue_chirality(first, pdb_name, catalog) == "D":
        letter = letter.lower()
    return geometry(letter)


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
        PeptideBuilder.recompute_o_dependent_sidechain(residue, geo.spec)
    return residue, N_atom, CA_atom, C_atom


def _prepend_geometries(
    chain: Chain,
    first: Residue,
    geos: Sequence[Geo],
    chain_id: str,
    *,
    catalog=None,
) -> None:
    """Prepend prepared geometries before ``first`` after validation.

    The junction geometry uses the existing first residue's inferred L/D
    default geometry (see :func:`_first_residue_geometry`), so prepending to a
    D residue matches a forward :func:`build_peptide` of the combined
    sequence. Glycine and residues whose chirality cannot be inferred fall
    back to L geometry defaults.
    """
    numbers = _validate_prepend_numbering(chain, first, len(geos), chain_id)
    old_name = first.get_resname().strip()
    next_geo = _first_residue_geometry(first, old_name, catalog)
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
    stereoisomers: Optional[Dict[int, str]] = None,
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
        inferred L/D geometry defaults (see :func:`append_residues`).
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
    stereoisomers : dict, optional
        Optional mapping from 0-based appended-residue index to
        ``"default"`` or ``"alternate"``; for a single residue only index
        ``0`` is valid. The mapped residue must be an eligible built-in
        library product; ``"alternate"`` applies the alternate stereoisomer
        geometry before any ``phi``/``psi_im1``/``omega`` overrides. Invalid
        mappings raise ``ValueError`` before the structure is modified.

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
    the chain, ``ValueError`` is raised before any change. The existing first
    residue's L/D configuration is inferred from its CA signed volume (or
    declared spec chirality when a standard-named spec residue is present),
    and the matching L or D geometry defaults are used for the junction;
    glycine (no ``CB``) and residues whose chirality cannot be inferred fall
    back to L geometry defaults. The structure header is not modified by
    this function.
    """
    terminus_value = _normalize_terminus(terminus)
    chain = _get_chain(structure, model_id, chain_id)
    if terminus_value == "N":
        first = _n_terminal_residue(chain, chain_id)
        if isinstance(residue, Geo):
            geo = residue
            stereo_sequence = [residue]
        elif isinstance(residue, str):
            geo = resolve_geometry(residue, catalog)
            stereo_sequence = [residue]
        else:
            raise ValueError("Invalid residue argument:", residue)
        stereo_map = validate_stereoisomers_mapping(
            stereoisomers, stereo_sequence, catalog
        )
        if 0 in stereo_map:
            geo = apply_stereoisomer_variant(
                geo, stereo_map[0], catalog=catalog
            )
        if isinstance(residue, str):
            if phi is not None:
                geo.phi = phi
            if psi_im1 is not None:
                geo.psi_im1 = psi_im1
            if omega is not None:
                geo.omega = omega
        if geo.residue_name in _CAP_RESIDUES:
            raise ValueError(
                "{} cap cannot be prepended to the N terminus".format(
                    geo.residue_name
                )
            )
        _prepend_geometries(chain, first, [geo], chain_id, catalog=catalog)
        return structure

    terminal = _terminal_residue(chain, chain_id)

    if isinstance(residue, Geo):
        geo = residue
        stereo_sequence = [residue]
    elif isinstance(residue, str):
        geo = resolve_geometry(residue, catalog)
        stereo_sequence = [residue]
    else:
        raise ValueError("Invalid residue argument:", residue)
    stereo_map = validate_stereoisomers_mapping(
        stereoisomers, stereo_sequence, catalog
    )
    if 0 in stereo_map:
        geo = apply_stereoisomer_variant(
            geo, stereo_map[0], catalog=catalog
        )
    if isinstance(residue, str):
        if phi is not None:
            geo.phi = phi
        if psi_im1 is not None:
            geo.psi_im1 = psi_im1
        if omega is not None:
            geo.omega = omega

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
    stereoisomers: Optional[Dict[int, str]] = None,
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
    stereoisomers : dict, optional
        Mapping from 0-based index in ``sequence`` to an exact lowercase
        variant name ``"default"`` or ``"alternate"``. Only eligible built-in
        library products are accepted; ``"alternate"`` applies the alternate
        stereoisomer geometry before ``secondary_structure`` and ``rotamers``.
        Invalid mappings raise ``ValueError`` before the structure is
        modified.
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
    peptide-bond constants and the existing first residue's L or D geometry
    defaults: its configuration is inferred from the CA signed volume
    ``N-CA-C-CB`` relative to the builder's L-alanine reference (the same
    convention as :mod:`PeptideConstructor.io` sequence inference), or taken
    from the declared chirality when a standard-named spec residue carries a
    residue spec. The new residue adjacent to the existing chain adopts the
    matching L or D defaults for its peptide bond (peptide bond length,
    CA-C-N and C-N-CA angles, trans omega), the existing first residue's
    default ``phi`` for the new terminal peptide bond, and the new residue's
    ``psi`` from the existing first residue's default ``psi_im1``. This
    matches a forward :func:`build_peptide` of the combined sequence for
    both L and D first residues. Glycine has no ``CB`` atom, so its CA
    chirality cannot be determined from coordinates and L geometry defaults
    are used (D-glycine is indistinguishable from L-glycine by coordinates);
    non-glycine first residues missing ``CB`` or with a degenerate CA signed
    volume likewise fall back to L defaults. Only standard PDB residue names
    are accepted as the existing first residue: aliases resolve to their
    standard residue, while library/custom/CCD first residues with
    non-standard PDB names are rejected (a standard-named spec residue is
    handled using its declared spec chirality).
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

    ss_entries = normalize_secondary_structure(
        secondary_structure, len(sequence)
    )
    rotamer_map = validate_rotamers(
        rotamers, len(sequence), sequence, catalog
    )
    stereoisomer_map = validate_stereoisomers_mapping(
        stereoisomers, sequence, catalog
    )

    warn_d_preset(sequence, ss_entries, catalog)
    warn_proline(sequence, ss_entries, catalog)

    geos = _build_append_geometries(
        sequence,
        ss_entries,
        rotamer_map,
        catalog,
        stereoisomers=stereoisomer_map,
    )
    if terminus_value == "N":
        _prepend_geometries(chain, first, geos, chain_id, catalog=catalog)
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


# ---------------------------------------------------------------------------
# Strictly internal insertion
# ---------------------------------------------------------------------------


def _coordinate_array(atom: Atom, description: str) -> np.ndarray:
    """Return a finite, copied coordinate array for ``atom``."""
    try:
        array = np.asarray(atom.get_coord(), dtype=float)
    except (AttributeError, TypeError, ValueError, OverflowError) as error:
        raise ValueError(
            "{} has invalid coordinates".format(description)
        ) from error
    if array.shape != (3,) or not np.isfinite(array).all():
        raise ValueError(
            "{} has non-finite coordinates".format(description)
        )
    return array.copy()


def _vector_from_coord(coord) -> Vector:
    array = np.asarray(coord, dtype=float)
    return Vector(
        [float(array[0]), float(array[1]), float(array[2])]
    )


def _angle_degrees(point_a, point_b, point_c) -> float:
    return math.degrees(
        calc_angle(
            _vector_from_coord(point_a),
            _vector_from_coord(point_b),
            _vector_from_coord(point_c),
        )
    )


def _dihedral_degrees(point_a, point_b, point_c, point_d) -> float:
    return math.degrees(
        calc_dihedral(
            _vector_from_coord(point_a),
            _vector_from_coord(point_b),
            _vector_from_coord(point_c),
            _vector_from_coord(point_d),
        )
    )


def _angular_difference_degrees(value: float, target: float) -> float:
    return abs((value - target + 180.0) % 360.0 - 180.0)


def _distance(point_a, point_b) -> float:
    array_a = np.asarray(point_a, dtype=float)
    array_b = np.asarray(point_b, dtype=float)
    return float(np.linalg.norm(array_a - array_b))


def _iter_atoms(residue: Residue):
    """Yield every concrete atom of a residue, including all altloc children.

    ``DisorderedResidue`` wrappers are expanded to their alternative residue
    conformers and ``DisorderedAtom`` children are expanded to every concrete
    ``Atom`` (one per altloc) through ``disordered_get_list()``. Callers that
    transform coordinates therefore act on all altloc children of a suffix
    residue instead of only the Bio.PDB-selected child.
    """
    is_disordered = getattr(residue, "is_disordered", None)
    if callable(is_disordered) and is_disordered() == 2:
        children = residue.disordered_get_list()
    else:
        children = [residue]
    for child in children:
        for atom in child.get_list():
            get_children = getattr(atom, "disordered_get_list", None)
            if callable(get_children):
                yield from get_children()
            else:
                yield atom


def _validate_insert_position(
    position, chain: Chain, chain_id: str
) -> int:
    """Validate a 0-based strictly internal insertion position."""
    if isinstance(position, bool) or not isinstance(position, int):
        raise ValueError(
            "position must be an integer 0-based insertion position, got "
            "{}".format(type(position).__name__)
        )
    count = len(chain.child_list)
    if position == 0:
        raise ValueError(
            "position 0 is not a strictly internal insertion position: use "
            "append_residue(..., terminus='N') or append_residues(..., "
            "terminus='N') to prepend to chain {!r}".format(chain_id)
        )
    if position < 0:
        raise ValueError(
            "position must be >= 1 for strictly internal insertion, got "
            "{}".format(position)
        )
    if position >= count:
        raise ValueError(
            "position {} is not strictly internal for chain {!r} with {} "
            "residue(s): use append_residue() or append_residues() to "
            "extend the C terminus".format(position, chain_id, count)
        )
    return position


def _validate_insertion_boundary(
    residue: Residue,
    role: str,
    position: int,
    chain_id: str,
    model_id: int,
) -> str:
    """Validate a prefix/suffix boundary residue and return its PDB name."""
    residue_id = residue.get_id()
    name = residue.get_resname().strip()
    if residue_id[0] != " ":
        raise ValueError(
            "Cannot insert at position {} of chain {!r} (model {}): {} "
            "boundary residue {} {!r} is a hetero/nonstandard residue; only "
            "the 20 standard amino acids can be insertion boundaries".format(
                position, chain_id, model_id, role, name, residue_id
            )
        )
    if name in _CAP_RESIDUES:
        raise ValueError(
            "Cannot insert at position {} of chain {!r} (model {}): {} "
            "boundary residue {} {!r} is a cap; only the 20 standard amino "
            "acids can be insertion boundaries".format(
                position, chain_id, model_id, role, name, residue_id
            )
        )
    if name not in THREE_TO_ONE:
        raise ValueError(
            "Cannot insert at position {} of chain {!r} (model {}): {} "
            "boundary residue {} {!r} is not one of the 20 standard amino "
            "acids; only standard amino acid boundaries are supported".format(
                position, chain_id, model_id, role, name, residue_id
            )
        )
    missing = [
        atom for atom in _BACKBONE_ATOMS if atom not in residue
    ]
    if missing:
        raise ValueError(
            "Cannot insert at position {} of chain {!r}: {} boundary "
            "residue {} {} is missing atom(s) {}".format(
                position,
                chain_id,
                role,
                name,
                residue_id[1],
                ", ".join(missing),
            )
        )
    coords = {}
    for atom_name in _BACKBONE_ATOMS:
        coords[atom_name] = _coordinate_array(
            residue[atom_name],
            "{} boundary residue {} {} atom {}".format(
                role, name, residue_id[1], atom_name
            ),
        )
    n_ca_length = _distance(coords["N"], coords["CA"])
    ca_c_length = _distance(coords["CA"], coords["C"])
    if (
        not math.isfinite(n_ca_length)
        or not math.isfinite(ca_c_length)
        or n_ca_length <= 1e-6
        or ca_c_length <= 1e-6
    ):
        raise ValueError(
            "Cannot insert at position {} of chain {!r}: {} boundary "
            "residue {} {} has degenerate backbone geometry".format(
                position, chain_id, role, name, residue_id[1]
            )
        )
    n_ca_c_angle = _angle_degrees(
        coords["N"], coords["CA"], coords["C"]
    )
    if (
        not math.isfinite(n_ca_c_angle)
        or n_ca_c_angle <= 1e-3
        or n_ca_c_angle >= 180.0 - 1e-3
    ):
        raise ValueError(
            "Cannot insert at position {} of chain {!r}: {} boundary "
            "residue {} {} has degenerate backbone geometry".format(
                position, chain_id, role, name, residue_id[1]
            )
        )
    return name


def _assign_insertion_ids(
    chain: Chain,
    prefix_last: Residue,
    suffix_first: Residue,
    count: int,
    chain_id: str,
    model_id: int,
) -> List[Tuple[str, int, str]]:
    """Assign deterministic, collision-free residue IDs for insertion.

    Existing residue IDs are never changed. When an integer residue-number
    gap between the prefix and suffix boundary residues can hold all new
    residues, the smallest free integer numbers in that gap are used with
    blank insertion codes. Otherwise single-character insertion codes at the
    prefix boundary residue number are used, in ascending order after the
    prefix insertion code (and before the suffix insertion code when both
    boundaries share the same residue number).
    """
    if isinstance(count, bool) or not isinstance(count, int) or count <= 0:
        raise ValueError("Insertion residue count must be a positive integer")
    prefix_id = prefix_last.get_id()
    suffix_id = suffix_first.get_id()
    for role, residue_id in (
        ("prefix", prefix_id),
        ("suffix", suffix_id),
    ):
        if not isinstance(residue_id, tuple) or len(residue_id) != 3:
            raise ValueError(
                "Cannot insert into chain {!r} (model {}): {} residue has "
                "invalid residue ID {!r}".format(
                    chain_id, model_id, role, residue_id
                )
            )
        if isinstance(residue_id[1], bool) or not isinstance(
            residue_id[1], int
        ):
            raise ValueError(
                "Cannot insert into chain {!r} (model {}): {} residue {!r} "
                "has a non-integer residue number".format(
                    chain_id, model_id, role, residue_id
                )
            )
        if not isinstance(residue_id[2], str) or len(residue_id[2]) != 1:
            raise ValueError(
                "Cannot insert into chain {!r} (model {}): {} residue {!r} "
                "has an invalid insertion code".format(
                    chain_id, model_id, role, residue_id
                )
            )

    occupied = set()
    used_numbers = set()
    for residue in chain.child_list:
        residue_id = residue.get_id()
        occupied.add(residue_id)
        if (
            isinstance(residue_id, tuple)
            and len(residue_id) == 3
            and isinstance(residue_id[1], int)
            and not isinstance(residue_id[1], bool)
        ):
            used_numbers.add(residue_id[1])

    prefix_number = prefix_id[1]
    suffix_number = suffix_id[1]
    if prefix_number < suffix_number:
        gap_numbers = [
            number
            for number in range(prefix_number + 1, suffix_number)
            if number not in used_numbers
        ]
        if len(gap_numbers) >= count:
            return [
                (" ", number, " ") for number in gap_numbers[:count]
            ]

    prefix_code = prefix_id[2]
    codes = [
        code for code in _INSERTION_CODE_ALPHABET if code > prefix_code
    ]
    if prefix_number == suffix_number:
        suffix_code = suffix_id[2]
        if suffix_code == " ":
            codes = []
        else:
            codes = [code for code in codes if code < suffix_code]
    available = [
        (" ", prefix_number, code)
        for code in codes
        if (" ", prefix_number, code) not in occupied
    ]
    if len(available) >= count:
        return available[:count]

    raise ValueError(
        "Cannot assign {} unique residue ID(s) between prefix residue {} "
        "{!r} and suffix residue {} {!r} in chain {!r} (model {}): no free "
        "integer number gap is available and only {} free insertion "
        "code(s) exist at residue number {}; existing residue IDs are "
        "never renumbered".format(
            count,
            prefix_last.get_resname().strip(),
            prefix_id,
            suffix_first.get_resname().strip(),
            suffix_id,
            chain_id,
            model_id,
            len(available),
            prefix_number,
        )
    )


def _validate_insertion_context(
    structure: Structure,
    position,
    *,
    chain_id: str,
    model_id: int,
    count: int,
) -> Dict[str, object]:
    """Validate model/chain, position, boundaries and numbering."""
    chain = _get_chain(structure, model_id, chain_id)
    if not chain.child_list:
        raise ValueError(
            "Chain {!r} in model {} contains no residues to insert "
            "into".format(chain_id, model_id)
        )
    position_value = _validate_insert_position(position, chain, chain_id)
    prefix_last = chain.child_list[position_value - 1]
    suffix_first = chain.child_list[position_value]
    prefix_name = _validate_insertion_boundary(
        prefix_last, "prefix", position_value, chain_id, model_id
    )
    suffix_name = _validate_insertion_boundary(
        suffix_first, "suffix", position_value, chain_id, model_id
    )
    assigned_ids = _assign_insertion_ids(
        chain,
        prefix_last,
        suffix_first,
        count,
        chain_id,
        model_id,
    )
    return {
        "chain": chain,
        "position": position_value,
        "prefix_last": prefix_last,
        "prefix_name": prefix_name,
        "suffix_first": suffix_first,
        "suffix_name": suffix_name,
        "assigned_ids": assigned_ids,
    }


def _validate_insert_sequence(
    sequence: Union[str, Sequence[str]], catalog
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
        return
    effective_catalog = residue_library if catalog is None else catalog
    for index, key in enumerate(sequence):
        if not isinstance(key, str):
            raise ValueError(
                "Peptide sequence element at index {} must be a string "
                "residue key, got {}".format(index, type(key).__name__)
            )
        if key in _CAP_RESIDUES:
            raise ValueError(
                "ACE and NME caps cannot be inserted as a sequence; caps "
                "can only be added at a terminus with append_residue()"
            )
        try:
            effective_catalog.resolve_key(key)
        except ValueError as error:
            raise ValueError(
                "Invalid residue key {!r} at index {}: {}".format(
                    key, index, error
                )
            ) from error


def _prepare_single_insert_geometry(
    residue: Union[Geo, str],
    catalog,
    rotamers,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> Geo:
    """Resolve and validate one inserted residue geometry without mutation."""
    if isinstance(residue, Geo):
        geo = copy.deepcopy(residue) if rotamers is not None else residue
        key = None
        label = str(getattr(geo, "residue_name", type(geo).__name__))
        stereo_sequence = [residue]
    elif isinstance(residue, str):
        geo = resolve_geometry(residue, catalog)
        key = residue
        label = residue
        stereo_sequence = [residue]
    else:
        raise ValueError("Invalid residue argument: {!r}".format(residue))

    residue_name = getattr(geo, "residue_name", None)
    if not isinstance(geo, Geo):
        raise ValueError(
            "Residue {!r} did not resolve to a Geometry.Geo object".format(
                label
            )
        )
    if residue_name in _CAP_RESIDUES:
        raise ValueError(
            "Cannot insert {} cap inside a chain: caps can only be added "
            "at a terminus with append_residue()".format(residue_name)
        )

    stereo_map = validate_stereoisomers_mapping(
        stereoisomers, stereo_sequence, catalog
    )
    if 0 in stereo_map:
        geo = apply_stereoisomer_variant(
            geo, stereo_map[0], catalog=catalog
        )

    if rotamers is None:
        return geo
    if isinstance(rotamers, dict):
        mapping = rotamers
    elif isinstance(rotamers, (list, tuple)):
        mapping = {0: rotamers}
    else:
        raise ValueError(
            "rotamers for insert_residue() must be a mapping {0: angles}, "
            "a list/tuple of finite angles, or None"
        )
    if key is not None:
        normalized = validate_rotamers(mapping, 1, [key], catalog)
    else:
        normalized = validate_rotamers(mapping, 1)
        if 0 in normalized:
            expected = expected_rotamer_count(geo)
            if expected == 0:
                raise ValueError(
                    "residue {!r} does not support rotamers".format(label)
                )
            values = normalized[0]
            if len(values) != expected:
                raise ValueError(
                    "rotamers[0] for residue {!r}: expected {} rotamer "
                    "angle(s), got {}".format(
                        label, expected, len(values)
                    )
                )
    if 0 in normalized:
        apply_rotamers_to_geometry(
            geo, 0, label, normalized[0], catalog=catalog
        )
    return geo


def _build_scratch_insertion_residues(
    prefix_last: Residue,
    geos: Sequence[Geo],
    chain_id: str,
) -> Tuple[Residue, List[Residue]]:
    """Build new residues on a scratch copy of the prefix terminus."""
    temp = Structure("insertion_scratch")
    model = Model(0)
    chain = Chain(chain_id)
    prefix_copy = prefix_last.copy()
    prefix_copy.id = (" ", 1, " ")
    chain.add(prefix_copy)
    model.add(chain)
    temp.add(model)
    try:
        for geo in geos:
            PeptideBuilder.add_residue(
                temp, geo, model_id=0, chain_id=chain_id
            )
    except (
        ArithmeticError,
        AttributeError,
        KeyError,
        TypeError,
        ValueError,
    ) as error:
        raise ValueError(
            "Could not build inserted residue: {}".format(error)
        ) from error
    children = list(chain.child_list)
    if len(children) != len(geos) + 1:
        raise ValueError(
            "Could not build inserted residues: expected {} residue(s), "
            "got {}".format(len(geos), len(children) - 1)
        )
    return prefix_copy, children[1:]


def _require_insertion_geometry(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(
            "Could not construct rigid suffix insertion geometry: "
            "{}".format(message)
        )


def _proper_rigid_transform(
    source: np.ndarray, target: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return the proper Kabsch rotation/translation mapping source->target."""
    source_array = np.asarray(source, dtype=float)
    target_array = np.asarray(target, dtype=float)
    source_centroid = source_array.mean(axis=0)
    target_centroid = target_array.mean(axis=0)
    covariance = (source_array - source_centroid).T @ (
        target_array - target_centroid
    )
    try:
        u, _singular_values, vt = np.linalg.svd(covariance)
    except np.linalg.LinAlgError as error:
        raise ValueError(
            "Could not derive rigid suffix transform: {}".format(error)
        ) from error
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0.0:
        vt = vt.copy()
        vt[-1, :] *= -1.0
        rotation = vt.T @ u.T
    determinant = float(np.linalg.det(rotation))
    if not math.isfinite(determinant) or determinant <= 0.0:
        raise ValueError(
            "Could not derive a proper rigid suffix rotation"
        )
    translation = target_centroid - rotation @ source_centroid
    transformed = source_array @ rotation.T + translation
    residual = float(
        np.max(np.abs(transformed - target_array))
    )
    return rotation, translation, residual


def _plan_suffix_relocation(
    prefix_last: Residue,
    suffix_first: Residue,
    new_last: Residue,
    suffix_geo: Geo,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Derive the rigid suffix transform for the new peptide bond.

    The target positions of the suffix first residue N/CA/C are constructed
    from the new terminal residue N/CA/C and standard peptide-bond geometry.
    The remaining torsional degrees of freedom preserve the original backbone
    torsions adjacent to the replaced peptide bond: the new
    N_new-CA_new-C_new-N_suffix dihedral equals the original
    N_prefix-CA_prefix-C_prefix-N_suffix dihedral (psi of the prefix
    terminus) and the new C_new-N_suffix-CA_suffix-C_suffix dihedral equals
    the original C_prefix-N_suffix-CA_suffix-C_suffix dihedral (phi of the
    suffix first residue).
    """
    prefix_n = _coordinate_array(
        prefix_last["N"], "prefix boundary residue N"
    )
    prefix_ca = _coordinate_array(
        prefix_last["CA"], "prefix boundary residue CA"
    )
    prefix_c = _coordinate_array(
        prefix_last["C"], "prefix boundary residue C"
    )
    suffix_n = _coordinate_array(
        suffix_first["N"], "suffix boundary residue N"
    )
    suffix_ca = _coordinate_array(
        suffix_first["CA"], "suffix boundary residue CA"
    )
    suffix_c = _coordinate_array(
        suffix_first["C"], "suffix boundary residue C"
    )
    new_n = _coordinate_array(new_last["N"], "inserted terminal residue N")
    new_ca = _coordinate_array(
        new_last["CA"], "inserted terminal residue CA"
    )
    new_c = _coordinate_array(new_last["C"], "inserted terminal residue C")

    old_psi = _dihedral_degrees(
        prefix_n, prefix_ca, prefix_c, suffix_n
    )
    old_phi = _dihedral_degrees(
        prefix_c, suffix_n, suffix_ca, suffix_c
    )
    _require_insertion_geometry(
        math.isfinite(old_psi) and math.isfinite(old_phi),
        "boundary backbone geometry is degenerate",
    )
    try:
        peptide_bond = float(suffix_geo.peptide_bond)
        ca_c_n_angle = float(suffix_geo.CA_C_N_angle)
        c_n_ca_angle = float(suffix_geo.C_N_CA_angle)
    except (AttributeError, OverflowError, TypeError, ValueError) as error:
        raise ValueError(
            "Suffix residue geometry does not define valid peptide-bond "
            "parameters: {}".format(error)
        ) from error
    _require_insertion_geometry(
        all(
            math.isfinite(value)
            for value in (peptide_bond, ca_c_n_angle, c_n_ca_angle)
        )
        and peptide_bond > 0.0,
        "invalid peptide-bond parameters",
    )

    n_ca_length = _distance(suffix_n, suffix_ca)
    ca_c_length = _distance(suffix_ca, suffix_c)
    n_c_length = _distance(suffix_n, suffix_c)
    n_ca_c_angle = _angle_degrees(suffix_n, suffix_ca, suffix_c)
    _require_insertion_geometry(
        all(
            math.isfinite(value)
            for value in (
                n_ca_length,
                ca_c_length,
                n_c_length,
                n_ca_c_angle,
            )
        )
        and n_ca_length > 0.0
        and ca_c_length > 0.0,
        "suffix boundary residue has degenerate backbone geometry",
    )

    try:
        n_target = np.asarray(
            PeptideBuilder.calculateCoordinates(
                new_last["N"],
                new_last["CA"],
                new_last["C"],
                peptide_bond,
                ca_c_n_angle,
                old_psi,
            ),
            dtype=float,
        )
        _require_insertion_geometry(
            n_target.shape == (3,)
            and bool(np.isfinite(n_target).all()),
            "non-finite suffix N target coordinates",
        )
        n_target_atom = _backbone_atom("N", n_target)
        ca_target = np.asarray(
            PeptideBuilder.calculateCoordinates(
                new_last["CA"],
                new_last["C"],
                n_target_atom,
                n_ca_length,
                c_n_ca_angle,
                180.0,
            ),
            dtype=float,
        )
        _require_insertion_geometry(
            ca_target.shape == (3,)
            and bool(np.isfinite(ca_target).all()),
            "non-finite suffix CA target coordinates",
        )
        ca_target_atom = _backbone_atom("CA", ca_target)
        c_target = np.asarray(
            PeptideBuilder.calculateCoordinates(
                new_last["C"],
                n_target_atom,
                ca_target_atom,
                ca_c_length,
                n_ca_c_angle,
                old_phi,
            ),
            dtype=float,
        )
        _require_insertion_geometry(
            c_target.shape == (3,)
            and bool(np.isfinite(c_target).all()),
            "non-finite suffix C target coordinates",
        )
    except (ArithmeticError, AttributeError, TypeError, ValueError) as error:
        if isinstance(error, ValueError) and str(error).startswith(
            "Could not construct rigid suffix insertion geometry"
        ):
            raise
        raise ValueError(
            "Could not place the new peptide bond to the suffix residue: "
            "{}".format(error)
        ) from error

    bond_tolerance = _INSERTION_BOND_TOLERANCE
    angle_tolerance = _INSERTION_ANGLE_TOLERANCE
    measured_bond = _distance(new_c, n_target)
    _require_insertion_geometry(
        abs(measured_bond - peptide_bond) <= bond_tolerance,
        "new C-N bond length {:.6f} A differs from {:.6f} A".format(
            measured_bond, peptide_bond
        ),
    )
    measured_ca_c_n = _angle_degrees(new_ca, new_c, n_target)
    _require_insertion_geometry(
        abs(measured_ca_c_n - ca_c_n_angle) <= angle_tolerance,
        "new CA-C-N angle {:.6f} deg differs from {:.6f} deg".format(
            measured_ca_c_n, ca_c_n_angle
        ),
    )
    measured_c_n_ca = _angle_degrees(new_c, n_target, ca_target)
    _require_insertion_geometry(
        abs(measured_c_n_ca - c_n_ca_angle) <= angle_tolerance,
        "new C-N-CA angle {:.6f} deg differs from {:.6f} deg".format(
            measured_c_n_ca, c_n_ca_angle
        ),
    )
    omega = _dihedral_degrees(new_ca, new_c, n_target, ca_target)
    omega_deviation = min(abs(omega), abs(abs(omega) - 180.0))
    _require_insertion_geometry(
        omega_deviation <= angle_tolerance,
        "new peptide bond omega {:.6f} deg is not trans".format(omega),
    )
    new_psi = _dihedral_degrees(new_n, new_ca, new_c, n_target)
    _require_insertion_geometry(
        _angular_difference_degrees(new_psi, old_psi) <= angle_tolerance,
        "new psi {:.6f} deg does not match original {:.6f} deg".format(
            new_psi, old_psi
        ),
    )
    new_phi = _dihedral_degrees(new_c, n_target, ca_target, c_target)
    _require_insertion_geometry(
        _angular_difference_degrees(new_phi, old_phi) <= angle_tolerance,
        "new phi {:.6f} deg does not match original {:.6f} deg".format(
            new_phi, old_phi
        ),
    )
    for label, original, constructed in (
        (
            "N-CA",
            n_ca_length,
            _distance(n_target, ca_target),
        ),
        (
            "CA-C",
            ca_c_length,
            _distance(ca_target, c_target),
        ),
        (
            "N-C",
            n_c_length,
            _distance(n_target, c_target),
        ),
    ):
        _require_insertion_geometry(
            abs(original - constructed) <= bond_tolerance,
            "target suffix {}-bond length differs from original".format(
                label
            ),
        )

    source = np.vstack([suffix_n, suffix_ca, suffix_c])
    target = np.vstack([n_target, ca_target, c_target])
    rotation, translation, residual = _proper_rigid_transform(
        source, target
    )
    _require_insertion_geometry(
        residual <= _INSERTION_KABSCH_TOLERANCE,
        "rigid transform residual {:.3e} A exceeds tolerance".format(
            residual
        ),
    )
    return rotation, translation, n_target, ca_target


def _reposition_inserted_terminal_o(
    new_last: Residue,
    new_last_geo: Geo,
    suffix_n_target: np.ndarray,
    suffix_ca_target: np.ndarray,
) -> None:
    """Place the last inserted residue's O anti to suffix N and verify it."""
    if "O" not in new_last:
        raise ValueError(
            "Could not reposition inserted terminal residue: missing O atom"
        )
    try:
        c_o_length = float(new_last_geo.C_O_length)
        ca_c_o_angle = float(new_last_geo.CA_C_O_angle)
    except (AttributeError, OverflowError, TypeError, ValueError) as error:
        raise ValueError(
            "Inserted residue geometry does not define valid carbonyl "
            "parameters: {}".format(error)
        ) from error
    _require_insertion_geometry(
        math.isfinite(c_o_length)
        and c_o_length > 0.0
        and math.isfinite(ca_c_o_angle),
        "invalid carbonyl parameters for inserted terminal residue",
    )
    try:
        o_target = np.asarray(
            PeptideBuilder.calculateCoordinates(
                _backbone_atom("N", suffix_n_target),
                new_last["CA"],
                new_last["C"],
                c_o_length,
                ca_c_o_angle,
                180.0,
            ),
            dtype=float,
        )
    except (ArithmeticError, AttributeError, TypeError, ValueError) as error:
        raise ValueError(
            "Could not place inserted terminal carbonyl O: {}".format(error)
        ) from error
    _require_insertion_geometry(
        o_target.shape == (3,)
        and bool(np.isfinite(o_target).all()),
        "non-finite inserted terminal carbonyl O coordinates",
    )
    new_last["O"].set_coord(o_target)
    if isinstance(new_last_geo, SpecGeo):
        PeptideBuilder.recompute_o_dependent_sidechain(
            new_last, new_last_geo.spec
        )

    new_ca = _coordinate_array(new_last["CA"], "inserted terminal residue CA")
    new_c = _coordinate_array(new_last["C"], "inserted terminal residue C")
    o_coord = _coordinate_array(new_last["O"], "inserted terminal residue O")
    bond_tolerance = _INSERTION_BOND_TOLERANCE
    angle_tolerance = _INSERTION_ANGLE_TOLERANCE
    _require_insertion_geometry(
        abs(_distance(new_c, o_coord) - c_o_length) <= bond_tolerance,
        "inserted terminal C-O bond length is inconsistent",
    )
    measured_angle = _angle_degrees(new_ca, new_c, o_coord)
    _require_insertion_geometry(
        abs(measured_angle - ca_c_o_angle) <= angle_tolerance,
        "inserted terminal CA-C-O angle is inconsistent",
    )
    o_dihedral = _dihedral_degrees(
        suffix_n_target, new_ca, new_c, o_coord
    )
    _require_insertion_geometry(
        _angular_difference_degrees(o_dihedral, 180.0) <= angle_tolerance,
        "inserted terminal O is not anti to suffix N",
    )
    planarity = _dihedral_degrees(
        o_coord, new_c, suffix_n_target, suffix_ca_target
    )
    planarity_deviation = min(
        abs(planarity), abs(abs(planarity) - 180.0)
    )
    _require_insertion_geometry(
        planarity_deviation <= angle_tolerance,
        "O_new-C_new-N_suffix-CA_suffix is not planar",
    )


def _insert_prepared_geometries(
    structure: Structure,
    geos: Sequence[Geo],
    position,
    *,
    chain_id: str,
    model_id: int,
    context: Optional[Dict[str, object]] = None,
) -> Structure:
    """Validate, construct and commit an internal insertion atomically."""
    if context is None:
        context = _validate_insertion_context(
            structure,
            position,
            chain_id=chain_id,
            model_id=model_id,
            count=len(geos),
        )
    chain: Chain = context["chain"]
    position_value: int = context["position"]
    prefix_last: Residue = context["prefix_last"]
    suffix_first: Residue = context["suffix_first"]
    suffix_name: str = context["suffix_name"]
    assigned_ids: List[Tuple[str, int, str]] = context["assigned_ids"]
    if not geos or len(assigned_ids) != len(geos):
        raise ValueError(
            "Insertion geometry count does not match assigned residue IDs"
        )

    suffix_first_geo = geometry(THREE_TO_ONE[suffix_name])
    suffix_residues = list(chain.child_list[position_value:])
    suffix_entries: List[Tuple[Residue, Atom, np.ndarray]] = []
    for residue in suffix_residues:
        for atom in _iter_atoms(residue):
            coord = _coordinate_array(
                atom,
                "suffix residue {} {} atom {}".format(
                    residue.get_resname(),
                    residue.get_id(),
                    atom.get_name(),
                ),
            )
            suffix_entries.append((residue, atom, coord))

    prefix_copy, new_residues = _build_scratch_insertion_residues(
        prefix_last, geos, chain_id
    )
    prefix_o_coord = _coordinate_array(
        prefix_copy["O"], "prefix boundary residue O"
    )

    new_last = new_residues[-1]
    new_last_geo = geos[-1]
    (
        rotation,
        translation,
        suffix_n_target,
        suffix_ca_target,
    ) = _plan_suffix_relocation(
        prefix_last, suffix_first, new_last, suffix_first_geo
    )
    _reposition_inserted_terminal_o(
        new_last, new_last_geo, suffix_n_target, suffix_ca_target
    )

    for residue in new_residues:
        for atom in _iter_atoms(residue):
            _coordinate_array(
                atom,
                "inserted residue {} {} atom {}".format(
                    residue.get_resname(),
                    residue.get_id(),
                    atom.get_name(),
                ),
            )

    transformed_coords: List[np.ndarray] = []
    for residue, atom, coord in suffix_entries:
        transformed = rotation @ coord + translation
        if transformed.shape != (3,) or not np.isfinite(transformed).all():
            raise ValueError(
                "Rigid suffix relocation produced non-finite coordinates "
                "for residue {} {} atom {}".format(
                    residue.get_resname(),
                    residue.get_id(),
                    atom.get_name(),
                )
            )
        transformed_coords.append(transformed)

    prefix_o_before = _coordinate_array(
        prefix_last["O"], "prefix boundary residue O"
    )
    for residue, residue_id in zip(new_residues, assigned_ids):
        residue.id = residue_id

    try:
        for offset, residue in enumerate(new_residues):
            chain.insert(position_value + offset, residue)
        prefix_last["O"].set_coord(prefix_o_coord)
        for (_residue, atom, _coord), transformed in zip(
            suffix_entries, transformed_coords
        ):
            atom.set_coord(transformed)
    except Exception:
        for residue in new_residues:
            residue_id = residue.get_id()
            if chain.has_id(residue_id) and chain[residue_id] is residue:
                chain.detach_child(residue_id)
        prefix_last["O"].set_coord(prefix_o_before)
        for _residue, atom, original_coord in suffix_entries:
            atom.set_coord(original_coord.copy())
        raise
    return structure


def insert_residue(
    structure: Structure,
    residue: Union[Geo, str],
    position: int,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    catalog=None,
    rotamers=None,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> Structure:
    """Insert one residue strictly inside a chain using rigid-suffix relocation.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place. Only the requested model and chain are
        touched; every other model and chain is left unchanged.
    residue : Geo or str
        Residue to insert, either a geometry object or a residue key string
        (standard one-letter code with uppercase L / lowercase D, a built-in
        library product/alias key such as ``"S:phosphorylation"``, a custom
        ``"custom:<ID>"`` key or a catalog-backed CCD key when ``catalog`` is
        supplied). ``ACE`` and ``NME`` caps are rejected: caps can only be
        added at a terminus with :func:`append_residue`.
    position : int
        0-based insertion position: the number of existing residues before
        the inserted residue. Insertion is strictly internal, so
        ``1 <= position < len(chain)`` is required. Use
        :func:`append_residue` with ``terminus="N"`` for position 0 and with
        the default C terminus for appending at the end.
    chain_id : str, optional
        Chain to modify (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` and
        catalog-backed CCD ``"ccd:<ID>"`` residue keys in addition to
        standard and built-in library keys.
    rotamers : mapping or list/tuple, optional
        Rotamer angles for the inserted residue. Either a mapping
        ``{0: [angles...]}`` using the same index convention as
        :func:`insert_residues` or directly a list/tuple of finite angles.
        The residue must support rotamers and the angle count must match its
        geometry; invalid values raise ``ValueError`` before modification.
        When ``residue`` is a :class:`Geo` object, rotamers are applied to a
        private deep copy and the caller's geometry object is not mutated.
    stereoisomers : dict, optional
        Optional mapping from 0-based inserted-residue index to
        ``"default"`` or ``"alternate"``; for a single residue only index
        ``0`` is valid. The mapped residue must be an eligible built-in
        library product; ``"alternate"`` is applied before ``rotamers``.
        Invalid mappings raise ``ValueError`` before modification.

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        If ``position`` is not an integer in ``1 <= position < len(chain)``,
        if the model or chain is missing, if the prefix residue before
        ``position`` or the suffix residue at ``position`` is not one of the
        20 standard amino acids carrying N/CA/C/O (caps, hetero, library/
        custom/CCD and incomplete residues are rejected as insertion
        boundaries), if the inserted residue is invalid or is a cap, if a
        custom/CCD key cannot be resolved, if rotamers are invalid, if the
        new residue IDs cannot be assigned without renumbering existing
        residues, or if the insertion geometry cannot be constructed. On any
        error the input structure is unchanged.

    Notes
    -----
    Insertion is the opt-in rigid-suffix relocation operation (the only
    insertion mode). Residues strictly before ``position`` keep every atom
    coordinate, residue ID and insertion code, except that the prefix
    terminal residue's carbonyl ``O`` is repositioned exactly as by normal
    C-terminal :func:`append_residue` semantics so the first new peptide bond
    is planar. The new residue is built on the prefix with the normal
    C-terminal builder geometry. Every residue from ``position`` to the end
    of the chain is then moved as one rigid body (proper rotation plus
    translation), preserving all suffix internal bond lengths, angles and
    dihedrals, rotamers, atom names and elements, residue IDs and insertion
    codes, ``OXT`` and chain/model membership.

    The suffix rigid transform is derived from the suffix first residue
    N/CA/C and the new terminal residue N/CA/C so that the new peptide bond
    has the suffix residue's standard peptide-bond length and angles, a trans
    omega (``CA_new-C_new-N_suffix-CA_suffix`` near 180 degrees), and a planar
    peptide group (``O_new-C_new-N_suffix-CA_suffix`` near 0/180 degrees).
    The remaining torsional degrees of freedom are fixed deterministically by
    preserving the original backbone torsions adjacent to the replaced
    peptide bond: the new
    ``N_new-CA_new-C_new-N_suffix`` dihedral equals the original
    ``N_prefix-CA_prefix-C_prefix-N_suffix`` dihedral, and the new
    ``C_new-N_suffix-CA_suffix-C_suffix`` dihedral equals the original
    ``C_prefix-N_suffix-CA_suffix-C_suffix`` dihedral. The new terminal
    residue's carbonyl ``O`` is repositioned anti to the suffix ``N`` (with
    its spec side-chain atoms recomputed if it is a spec residue) so the new
    peptide plane is planar.

    Existing residue numbers are never renumbered. New residue IDs are
    deterministic and collision-free: if the prefix and suffix boundary
    residue numbers leave an integer gap large enough for the inserted
    residues, the smallest unused integer numbers in that gap are assigned
    with blank insertion codes; otherwise single-character insertion codes at
    the prefix residue number are assigned in ascending order after the
    prefix insertion code (and before the suffix insertion code when both
    boundaries share the same number). Insertion codes are chosen from
    ``A-Z`` then ``a-z``; if neither a large enough integer gap nor enough
    unused insertion codes exist, ``ValueError`` is raised before any
    change. The chain residue list keeps prefix, inserted and suffix order,
    and PDB/mmCIF round-trips preserve the assigned IDs and order.

    All validation, geometry construction and rigid-transform derivation are
    completed before the input structure is modified, so failures are
    atomic. The structure header is not modified.
    """
    context = _validate_insertion_context(
        structure,
        position,
        chain_id=chain_id,
        model_id=model_id,
        count=1,
    )
    geo = _prepare_single_insert_geometry(
        residue, catalog, rotamers, stereoisomers=stereoisomers
    )
    return _insert_prepared_geometries(
        structure,
        [geo],
        context["position"],
        chain_id=chain_id,
        model_id=model_id,
        context=context,
    )


def insert_residues(
    structure: Structure,
    sequence: Union[str, Sequence[str]],
    position: int,
    *,
    chain_id: str = "A",
    model_id: int = 0,
    catalog=None,
    rotamers: Optional[Dict[int, Sequence[float]]] = None,
    secondary_structure: Optional[Union[str, Sequence]] = None,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> Structure:
    """Insert a sequence of residues strictly inside a chain.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Structure to modify in place. Only the requested model and chain are
        touched; every other model and chain is left unchanged.
    sequence : str or list/tuple of str
        One-letter amino acid sequence (uppercase L, lowercase D), or a
        list/tuple of standard and/or library residue keys such as
        ``["A", "S:phosphorylation", "K"]`` (or custom keys such as
        ``"custom:MYRES"`` and catalog-backed CCD keys when ``catalog`` is
        supplied). The inserted residues keep the given order. ``ACE`` and
        ``NME`` caps are rejected: caps can only be added at a terminus.
    position : int
        0-based insertion position: the number of existing residues before
        the inserted block. Insertion is strictly internal, so
        ``1 <= position < len(chain)`` is required. Use
        :func:`append_residues` with ``terminus="N"`` for position 0 and with
        the default C terminus for appending at the end.
    chain_id : str, optional
        Chain to modify (default ``"A"``).
    model_id : int, optional
        Model containing the chain (default 0).
    catalog : ResidueCatalog, optional
        Optional residue catalog supplying custom ``"custom:<ID>"`` and
        catalog-backed CCD ``"ccd:<ID>"`` residue keys in addition to
        standard and built-in library keys.
    rotamers : dict, optional
        Mapping from 0-based index in ``sequence`` to a list/tuple of
        rotamer angles for that inserted residue. Validation and parent
        remapping follow :func:`append_residues`; invalid mappings raise
        ``ValueError`` before the structure is modified.
    stereoisomers : dict, optional
        Mapping from 0-based index in ``sequence`` to ``"default"`` or
        ``"alternate"``. Only eligible built-in library products are accepted;
        ``"alternate"`` applies the alternate stereoisomer geometry before
        secondary structure and rotamers. Invalid mappings raise
        ``ValueError`` before the structure is modified.
    secondary_structure : str or list/tuple, optional
        Backbone preset applied to the inserted residues with the same
        semantics as :func:`append_residues` and
        :func:`PeptideConstructor.api.build_peptide`. ``None`` (default) and
        ``"l"`` keep the geometry defaults; ``"a"``/``"b"``/``"la"``/``"lb"``
        apply one preset to every inserted residue, and a list/tuple must
        contain one preset or explicit ``(phi, psi_im1)`` pair per inserted
        residue.

    Returns
    -------
    Bio.PDB.Structure.Structure
        The same structure instance, modified in place.

    Raises
    ------
    ValueError
        For the same invalid inputs as :func:`insert_residue` (position,
        model/chain, boundary residues, sequence keys, catalog, rotamers,
        secondary structure, numbering or geometry). On any error the input
        structure is unchanged.

    Notes
    -----
    The geometry policy, rigid-suffix convention, numbering policy and
    failure atomicity are identical to :func:`insert_residue`. The sequence
    is built in the given order onto the prefix; all suffix residues from
    ``position`` to the end are moved together by one proper rigid transform.
    ``secondary_structure=None`` is equivalent to ``"l"`` (keep defaults).
    """
    _validate_insert_sequence(sequence, catalog)
    context = _validate_insertion_context(
        structure,
        position,
        chain_id=chain_id,
        model_id=model_id,
        count=len(sequence),
    )
    ss_value = "l" if secondary_structure is None else secondary_structure
    ss_entries = normalize_secondary_structure(ss_value, len(sequence))
    rotamer_map = validate_rotamers(
        rotamers, len(sequence), sequence, catalog
    )
    stereoisomer_map = validate_stereoisomers_mapping(
        stereoisomers, sequence, catalog
    )
    warn_d_preset(sequence, ss_entries, catalog)
    warn_proline(sequence, ss_entries, catalog)
    geos = _build_append_geometries(
        sequence,
        ss_entries,
        rotamer_map,
        catalog,
        stereoisomers=stereoisomer_map,
    )
    return _insert_prepared_geometries(
        structure,
        geos,
        context["position"],
        chain_id=chain_id,
        model_id=model_id,
        context=context,
    )
