"""Optional chemistry post-processing and metadata access for peptide models.

This module provides two independent, explicitly scoped capabilities:

1. **Optional RDKit post-processing backend** for standard amino-acid
   peptide chains (:func:`postprocess_structure`,
   :func:`postprocess_structure_with_report`, :func:`rdkit_available`).
   RDKit is an *optional* dependency: it is imported lazily inside the
   functions that need it, never at module import time, and a missing RDKit
   installation raises a clear ``ImportError``.

   The RDKit backend is deliberately restricted to a single selected chain
   in a single selected model whose residues are all standard PDB amino
   acids (ALA, ARG, ASN, ASP, CYS, GLN, GLU, GLY, HIS, ILE, LEU, LYS, MET,
   PHE, PRO, SER, THR, TRP, TYR, VAL) with the standard heavy-atom set
   (``N``, ``CA``, ``C``, ``O``, the standard side-chain heavy atoms and a
   terminal ``OXT`` on the last residue). Caps (``ACE``/``NME``), hetero
   atoms/waters, modified/library/CCD/custom residues (for example Qxx/Rxx
   products, ``SEP``, ``HYP``, ``MSE``), missing/extra heavy atoms, input
   hydrogens, alternate locations and non-standard elements are rejected
   with a clear ``ValueError`` naming the offending residue/atom. Only the
   selected chain is modified; all other chains and models are returned
   unchanged inside a deep copy, and the input structure is never mutated.

   D-amino acids use the same standard PDB three-letter names as L amino
   acids; their configuration is encoded only in the 3D coordinates.
   RDKit perceives stereochemistry from coordinates, and the backend
   verifies the signed volume ``N-CA-C-CB`` of every non-Gly residue before
   and after processing so that a force-field optimisation cannot silently
   invert a CA stereocenter. Residue names are never changed; no automatic
   D/L relabelling is performed.

   With ``add_hydrogens=True`` RDKit ``AddHs(addCoords=True)`` adds explicit
   hydrogen atoms in RDKit's perceived neutral protonation state, and the
   new atoms are written back with unique per-residue names ``H1``,
   ``H2``, ... (avoiding collisions with existing heavy-atom names),
   element ``H``, occupancy ``1.0`` and B-factor ``0.0``. Existing heavy
   atoms keep their names, order, elements, occupancy and B-factor; their
   coordinates are kept bit-identical when ``optimize=False`` and updated
   from RDKit when ``optimize=True``. With ``optimize=True`` (which requires
   ``add_hydrogens=True``) the structure is minimised with RDKit's
   ``MMFF94`` (default) or ``UFF`` force field and the single-point energies
   before/after, convergence flag and iteration limit are reported.
   ``max_iters`` must be an integer in 1..1000000
   (:data:`MAX_OPTIMIZATION_ITERATIONS`). A request with both
   ``add_hydrogens=False`` and ``optimize=False`` is a true no-op: an
   unmodified deep copy is returned and a report is produced without
   importing RDKit or applying the standard-chain restrictions. The
   selected model/chain scope is still validated (so a multi-chain model
   without an explicit ``chain_id`` still raises ``ValueError``), the
   report's ``restriction`` is the literal
   ``"none (no-op: standard-chain restriction not applied)"``, and the
   report's ``backend`` records the requested/default backend while
   ``rdkit_version`` is ``None`` because RDKit was not imported.

   Scientific caveats: this is a convenience interface for standard
   peptides. Force-field energies are RDKit single-point values in
   ``kcal/mol`` (RDKit's MMFF/UFF convention), not a validation of
   conformational quality, energetic ranking or physical accuracy. No
   pH/protonation/tautomer model is applied (RDKit's neutral valence
   perception is used), no net formal charges are accepted, and
   modified/CCD/ligand chemistry would require external tools and properly
   parameterised force fields, which are outside this module's scope.

2. **Pluggable post-processor contract** (:func:`run_postprocessor`,
   :func:`validate_postprocessed_structure`) for external energy
   minimisation or conformation optimisation code. A post-processor is a
   callable (or an object with a callable ``postprocess(structure)`` method)
   that receives a deep copy of the input ``Bio.PDB.Structure`` and returns
   a ``Bio.PDB.Structure``. The contract preserves model/chain/residue
   topology, residue count/order/IDs/names, the original atom names/order/
   elements (coordinates may change), requires finite coordinates and
   unique atom names within each residue, and allows additional atoms
   (for example hydrogens) to be appended. Validation failures raise a
   clear ``ValueError``; the original input structure is never passed to
   the post-processor.

3. **Chemistry metadata access** (:func:`chemistry_metadata_for_key`):
   returns a JSON-safe summary of available chemistry metadata for a
   standard residue, library product, custom residue or resolved CCD
   component. For CCD components the provenance ``chem_comp_metadata``
   (formal charges, leaving atoms, bond orders, aromatic bonds) is copied
   as parsed metadata; these values are not a protonation/charge model.
   Built-in library products and custom residues store only a heavy-atom
   placement tree plus provenance, so their metadata is reported as absent
   unless a custom provenance explicitly carries ``chem_comp_metadata``.
"""

from __future__ import annotations

import copy
import io
import json
import math
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBIO
from Bio.PDB.Atom import Atom
from Bio.PDB.Structure import Structure

from . import residue_library
from .constants import BACKBONE_ATOM_NAMES, CAP_RESIDUES, THREE_TO_ONE
from .residue_spec import ResidueSpec

__all__ = [
    "MAX_OPTIMIZATION_ITERATIONS",
    "chemistry_metadata_for_key",
    "postprocess_structure",
    "postprocess_structure_with_report",
    "rdkit_available",
    "run_postprocessor",
    "validate_postprocessed_structure",
]

# Backward-compatible aliases for the shared symbol tables in
# :mod:`PeptideConstructor.constants`.
_STANDARD_AA_PDB_TO_ONE = THREE_TO_ONE
_STANDARD_PDB_NAMES = tuple(sorted(THREE_TO_ONE))
_CAP_NAMES = CAP_RESIDUES
_BACKBONE_ELEMENTS = dict(zip(BACKBONE_ATOM_NAMES, ("N", "C", "C", "O")))
_STANDARD_RING_CLOSURE_BONDS = {
    "F": (("CE2", "CZ"),),
    "Y": (("CE2", "CZ"),),
    "H": (("CE1", "NE2"),),
    "P": (("N", "CD"),),
    "W": (("NE1", "CE2"), ("CZ3", "CH2")),
}
_ALLOWED_BACKENDS = ("rdkit",)
_ALLOWED_FORCE_FIELDS = {"MMFF94": "MMFF94", "UFF": "UFF"}
_ENERGY_UNIT = "kcal/mol"
MAX_OPTIMIZATION_ITERATIONS = 1_000_000


# ---------------------------------------------------------------------------
# Validation helpers
# ---------------------------------------------------------------------------


def _validate_bool(value, label: str) -> bool:
    if not isinstance(value, bool):
        raise ValueError(
            "{} must be a bool, got {!r}".format(label, value)
        )
    return value


def _validate_int(
    value,
    label: str,
    *,
    minimum: Optional[int] = None,
    maximum: Optional[int] = None,
) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(
            "{} must be an integer, got {!r}".format(label, value)
        )
    if minimum is not None and value < minimum:
        message = "{} must be >= {}, got {!r}".format(label, minimum, value)
        if maximum is not None:
            message += " (allowed range: {}..{})".format(minimum, maximum)
        raise ValueError(message)
    if maximum is not None and value > maximum:
        lower = minimum if minimum is not None else "-inf"
        raise ValueError(
            "{} must be <= {}, got {!r} (allowed range: {}..{})".format(
                label, maximum, value, lower, maximum
            )
        )
    return value


def _validate_structure(structure, label: str = "structure") -> Structure:
    if not isinstance(structure, Structure):
        raise ValueError(
            "{} must be a Bio.PDB Structure, got {}".format(
                label, type(structure).__name__
            )
        )
    return structure


def _validate_backend(backend) -> str:
    if not isinstance(backend, str) or not backend.strip():
        raise ValueError(
            "backend must be one of {}; got {!r}".format(
                ", ".join(repr(item) for item in _ALLOWED_BACKENDS), backend
            )
        )
    normalized = backend.strip().lower()
    if normalized not in _ALLOWED_BACKENDS:
        raise ValueError(
            "Unsupported post-processing backend {!r}; supported backends: "
            "{}".format(backend, ", ".join(_ALLOWED_BACKENDS))
        )
    return normalized


def _validate_force_field(force_field) -> str:
    if not isinstance(force_field, str) or not force_field.strip():
        raise ValueError(
            "force_field must be one of {}; got {!r}".format(
                ", ".join(sorted(_ALLOWED_FORCE_FIELDS)), force_field
            )
        )
    normalized = force_field.strip().upper()
    if normalized not in _ALLOWED_FORCE_FIELDS:
        raise ValueError(
            "Unsupported force_field {!r}; supported values: {}".format(
                force_field, ", ".join(sorted(_ALLOWED_FORCE_FIELDS))
            )
        )
    return _ALLOWED_FORCE_FIELDS[normalized]


def _structure_model_ids(structure: Structure) -> List[Any]:
    return [model.id for model in structure.get_models()]


def _resolve_scope(
    structure: Structure, model_id: int, chain_id: Optional[str]
) -> Tuple[Any, Any, str]:
    model_id = _validate_int(model_id, "model_id")
    model_ids = _structure_model_ids(structure)
    if model_id not in model_ids:
        raise ValueError(
            "Model {} not found in structure (available models: {})".format(
                model_id, model_ids
            )
        )
    try:
        model = structure[model_id]
    except (KeyError, TypeError) as error:
        raise ValueError(
            "Model {} not found in structure (available models: {})".format(
                model_id, model_ids
            )
        ) from error
    chains = list(model.get_chains())
    chain_ids = [chain.id for chain in chains]
    if not chains:
        raise ValueError(
            "Model {} contains no chains".format(model_id)
        )
    if chain_id is None:
        if len(chains) != 1:
            raise ValueError(
                "Model {} contains multiple chains ({}); specify chain_id "
                "explicitly".format(model_id, chain_ids)
            )
        selected_chain_id = chain_ids[0]
    else:
        if not isinstance(chain_id, str) or not chain_id.strip():
            raise ValueError(
                "chain_id must be a non-empty string or None, got {!r}"
                .format(chain_id)
            )
        if chain_id not in chain_ids:
            raise ValueError(
                "Chain {!r} not found in model {} (available chains: {})"
                .format(chain_id, model_id, chain_ids)
            )
        selected_chain_id = chain_id
    try:
        chain = model[selected_chain_id]
    except (KeyError, TypeError) as error:
        raise ValueError(
            "Chain {!r} not found in model {} (available chains: {})"
            .format(selected_chain_id, model_id, chain_ids)
        ) from error
    return model, chain, selected_chain_id


def _atom_coords_finite(atom) -> bool:
    try:
        raw = atom.get_coord()
        values = [float(raw[index]) for index in range(3)]
    except (TypeError, ValueError, IndexError):
        return False
    return all(math.isfinite(value) for value in values)


def _normalized_element(atom) -> str:
    return (atom.element or "").strip().upper()


def _expected_residue_atoms(
    resname: str, is_last: bool
) -> Tuple[List[str], Dict[str, str]]:
    one_letter = _STANDARD_AA_PDB_TO_ONE[resname]
    try:
        sidechain_atoms = residue_library.get_parent_sidechain_atoms(
            one_letter
        )
    except (FileNotFoundError, OSError, ValueError) as error:
        raise ValueError(
            "Cannot determine standard heavy atoms for residue {!r}: {}"
            .format(resname, error)
        ) from error
    expected_elements: Dict[str, str] = {}
    ordered_names: List[str] = []
    for name in BACKBONE_ATOM_NAMES:
        ordered_names.append(name)
        expected_elements[name] = _BACKBONE_ELEMENTS[name]
    for atom_spec in sidechain_atoms:
        ordered_names.append(atom_spec.name)
        expected_elements[atom_spec.name] = atom_spec.element.strip().upper()
    if is_last:
        ordered_names.append("OXT")
        expected_elements["OXT"] = "O"
    return ordered_names, expected_elements


def _validate_standard_chain(chain, model_id: int, chain_id: str) -> List[Dict[str, Any]]:
    """Validate the selected chain and return ordered residue records."""
    residues = list(chain.get_residues())
    if not residues:
        raise ValueError(
            "Chain {!r} in model {} contains no residues".format(
                chain_id, model_id
            )
        )
    # First pass: reject any non-standard/cap/hetero residue before atom
    # checks so a trailing water/ligand is reported as such rather than as a
    # terminal-OXT problem on the preceding peptide residue.
    residue_identities = []
    seen_residue_ids = set()
    for position, residue in enumerate(residues):
        try:
            residue_id = tuple(residue.id)
            resname = residue.get_resname().strip()
        except (AttributeError, TypeError) as error:
            raise ValueError(
                "Malformed residue at position {} in chain {!r}: {}"
                .format(position, chain_id, error)
            ) from error
        if residue_id in seen_residue_ids:
            raise ValueError(
                "Duplicate residue identifier {} in chain {!r} (model {})"
                .format(residue_id, chain_id, model_id)
            )
        seen_residue_ids.add(residue_id)
        if resname in _CAP_NAMES:
            raise ValueError(
                "Unsupported cap residue {!r} (id {}) at position {} in "
                "chain {!r} (model {}): the RDKit backend supports only "
                "standard 20 amino-acid residues without ACE/NME caps; "
                "remove caps or use an external tool with cap parameters"
                .format(resname, residue_id, position, chain_id, model_id)
            )
        if resname not in _STANDARD_AA_PDB_TO_ONE:
            raise ValueError(
                "Unsupported residue {!r} (id {}) at position {} in chain "
                "{!r} (model {}): the RDKit backend supports only the 20 "
                "standard PDB amino-acid residues; hetero atoms, modified/"
                "library/CCD/custom residues (e.g. Qxx/Rxx products, SEP, "
                "HYP) require external tools and force-field parameters"
                .format(resname, residue_id, position, chain_id, model_id)
            )
        flag = residue_id[0] if len(residue_id) == 3 else None
        if flag != " ":
            raise ValueError(
                "Residue {!r} (id {}) at position {} in chain {!r} (model "
                "{}) is a hetero/non-polymer residue (id flag {!r}); only "
                "standard polymer amino-acid residues are supported".format(
                    resname, residue_id, position, chain_id, model_id, flag
                )
            )
        residue_identities.append((position, residue, residue_id, resname))

    records = []
    n_residues = len(residues)
    for position, residue, residue_id, resname in residue_identities:
        is_last = position == n_residues - 1
        ordered_names, expected_elements = _expected_residue_atoms(
            resname, is_last
        )
        expected_set = set(ordered_names)
        atoms = list(residue.get_atoms())
        if not atoms:
            raise ValueError(
                "Residue {!r} (id {}) in chain {!r} (model {}) contains no "
                "atoms".format(resname, residue_id, chain_id, model_id)
            )
        names: List[str] = []
        name_to_atom: Dict[str, Any] = {}
        for atom in atoms:
            raw_name = atom.get_name()
            name = raw_name.strip() if isinstance(raw_name, str) else raw_name
            if not isinstance(name, str) or not name:
                raise ValueError(
                    "Residue {!r} (id {}) in chain {!r} has an atom with an "
                    "invalid name {!r}".format(
                        resname, residue_id, chain_id, raw_name
                    )
                )
            if name in name_to_atom:
                raise ValueError(
                    "Residue {!r} (id {}) in chain {!r} (model {}) has "
                    "duplicate atom name {!r}".format(
                        resname, residue_id, chain_id, model_id, name
                    )
                )
            altloc = atom.get_altloc()
            if altloc not in (" ", "", None):
                raise ValueError(
                    "Atom {!r} in residue {!r} (id {}) chain {!r} has "
                    "alternate location {!r}; alternate locations are not "
                    "supported by the RDKit backend".format(
                        name, resname, residue_id, chain_id, altloc
                    )
                )
            element = _normalized_element(atom)
            if element in ("H", "D", "T"):
                raise ValueError(
                    "Residue {!r} (id {}) in chain {!r} (model {}) contains "
                    "hydrogen/deuterium atom {!r} (element {!r}); provide a "
                    "heavy-atom standard peptide structure (AddHs is handled "
                    "by the backend)".format(
                        resname, residue_id, chain_id, model_id, name, element
                    )
                )
            if element not in ("C", "N", "O", "S"):
                raise ValueError(
                    "Atom {!r} in residue {!r} (id {}) has unsupported "
                    "element {!r}; standard amino-acid heavy atoms are "
                    "C/N/O/S only".format(
                        name, resname, residue_id, element or "(empty)"
                    )
                )
            if not _atom_coords_finite(atom):
                raise ValueError(
                    "Atom {!r} in residue {!r} (id {}) chain {!r} has "
                    "non-finite coordinates".format(
                        name, resname, residue_id, chain_id
                    )
                )
            names.append(name)
            name_to_atom[name] = atom

        missing = [name for name in ordered_names if name not in name_to_atom]
        extra = [name for name in names if name not in expected_set]
        if missing or extra:
            details = []
            if missing:
                details.append("missing {}".format(missing))
            if extra:
                details.append("unexpected {}".format(extra))
            if is_last and "OXT" in missing:
                raise ValueError(
                    "C-terminal residue {!r} (id {}) in chain {!r} is "
                    "missing the terminal OXT atom; the RDKit backend "
                    "requires an explicitly terminated standard C-terminus "
                    "(OXT) to avoid ambiguous carbonyl chemistry (found {})"
                    .format(resname, residue_id, chain_id, ",".join(details))
                )
            raise ValueError(
                "Residue {!r} (id {}) in chain {!r} (model {}) does not "
                "match the standard heavy-atom atom set ({}); only complete "
                "standard residues are supported".format(
                    resname, residue_id, chain_id, model_id, "; ".join(details)
                )
            )
        for name, atom in name_to_atom.items():
            element = _normalized_element(atom)
            expected_element = expected_elements[name]
            if element != expected_element:
                raise ValueError(
                    "Atom {!r} in residue {!r} (id {}) chain {!r} has "
                    "element {!r}, expected {!r} for a standard residue"
                    .format(
                        name, resname, residue_id, chain_id, element,
                        expected_element,
                    )
                )
        records.append(
            {
                "position": position,
                "residue": residue,
                "residue_id": residue_id,
                "resname": resname,
                "one_letter": _STANDARD_AA_PDB_TO_ONE[resname],
                "atoms": atoms,
                "names": names,
                "name_to_atom": name_to_atom,
                "expected_names": ordered_names,
                "expected_elements": expected_elements,
                "is_last": is_last,
            }
        )
    return records


def _atom_key(record: Dict[str, Any], atom_name: str) -> Tuple[Any, ...]:
    residue_id = record["residue_id"]
    resseq = residue_id[1]
    icode = residue_id[2] if len(residue_id) > 2 else ""
    if isinstance(icode, str):
        icode = icode.strip()
    else:
        icode = ""
    return (int(resseq), icode, record["resname"], atom_name)


def _expected_heavy_bonds(records: Sequence[Dict[str, Any]]):
    bonds = set()
    for record in records:
        resname = record["resname"]
        one_letter = record["one_letter"]
        key = lambda name, rec=record: _atom_key(rec, name)
        for first, second in (("N", "CA"), ("CA", "C"), ("C", "O")):
            bonds.add(tuple(sorted((key(first), key(second)))))
        if record["is_last"]:
            bonds.add(tuple(sorted((key("C"), key("OXT")))))
        for atom_spec in residue_library.get_parent_sidechain_atoms(
            one_letter
        ):
            bonds.add(
                tuple(
                    sorted(
                        (key(atom_spec.name), key(atom_spec.refs[2]))
                    )
                )
            )
        for first, second in _STANDARD_RING_CLOSURE_BONDS.get(
            one_letter.upper(), ()
        ):
            bonds.add(tuple(sorted((key(first), key(second)))))
    for index in range(len(records) - 1):
        first_record = records[index]
        second_record = records[index + 1]
        bonds.add(
            tuple(
                sorted(
                    (
                        _atom_key(first_record, "C"),
                        _atom_key(second_record, "N"),
                    )
                )
            )
        )
    return bonds


def _chain_pdb_block(
    structure: Structure, model_id: int, chain_id: str
) -> str:
    class _ChainSelect:
        def accept_model(self, model):
            return model.id == model_id

        def accept_chain(self, chain):
            return chain.id == chain_id

        def accept_residue(self, residue):
            return True

        def accept_atom(self, atom):
            return True

    handle = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    try:
        pdb_io.save(handle, select=_ChainSelect())
    except Exception as error:
        raise ValueError(
            "Could not serialize chain {!r} of model {} to PDB for RDKit "
            "post-processing: {}".format(chain_id, model_id, error)
        ) from error
    return handle.getvalue()


def _rdindex_key(atom) -> Optional[Tuple[Any, ...]]:
    info = atom.GetPDBResidueInfo()
    if info is None:
        return None
    raw_name = info.GetName()
    raw_resname = info.GetResidueName()
    raw_icode = info.GetInsertionCode()
    name = raw_name.strip() if isinstance(raw_name, str) else raw_name
    resname = (
        raw_resname.strip() if isinstance(raw_resname, str) else raw_resname
    )
    icode = raw_icode.strip() if isinstance(raw_icode, str) else (raw_icode or "")
    try:
        resnum = int(info.GetResidueNumber())
    except (TypeError, ValueError) as error:
        raise ValueError(
            "RDKit returned an invalid residue number for atom {!r}".format(
                raw_name
            )
        ) from error
    return (resnum, icode, resname, name)


def _require_rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        import rdkit as _rdkit
    except ImportError as error:
        raise ImportError(
            "RDKit is required for the optional RDKit post-processing "
            "backend (postprocess_structure / postprocess_structure_with_report), "
            "but RDKit is not installed or could not be imported. Install "
            "RDKit (for example `pip install rdkit`) or use the pluggable "
            "run_postprocessor interface with your own backend."
        ) from error
    version = getattr(_rdkit, "__version__", "unknown")
    return Chem, AllChem, str(version)


def rdkit_available() -> bool:
    """Return whether the optional RDKit dependency can be imported.

    Calling this function does perform the lazy import; importing
    :mod:`PeptideConstructor.chemistry` itself does not.
    """
    try:
        _require_rdkit()
    except ImportError:
        return False
    return True


def _parse_chain_with_rdkit(
    Chem, structure: Structure, model_id: int, chain_id: str, records
):
    pdb_block = _chain_pdb_block(structure, model_id, chain_id)
    try:
        mol = Chem.MolFromPDBBlock(
            pdb_block,
            sanitize=True,
            removeHs=False,
            proximityBonding=True,
        )
    except Exception as error:
        raise ValueError(
            "RDKit failed to parse selected chain {!r} (model {}) as a "
            "standard peptide: {}".format(chain_id, model_id, error)
        ) from error
    if mol is None:
        raise ValueError(
            "RDKit could not parse selected chain {!r} (model {}) as a "
            "standard peptide; check standard atom naming, geometry and "
            "connectivity".format(chain_id, model_id)
        )
    if mol.GetNumConformers() < 1:
        raise ValueError(
            "RDKit parsed selected chain {!r} (model {}) without a 3D "
            "conformer".format(chain_id, model_id)
        )
    key_to_location: Dict[Tuple[Any, ...], Tuple[int, str]] = {}
    for record in records:
        for atom_name in record["names"]:
            key = _atom_key(record, atom_name)
            if key in key_to_location:
                raise ValueError(
                    "Duplicate atom identity {} in selected chain {!r}"
                    .format(key, chain_id)
                )
            key_to_location[key] = (record["position"], atom_name)
    if mol.GetNumAtoms() != len(key_to_location):
        raise ValueError(
            "RDKit parsed {} heavy atom(s) from chain {!r}, expected {}; "
            "refusing to continue because atom mapping would be incomplete"
            .format(mol.GetNumAtoms(), chain_id, len(key_to_location))
        )
    rd_idx_to_key: Dict[int, Tuple[Any, ...]] = {}
    for atom in mol.GetAtoms():
        key = _rdindex_key(atom)
        if key is None or key not in key_to_location:
            raise ValueError(
                "RDKit parsed an unexpected atom from chain {!r}: key {!r}"
                .format(chain_id, key)
            )
        if key in rd_idx_to_key.values():
            raise ValueError(
                "RDKit parsed duplicate atom identity {} in chain {!r}"
                .format(key, chain_id)
            )
        element = atom.GetSymbol().strip().upper()
        expected_element = records[key_to_location[key][0]][
            "expected_elements"
        ][key_to_location[key][1]]
        if element != expected_element:
            raise ValueError(
                "RDKit element {!r} for atom {} in chain {!r} does not match "
                "expected element {!r}".format(
                    element, key, chain_id, expected_element
                )
            )
        if atom.GetFormalCharge() != 0:
            raise ValueError(
                "RDKit perceived formal charge {} on atom {} in chain {!r}; "
                "only neutral standard peptide chains are supported".format(
                    atom.GetFormalCharge(), key, chain_id
                )
            )
        rd_idx_to_key[atom.GetIdx()] = key
    if len(rd_idx_to_key) != len(key_to_location):
        raise ValueError(
            "RDKit atom mapping for chain {!r} is incomplete ({} of {})"
            .format(chain_id, len(rd_idx_to_key), len(key_to_location))
        )
    # Connectivity check against expected standard heavy-atom bonds.
    expected_bonds = _expected_heavy_bonds(records)
    actual_bonds = set()
    for bond in mol.GetBonds():
        begin_key = rd_idx_to_key[bond.GetBeginAtomIdx()]
        end_key = rd_idx_to_key[bond.GetEndAtomIdx()]
        actual_bonds.add(tuple(sorted((begin_key, end_key))))
    unexpected = actual_bonds - expected_bonds
    if unexpected:
        example = sorted(unexpected)[0]
        raise ValueError(
            "RDKit perceived unexpected bond(s) in chain {!r} (for example "
            "{}--{}); the selected chain does not match standard peptide "
            "connectivity".format(chain_id, example[0], example[1])
        )
    missing = expected_bonds - actual_bonds
    if missing:
        example = sorted(missing)[0]
        raise ValueError(
            "RDKit did not perceive expected standard bond(s) in chain {!r} "
            "(for example {}--{}); the selected chain geometry/connectivity "
            "is not a complete standard peptide".format(
                chain_id, example[0], example[1]
            )
        )
    fragments = Chem.GetMolFrags(mol, asMols=False)
    if len(fragments) != 1:
        raise ValueError(
            "Selected chain {!r} (model {}) parsed as {} disconnected "
            "fragments; a single connected standard peptide chain is "
            "required".format(chain_id, model_id, len(fragments))
        )
    return mol, rd_idx_to_key, key_to_location


def _hydrogens_after_add_hs(
    Chem, mol, mh, key_to_location
):
    """Map heavy atoms in ``mh`` and group newly added H atoms by residue."""
    heavy_keys = set(key_to_location)
    mh_idx_to_key: Dict[int, Tuple[Any, ...]] = {}
    for atom in mh.GetAtoms():
        key = _rdindex_key(atom)
        if key is not None and key in heavy_keys:
            if atom.GetIdx() in mh_idx_to_key:
                raise ValueError("Duplicate heavy atom index after AddHs")
            mh_idx_to_key[atom.GetIdx()] = key
        elif key is not None:
            raise ValueError(
                "AddHs produced an unexpected atom with PDB residue info {}"
                .format(key)
            )
    if len(mh_idx_to_key) != len(heavy_keys):
        raise ValueError(
            "AddHs did not preserve all heavy atoms ({} of {})".format(
                len(mh_idx_to_key), len(heavy_keys)
            )
        )
    heavy_indices = set(mh_idx_to_key)
    hydrogen_records: List[Dict[str, Any]] = []
    for atom in mh.GetAtoms():
        if atom.GetIdx() in heavy_indices:
            if atom.GetSymbol().strip().upper() not in ("C", "N", "O", "S"):
                raise ValueError(
                    "Unexpected heavy atom symbol {!r} after AddHs".format(
                        atom.GetSymbol()
                    )
                )
            if atom.GetFormalCharge() != 0:
                raise ValueError(
                    "AddHs produced formal charge {} on atom {}".format(
                        atom.GetFormalCharge(), mh_idx_to_key[atom.GetIdx()]
                    )
                )
            continue
        if atom.GetSymbol().strip().upper() != "H":
            raise ValueError(
                "AddHs added non-hydrogen atom with symbol {!r}".format(
                    atom.GetSymbol()
                )
            )
        neighbors = list(atom.GetNeighbors())
        if len(neighbors) != 1:
            raise ValueError(
                "Added hydrogen at index {} has {} heavy neighbours; "
                "expected exactly one".format(
                    atom.GetIdx(), len(neighbors)
                )
            )
        neighbor = neighbors[0]
        if neighbor.GetIdx() not in mh_idx_to_key:
            raise ValueError(
                "Added hydrogen at index {} is not bonded to a mapped heavy "
                "atom".format(atom.GetIdx())
            )
        parent_key = mh_idx_to_key[neighbor.GetIdx()]
        residue_position = key_to_location[parent_key][0]
        hydrogen_records.append(
            {
                "index": atom.GetIdx(),
                "parent_key": parent_key,
                "residue_position": residue_position,
            }
        )
    return mh_idx_to_key, hydrogen_records


def _assign_hydrogen_names(
    records, hydrogen_records
) -> Dict[int, str]:
    by_residue: Dict[int, List[Dict[str, Any]]] = {}
    for record in hydrogen_records:
        by_residue.setdefault(record["residue_position"], []).append(record)
    assigned: Dict[int, str] = {}
    for position, items in by_residue.items():
        used = set(records[position]["names"])
        counter = 1
        for item in sorted(items, key=lambda entry: entry["index"]):
            while True:
                name = "H{}".format(counter)
                counter += 1
                if name not in used:
                    break
            used.add(name)
            assigned[item["index"]] = name
    return assigned


def _conformer_coordinates(mol) -> Dict[int, np.ndarray]:
    if mol.GetNumConformers() < 1:
        raise ValueError("RDKit molecule has no conformer")
    conformer = mol.GetConformer()
    coordinates = {}
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        point = conformer.GetAtomPosition(idx)
        coord = np.array([float(point.x), float(point.y), float(point.z)], dtype=float)
        if not np.isfinite(coord).all():
            raise ValueError(
                "RDKit conformer produced non-finite coordinates for atom {}"
                .format(idx)
            )
        coordinates[idx] = coord
    return coordinates


def _optimize_with_force_field(Chem, AllChem, mol, force_field: str, max_iters: int):
    if force_field == "MMFF94":
        if not AllChem.MMFFHasAllMoleculeParams(mol):
            raise ValueError(
                "MMFF94 force-field parameters are not available for the "
                "selected standard peptide chain; try force_field='UFF' or "
                "use an external parameterised force field"
            )
        try:
            properties = AllChem.MMFFGetMoleculeProperties(
                mol, mmffVariant="MMFF94"
            )
            force_field_before = AllChem.MMFFGetMoleculeForceField(
                mol, properties
            )
        except Exception as error:
            raise ValueError(
                "Could not construct MMFF94 force field: {}".format(error)
            ) from error
        if properties is None or force_field_before is None:
            raise ValueError(
                "Could not construct MMFF94 force field for the selected "
                "standard peptide chain"
            )
        energy_before = float(force_field_before.CalcEnergy())
        try:
            return_code = int(
                AllChem.MMFFOptimizeMolecule(
                    mol, mmffVariant="MMFF94", maxIters=max_iters
                )
            )
            properties_after = AllChem.MMFFGetMoleculeProperties(
                mol, mmffVariant="MMFF94"
            )
            force_field_after = AllChem.MMFFGetMoleculeForceField(
                mol, properties_after
            )
        except Exception as error:
            raise ValueError(
                "MMFF94 optimisation failed: {}".format(error)
            ) from error
        if force_field_after is None:
            raise ValueError(
                "Could not evaluate MMFF94 energy after optimisation"
            )
        energy_after = float(force_field_after.CalcEnergy())
    elif force_field == "UFF":
        if not AllChem.UFFHasAllMoleculeParams(mol):
            raise ValueError(
                "UFF force-field parameters are not available for the "
                "selected standard peptide chain"
            )
        try:
            force_field_before = AllChem.UFFGetMoleculeForceField(mol)
        except Exception as error:
            raise ValueError(
                "Could not construct UFF force field: {}".format(error)
            ) from error
        if force_field_before is None:
            raise ValueError(
                "Could not construct UFF force field for the selected "
                "standard peptide chain"
            )
        energy_before = float(force_field_before.CalcEnergy())
        try:
            return_code = int(
                AllChem.UFFOptimizeMolecule(mol, maxIters=max_iters)
            )
            force_field_after = AllChem.UFFGetMoleculeForceField(mol)
        except Exception as error:
            raise ValueError(
                "UFF optimisation failed: {}".format(error)
            ) from error
        if force_field_after is None:
            raise ValueError(
                "Could not evaluate UFF energy after optimisation"
            )
        energy_after = float(force_field_after.CalcEnergy())
    else:  # pragma: no cover - validated above
        raise ValueError("Unsupported force_field {!r}".format(force_field))
    if not (
        math.isfinite(energy_before) and math.isfinite(energy_after)
    ):
        raise ValueError(
            "Force-field energies are non-finite ({} -> {})".format(
                energy_before, energy_after
            )
        )
    converged = return_code == 0
    return energy_before, energy_after, converged, return_code


def _ca_volume(coords_by_name: Mapping[str, np.ndarray]) -> Optional[float]:
    if not all(name in coords_by_name for name in ("N", "CA", "C", "CB")):
        return None
    center = np.asarray(coords_by_name["CA"], dtype=float)
    first = np.asarray(coords_by_name["N"], dtype=float) - center
    second = np.asarray(coords_by_name["C"], dtype=float) - center
    third = np.asarray(coords_by_name["CB"], dtype=float) - center
    return float(np.dot(np.cross(first, second), third))


def _check_ca_chirality(records, original_coords, new_coords):
    for record in records:
        position = record["position"]
        original = {
            name: original_coords[(position, name)]
            for name in record["names"]
        }
        updated = new_coords.get(position, {})
        if not all(name in updated for name in record["names"]):
            continue
        volume_before = _ca_volume(original)
        volume_after = _ca_volume(updated)
        if volume_before is None or volume_after is None:
            continue
        if abs(volume_before) < 1e-4:
            continue
        if volume_before * volume_after <= 0.0:
            raise ValueError(
                "Post-processing changed CA chirality for residue {!r} "
                "(id {}) at position {} (signed volume {:.6f} -> {:.6f} "
                "A^3)".format(
                    record["resname"],
                    record["residue_id"],
                    position,
                    volume_before,
                    volume_after,
                )
            )


def _new_hydrogen_fullname(name: str) -> str:
    return " " + name if len(name) < 4 else name


def _apply_variant_to_structure(
    structure: Structure,
    model_id: int,
    chain_id: str,
    records,
    new_heavy_coords: Mapping[Tuple[int, str], np.ndarray],
    hydrogen_coords: Mapping[int, Tuple[np.ndarray, int, str]],
):
    """Build a deep copy with updated heavy coordinates and new hydrogens.

    ``new_heavy_coords`` maps ``(residue_position, atom_name)`` to Cartesian
    coordinates. ``hydrogen_coords`` maps RDKit hydrogen index to
    ``(coordinate, residue_position, assigned_name)``.
    """
    new_structure = copy.deepcopy(structure)
    try:
        new_model = new_structure[model_id]
        new_chain = new_model[chain_id]
    except (KeyError, TypeError) as error:  # pragma: no cover - internal
        raise ValueError(
            "Internal error copying selected chain {!r} (model {})".format(
                chain_id, model_id
            )
        ) from error
    new_residues = list(new_chain.get_residues())
    if len(new_residues) != len(records):  # pragma: no cover - internal
        raise ValueError(
            "Internal error: copied chain residue count changed"
        )
    hydrogens_by_position: Dict[int, List[Tuple[int, str, np.ndarray]]] = {}
    for h_index, (coord, position, name) in hydrogen_coords.items():
        hydrogens_by_position.setdefault(position, []).append(
            (h_index, name, coord)
        )
    for record, residue in zip(records, new_residues):
        if tuple(residue.id) != record["residue_id"]:  # pragma: no cover
            raise ValueError(
                "Internal error: copied residue identity changed"
            )
        old_atoms = list(residue.get_atoms())
        if len(old_atoms) != len(record["atoms"]):  # pragma: no cover
            raise ValueError(
                "Internal error: copied residue atom count changed"
            )
        new_atoms = []
        for old_atom, atom_name in zip(old_atoms, record["names"]):
            coord = new_heavy_coords.get(
                (record["position"], atom_name),
                np.asarray(old_atom.get_coord(), dtype=float),
            )
            new_atoms.append(
                Atom(
                    old_atom.get_name(),
                    np.asarray(coord, dtype=float),
                    old_atom.get_bfactor(),
                    old_atom.get_occupancy(),
                    old_atom.get_altloc(),
                    old_atom.get_fullname(),
                    old_atom.get_serial_number(),
                    old_atom.element,
                )
            )
        for _h_index, h_name, h_coord in sorted(
            hydrogens_by_position.get(record["position"], []),
            key=lambda item: item[0],
        ):
            new_atoms.append(
                Atom(
                    h_name,
                    np.asarray(h_coord, dtype=float),
                    0.0,
                    1.0,
                    " ",
                    _new_hydrogen_fullname(h_name),
                    0,
                    "H",
                )
            )
        for old_atom in old_atoms:
            residue.detach_child(old_atom.get_id())
        for atom in new_atoms:
            residue.add(atom)
    return new_structure


def _postprocess_with_report(
    structure,
    *,
    backend: str,
    add_hydrogens: bool,
    optimize: bool,
    force_field: str,
    max_iters: int,
    model_id: int,
    chain_id: Optional[str],
):
    structure = _validate_structure(structure)
    normalized_backend = _validate_backend(backend)
    add_hydrogens = _validate_bool(add_hydrogens, "add_hydrogens")
    optimize = _validate_bool(optimize, "optimize")
    canonical_force_field = _validate_force_field(force_field)
    max_iters = _validate_int(
        max_iters,
        "max_iters",
        minimum=1,
        maximum=MAX_OPTIMIZATION_ITERATIONS,
    )
    model_id = _validate_int(model_id, "model_id")
    if chain_id is not None and (
        not isinstance(chain_id, str) or not chain_id.strip()
    ):
        raise ValueError(
            "chain_id must be a non-empty string or None, got {!r}".format(
                chain_id
            )
        )
    if optimize and not add_hydrogens:
        raise ValueError(
            "optimize=True requires add_hydrogens=True so force-field "
            "energies and gradients include explicit hydrogens"
        )
    if not add_hydrogens and not optimize:
        # True no-op: skip RDKit import and standard-chain restrictions but
        # still validate the selected model/chain scope and return a copy.
        _model, chain, selected_chain_id = _resolve_scope(
            structure, model_id, chain_id
        )
        residues = list(chain.get_residues())
        heavy_atom_count = sum(
            1
            for residue in residues
            for atom in residue.get_atoms()
            if _normalized_element(atom) != "H"
        )
        new_structure = copy.deepcopy(structure)
        report: Dict[str, Any] = {
            "backend": normalized_backend,
            "rdkit_version": None,
            "model_id": model_id,
            "chain_id": selected_chain_id,
            "residue_count": len(residues),
            "heavy_atom_count": heavy_atom_count,
            "add_hydrogens": False,
            "optimize": False,
            "force_field": canonical_force_field,
            "max_iters": None,
            "hydrogens_added": 0,
            "energy_before": None,
            "energy_after": None,
            "energy_delta": None,
            "energy_unit": None,
            "converged": None,
            "optimization_return_code": None,
            "restriction": (
                "none (no-op: standard-chain restriction not applied)"
            ),
            "notes": (
                "No-op chemistry request (add_hydrogens=False and "
                "optimize=False): structure returned as an unmodified deep "
                "copy without importing RDKit or applying standard-chain "
                "restrictions; 'backend' records the requested/default "
                "backend and 'rdkit_version' is null because RDKit was not "
                "imported."
            ),
        }
        try:
            json.dumps(report, allow_nan=False)
        except (TypeError, ValueError) as error:  # pragma: no cover
            raise ValueError(
                "Post-processing report is not JSON-safe: {}".format(error)
            ) from error
        return new_structure, report

    Chem, AllChem, rdkit_version = _require_rdkit()
    _model, chain, selected_chain_id = _resolve_scope(
        structure, model_id, chain_id
    )
    records = _validate_standard_chain(chain, model_id, selected_chain_id)
    heavy_atom_count = sum(len(record["atoms"]) for record in records)
    original_coords = {
        (record["position"], name): np.asarray(
            record["name_to_atom"][name].get_coord(), dtype=float
        )
        for record in records
        for name in record["names"]
    }

    mol, _rd_idx_to_key, key_to_location = _parse_chain_with_rdkit(
        Chem, structure, model_id, selected_chain_id, records
    )
    energy_before = None
    energy_after = None
    converged = None
    return_code = None
    hydrogens_added = 0
    new_heavy_coords: Dict[Tuple[int, str], np.ndarray] = dict(
        original_coords
    )
    hydrogen_coords: Dict[int, Tuple[np.ndarray, int, str]] = {}

    if add_hydrogens:
        try:
            mh = Chem.AddHs(mol, addCoords=True)
        except Exception as error:
            raise ValueError(
                "RDKit AddHs failed for selected chain {!r}: {}".format(
                    selected_chain_id, error
                )
            ) from error
        mh_idx_to_key, hydrogen_records = _hydrogens_after_add_hs(
            Chem, mol, mh, key_to_location
        )
        assigned_names = _assign_hydrogen_names(records, hydrogen_records)
        hydrogens_added = len(hydrogen_records)
        if optimize:
            (
                energy_before,
                energy_after,
                converged,
                return_code,
            ) = _optimize_with_force_field(
                Chem,
                AllChem,
                mh,
                canonical_force_field,
                max_iters,
            )
        coordinates = _conformer_coordinates(mh)
        heavy_index_to_key = {
            idx: key for idx, key in mh_idx_to_key.items()
        }
        for idx, key in heavy_index_to_key.items():
            position, atom_name = key_to_location[key]
            if optimize:
                new_heavy_coords[(position, atom_name)] = coordinates[idx]
            else:
                new_heavy_coords[(position, atom_name)] = original_coords[
                    (position, atom_name)
                ]
        for record in hydrogen_records:
            idx = record["index"]
            position = record["residue_position"]
            hydrogen_coords[idx] = (
                coordinates[idx],
                position,
                assigned_names[idx],
            )
        if optimize:
            _check_ca_chirality(
                records,
                {
                    (position, name): coord
                    for (position, name), coord in original_coords.items()
                },
                {
                    position: {
                        name: new_heavy_coords[(position, name)]
                        for name in records[position]["names"]
                    }
                    for position in range(len(records))
                },
            )

    if not add_hydrogens:
        new_structure = copy.deepcopy(structure)
    else:
        new_structure = _apply_variant_to_structure(
            structure,
            model_id,
            selected_chain_id,
            records,
            new_heavy_coords,
            hydrogen_coords,
        )
        validate_postprocessed_structure(structure, new_structure)

    report: Dict[str, Any] = {
        "backend": normalized_backend,
        "rdkit_version": rdkit_version,
        "model_id": model_id,
        "chain_id": selected_chain_id,
        "residue_count": len(records),
        "heavy_atom_count": heavy_atom_count,
        "add_hydrogens": add_hydrogens,
        "optimize": optimize,
        "force_field": canonical_force_field,
        "max_iters": max_iters if optimize else None,
        "hydrogens_added": hydrogens_added,
        "energy_before": energy_before,
        "energy_after": energy_after,
        "energy_delta": (
            energy_after - energy_before
            if energy_before is not None and energy_after is not None
            else None
        ),
        "energy_unit": _ENERGY_UNIT if optimize else None,
        "converged": converged,
        "optimization_return_code": return_code,
        "restriction": (
            "selected standard 20-amino-acid chain only; no caps, hetero, "
            "modified/library/CCD/custom residues or input hydrogens"
        ),
        "notes": (
            "RDKit optional backend: neutral valence hydrogenation and "
            "optional force-field minimisation. Energies are RDKit MMFF94/UFF "
            "single-point values (kcal/mol per RDKit convention) and are not "
            "a validation of conformational quality or physical accuracy; no "
            "explicit pH/protonation-state or tautomer enumeration model is "
            "applied (RDKit's neutral valence perception is used)."
        ),
    }
    try:
        json.dumps(report, allow_nan=False)
    except (TypeError, ValueError) as error:  # pragma: no cover
        raise ValueError(
            "Post-processing report is not JSON-safe: {}".format(error)
        ) from error
    return new_structure, report


def postprocess_structure_with_report(
    structure,
    *,
    backend: str = "rdkit",
    add_hydrogens: bool = True,
    optimize: bool = False,
    force_field: str = "MMFF94",
    max_iters: int = 200,
    model_id: int = 0,
    chain_id: Optional[str] = None,
):
    """Post-process a standard peptide chain and return ``(structure, report)``.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Input structure; never modified. A deep copy is returned.
    backend : str, optional
        Post-processing backend, currently only ``"rdkit"``.
    add_hydrogens : bool, optional
        When True (default), add explicit hydrogens with coordinates via
        RDKit ``AddHs(addCoords=True)``. When False, the chain is returned
        as a deep copy without adding atoms; ``optimize`` must be False.
        When both ``add_hydrogens`` and ``optimize`` are False the call is a
        no-op: RDKit is not imported, the standard-chain restriction is not
        applied, and a deep copy is returned. The selected model/chain scope
        is still validated; the report's ``restriction`` reads
        ``"none (no-op: standard-chain restriction not applied)"``,
        ``backend`` records the requested/default backend and
        ``rdkit_version`` is ``None``.
    optimize : bool, optional
        When True, minimise the hydrogenated structure with RDKit's
        ``force_field`` and report energies before/after. Requires
        ``add_hydrogens=True``. Default False.
    force_field : str, optional
        ``"MMFF94"`` (default) or ``"UFF"``.
    max_iters : int, optional
        Maximum force-field iterations (integer in 1..1000000, default 200).
    model_id : int, optional
        Model id to process (default 0).
    chain_id : str or None, optional
        Chain id to process. When None, the selected model must contain
        exactly one chain; otherwise a ``ValueError`` asks for an explicit
        chain id. Other models/chains are preserved unchanged in the copy.

    Returns
    -------
    tuple of (Bio.PDB.Structure.Structure, dict)
        New structure and JSON-safe report dictionary with backend,
        RDKit version, selected model/chain, residue/heavy-atom counts,
        hydrogen count, force-field name, energies, energy delta/unit,
        convergence flag and return code.

    Raises
    ------
    ImportError
        If RDKit is not available.
    ValueError
        For invalid options, non-standard/unsupported residues or atoms,
        missing terminal OXT, input hydrogens, unsupported connectivity,
        invalid charge states or force-field parameter failures.

    Notes
    -----
    Only the selected standard 20-amino-acid chain is processed. D-residue
    configuration is defined by the 3D coordinates (standard PDB residue
    names do not encode D/L); CA chirality signs are checked after
    optimisation. See the module docstring for scientific caveats.
    """
    return _postprocess_with_report(
        structure,
        backend=backend,
        add_hydrogens=add_hydrogens,
        optimize=optimize,
        force_field=force_field,
        max_iters=max_iters,
        model_id=model_id,
        chain_id=chain_id,
    )


def postprocess_structure(
    structure,
    *,
    backend: str = "rdkit",
    add_hydrogens: bool = True,
    optimize: bool = False,
    force_field: str = "MMFF94",
    max_iters: int = 200,
    model_id: int = 0,
    chain_id: Optional[str] = None,
):
    """Post-process a standard peptide chain and return the new structure.

    Accepts the same arguments as :func:`postprocess_structure_with_report`;
    use that function when the hydrogen count, force-field name, energies or
    convergence flag are needed. The input structure is never mutated and a
    deep copy with the selected chain post-processed is returned.
    """
    new_structure, _report = _postprocess_with_report(
        structure,
        backend=backend,
        add_hydrogens=add_hydrogens,
        optimize=optimize,
        force_field=force_field,
        max_iters=max_iters,
        model_id=model_id,
        chain_id=chain_id,
    )
    return new_structure


# ---------------------------------------------------------------------------
# Pluggable post-processor contract
# ---------------------------------------------------------------------------


def validate_postprocessed_structure(
    original: Structure, processed: Structure
) -> Dict[str, Any]:
    """Validate that ``processed`` preserves the structural contract.

    The whole structure is checked: model ids/order, chain ids/order,
    residue count/order/IDs/names, preservation of every original atom name
    in the original relative order with matching element (coordinates may
    change), finite coordinates for all atoms, non-empty elements, and
    unique atom names within each residue. Additional atoms (for example
    hydrogens) may be appended or inserted as long as their names are
    unique in the residue. Any violation raises a clear ``ValueError``.

    Returns
    -------
    dict
        JSON-safe summary with ``model_ids``, ``models`` (model id and chain
        ids), ``residue_count``, ``original_atom_count``,
        ``processed_atom_count``, ``new_atom_count`` and
        ``new_hydrogen_count``.
    """
    original = _validate_structure(original, "original structure")
    processed = _validate_structure(processed, "processed structure")
    original_models = list(original.get_models())
    processed_models = list(processed.get_models())
    original_model_ids = [model.id for model in original_models]
    processed_model_ids = [model.id for model in processed_models]
    if original_model_ids != processed_model_ids:
        raise ValueError(
            "Post-processed structure changed model IDs/order: {} -> {}"
            .format(original_model_ids, processed_model_ids)
        )
    total_residues = 0
    original_atom_count = 0
    processed_atom_count = 0
    new_hydrogen_count = 0
    models_summary = []
    for original_model, processed_model in zip(
        original_models, processed_models
    ):
        original_chains = list(original_model.get_chains())
        processed_chains = list(processed_model.get_chains())
        original_chain_ids = [chain.id for chain in original_chains]
        processed_chain_ids = [chain.id for chain in processed_chains]
        if original_chain_ids != processed_chain_ids:
            raise ValueError(
                "Post-processed structure changed chain IDs/order in model "
                "{}: {} -> {}".format(
                    original_model.id,
                    original_chain_ids,
                    processed_chain_ids,
                )
            )
        models_summary.append(
            {
                "model_id": original_model.id,
                "chain_ids": list(original_chain_ids),
            }
        )
        for original_chain, processed_chain in zip(
            original_chains, processed_chains
        ):
            original_residues = list(original_chain.get_residues())
            processed_residues = list(processed_chain.get_residues())
            if len(original_residues) != len(processed_residues):
                raise ValueError(
                    "Post-processed structure changed residue count in "
                    "model {} chain {!r}: {} -> {}".format(
                        original_model.id,
                        original_chain.id,
                        len(original_residues),
                        len(processed_residues),
                    )
                )
            for original_residue, processed_residue in zip(
                original_residues, processed_residues
            ):
                total_residues += 1
                if tuple(original_residue.id) != tuple(processed_residue.id):
                    raise ValueError(
                        "Post-processed structure changed residue ID in "
                        "model {} chain {!r}: {} -> {}".format(
                            original_model.id,
                            original_chain.id,
                            original_residue.id,
                            processed_residue.id,
                        )
                    )
                original_resname = original_residue.get_resname().strip()
                processed_resname = processed_residue.get_resname().strip()
                if original_resname != processed_resname:
                    raise ValueError(
                        "Post-processed structure changed residue name for "
                        "id {} in chain {!r}: {!r} -> {!r}".format(
                            original_residue.id,
                            original_chain.id,
                            original_resname,
                            processed_resname,
                        )
                    )
                original_atoms = list(original_residue.get_atoms())
                processed_atoms = list(processed_residue.get_atoms())
                original_atom_count += len(original_atoms)
                processed_atom_count += len(processed_atoms)
                original_names = [
                    atom.get_name().strip() if isinstance(atom.get_name(), str)
                    else atom.get_name()
                    for atom in original_atoms
                ]
                processed_names = [
                    atom.get_name().strip() if isinstance(atom.get_name(), str)
                    else atom.get_name()
                    for atom in processed_atoms
                ]
                if len(set(processed_names)) != len(processed_names):
                    duplicates = sorted(
                        {
                            name
                            for name in processed_names
                            if processed_names.count(name) > 1
                        },
                        key=str,
                    )
                    raise ValueError(
                        "Post-processed residue {} ({!r}) in chain {!r} "
                        "contains duplicate atom name(s) {}; atom names must "
                        "be unique within a residue".format(
                            processed_residue.id,
                            processed_resname,
                            processed_chain.id,
                            duplicates,
                        )
                    )
                matched_indices = set()
                search_start = 0
                for original_atom, original_name in zip(
                    original_atoms, original_names
                ):
                    while (
                        search_start < len(processed_names)
                        and processed_names[search_start] != original_name
                    ):
                        search_start += 1
                    if search_start >= len(processed_names):
                        raise ValueError(
                            "Post-processed residue {} ({!r}) in chain {!r} "
                            "lost or reordered original atom {!r}".format(
                                processed_residue.id,
                                processed_resname,
                                processed_chain.id,
                                original_name,
                            )
                        )
                    processed_atom = processed_atoms[search_start]
                    original_element = _normalized_element(original_atom)
                    processed_element = _normalized_element(processed_atom)
                    if original_element and processed_element != original_element:
                        raise ValueError(
                            "Post-processed atom {!r} in residue {} ({!r}) "
                            "chain {!r} changed element from {!r} to {!r}"
                            .format(
                                original_name,
                                processed_residue.id,
                                processed_resname,
                                processed_chain.id,
                                original_element,
                                processed_element,
                            )
                        )
                    matched_indices.add(search_start)
                    search_start += 1
                for index, atom in enumerate(processed_atoms):
                    element = _normalized_element(atom)
                    if not element:
                        raise ValueError(
                            "Post-processed atom {!r} in residue {} ({!r}) "
                            "chain {!r} has an empty element".format(
                                atom.get_name(),
                                processed_residue.id,
                                processed_resname,
                                processed_chain.id,
                            )
                        )
                    if not _atom_coords_finite(atom):
                        raise ValueError(
                            "Post-processed atom {!r} in residue {} ({!r}) "
                            "chain {!r} has non-finite coordinates".format(
                                atom.get_name(),
                                processed_residue.id,
                                processed_resname,
                                processed_chain.id,
                            )
                        )
                    if index not in matched_indices and element == "H":
                        new_hydrogen_count += 1
    return {
        "model_ids": original_model_ids,
        "models": models_summary,
        "residue_count": total_residues,
        "original_atom_count": original_atom_count,
        "processed_atom_count": processed_atom_count,
        "new_atom_count": processed_atom_count - original_atom_count,
        "new_hydrogen_count": new_hydrogen_count,
    }


def run_postprocessor(
    structure: Structure,
    postprocessor,
    *,
    validate: bool = True,
) -> Structure:
    """Run an external post-processor on a deep copy of ``structure``.

    Parameters
    ----------
    structure : Bio.PDB.Structure.Structure
        Input structure; never passed directly to the post-processor. A deep
        copy is supplied instead and the input remains unchanged.
    postprocessor : callable or object
        Either a callable ``postprocessor(structure)`` or an object with a
        callable ``postprocess(structure)`` method. It receives a deep copy
        of the input structure and must return a ``Bio.PDB.Structure``.
        It may shift coordinates, add atoms (e.g. hydrogens, with unique
        names per residue) or otherwise modify the copy, but must preserve
        model/chain/residue topology as validated by
        :func:`validate_postprocessed_structure`.
    validate : bool, optional
        When True (default), validate the returned structure against the
        input contract and raise ``ValueError`` on any violation.

    Returns
    -------
    Bio.PDB.Structure.Structure
        The post-processor's returned structure.

    Raises
    ------
    ValueError
        If the structure/postprocessor arguments are invalid, the
        post-processor returns ``None``/a non-structure, or contract
        validation fails.
    """
    structure = _validate_structure(structure)
    validate = _validate_bool(validate, "validate")
    if callable(postprocessor):
        handler = postprocessor
    else:
        method = getattr(postprocessor, "postprocess", None)
        if not callable(method):
            raise ValueError(
                "postprocessor must be callable or provide a callable "
                "postprocess(structure) method, got {!r}".format(
                    postprocessor
                )
            )
        handler = method
    working_copy = copy.deepcopy(structure)
    processed = handler(working_copy)
    if processed is None:
        raise ValueError(
            "postprocessor returned None; the contract requires returning "
            "the modified Bio.PDB Structure"
        )
    if not isinstance(processed, Structure):
        raise ValueError(
            "postprocessor must return a Bio.PDB Structure, got {}".format(
                type(processed).__name__
            )
        )
    if validate:
        validate_postprocessed_structure(structure, processed)
    return processed


# ---------------------------------------------------------------------------
# Chemistry metadata access
# ---------------------------------------------------------------------------


def _standard_metadata_kind(key: str) -> Tuple[str, Optional[str]]:
    if key in _CAP_NAMES:
        return ("cap", None)
    if residue_library.is_standard_key(key):
        return ("standard", None)
    if residue_library.is_alias_key(key):
        equivalent = residue_library.resolve_key(key)[1]
        return ("alias", equivalent)
    raise ValueError(
        "Key {!r} is not a standard residue, cap or alias".format(key)
    )


def _spec_metadata_kind(spec: ResidueSpec, key: Optional[str] = None) -> str:
    lookup_key = key if key is not None else spec.key
    provenance = spec.provenance if isinstance(spec.provenance, Mapping) else {}
    mode = provenance.get("mode")
    if isinstance(lookup_key, str) and lookup_key.startswith("ccd:"):
        return "ccd"
    if isinstance(lookup_key, str) and lookup_key.startswith("custom:"):
        return "custom"
    if mode == "ccd":
        return "ccd"
    if mode in ("user", "custom"):
        return "custom"
    if spec.equivalent_to is not None:
        return "alias"
    if residue_library.is_library_key(spec.key):
        return "library_product"
    return "spec"


def chemistry_metadata_for_key(key, catalog=None) -> Dict[str, Any]:
    """Return JSON-safe chemistry metadata for a residue key or spec.

    Parameters
    ----------
    key : str or ResidueSpec
        Standard one-letter key (L or D), cap, library product/alias key,
        custom ``"custom:<ID>"`` key, CCD ``"ccd:<ID>"`` key, or a
        ``ResidueSpec``. Custom/CCD key strings require ``catalog``.
    catalog : ResidueCatalog, optional
        Catalog used to resolve custom/CCD keys and overrides.

    Returns
    -------
    dict
        JSON-safe dictionary with ``key``, ``pdb_name``, ``kind``
        (``standard``/``cap``/``alias``/``library_product``/``custom``/
        ``ccd``/``spec``), ``chirality``, ``parent``, ``method``, ``site``,
        ``equivalent_to``, ``provenance_mode``, ``chem_comp_metadata``
        (deep-copied JSON-safe mapping or ``None``), convenience top-level
        views ``formal_charges``, ``bond_order_counts`` and
        ``aromatic_bonds`` (or ``None`` when unavailable),
        ``heavy_atom_model`` (always True) and ``notes``.

        For CCD specs the full parsed wwPDB ``chem_comp_metadata`` is
        returned as stored in ``spec.provenance``. These are parsed
        metadata only: no protonation, tautomer, partial-charge or full
        charge model is applied, and the geometric model remains
        heavy-atom based. Built-in library products store only heavy-atom
        placement geometry plus provenance and therefore report
        ``chem_comp_metadata = None`` unless provenance carries one. Custom
        residues report ``None`` unless their user provenance includes a
        JSON-safe ``chem_comp_metadata`` object, which is returned as
        unvalidated user metadata.

    Raises
    ------
    ValueError
        For invalid key types, unknown keys, custom/CCD keys without a
        catalog, or non-JSON-safe metadata.
    """
    if isinstance(key, ResidueSpec):
        spec = key
        key_str = spec.key
        kind = _spec_metadata_kind(spec)
        pdb_name = spec.pdb_name
        chirality = spec.chirality
        parent = spec.parent
        method = spec.method
        site = spec.site
        equivalent_to = spec.equivalent_to
    elif isinstance(key, str) and key:
        key_str = key
        if catalog is None:
            if residue_library.is_standard_key(key) or residue_library.is_alias_key(key):
                kind, equivalent_to = _standard_metadata_kind(key)
                try:
                    pdb_name = residue_library.pdb_name_for_key(key)
                except ValueError:
                    pdb_name = None
                chirality = (
                    residue_library.chirality_for_key(key)
                    if kind != "cap"
                    else None
                )
                spec = None
                parent = method = site = None
            elif key.startswith("custom:") or key.startswith("ccd:"):
                raise ValueError(
                    "Residue key {!r} requires a ResidueCatalog with custom/"
                    "CCD support to resolve chemistry metadata".format(key)
                )
            else:
                try:
                    spec = residue_library.get_residue_spec(key)
                except ValueError as error:
                    raise ValueError(
                        "Unknown residue key {!r}: {}".format(key, error)
                    ) from error
                kind = _spec_metadata_kind(spec, key)
                pdb_name = spec.pdb_name
                chirality = spec.chirality
                parent = spec.parent
                method = spec.method
                site = spec.site
                equivalent_to = spec.equivalent_to
                key_str = spec.key
        else:
            try:
                resolved_kind, resolved_value = catalog.resolve_key(key)
            except ValueError as error:
                raise ValueError(
                    "Unknown residue key {!r}: {}".format(key, error)
                ) from error
            if resolved_kind == "standard":
                is_alias = False
                alias_fn = getattr(catalog, "is_alias_key", None)
                if callable(alias_fn):
                    try:
                        is_alias = bool(alias_fn(key))
                    except Exception:
                        is_alias = False
                else:
                    is_alias = residue_library.is_alias_key(key)
                if is_alias:
                    kind = "alias"
                    equivalent_to = resolved_value
                elif key in _CAP_NAMES or resolved_value in _CAP_NAMES:
                    kind = "cap"
                    equivalent_to = None
                else:
                    kind = "standard"
                    equivalent_to = None
                try:
                    pdb_name = residue_library.pdb_name_for_key(key)
                except ValueError:
                    pdb_name = (
                        None
                        if kind == "cap"
                        else _standard_pdb_name_from_resolved(resolved_value)
                    )
                if kind == "cap":
                    pdb_name = key if key in _CAP_NAMES else resolved_value
                chirality = (
                    ("L" if resolved_value.isupper() else "D")
                    if kind == "standard"
                    else (
                        residue_library.chirality_for_key(key)
                        if kind == "alias"
                        else None
                    )
                )
                spec = None
                parent = method = site = None
            else:
                spec = resolved_value
                kind = _spec_metadata_kind(spec, key)
                pdb_name = spec.pdb_name
                chirality = spec.chirality
                parent = spec.parent
                method = spec.method
                site = spec.site
                equivalent_to = spec.equivalent_to
                key_str = spec.key
    else:
        raise ValueError(
            "Residue key for chemistry metadata must be a non-empty string "
            "or ResidueSpec, got {!r}".format(key)
        )

    metadata = None
    provenance_mode = None
    if spec is not None and isinstance(spec.provenance, Mapping):
        provenance = spec.provenance
        mode = provenance.get("mode")
        provenance_mode = mode if isinstance(mode, str) else None
        raw_metadata = provenance.get("chem_comp_metadata")
        if isinstance(raw_metadata, Mapping):
            metadata = copy.deepcopy(dict(raw_metadata))
        elif raw_metadata is not None:
            metadata = copy.deepcopy(raw_metadata)

    canonical_metadata = metadata if isinstance(metadata, Mapping) else None
    formal_charges = (
        copy.deepcopy(canonical_metadata.get("formal_charges"))
        if isinstance(canonical_metadata, Mapping)
        else None
    )
    bond_order_counts = (
        copy.deepcopy(canonical_metadata.get("bond_order_counts"))
        if isinstance(canonical_metadata, Mapping)
        else None
    )
    aromatic_bonds = (
        copy.deepcopy(canonical_metadata.get("aromatic_bonds"))
        if isinstance(canonical_metadata, Mapping)
        else None
    )

    if kind == "ccd":
        if metadata is None:
            notes = (
                "CCD component provenance contains no chem_comp_metadata; "
                "heavy-atom placement geometry is available but no parsed "
                "formal-charge/bond-order metadata was found."
            )
        else:
            notes = (
                "Parsed wwPDB CCD chem_comp_metadata copied from "
                "spec.provenance (formal charges, leaving atoms, bond value "
                "orders, aromatic bonds). Metadata only: no protonation, "
                "tautomer, partial-charge or full charge model is applied; "
                "the package geometry model remains heavy-atom based."
            )
    elif kind == "custom":
        if metadata is None:
            notes = (
                "Custom residue schema stores a heavy-atom AtomSpec "
                "placement tree and user provenance only; no formal-charge, "
                "bond-order or aromatic metadata is present."
            )
        else:
            notes = (
                "chem_comp_metadata copied from custom residue provenance; "
                "this is user-supplied metadata not validated by "
                "PeptideConstructor chemistry code. The geometric model "
                "remains heavy-atom based with no charge/protonation model."
            )
    elif kind == "library_product" or kind == "spec":
        if metadata is None:
            notes = (
                "Built-in library product provenance stores only mode/"
                "reference/notes; no formal-charge, bond-order or aromatic "
                "metadata is stored. The package builds heavy-atom geometry "
                "only."
            )
        else:
            notes = (
                "chem_comp_metadata copied from library provenance; metadata "
                "only, not a protonation/charge model. Geometry is heavy-atom "
                "based."
            )
    elif kind == "alias":
        notes = (
            "Standard-equivalent library alias resolving to a standard "
            "residue; no separate chemistry metadata is stored. Heavy-atom "
            "standard geometry template only."
        )
    elif kind == "cap":
        notes = (
            "ACE/NME cap uses the package heavy-atom geometry template; no "
            "formal-charge/bond-order metadata is stored."
        )
    else:
        notes = (
            "Standard amino-acid/cap residue uses the package heavy-atom "
            "covalent geometry template; no formal-charge, bond-order or "
            "aromatic metadata is stored."
        )

    payload: Dict[str, Any] = {
        "key": key_str,
        "pdb_name": pdb_name,
        "kind": kind,
        "chirality": chirality,
        "parent": parent,
        "method": method,
        "site": site,
        "equivalent_to": equivalent_to,
        "provenance_mode": provenance_mode,
        "chem_comp_metadata": metadata,
        "formal_charges": formal_charges,
        "bond_order_counts": bond_order_counts,
        "aromatic_bonds": aromatic_bonds,
        "heavy_atom_model": True,
        "notes": notes,
    }
    try:
        json.dumps(payload, allow_nan=False)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Chemistry metadata for {!r} is not JSON-safe: {}".format(
                key_str, error
            )
        ) from error
    return payload


def _standard_pdb_name_from_resolved(one_letter: str) -> Optional[str]:
    reverse = {
        letter: name for name, letter in _STANDARD_AA_PDB_TO_ONE.items()
    }
    if isinstance(one_letter, str):
        return reverse.get(one_letter.upper())
    return None
