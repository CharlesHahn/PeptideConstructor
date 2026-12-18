"""Residue catalog combining the built-in library with custom residues.

:class:`ResidueCatalog` mirrors the lookup API of
:mod:`PeptideConstructor.residue_library` and adds user-supplied modified
residues loaded from JSON files. Custom residues live under the reserved key
prefix ``"custom:<ID>"`` and are built through :class:`SpecGeo` exactly like
novel built-in library products. The built-in catalog is delegated to
:mod:`PeptideConstructor.residue_library`, so default lookups and builds are
unchanged and the library data file is only loaded lazily on first use.

Custom residue files use this schema (top-level JSON object):

``schema_version``
    Required integer ``1``.
``residues`` or ``products``
    Exactly one mapping from residue ID (bare ``"MYRES"`` or
    ``"custom:MYRES"``) to a residue entry.

Each entry requires ``pdb_name``, ``parent``, ``chirality`` and ``atoms`` and
accepts optional ``method`` (default ``"custom"``), ``site`` (default ``""``),
``provenance`` (default ``{"mode": "user", "notes": ...}``), ``equivalent_to``
(must be absent or null; custom aliases are not supported) and ``key`` (if
present, must normalize to the same residue ID). Unknown fields are rejected.
An empty ``atoms`` list is allowed and builds a backbone-only residue.

``atoms`` supports two modes. If every reference is satisfied by the
backbone ``N``, ``CA``, ``C``, ``O`` or an earlier user atom, the list is a
complete, self-contained side-chain definition and is used unchanged. If not,
it is treated as a delta on the parent residue: the parent's built-in
side-chain atoms are prepended automatically (available for the 39 built-in
parents; not for parent ``g``, which requires a complete atom list) and the
stored :class:`ResidueSpec` always contains the complete atom tree. Atom names
``N``, ``CA``, ``C``, ``O`` and ``OXT`` are reserved.
"""

import copy
import difflib
import hashlib
import json
import math
import re
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from . import residue_library
from .Geometry import Geo, geometry
from .residue_spec import AtomSpec, ResidueSpec, SpecGeo, atom_spec_from_dict

__all__ = ["ResidueCatalog", "default_catalog", "load_custom_residues"]

_STANDARD_LETTERS = "ACDEFGHIKLMNPQRSTVWY"
_PARENT_LETTERS = frozenset(_STANDARD_LETTERS + _STANDARD_LETTERS.lower())
_CAP_KEYS = ("ACE", "NME")
_STANDARD_PDB_TO_LETTER = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
_RESERVED_PDB_NAMES = frozenset(_STANDARD_PDB_TO_LETTER) | frozenset(
    _CAP_KEYS
)
_BACKBONE_ATOM_NAMES = ("N", "CA", "C", "O")
_BACKBONE_ATOM_SET = frozenset(_BACKBONE_ATOM_NAMES)
_CUSTOM_PREFIX = "custom:"

_ID_RE = re.compile(r"^[A-Za-z0-9_-]+$")
_PDB_NAME_RE = re.compile(r"^[A-Z0-9]{3}$")
_ATOM_NAME_RE = re.compile(r"^[A-Z][A-Z0-9]{0,3}$")
_ELEMENT_RE = re.compile(r"^[A-Za-z]{1,2}$")

_ALLOWED_TOP_LEVEL_KEYS = frozenset(
    {"schema_version", "residues", "products"}
)
_ALLOWED_ENTRY_FIELDS = frozenset(
    {
        "pdb_name",
        "parent",
        "chirality",
        "method",
        "site",
        "atoms",
        "provenance",
        "equivalent_to",
        "key",
    }
)
_REQUIRED_ENTRY_FIELDS = ("pdb_name", "parent", "chirality", "atoms")
_ALLOWED_ATOM_FIELDS = frozenset(
    {"name", "element", "refs", "length", "angle", "dihedral"}
)
_REQUIRED_ATOM_FIELDS = (
    "name",
    "element",
    "refs",
    "length",
    "angle",
    "dihedral",
)
_LENGTH_RANGE = (0.5, 3.5)
_ANGLE_RANGE = (30.0, 180.0)
_DIHEDRAL_RANGE = (-360.0, 360.0)
_CUSTOM_METHOD_DEFAULT = "custom"

_DEFAULT_CATALOG: Optional["ResidueCatalog"] = None


class _DuplicateKeyError(ValueError):
    """Raised by the JSON object hook when an object repeats a key."""

    def __init__(self, key: str):
        super().__init__("duplicate JSON key {!r}".format(key))
        self.key = key


def _json_object_without_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise _DuplicateKeyError(key)
        result[key] = value
    return result


def _reject_json_constant(value: str):
    raise ValueError(
        "non-finite JSON constant {!r} is not allowed".format(value)
    )


def _file_error(path: Path, message: str) -> ValueError:
    return ValueError(
        "Invalid custom residue file {}: {}".format(path, message)
    )


def _normalize_custom_key(raw_id: object) -> str:
    """Normalize ``MYRES`` or ``custom:MYRES`` to ``custom:MYRES``."""
    if not isinstance(raw_id, str) or not raw_id:
        raise ValueError(
            "invalid custom residue ID {!r}: must be a non-empty "
            "string".format(
                raw_id
            )
        )
    identifier = raw_id
    if identifier.startswith(_CUSTOM_PREFIX):
        identifier = identifier[len(_CUSTOM_PREFIX):]
    if not identifier or not _ID_RE.fullmatch(identifier):
        raise ValueError(
            "invalid custom residue ID {!r}: expected only letters, digits, "
            "'_' or '-'".format(raw_id)
        )
    return _CUSTOM_PREFIX + identifier


def _read_custom_json(path: Path) -> Any:
    try:
        with path.open("r", encoding="utf-8") as handle:
            return json.load(
                handle,
                object_pairs_hook=_json_object_without_duplicates,
                parse_constant=_reject_json_constant,
            )
    except FileNotFoundError as error:
        raise FileNotFoundError(
            "Custom residue file not found: {}".format(path)
        ) from error
    except _DuplicateKeyError as error:
        raise _file_error(path, str(error)) from error
    except json.JSONDecodeError as error:
        raise _file_error(path, "malformed JSON: {}".format(error)) from error
    except UnicodeDecodeError as error:
        raise _file_error(
            path, "could not decode file as UTF-8: {}".format(error)
        ) from error
    except ValueError as error:
        raise _file_error(path, "malformed JSON: {}".format(error)) from error


def _parse_number(
    path: Path,
    label: str,
    field_name: str,
    value: Any,
    bounds: Tuple[float, float],
) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise _file_error(
            path,
            "{}: {} must be a finite number, got {!r}".format(
                label, field_name, value
            ),
        )
    try:
        number = float(value)
    except OverflowError as error:
        raise _file_error(
            path,
            "{}: {} must be finite, got {!r}".format(
                label, field_name, value
            ),
        ) from error
    if not math.isfinite(number):
        raise _file_error(
            path,
            "{}: {} must be finite, got {!r}".format(
                label, field_name, value
            ),
        )
    low, high = bounds
    if number < low or number > high:
        raise _file_error(
            path,
            "{}: {} {!r} is outside the allowed range [{}, {}]".format(
                label, field_name, value, low, high
            ),
        )
    return number


def _parse_atom(
    path: Path,
    residue_key: str,
    index: int,
    raw_atom: Any,
    seen_names: Sequence[str],
) -> AtomSpec:
    label = "residue {!r} atom index {}".format(residue_key, index)
    if not isinstance(raw_atom, dict):
        raise _file_error(path, "{}: atom entry must be a JSON object".format(label))
    unknown = sorted(set(raw_atom) - _ALLOWED_ATOM_FIELDS)
    if unknown:
        raise _file_error(
            path,
            "{}: unknown field(s) {} (allowed: {})".format(
                label,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(_ALLOWED_ATOM_FIELDS)),
            ),
        )
    missing = [field for field in _REQUIRED_ATOM_FIELDS if field not in raw_atom]
    if missing:
        raise _file_error(
            path,
            "{}: missing required field(s): {}".format(
                label, ", ".join(missing)
            ),
        )

    name = raw_atom["name"]
    if not isinstance(name, str) or not _ATOM_NAME_RE.fullmatch(name):
        raise _file_error(
            path,
            "{}: atom name {!r} must match ^[A-Z][A-Z0-9]{{0,3}}$ "
            "(1-4 uppercase letters/digits starting with a letter)".format(
                label, name
            ),
        )
    label = "residue {!r} atom index {} ({!r})".format(
        residue_key, index, name
    )
    if name in _BACKBONE_ATOM_SET:
        raise _file_error(
            path,
            "{}: atom name {!r} collides with a reserved backbone atom "
            "name".format(label, name),
        )
    if name == "OXT":
        raise _file_error(
            path,
            "{}: atom name {!r} is reserved for the terminal carbonyl "
            "oxygen (OXT)".format(label, name),
        )
    if name in seen_names:
        raise _file_error(
            path, "{}: duplicate atom name {!r}".format(label, name)
        )

    element = raw_atom["element"]
    if not isinstance(element, str) or not _ELEMENT_RE.fullmatch(element):
        raise _file_error(
            path,
            "{}: element {!r} must be a 1-2 letter element symbol".format(
                label, element
            ),
        )
    element = element.upper()

    refs = raw_atom["refs"]
    if not isinstance(refs, (list, tuple)):
        raise _file_error(
            path,
            "{}: refs must be a list of exactly three atom names".format(
                label
            ),
        )
    if len(refs) != 3 or not all(isinstance(ref, str) for ref in refs):
        raise _file_error(
            path,
            "{}: refs must contain exactly three atom name strings, got "
            "{!r}".format(label, refs),
        )
    if len(set(refs)) != 3:
        raise _file_error(
            path,
            "{}: refs must be three distinct atom names, got {!r}".format(
                label, refs
            ),
        )

    length = _parse_number(
        path, label, "length", raw_atom["length"], _LENGTH_RANGE
    )
    angle = _parse_number(
        path, label, "angle", raw_atom["angle"], _ANGLE_RANGE
    )
    dihedral = _parse_number(
        path, label, "dihedral", raw_atom["dihedral"], _DIHEDRAL_RANGE
    )
    return AtomSpec(
        name=name,
        element=element,
        refs=(refs[0], refs[1], refs[2]),
        length=length,
        angle=angle,
        dihedral=dihedral,
    )


def _find_unplaced_ref(
    atoms: Sequence[AtomSpec], base_placed: Sequence[str]
) -> Optional[Tuple[int, AtomSpec, str, List[str]]]:
    placed = list(base_placed)
    for index, atom in enumerate(atoms):
        for ref in atom.refs:
            if ref not in placed:
                return index, atom, ref, list(placed)
        placed.append(atom.name)
    return None


@lru_cache(maxsize=None)
def _builtin_parent_sidechain_atoms(
    parent: str,
) -> Optional[Tuple[AtomSpec, ...]]:
    try:
        catalog = residue_library._load_catalog()
    except (OSError, ValueError):
        return None
    parent_entry = catalog.get("parents", {}).get(parent)
    if not isinstance(parent_entry, dict):
        return None
    raw_atoms = parent_entry.get("sidechain_atoms")
    if not isinstance(raw_atoms, list):
        return None
    try:
        return tuple(atom_spec_from_dict(raw) for raw in raw_atoms)
    except (TypeError, ValueError):
        return None


def _parse_entry(
    path: Path, full_key: str, raw_entry: Any
) -> ResidueSpec:
    if not isinstance(raw_entry, dict):
        raise _file_error(
            path, "residue {!r}: entry must be a JSON object".format(full_key)
        )
    unknown = sorted(set(raw_entry) - _ALLOWED_ENTRY_FIELDS)
    if unknown:
        raise _file_error(
            path,
            "residue {!r}: unknown field(s) {} (allowed: {})".format(
                full_key,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(_ALLOWED_ENTRY_FIELDS)),
            ),
        )
    missing = [field for field in _REQUIRED_ENTRY_FIELDS if field not in raw_entry]
    if missing:
        raise _file_error(
            path,
            "residue {!r}: missing required field(s): {}".format(
                full_key, ", ".join(missing)
            ),
        )

    if raw_entry.get("equivalent_to") is not None:
        raise _file_error(
            path,
            "residue {!r}: equivalent_to must be omitted or null; custom "
            "aliases are not supported".format(full_key),
        )

    if "key" in raw_entry:
        key_field = raw_entry["key"]
        if not isinstance(key_field, str) or not key_field:
            raise _file_error(
                path,
                "residue {!r}: field 'key' must be a non-empty string".format(
                    full_key
                ),
            )
        try:
            normalized_key = _normalize_custom_key(key_field)
        except ValueError as error:
            raise _file_error(
                path,
                "residue {!r}: field 'key' is invalid: {}".format(
                    full_key, error
                ),
            ) from error
        if normalized_key != full_key:
            raise _file_error(
                path,
                "residue {!r}: field 'key' {!r} does not match the residue "
                "ID".format(full_key, key_field),
            )

    pdb_name = raw_entry["pdb_name"]
    if not isinstance(pdb_name, str) or not _PDB_NAME_RE.fullmatch(pdb_name):
        raise _file_error(
            path,
            "residue {!r}: pdb_name {!r} must be exactly 3 uppercase ASCII "
            "alphanumeric characters [A-Z0-9]".format(full_key, pdb_name),
        )
    if pdb_name in _RESERVED_PDB_NAMES:
        if pdb_name in _CAP_KEYS:
            detail = "the cap name {!r}".format(pdb_name)
        else:
            detail = "standard residue {} ({})".format(
                _STANDARD_PDB_TO_LETTER[pdb_name], pdb_name
            )
        raise _file_error(
            path,
            "residue {!r}: pdb_name {!r} collides with {}".format(
                full_key, pdb_name, detail
            ),
        )
    try:
        builtin_spec = residue_library.spec_for_pdb_name(pdb_name)
    except FileNotFoundError:
        builtin_spec = None
    if builtin_spec is not None:
        raise _file_error(
            path,
            "residue {!r}: pdb_name {!r} collides with built-in library "
            "product {!r}".format(full_key, pdb_name, builtin_spec.key),
        )

    parent = raw_entry["parent"]
    if not isinstance(parent, str) or parent not in _PARENT_LETTERS:
        raise _file_error(
            path,
            "residue {!r}: parent {!r} must be a single-letter standard "
            "amino acid code (ACDEFGHIKLMNPQRSTVWY or lowercase D forms; "
            "ACE/NME not allowed)".format(full_key, parent),
        )
    chirality = raw_entry["chirality"]
    if not isinstance(chirality, str) or chirality not in ("L", "D"):
        raise _file_error(
            path,
            "residue {!r}: chirality {!r} must be 'L' or 'D'".format(
                full_key, chirality
            ),
        )
    expected_chirality = "L" if parent.isupper() else "D"
    if chirality != expected_chirality:
        raise _file_error(
            path,
            "residue {!r}: chirality {!r} does not match parent {!r}; "
            "uppercase parents require 'L' and lowercase parents require "
            "'D'".format(full_key, chirality, parent),
        )

    if "method" in raw_entry:
        method = raw_entry["method"]
        if not isinstance(method, str) or not method:
            raise _file_error(
                path,
                "residue {!r}: method must be a non-empty string".format(
                    full_key
                ),
            )
    else:
        method = _CUSTOM_METHOD_DEFAULT

    if "site" in raw_entry:
        site = raw_entry["site"]
        if not isinstance(site, str):
            raise _file_error(
                path,
                "residue {!r}: site must be a string".format(full_key),
            )
    else:
        site = ""

    if "provenance" in raw_entry:
        provenance = raw_entry["provenance"]
        if not isinstance(provenance, dict):
            raise _file_error(
                path,
                "residue {!r}: provenance must be a JSON object".format(
                    full_key
                ),
            )
        provenance = copy.deepcopy(provenance)
    else:
        provenance = {
            "mode": "user",
            "notes": "custom residue from {}".format(path.name),
        }

    raw_atoms = raw_entry["atoms"]
    if not isinstance(raw_atoms, list):
        raise _file_error(
            path,
            "residue {!r}: atoms must be a JSON list".format(full_key),
        )
    parsed_atoms: List[AtomSpec] = []
    seen_names: List[str] = []
    for index, raw_atom in enumerate(raw_atoms):
        atom = _parse_atom(path, full_key, index, raw_atom, seen_names)
        parsed_atoms.append(atom)
        seen_names.append(atom.name)

    if _find_unplaced_ref(parsed_atoms, _BACKBONE_ATOM_NAMES) is None:
        full_atoms = tuple(parsed_atoms)
    else:
        parent_atoms = _builtin_parent_sidechain_atoms(parent)
        if parent_atoms is None:
            raise _file_error(
                path,
                "residue {!r}: atom list is not self-contained and parent "
                "{!r} side-chain atoms are unavailable; delta mode cannot "
                "be used, so a complete atom list (N, CA, C, O plus all "
                "side-chain atoms) is required for this parent".format(
                    full_key, parent
                ),
            )
        parent_names = {atom.name for atom in parent_atoms}
        for index, atom in enumerate(parsed_atoms):
            if atom.name in parent_names:
                raise _file_error(
                    path,
                    "residue {!r} atom index {} ({!r}): duplicate atom "
                    "name {!r} collides with parent {!r} side-chain atom; "
                    "provide the complete atom list (full-tree mode) or do "
                    "not redeclare parent side-chain atoms (delta mode only "
                    "adds new atoms)".format(
                        full_key, index, atom.name, atom.name, parent
                    ),
                )
        delta_base = list(_BACKBONE_ATOM_NAMES) + [
            atom.name for atom in parent_atoms
        ]
        delta_failure = _find_unplaced_ref(parsed_atoms, delta_base)
        if delta_failure is not None:
            index, atom, ref, available = delta_failure
            parent_hint = (
                "; parent {!r} side-chain atoms ({}) are already available "
                "in delta mode".format(
                    parent,
                    ", ".join(atom.name for atom in parent_atoms),
                )
                if parent_atoms
                else ""
            )
            raise _file_error(
                path,
                "residue {!r} atom index {} ({!r}): references unplaced "
                "atom {!r} (available at this point: {}){}".format(
                    full_key,
                    index,
                    atom.name,
                    ref,
                    ", ".join(available),
                    parent_hint,
                ),
            )
        full_atoms = parent_atoms + tuple(parsed_atoms)

    return ResidueSpec(
        key=full_key,
        pdb_name=pdb_name,
        parent=parent,
        chirality=chirality,
        method=method,
        site=site,
        atoms=full_atoms,
        provenance=provenance,
        equivalent_to=None,
    )


def _parse_custom_document(
    path: Path, data: Any
) -> List[ResidueSpec]:
    if not isinstance(data, dict):
        raise _file_error(path, "top-level JSON value must be an object")
    unknown = sorted(set(data) - _ALLOWED_TOP_LEVEL_KEYS)
    if unknown:
        raise _file_error(
            path,
            "unknown top-level key(s): {} (allowed: schema_version, "
            "residues or products)".format(
                ", ".join(repr(key) for key in unknown)
            ),
        )
    if "residues" in data and "products" in data:
        raise _file_error(
            path, "must contain only one of 'residues' or 'products', not both"
        )
    if "schema_version" not in data:
        raise _file_error(
            path,
            "missing required 'schema_version' (expected integer 1)",
        )
    schema_version = data["schema_version"]
    if (
        isinstance(schema_version, bool)
        or not isinstance(schema_version, int)
        or schema_version != 1
    ):
        raise _file_error(
            path,
            "unsupported schema_version {!r}; expected integer 1".format(
                schema_version
            ),
        )
    if "residues" in data:
        section_name = "residues"
        section = data["residues"]
    elif "products" in data:
        section_name = "products"
        section = data["products"]
    else:
        raise _file_error(
            path,
            "missing residue mapping; expected a 'residues' object (or "
            "built-in-style 'products' object)",
        )
    if not isinstance(section, dict):
        raise _file_error(
            path,
            "{!r} must be a JSON object mapping residue IDs to entries".format(
                section_name
            ),
        )

    specs: List[ResidueSpec] = []
    seen_ids: Dict[str, str] = {}
    seen_pdb_names: Dict[str, str] = {}
    for raw_key, raw_entry in section.items():
        try:
            full_key = _normalize_custom_key(raw_key)
        except ValueError as error:
            raise _file_error(path, str(error)) from error
        if full_key in seen_ids:
            raise _file_error(
                path,
                "duplicate custom residue ID {!r}: entries {!r} and {!r} "
                "normalize to {!r}".format(
                    full_key,
                    seen_ids[full_key],
                    raw_key,
                    full_key,
                ),
            )
        seen_ids[full_key] = raw_key
        spec = _parse_entry(path, full_key, raw_entry)
        if spec.pdb_name in seen_pdb_names:
            raise _file_error(
                path,
                "residue {!r}: pdb_name {!r} collides with custom residue "
                "{!r} in the same file".format(
                    full_key, spec.pdb_name, seen_pdb_names[spec.pdb_name]
                ),
            )
        seen_pdb_names[spec.pdb_name] = full_key
        specs.append(spec)
    return specs


def _load_custom_file(path: Path) -> List[ResidueSpec]:
    data = _read_custom_json(path)
    return _parse_custom_document(path, data)


@lru_cache(maxsize=None)
def _file_sha256(path_str: str) -> Optional[str]:
    try:
        digest = hashlib.sha256()
        with open(path_str, "rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()
    except OSError:
        return None


@lru_cache(maxsize=None)
def _builtin_metadata() -> Dict[str, Any]:
    data_path = residue_library.DATA_PATH
    path_str = str(data_path)
    sha256 = _file_sha256(path_str)
    metadata: Dict[str, Any] = {
        "data_path": path_str,
        "sha256": sha256,
        "generated_at": None,
        "sources": {},
        "counts": {
            "parents": 0,
            "methods": 0,
            "products": 0,
            "novel": 0,
            "aliases": 0,
        },
    }
    try:
        data = residue_library._load_catalog()
    except (OSError, ValueError):
        return metadata
    products = data.get("products", {})
    novel = sum(
        1
        for entry in products.values()
        if isinstance(entry, dict) and entry.get("equivalent_to") is None
    )
    metadata.update(
        {
            "generated_at": data.get("generated_at"),
            "sources": copy.deepcopy(data.get("sources", {})),
            "counts": {
                "parents": len(data.get("parents", {})),
                "methods": len(data.get("methods", {})),
                "products": len(products),
                "novel": novel,
                "aliases": len(products) - novel,
            },
        }
    )
    return metadata


class ResidueCatalog:
    """Built-in modified-residue library plus optional custom residues.

    The public lookup methods mirror
    :mod:`PeptideConstructor.residue_library`. Custom residues are keyed by
    ``"custom:<ID>"`` and sorted by full key; built-in entries always keep
    their library order. Standard residues and caps are resolved without
    touching the built-in JSON data file.
    """

    def __init__(
        self,
        custom_specs: Optional[Mapping[str, ResidueSpec]] = None,
        custom_paths: Sequence[Union[str, Path]] = (),
    ):
        if custom_specs is None:
            custom_specs = {}
        if not isinstance(custom_specs, Mapping):
            raise ValueError(
                "custom_specs must be a mapping of custom keys to "
                "ResidueSpec objects"
            )
        normalized: Dict[str, ResidueSpec] = {}
        for raw_key, spec in custom_specs.items():
            try:
                full_key = _normalize_custom_key(raw_key)
            except ValueError as error:
                raise ValueError(
                    "Invalid custom_specs key: {}".format(error)
                ) from error
            if not isinstance(spec, ResidueSpec):
                raise ValueError(
                    "Custom residue {!r} must be a ResidueSpec, got "
                    "{}".format(full_key, type(spec).__name__)
                )
            if spec.key != full_key:
                identifier = full_key[len(_CUSTOM_PREFIX):]
                if spec.key == identifier:
                    spec = replace(spec, key=full_key)
                else:
                    raise ValueError(
                        "Custom residue spec key {!r} does not match mapping "
                        "key {!r}".format(spec.key, full_key)
                    )
            if full_key in normalized:
                raise ValueError(
                    "Duplicate custom residue key {!r} in custom_specs".format(
                        full_key
                    )
                )
            normalized[full_key] = spec

        self._custom_specs: Dict[str, ResidueSpec] = dict(
            sorted(normalized.items())
        )
        if isinstance(custom_paths, (str, Path)):
            custom_paths = (custom_paths,)
        self._custom_files: Tuple[str, ...] = tuple(
            str(path) for path in (custom_paths or ())
        )
        self._custom_pdb_names: Dict[str, ResidueSpec] = {}
        for full_key, spec in self._custom_specs.items():
            pdb_name = spec.pdb_name
            if not isinstance(pdb_name, str) or not _PDB_NAME_RE.fullmatch(
                pdb_name
            ):
                raise ValueError(
                    "Custom residue {!r} has invalid pdb_name {!r}: expected "
                    "3 uppercase ASCII alphanumeric characters".format(
                        full_key, pdb_name
                    )
                )
            if pdb_name in _RESERVED_PDB_NAMES:
                raise ValueError(
                    "Custom residue {!r} pdb_name {!r} collides with a "
                    "standard residue or cap".format(full_key, pdb_name)
                )
            try:
                builtin_spec = residue_library.spec_for_pdb_name(pdb_name)
            except FileNotFoundError:
                builtin_spec = None
            if builtin_spec is not None:
                raise ValueError(
                    "Custom residue {!r} pdb_name {!r} collides with "
                    "built-in library product {!r}".format(
                        full_key, pdb_name, builtin_spec.key
                    )
                )
            if pdb_name in self._custom_pdb_names:
                raise ValueError(
                    "Custom residues {!r} and {!r} share pdb_name "
                    "{!r}".format(
                        self._custom_pdb_names[pdb_name].key,
                        full_key,
                        pdb_name,
                    )
                )
            self._custom_pdb_names[pdb_name] = spec
            for index, atom in enumerate(spec.atoms):
                if not isinstance(atom, AtomSpec):
                    raise ValueError(
                        "Custom residue {!r} atom index {} must be an "
                        "AtomSpec, got {}".format(
                            full_key, index, type(atom).__name__
                        )
                    )
                if atom.name in _BACKBONE_ATOM_SET:
                    raise ValueError(
                        "Custom residue {!r} atom index {} ({!r}): atom "
                        "name {!r} collides with a reserved backbone atom "
                        "name".format(
                            full_key, index, atom.name, atom.name
                        )
                    )
                if atom.name == "OXT":
                    raise ValueError(
                        "Custom residue {!r} atom index {} ({!r}): atom "
                        "name {!r} is reserved for the terminal carbonyl "
                        "oxygen (OXT)".format(
                            full_key, index, atom.name, atom.name
                        )
                    )
        self._builtin_metadata_cache: Optional[Dict[str, Any]] = None

    @classmethod
    def default(cls) -> "ResidueCatalog":
        """Return the cached built-in-only catalog."""
        global _DEFAULT_CATALOG
        if _DEFAULT_CATALOG is None:
            _DEFAULT_CATALOG = cls()
        return _DEFAULT_CATALOG

    @classmethod
    def from_files(
        cls, paths: Sequence[Union[str, Path]]
    ) -> "ResidueCatalog":
        """Load custom residue JSON files and return a built-in+custom catalog.

        Files are validated and merged in the order given. Missing files
        raise :class:`FileNotFoundError`; invalid JSON or schema content
        raises :class:`ValueError` with the file path and residue/atom context
        in the message. An empty path sequence returns :meth:`default`.
        """
        if isinstance(paths, (str, Path)):
            given_paths = [paths]
        else:
            given_paths = list(paths)
        if not given_paths:
            return cls.default()

        custom_specs: Dict[str, ResidueSpec] = {}
        key_owners: Dict[str, str] = {}
        pdb_owners: Dict[str, Tuple[str, str]] = {}
        for raw_path in given_paths:
            path = Path(raw_path)
            path_text = str(raw_path)
            for spec in _load_custom_file(path):
                full_key = spec.key
                if full_key in custom_specs:
                    raise _file_error(
                        path,
                        "duplicate custom residue ID {!r} (also defined in "
                        "{})".format(full_key, key_owners[full_key]),
                    )
                pdb_name = spec.pdb_name
                if pdb_name in pdb_owners:
                    other_key, other_file = pdb_owners[pdb_name]
                    raise _file_error(
                        path,
                        "residue {!r}: pdb_name {!r} collides with custom "
                        "residue {!r} from {}".format(
                            full_key, pdb_name, other_key, other_file
                        ),
                    )
                custom_specs[full_key] = spec
                key_owners[full_key] = path_text
                pdb_owners[pdb_name] = (full_key, path_text)
        return cls(custom_specs=custom_specs, custom_paths=given_paths)

    def _builtin_info(self) -> Dict[str, Any]:
        if self._builtin_metadata_cache is None:
            self._builtin_metadata_cache = _builtin_metadata()
        return self._builtin_metadata_cache

    def _unknown_key_error(self, key: str) -> ValueError:
        suggestions = self.suggest_keys(key, limit=3)
        message = (
            "Unknown residue key {!r}: expected a standard one-letter amino "
            "acid code, ACE/NME, a built-in library product key such as "
            "'S:phosphorylation', or a custom residue key 'custom:<ID>' such "
            "as 'custom:MYRES'".format(key)
        )
        if suggestions:
            message += ". Did you mean {}?".format(
                ", ".join(repr(item) for item in suggestions)
            )
        return ValueError(message)

    # ------------------------------------------------------------------
    # Existing residue_library API
    # ------------------------------------------------------------------
    def is_standard_key(self, key: str) -> bool:
        """Return whether ``key`` is a standard one-letter code or cap."""
        return residue_library.is_standard_key(key)

    def is_library_key(self, key: str) -> bool:
        """Return whether ``key`` is a built-in product or custom key."""
        if not isinstance(key, str) or self.is_standard_key(key):
            return False
        if key in self._custom_specs:
            return True
        return residue_library.is_library_key(key)

    def is_custom_key(self, key: str) -> bool:
        """Return whether ``key`` is a loaded ``"custom:<ID>"`` key."""
        return isinstance(key, str) and key in self._custom_specs

    def is_alias_key(self, key: str) -> bool:
        """Return whether ``key`` is a built-in standard-equivalent alias."""
        if not isinstance(key, str) or self.is_standard_key(key):
            return False
        if key in self._custom_specs:
            return False
        return residue_library.is_alias_key(key)

    def resolve_key(self, key: str) -> Tuple[str, Any]:
        """Resolve a residue key into ``("standard", key)`` or a spec."""
        if not isinstance(key, str):
            raise ValueError(
                "Residue key must be a string, got {}".format(
                    type(key).__name__
                )
            )
        if residue_library.is_standard_key(key):
            return ("standard", key)
        custom_spec = self._custom_specs.get(key)
        if custom_spec is not None:
            return ("spec", custom_spec)
        try:
            return residue_library.resolve_key(key)
        except ValueError as error:
            raise self._unknown_key_error(key) from error

    def geometry_for_key(self, key: str) -> Geo:
        """Return the geometry object for a standard, built-in or custom key."""
        kind, value = self.resolve_key(key)
        if kind == "standard":
            return geometry(value)
        spec: ResidueSpec = value
        return SpecGeo(spec, geometry(spec.parent))

    def get_residue_spec(self, key: str) -> ResidueSpec:
        """Return the :class:`ResidueSpec` of a novel built-in/custom key."""
        if not isinstance(key, str):
            raise ValueError(
                "Residue key must be a string, got {}".format(
                    type(key).__name__
                )
            )
        custom_spec = self._custom_specs.get(key)
        if custom_spec is not None:
            return custom_spec
        if residue_library.is_standard_key(key):
            raise ValueError(
                "{!r} is a standard amino acid or cap, not a library product "
                "key".format(key)
            )
        try:
            return residue_library.get_residue_spec(key)
        except ValueError as error:
            try:
                is_product = residue_library.is_library_key(key)
            except (FileNotFoundError, OSError):
                is_product = False
            if is_product:
                raise
            raise self._unknown_key_error(key) from error

    def spec_for_pdb_name(self, pdb_name: str) -> Optional[ResidueSpec]:
        """Return the novel built-in or custom spec for a 3-letter PDB name."""
        if not isinstance(pdb_name, str):
            return None
        name = pdb_name.strip()
        if not name:
            return None
        if name in _RESERVED_PDB_NAMES:
            return None
        custom_spec = self._custom_pdb_names.get(name)
        if custom_spec is not None:
            return custom_spec
        return residue_library.spec_for_pdb_name(name)

    def equivalent_standard_key(self, key: str) -> Optional[str]:
        """Return the standard equivalent of a standard key or alias."""
        kind, value = self.resolve_key(key)
        if kind == "standard":
            return value
        return None

    def chirality_for_key(self, key: str) -> Optional[str]:
        """Return ``"L"`` or ``"D"`` for a residue key, or ``None`` for caps."""
        if not isinstance(key, str):
            raise ValueError(
                "Residue key must be a string, got {}".format(
                    type(key).__name__
                )
            )
        if key in _CAP_KEYS:
            return None
        if residue_library.is_standard_key(key):
            return "L" if key.isupper() else "D"
        kind, value = self.resolve_key(key)
        if kind == "standard":
            return "L" if value.isupper() else "D"
        return value.chirality

    def pdb_name_for_key(self, key: str) -> str:
        """Return the expected 3-letter PDB residue name for a key."""
        if not isinstance(key, str):
            raise ValueError(
                "Residue key must be a string, got {}".format(
                    type(key).__name__
                )
            )
        if key in _CAP_KEYS:
            return key
        custom_spec = self._custom_specs.get(key)
        if custom_spec is not None:
            return custom_spec.pdb_name
        try:
            return residue_library.pdb_name_for_key(key)
        except ValueError as error:
            raise self._unknown_key_error(key) from error

    def expected_sidechain_atom_names(self, key: str) -> Tuple[str, ...]:
        """Return heavy side-chain atom names in build order."""
        kind, value = self.resolve_key(key)
        if kind == "spec":
            return tuple(atom.name for atom in value.atoms)
        return ()

    def expected_atom_names(self, key: str) -> Tuple[str, ...]:
        """Return backbone plus side-chain atom names for a key."""
        kind, value = self.resolve_key(key)
        if kind == "spec":
            return _BACKBONE_ATOM_NAMES + tuple(
                atom.name for atom in value.atoms
            )
        return _BACKBONE_ATOM_NAMES

    def parent_keys(self) -> Tuple[str, ...]:
        """Return the 39 built-in parent keys in library order."""
        return residue_library.parent_keys()

    def method_keys(self) -> Tuple[str, ...]:
        """Return the 20 built-in modification methods in library order."""
        return residue_library.method_keys()

    def product_keys(self) -> Tuple[str, ...]:
        """Return built-in product keys followed by sorted custom keys."""
        return tuple(residue_library.product_keys()) + tuple(
            self._custom_specs.keys()
        )

    def list_modified_residues(self) -> List[Dict[str, Any]]:
        """Return built-in metadata entries followed by custom entries.

        Built-in entries are exactly those of
        :func:`residue_library.list_modified_residues`. Custom entries carry
        the same fields plus ``"source": "custom"``.
        """
        entries = residue_library.list_modified_residues()
        for spec in self._custom_specs.values():
            provenance = spec.provenance
            entries.append(
                {
                    "key": spec.key,
                    "parent": spec.parent,
                    "method": spec.method,
                    "chirality": spec.chirality,
                    "site": spec.site,
                    "pdb_name": spec.pdb_name,
                    "equivalent_to": spec.equivalent_to,
                    "provenance": (
                        copy.deepcopy(provenance)
                        if isinstance(provenance, dict)
                        else provenance
                    ),
                    "source": "custom",
                }
            )
        return entries

    def list_library_products(self) -> List[Dict[str, Any]]:
        """Alias of :meth:`list_modified_residues`."""
        return self.list_modified_residues()

    # ------------------------------------------------------------------
    # Catalog-specific helpers
    # ------------------------------------------------------------------
    def catalog_info(self) -> Dict[str, Any]:
        """Return JSON-serializable catalog metadata for CLI/manifest use."""
        builtin = self._builtin_info()
        custom_keys = list(self._custom_specs.keys())
        custom_files = list(self._custom_files)
        return {
            "schema_version": 1,
            "generated_at": builtin["generated_at"],
            "sha256": builtin["sha256"],
            "sources": {
                "builtin_data": builtin["data_path"],
                "builtin_sha256": builtin["sha256"],
                "builtin_generated_at": builtin["generated_at"],
                "builtin": copy.deepcopy(builtin["sources"]),
                "custom_files": custom_files,
            },
            "builtin_counts": dict(builtin["counts"]),
            "custom_count": len(custom_keys),
            "custom_keys": custom_keys,
            "custom_files": custom_files,
        }

    def suggest_keys(self, token: str, limit: int = 3) -> List[str]:
        """Return close residue-key matches for a mistyped token."""
        if not isinstance(token, str) or not token or limit <= 0:
            return []
        try:
            builtin_keys = residue_library.product_keys()
        except (FileNotFoundError, OSError, ValueError):
            builtin_keys = ()
        token_lower = token.lower()
        scored = []

        def add_candidate(candidate: str, priority: int, query: str) -> None:
            if candidate == token:
                return
            case_sensitive = difflib.SequenceMatcher(
                None, token, query
            ).ratio()
            case_insensitive = difflib.SequenceMatcher(
                None, token_lower, query.lower()
            ).ratio()
            if max(case_sensitive, case_insensitive) < 0.6:
                return
            scored.append(
                (case_insensitive, case_sensitive, priority, candidate)
            )

        for full_key in self._custom_specs:
            identifier = full_key[len(_CUSTOM_PREFIX):]
            case_sensitive = max(
                difflib.SequenceMatcher(None, token, full_key).ratio(),
                difflib.SequenceMatcher(None, token, identifier).ratio(),
            )
            case_insensitive = max(
                difflib.SequenceMatcher(None, token_lower, full_key.lower()).ratio(),
                difflib.SequenceMatcher(None, token_lower, identifier.lower()).ratio(),
            )
            if full_key == token or max(case_sensitive, case_insensitive) < 0.6:
                continue
            scored.append(
                (case_insensitive, case_sensitive, 0, full_key)
            )
        for key in builtin_keys:
            add_candidate(key, 1, key)
        standard_candidates = (
            tuple(_STANDARD_LETTERS)
            + tuple(_STANDARD_LETTERS.lower())
            + _CAP_KEYS
        )
        for key in standard_candidates:
            add_candidate(key, 2, key)

        scored.sort(key=lambda item: (-item[0], -item[1], item[2], item[3]))
        results: List[str] = []
        seen = set()
        for _, _, _, candidate in scored:
            if candidate in seen:
                continue
            seen.add(candidate)
            results.append(candidate)
            if len(results) >= limit:
                break
        return results


def default_catalog() -> ResidueCatalog:
    """Return the cached built-in-only :class:`ResidueCatalog`."""
    return ResidueCatalog.default()


def load_custom_residues(
    paths: Sequence[Union[str, Path]]
) -> ResidueCatalog:
    """Load custom residue files into a built-in+custom catalog."""
    return ResidueCatalog.from_files(paths)
