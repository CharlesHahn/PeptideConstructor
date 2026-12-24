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
An optional ``rotamer_dihedrals`` list of 4-atom dihedral lists
(``[["N", "CA", "CB", "OG"], ...]``) enables generic rotamers for the
residue: each dihedral rotates an acyclic placement-tree bond ``B-C`` with
``B`` toward the backbone and ``C`` downstream; reversed tuples are
canonicalized automatically, and programmatic :class:`ResidueSpec` objects
enforce the same validation.

``atoms`` supports two modes. If every reference is satisfied by the
backbone ``N``, ``CA``, ``C``, ``O`` or an earlier user atom, the list is a
complete, self-contained side-chain definition and is used unchanged. If not,
it is treated as a delta on the parent residue: the parent's built-in
side-chain atoms are prepended automatically (available for the 39 built-in
parents; not for parent ``g``, which requires a complete atom list) and the
stored :class:`ResidueSpec` always contains the complete atom tree. Atom names
``N``, ``CA``, ``C``, ``O`` and ``OXT`` are reserved.

Programmatic ``ResidueSpec`` objects passed to ``ResidueCatalog`` enforce the
same field invariants as JSON entries: ``method`` must be a non-empty token
matching ``^[A-Za-z0-9_.+-]+$`` and ``site`` a token matching
``^[A-Za-z0-9_.+-]*$`` (no whitespace, commas, parentheses or control
characters); elements must be real heavy-element symbols (case-normalized,
hydrogen isotopes such as H/D/T rejected); provenance must be a JSON object
with string keys and finite JSON-safe values; and custom aliases
(``equivalent_to``) are rejected. ``from_files`` deduplicates identical files
by resolved identity and reports unreadable paths as ``ValueError`` (missing
files remain ``FileNotFoundError``).

An optional ``ccd_provider`` (normally
:class:`~PeptideConstructor.ccd_provider.CCDProvider`) enables on-demand
resolution of explicit ``"ccd:<ID>"`` keys; resolved CCD specs are cached in
the catalog, participate in collision checks and ``spec_for_pdb_name``, and
are not enumerated by ``product_keys`` or default ``list_modified_residues``.
``spec_for_pdb_name`` also lazily recognizes cached ``<ID>.cif`` files (and
components resolved in provider memory) outside standard/cap/custom/builtin
precedence without triggering network fetches; ``list_ccd_residues`` and
``list_modified_residues(include_ccd=True)`` expose cached CCD metadata.
"""

import copy
import difflib
import hashlib
import json
import math
import os
import re
from dataclasses import replace
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from . import residue_library
from .constants import (
    BACKBONE_ATOM_NAMES,
    CAP_RESIDUES,
    CAP_RESIDUE_SET,
    STANDARD_CODES,
    STANDARD_LETTERS,
    STANDARD_PDB_NAMES,
    THREE_TO_ONE,
)
from .Geometry import Geo, geometry
from .ccd_provider import CCDProvider, normalize_ccd_id
from .residue_spec import (
    AtomSpec,
    ResidueSpec,
    SpecGeo,
    atom_spec_from_dict,
    normalize_rotamer_dihedrals,
)

__all__ = ["ResidueCatalog", "default_catalog", "load_custom_residues"]

# Backward-compatible aliases for the shared symbol tables in
# :mod:`PeptideConstructor.constants`.
_STANDARD_LETTERS = STANDARD_CODES
_PARENT_LETTERS = STANDARD_LETTERS
_CAP_KEYS = CAP_RESIDUES
_STANDARD_PDB_TO_LETTER = THREE_TO_ONE
_RESERVED_PDB_NAMES = STANDARD_PDB_NAMES | CAP_RESIDUE_SET
_BACKBONE_ATOM_NAMES = BACKBONE_ATOM_NAMES
_BACKBONE_ATOM_SET = frozenset(_BACKBONE_ATOM_NAMES)
_CUSTOM_PREFIX = "custom:"
_CCD_PREFIX = "ccd:"

_ID_RE = re.compile(r"^[A-Za-z0-9_-]+$")
_PDB_NAME_RE = re.compile(r"^[A-Z0-9]{3}$")
_ATOM_NAME_RE = re.compile(r"^[A-Z][A-Z0-9]{0,3}$")
_ELEMENT_RE = re.compile(r"^[A-Za-z]{1,2}$")
_METHOD_RE = re.compile(r"^[A-Za-z0-9_.+-]+$")
_SITE_RE = re.compile(r"^[A-Za-z0-9_.+-]*$")

# Real chemical element symbols, stored in the uppercase form used by the
# residue library. Custom residues are heavy-atom only, so hydrogen isotopes
# are rejected explicitly (see _HEAVY_ONLY_HYDROGEN).
_ELEMENT_SYMBOLS = frozenset(
    "H HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN "
    "FE CO NI CU ZN GA GE AS SE BR KR RB SR Y ZR NB MO TC RU RH PD AG "
    "CD IN SN SB TE I XE CS BA LA CE PR ND PM SM EU GD TB DY HO ER TM "
    "YB LU HF TA W RE OS IR PT AU HG TL PB BI PO AT RN FR RA AC TH PA "
    "U NP PU AM CM BK CF ES FM MD NO LR RF DB SG BH HS MT DS RG CN NH "
    "FL MC LV TS OG".split()
)
_HEAVY_ONLY_HYDROGEN = {
    "H": "hydrogen",
    "D": "deuterium",
    "T": "tritium",
    "1H": "hydrogen",
    "2H": "deuterium",
    "3H": "tritium",
}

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
        "rotamer_dihedrals",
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
_BUILTIN_PARENT_ATOMS_CACHE: Dict[
    Tuple[str, int, str], Tuple[Any, Tuple[AtomSpec, ...]]
] = {}
_BUILTIN_METADATA_CACHE: Dict[
    str, Tuple[Any, Dict[str, Any]]
] = {}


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


class _NonFiniteJSONNumber:
    """Placeholder for a JSON float token that overflows to infinity."""

    __slots__ = ("text",)

    def __init__(self, text: str):
        self.text = text

    def __repr__(self) -> str:
        return self.text


class _NonFiniteJSONError(ValueError):
    """Raised when a parsed custom JSON document contains a non-finite float."""


def _parse_json_float(text: str):
    number = float(text)
    if math.isfinite(number):
        return number
    return _NonFiniteJSONNumber(text)


def _json_path_text(parts: Sequence[Union[str, int]]) -> str:
    result = "$"
    for part in parts:
        if isinstance(part, int):
            result += "[{}]".format(part)
        else:
            result += "[{!r}]".format(part)
    return result


def _scan_nonfinite_json(value: Any, parts: List[Union[str, int]], root: Any):
    if isinstance(value, _NonFiniteJSONNumber):
        path_text = _json_path_text(parts)
        context = ""
        if (
            len(parts) >= 5
            and parts[0] in ("residues", "products")
            and isinstance(parts[1], str)
            and parts[2] == "atoms"
            and isinstance(parts[3], int)
        ):
            raw_id = parts[1]
            atom_index = parts[3]
            try:
                residue_key = _normalize_custom_key(raw_id)
            except ValueError:
                residue_key = raw_id
            atom_name = None
            try:
                entry = root[parts[0]][raw_id]
                atom_list = (
                    entry.get("atoms") if isinstance(entry, dict) else None
                )
                if (
                    isinstance(atom_list, list)
                    and 0 <= atom_index < len(atom_list)
                    and isinstance(atom_list[atom_index], dict)
                    and isinstance(atom_list[atom_index].get("name"), str)
                ):
                    atom_name = atom_list[atom_index]["name"]
            except (KeyError, TypeError, IndexError):
                pass
            if atom_name is not None:
                context = (
                    " (residue {!r} atom index {} ({!r}))".format(
                        residue_key, atom_index, atom_name
                    )
                )
            else:
                context = " (residue {!r} atom index {})".format(
                    residue_key, atom_index
                )
        raise _NonFiniteJSONError(
            "non-finite JSON number {!r} must be finite at {}{}".format(
                value.text, path_text, context
            )
        )
    if isinstance(value, dict):
        for key, item in value.items():
            _scan_nonfinite_json(item, parts + [key], root)
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _scan_nonfinite_json(item, parts + [index], root)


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


def _normalize_ccd_key(raw_key: object) -> str:
    """Normalize ``ccd:<ID>`` and validate the component ID."""
    if not isinstance(raw_key, str) or not raw_key:
        raise ValueError(
            "invalid CCD residue key {!r}: must be a non-empty string".format(
                raw_key
            )
        )
    if not raw_key.startswith(_CCD_PREFIX):
        raise ValueError(
            "invalid CCD residue key {!r}: expected the 'ccd:' "
            "prefix".format(raw_key)
        )
    suffix = raw_key[len(_CCD_PREFIX):]
    try:
        component_id = normalize_ccd_id(suffix, allow_key_prefix=False)
    except ValueError as error:
        raise ValueError(
            "invalid CCD residue key {!r}: {}".format(raw_key, error)
        ) from error
    return _CCD_PREFIX + component_id


def _read_custom_json(path: Path) -> Any:
    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(
                handle,
                object_pairs_hook=_json_object_without_duplicates,
                parse_constant=_reject_json_constant,
                parse_float=_parse_json_float,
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
    except OSError as error:
        raise _file_error(
            path, "cannot read file: {}".format(error)
        ) from error
    except ValueError as error:
        raise _file_error(path, "malformed JSON: {}".format(error)) from error
    try:
        _scan_nonfinite_json(data, [], data)
    except _NonFiniteJSONError as error:
        raise _file_error(path, str(error)) from error
    return data


def _atom_label(
    residue_key: str, index: int, name: Optional[str] = None
) -> str:
    if name is None:
        return "residue {!r} atom index {}".format(residue_key, index)
    return "residue {!r} atom index {} ({!r})".format(
        residue_key, index, name
    )


def _validate_atom_name(
    name: Any,
    residue_key: str,
    index: int,
    seen_names: Sequence[str],
) -> str:
    if not isinstance(name, str) or not _ATOM_NAME_RE.fullmatch(name):
        raise ValueError(
            "{}: atom name {!r} must match ^[A-Z][A-Z0-9]{{0,3}}$ "
            "(1-4 uppercase letters/digits starting with a letter)".format(
                _atom_label(residue_key, index), name
            )
        )
    label = _atom_label(residue_key, index, name)
    if name in _BACKBONE_ATOM_SET:
        raise ValueError(
            "{}: atom name {!r} collides with a reserved backbone atom "
            "name".format(label, name)
        )
    if name == "OXT":
        raise ValueError(
            "{}: atom name {!r} is reserved for the terminal carbonyl "
            "oxygen (OXT)".format(label, name)
        )
    if name in seen_names:
        raise ValueError(
            "{}: duplicate atom name {!r}".format(label, name)
        )
    return name


def _validate_element_symbol(element: Any, label: str) -> str:
    if isinstance(element, str) and element.upper() in _HEAVY_ONLY_HYDROGEN:
        canonical = element.upper()
        raise ValueError(
            "{}: element {!r} ({}) is not allowed: custom residues are "
            "heavy-atom only (hydrogen isotopes H, D and T are "
            "rejected)".format(
                label, element, _HEAVY_ONLY_HYDROGEN[canonical]
            )
        )
    if not isinstance(element, str) or not _ELEMENT_RE.fullmatch(element):
        raise ValueError(
            "{}: element {!r} must be a 1-2 letter chemical element "
            "symbol".format(label, element)
        )
    canonical = element.upper()
    if canonical not in _ELEMENT_SYMBOLS:
        raise ValueError(
            "{}: element {!r} is not a recognized chemical element "
            "symbol".format(label, element)
        )
    return canonical


def _validate_refs_field(
    refs: Any, label: str
) -> Tuple[str, str, str]:
    if not isinstance(refs, (list, tuple)):
        raise ValueError(
            "{}: refs must be a list of exactly three atom names".format(
                label
            )
        )
    if len(refs) != 3 or not all(isinstance(ref, str) for ref in refs):
        raise ValueError(
            "{}: refs must contain exactly three atom name strings, got "
            "{!r}".format(label, refs)
        )
    if len(set(refs)) != 3:
        raise ValueError(
            "{}: refs must be three distinct atom names, got {!r}".format(
                label, refs
            )
        )
    return (refs[0], refs[1], refs[2])


def _validate_geometry_number(
    label: str,
    field_name: str,
    value: Any,
    bounds: Tuple[float, float],
) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(
            "{}: {} must be a finite number, got {!r}".format(
                label, field_name, value
            )
        )
    try:
        number = float(value)
    except OverflowError as error:
        raise ValueError(
            "{}: {} must be finite, got {!r}".format(
                label, field_name, value
            )
        ) from error
    if not math.isfinite(number):
        raise ValueError(
            "{}: {} must be finite, got {!r}".format(
                label, field_name, value
            )
        )
    low, high = bounds
    if number < low or number > high:
        raise ValueError(
            "{}: {} {!r} is outside the allowed range [{}, {}]".format(
                label, field_name, value, low, high
            )
        )
    return number


def _validate_method_value(method: Any, full_key: str) -> str:
    if not isinstance(method, str) or not _METHOD_RE.fullmatch(method):
        raise ValueError(
            "residue {!r}: method {!r} must be a non-empty safe token "
            "matching ^[A-Za-z0-9_.+-]+$ (no whitespace, commas, "
            "parentheses or control characters)".format(full_key, method)
        )
    return method


def _validate_site_value(site: Any, full_key: str) -> str:
    if not isinstance(site, str) or not _SITE_RE.fullmatch(site):
        raise ValueError(
            "residue {!r}: site {!r} must be a safe token matching "
            "^[A-Za-z0-9_.+-]*$ (empty allowed; no whitespace, commas, "
            "parentheses or control characters)".format(full_key, site)
        )
    return site


def _validate_parent_chirality(
    parent: Any, chirality: Any, full_key: str
) -> None:
    if not isinstance(parent, str) or parent not in _PARENT_LETTERS:
        raise ValueError(
            "residue {!r}: parent {!r} must be a single-letter standard "
            "amino acid code (ACDEFGHIKLMNPQRSTVWY or lowercase D forms; "
            "ACE/NME not allowed)".format(full_key, parent)
        )
    if not isinstance(chirality, str) or chirality not in ("L", "D"):
        raise ValueError(
            "residue {!r}: chirality {!r} must be 'L' or 'D'".format(
                full_key, chirality
            )
        )
    expected_chirality = "L" if parent.isupper() else "D"
    if chirality != expected_chirality:
        raise ValueError(
            "residue {!r}: chirality {!r} does not match parent {!r}; "
            "uppercase parents require 'L' and lowercase parents require "
            "'D'".format(full_key, chirality, parent)
        )


def _validate_pdb_name_value(pdb_name: Any, full_key: str) -> str:
    if not isinstance(pdb_name, str) or not _PDB_NAME_RE.fullmatch(pdb_name):
        raise ValueError(
            "residue {!r}: invalid pdb_name {!r}: must be exactly 3 "
            "uppercase ASCII alphanumeric characters [A-Z0-9]".format(
                full_key, pdb_name
            )
        )
    if pdb_name in _RESERVED_PDB_NAMES:
        if pdb_name in _CAP_KEYS:
            detail = "the cap name {!r}".format(pdb_name)
        else:
            detail = "standard residue {} ({})".format(
                _STANDARD_PDB_TO_LETTER[pdb_name], pdb_name
            )
        raise ValueError(
            "residue {!r}: pdb_name {!r} collides with standard residue "
            "or cap: {}".format(full_key, pdb_name, detail)
        )
    try:
        builtin_spec = residue_library.spec_for_pdb_name(pdb_name)
    except (OSError, ValueError):
        # Built-in data can be missing or corrupt; complete self-contained
        # custom definitions remain usable, while catalog_info() and delta
        # mode propagate the underlying built-in data error with its path.
        builtin_spec = None
    if builtin_spec is not None:
        raise ValueError(
            "residue {!r}: pdb_name {!r} collides with built-in library "
            "product {!r}".format(full_key, pdb_name, builtin_spec.key)
        )
    return pdb_name


def _validate_provenance_value(provenance: Any, full_key: str) -> None:
    if not isinstance(provenance, dict):
        raise ValueError(
            "residue {!r}: provenance must be a JSON object (dict with "
            "string keys), got {}".format(
                full_key, type(provenance).__name__
            )
        )
    seen_containers = set()

    def walk(value: Any, path: str) -> None:
        if value is None or isinstance(value, (str, bool)):
            return
        if isinstance(value, (int, float)):
            if isinstance(value, float) and not math.isfinite(value):
                raise ValueError(
                    "residue {!r}: provenance at {} contains non-finite "
                    "number {!r}; only finite JSON values are allowed".format(
                        full_key, path, value
                    )
                )
            return
        if isinstance(value, dict):
            container_id = id(value)
            if container_id in seen_containers:
                raise ValueError(
                    "residue {!r}: provenance at {} contains a cyclic "
                    "reference".format(full_key, path)
                )
            seen_containers.add(container_id)
            try:
                for key, item in value.items():
                    if not isinstance(key, str):
                        raise ValueError(
                            "residue {!r}: provenance at {} has non-string "
                            "key {!r}; JSON object keys must be "
                            "strings".format(full_key, path, key)
                        )
                    walk(item, "{}[{!r}]".format(path, key))
            finally:
                seen_containers.remove(container_id)
            return
        if isinstance(value, list):
            container_id = id(value)
            if container_id in seen_containers:
                raise ValueError(
                    "residue {!r}: provenance at {} contains a cyclic "
                    "reference".format(full_key, path)
                )
            seen_containers.add(container_id)
            try:
                for index, item in enumerate(value):
                    walk(item, "{}[{}]".format(path, index))
            finally:
                seen_containers.remove(container_id)
            return
        raise ValueError(
            "residue {!r}: provenance at {} has non-JSON type {} ({!r}); "
            "allowed types are dict, list, str, int, finite float, bool "
            "and null".format(
                full_key, path, type(value).__name__, value
            )
        )

    for key, value in provenance.items():
        if not isinstance(key, str):
            raise ValueError(
                "residue {!r}: provenance has non-string key {!r}; JSON "
                "object keys must be strings".format(full_key, key)
            )
        walk(value, "[{!r}]".format(key))
    try:
        json.dumps(provenance, allow_nan=False)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(
            "residue {!r}: provenance is not JSON-serializable: {}".format(
                full_key, error
            )
        ) from error


def _parse_atom(
    residue_key: str,
    index: int,
    raw_atom: Any,
    seen_names: Sequence[str],
) -> AtomSpec:
    label = _atom_label(residue_key, index)
    if not isinstance(raw_atom, dict):
        raise ValueError(
            "{}: atom entry must be a JSON object".format(label)
        )
    unknown = sorted(set(raw_atom) - _ALLOWED_ATOM_FIELDS)
    if unknown:
        raise ValueError(
            "{}: unknown field(s) {} (allowed: {})".format(
                label,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(_ALLOWED_ATOM_FIELDS)),
            )
        )
    missing = [field for field in _REQUIRED_ATOM_FIELDS if field not in raw_atom]
    if missing:
        raise ValueError(
            "{}: missing required field(s): {}".format(
                label, ", ".join(missing)
            )
        )
    name = _validate_atom_name(
        raw_atom["name"], residue_key, index, seen_names
    )
    label = _atom_label(residue_key, index, name)
    element = _validate_element_symbol(raw_atom["element"], label)
    refs = _validate_refs_field(raw_atom["refs"], label)
    length = _validate_geometry_number(
        label, "length", raw_atom["length"], _LENGTH_RANGE
    )
    angle = _validate_geometry_number(
        label, "angle", raw_atom["angle"], _ANGLE_RANGE
    )
    dihedral = _validate_geometry_number(
        label, "dihedral", raw_atom["dihedral"], _DIHEDRAL_RANGE
    )
    return AtomSpec(
        name=name,
        element=element,
        refs=refs,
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


def _library_data_path_text() -> str:
    try:
        return str(residue_library.DATA_PATH)
    except Exception:
        return repr(residue_library.DATA_PATH)


def _load_builtin_library_for_lookup() -> Dict[str, Any]:
    """Load the built-in catalog with data-path context on failure.

    Missing files propagate as ``FileNotFoundError``; corrupt JSON, wrong
    schema versions and invalid catalog structure are re-raised as
    ``ValueError`` mentioning the attempted data path so catalog lookups
    never rewrite a broken built-in library as an unknown residue key.
    """
    try:
        return residue_library.load_catalog()
    except FileNotFoundError:
        raise
    except ValueError as error:
        path_text = _library_data_path_text()
        if path_text in str(error):
            raise
        raise ValueError(
            "Could not read residue library data from {}: {}".format(
                path_text, error
            )
        ) from error


def _builtin_parent_sidechain_atoms(
    parent: str,
) -> Optional[Tuple[AtomSpec, ...]]:
    try:
        data_path_text, catalog = residue_library._catalog_snapshot()
    except FileNotFoundError as error:
        try:
            data_path_text = str(residue_library.DATA_PATH)
        except Exception:
            data_path_text = repr(residue_library.DATA_PATH)
        raise FileNotFoundError(
            "Residue library data file not found at {}; cannot resolve "
            "parent {!r} side-chain atoms for custom residue delta "
            "definition".format(data_path_text, parent)
        ) from error
    except (OSError, ValueError) as error:
        try:
            data_path_text = str(residue_library.DATA_PATH)
        except Exception:
            data_path_text = repr(residue_library.DATA_PATH)
        raise ValueError(
            "Could not read residue library data from {} while resolving "
            "parent {!r} side-chain atoms for custom residue delta "
            "definition: {}".format(data_path_text, parent, error)
        ) from error
    cache_key = (data_path_text, id(catalog), parent)
    cached = _BUILTIN_PARENT_ATOMS_CACHE.get(cache_key)
    if cached is not None and cached[0] is catalog:
        return cached[1]
    parent_entry = catalog.get("parents", {}).get(parent)
    if parent_entry is None:
        return None
    if not isinstance(parent_entry, dict):
        raise ValueError(
            "Built-in residue library parent {!r} entry at {} is invalid "
            "(expected an object)".format(parent, data_path_text)
        )
    raw_atoms = parent_entry.get("sidechain_atoms")
    if not isinstance(raw_atoms, list):
        raise ValueError(
            "Built-in residue library parent {!r} at {} is missing a "
            "valid 'sidechain_atoms' list".format(parent, data_path_text)
        )
    try:
        atoms = tuple(atom_spec_from_dict(raw) for raw in raw_atoms)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Built-in residue library parent {!r} side-chain atoms at {} "
            "are invalid: {}".format(parent, data_path_text, error)
        ) from error
    # Keep a reference to the catalog so its id cannot be recycled while the
    # cache entry exists.
    _BUILTIN_PARENT_ATOMS_CACHE[cache_key] = (catalog, atoms)
    return atoms


def _parse_entry(
    path: Path, full_key: str, raw_entry: Any
) -> ResidueSpec:
    try:
        return _parse_entry_unwrapped(path.name, full_key, raw_entry)
    except FileNotFoundError as error:
        raise FileNotFoundError(
            "Invalid custom residue file {}: {}".format(path, error)
        ) from error
    except ValueError as error:
        raise _file_error(path, str(error)) from error


def _parse_entry_unwrapped(
    source_name: str, full_key: str, raw_entry: Any
) -> ResidueSpec:
    if not isinstance(raw_entry, dict):
        raise ValueError(
            "residue {!r}: entry must be a JSON object".format(full_key)
        )
    unknown = sorted(set(raw_entry) - _ALLOWED_ENTRY_FIELDS)
    if unknown:
        raise ValueError(
            "residue {!r}: unknown field(s) {} (allowed: {})".format(
                full_key,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(_ALLOWED_ENTRY_FIELDS)),
            )
        )
    missing = [field for field in _REQUIRED_ENTRY_FIELDS if field not in raw_entry]
    if missing:
        raise ValueError(
            "residue {!r}: missing required field(s): {}".format(
                full_key, ", ".join(missing)
            )
        )

    if raw_entry.get("equivalent_to") is not None:
        raise ValueError(
            "residue {!r}: equivalent_to must be omitted or null; custom "
            "aliases are not supported".format(full_key)
        )

    if "key" in raw_entry:
        key_field = raw_entry["key"]
        if not isinstance(key_field, str) or not key_field:
            raise ValueError(
                "residue {!r}: field 'key' must be a non-empty string".format(
                    full_key
                )
            )
        try:
            normalized_key = _normalize_custom_key(key_field)
        except ValueError as error:
            raise ValueError(
                "residue {!r}: field 'key' is invalid: {}".format(
                    full_key, error
                )
            ) from error
        if normalized_key != full_key:
            raise ValueError(
                "residue {!r}: field 'key' {!r} does not match the residue "
                "ID".format(full_key, key_field)
            )

    pdb_name = _validate_pdb_name_value(raw_entry["pdb_name"], full_key)
    parent = raw_entry["parent"]
    chirality = raw_entry["chirality"]
    _validate_parent_chirality(parent, chirality, full_key)

    if "method" in raw_entry:
        method = _validate_method_value(raw_entry["method"], full_key)
    else:
        method = _CUSTOM_METHOD_DEFAULT

    if "site" in raw_entry:
        site = _validate_site_value(raw_entry["site"], full_key)
    else:
        site = ""

    if "provenance" in raw_entry:
        provenance_raw = raw_entry["provenance"]
        _validate_provenance_value(provenance_raw, full_key)
        provenance = copy.deepcopy(provenance_raw)
    else:
        provenance = {
            "mode": "user",
            "notes": "custom residue from {}".format(source_name),
        }

    raw_atoms = raw_entry["atoms"]
    if not isinstance(raw_atoms, list):
        raise ValueError(
            "residue {!r}: atoms must be a JSON list".format(full_key)
        )
    parsed_atoms: List[AtomSpec] = []
    seen_names: List[str] = []
    for index, raw_atom in enumerate(raw_atoms):
        atom = _parse_atom(full_key, index, raw_atom, seen_names)
        parsed_atoms.append(atom)
        seen_names.append(atom.name)

    if _find_unplaced_ref(parsed_atoms, _BACKBONE_ATOM_NAMES) is None:
        full_atoms = tuple(parsed_atoms)
    else:
        parent_atoms = _builtin_parent_sidechain_atoms(parent)
        if parent_atoms is None:
            raise ValueError(
                "residue {!r}: atom list is not self-contained and parent "
                "{!r} side-chain atoms are unavailable; delta mode cannot "
                "be used, so a complete atom list (N, CA, C, O plus all "
                "side-chain atoms) is required for this parent".format(
                    full_key, parent
                )
            )
        parent_names = {atom.name for atom in parent_atoms}
        for index, atom in enumerate(parsed_atoms):
            if atom.name in parent_names:
                raise ValueError(
                    "residue {!r} atom index {} ({!r}): duplicate atom "
                    "name {!r} collides with parent {!r} side-chain atom; "
                    "provide the complete atom list (full-tree mode) or do "
                    "not redeclare parent side-chain atoms (delta mode only "
                    "adds new atoms)".format(
                        full_key, index, atom.name, atom.name, parent
                    )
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
            raise ValueError(
                "residue {!r} atom index {} ({!r}): references unplaced "
                "atom {!r} (available at this point: {}){}".format(
                    full_key,
                    index,
                    atom.name,
                    ref,
                    ", ".join(available),
                    parent_hint,
                )
            )
        full_atoms = parent_atoms + tuple(parsed_atoms)

    if "rotamer_dihedrals" in raw_entry:
        rotamer_dihedrals = normalize_rotamer_dihedrals(
            raw_entry["rotamer_dihedrals"],
            full_atoms,
            context="residue {!r}".format(full_key),
            parent=parent,
        )
    else:
        rotamer_dihedrals = ()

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
        rotamer_dihedrals=rotamer_dihedrals,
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


def _file_sha256(path_str: str) -> Optional[str]:
    try:
        digest = hashlib.sha256()
        with open(path_str, "rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()
    except OSError:
        return None


def _builtin_metadata() -> Dict[str, Any]:
    try:
        path_str, data = residue_library._catalog_snapshot()
    except FileNotFoundError as error:
        try:
            path_str = str(residue_library.DATA_PATH)
        except Exception:
            path_str = repr(residue_library.DATA_PATH)
        raise FileNotFoundError(
            "Built-in residue library data file not found at {} while "
            "reading catalog metadata: {}".format(path_str, error)
        ) from error
    except (OSError, ValueError) as error:
        try:
            path_str = str(residue_library.DATA_PATH)
        except Exception:
            path_str = repr(residue_library.DATA_PATH)
        raise ValueError(
            "Could not read built-in residue library data from {} while "
            "reading catalog metadata: {}".format(path_str, error)
        ) from error
    cached = _BUILTIN_METADATA_CACHE.get(path_str)
    if cached is not None and cached[0] is data:
        return cached[1]
    sha256 = _file_sha256(path_str)
    products = data.get("products", {})
    novel = sum(
        1
        for entry in products.values()
        if isinstance(entry, dict) and entry.get("equivalent_to") is None
    )
    metadata: Dict[str, Any] = {
        "data_path": path_str,
        "sha256": sha256,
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
    _BUILTIN_METADATA_CACHE[path_str] = (data, metadata)
    return metadata


def _validate_programmatic_spec(
    spec: ResidueSpec, full_key: str
) -> ResidueSpec:
    if spec.equivalent_to is not None:
        raise ValueError(
            "residue {!r}: equivalent_to must be None; custom aliases are "
            "not supported".format(full_key)
        )
    pdb_name = _validate_pdb_name_value(spec.pdb_name, full_key)
    parent = spec.parent
    chirality = spec.chirality
    _validate_parent_chirality(parent, chirality, full_key)
    method = spec.method
    site = spec.site
    method_omitted = method is None
    site_omitted = site is None
    if method_omitted:
        method = _CUSTOM_METHOD_DEFAULT
    if site_omitted:
        site = ""
    _validate_method_value(method, full_key)
    _validate_site_value(site, full_key)
    _validate_provenance_value(spec.provenance, full_key)

    seen_names: List[str] = []
    atoms_out: List[AtomSpec] = []
    atoms_changed = False
    for index, atom in enumerate(spec.atoms):
        if not isinstance(atom, AtomSpec):
            raise ValueError(
                "residue {!r} atom index {} must be an AtomSpec, got "
                "{}".format(full_key, index, type(atom).__name__)
            )
        name = _validate_atom_name(
            atom.name, full_key, index, seen_names
        )
        label = _atom_label(full_key, index, name)
        element = _validate_element_symbol(atom.element, label)
        refs = _validate_refs_field(atom.refs, label)
        _validate_geometry_number(
            label, "length", atom.length, _LENGTH_RANGE
        )
        _validate_geometry_number(
            label, "angle", atom.angle, _ANGLE_RANGE
        )
        _validate_geometry_number(
            label, "dihedral", atom.dihedral, _DIHEDRAL_RANGE
        )
        seen_names.append(name)
        if element != atom.element or refs != tuple(atom.refs):
            atoms_out.append(
                replace(atom, name=name, element=element, refs=refs)
            )
            atoms_changed = True
        else:
            atoms_out.append(atom)

    failure = _find_unplaced_ref(atoms_out, _BACKBONE_ATOM_NAMES)
    if failure is not None:
        index, atom, ref, available = failure
        hint = (
            "; programmatic ResidueSpec atoms must provide a complete "
            "self-contained atom list (delta expansion is only supported "
            "for custom JSON files)"
        )
        if parent == "g":
            hint += (
                "; parent 'g' has no built-in side-chain atoms and "
                "requires a complete atom list"
            )
        raise ValueError(
            "residue {!r} atom index {} ({!r}): references unplaced atom "
            "{!r} (available at this point: {}){}".format(
                full_key,
                index,
                atom.name,
                ref,
                ", ".join(available),
                hint,
            )
        )

    raw_rotamer_dihedrals = getattr(spec, "rotamer_dihedrals", ())
    normalized_rotamers = normalize_rotamer_dihedrals(
        raw_rotamer_dihedrals,
        tuple(atoms_out),
        context="residue {!r}".format(full_key),
        parent=parent,
    )
    rotamers_changed = normalized_rotamers != raw_rotamer_dihedrals

    if method_omitted or site_omitted or atoms_changed or rotamers_changed:
        return replace(
            spec,
            pdb_name=pdb_name,
            method=method,
            site=site,
            atoms=tuple(atoms_out),
            rotamer_dihedrals=normalized_rotamers,
        )
    return spec


def _file_identity(path: Path):
    try:
        stat_result = path.stat()
    except OSError:
        try:
            return ("resolved", str(path.resolve(strict=False)))
        except (OSError, RuntimeError):
            return ("realpath", os.path.realpath(str(path)))
    return ("inode", stat_result.st_dev, stat_result.st_ino)


class ResidueCatalog:
    """Built-in modified-residue library plus optional custom residues.

    The public lookup methods mirror
    :mod:`PeptideConstructor.residue_library`. Custom residues are keyed by
    ``"custom:<ID>"`` and sorted by full key; built-in entries always keep
    their library order. Standard residues and caps are resolved without
    touching the built-in JSON data file. Programmatic ``custom_specs`` are
    validated with the same invariants as custom JSON files; file loading is
    only available through :meth:`from_files` (a non-empty ``custom_paths``
    argument to the constructor raises ``ValueError``).

    When a ``ccd_provider`` (normally a
    :class:`~PeptideConstructor.ccd_provider.CCDProvider`) is supplied,
    explicit ``"ccd:<ID>"`` keys are resolved on demand through that provider
    and the resolved specs are validated and cached by the catalog. Standard
    residues, caps, loaded custom specs and built-in library products always
    keep precedence: a CCD key whose component ID/PDB name collides with any
    of them is rejected with a clear ``ValueError`` before the provider is
    called. ``spec_for_pdb_name`` never triggers a CCD network fetch; it
    recognizes resolved CCD specs and, when ``<ID>.cif`` already exists in the
    provider cache directory, lazily parses/verifies that cached component
    offline regardless of the provider's ``offline`` flag. Missing cache
    files return ``None``; malformed or unsupported cached files propagate a
    clear ``ValueError`` naming the component ID and cache path.
    """

    def __init__(
        self,
        custom_specs: Optional[Mapping[str, ResidueSpec]] = None,
        custom_paths: Sequence[Union[str, Path]] = (),
        *,
        ccd_provider: Optional[CCDProvider] = None,
    ):
        """Create a catalog from validated programmatic ResidueSpec objects.

        Programmatic specs enforce the same schema invariants as custom JSON
        files (key/pdb/parent/chirality/atom/refs/element/geometry/method/
        site/provenance/equivalent_to). Programmatic specs must provide
        complete self-contained atom lists; delta expansion is only performed
        for custom JSON files. ``method=None``/``site=None`` (the
        :class:`ResidueSpec` defaults) are normalized to ``"custom"``/``""``
        and lowercase element symbols are normalized to uppercase.
        ``custom_paths`` must be empty: file loading is only performed by
        :meth:`from_files`; a non-empty value raises ``ValueError`` directing
        callers to ``from_files``.

        ``ccd_provider`` is an optional CCD provider object exposing a
        callable ``resolve_spec(component_id)`` method; it enables explicit
        ``"ccd:<ID>"`` keys. The default is ``None`` (built-in/custom keys
        only).
        """
        if ccd_provider is not None and not callable(
            getattr(ccd_provider, "resolve_spec", None)
        ):
            raise ValueError(
                "ccd_provider must provide a callable "
                "resolve_spec(component_id) method, got {}".format(
                    type(ccd_provider).__name__
                )
            )
        if custom_paths is not None:
            if isinstance(custom_paths, (str, Path)):
                provided_paths = [custom_paths]
            else:
                try:
                    provided_paths = list(custom_paths)
                except TypeError as error:
                    raise ValueError(
                        "ResidueCatalog custom_paths must be empty; use "
                        "ResidueCatalog.from_files(paths) to load custom "
                        "residue files"
                    ) from error
            if provided_paths:
                raise ValueError(
                    "ResidueCatalog.__init__ does not load residue files "
                    "from custom_paths; use ResidueCatalog.from_files(paths) "
                    "to load custom residue files (or omit custom_paths when "
                    "passing custom_specs)"
                )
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
            if not isinstance(spec.key, str) or not spec.key:
                raise ValueError(
                    "Custom residue spec key {!r} does not match mapping "
                    "key {!r}".format(spec.key, full_key)
                )
            try:
                normalized_spec_key = _normalize_custom_key(spec.key)
            except ValueError as error:
                raise ValueError(
                    "Custom residue spec key {!r} is invalid: {}".format(
                        spec.key, error
                    )
                ) from error
            if normalized_spec_key != full_key:
                raise ValueError(
                    "Custom residue spec key {!r} does not match mapping "
                    "key {!r}".format(spec.key, full_key)
                )
            if spec.key != full_key:
                spec = replace(spec, key=full_key)
            if full_key in normalized:
                raise ValueError(
                    "Duplicate custom residue key {!r} in custom_specs".format(
                        full_key
                    )
                )
            normalized[full_key] = _validate_programmatic_spec(
                spec, full_key
            )

        self._custom_specs: Dict[str, ResidueSpec] = dict(
            sorted(normalized.items())
        )
        self._custom_files: Tuple[str, ...] = ()
        self._custom_pdb_names: Dict[str, ResidueSpec] = {}
        for full_key, spec in self._custom_specs.items():
            pdb_name = spec.pdb_name
            if pdb_name in self._custom_pdb_names:
                raise ValueError(
                    "Custom residues {!r} and {!r} share pdb_name {!r}; "
                    "pdb_name collides".format(
                        self._custom_pdb_names[pdb_name].key,
                        full_key,
                        pdb_name,
                    )
                )
            self._custom_pdb_names[pdb_name] = spec
        self._ccd_provider = ccd_provider
        self._resolved_ccd_specs: Dict[str, ResidueSpec] = {}
        self._resolved_ccd_pdb_names: Dict[str, ResidueSpec] = {}

    @property
    def ccd_provider(self) -> Optional[CCDProvider]:
        """Return the configured CCD provider, or ``None``."""
        return self._ccd_provider

    @classmethod
    def default(cls) -> "ResidueCatalog":
        """Return the cached built-in-only catalog."""
        global _DEFAULT_CATALOG
        if _DEFAULT_CATALOG is None:
            _DEFAULT_CATALOG = cls()
        return _DEFAULT_CATALOG

    @classmethod
    def from_files(
        cls,
        paths: Sequence[Union[str, Path]],
        *,
        ccd_provider: Optional[CCDProvider] = None,
    ) -> "ResidueCatalog":
        """Load custom residue JSON files and return a built-in+custom catalog.

        Files are validated and merged in the order given. Identical files
        referenced more than once (for example different relative spellings
        or symlinks) are deduplicated by resolved file identity, keeping the
        first spelling for :meth:`catalog_info`. Missing files raise
        :class:`FileNotFoundError`; unreadable paths (directories, permission
        errors) and invalid JSON or schema content raise :class:`ValueError`
        with the file path and residue/atom context in the message. An empty
        path sequence returns :meth:`default`.

        ``ccd_provider`` is forwarded to the catalog constructor (see
        :meth:`__init__`). When an empty path sequence is given together with
        a non-None ``ccd_provider``, a new catalog configured with that
        provider is returned instead of the provider-less :meth:`default`.
        """
        if isinstance(paths, (str, Path)):
            given_paths = [paths]
        else:
            given_paths = list(paths)
        if not given_paths:
            if ccd_provider is None:
                return cls.default()
            return cls(ccd_provider=ccd_provider)

        deduped_paths: List[Union[str, Path]] = []
        seen_identities: Dict[object, str] = {}
        for raw_path in given_paths:
            identity = _file_identity(Path(raw_path))
            if identity in seen_identities:
                continue
            seen_identities[identity] = str(raw_path)
            deduped_paths.append(raw_path)

        custom_specs: Dict[str, ResidueSpec] = {}
        key_owners: Dict[str, str] = {}
        pdb_owners: Dict[str, Tuple[str, str]] = {}
        for raw_path in deduped_paths:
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
        catalog = cls(custom_specs=custom_specs, ccd_provider=ccd_provider)
        catalog._custom_files = tuple(str(path) for path in deduped_paths)
        return catalog

    # ------------------------------------------------------------------
    # CCD provider integration
    # ------------------------------------------------------------------
    def is_ccd_key(self, key: str) -> bool:
        """Return whether ``key`` is a syntactically valid ``ccd:<ID>`` key.

        Detection is namespace-based and does not require a configured
        provider or trigger resolution. Component IDs are normalized by
        stripping surrounding whitespace and uppercasing, so ``"ccd:sep"`` is
        recognized as the key for ``"ccd:SEP"``.
        """
        if not isinstance(key, str) or not key.startswith(_CCD_PREFIX):
            return False
        try:
            normalize_ccd_id(
                key[len(_CCD_PREFIX):], allow_key_prefix=False
            )
        except ValueError:
            return False
        return True

    def _check_ccd_pdb_name_collision(
        self, component_id: str, full_key: str
    ) -> None:
        if component_id in _RESERVED_PDB_NAMES:
            if component_id in _CAP_KEYS:
                detail = "the cap name {!r}".format(component_id)
            else:
                detail = "standard residue {} ({})".format(
                    _STANDARD_PDB_TO_LETTER[component_id], component_id
                )
            raise ValueError(
                "CCD residue key {!r} rejected: component ID {!r} collides "
                "with {}; CCD keys cannot override standard residues or "
                "ACE/NME caps".format(full_key, component_id, detail)
            )
        custom_spec = self._custom_pdb_names.get(component_id)
        if custom_spec is not None:
            raise ValueError(
                "CCD residue key {!r} rejected: component ID {!r} collides "
                "with custom residue {!r} pdb_name {!r}; use the custom key "
                "or a non-colliding component ID".format(
                    full_key,
                    component_id,
                    custom_spec.key,
                    component_id,
                )
            )
        try:
            builtin_spec = residue_library.spec_for_pdb_name(component_id)
        except (OSError, ValueError):
            builtin_spec = None
        if builtin_spec is not None:
            raise ValueError(
                "CCD residue key {!r} rejected: component ID {!r} collides "
                "with built-in library product {!r} (pdb_name {!r}); CCD "
                "keys cannot override built-in residues".format(
                    full_key,
                    component_id,
                    builtin_spec.key,
                    component_id,
                )
            )

    def _validate_ccd_provider_spec(
        self, spec: Any, full_key: str, component_id: str
    ) -> ResidueSpec:
        if not isinstance(spec, ResidueSpec):
            raise ValueError(
                "CCD provider returned {} for key {!r}; expected a "
                "ResidueSpec".format(type(spec).__name__, full_key)
            )
        if spec.key != full_key:
            raise ValueError(
                "CCD provider returned spec key {!r} for requested key "
                "{!r}".format(spec.key, full_key)
            )
        if spec.pdb_name != component_id:
            raise ValueError(
                "CCD provider returned pdb_name {!r} for component {!r}; "
                "CCD specs must use the component ID as pdb_name".format(
                    spec.pdb_name, component_id
                )
            )
        try:
            validated = _validate_programmatic_spec(spec, full_key)
        except ValueError as error:
            raise ValueError(
                "CCD residue key {!r}: CCD provider returned an invalid "
                "ResidueSpec: {}".format(full_key, error)
            ) from error
        if validated.method != "ccd":
            raise ValueError(
                "CCD residue key {!r}: CCD specs must use method 'ccd', got "
                "{!r}".format(full_key, validated.method)
            )
        expected_parent = "A" if validated.chirality == "L" else "a"
        if validated.parent != expected_parent:
            raise ValueError(
                "CCD residue key {!r}: CCD specs must use parent 'A' for "
                "chirality 'L' or parent 'a' for chirality 'D', got parent "
                "{!r} with chirality {!r}".format(
                    full_key, validated.parent, validated.chirality
                )
            )
        return validated

    def _resolve_ccd_key(self, key: str) -> ResidueSpec:
        full_key = _normalize_ccd_key(key)
        cached_spec = self._resolved_ccd_specs.get(full_key)
        if cached_spec is not None:
            return cached_spec
        provider = self._ccd_provider
        if provider is None:
            raise ValueError(
                "CCD residue key {!r} requires a configured CCD provider. "
                "Configure one with ResidueCatalog(ccd_provider=CCDProvider("
                "cache_dir=..., offline=...)) or ResidueCatalog.from_files("
                "paths, ccd_provider=...); the CLI forwards the CCD cache "
                "and offline options via --ccd-cache and --ccd-offline".format(
                    key
                )
            )
        component_id = full_key[len(_CCD_PREFIX):]
        self._check_ccd_pdb_name_collision(component_id, full_key)
        try:
            spec = provider.resolve_spec(component_id)
        except (FileNotFoundError, ValueError, OSError):
            raise
        except Exception as error:
            raise ValueError(
                "CCD provider failed to resolve component {!r} for key "
                "{!r}: {}".format(component_id, full_key, error)
            ) from error
        validated = self._validate_ccd_provider_spec(
            spec, full_key, component_id
        )
        self._resolved_ccd_specs[full_key] = validated
        self._resolved_ccd_pdb_names[component_id] = validated
        return validated

    @staticmethod
    def _provider_has_cached_or_resolved(provider, component_id: str) -> bool:
        resolved_ids = getattr(provider, "resolved_ids", None)
        if resolved_ids is not None:
            try:
                if component_id in resolved_ids:
                    return True
            except (TypeError, ValueError):
                pass
        is_cached = getattr(provider, "is_cached", None)
        if callable(is_cached):
            try:
                return bool(is_cached(component_id))
            except (TypeError, ValueError, OSError):
                pass
        cache_path_for = getattr(provider, "cache_path_for", None)
        if callable(cache_path_for):
            try:
                path = cache_path_for(component_id)
                return bool(Path(os.fspath(path)).is_file())
            except (TypeError, ValueError, OSError):
                pass
        raw_cache_dir = getattr(provider, "cache_dir", None)
        if raw_cache_dir is not None:
            try:
                return bool(
                    (
                        Path(os.fspath(raw_cache_dir))
                        / "{}.cif".format(component_id)
                    ).is_file()
                )
            except (TypeError, ValueError, OSError):
                pass
        return False

    def _resolve_cached_ccd_component(
        self, component_id: str
    ) -> Optional[ResidueSpec]:
        full_key = _CCD_PREFIX + component_id
        cached_spec = self._resolved_ccd_specs.get(full_key)
        if cached_spec is not None:
            return cached_spec
        provider = self._ccd_provider
        if provider is None or not self._provider_has_cached_or_resolved(
            provider, component_id
        ):
            return None
        self._check_ccd_pdb_name_collision(component_id, full_key)
        resolver = getattr(provider, "resolve_cached_spec", None)
        try:
            if callable(resolver):
                spec = resolver(component_id)
            else:
                spec = provider.resolve_spec(component_id)
        except FileNotFoundError:
            return None
        except ValueError as error:
            message = str(error)
            if component_id in message:
                raise
            cache_path_text = "<unknown>"
            cache_path_for = getattr(provider, "cache_path_for", None)
            if callable(cache_path_for):
                try:
                    cache_path_text = str(cache_path_for(component_id))
                except (TypeError, ValueError, OSError):
                    pass
            raise ValueError(
                "CCD cached component {!r} (cache path {}) could not be "
                "used: {}".format(
                    component_id, cache_path_text, message
                )
            ) from error
        except OSError:
            raise
        except Exception as error:
            raise ValueError(
                "CCD provider failed to resolve cached component {!r} for "
                "key {!r}: {}".format(
                    component_id, full_key, error
                )
            ) from error
        if spec is None:
            return None
        validated = self._validate_ccd_provider_spec(
            spec, full_key, component_id
        )
        self._resolved_ccd_specs[full_key] = validated
        self._resolved_ccd_pdb_names[component_id] = validated
        return validated

    def _ccd_cached_ids(self) -> List[str]:
        provider = self._ccd_provider
        if provider is None:
            return []
        method = getattr(provider, "list_cached_ids", None)
        raw_ids: List[Any] = []
        if callable(method):
            try:
                raw_ids = list(method())
            except (TypeError, ValueError, OSError):
                raw_ids = []
        else:
            raw_cache_dir = getattr(provider, "cache_dir", None)
            if raw_cache_dir is not None:
                try:
                    entries = list(Path(os.fspath(raw_cache_dir)).iterdir())
                except OSError:
                    entries = []
                for entry in entries:
                    name = entry.name
                    if not name.endswith(".cif"):
                        continue
                    stem = name[: -len(".cif")]
                    if not re.fullmatch(r"[A-Z0-9]{3}", stem):
                        continue
                    try:
                        if entry.is_file():
                            raw_ids.append(stem)
                    except OSError:
                        continue
        cached = set()
        for raw in raw_ids:
            try:
                cached.add(normalize_ccd_id(raw, allow_key_prefix=False))
            except ValueError:
                continue
        return sorted(cached)

    def _provider_resolved_ids(self) -> List[str]:
        provider = self._ccd_provider
        if provider is None:
            return []
        raw_ids = getattr(provider, "resolved_ids", None)
        if raw_ids is None:
            return []
        try:
            items = list(raw_ids)
        except TypeError:
            return []
        resolved = set()
        for raw in items:
            try:
                resolved.add(normalize_ccd_id(raw, allow_key_prefix=False))
            except ValueError:
                continue
        return sorted(resolved)

    def _ccd_all_ids(self) -> List[str]:
        ids = set(self._ccd_cached_ids())
        ids.update(
            key[len(_CCD_PREFIX):] for key in self._resolved_ccd_specs
        )
        ids.update(self._provider_resolved_ids())
        return sorted(ids)

    def _ccd_known_keys(self) -> List[str]:
        return [_CCD_PREFIX + component_id for component_id in self._ccd_all_ids()]

    def _ccd_cache_path_text(self, component_id: str) -> Optional[str]:
        provider = self._ccd_provider
        if provider is None:
            return None
        cache_path_for = getattr(provider, "cache_path_for", None)
        if callable(cache_path_for):
            try:
                return str(cache_path_for(component_id))
            except (TypeError, ValueError, OSError):
                pass
        raw_cache_dir = getattr(provider, "cache_dir", None)
        if raw_cache_dir is not None:
            try:
                return str(
                    Path(os.fspath(raw_cache_dir))
                    / "{}.cif".format(component_id)
                )
            except (TypeError, ValueError):
                pass
        return None

    def _ccd_entry_from_spec(self, spec: ResidueSpec) -> Dict[str, Any]:
        provenance = spec.provenance
        provenance_copy = (
            copy.deepcopy(provenance)
            if isinstance(provenance, dict)
            else provenance
        )
        chem_comp_metadata = (
            copy.deepcopy(provenance.get("chem_comp_metadata"))
            if isinstance(provenance, dict)
            else None
        )
        return {
            "key": spec.key,
            "pdb_name": spec.pdb_name,
            "parent": spec.parent,
            "chirality": spec.chirality,
            "method": spec.method,
            "site": spec.site,
            "equivalent_to": spec.equivalent_to,
            "source": "ccd",
            "supported": True,
            "provenance": provenance_copy,
            "component_name": (
                provenance.get("component_name", "")
                if isinstance(provenance, dict)
                else ""
            ),
            "formula": (
                provenance.get("formula", "")
                if isinstance(provenance, dict)
                else ""
            ),
            "component_type": (
                provenance.get("component_type", "")
                if isinstance(provenance, dict)
                else ""
            ),
            "atom_count": len(spec.atoms),
            "atom_names": [atom.name for atom in spec.atoms],
            "rotamer_count": len(spec.rotamer_dihedrals),
            "rotamer_dihedrals": [
                list(dihedral) for dihedral in spec.rotamer_dihedrals
            ],
            "cache_path": (
                provenance.get("cache_path")
                if isinstance(provenance, dict)
                else None
            ),
            "chem_comp_metadata": chem_comp_metadata,
        }

    def _ccd_error_entry(
        self, component_id: str, error: Exception
    ) -> Dict[str, Any]:
        return {
            "key": _CCD_PREFIX + component_id,
            "pdb_name": component_id,
            "parent": None,
            "chirality": None,
            "method": "ccd",
            "site": "",
            "equivalent_to": None,
            "source": "ccd",
            "supported": False,
            "error": str(error),
            "provenance": None,
            "component_name": "",
            "formula": "",
            "component_type": "",
            "atom_count": 0,
            "atom_names": [],
            "rotamer_count": 0,
            "rotamer_dihedrals": [],
            "cache_path": self._ccd_cache_path_text(component_id),
            "chem_comp_metadata": None,
        }

    def _ccd_catalog_info(self) -> Dict[str, Any]:
        provider = self._ccd_provider
        cache_dir: Optional[str] = None
        offline: Optional[bool] = None
        if provider is not None:
            raw_cache_dir = getattr(provider, "cache_dir", None)
            if raw_cache_dir is not None:
                cache_dir = str(raw_cache_dir)
            raw_offline = getattr(provider, "offline", None)
            if raw_offline is not None:
                offline = bool(raw_offline)
        resolved: Dict[str, Any] = {}
        for key in sorted(self._resolved_ccd_specs):
            spec = self._resolved_ccd_specs[key]
            provenance = spec.provenance
            chem_comp_metadata = (
                copy.deepcopy(provenance.get("chem_comp_metadata"))
                if isinstance(provenance, dict)
                else None
            )
            resolved[key] = {
                "key": spec.key,
                "pdb_name": spec.pdb_name,
                "parent": spec.parent,
                "chirality": spec.chirality,
                "method": spec.method,
                "site": spec.site,
                "source": "ccd",
                "atom_count": len(spec.atoms),
                "atom_names": [atom.name for atom in spec.atoms],
                "rotamer_count": len(spec.rotamer_dihedrals),
                "rotamer_dihedrals": [
                    list(dihedral) for dihedral in spec.rotamer_dihedrals
                ],
                "provenance": (
                    copy.deepcopy(provenance)
                    if isinstance(provenance, dict)
                    else provenance
                ),
                "chem_comp_metadata": chem_comp_metadata,
            }
        cached_ids = self._ccd_cached_ids()
        return {
            "enabled": provider is not None,
            "cache_dir": cache_dir,
            "offline": offline,
            "cached_count": len(cached_ids),
            "cached_ids": cached_ids,
            "resolved_count": len(resolved),
            "resolved_ids": [
                key[len(_CCD_PREFIX):]
                for key in sorted(self._resolved_ccd_specs)
            ],
            "resolved_keys": list(resolved.keys()),
            "resolved": resolved,
            "notes": (
                "CCD components are resolved on demand from explicit "
                "'ccd:<ID>' keys and lazily recognized by "
                "spec_for_pdb_name() when <ID>.cif already exists in the "
                "provider cache or is resolved in memory; "
                "spec_for_pdb_name() never triggers a network fetch for "
                "missing cache entries."
            ),
        }

    def _builtin_info(self) -> Dict[str, Any]:
        return _builtin_metadata()

    def _unknown_key_error(self, key: str) -> ValueError:
        suggestions = self.suggest_keys(key, limit=3)
        message = (
            "Unknown residue key {!r}: expected a standard one-letter amino "
            "acid code, ACE/NME, a built-in library product key such as "
            "'S:phosphorylation', or a custom residue key 'custom:<ID>' such "
            "as 'custom:MYRES', or a CCD component key 'ccd:<ID>' when a "
            "CCD provider is configured".format(key)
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
        """Return whether ``key`` is a built-in product, custom or CCD key.

        For ``"ccd:<ID>"`` keys this resolves the component through the
        configured provider (a cache hit or an on-demand fetch) and returns
        False when no provider is configured or resolution fails.
        """
        if not isinstance(key, str) or self.is_standard_key(key):
            return False
        if key in self._custom_specs:
            return True
        if key.startswith(_CCD_PREFIX):
            try:
                self._resolve_ccd_key(key)
            except (ValueError, OSError):
                return False
            return True
        _load_builtin_library_for_lookup()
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
        if key.startswith(_CCD_PREFIX):
            return False
        _load_builtin_library_for_lookup()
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
        if key.startswith(_CCD_PREFIX):
            return ("spec", self._resolve_ccd_key(key))
        _load_builtin_library_for_lookup()
        try:
            return residue_library.resolve_key(key)
        except ValueError as error:
            if residue_library.is_library_key(key):
                raise
            raise self._unknown_key_error(key) from error

    def geometry_for_key(self, key: str) -> Geo:
        """Return the geometry object for a standard, built-in, custom or CCD key."""
        kind, value = self.resolve_key(key)
        if kind == "standard":
            return geometry(value)
        spec: ResidueSpec = value
        return SpecGeo(spec, geometry(spec.parent))

    def get_residue_spec(self, key: str) -> ResidueSpec:
        """Return the :class:`ResidueSpec` of a novel built-in/custom/resolved CCD key."""
        if not isinstance(key, str):
            raise ValueError(
                "Residue key must be a string, got {}".format(
                    type(key).__name__
                )
            )
        custom_spec = self._custom_specs.get(key)
        if custom_spec is not None:
            return custom_spec
        if key.startswith(_CCD_PREFIX):
            return self._resolve_ccd_key(key)
        if residue_library.is_standard_key(key):
            raise ValueError(
                "{!r} is a standard amino acid or cap, not a library product "
                "key".format(key)
            )
        _load_builtin_library_for_lookup()
        try:
            return residue_library.get_residue_spec(key)
        except ValueError as error:
            if residue_library.is_library_key(key):
                raise
            raise self._unknown_key_error(key) from error

    def spec_for_pdb_name(self, pdb_name: str) -> Optional[ResidueSpec]:
        """Return the novel built-in, custom or cached/resolved CCD spec.

        The query is stripped of surrounding whitespace and normalized to
        uppercase, so ``"myr"``, ``"Myr"`` and ``" MYR "`` all match ``MYR``.
        Standard residue names, caps and aliases still return ``None``.

        Standard/cap names always return ``None`` (CCD resolution rejects
        those collisions). Custom specs take precedence over built-in and
        resolved CCD specs, and built-in specs take precedence over cached
        CCD files. Otherwise, when a CCD provider is configured and the
        component is already resolved in memory or ``<ID>.cif`` exists in the
        provider cache directory, the cached component is lazily parsed,
        verified and returned (and recorded as resolved by this catalog)
        without any network access, regardless of the provider's ``offline``
        flag. Missing cache files return ``None`` and never trigger a fetch.

        If a matching cached CIF exists but is malformed or unsupported for
        the peptide-like subset (for example an achiral glycine-like
        component), the provider's clear ``ValueError`` naming the component
        ID and cache path is propagated instead of silently skipping the
        residue, so validation/append cannot silently ignore a corrupt or
        unsupported cached CCD component.
        """
        if not isinstance(pdb_name, str):
            return None
        name = pdb_name.strip().upper()
        if not name:
            return None
        if name in _RESERVED_PDB_NAMES:
            return None
        custom_spec = self._custom_pdb_names.get(name)
        if custom_spec is not None:
            return custom_spec
        ccd_spec = self._resolved_ccd_pdb_names.get(name)
        if ccd_spec is not None:
            return ccd_spec
        _load_builtin_library_for_lookup()
        builtin_spec = residue_library.spec_for_pdb_name(name)
        if builtin_spec is not None:
            return builtin_spec
        try:
            component_id = normalize_ccd_id(name, allow_key_prefix=False)
        except ValueError:
            return None
        return self._resolve_cached_ccd_component(component_id)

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
        if key.startswith(_CCD_PREFIX):
            return self._resolve_ccd_key(key).pdb_name
        if residue_library.is_standard_key(key):
            return residue_library.pdb_name_for_key(key)
        _load_builtin_library_for_lookup()
        try:
            return residue_library.pdb_name_for_key(key)
        except ValueError as error:
            if residue_library.is_library_key(key):
                raise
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
        _load_builtin_library_for_lookup()
        return residue_library.parent_keys()

    def method_keys(self) -> Tuple[str, ...]:
        """Return the 20 built-in modification methods in library order."""
        _load_builtin_library_for_lookup()
        return residue_library.method_keys()

    def product_keys(self) -> Tuple[str, ...]:
        """Return built-in product keys followed by sorted custom keys."""
        _load_builtin_library_for_lookup()
        return tuple(residue_library.product_keys()) + tuple(
            self._custom_specs.keys()
        )

    def list_ccd_residues(
        self, include_unsupported: bool = False
    ) -> List[Dict[str, Any]]:
        """Return metadata entries for cached or resolved CCD components.

        Components are gathered from the provider cache directory (through
        ``provider.list_cached_ids()``), specs already resolved by this
        catalog and IDs resolved in provider memory; no network access is
        performed. Each convertible component is lazily parsed/verified and
        returned as a dictionary with ``key`` (``"ccd:<ID>"``), ``pdb_name``,
        ``parent``, ``chirality``, ``method``, ``site``, ``source``
        (``"ccd"``), ``supported`` (``True``), ``provenance``,
        ``component_name``, ``formula``, ``component_type``, ``atom_count``,
        ``atom_names``, ``rotamer_count``, ``rotamer_dihedrals``,
        ``cache_path`` and ``chem_comp_metadata`` (deep-copied JSON-safe
        parsed metadata summary). Entries are sorted by component ID.

        Cached components that cannot be converted (malformed/unsupported
        CIFs or component IDs colliding with standard/custom/built-in
        residues) are skipped when ``include_unsupported`` is False. When
        ``include_unsupported`` is True an error entry is included instead,
        with the same identifying fields, ``"supported": False`` and an
        ``"error"`` message (plus ``parent``/``chirality`` set to ``None``
        and empty metadata fields). With no configured CCD provider an empty
        list is returned.
        """
        if self._ccd_provider is None:
            return []
        entries: List[Dict[str, Any]] = []
        for component_id in self._ccd_all_ids():
            full_key = _CCD_PREFIX + component_id
            try:
                spec = self._resolved_ccd_specs.get(full_key)
                if spec is None:
                    spec = self._resolve_cached_ccd_component(component_id)
                if spec is None:
                    raise FileNotFoundError(
                        "cached CCD component {!r} is no longer available "
                        "at {}".format(
                            component_id,
                            self._ccd_cache_path_text(component_id),
                        )
                    )
                entries.append(self._ccd_entry_from_spec(spec))
            except (ValueError, OSError, FileNotFoundError) as error:
                if include_unsupported:
                    entries.append(
                        self._ccd_error_entry(component_id, error)
                    )
        return entries

    def list_modified_residues(
        self,
        include_ccd: bool = False,
        include_unsupported_ccd: bool = False,
    ) -> List[Dict[str, Any]]:
        """Return built-in metadata entries followed by custom entries.

        Built-in entries are exactly those of
        :func:`residue_library.list_modified_residues`. Custom entries carry
        the same fields plus ``"source": "custom"``. CCD components are not
        included by default (matching the historical built-in+custom-only
        behavior); pass ``include_ccd=True`` to append the entries returned
        by :meth:`list_ccd_residues` (and optionally
        ``include_unsupported_ccd=True`` to include error entries for
        unconvertible cached CCD components).
        """
        _load_builtin_library_for_lookup()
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
        if include_ccd:
            entries.extend(
                self.list_ccd_residues(
                    include_unsupported=include_unsupported_ccd
                )
            )
        return entries

    def list_library_products(
        self,
        include_ccd: bool = False,
        include_unsupported_ccd: bool = False,
    ) -> List[Dict[str, Any]]:
        """Alias of :meth:`list_modified_residues`."""
        return self.list_modified_residues(
            include_ccd=include_ccd,
            include_unsupported_ccd=include_unsupported_ccd,
        )

    # ------------------------------------------------------------------
    # Catalog-specific helpers
    # ------------------------------------------------------------------
    def catalog_info(self) -> Dict[str, Any]:
        """Return JSON-serializable catalog metadata for CLI/manifest use.

        The ``"ccd"`` entry reports provider configuration
        (``enabled``/``cache_dir``/``offline``) and metadata for every CCD
        spec resolved through this catalog, using only JSON-safe values.
        """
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
            "ccd": self._ccd_catalog_info(),
        }

    def suggest_keys(self, token: str, limit: int = 3) -> List[str]:
        """Return close residue-key matches for a mistyped token.

        Cached and resolved CCD keys are included as ``"ccd:<ID>"``
        candidates without parsing CIF files or triggering network fetches.
        """
        if not isinstance(token, str) or not token or limit <= 0:
            return []
        token_lower = token.lower()
        if token_lower.startswith(_CCD_PREFIX):
            scored = []
            for full_key in self._ccd_known_keys():
                identifier = full_key[len(_CCD_PREFIX):]
                case_sensitive = max(
                    difflib.SequenceMatcher(
                        None, token, full_key
                    ).ratio(),
                    difflib.SequenceMatcher(
                        None, token, _CCD_PREFIX + identifier.upper()
                    ).ratio(),
                )
                case_insensitive = difflib.SequenceMatcher(
                    None, token_lower, full_key.lower()
                ).ratio()
                if (
                    full_key == token
                    or max(case_sensitive, case_insensitive) < 0.6
                ):
                    continue
                scored.append(
                    (case_insensitive, case_sensitive, 0, full_key)
                )
            scored.sort(
                key=lambda item: (-item[0], -item[1], item[2], item[3])
            )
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
        try:
            builtin_keys = residue_library.product_keys()
        except (FileNotFoundError, OSError, ValueError):
            builtin_keys = ()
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
        for full_key in self._ccd_known_keys():
            identifier = full_key[len(_CCD_PREFIX):]
            case_sensitive = max(
                difflib.SequenceMatcher(None, token, full_key).ratio(),
                difflib.SequenceMatcher(None, token, identifier).ratio(),
            )
            case_insensitive = max(
                difflib.SequenceMatcher(
                    None, token_lower, full_key.lower()
                ).ratio(),
                difflib.SequenceMatcher(
                    None, token_lower, identifier.lower()
                ).ratio(),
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
