"""Runtime loader and lookup helpers for the modified-residue library.

The catalog lives in ``PeptideConstructor/data/residue_library.json`` and is
loaded lazily on first use, so importing this module (or the package) does
not require the data file to exist. Standard one-letter residues and the
``ACE``/``NME`` caps are resolved through :mod:`PeptideConstructor.Geometry`
without touching the catalog. Library keys are ``"<parent>:<method>"`` product
keys; the six standard-equivalent aliases resolve to their equivalent standard
residue, while novel products build through :class:`SpecGeo`.
"""

import copy
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from . import Geometry
from .constants import (
    BACKBONE_ATOM_NAMES,
    CAP_RESIDUES,
    ONE_TO_THREE,
    STANDARD_CODES,
    STANDARD_LETTERS,
    THREE_TO_ONE,
)
from .Geometry import Geo, geometry
from .residue_spec import (
    AtomSpec,
    ResidueSpec,
    SpecGeo,
    atom_spec_from_dict,
    residue_spec_from_dict,
)

DATA_PATH = (
    Path(__file__).resolve().parent / "data" / "residue_library.json"
)

__all__ = [
    "DATA_PATH",
    "METHOD_KEYS",
    "MODIFICATION_METHODS",
    "PARENT_KEYS",
    "PARENT_RESIDUES",
    "PRODUCT_KEYS",
    "chirality_for_key",
    "equivalent_standard_key",
    "expected_atom_names",
    "expected_sidechain_atom_names",
    "geometry_for_key",
    "get_parent_sidechain_atoms",
    "get_residue_spec",
    "is_alias_key",
    "is_library_key",
    "is_standard_key",
    "list_library_products",
    "list_modified_residues",
    "load_catalog",
    "method_keys",
    "parent_keys",
    "pdb_name_for_key",
    "product_keys",
    "resolve_key",
    "spec_for_pdb_name",
]

# Backward-compatible private aliases for the shared symbol tables in
# :mod:`PeptideConstructor.constants`. They are retained because existing
# callers and tests may import or inspect these names directly.
_PARENT_KEYS_STANDARD = STANDARD_CODES
_CAP_KEYS = CAP_RESIDUES
_STANDARD_LETTERS = STANDARD_LETTERS
_STANDARD_PDB_TO_LETTER = THREE_TO_ONE
_STANDARD_LETTER_TO_PDB = ONE_TO_THREE

_CATALOG: Optional[Dict[str, Any]] = None
_SPECS: Optional[Dict[str, ResidueSpec]] = None
_PDB_NAME_MAP: Optional[Dict[str, ResidueSpec]] = None
_LOADED_DATA_PATH_KEY: Optional[str] = None
_LOADED_DATA_PATH_TEXT: Optional[str] = None
_PARENT_ATOMS_CACHE: Dict[
    Tuple[int, str],
    Tuple[Dict[str, Any], Tuple[AtomSpec, ...]],
] = {}


def _path_text(path: Any) -> str:
    """Return a display string for a data path, even for malformed values."""
    try:
        return str(path)
    except Exception:
        return repr(path)


def _data_path_key(path: Any) -> str:
    """Return a stable cache key for the current resolved ``DATA_PATH``."""
    try:
        raw = os.fspath(path)
    except TypeError:
        return "repr:" + repr(path)
    if not isinstance(raw, str):
        return "repr:" + repr(path)
    try:
        return str(Path(raw).expanduser().resolve(strict=False))
    except (OSError, RuntimeError, ValueError):
        try:
            return os.path.abspath(raw)
        except (OSError, ValueError):
            return raw


def _catalog_snapshot() -> Tuple[str, Dict[str, Any]]:
    """Return the data path text and catalog object from one load state."""
    data = load_catalog()
    path_text = _LOADED_DATA_PATH_TEXT
    if path_text is None:
        path_text = _path_text(DATA_PATH)
    return path_text, data


def _load_catalog() -> Dict[str, Any]:
    """Internal lazy loader retained as the monkeypatch/backward-compat seam.

    Public callers should use :func:`load_catalog`, which delegates here.
    The cache is keyed by the resolved current :data:`DATA_PATH`: switching
    the path reloads the catalog (and clears the parent-atom cache), while
    repeated calls for the same path return the same catalog object. Failed
    loads are not cached and discard state from any previous path so callers
    cannot observe a mix of old metadata and a new path.
    """
    global _CATALOG, _SPECS, _PDB_NAME_MAP
    global _LOADED_DATA_PATH_KEY, _LOADED_DATA_PATH_TEXT
    raw_data_path = DATA_PATH
    path_key = _data_path_key(raw_data_path)
    if (
        _CATALOG is not None
        and _SPECS is not None
        and _PDB_NAME_MAP is not None
        and _LOADED_DATA_PATH_KEY == path_key
    ):
        _LOADED_DATA_PATH_TEXT = _path_text(raw_data_path)
        return _CATALOG
    _CATALOG = None
    _SPECS = None
    _PDB_NAME_MAP = None
    _LOADED_DATA_PATH_KEY = None
    _LOADED_DATA_PATH_TEXT = None
    _PARENT_ATOMS_CACHE.clear()
    path_text = _path_text(raw_data_path)
    try:
        data_path = Path(os.fspath(raw_data_path)).expanduser()
    except (TypeError, ValueError) as error:
        raise FileNotFoundError(
            "Residue library data file not found at {}. Generate the "
            "modified-residue catalog before using library residues.".format(
                path_text
            )
        ) from error
    try:
        is_file = data_path.is_file()
    except (AttributeError, OSError, TypeError, ValueError) as error:
        raise FileNotFoundError(
            "Residue library data file not found at {}. Generate the "
            "modified-residue catalog before using library residues.".format(
                path_text
            )
        ) from error
    if not is_file:
        raise FileNotFoundError(
            "Residue library data file not found at {}. Generate the "
            "modified-residue catalog before using library residues.".format(
                path_text
            )
        )
    try:
        with data_path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, ValueError) as error:
        raise ValueError(
            "Could not read residue library data from {}: {}".format(
                path_text, error
            )
        ) from error
    if not isinstance(data, dict):
        raise ValueError(
            "Residue library data at {} must be a JSON object".format(
                path_text
            )
        )
    schema_version = data.get("schema_version", 1)
    if schema_version != 1:
        raise ValueError(
            "Unsupported residue library schema_version {!r}; expected "
            "1".format(schema_version)
        )
    for section in ("parents", "methods", "products"):
        if not isinstance(data.get(section), dict):
            raise ValueError(
                "Residue library data is missing the {!r} mapping".format(
                    section
                )
            )
    specs: Dict[str, ResidueSpec] = {}
    for key, entry in data["products"].items():
        if not isinstance(key, str) or not isinstance(entry, dict):
            raise ValueError(
                "Residue library product entries must be mappings keyed by "
                "strings"
            )
        specs[key] = residue_spec_from_dict(entry, key=key)
    pdb_name_map: Dict[str, ResidueSpec] = {}
    for key, spec in specs.items():
        if spec.equivalent_to is not None:
            continue
        name = spec.pdb_name
        if name in _STANDARD_PDB_TO_LETTER or name in _CAP_KEYS:
            raise ValueError(
                "Library product {!r} uses standard PDB name {!r}".format(
                    key, name
                )
            )
        if name in pdb_name_map:
            raise ValueError(
                "Library products {!r} and {!r} share PDB name {!r}".format(
                    pdb_name_map[name].key, key, name
                )
            )
        pdb_name_map[name] = spec
    _CATALOG = data
    _SPECS = specs
    _PDB_NAME_MAP = pdb_name_map
    _LOADED_DATA_PATH_KEY = path_key
    _LOADED_DATA_PATH_TEXT = path_text
    return _CATALOG


def load_catalog() -> Dict[str, Any]:
    """Load and cache the built-in modified-residue catalog JSON object.

    The catalog is read lazily from :data:`DATA_PATH` and cached per resolved
    data path in the module state, so repeated calls for the same path return
    the same dictionary object without re-reading the file, while changing
    :data:`DATA_PATH` in-process reloads the new file (and clears cached
    parent side-chain atoms). Raises :class:`FileNotFoundError` when the data
    file is missing and :class:`ValueError` when the file cannot be parsed or
    does not match the expected catalog structure; failed loads are not
    cached and do not leave data from a previous path active.

    This public wrapper delegates to the historical private loader
    ``_load_catalog``; monkeypatching ``_load_catalog`` therefore keeps
    affecting callers of ``load_catalog`` (and all internal callers).
    """
    return _load_catalog()


def _product_specs() -> Dict[str, ResidueSpec]:
    load_catalog()
    assert _SPECS is not None
    return _SPECS


def _pdb_name_map() -> Dict[str, ResidueSpec]:
    load_catalog()
    assert _PDB_NAME_MAP is not None
    return _PDB_NAME_MAP


def is_standard_key(key: str) -> bool:
    """Return whether ``key`` is a standard residue key or cap.

    Standard one-letter codes include the 20 uppercase L codes, the 20
    lowercase D codes accepted by :func:`Geometry.geometry`, and the
    ``"ACE"``/``"NME"`` caps. No catalog lookup is needed.
    """
    return isinstance(key, str) and (
        key in _STANDARD_LETTERS or key in _CAP_KEYS
    )


def is_library_key(key: str) -> bool:
    """Return whether ``key`` is a product key in the library catalog."""
    if not isinstance(key, str) or is_standard_key(key):
        return False
    return key in _product_specs()


def is_alias_key(key: str) -> bool:
    """Return whether ``key`` is a standard-equivalent library alias."""
    if not isinstance(key, str) or is_standard_key(key):
        return False
    spec = _product_specs().get(key)
    return spec is not None and spec.equivalent_to is not None


def resolve_key(key: str) -> Tuple[str, Any]:
    """Resolve a sequence residue key into a standard key or a spec.

    Returns ``("standard", standard_key)`` for standard one-letter codes,
    ``ACE``/``NME`` and library aliases, or ``("spec", ResidueSpec)`` for
    novel library product keys. Raises ``ValueError`` for unknown keys.
    """
    if not isinstance(key, str):
        raise ValueError(
            "Residue key must be a string, got {}".format(
                type(key).__name__
            )
        )
    if is_standard_key(key):
        return ("standard", key)
    spec = _product_specs().get(key)
    if spec is None:
        raise ValueError(
            "Unknown residue key {!r}: expected a standard one-letter amino "
            "acid code, ACE/NME, or a library product key such as "
            "'S:phosphorylation'".format(key)
        )
    if spec.equivalent_to is not None:
        equivalent = spec.equivalent_to
        if not is_standard_key(equivalent) or equivalent in _CAP_KEYS:
            raise ValueError(
                "Library alias {!r} maps to invalid standard residue "
                "{!r}".format(key, equivalent)
            )
        return ("standard", equivalent)
    return ("spec", spec)


def geometry_for_key(key: str) -> Geo:
    """Return the geometry object for any standard or library residue key.

    Standard keys and aliases return the standard :class:`Geo` instance;
    novel library products return a :class:`SpecGeo` carrying the parent's
    backbone geometry and the product's side-chain atom specification.
    """
    kind, value = resolve_key(key)
    if kind == "standard":
        return geometry(value)
    spec: ResidueSpec = value
    return SpecGeo(spec, geometry(spec.parent))


def get_residue_spec(key: str) -> ResidueSpec:
    """Return the :class:`ResidueSpec` of a novel library product.

    Standard keys raise ``ValueError``. Alias keys also raise ``ValueError``
    with a hint to use :func:`resolve_key` or :func:`geometry_for_key`,
    because aliases are built as their equivalent standard residue.
    """
    if not isinstance(key, str):
        raise ValueError(
            "Residue key must be a string, got {}".format(
                type(key).__name__
            )
        )
    if is_standard_key(key):
        raise ValueError(
            "{!r} is a standard amino acid or cap, not a library product "
            "key".format(key)
        )
    spec = _product_specs().get(key)
    if spec is None:
        raise ValueError(
            "Unknown residue key {!r}: expected a library product key such "
            "as 'S:phosphorylation'".format(key)
        )
    if spec.equivalent_to is not None:
        raise ValueError(
            "{!r} is an alias for standard residue {!r}; use resolve_key() "
            "or geometry_for_key() to resolve aliases".format(
                key, spec.equivalent_to
            )
        )
    return spec


def spec_for_pdb_name(pdb_name: str) -> Optional[ResidueSpec]:
    """Return the novel library spec for a 3-letter PDB residue name.

    Only novel products are indexed; standard residues, caps and aliases use
    standard PDB names and return ``None``. Unknown names also return
    ``None``.
    """
    if not isinstance(pdb_name, str):
        return None
    name = pdb_name.strip()
    if not name:
        return None
    if name in _STANDARD_PDB_TO_LETTER or name in _CAP_KEYS:
        return None
    return _pdb_name_map().get(name)


def equivalent_standard_key(key: str) -> Optional[str]:
    """Return the standard key equivalent of a standard key or alias.

    Standard keys (and caps) return themselves, aliases return their
    equivalent standard key, and novel library products return ``None``.
    Raises ``ValueError`` for unknown keys.
    """
    kind, value = resolve_key(key)
    if kind == "standard":
        return value
    return None


def chirality_for_key(key: str) -> Optional[str]:
    """Return ``"L"`` or ``"D"`` for a residue key, or ``None`` for caps."""
    if not isinstance(key, str):
        raise ValueError(
            "Residue key must be a string, got {}".format(
                type(key).__name__
            )
        )
    if key in _CAP_KEYS:
        return None
    if is_standard_key(key):
        return "L" if key.isupper() else "D"
    kind, value = resolve_key(key)
    if kind == "standard":
        return "L" if value.isupper() else "D"
    return value.chirality


def pdb_name_for_key(key: str) -> str:
    """Return the expected 3-letter PDB residue name for a residue key."""
    if not isinstance(key, str):
        raise ValueError(
            "Residue key must be a string, got {}".format(
                type(key).__name__
            )
        )
    if key in _CAP_KEYS:
        return key
    kind, value = resolve_key(key)
    if kind == "spec":
        return value.pdb_name
    if value in _CAP_KEYS:
        return value
    return _STANDARD_LETTER_TO_PDB[value.upper()]


def expected_sidechain_atom_names(key: str) -> Tuple[str, ...]:
    """Return heavy side-chain atom names in build order.

    Novel library products return the spec's atom names. Standard residues
    and aliases return an empty tuple because their side chains are not
    described by the library catalog.
    """
    kind, value = resolve_key(key)
    if kind == "spec":
        return tuple(atom.name for atom in value.atoms)
    return ()


def get_parent_sidechain_atoms(parent_key: str) -> Tuple[AtomSpec, ...]:
    """Return the standard parent side-chain :class:`AtomSpec` tree.

    ``parent_key`` is one of the 20 standard one-letter L amino-acid codes
    or a lowercase D code. ``"G"`` and ``"g"`` return an empty tuple because
    glycine has no side-chain heavy atoms. The build trees come from the
    ``"parents"`` section of the built-in residue library data and are loaded
    lazily, so the data file is only read on first use. The returned tuple is
    immutable (its :class:`AtomSpec` entries are frozen dataclasses) and
    callers must not rely on modifying it.

    Raises
    ------
    ValueError
        If ``parent_key`` is not a standard single-letter amino-acid code,
        or if the built-in parent entry is missing or malformed.
    FileNotFoundError
        If the built-in residue library data file does not exist.
    """
    if not isinstance(parent_key, str):
        raise ValueError(
            "Parent residue key must be a string, got {}".format(
                type(parent_key).__name__
            )
        )
    if parent_key not in _STANDARD_LETTERS:
        raise ValueError(
            "Unknown standard parent key {!r}: expected one of the 20 "
            "standard one-letter amino-acid codes (uppercase L or "
            "lowercase D)".format(parent_key)
        )
    path_text, catalog = _catalog_snapshot()
    if parent_key == "g":
        return ()
    cache_key = (id(catalog), parent_key)
    cached = _PARENT_ATOMS_CACHE.get(cache_key)
    if cached is not None:
        return cached[1]
    parents = catalog.get("parents")
    if not isinstance(parents, dict):
        raise ValueError(
            "Residue library data at {} is missing the 'parents' "
            "mapping".format(path_text)
        )
    entry = parents.get(parent_key)
    if parent_key == "G" and entry is None:
        atoms: Tuple[AtomSpec, ...] = ()
    elif entry is None:
        raise ValueError(
            "Residue library data at {} is missing parent {!r}".format(
                path_text, parent_key
            )
        )
    else:
        if not isinstance(entry, dict):
            raise ValueError(
                "Built-in residue library parent {!r} entry at {} is "
                "invalid (expected an object)".format(
                    parent_key, path_text
                )
            )
        raw_atoms = entry.get("sidechain_atoms")
        if not isinstance(raw_atoms, (list, tuple)):
            raise ValueError(
                "Built-in residue library parent {!r} at {} is missing a "
                "valid 'sidechain_atoms' list".format(
                    parent_key, path_text
                )
            )
        try:
            atoms = tuple(
                atom_spec_from_dict(raw_atom) for raw_atom in raw_atoms
            )
        except (TypeError, ValueError) as error:
            raise ValueError(
                "Built-in residue library parent {!r} side-chain atoms "
                "at {} are invalid: {}".format(
                    parent_key, path_text, error
                )
            ) from error
    # Keep a reference to the catalog object in the cache entry so its id
    # cannot be recycled for a different catalog while the entry exists.
    _PARENT_ATOMS_CACHE[cache_key] = (catalog, atoms)
    return atoms


def expected_atom_names(key: str) -> Tuple[str, ...]:
    """Return the backbone plus library side-chain atom names for a key.

    For novel products this is ``("N", "CA", "C", "O")`` followed by the
    spec atom names. Standard keys and aliases return only the backbone atom
    names, matching standard residue validation.
    """
    backbone = BACKBONE_ATOM_NAMES
    kind, value = resolve_key(key)
    if kind == "spec":
        return backbone + tuple(atom.name for atom in value.atoms)
    return backbone


def parent_keys() -> Tuple[str, ...]:
    """Return the parent residue keys in catalog order."""
    return tuple(load_catalog()["parents"].keys())


def method_keys() -> Tuple[str, ...]:
    """Return the modification method keys in catalog order."""
    return tuple(load_catalog()["methods"].keys())


def product_keys() -> Tuple[str, ...]:
    """Return all product keys (novel products and aliases) in catalog order."""
    return tuple(load_catalog()["products"].keys())


def list_modified_residues() -> List[Dict[str, Any]]:
    """Return metadata dictionaries for every catalog product (390 entries)."""
    result = []
    for spec in _product_specs().values():
        provenance = spec.provenance
        result.append(
            {
                "key": spec.key,
                "parent": spec.parent,
                "method": spec.method,
                "chirality": spec.chirality,
                "site": spec.site,
                "pdb_name": spec.pdb_name,
                "equivalent_to": spec.equivalent_to,
                "provenance": (
                    dict(provenance)
                    if isinstance(provenance, dict)
                    else provenance
                ),
            }
        )
    return result


def list_library_products() -> List[Dict[str, Any]]:
    """Alias of :func:`list_modified_residues`."""
    return list_modified_residues()


_LAZY_NAMES = (
    "PARENT_KEYS",
    "METHOD_KEYS",
    "PRODUCT_KEYS",
    "PARENT_RESIDUES",
    "MODIFICATION_METHODS",
)


def __getattr__(name: str) -> Any:
    if name == "PARENT_KEYS":
        return parent_keys()
    if name == "METHOD_KEYS":
        return method_keys()
    if name == "PRODUCT_KEYS":
        return product_keys()
    if name == "PARENT_RESIDUES":
        return copy.deepcopy(load_catalog()["parents"])
    if name == "MODIFICATION_METHODS":
        return copy.deepcopy(load_catalog()["methods"])
    raise AttributeError(
        "module {!r} has no attribute {!r}".format(__name__, name)
    )


def __dir__() -> List[str]:
    return sorted(set(globals()) | set(_LAZY_NAMES))
