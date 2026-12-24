"""Catalog loading, residue metadata index, and token resolution.

The CLI works against a :class:`~PeptideConstructor.residue_catalog.ResidueCatalog`
which combines the built-in modified-residue library, user-supplied custom
residue files, and an optional CCD provider.  This module owns everything
related to opening that catalog and resolving user residue tokens into
:class:`ResidueInfo` metadata; parsing code never needs to know catalog details.
"""

from __future__ import annotations

import argparse
import os
import re
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence

# Canonical fallback targets for the CCD/catalog compatibility seams.
from ..ccd_provider import CCDProvider
from ..residue_catalog import ResidueCatalog
from . import compat
from .common import (
    CCD_PREFIX,
    CLIError,
    CUSTOM_PREFIX,
    call_or_none,
    dedupe_residue_paths,
    format_suggestions,
    provenance_to_dict,
    strip_embedded_suggestions,
)


@dataclass
class ResidueInfo:
    """Resolved metadata for one input residue token (or legacy character)."""

    position: int
    input_key: str
    kind: str
    resolved_key: str
    pdb_name: str
    chirality: Optional[str]
    parent: Optional[str]
    method: Optional[str]
    site: Optional[str]
    equivalent_to: Optional[str]
    provenance: Optional[Any]


def safe_suggestions(catalog: Any, token: str, limit: int = 3) -> List[str]:
    """Return catalog suggestions for ``token`` without leaking lookup errors."""
    try:
        suggestions = list(catalog.suggest_keys(token, limit=limit))
    except Exception:
        return []
    return [item for item in suggestions if isinstance(item, str) and item != token]


def metadata_index(catalog: Any) -> Dict[str, Dict[str, Any]]:
    """Build a key -> metadata entry mapping from a catalog."""
    try:
        entries = catalog.list_modified_residues()
    except Exception:
        return {}
    index = {}
    for entry in entries:
        if isinstance(entry, dict) and isinstance(entry.get("key"), str):
            index[entry["key"]] = entry
    return index


def is_custom_key(catalog: Any, key: str) -> bool:
    """Return True when ``key`` denotes a user-defined custom residue."""
    try:
        if catalog.is_custom_key(key):
            return True
    except (AttributeError, KeyError, TypeError, ValueError):
        pass
    return key.startswith(CUSTOM_PREFIX)


def is_alias_key(catalog: Any, key: str) -> bool:
    """Return True when the catalog reports ``key`` as an alias."""
    try:
        return bool(catalog.is_alias_key(key))
    except (AttributeError, KeyError, TypeError, ValueError):
        return False


def is_library_key(catalog: Any, key: str) -> bool:
    """Return True when the catalog reports ``key`` as a library product."""
    try:
        return bool(catalog.is_library_key(key))
    except (AttributeError, KeyError, TypeError, ValueError):
        return False


def is_valid_ccd_key(catalog: Any, key: str) -> bool:
    """Return True when ``key`` is a syntactically valid ``ccd:<ID>`` key.

    The catalog's :meth:`is_ccd_key` is used when available; the fallback
    mirrors the CCD component-ID syntax (exactly three ASCII alphanumeric
    characters after the ``ccd:`` prefix, surrounding whitespace stripped).
    """
    if not isinstance(key, str) or not key.startswith(CCD_PREFIX):
        return False
    checker = getattr(catalog, "is_ccd_key", None)
    if callable(checker):
        try:
            return bool(checker(key))
        except (AttributeError, KeyError, TypeError, ValueError):
            pass
    suffix = key[len(CCD_PREFIX):].strip()
    return re.fullmatch(r"[A-Za-z0-9]{3}", suffix) is not None


def catalog_error_detail(error: Exception) -> str:
    """Extract the explanatory part of a catalog ``resolve_key`` error."""
    text = strip_embedded_suggestions(str(error)).strip()
    match = re.match(r"^\s*Unknown residue key '[^']*':\s*(.+)$", text)
    if match:
        return match.group(1).strip()
    if text.lower().startswith("unknown residue key"):
        index = text.find(":")
        return text[index + 1:].strip() if index != -1 else ""
    return text


def load_catalog(
    residue_files: Optional[Sequence[str]],
    ccd_cache: Optional[str] = None,
    ccd_offline: bool = False,
) -> ResidueCatalog:
    """Build a residue catalog from optional custom files and CCD options."""
    paths = dedupe_residue_paths(list(residue_files or []))
    if ccd_cache is not None and (
        not isinstance(ccd_cache, str) or not ccd_cache.strip()
    ):
        raise CLIError("CCD cache path must not be empty")
    provider_cls = compat.resolve_legacy(
        "CCDProvider", globals(), "CCDProvider"
    )
    catalog_cls = compat.resolve_legacy(
        "ResidueCatalog", globals(), "ResidueCatalog"
    )
    try:
        provider = provider_cls(
            cache_dir=ccd_cache, offline=bool(ccd_offline)
        )
    except (OSError, TypeError, ValueError) as exc:
        raise CLIError("invalid CCD options: {}".format(exc)) from exc
    if not paths:
        return catalog_cls(ccd_provider=provider)
    for path in paths:
        if not isinstance(path, str) or not path.strip():
            raise CLIError("residue file path must not be empty")
        if not os.path.exists(path):
            raise CLIError("residue file not found: '{}'".format(path))
        if not os.path.isfile(path):
            raise CLIError("residue file is not a regular file: '{}'".format(path))
    try:
        return catalog_cls.from_files(paths, ccd_provider=provider)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise CLIError(
            "failed to load residue file(s) {}: {}".format(
                ", ".join("'{}'".format(path) for path in paths), exc
            )
        ) from exc


def catalog_for_command(
    args: argparse.Namespace,
    residue_files: Optional[Sequence[str]],
    *,
    force_ccd: bool = False,
) -> ResidueCatalog:
    """Load the catalog for a discovery command using its CCD flags.

    ``force_ccd`` is kept as a keyword parameter for compatibility with the
    historical helper signature and the ``PCcli._catalog_for_command`` shim,
    but it is a deprecated no-op: :func:`load_catalog` always constructs the
    configured CCD provider and honours ``ccd_cache``/``ccd_offline`` (which
    default to ``None``/``False``), so forcing a separate CCD branch never
    changed catalog construction.
    """
    ccd_cache = getattr(args, "ccd_cache", None)
    ccd_offline = bool(getattr(args, "ccd_offline", False))
    if ccd_cache is not None or ccd_offline:
        return compat.call_legacy(
            "_load_catalog",
            globals(),
            "load_catalog",
            residue_files,
            ccd_cache=ccd_cache,
            ccd_offline=ccd_offline,
        )
    return compat.call_legacy(
        "_load_catalog", globals(), "load_catalog", residue_files
    )


def resolve_known_token(
    token: str,
    position: int,
    catalog: Any,
    meta_index: Dict[str, Dict[str, Any]],
    prefix: str,
) -> ResidueInfo:
    """Resolve one residue token through the catalog into metadata."""
    try:
        resolved_kind, value = catalog.resolve_key(token)
    except ValueError as exc:
        is_ccd_token = token.startswith(CCD_PREFIX)
        valid_ccd = (
            True
            if not is_ccd_token
            else is_valid_ccd_key(catalog, token)
        )
        if is_ccd_token and not valid_ccd:
            # Syntactically invalid CCD keys report their syntax detail only;
            # suggesting cached CCD components here would be misleading.
            suggestions = []
        else:
            suggestions = compat.call_legacy(
                "_safe_suggestions",
                globals(),
                "safe_suggestions",
                catalog,
                token,
            )
            if is_ccd_token and suggestions:
                lowered = str(exc).lower()
                if "rejected" in lowered or "collides" in lowered:
                    suggestions = []
        error_text = str(exc)
        if suggestions:
            error_text = strip_embedded_suggestions(error_text)
        message = "{}invalid residue token {!r} at position {}: {}".format(
            prefix, token, position + 1, error_text
        )
        message += format_suggestions(suggestions)
        if token.startswith(CUSTOM_PREFIX):
            message += (
                " (custom residues must be defined in a file passed with "
                "--residue-file)"
            )
        if token.startswith(CCD_PREFIX):
            message += (
                " (CCD keys use 'ccd:<ID>' with a 3-character component ID; "
                "use --ccd-cache/--ccd-offline for cached or offline access)"
            )
        raise CLIError(message) from exc
    except OSError as exc:
        message = "{}invalid residue token {!r} at position {}: {}".format(
            prefix, token, position + 1, exc
        )
        if token.startswith(CCD_PREFIX) and is_valid_ccd_key(
            catalog, token
        ):
            suggestions = compat.call_legacy(
                "_safe_suggestions",
                globals(),
                "safe_suggestions",
                catalog,
                token,
            )
            message += format_suggestions(suggestions)
        raise CLIError(message) from exc

    if is_custom_key(catalog, token):
        kind_label = "custom"
    elif token.startswith(CCD_PREFIX):
        kind_label = "ccd"
    elif is_alias_key(catalog, token):
        kind_label = "alias"
    elif is_library_key(catalog, token):
        kind_label = "library"
    elif resolved_kind == "spec":
        kind_label = "library"
    else:
        kind_label = "standard"

    if kind_label == "standard":
        return ResidueInfo(
            position=position,
            input_key=token,
            kind="standard",
            resolved_key=value if isinstance(value, str) else token,
            pdb_name=catalog.pdb_name_for_key(token),
            chirality=call_or_none(catalog.chirality_for_key, token),
            parent=None,
            method=None,
            site=None,
            equivalent_to=None,
            provenance=None,
        )

    if kind_label == "alias":
        entry = meta_index.get(token, {})
        equivalent = call_or_none(catalog.equivalent_standard_key, token)
        if equivalent is None:
            equivalent = entry.get("equivalent_to")
        if equivalent is None and resolved_kind == "standard" and isinstance(value, str):
            equivalent = value
        pdb_name = call_or_none(catalog.pdb_name_for_key, token) or entry.get("pdb_name")
        chirality = call_or_none(catalog.chirality_for_key, token)
        if chirality is None:
            chirality = entry.get("chirality")
        return ResidueInfo(
            position=position,
            input_key=token,
            kind="alias",
            resolved_key=equivalent if equivalent is not None else "",
            pdb_name=pdb_name or "",
            chirality=chirality,
            parent=entry.get("parent"),
            method=entry.get("method"),
            site=entry.get("site"),
            equivalent_to=equivalent,
            provenance=provenance_to_dict(entry.get("provenance")),
        )

    # Novel built-in product or custom residue.
    spec = value if resolved_kind == "spec" else None
    if spec is None:
        spec = call_or_none(catalog.get_residue_spec, token)
    if spec is not None:
        method = spec.method
        if method is None and kind_label == "custom":
            method = "custom"
        resolved_key = token
        if kind_label == "ccd":
            resolved_key = getattr(spec, "key", None) or token
        return ResidueInfo(
            position=position,
            input_key=token,
            kind=kind_label,
            resolved_key=resolved_key,
            pdb_name=spec.pdb_name,
            chirality=spec.chirality,
            parent=spec.parent,
            method=method,
            site=spec.site,
            equivalent_to=spec.equivalent_to,
            provenance=provenance_to_dict(spec.provenance),
        )

    entry = meta_index.get(token, {})
    method = entry.get("method")
    if method is None and kind_label == "custom":
        method = "custom"
    return ResidueInfo(
        position=position,
        input_key=token,
        kind=kind_label,
        resolved_key=token,
        pdb_name=entry.get("pdb_name", ""),
        chirality=entry.get("chirality"),
        parent=entry.get("parent"),
        method=method,
        site=entry.get("site"),
        equivalent_to=entry.get("equivalent_to"),
        provenance=provenance_to_dict(entry.get("provenance")),
    )
