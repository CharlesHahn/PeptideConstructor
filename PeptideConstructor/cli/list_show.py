"""List and show commands for inspecting modified-residue library entries."""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from typing import Any, Dict, List, Optional, Sequence

from .. import rotamers as rotamers_module
from ..constants import THREE_TO_ONE
from . import catalog as catalog_module
from . import common as common_module
from . import compat
from .common import (
    CAPS,
    CCD_PREFIX,
    CLIError,
    CUSTOM_PREFIX,
    ONE_LETTER_RE,
    format_suggestions,
    sanitize_display,
)

_LIBRARY_DATA_ERROR_PREFIXES = (
    "Could not read residue library data from ",
    "Residue library data file not found at ",
    "Residue library data at ",
    "Unsupported residue library schema_version ",
    "Residue library data is missing the ",
    "Residue library product entries must be mappings ",
    "Library product ",
    "Library products ",
)


def _call_catalog_for_command(
    args: argparse.Namespace, *, force_ccd: bool
) -> Any:
    return compat.call_legacy(
        "_catalog_for_command",
        vars(catalog_module),
        "catalog_for_command",
        args,
        args.residue_file,
        force_ccd=force_ccd,
    )


def _call_safe_suggestions(catalog: Any, key: str) -> List[str]:
    return compat.call_legacy(
        "_safe_suggestions",
        vars(catalog_module),
        "safe_suggestions",
        catalog,
        key,
    )


def _call_metadata_index(catalog: Any) -> Dict[str, Dict[str, Any]]:
    return compat.call_legacy(
        "_metadata_index",
        vars(catalog_module),
        "metadata_index",
        catalog,
    )


def _call_is_custom_key(catalog: Any, key: str) -> bool:
    return compat.call_legacy(
        "_is_custom_key",
        vars(catalog_module),
        "is_custom_key",
        catalog,
        key,
    )


def _call_is_alias_key(catalog: Any, key: str) -> bool:
    return compat.call_legacy(
        "_is_alias_key",
        vars(catalog_module),
        "is_alias_key",
        catalog,
        key,
    )


def _call_is_valid_ccd_key(catalog: Any, key: str) -> bool:
    return compat.call_legacy(
        "_is_valid_ccd_key",
        vars(catalog_module),
        "is_valid_ccd_key",
        catalog,
        key,
    )


def _call_catalog_error_detail(error: Exception) -> str:
    return compat.call_legacy(
        "_catalog_error_detail",
        vars(catalog_module),
        "catalog_error_detail",
        error,
    )


def _call_format_provenance(provenance: Any) -> str:
    return compat.call_legacy(
        "_format_provenance",
        vars(common_module),
        "format_provenance",
        provenance,
    )


def _call_json_safe(value: Any) -> Any:
    return compat.call_legacy(
        "_json_safe", vars(common_module), "json_safe", value
    )


def _is_library_data_error(error: BaseException) -> bool:
    """Return True when ``error`` originated from loading library data."""
    seen = set()
    current = error
    while current is not None and id(current) not in seen:
        seen.add(id(current))
        text = str(current)
        if any(
            text.startswith(prefix)
            for prefix in _LIBRARY_DATA_ERROR_PREFIXES
        ):
            return True
        traceback = getattr(current, "__traceback__", None)
        while traceback is not None:
            frame = traceback.tb_frame
            if (
                frame.f_globals.get("__name__")
                == "PeptideConstructor.residue_library"
                and frame.f_code.co_name
                in ("_load_catalog", "load_catalog")
            ):
                return True
            traceback = traceback.tb_next
        current = current.__cause__ or current.__context__
    return False


def entry_is_custom(entry: Dict[str, Any]) -> bool:
    """Return True when a library listing entry is a custom residue."""
    if entry.get("source") == "custom":
        return True
    key = entry.get("key")
    return isinstance(key, str) and key.startswith(CUSTOM_PREFIX)


def entry_is_ccd(entry: Dict[str, Any]) -> bool:
    """Return True when a library listing entry is a CCD component."""
    if entry.get("source") == "ccd":
        return True
    key = entry.get("key")
    return isinstance(key, str) and key.startswith(CCD_PREFIX)


def entry_source(entry: Dict[str, Any]) -> str:
    """Return the canonical listing source: builtin, custom or ccd."""
    source = entry.get("source")
    if source in ("builtin", "custom", "ccd"):
        return str(source)
    key = entry.get("key")
    if isinstance(key, str) and key.startswith(CUSTOM_PREFIX):
        return "custom"
    if isinstance(key, str) and key.startswith(CCD_PREFIX):
        return "ccd"
    return "builtin"


def entry_search_text(entry: Dict[str, Any]) -> str:
    """Build the lower-cased searchable text for a library entry."""
    parts = []
    for field in (
        "key",
        "pdb_name",
        "parent",
        "method",
        "site",
        "component_name",
        "formula",
        "component_type",
    ):
        value = entry.get(field)
        if value is not None:
            parts.append(str(value))
    provenance = entry.get("provenance")
    if isinstance(provenance, dict):
        for value in provenance.values():
            if isinstance(value, str):
                parts.append(value)
    elif isinstance(provenance, str):
        parts.append(provenance)
    return " ".join(parts).lower()


def cell(value: Any) -> str:
    """Sanitize one table/CSV cell for single-line display."""
    return sanitize_display(value)


def entry_mode_eq(entry: Dict[str, Any]) -> str:
    """Format the mode/equivalent column for a library table row."""
    equivalent = entry.get("equivalent_to")
    if equivalent:
        return "alias->{}".format(equivalent)
    provenance = entry.get("provenance")
    mode = ""
    if isinstance(provenance, dict):
        mode = provenance.get("mode") or ""
    if entry_is_custom(entry):
        if mode and mode not in ("user", "custom"):
            return str(mode)
        return "custom"
    return str(mode)


def _rotamer_metadata(
    key: str,
    *,
    spec: Any,
    resolved_kind: str,
    is_alias: bool,
    catalog: Any,
) -> Dict[str, Any]:
    """Return consistent rotamer count/source/explicit-dihedral metadata.

    ``rotamer_count`` follows :func:`rotamers.expected_rotamer_count` for
    every residue kind: standard geometry (including aliases resolving to a
    standard key), explicit spec dihedrals and parent-mapped library/custom/
    CCD specifications. ``rotamer_source`` is ``"standard"``, ``"explicit"``,
    ``"parent"`` or ``"none"``; ``rotamer_dihedrals`` lists only explicit
    spec dihedrals and is always a list (empty for standard/alias/parent/
    no-rotamer residues).
    """
    explicit: List[List[str]] = []
    if spec is not None:
        raw_dihedrals = getattr(spec, "rotamer_dihedrals", ()) or ()
        if not isinstance(raw_dihedrals, (list, tuple)):
            raise CLIError(
                "could not determine rotamer metadata for residue key {!r}: "
                "invalid rotamer_dihedrals type {}".format(
                    key, type(raw_dihedrals).__name__
                )
            )
        try:
            explicit = [list(dihedral) for dihedral in raw_dihedrals]
        except TypeError as error:
            raise CLIError(
                "could not determine rotamer metadata for residue key {!r}: "
                "{}".format(key, error)
            ) from error
    try:
        count = rotamers_module.expected_rotamer_count(key, catalog)
    except (KeyError, OSError, TypeError, ValueError) as error:
        if spec is not None and explicit:
            # Explicit dihedral lists determine their own count even if the
            # parent geometry metadata is incomplete.
            count = len(explicit)
        elif spec is not None:
            parent = getattr(spec, "parent", None)
            try:
                rotamers_module.geometry(parent)
            except (KeyError, TypeError, ValueError):
                # Synthetic/malformed spec metadata with an unsupported
                # parent has no derivable parent rotamer count.
                count = 0
            else:
                raise CLIError(
                    "could not determine rotamer metadata for residue key "
                    "{!r}: {}".format(key, error)
                ) from error
        else:
            raise CLIError(
                "could not determine rotamer metadata for residue key "
                "{!r}: {}".format(key, error)
            ) from error
    if resolved_kind == "standard" or is_alias:
        source = "standard" if count > 0 else "none"
        explicit = []
    elif explicit:
        source = "explicit"
    elif count > 0:
        source = "parent"
    else:
        source = "none"
    return {
        "rotamer_count": int(count),
        "rotamer_source": source,
        "rotamer_dihedrals": explicit,
    }


def _standard_show_payload(
    key: str, catalog: Any, *, is_alias: bool = False
) -> Dict[str, Any]:
    pdb_name = catalog.pdb_name_for_key(key)
    chirality = common_module.call_or_none(catalog.chirality_for_key, key)
    payload = {
        "key": key,
        "kind": "standard",
        "pdb_name": pdb_name,
        "chirality": chirality,
    }
    payload.update(
        _rotamer_metadata(
            key,
            spec=None,
            resolved_kind="standard",
            is_alias=is_alias,
            catalog=catalog,
        )
    )
    return payload


def _standard_show_lines(payload: Dict[str, Any], disp: Any) -> List[str]:
    return [
        "Key        : {}".format(disp(payload["key"])),
        "Type       : standard",
        "PDB name   : {}".format(disp(payload["pdb_name"])),
        "Chirality  : {}".format(
            disp(payload["chirality"])
            if payload["chirality"] is not None
            else "none"
        ),
        "Rotamers   : {} ({})".format(
            payload["rotamer_count"], payload["rotamer_source"]
        ),
    ]


def list_overview(catalog: Any, entries: Sequence[Dict[str, Any]]) -> str:
    """Render the compact unfiltered ``list`` overview."""
    info: Dict[str, Any] = {}
    try:
        info = catalog.catalog_info()
    except Exception:
        info = {}
    counts = info.get("builtin_counts") or {}
    builtin_entries = [
        entry
        for entry in entries
        if not entry_is_custom(entry) and not entry_is_ccd(entry)
    ]
    custom_entries = [entry for entry in entries if entry_is_custom(entry)]
    ccd_entries = [entry for entry in entries if entry_is_ccd(entry)]

    total_products = counts.get(
        "products", len(builtin_entries)
    )
    novel_count = counts.get(
        "novel",
        sum(1 for entry in builtin_entries if entry.get("equivalent_to") is None),
    )
    alias_count = counts.get(
        "aliases",
        sum(1 for entry in builtin_entries if entry.get("equivalent_to") is not None),
    )
    lines = [
        "Modified residue library: {} built-in products ({} novel, {} aliases)".format(
            total_products, novel_count, alias_count
        )
    ]

    try:
        parents = list(catalog.parent_keys())
    except Exception:
        parents = []
    if not parents:
        seen = set()
        for entry in builtin_entries:
            parent = entry.get("parent")
            if parent is not None and parent not in seen:
                seen.add(parent)
                parents.append(parent)
    l_parents = [
        sanitize_display(parent) for parent in parents if str(parent).isupper()
    ]
    d_parents = [
        sanitize_display(parent) for parent in parents if str(parent).islower()
    ]
    parent_prefix = "Parents ({}): ".format(len(parents))
    lines.append(parent_prefix + "L: " + " ".join(l_parents))
    lines.append(" " * len(parent_prefix) + "D: " + " ".join(d_parents))

    try:
        methods = list(catalog.method_keys())
    except Exception:
        methods = []
    if not methods:
        seen_methods = set()
        for entry in builtin_entries:
            method = entry.get("method")
            if method is not None and method not in seen_methods:
                seen_methods.add(method)
                methods.append(method)
    method_labels = [sanitize_display(item) for item in methods]
    lines.append(
        "Methods ({}): {}".format(len(methods), ", ".join(method_labels))
    )

    alias_entries = [
        entry for entry in builtin_entries if entry.get("equivalent_to") is not None
    ]
    alias_text = "; ".join(
        "{} -> {}".format(
            sanitize_display(entry.get("key")),
            sanitize_display(entry.get("equivalent_to")),
        )
        for entry in alias_entries
    )
    lines.append("Aliases ({}): {}".format(len(alias_entries), alias_text))

    if custom_entries:
        custom_keys = [
            sanitize_display(entry.get("key")) for entry in custom_entries
        ]
        lines.append(
            "Custom ({}): {}".format(len(custom_keys), ", ".join(custom_keys))
        )

    if ccd_entries:
        ccd_keys = [
            sanitize_display(entry.get("key")) for entry in ccd_entries
        ]
        unsupported = sum(
            1 for entry in ccd_entries if not entry.get("supported", True)
        )
        label = "CCD ({} cached".format(len(ccd_keys))
        if unsupported:
            label += ", {} unsupported".format(unsupported)
        label += ")"
        lines.append("{}: {}".format(label, ", ".join(ccd_keys)))

    lines.append(
        "Hints: PCcli list --parent S | PCcli list --method phosphorylation | "
        "PCcli list --search acetylation | PCcli list --format json"
    )
    return "\n".join(lines)


def list_table(matched: Sequence[Dict[str, Any]]) -> str:
    """Render filtered ``list`` matches as a fixed-width table."""
    header = ["KEY", "PDB", "PARENT", "CHIRALITY", "METHOD", "SITE", "MODE/EQ"]
    rows = []
    for entry in matched:
        rows.append(
            [
                cell(entry.get("key")),
                cell(entry.get("pdb_name")),
                cell(entry.get("parent")),
                cell(entry.get("chirality")),
                cell(entry.get("method")),
                cell(entry.get("site")),
                cell(entry_mode_eq(entry)),
            ]
        )
    widths = [
        max([len(header[column])] + [len(row[column]) for row in rows])
        for column in range(len(header))
    ]
    lines = [
        "  ".join(
            header[column].ljust(widths[column]) for column in range(len(header))
        ).rstrip(),
        "  ".join("-" * widths[column] for column in range(len(header))),
    ]
    for row in rows:
        lines.append(
            "  ".join(
                row[column].ljust(widths[column]) for column in range(len(header))
            ).rstrip()
        )
    lines.append("")
    lines.append("{} matching residue(s).".format(len(rows)))
    return "\n".join(lines)


def _resolve_list_format(args: argparse.Namespace) -> str:
    json_flag = bool(getattr(args, "json_output", False))
    raw_format = getattr(args, "format", None)
    fmt = (
        raw_format.strip().lower()
        if isinstance(raw_format, str)
        else raw_format
    )
    if fmt is not None and fmt not in ("table", "json", "csv"):
        raise CLIError(
            "unknown list output format {!r} (expected table, json or "
            "csv)".format(raw_format)
        )
    if json_flag:
        if fmt not in (None, "json"):
            raise CLIError(
                "--json cannot be combined with --format {}".format(fmt)
            )
        return "json"
    return "table" if fmt is None else fmt


def _validate_explicit_ccd_cache(args: argparse.Namespace) -> None:
    ccd_cache = getattr(args, "ccd_cache", None)
    if ccd_cache is None:
        return
    text = str(ccd_cache)
    if not text.strip():
        raise CLIError("CCD cache path must not be empty")
    candidate = os.path.expanduser(text)
    if not os.path.exists(candidate):
        raise CLIError(
            "CCD cache directory does not exist: '{}'".format(text)
        )
    if not os.path.isdir(candidate):
        raise CLIError(
            "CCD cache path is not a directory: '{}'".format(text)
        )


def _reject_reserved_dash_path(value: Any, what: str) -> None:
    """Reject the reserved ``'-'`` path: stdin/stdout modes do not exist."""
    if isinstance(value, (str, os.PathLike)) and str(value).strip() == "-":
        raise CLIError(
            "{} '-' is not supported: provide a file path (stdin/stdout "
            "conventions are not implemented)".format(what)
        )


def _reject_dash_paths(args: argparse.Namespace) -> None:
    """Reject ``-`` for list/show path options without stdin semantics."""
    residue_files = getattr(args, "residue_file", None) or []
    if isinstance(residue_files, (str, os.PathLike)):
        residue_files = [residue_files]
    for path in residue_files:
        _reject_reserved_dash_path(path, "--residue-file")
    _reject_reserved_dash_path(
        getattr(args, "ccd_cache", None), "--ccd-cache"
    )


def _emit_missing_ccd_cache_note(
    catalog: Any, args: argparse.Namespace
) -> None:
    if bool(getattr(args, "quiet", False)):
        return
    provider = getattr(catalog, "ccd_provider", None)
    cache_dir = (
        getattr(provider, "cache_dir", None)
        if provider is not None
        else None
    )
    if cache_dir is None:
        return
    if os.path.exists(str(cache_dir)):
        return
    print(
        "note: CCD cache directory '{}' does not exist; no CCD entries "
        "listed".format(cache_dir),
        file=sys.stderr,
    )


def command_list(args: argparse.Namespace) -> int:
    """Run the ``list`` command."""
    _reject_dash_paths(args)
    if args.search is not None and not str(args.search).strip():
        raise CLIError("--search text must not be empty")
    fmt = _resolve_list_format(args)
    source_filter = getattr(args, "source", None)
    if source_filter == "all":
        source_filter = None
    include_ccd = bool(
        getattr(args, "include_ccd", False)
        or getattr(args, "include_unsupported_ccd", False)
        or source_filter == "ccd"
    )
    include_unsupported = bool(
        getattr(args, "include_unsupported_ccd", False)
    )
    if include_ccd:
        _validate_explicit_ccd_cache(args)
    try:
        catalog = _call_catalog_for_command(args, force_ccd=include_ccd)
    except CLIError:
        raise
    except (OSError, ValueError) as exc:
        raise CLIError(str(exc)) from exc
    if include_ccd:
        _emit_missing_ccd_cache_note(catalog, args)
    entries = list(catalog.list_modified_residues())
    if include_ccd:
        lister = getattr(catalog, "list_ccd_residues", None)
        if callable(lister):
            entries.extend(
                lister(include_unsupported=include_unsupported)
            )

    filtered = (
        args.parent is not None
        or args.method is not None
        or args.search is not None
        or source_filter is not None
    )
    matched = []
    for entry in entries:
        if source_filter is not None and entry_source(entry) != source_filter:
            continue
        if args.parent is not None and entry.get("parent") != args.parent:
            continue
        if args.method is not None and entry.get("method") != args.method:
            continue
        if args.search is not None:
            if args.search.lower() not in entry_search_text(entry):
                continue
        matched.append(entry)

    if bool(getattr(args, "verbose", False)):
        print("verbose: list format={}".format(fmt), file=sys.stderr)

    if fmt == "json":
        payload = []
        for entry in matched:
            item = dict(entry) if isinstance(entry, dict) else entry
            if isinstance(item, dict):
                item["source"] = entry_source(entry)
            payload.append(item)
        print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
        return 0

    if fmt == "csv":
        columns = [
            "key",
            "pdb_name",
            "parent",
            "chirality",
            "method",
            "site",
            "equivalent_to",
            "source",
            "provenance_mode",
        ]
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(columns)
        for entry in matched:
            provenance = entry.get("provenance")
            provenance_mode = (
                provenance.get("mode")
                if isinstance(provenance, dict)
                else ""
            )
            key = entry.get("key")
            source = entry_source(entry)
            writer.writerow(
                [
                    cell(entry.get("key")),
                    cell(entry.get("pdb_name")),
                    cell(entry.get("parent")),
                    cell(entry.get("chirality")),
                    cell(entry.get("method")),
                    cell(entry.get("site")),
                    cell(entry.get("equivalent_to")),
                    source,
                    cell(provenance_mode),
                ]
            )
        return 0

    if not filtered:
        print(list_overview(catalog, entries))
        return 0
    if not matched:
        print("No matching residues.")
        return 0
    print(list_table(matched))
    return 0


def _resolve_show_json_mode(args: argparse.Namespace) -> bool:
    json_flag = bool(getattr(args, "json_output", False))
    raw_format = getattr(args, "format", None)
    fmt = (
        raw_format.strip().lower()
        if isinstance(raw_format, str)
        else raw_format
    )
    if fmt is not None and fmt not in ("text", "json"):
        raise CLIError(
            "unknown show output format {!r} (expected text or "
            "json)".format(raw_format)
        )
    if json_flag and fmt == "text":
        raise CLIError("--json cannot be combined with --format text")
    return json_flag or fmt == "json"


def _bare_three_letter_hint(
    key: str, suggestions: Sequence[str]
) -> Optional[str]:
    if (
        not isinstance(key, str)
        or ":" in key
        or len(key) != 3
        or not key.isalnum()
    ):
        return None
    upper = key.upper()
    suggestion_text = (
        format_suggestions(suggestions) if suggestions else ""
    )
    if upper in THREE_TO_ONE:
        one_letter = THREE_TO_ONE[upper]
        return suggestion_text + (
            "; for the standard residue use its one-letter key {!r}, or "
            "for a CCD component use 'ccd:{}'".format(one_letter, upper)
        )
    if suggestion_text:
        return suggestion_text + (
            "; bare three-letter names are residue names, not show keys; "
            "for a CCD component use 'ccd:{}'".format(upper)
        )
    return (
        " (did you mean 'ccd:{}'?; bare three-letter names are residue "
        "names, not show keys; for a CCD component use "
        "'ccd:<ID>')".format(upper)
    )


def command_show(args: argparse.Namespace) -> int:
    """Run the ``show`` command."""
    _reject_dash_paths(args)
    key = args.key
    if not key or not str(key).strip():
        raise CLIError("residue key must not be empty")
    json_mode = _resolve_show_json_mode(args)
    catalog = _call_catalog_for_command(
        args,
        force_ccd=key.startswith(CCD_PREFIX),
    )
    disp = sanitize_display
    if key.startswith(CCD_PREFIX) and not key[len(CCD_PREFIX):].strip():
        raise CLIError(
            "invalid residue key 'ccd:': CCD residue keys require a component "
            "ID after 'ccd:' (e.g. 'ccd:SEP')"
        )
    if key.startswith(CUSTOM_PREFIX) and len(key) == len(CUSTOM_PREFIX):
        raise CLIError(
            "invalid residue key 'custom:': custom residue keys require an ID "
            "after 'custom:' (e.g. 'custom:MYRES')"
        )
    try:
        resolved_kind, value = catalog.resolve_key(key)
    except (ValueError, OSError) as exc:
        if _is_library_data_error(exc):
            raise CLIError(str(exc)) from exc
        suggestions = _call_safe_suggestions(catalog, key)
        if key.startswith(CCD_PREFIX):
            detail = _call_catalog_error_detail(exc)
            if not _call_is_valid_ccd_key(catalog, key):
                if detail:
                    if key in detail:
                        message = detail
                    else:
                        message = "invalid CCD residue key {!r}: {}".format(
                            key, detail
                        )
                else:
                    message = (
                        "invalid CCD residue key {!r}: expected 'ccd:<ID>' "
                        "with a 3-character ASCII alphanumeric component "
                        "ID".format(key)
                    )
                raise CLIError(message) from exc
            if detail:
                if key in detail:
                    message = detail
                else:
                    message = "invalid residue key {!r}: {}".format(
                        key, detail
                    )
            else:
                message = "unknown residue key {!r}".format(key)
            if (
                suggestions
                and "rejected" not in detail.lower()
                and "collides" not in detail.lower()
            ):
                message += format_suggestions(suggestions)
            raise CLIError(message) from exc
        if isinstance(exc, OSError):
            raise CLIError(str(exc)) from exc
        message = "unknown residue key {!r}".format(key)
        three_letter_hint = _bare_three_letter_hint(key, suggestions)
        if three_letter_hint is not None:
            message += three_letter_hint
        elif suggestions:
            message += format_suggestions(suggestions)
        else:
            detail = _call_catalog_error_detail(exc)
            if detail:
                message += ": {}".format(detail)
        if key.startswith(CUSTOM_PREFIX):
            message += (
                " (custom residues must be defined in a file passed with "
                "--residue-file)"
            )
        raise CLIError(message) from exc

    meta_index = _call_metadata_index(catalog)
    is_custom = _call_is_custom_key(catalog, key)
    is_alias = _call_is_alias_key(catalog, key) and not is_custom

    if (
        resolved_kind == "standard"
        and not is_custom
        and not is_alias
        and (ONE_LETTER_RE.match(key) or key in CAPS)
    ):
        payload = _standard_show_payload(key, catalog)
        if json_mode:
            print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
            return 0
        print("\n".join(_standard_show_lines(payload, disp)))
        return 0

    if is_alias:
        entry = meta_index.get(key, {})
        equivalent = common_module.call_or_none(
            catalog.equivalent_standard_key, key
        )
        if equivalent is None:
            equivalent = entry.get("equivalent_to")
        if equivalent is None and resolved_kind == "standard" and isinstance(value, str):
            equivalent = value
        pdb_name = common_module.call_or_none(
            catalog.pdb_name_for_key, key
        ) or entry.get("pdb_name")
        chirality = common_module.call_or_none(
            catalog.chirality_for_key, key
        )
        if chirality is None:
            chirality = entry.get("chirality")
        parent = entry.get("parent")
        method = entry.get("method")
        site = entry.get("site")
        provenance = common_module.provenance_to_dict(
            entry.get("provenance")
        )
        standard_key = equivalent
        standard_pdb = (
            common_module.call_or_none(catalog.pdb_name_for_key, standard_key)
            if standard_key is not None
            else None
        )
        standard_chirality = (
            common_module.call_or_none(
                catalog.chirality_for_key, standard_key
            )
            if standard_key is not None
            else None
        )
        rotamer_metadata = _rotamer_metadata(
            key,
            spec=None,
            resolved_kind=resolved_kind,
            is_alias=True,
            catalog=catalog,
        )
        payload = {
            "key": key,
            "kind": "alias",
            "pdb_name": pdb_name,
            "chirality": chirality,
            "rotamer_count": rotamer_metadata["rotamer_count"],
            "rotamer_source": rotamer_metadata["rotamer_source"],
            "rotamer_dihedrals": rotamer_metadata["rotamer_dihedrals"],
            "parent": parent,
            "method": method,
            "site": site,
            "equivalent_to": equivalent,
            "provenance": provenance,
            "standard": {
                "key": standard_key,
                "pdb_name": standard_pdb,
                "chirality": standard_chirality,
            },
        }
        if json_mode:
            print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
            return 0
        equivalent_text = (
            "{} ({}, {})".format(
                disp(equivalent), disp(standard_pdb), disp(standard_chirality)
            )
            if equivalent is not None
            else "none"
        )
        lines = [
            "Key        : {}".format(disp(key)),
            "Type       : alias",
            "PDB name   : {}".format(disp(pdb_name)),
            "Chirality  : {}".format(
                disp(chirality) if chirality is not None else "none"
            ),
            "Rotamers   : {} ({})".format(
                payload["rotamer_count"], payload["rotamer_source"]
            ),
            "Parent     : {}".format(
                disp(parent) if parent is not None else "none"
            ),
            "Method     : {}".format(
                disp(method) if method is not None else "none"
            ),
            "Site       : {}".format(
                disp(site) if site not in (None, "") else "none"
            ),
            "Equivalent : {}".format(disp(equivalent_text)),
            "Provenance : {}".format(_call_format_provenance(provenance)),
        ]
        print("\n".join(lines))
        return 0

    # Novel built-in product or custom residue: show the full ResidueSpec.
    spec = value if resolved_kind == "spec" else None
    if spec is None:
        spec = common_module.call_or_none(catalog.get_residue_spec, key)
    if spec is None:
        if resolved_kind == "standard":
            # Defensive fallback for any standard key not caught above.
            payload = _standard_show_payload(key, catalog, is_alias=is_alias)
            if json_mode:
                print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
            else:
                print("\n".join(_standard_show_lines(payload, disp)))
            return 0
        raise CLIError("no residue specification is available for key {!r}".format(key))

    is_ccd = (
        isinstance(getattr(spec, "key", None), str)
        and spec.key.startswith(CCD_PREFIX)
    )
    if is_ccd:
        source = "ccd"
        kind_label = "ccd"
    else:
        source = "custom" if is_custom else "builtin"
        kind_label = "custom" if is_custom else "library"
    method = spec.method
    if method is None and source == "custom":
        method = "custom"
    provenance = common_module.provenance_to_dict(spec.provenance) or {}
    rotamer_metadata = _rotamer_metadata(
        key,
        spec=spec,
        resolved_kind=resolved_kind,
        is_alias=is_alias,
        catalog=catalog,
    )
    rotamer_dihedrals = rotamer_metadata["rotamer_dihedrals"]
    atoms_payload = []
    for atom in spec.atoms:
        atoms_payload.append(
            {
                "name": atom.name,
                "element": atom.element,
                "refs": list(atom.refs),
                "length": atom.length,
                "angle": atom.angle,
                "dihedral": atom.dihedral,
            }
        )
    payload = {
        "key": spec.key if spec.key else key,
        "source": source,
        "kind": kind_label,
        "pdb_name": spec.pdb_name,
        "parent": spec.parent,
        "chirality": spec.chirality,
        "method": method,
        "site": spec.site,
        "atoms": atoms_payload,
        "rotamer_count": rotamer_metadata["rotamer_count"],
        "rotamer_source": rotamer_metadata["rotamer_source"],
        "rotamer_dihedrals": rotamer_dihedrals,
        "provenance": provenance,
        "equivalent_to": spec.equivalent_to,
    }
    if json_mode:
        print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
        return 0
    lines = [
        "Key        : {}".format(disp(payload["key"])),
        "Type       : {}".format(disp(kind_label)),
        "Source     : {}".format(disp(source)),
        "PDB name   : {}".format(disp(spec.pdb_name)),
        "Parent     : {}".format(disp(spec.parent)),
        "Chirality  : {}".format(disp(spec.chirality)),
        "Method     : {}".format(
            disp(method) if method is not None else "none"
        ),
        "Site       : {}".format(
            disp(spec.site) if spec.site not in (None, "") else "none"
        ),
        "Equivalent : {}".format(
            disp(spec.equivalent_to) if spec.equivalent_to else "none"
        ),
        "Provenance : {}".format(_call_format_provenance(provenance)),
        "Backbone   : N, CA, C, O",
        "Rotamers   : {} ({})".format(
            payload["rotamer_count"], payload["rotamer_source"]
        ),
    ]
    for dihedral in rotamer_dihedrals:
        lines.append(
            "  - {}".format(
                disp(", ".join(str(atom) for atom in dihedral))
            )
        )
    if atoms_payload:
        lines.append("Atoms ({}):".format(len(atoms_payload)))
        for atom in atoms_payload:
            lines.append(
                "  - name={name}, element={element}, refs={refs}, length={length}, "
                "angle={angle}, dihedral={dihedral}".format(
                    name=disp(atom["name"]),
                    element=disp(atom["element"]),
                    refs=disp(",".join(str(ref) for ref in atom["refs"])),
                    length=atom["length"],
                    angle=atom["angle"],
                    dihedral=atom["dihedral"],
                )
            )
    else:
        lines.append("Atoms (0): none")
    print("\n".join(lines))
    return 0
