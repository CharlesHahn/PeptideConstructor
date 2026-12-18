"""Command line interface for PeptideConstructor.

The CLI keeps the historical ``PCcli -s SEQ -o OUT`` invocation working while
adding subcommands (``build``, ``append``, ``validate``, ``list``, ``show``), a
unified sequence token parser for modified residues, JSON job specs, atomic
output/manifest writing and catalogue-aware discovery commands.

This file is provided to you under the MIT License.
"""

import argparse
import csv
import io
import json
import math
import numbers
import os
import re
import stat
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import Bio.PDB

from . import __version__
from . import validation as _validation
from .api import seq2pep
from .append import append_residues
from .residue_catalog import ResidueCatalog

_PRESETS = ("l", "a", "b", "la", "lb")
_PRESET_SET = frozenset(_PRESETS)
_SUBCOMMANDS = ("build", "append", "validate", "list", "show")
_SPEC_KEYS = frozenset(
    (
        "schema_version",
        "residues",
        "secondary_structure",
        "cap",
        "residue_files",
        "output",
        "manifest",
        "validate",
    )
)
_TOKEN_SPLIT_RE = re.compile(r"[\s,]+")
_ASCII_LETTERS_RE = re.compile(r"^[A-Za-z]+$")
_ONE_LETTER_RE = re.compile(r"^[A-Za-z]$")
_CAPS = ("ACE", "NME")
_CUSTOM_PREFIX = "custom:"
_CCD_PREFIX = "ccd:"
_CONTROL_CHARS_RE = re.compile(r"[\x00-\x1f\x7f-\x9f\u2028\u2029]")


class CLIError(Exception):
    """Expected command-line error: printed as ``error: ...`` with exit code 1."""


class _StrictJSONError(ValueError):
    """Strict JSON parse failure (duplicate key or non-finite number)."""


@dataclass
class _ResidueInfo:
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


@dataclass
class _ParsedSequence:
    """Result of parsing a sequence string or token list."""

    api_sequence: Any
    input_value: Any
    tokens: List[_ResidueInfo]
    is_legacy: bool
    standard_only: bool

    @property
    def length(self) -> int:
        return len(self.api_sequence)


@dataclass
class _BuildInputs:
    """Merged CLI/spec inputs for the build command."""

    residues_value: Any
    residues_from_spec: bool
    spec_path: Optional[str]
    output: Any
    cap: int
    ss_cli: Optional[str]
    ss_spec: Any
    ss_from_spec: bool
    manifest_path: Optional[str]
    residue_files: List[str]
    validation_enabled: bool


# ---------------------------------------------------------------------------
# Small output/error helpers
# ---------------------------------------------------------------------------


def _print_error(message: str) -> None:
    print("error: {}".format(message), file=sys.stderr)


def _sanitize_display(value: Any) -> str:
    """Replace control characters/line breaks so display output stays one line."""
    text = "" if value is None else str(value)
    return _CONTROL_CHARS_RE.sub(" ", text)


def _format_suggestions(suggestions: Sequence[str]) -> str:
    if not suggestions:
        return ""
    text = "; did you mean '{}'?".format(suggestions[0])
    if len(suggestions) > 1:
        text += " (other close matches: {})".format(
            ", ".join("'{}'".format(item) for item in suggestions[1:])
        )
    return text


def _strip_embedded_suggestions(message: str) -> str:
    """Remove a trailing 'Did you mean ...?' clause so we can format our own."""
    marker = message.lower().find("did you mean")
    if marker == -1:
        return message
    prefix = message[:marker].rstrip()
    if prefix.endswith("."):
        prefix = prefix[:-1]
    return prefix


def _catalog_error_detail(error: Exception) -> str:
    """Extract the explanatory part of a catalog ``resolve_key`` error."""
    text = _strip_embedded_suggestions(str(error)).strip()
    match = re.match(r"^\s*Unknown residue key '[^']*':\s*(.+)$", text)
    if match:
        return match.group(1).strip()
    if text.lower().startswith("unknown residue key"):
        index = text.find(":")
        return text[index + 1:].strip() if index != -1 else ""
    return text


def _safe_suggestions(catalog: Any, token: str, limit: int = 3) -> List[str]:
    try:
        suggestions = list(catalog.suggest_keys(token, limit=limit))
    except Exception:
        return []
    return [item for item in suggestions if isinstance(item, str) and item != token]


def _call_or_none(func: Any, *args: Any) -> Any:
    try:
        return func(*args)
    except (AttributeError, KeyError, TypeError, ValueError):
        return None


def _provenance_to_dict(provenance: Any) -> Any:
    if provenance is None:
        return None
    if isinstance(provenance, dict):
        return dict(provenance)
    try:
        return dict(provenance)
    except (TypeError, ValueError):
        return provenance


def _format_provenance(provenance: Any) -> str:
    if not provenance:
        return "none"
    if isinstance(provenance, dict):
        ordered_keys = ("mode", "reference", "notes")
        parts = []
        for key in ordered_keys:
            value = provenance.get(key)
            if value not in (None, ""):
                parts.append("{}={}".format(key, value))
        for key, value in provenance.items():
            if key in ordered_keys:
                continue
            if value not in (None, ""):
                parts.append("{}={}".format(key, value))
        return _sanitize_display(", ".join(parts) if parts else "none")
    return _sanitize_display(provenance)


def _json_safe(value: Any) -> Any:
    """Recursively make a value JSON-safe and finite (no NaN/Infinity)."""
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_json_safe(item) for item in value]
    if isinstance(value, bool):
        return bool(value)
    if isinstance(value, numbers.Integral):
        return int(value)
    if isinstance(value, numbers.Real):
        try:
            numeric = float(value)
        except (TypeError, ValueError, OverflowError):
            return None
        return numeric if math.isfinite(numeric) else None
    module = type(value).__module__
    if module == "numpy" or module.startswith("numpy."):
        dtype = getattr(value, "dtype", None)
        kind = getattr(dtype, "kind", "") if dtype is not None else ""
        if kind in ("i", "u"):
            return int(value)
        if kind == "f":
            try:
                numeric = float(value)
            except (TypeError, ValueError, OverflowError):
                return None
            return numeric if math.isfinite(numeric) else None
        if kind == "b":
            return bool(value)
    return value


def _issue_to_dict(issue: Any) -> Dict[str, Any]:
    return {
        "severity": issue.severity,
        "code": issue.code,
        "residue_id": issue.residue_id,
        "message": issue.message,
        "value": issue.value,
        "expected": issue.expected,
    }


def _validation_summary_text(report: Any) -> str:
    if not report.issues:
        return "Validation OK: 0 errors, 0 warnings"
    return report.summary()


def validate_structure(*args: Any, **kwargs: Any) -> Any:
    """Delegate to :func:`validation.validate_structure`.

    Keeping this module-level hook allows test suites and embedders to patch
    either ``PeptideConstructor.PCcli.validate_structure`` or
    ``PeptideConstructor.validation.validate_structure``.
    """
    return _validation.validate_structure(*args, **kwargs)


def _metadata_index(catalog: Any) -> Dict[str, Dict[str, Any]]:
    try:
        entries = catalog.list_modified_residues()
    except Exception:
        return {}
    index = {}
    for entry in entries:
        if isinstance(entry, dict) and isinstance(entry.get("key"), str):
            index[entry["key"]] = entry
    return index


def _is_custom_key(catalog: Any, key: str) -> bool:
    try:
        if catalog.is_custom_key(key):
            return True
    except (AttributeError, KeyError, TypeError, ValueError):
        pass
    return key.startswith(_CUSTOM_PREFIX)


def _is_alias_key(catalog: Any, key: str) -> bool:
    try:
        return bool(catalog.is_alias_key(key))
    except (AttributeError, KeyError, TypeError, ValueError):
        return False


def _is_library_key(catalog: Any, key: str) -> bool:
    try:
        return bool(catalog.is_library_key(key))
    except (AttributeError, KeyError, TypeError, ValueError):
        return False


def _dedupe_strings(items: Sequence[str]) -> List[str]:
    seen = set()
    result = []
    for item in items:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result


def _dedupe_residue_paths(items: Sequence[str]) -> List[str]:
    """Dedupe residue files by normalized path identity, keeping first spelling."""
    seen = set()
    result = []
    for item in items:
        if isinstance(item, str) and item.strip():
            key = ("path", _path_identity(item))
        else:
            key = ("raw", str(item))
        if key not in seen:
            seen.add(key)
            result.append(item)
    return result


# ---------------------------------------------------------------------------
# Catalog loading and PDB/file helpers
# ---------------------------------------------------------------------------


def _load_catalog(residue_files: Optional[Sequence[str]]) -> ResidueCatalog:
    paths = _dedupe_residue_paths(list(residue_files or []))
    if not paths:
        return ResidueCatalog.default()
    for path in paths:
        if not isinstance(path, str) or not path.strip():
            raise CLIError("residue file path must not be empty")
        if not os.path.exists(path):
            raise CLIError("residue file not found: '{}'".format(path))
        if not os.path.isfile(path):
            raise CLIError("residue file is not a regular file: '{}'".format(path))
    try:
        return ResidueCatalog.from_files(paths)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise CLIError(
            "failed to load residue file(s) {}: {}".format(
                ", ".join("'{}'".format(path) for path in paths), exc
            )
        ) from exc


def _parse_pdb_structure(path: str) -> Any:
    if not path or not str(path).strip():
        raise CLIError("PDB input path must not be empty")
    if not os.path.exists(path):
        raise CLIError("input PDB file not found: '{}'".format(path))
    if not os.path.isfile(path):
        raise CLIError("input PDB path is not a regular file: '{}'".format(path))
    parser = Bio.PDB.PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("input", path)
    except Exception as exc:  # Bio.PDB raises construction errors, not just OSError
        raise CLIError("could not parse PDB file '{}': {}".format(path, exc)) from exc
    return structure


def _structure_to_pdb_text(structure: Any) -> str:
    try:
        buffer = io.StringIO()
        writer = Bio.PDB.PDBIO()
        writer.set_structure(structure)
        writer.save(buffer)
        return buffer.getvalue()
    except Exception as exc:
        raise CLIError("could not serialize PDB content: {}".format(exc)) from exc


def _has_trailing_path_separator(path: Any) -> bool:
    text = str(path)
    separators = [os.sep]
    if os.altsep:
        separators.append(os.altsep)
    return any(text.endswith(separator) for separator in separators)


def _default_output_mode() -> int:
    current = os.umask(0)
    try:
        return 0o666 & ~current
    finally:
        os.umask(current)


def _target_output_mode(target: Path) -> int:
    try:
        info = os.lstat(str(target))
    except OSError:
        return _default_output_mode()
    if stat.S_ISREG(info.st_mode):
        return stat.S_IMODE(info.st_mode)
    return _default_output_mode()


def _ensure_parent_dir(path: Any, what: str) -> None:
    if path is None or not str(path).strip():
        raise CLIError("{} path must not be empty".format(what))
    if _has_trailing_path_separator(path):
        raise CLIError(
            "{} path must not end with a path separator: '{}'".format(what, path)
        )
    target = Path(str(path))
    if target.exists() and target.is_dir():
        raise CLIError("{} path is a directory: '{}'".format(what, path))
    parent = target.parent
    if not parent.exists():
        raise CLIError("{} directory does not exist: '{}'".format(what, parent))
    if not parent.is_dir():
        raise CLIError("{} parent path is not a directory: '{}'".format(what, parent))


def _path_identity(path: Any) -> str:
    """Return a normalized absolute path for collision comparisons."""
    return os.path.normcase(os.path.realpath(os.path.abspath(str(path))))


def _check_build_path_collisions(inputs: _BuildInputs) -> None:
    """Refuse build outputs/manifests that would overwrite each other or inputs."""
    output_id = _path_identity(inputs.output)
    manifest_id = (
        _path_identity(inputs.manifest_path)
        if inputs.manifest_path is not None
        else None
    )
    spec_id = (
        _path_identity(inputs.spec_path)
        if inputs.spec_path is not None
        else None
    )
    residue_ids = [
        (path, _path_identity(path)) for path in inputs.residue_files
    ]
    if manifest_id is not None and output_id == manifest_id:
        raise CLIError(
            "output path '{}' and manifest path '{}' refer to the same file "
            "(path collision); choose different output and manifest paths".format(
                inputs.output, inputs.manifest_path
            )
        )
    if spec_id is not None:
        if output_id == spec_id:
            raise CLIError(
                "output path '{}' and --spec file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.output, inputs.spec_path
                )
            )
        if manifest_id is not None and manifest_id == spec_id:
            raise CLIError(
                "manifest path '{}' and --spec file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.manifest_path, inputs.spec_path
                )
            )
    for residue_path, residue_id in residue_ids:
        if output_id == residue_id:
            raise CLIError(
                "output path '{}' and --residue-file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.output, residue_path
                )
            )
        if manifest_id is not None and manifest_id == residue_id:
            raise CLIError(
                "manifest path '{}' and --residue-file '{}' refer to the same "
                "file (path collision); refusing to overwrite an input file".format(
                    inputs.manifest_path, residue_path
                )
            )


def _write_text_atomic(path: Any, content: str, what: str = "output") -> None:
    _ensure_parent_dir(path, what)
    target = Path(str(path))
    # Policy: os.replace() replaces an existing symlink itself rather than
    # following it (path collision guards use realpath); a symlink target is
    # not treated as a regular file for mode preservation.
    mode = _target_output_mode(target)
    temp_path = None
    try:
        fd, temp_name = tempfile.mkstemp(
            prefix="." + target.name + ".",
            suffix=".tmp",
            dir=str(target.parent),
        )
        temp_path = temp_name
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(content)
        os.chmod(temp_name, mode)
        os.replace(temp_name, str(target))
        temp_path = None
    except OSError as exc:
        raise CLIError("could not write {} file '{}': {}".format(what, path, exc)) from exc
    finally:
        if temp_path is not None:
            try:
                os.unlink(temp_path)
            except OSError:
                pass


# ---------------------------------------------------------------------------
# Sequence token parsing
# ---------------------------------------------------------------------------


def _standard_info(token: str, position: int, catalog: Any) -> _ResidueInfo:
    return _ResidueInfo(
        position=position,
        input_key=token,
        kind="standard",
        resolved_key=token,
        pdb_name=catalog.pdb_name_for_key(token),
        chirality=_call_or_none(catalog.chirality_for_key, token),
        parent=None,
        method=None,
        site=None,
        equivalent_to=None,
        provenance=None,
    )


def _resolve_known_token(
    token: str,
    position: int,
    catalog: Any,
    meta_index: Dict[str, Dict[str, Any]],
    prefix: str,
) -> _ResidueInfo:
    try:
        resolved_kind, value = catalog.resolve_key(token)
    except ValueError as exc:
        suggestions = _safe_suggestions(catalog, token)
        error_text = str(exc)
        if suggestions:
            error_text = _strip_embedded_suggestions(error_text)
        message = "{}invalid residue token {!r} at position {}: {}".format(
            prefix, token, position + 1, error_text
        )
        message += _format_suggestions(suggestions)
        if token.startswith(_CUSTOM_PREFIX):
            message += (
                " (custom residues must be defined in a file passed with "
                "--residue-file)"
            )
        raise CLIError(message) from exc

    if _is_custom_key(catalog, token):
        kind_label = "custom"
    elif _is_alias_key(catalog, token):
        kind_label = "alias"
    elif _is_library_key(catalog, token):
        kind_label = "library"
    elif resolved_kind == "spec":
        kind_label = "library"
    else:
        kind_label = "standard"

    if kind_label == "standard":
        return _ResidueInfo(
            position=position,
            input_key=token,
            kind="standard",
            resolved_key=value if isinstance(value, str) else token,
            pdb_name=catalog.pdb_name_for_key(token),
            chirality=_call_or_none(catalog.chirality_for_key, token),
            parent=None,
            method=None,
            site=None,
            equivalent_to=None,
            provenance=None,
        )

    if kind_label == "alias":
        entry = meta_index.get(token, {})
        equivalent = _call_or_none(catalog.equivalent_standard_key, token)
        if equivalent is None:
            equivalent = entry.get("equivalent_to")
        if equivalent is None and resolved_kind == "standard" and isinstance(value, str):
            equivalent = value
        pdb_name = _call_or_none(catalog.pdb_name_for_key, token) or entry.get("pdb_name")
        chirality = _call_or_none(catalog.chirality_for_key, token)
        if chirality is None:
            chirality = entry.get("chirality")
        return _ResidueInfo(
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
            provenance=_provenance_to_dict(entry.get("provenance")),
        )

    # Novel built-in product or custom residue.
    spec = value if resolved_kind == "spec" else None
    if spec is None:
        spec = _call_or_none(catalog.get_residue_spec, token)
    if spec is not None:
        method = spec.method
        if method is None and kind_label == "custom":
            method = "custom"
        return _ResidueInfo(
            position=position,
            input_key=token,
            kind=kind_label,
            resolved_key=token,
            pdb_name=spec.pdb_name,
            chirality=spec.chirality,
            parent=spec.parent,
            method=method,
            site=spec.site,
            equivalent_to=spec.equivalent_to,
            provenance=_provenance_to_dict(spec.provenance),
        )

    entry = meta_index.get(token, {})
    method = entry.get("method")
    if method is None and kind_label == "custom":
        method = "custom"
    return _ResidueInfo(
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
        provenance=_provenance_to_dict(entry.get("provenance")),
    )


def _parse_token(
    token: str,
    position: int,
    catalog: Any,
    meta_index: Dict[str, Dict[str, Any]],
    prefix: str,
) -> _ResidueInfo:
    position_1 = position + 1
    if token == "":
        raise CLIError(
            "{}invalid residue token at position {}: token must not be empty".format(
                prefix, position_1
            )
        )
    if token in _CAPS:
        raise CLIError(
            "{}invalid residue token {!r} at position {}: ACE and NME are terminal "
            "caps and cannot be sequence items; control capping with --cap "
            "(0: none, 1: ACE+NME, 2: ACE only, 3: NME only)".format(
                prefix, token, position_1
            )
        )
    if token.startswith(_CCD_PREFIX):
        raise CLIError(
            "{}invalid residue token {!r} at position {}: the CCD residue provider "
            "is not available in this version; use a built-in key such as "
            "'S:phosphorylation' or define a custom residue with --residue-file "
            "and use 'custom:<ID>'".format(prefix, token, position_1)
        )
    if token.startswith(_CUSTOM_PREFIX):
        custom_id = token[len(_CUSTOM_PREFIX):]
        if not custom_id or not custom_id.strip():
            raise CLIError(
                "{}invalid residue token {!r} at position {}: custom residue keys "
                "must include an ID after 'custom:' (use 'custom:<ID>')".format(
                    prefix, token, position_1
                )
            )
        return _resolve_known_token(token, position, catalog, meta_index, prefix)
    if _ONE_LETTER_RE.match(token):
        return _resolve_known_token(token, position, catalog, meta_index, prefix)
    if ":" in token:
        return _resolve_known_token(token, position, catalog, meta_index, prefix)
    # Multi-letter bare token (e.g. "AKSK" or "MYRES" inside a token list).
    suggestions = [
        item
        for item in _safe_suggestions(catalog, token)
        if item.startswith(_CUSTOM_PREFIX)
    ]
    message = (
        "{}invalid residue token {!r} at position {}: multi-letter tokens without "
        "':' are not residue keys; use single-letter standard codes, a built-in "
        "'parent:method' key (e.g. 'S:phosphorylation'), or 'custom:<ID>' for "
        "custom residues (a bare letters-only string such as 'AKSK' is treated "
        "as a legacy one-letter sequence)".format(prefix, token, position_1)
    )
    message += _format_suggestions(suggestions)
    raise CLIError(message)


def _parse_sequence_value(
    value: Any, catalog: Any, prefix: str = ""
) -> _ParsedSequence:
    if isinstance(value, (list, tuple)):
        if len(value) == 0:
            raise CLIError("{}sequence must not contain an empty residue list".format(prefix))
        meta_index = _metadata_index(catalog)
        tokens = []
        for index, raw_token in enumerate(value):
            if not isinstance(raw_token, str):
                raise CLIError(
                    "{}residues[{}] must be a string residue token, got {}".format(
                        prefix, index, type(raw_token).__name__
                    )
                )
            token = raw_token.strip()
            tokens.append(
                _parse_token(token, index, catalog, meta_index, prefix)
            )
        tokens_list = [info.input_key for info in tokens]
        standard_only = all(info.kind == "standard" for info in tokens)
        return _ParsedSequence(
            api_sequence=tokens_list,
            input_value=list(value),
            tokens=tokens,
            is_legacy=False,
            standard_only=standard_only,
        )

    if not isinstance(value, str):
        raise CLIError(
            "{}sequence must be a string or a list of residue tokens, got {}".format(
                prefix, type(value).__name__
            )
        )
    stripped = value.strip()
    if not stripped:
        raise CLIError("{}sequence must not be empty".format(prefix))

    if _ASCII_LETTERS_RE.fullmatch(stripped):
        # Historical one-letter sequence mode; validate every character so bad
        # letters report a 1-based position and catalog suggestions, then pass
        # the stripped letters-only string through unchanged.
        meta_index = _metadata_index(catalog)
        tokens = [
            _parse_token(char, index, catalog, meta_index, prefix)
            for index, char in enumerate(stripped)
        ]
        return _ParsedSequence(
            api_sequence=stripped,
            input_value=value,
            tokens=tokens,
            is_legacy=True,
            standard_only=True,
        )

    raw_tokens = _TOKEN_SPLIT_RE.split(stripped)
    if all(token == "" for token in raw_tokens):
        raise CLIError(
            "{}sequence must not be empty or contain only separators".format(prefix)
        )
    if any(token == "" for token in raw_tokens):
        raise CLIError(
            "{}sequence contains an empty residue token; check commas and "
            "whitespace separators".format(prefix)
        )
    meta_index = _metadata_index(catalog)
    tokens = [
        _parse_token(token, index, catalog, meta_index, prefix)
        for index, token in enumerate(raw_tokens)
    ]
    standard_only = all(info.kind == "standard" for info in tokens)
    return _ParsedSequence(
        api_sequence=[info.input_key for info in tokens],
        input_value=value,
        tokens=tokens,
        is_legacy=False,
        standard_only=standard_only,
    )


def _legacy_residue_infos(
    sequence_string: str,
    catalog: Any,
    prefix: str = "",
) -> List[_ResidueInfo]:
    meta_index = _metadata_index(catalog)
    return [
        _parse_token(char, index, catalog, meta_index, prefix)
        for index, char in enumerate(sequence_string)
    ]


# ---------------------------------------------------------------------------
# Secondary-structure parsing
# ---------------------------------------------------------------------------


def _parse_cli_ss(value: Optional[str], n_residues: int) -> Optional[Any]:
    if value is None:
        return None
    if not isinstance(value, str):
        raise CLIError("--ss must be a string")
    text = value.strip()
    if not text:
        raise CLIError("secondary structure must not be empty")
    if text in _PRESET_SET:
        return text
    tokens = _TOKEN_SPLIT_RE.split(text)
    if all(token == "" for token in tokens):
        raise CLIError(
            "secondary structure must not be empty or contain only separators"
        )
    if any(token == "" for token in tokens):
        raise CLIError(
            "secondary structure contains an empty preset token; check commas "
            "and whitespace"
        )
    for index, token in enumerate(tokens):
        if token not in _PRESET_SET:
            raise CLIError(
                "invalid secondary structure token {!r} at position {}: must be "
                "one of 'l', 'a', 'b', 'la', 'lb'; explicit (phi, psi_im1) pairs "
                "are only accepted in a --spec file".format(token, index + 1)
            )
    if len(tokens) != n_residues:
        raise CLIError(
            "secondary structure has {} entries but the sequence has {} residue(s); "
            "provide one preset for all residues or one preset per input residue "
            "(e.g. 'a,b,l')".format(len(tokens), n_residues)
        )
    return tokens


# ---------------------------------------------------------------------------
# JSON job spec loading
# ---------------------------------------------------------------------------


def _json_object_no_duplicates(pairs: Sequence[Tuple[str, Any]]) -> Dict[str, Any]:
    result: Dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise _StrictJSONError("duplicate JSON key '{}'".format(key))
        result[key] = value
    return result


def _reject_json_constant(token: str) -> Any:
    raise _StrictJSONError(
        "non-finite JSON constant '{}' is not allowed".format(token)
    )


def _strict_json_float(text: str) -> float:
    value = float(text)
    if not math.isfinite(value):
        raise _StrictJSONError(
            "non-finite JSON number '{}' is not allowed".format(text)
        )
    return value


def _find_non_finite_json(value: Any) -> Optional[str]:
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    if isinstance(value, dict):
        for item in value.values():
            found = _find_non_finite_json(item)
            if found is not None:
                return found
    elif isinstance(value, list):
        for item in value:
            found = _find_non_finite_json(item)
            if found is not None:
                return found
    return None


def _is_non_finite_number(value: Any) -> bool:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    if isinstance(value, numbers.Integral):
        return False
    try:
        return not math.isfinite(float(value))
    except (TypeError, ValueError, OverflowError):
        return True


def _load_spec(path: str) -> Dict[str, Any]:
    if not path or not str(path).strip():
        raise CLIError("spec path must not be empty")
    if not os.path.exists(path):
        raise CLIError("spec file not found: '{}'".format(path))
    if not os.path.isfile(path):
        raise CLIError("spec path is not a regular file: '{}'".format(path))
    try:
        with open(path, "r", encoding="utf-8") as handle:
            data = json.load(
                handle,
                object_pairs_hook=_json_object_no_duplicates,
                parse_constant=_reject_json_constant,
                parse_float=_strict_json_float,
            )
    except json.JSONDecodeError as exc:
        raise CLIError("invalid JSON in spec file '{}': {}".format(path, exc)) from exc
    except UnicodeDecodeError as exc:
        raise CLIError("invalid UTF-8 in spec file '{}': {}".format(path, exc)) from exc
    except _StrictJSONError as exc:
        raise CLIError("invalid spec file '{}': {}".format(path, exc)) from exc
    except OSError as exc:
        raise CLIError("could not read spec file '{}': {}".format(path, exc)) from exc
    non_finite = _find_non_finite_json(data)
    if non_finite is not None:
        raise CLIError(
            "invalid spec file '{}': non-finite number '{}' is not allowed".format(
                path, non_finite
            )
        )
    if not isinstance(data, dict):
        raise CLIError("spec file '{}' must contain a JSON object".format(path))

    unknown = sorted(
        key for key in data.keys() if not isinstance(key, str) or key not in _SPEC_KEYS
    )
    if unknown:
        raise CLIError(
            "spec file '{}': unknown field(s): {}; allowed fields: {}".format(
                path,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(_SPEC_KEYS)),
            )
        )
    if "schema_version" not in data:
        raise CLIError(
            "spec file '{}': missing required field 'schema_version' (must be 1)".format(
                path
            )
        )
    version = data["schema_version"]
    if isinstance(version, bool) or not isinstance(version, int) or version != 1:
        raise CLIError(
            "spec file '{}': unsupported schema_version {!r}; expected 1".format(
                path, version
            )
        )
    if "residues" not in data:
        raise CLIError("spec file '{}': missing required field 'residues'".format(path))
    residues = data["residues"]
    if not isinstance(residues, (str, list)):
        raise CLIError(
            "spec file '{}': 'residues' must be a string or a list of residue "
            "tokens".format(path)
        )
    spec: Dict[str, Any] = {"schema_version": 1, "residues": residues}

    if "cap" in data:
        cap = data["cap"]
        if isinstance(cap, bool) or not isinstance(cap, int) or cap not in (0, 1, 2, 3):
            raise CLIError(
                "spec file '{}': 'cap' must be an integer in 0..3, got {!r}".format(
                    path, cap
                )
            )
        spec["cap"] = cap
    if "secondary_structure" in data:
        secondary = data["secondary_structure"]
        if not isinstance(secondary, (str, list)):
            raise CLIError(
                "spec file '{}': 'secondary_structure' must be a preset string or "
                "a list of preset strings and/or [phi, psi_im1] pairs".format(path)
            )
        if isinstance(secondary, list):
            for index, entry in enumerate(secondary):
                if isinstance(entry, (list, tuple)) and len(entry) == 2:
                    for slot, part in enumerate(entry):
                        if _is_non_finite_number(part):
                            raise CLIError(
                                "spec file '{}': 'secondary_structure[{}]' pair "
                                "value at slot {} must be finite".format(
                                    path, index, slot
                                )
                            )
        spec["secondary_structure"] = secondary
    if "residue_files" in data:
        residue_files = data["residue_files"]
        if not isinstance(residue_files, list) or not all(
            isinstance(item, str) and item.strip() for item in residue_files
        ):
            raise CLIError(
                "spec file '{}': 'residue_files' must be a list of non-empty file "
                "path strings".format(path)
            )
        spec["residue_files"] = list(residue_files)
    for field in ("output", "manifest"):
        if field in data:
            field_value = data[field]
            if not isinstance(field_value, str) or not field_value.strip():
                raise CLIError(
                    "spec file '{}': '{}' must be a non-empty string".format(
                        path, field
                    )
                )
            spec[field] = field_value
    if "validate" in data:
        validate_flag = data["validate"]
        if not isinstance(validate_flag, bool):
            raise CLIError(
                "spec file '{}': 'validate' must be true or false".format(path)
            )
        spec["validate"] = validate_flag
    return spec


def _resolve_build_inputs(args: argparse.Namespace) -> _BuildInputs:
    if args.spec is not None and args.sequence is not None:
        raise CLIError(
            "--spec and -s/--sequence cannot be used together; provide residues "
            "either in the spec file or on the command line"
        )
    spec = None
    if args.spec is not None:
        spec = _load_spec(args.spec)

    residues_from_spec = spec is not None
    if residues_from_spec:
        residues_value = spec["residues"]
    else:
        residues_value = args.sequence
    if residues_value is None:
        raise CLIError("no sequence specified; use -s/--sequence or --spec")

    output = args.output
    if output is None and spec is not None:
        output = spec.get("output")

    cap = args.cap
    if cap is None:
        cap = spec.get("cap", 0) if spec is not None else 0

    manifest_path = args.manifest
    if manifest_path is None and spec is not None:
        manifest_path = spec.get("manifest")

    ss_from_spec = spec is not None and "secondary_structure" in spec
    ss_spec = spec.get("secondary_structure") if ss_from_spec else None

    residue_files: List[str] = []
    if spec is not None:
        residue_files.extend(spec.get("residue_files", []))
    if args.residue_file:
        residue_files.extend(args.residue_file)
    residue_files = _dedupe_residue_paths(residue_files)

    spec_validate = spec.get("validate", True) if spec is not None else True
    validation_enabled = (not args.no_validate) and bool(spec_validate)

    return _BuildInputs(
        residues_value=residues_value,
        residues_from_spec=residues_from_spec,
        spec_path=args.spec,
        output=output,
        cap=cap,
        ss_cli=args.ss,
        ss_spec=ss_spec,
        ss_from_spec=ss_from_spec,
        manifest_path=manifest_path,
        residue_files=residue_files,
        validation_enabled=validation_enabled,
    )


# ---------------------------------------------------------------------------
# PDB header and manifest construction
# ---------------------------------------------------------------------------


def _wrap_user_record(
    label: str,
    content: str,
    break_delimiters: Sequence[str],
    width: int = 80,
) -> List[str]:
    if _CONTROL_CHARS_RE.search(content):
        raise CLIError(
            "refusing to write PDB USER {} record with embedded control "
            "characters".format(label)
        )
    prefix = "USER  {} : ".format(label)
    available = width - len(prefix)
    if available < 1:
        available = 1
    if len(content) <= available:
        return [prefix + content + "\n"]
    lines = []
    remaining = content
    while len(remaining) > available:
        window = remaining[:available]
        best = -1
        for delimiter in break_delimiters:
            index = window.rfind(delimiter)
            if index != -1:
                candidate = index + len(delimiter)
                if candidate > best:
                    best = candidate
        if best <= 0:
            best = available
        lines.append(prefix + remaining[:best] + "\n")
        remaining = remaining[best:]
    if remaining:
        lines.append(prefix + remaining + "\n")
    return lines


def _build_map_entries(token_infos: Sequence[_ResidueInfo], cap: int) -> List[str]:
    offset = 1 if cap in (1, 2) else 0
    entries = []
    for info in token_infos:
        if info.kind == "standard":
            continue
        position = offset + info.position + 1
        if info.kind == "alias":
            equivalent = info.equivalent_to or info.resolved_key
            entries.append(
                "{position}={token}({pdb},alias_of={equivalent})".format(
                    position=position,
                    token=info.input_key,
                    pdb=info.pdb_name,
                    equivalent=equivalent,
                )
            )
        else:
            method = info.method
            if method is None and info.kind == "custom":
                method = "custom"
            site_part = ",site={}".format(info.site) if info.site else ""
            entries.append(
                "{position}={token}({pdb},parent={parent},method={method}{site})".format(
                    position=position,
                    token=info.input_key,
                    pdb=info.pdb_name,
                    parent=info.parent,
                    method=method,
                    site=site_part,
                )
            )
    return entries


def _build_pdb_header(
    standard_only: bool,
    capped_sequence: Sequence[str],
    token_infos: Sequence[_ResidueInfo],
    cap: int,
) -> str:
    timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
    label_entries = [
        "{}{}".format(index + 1, key) for index, key in enumerate(capped_sequence)
    ]
    sequence_content = "-".join(label_entries)
    if _CONTROL_CHARS_RE.search(sequence_content):
        raise CLIError(
            "refusing to write PDB USER Sequence record with embedded control "
            "characters"
        )
    if standard_only:
        return (
            "USER  Sequence : {} \n".format(sequence_content)
            + "USER  generated at {} \n".format(timestamp)
        )

    lines = _wrap_user_record(
        "Residues", sequence_content, break_delimiters=("-",)
    )
    map_content = "; ".join(_build_map_entries(token_infos, cap))
    lines += _wrap_user_record(
        "Map", map_content, break_delimiters=("; ", ",")
    )
    lines.append("USER  generated at {} \n".format(timestamp))
    return "".join(lines)


def _manifest_residue_entry(info: _ResidueInfo) -> Dict[str, Any]:
    return {
        "position": info.position,
        "input_key": info.input_key,
        "resolved_key": info.resolved_key,
        "kind": info.kind,
        "pdb_name": info.pdb_name,
        "chirality": info.chirality,
        "parent": info.parent,
        "method": info.method,
        "site": info.site,
        "equivalent_to": info.equivalent_to,
        "provenance": _provenance_to_dict(info.provenance),
    }


def _build_manifest(
    parsed: _ParsedSequence,
    token_infos: Sequence[_ResidueInfo],
    inputs: _BuildInputs,
    ss_arg: Any,
    report: Any,
    catalog: Any,
) -> Dict[str, Any]:
    if report is not None:
        validation_payload = {
            "ok": bool(report.ok),
            "errors": len(report.errors),
            "warnings": len(report.warnings),
            "issues": [_issue_to_dict(issue) for issue in report.issues],
        }
    else:
        validation_payload = {
            "ok": None,
            "errors": 0,
            "warnings": 0,
            "issues": [],
        }
    try:
        catalog_payload = catalog.catalog_info()
    except Exception:
        catalog_payload = {}
    residues_payload = [
        _manifest_residue_entry(info) for info in token_infos
    ]
    return {
        "schema_version": 1,
        "tool_version": __version__,
        "input": parsed.input_value,
        "residues": residues_payload,
        "cap": inputs.cap,
        "secondary_structure": ss_arg,
        "output": inputs.output,
        "catalog": catalog_payload,
        "validation": validation_payload,
    }


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------


def _command_build(args: argparse.Namespace) -> int:
    inputs = _resolve_build_inputs(args)
    catalog = _load_catalog(inputs.residue_files)
    prefix = ""
    if inputs.residues_from_spec and inputs.spec_path:
        prefix = "spec file '{}': ".format(inputs.spec_path)
    parsed = _parse_sequence_value(inputs.residues_value, catalog, prefix=prefix)

    if inputs.ss_cli is not None:
        ss_arg = _parse_cli_ss(inputs.ss_cli, parsed.length)
    elif inputs.ss_from_spec:
        ss_arg = inputs.ss_spec
    else:
        ss_arg = "l"

    output = inputs.output
    if output is None:
        raise CLIError(
            "no output path specified; use -o/--output or set 'output' in the "
            "spec file"
        )
    if not str(output).strip():
        raise CLIError("output path must not be empty")
    manifest_path = inputs.manifest_path
    if manifest_path is not None and not str(manifest_path).strip():
        raise CLIError("manifest path must not be empty")
    inputs.output = output
    inputs.manifest_path = manifest_path
    _check_build_path_collisions(inputs)

    try:
        structure, capped_sequence = seq2pep(
            parsed.api_sequence, inputs.cap, ss_arg, catalog=catalog
        )
    except ValueError as exc:
        message = str(exc)
        if message.startswith("secondary_structure") or message.startswith(
            "ss must be"
        ):
            raise CLIError("invalid secondary_structure: {}".format(message)) from exc
        raise CLIError(message) from exc

    report = None
    if inputs.validation_enabled:
        try:
            report = validate_structure(
                structure, sequence=parsed.api_sequence, catalog=catalog
            )
        except ValueError as exc:
            raise CLIError("validation failed: {}".format(exc)) from exc
        if report.errors:
            print(report.summary(), file=sys.stderr)
            return 1
        if report.warnings:
            print(report.summary(), file=sys.stderr)

    token_infos = parsed.tokens
    if parsed.is_legacy and not token_infos:
        token_infos = _legacy_residue_infos(parsed.api_sequence, catalog, prefix)

    _ensure_parent_dir(inputs.output, "output")
    if inputs.manifest_path is not None:
        _ensure_parent_dir(inputs.manifest_path, "manifest")

    header = _build_pdb_header(
        parsed.standard_only, capped_sequence, token_infos, inputs.cap
    )
    pdb_text = header + _structure_to_pdb_text(structure)
    _write_text_atomic(inputs.output, pdb_text, what="output")

    if inputs.manifest_path is not None:
        manifest = _build_manifest(
            parsed, token_infos, inputs, ss_arg, report, catalog
        )
        manifest_text = (
            json.dumps(_json_safe(manifest), indent=2, allow_nan=False) + "\n"
        )
        _write_text_atomic(inputs.manifest_path, manifest_text, what="manifest")

    labels = "-".join(
        "{}{}".format(index + 1, key)
        for index, key in enumerate(capped_sequence)
    )
    print(
        " ==> Peptide {} has been generated and saved to {}. \n ==> May you good day !".format(
            labels, inputs.output
        )
    )
    return 0


def _modified_terminal_message(
    structure: Any, catalog: Any, chain_id: str
) -> Optional[str]:
    """Describe a refused append caused by a modified C-terminal residue."""
    try:
        chain = structure[0][chain_id]
    except (KeyError, IndexError, TypeError):
        return None
    if not getattr(chain, "child_list", None):
        return None
    residue = chain.child_list[-1]
    if residue.id[0] != " ":
        return None
    name = residue.get_resname().strip()
    spec = _call_or_none(catalog.spec_for_pdb_name, name)
    if spec is None:
        return None
    key = getattr(spec, "key", None) or name
    parent = getattr(spec, "parent", None)
    is_custom = isinstance(key, str) and key.startswith(_CUSTOM_PREFIX)
    if not is_custom and _call_or_none(catalog.is_custom_key, key):
        is_custom = True
    kind = "custom" if is_custom else "library"
    return (
        "cannot append to C-terminal modified residue {} ({} key {!r}, parent {}): "
        "only the 20 standard amino acids can be extended; replace the terminal "
        "residue with a standard amino acid or extend a chain ending in one"
    ).format(name, kind, key, parent if parent is not None else "unknown")


def _check_append_output_collisions(
    output: Any, residue_files: Optional[Sequence[str]]
) -> None:
    """Refuse append outputs that would overwrite a custom residue file."""
    if output is None or not str(output).strip():
        return
    output_id = _path_identity(output)
    for residue_path in _dedupe_strings(list(residue_files or [])):
        if not isinstance(residue_path, str) or not residue_path.strip():
            continue
        if output_id == _path_identity(residue_path):
            raise CLIError(
                "output path '{}' and --residue-file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    output, residue_path
                )
            )


def _command_append(args: argparse.Namespace) -> int:
    _check_append_output_collisions(args.output, args.residue_file)
    catalog = _load_catalog(args.residue_file)
    parsed = _parse_sequence_value(args.sequence, catalog)

    if args.ss is not None:
        ss_arg = _parse_cli_ss(args.ss, parsed.length)
    else:
        ss_arg = "l"

    structure = _parse_pdb_structure(args.input)
    try:
        append_residues(
            structure,
            parsed.api_sequence,
            secondary_structure=ss_arg,
            chain_id=args.chain,
            preserve_oxt=args.preserve_oxt,
            catalog=catalog,
        )
    except ValueError as exc:
        terminal_message = _modified_terminal_message(
            structure, catalog, args.chain
        )
        if terminal_message is not None:
            raise CLIError(terminal_message) from exc
        raise CLIError(str(exc)) from exc

    if args.validate:
        try:
            report = validate_structure(
                structure, catalog=catalog, chain_id=args.chain
            )
        except ValueError as exc:
            raise CLIError("validation failed: {}".format(exc)) from exc
        if report.errors:
            print(report.summary(), file=sys.stderr)
            return 1
        if report.warnings:
            print(report.summary(), file=sys.stderr)

    pdb_text = _structure_to_pdb_text(structure)
    _write_text_atomic(args.output, pdb_text, what="output")
    print(
        "Appended {} residue(s) -> {}".format(parsed.length, args.output)
    )
    return 0


def _command_validate(args: argparse.Namespace) -> int:
    catalog = _load_catalog(args.residue_file)
    seq_arg = None
    if args.sequence is not None:
        parsed = _parse_sequence_value(args.sequence, catalog)
        seq_arg = parsed.api_sequence
    structure = _parse_pdb_structure(args.input)
    try:
        report = validate_structure(
            structure,
            sequence=seq_arg,
            model_id=args.model,
            chain_id=args.chain,
            catalog=catalog,
        )
    except ValueError as exc:
        raise CLIError(str(exc)) from exc

    if args.json_output:
        payload = {
            "ok": bool(report.ok),
            "summary": _validation_summary_text(report),
            "errors": len(report.errors),
            "warnings": len(report.warnings),
            "issues": [_issue_to_dict(issue) for issue in report.issues],
        }
        print(json.dumps(_json_safe(payload), indent=2, allow_nan=False))
    else:
        print(_validation_summary_text(report))

    if report.errors:
        return 1
    if args.fail_on_warnings and report.warnings:
        return 1
    return 0


def _entry_is_custom(entry: Dict[str, Any]) -> bool:
    if entry.get("source") == "custom":
        return True
    key = entry.get("key")
    return isinstance(key, str) and key.startswith(_CUSTOM_PREFIX)


def _entry_search_text(entry: Dict[str, Any]) -> str:
    parts = []
    for field in ("key", "pdb_name", "parent", "method", "site"):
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


def _cell(value: Any) -> str:
    return _sanitize_display(value)


def _entry_mode_eq(entry: Dict[str, Any]) -> str:
    equivalent = entry.get("equivalent_to")
    if equivalent:
        return "alias->{}".format(equivalent)
    provenance = entry.get("provenance")
    mode = ""
    if isinstance(provenance, dict):
        mode = provenance.get("mode") or ""
    if _entry_is_custom(entry):
        if mode and mode not in ("user", "custom"):
            return str(mode)
        return "custom"
    return str(mode)


def _list_overview(catalog: Any, entries: Sequence[Dict[str, Any]]) -> str:
    info: Dict[str, Any] = {}
    try:
        info = catalog.catalog_info()
    except Exception:
        info = {}
    counts = info.get("builtin_counts") or {}
    builtin_entries = [entry for entry in entries if not _entry_is_custom(entry)]
    custom_entries = [entry for entry in entries if _entry_is_custom(entry)]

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
        _sanitize_display(parent) for parent in parents if str(parent).isupper()
    ]
    d_parents = [
        _sanitize_display(parent) for parent in parents if str(parent).islower()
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
    method_labels = [_sanitize_display(item) for item in methods]
    lines.append(
        "Methods ({}): {}".format(len(methods), ", ".join(method_labels))
    )

    alias_entries = [
        entry for entry in builtin_entries if entry.get("equivalent_to") is not None
    ]
    alias_text = "; ".join(
        "{} -> {}".format(
            _sanitize_display(entry.get("key")),
            _sanitize_display(entry.get("equivalent_to")),
        )
        for entry in alias_entries
    )
    lines.append("Aliases ({}): {}".format(len(alias_entries), alias_text))

    if custom_entries:
        custom_keys = [
            _sanitize_display(entry.get("key")) for entry in custom_entries
        ]
        lines.append(
            "Custom ({}): {}".format(len(custom_keys), ", ".join(custom_keys))
        )

    lines.append(
        "Hints: PCcli list --parent S | PCcli list --method phosphorylation | "
        "PCcli list --search acetylation | PCcli list --format json"
    )
    return "\n".join(lines)


def _list_table(matched: Sequence[Dict[str, Any]]) -> str:
    header = ["KEY", "PDB", "PARENT", "CHIRALITY", "METHOD", "SITE", "MODE/EQ"]
    rows = []
    for entry in matched:
        rows.append(
            [
                _cell(entry.get("key")),
                _cell(entry.get("pdb_name")),
                _cell(entry.get("parent")),
                _cell(entry.get("chirality")),
                _cell(entry.get("method")),
                _cell(entry.get("site")),
                _cell(_entry_mode_eq(entry)),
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


def _command_list(args: argparse.Namespace) -> int:
    if args.search is not None and not str(args.search).strip():
        raise CLIError("--search text must not be empty")
    catalog = _load_catalog(args.residue_file)
    entries = list(catalog.list_modified_residues())

    filtered = args.parent is not None or args.method is not None or args.search is not None
    matched = []
    for entry in entries:
        if args.parent is not None and entry.get("parent") != args.parent:
            continue
        if args.method is not None and entry.get("method") != args.method:
            continue
        if args.search is not None:
            if args.search.lower() not in _entry_search_text(entry):
                continue
        matched.append(entry)

    if args.format == "json":
        print(json.dumps(_json_safe(matched), indent=2, allow_nan=False))
        return 0

    if args.format == "csv":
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
            source = (
                "custom"
                if isinstance(key, str) and key.startswith(_CUSTOM_PREFIX)
                else "builtin"
            )
            writer.writerow(
                [
                    _cell(entry.get("key")),
                    _cell(entry.get("pdb_name")),
                    _cell(entry.get("parent")),
                    _cell(entry.get("chirality")),
                    _cell(entry.get("method")),
                    _cell(entry.get("site")),
                    _cell(entry.get("equivalent_to")),
                    source,
                    _cell(provenance_mode),
                ]
            )
        return 0

    if not filtered:
        print(_list_overview(catalog, entries))
        return 0
    if not matched:
        print("No matching residues.")
        return 0
    print(_list_table(matched))
    return 0


def _command_show(args: argparse.Namespace) -> int:
    key = args.key
    if not key or not str(key).strip():
        raise CLIError("residue key must not be empty")
    catalog = _load_catalog(args.residue_file)
    disp = _sanitize_display
    if key.startswith(_CCD_PREFIX):
        raise CLIError(
            "the CCD residue provider is not available in this version; use a "
            "built-in key or a custom residue defined with --residue-file"
        )
    if key.startswith(_CUSTOM_PREFIX) and len(key) == len(_CUSTOM_PREFIX):
        raise CLIError(
            "invalid residue key 'custom:': custom residue keys require an ID "
            "after 'custom:' (e.g. 'custom:MYRES')"
        )
    try:
        resolved_kind, value = catalog.resolve_key(key)
    except ValueError as exc:
        suggestions = _safe_suggestions(catalog, key)
        message = "unknown residue key {!r}".format(key)
        if suggestions:
            message += _format_suggestions(suggestions)
        else:
            detail = _catalog_error_detail(exc)
            if detail:
                message += ": {}".format(detail)
        if key.startswith(_CUSTOM_PREFIX):
            message += (
                " (custom residues must be defined in a file passed with "
                "--residue-file)"
            )
        raise CLIError(message) from exc

    meta_index = _metadata_index(catalog)
    is_custom = _is_custom_key(catalog, key)
    is_alias = _is_alias_key(catalog, key) and not is_custom

    if (
        resolved_kind == "standard"
        and not is_custom
        and not is_alias
        and (_ONE_LETTER_RE.match(key) or key in _CAPS)
    ):
        pdb_name = catalog.pdb_name_for_key(key)
        chirality = _call_or_none(catalog.chirality_for_key, key)
        payload = {
            "key": key,
            "kind": "standard",
            "pdb_name": pdb_name,
            "chirality": chirality,
        }
        if args.json_output:
            print(json.dumps(_json_safe(payload), indent=2, allow_nan=False))
            return 0
        lines = [
            "Key        : {}".format(disp(key)),
            "Type       : standard",
            "PDB name   : {}".format(disp(pdb_name)),
            "Chirality  : {}".format(
                disp(chirality) if chirality is not None else "none"
            ),
        ]
        print("\n".join(lines))
        return 0

    if is_alias:
        entry = meta_index.get(key, {})
        equivalent = _call_or_none(catalog.equivalent_standard_key, key)
        if equivalent is None:
            equivalent = entry.get("equivalent_to")
        if equivalent is None and resolved_kind == "standard" and isinstance(value, str):
            equivalent = value
        pdb_name = _call_or_none(catalog.pdb_name_for_key, key) or entry.get("pdb_name")
        chirality = _call_or_none(catalog.chirality_for_key, key)
        if chirality is None:
            chirality = entry.get("chirality")
        parent = entry.get("parent")
        method = entry.get("method")
        site = entry.get("site")
        provenance = _provenance_to_dict(entry.get("provenance"))
        standard_key = equivalent
        standard_pdb = (
            _call_or_none(catalog.pdb_name_for_key, standard_key)
            if standard_key is not None
            else None
        )
        standard_chirality = (
            _call_or_none(catalog.chirality_for_key, standard_key)
            if standard_key is not None
            else None
        )
        payload = {
            "key": key,
            "kind": "alias",
            "pdb_name": pdb_name,
            "chirality": chirality,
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
        if args.json_output:
            print(json.dumps(_json_safe(payload), indent=2, allow_nan=False))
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
            "Provenance : {}".format(_format_provenance(provenance)),
        ]
        print("\n".join(lines))
        return 0

    # Novel built-in product or custom residue: show the full ResidueSpec.
    spec = value if resolved_kind == "spec" else None
    if spec is None:
        spec = _call_or_none(catalog.get_residue_spec, key)
    if spec is None:
        if resolved_kind == "standard":
            # Defensive fallback for any standard key not caught above.
            pdb_name = catalog.pdb_name_for_key(key)
            chirality = _call_or_none(catalog.chirality_for_key, key)
            payload = {
                "key": key,
                "kind": "standard",
                "pdb_name": pdb_name,
                "chirality": chirality,
            }
            if args.json_output:
                print(json.dumps(_json_safe(payload), indent=2, allow_nan=False))
            else:
                print(
                    "\n".join(
                        [
                            "Key        : {}".format(disp(key)),
                            "Type       : standard",
                            "PDB name   : {}".format(disp(pdb_name)),
                            "Chirality  : {}".format(
                                disp(chirality)
                                if chirality is not None
                                else "none"
                            ),
                        ]
                    )
                )
            return 0
        raise CLIError("no residue specification is available for key {!r}".format(key))

    source = "custom" if is_custom else "builtin"
    kind_label = "custom" if is_custom else "library"
    method = spec.method
    if method is None and source == "custom":
        method = "custom"
    provenance = _provenance_to_dict(spec.provenance) or {}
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
        "pdb_name": spec.pdb_name,
        "parent": spec.parent,
        "chirality": spec.chirality,
        "method": method,
        "site": spec.site,
        "atoms": atoms_payload,
        "provenance": provenance,
        "equivalent_to": spec.equivalent_to,
    }
    if args.json_output:
        print(json.dumps(_json_safe(payload), indent=2, allow_nan=False))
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
        "Provenance : {}".format(_format_provenance(provenance)),
        "Backbone   : N, CA, C, O",
    ]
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


# ---------------------------------------------------------------------------
# Argument parsers and entry point
# ---------------------------------------------------------------------------


def _add_build_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-s",
        "--sequence",
        dest="sequence",
        default=None,
        metavar="SEQ",
        help=(
            "one-letter sequence (legacy) or comma/whitespace-separated residue "
            "tokens such as 'A,S:phosphorylation,K' or 'A,custom:MYRES,K'"
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="output",
        default=None,
        metavar="FILE",
        help="output PDB file (may also be supplied by --spec)",
    )
    parser.add_argument(
        "-cap",
        "--cap",
        dest="cap",
        type=int,
        choices=[0, 1, 2, 3],
        default=None,
        metavar="{0,1,2,3}",
        help=(
            "capping mode: 0 none, 1 ACE+NME, 2 ACE only, 3 NME only "
            "(default 0 unless supplied by --spec)"
        ),
    )
    parser.add_argument(
        "-ss",
        "--ss",
        "--secondary-structure",
        dest="ss",
        default=None,
        metavar="SS",
        help=(
            "secondary structure preset(s): one of l, a, b, la, lb, or one "
            "per input residue separated by commas/whitespace (e.g. 'a,b,l'); "
            "explicit (phi, psi) pairs are only accepted in a --spec file"
        ),
    )
    parser.add_argument(
        "--residue-file",
        dest="residue_file",
        action="append",
        default=None,
        metavar="FILE",
        help="JSON file defining custom residues (repeatable)",
    )
    parser.add_argument(
        "--spec",
        dest="spec",
        default=None,
        metavar="FILE",
        help="JSON job spec (schema_version 1)",
    )
    parser.add_argument(
        "--manifest",
        dest="manifest",
        default=None,
        metavar="FILE",
        help="write a JSON manifest describing the build",
    )
    parser.add_argument(
        "--no-validate",
        dest="no_validate",
        action="store_true",
        help="skip automatic structure validation before writing output",
    )


def _create_build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="PCcli",
        description=(
            "Build a peptide PDB file. This is also the default command when "
            "no subcommand is given, so legacy invocations such as "
            "'PCcli -s AKSK -o out.pdb' keep working."
        ),
    )
    _add_build_arguments(parser)
    return parser


def _add_append_parser(subparsers: Any) -> None:
    parser = subparsers.add_parser(
        "append",
        help="append residues to the C-terminus of an existing PDB chain",
        description=(
            "Append residues to the C-terminus of an existing PDB chain; the "
            "existing terminal residue must be a standard amino acid."
        ),
    )
    parser.add_argument(
        "-i", "--input", dest="input", required=True, metavar="PDB",
        help="existing PDB file to extend",
    )
    parser.add_argument(
        "-o", "--output", dest="output", required=True, metavar="FILE",
        help="output PDB file (may equal --input for an in-place update)",
    )
    parser.add_argument(
        "-s", "--sequence", dest="sequence", required=True, metavar="SEQ",
        help=(
            "legacy one-letter sequence or comma/whitespace-separated residue "
            "tokens to append"
        ),
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    parser.add_argument(
        "--chain", dest="chain", default="A", metavar="CHAIN",
        help="chain to extend (default A)",
    )
    oxt_group = parser.add_mutually_exclusive_group()
    oxt_group.add_argument(
        "--preserve-oxt", dest="preserve_oxt", action="store_true",
        help="re-add OXT to the new C-terminus when the old terminus had OXT (default)",
    )
    oxt_group.add_argument(
        "--no-preserve-oxt", dest="preserve_oxt", action="store_false",
        help="remove the old OXT and do not add one to the new terminus",
    )
    parser.set_defaults(preserve_oxt=True)
    parser.add_argument(
        "-ss", "--ss", "--secondary-structure", dest="ss", default=None,
        metavar="SS",
        help=(
            "secondary structure preset(s) for appended residues: one preset "
            "for all or one per appended residue (e.g. 'a,b')"
        ),
    )
    parser.add_argument(
        "--validate", dest="validate", action="store_true", default=False,
        help="validate the resulting structure before writing output",
    )


def _add_validate_parser(subparsers: Any) -> None:
    parser = subparsers.add_parser(
        "validate",
        help="check geometry and stereochemistry of a PDB structure",
        description=(
            "Validate backbone geometry, caps, chirality and clashes of a PDB "
            "file. Errors exit 1; warnings exit 0 unless --fail-on-warnings."
        ),
    )
    parser.add_argument("input", metavar="INPUT", help="PDB file to validate")
    parser.add_argument(
        "-s", "--sequence", dest="sequence", default=None, metavar="SEQ",
        help="expected uncapped sequence (legacy one-letter or token list)",
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    parser.add_argument(
        "--json", dest="json_output", action="store_true",
        help="print a machine-readable JSON report only",
    )
    parser.add_argument(
        "--fail-on-warnings", dest="fail_on_warnings", action="store_true",
        help="exit 1 when warnings are reported (errors always exit 1)",
    )
    parser.add_argument(
        "--chain", dest="chain", default="A", metavar="CHAIN",
        help="chain to validate (default A)",
    )
    parser.add_argument(
        "--model", dest="model", type=int, default=0, metavar="MODEL",
        help="model index to validate (default 0)",
    )


def _add_list_parser(subparsers: Any) -> None:
    parser = subparsers.add_parser(
        "list",
        help="list or search modified-residue library entries",
        description=(
            "List modified-residue library entries. With no filters a compact "
            "overview is shown; filters print a table, JSON or CSV."
        ),
    )
    parser.add_argument(
        "--parent", dest="parent", default=None, metavar="PARENT",
        help="filter by exact parent residue key (e.g. S or s)",
    )
    parser.add_argument(
        "--method", dest="method", default=None, metavar="METHOD",
        help="filter by exact modification method key",
    )
    parser.add_argument(
        "--search", dest="search", default=None, metavar="TEXT",
        help="case-insensitive substring search across key/PDB/parent/method/site/provenance",
    )
    parser.add_argument(
        "--format", dest="format", choices=["table", "json", "csv"], default="table",
        help="output format (default table)",
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )


def _add_show_parser(subparsers: Any) -> None:
    parser = subparsers.add_parser(
        "show",
        help="show details of one standard, library, alias or custom residue key",
        description="Show definition details for a single residue key.",
    )
    parser.add_argument("key", metavar="KEY", help="residue key to inspect")
    parser.add_argument(
        "--json", dest="json_output", action="store_true",
        help="print a machine-readable JSON object only",
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )


def _create_root_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="PCcli",
        description=(
            "PeptideConstructor command line interface: build, extend, validate "
            "and inspect (DL-)peptide structures and the modified-residue library."
        ),
        epilog=(
            "Legacy mode: when no subcommand is given, arguments are treated as "
            "the build command, e.g. 'PCcli -s AKSK -o out.pdb -ss a -cap 1'. "
            "Run 'PCcli COMMAND --help' for command-specific options."
        ),
    )
    parser.add_argument(
        "--version", action="version", version="PCcli {}".format(__version__)
    )
    subparsers = parser.add_subparsers(dest="command", metavar="COMMAND")
    build_parser = subparsers.add_parser(
        "build",
        help="build a peptide PDB from a sequence or JSON job spec",
        description="Build a peptide PDB file from a sequence or a JSON job spec.",
    )
    _add_build_arguments(build_parser)
    _add_append_parser(subparsers)
    _add_validate_parser(subparsers)
    _add_list_parser(subparsers)
    _add_show_parser(subparsers)
    return parser


_COMMAND_HANDLERS = {
    "build": _command_build,
    "append": _command_append,
    "validate": _command_validate,
    "list": _command_list,
    "show": _command_show,
}


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the PCcli command line interface and return an exit code."""
    arguments = list(sys.argv[1:]) if argv is None else list(argv)
    root_parser = _create_root_parser()

    if not arguments:
        root_parser.print_help()
        return 0
    first = arguments[0]
    if first in ("-h", "--help"):
        root_parser.print_help()
        return 0
    if first == "--version":
        print("PCcli {}".format(__version__))
        return 0

    is_subcommand = first in _SUBCOMMANDS
    parser = root_parser if is_subcommand else _create_build_parser()
    try:
        args = parser.parse_args(arguments)
    except SystemExit as exc:
        code = exc.code
        if code is None:
            return 0
        if isinstance(code, int):
            return code
        return 1

    try:
        if is_subcommand:
            handler = _COMMAND_HANDLERS[args.command]
        else:
            handler = _command_build
        return handler(args)
    except CLIError as exc:
        _print_error(str(exc))
        return 1
    except json.JSONDecodeError as exc:
        _print_error("invalid JSON: {}".format(exc))
        return 1
    except OSError as exc:
        _print_error(str(exc))
        return 1
    except ValueError as exc:
        _print_error(str(exc))
        return 1
    except Exception as exc:
        _print_error("{}: {}".format(type(exc).__name__, exc))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
