"""Shared CLI primitives: constants, errors, formatting, paths, and I/O.

This module centralises the pieces every command module needs so that the
command modules can stay focused on their own control flow.  It contains no
import-time data loading or filesystem side effects.
"""

from __future__ import annotations

import math
import numbers
import os
import re
import stat
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from .. import io as _io
from .. import validation as _validation
from ..constants import CAP_RESIDUES
from ..modifications import SECONDARY_STRUCTURE_NAMES

PRESETS = SECONDARY_STRUCTURE_NAMES
PRESET_SET = frozenset(PRESETS)
SUBCOMMANDS = ("build", "append", "validate", "list", "show")
SPEC_KEYS = frozenset(
    (
        "schema_version",
        "residues",
        "chains",
        "secondary_structure",
        "cap",
        "rotamers",
        "stereoisomers",
        "chemistry",
        "residue_files",
        "output",
        "manifest",
        "validate",
        "format",
        "ccd_cache",
        "ccd_offline",
        "models",
        "spacing",
        "layout",
    )
)
CHAIN_SPEC_KEYS = frozenset(
    (
        "chain_id",
        "residues",
        "secondary_structure",
        "cap",
        "rotamers",
        "stereoisomers",
        "offset",
    )
)
OUTPUT_FORMATS = ("pdb", "mmcif")
TERMINI = ("C", "N")
ROTAMER_KEY_RE = re.compile(r"^(?:0|[1-9][0-9]*)$")
TOKEN_SPLIT_RE = re.compile(r"[\s,]+")
ASCII_LETTERS_RE = re.compile(r"^[A-Za-z]+$")
ONE_LETTER_RE = re.compile(r"^[A-Za-z]$")
CAPS = CAP_RESIDUES
CUSTOM_PREFIX = "custom:"
CCD_PREFIX = "ccd:"
CONTROL_CHARS_RE = re.compile(r"[\x00-\x1f\x7f-\x9f\u2028\u2029]")


class CLIError(Exception):
    """Expected command-line error: printed as ``error: ...`` with exit code 1."""


class StrictJSONError(ValueError):
    """Strict JSON parse failure (duplicate key or non-finite number)."""


# ---------------------------------------------------------------------------
# Output, display, and error formatting
# ---------------------------------------------------------------------------


def print_error(message: str) -> None:
    """Print a command-line error to stderr."""
    print("error: {}".format(message), file=sys.stderr)


def sanitize_display(value: Any) -> str:
    """Replace control characters/line breaks so display output stays one line."""
    text = "" if value is None else str(value)
    return CONTROL_CHARS_RE.sub(" ", text)


def format_suggestions(suggestions: Sequence[str]) -> str:
    """Format catalog suggestions as a trailing ``did you mean`` clause."""
    if not suggestions:
        return ""
    text = "; did you mean '{}'?".format(suggestions[0])
    if len(suggestions) > 1:
        text += " (other close matches: {})".format(
            ", ".join("'{}'".format(item) for item in suggestions[1:])
        )
    return text


def strip_embedded_suggestions(message: str) -> str:
    """Remove a trailing 'Did you mean ...?' clause so we can format our own."""
    marker = message.lower().find("did you mean")
    if marker == -1:
        return message
    prefix = message[:marker].rstrip()
    if prefix.endswith("."):
        prefix = prefix[:-1]
    return prefix


def call_or_none(func: Any, *args: Any) -> Any:
    """Call a catalog accessor, returning ``None`` for unsupported lookups."""
    try:
        return func(*args)
    except (AttributeError, KeyError, TypeError, ValueError):
        return None


def provenance_to_dict(provenance: Any) -> Any:
    """Normalize provenance values to plain dictionaries when possible."""
    if provenance is None:
        return None
    if isinstance(provenance, dict):
        return dict(provenance)
    try:
        return dict(provenance)
    except (TypeError, ValueError):
        return provenance


def format_provenance(provenance: Any) -> str:
    """Format provenance metadata for single-line human display."""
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
        return sanitize_display(", ".join(parts) if parts else "none")
    return sanitize_display(provenance)


def json_safe(value: Any) -> Any:
    """Recursively make a value JSON-safe and finite (no NaN/Infinity)."""
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [json_safe(item) for item in value]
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


def issue_to_dict(issue: Any) -> Dict[str, Any]:
    """Convert a validation issue object to its JSON-friendly mapping."""
    return {
        "severity": issue.severity,
        "code": issue.code,
        "residue_id": issue.residue_id,
        "message": issue.message,
        "value": issue.value,
        "expected": issue.expected,
    }


def validation_summary_text(report: Any) -> str:
    """Return the human-readable validation summary, including the OK case."""
    if not report.issues:
        return "Validation OK: 0 errors, 0 warnings"
    return report.summary()


def validate_structure(*args: Any, **kwargs: Any) -> Any:
    """Delegate to :func:`validation.validate_structure`.

    Keeping a module-level hook allows test suites and embedders to patch
    either ``PeptideConstructor.PCcli.validate_structure`` or
    ``PeptideConstructor.validation.validate_structure``.
    """
    return _validation.validate_structure(*args, **kwargs)


def check_interchain_clashes(*args: Any, **kwargs: Any) -> Any:
    """Delegate to :func:`validation.check_interchain_clashes`.

    Like :func:`validate_structure`, this module-level hook keeps the
    ``PeptideConstructor.PCcli.check_interchain_clashes`` compatibility seam
    usable by tests and embedders.
    """
    return _validation.check_interchain_clashes(*args, **kwargs)


# ---------------------------------------------------------------------------
# Path helpers and atomic writes
# ---------------------------------------------------------------------------


def has_trailing_path_separator(path: Any) -> bool:
    """Return True when a path string ends with the platform separator."""
    text = str(path)
    separators = [os.sep]
    if os.altsep:
        separators.append(os.altsep)
    return any(text.endswith(separator) for separator in separators)


def default_output_mode() -> int:
    """Return the default file mode implied by the current umask."""
    current = os.umask(0)
    try:
        return 0o666 & ~current
    finally:
        os.umask(current)


def target_output_mode(target: Path) -> int:
    """Return the mode to use for an atomic write to ``target``."""
    try:
        info = os.lstat(str(target))
    except OSError:
        return default_output_mode()
    if stat.S_ISREG(info.st_mode):
        return stat.S_IMODE(info.st_mode)
    return default_output_mode()


def ensure_parent_dir(path: Any, what: str) -> None:
    """Validate that ``path`` names a writable location in an existing dir."""
    if path is None or not str(path).strip():
        raise CLIError("{} path must not be empty".format(what))
    if has_trailing_path_separator(path):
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


def path_identity(path: Any) -> str:
    """Return a normalized absolute path for collision comparisons."""
    return os.path.normcase(os.path.realpath(os.path.abspath(str(path))))


def dedupe_strings(items: Sequence[str]) -> List[str]:
    """Remove duplicate strings while preserving their first occurrence."""
    seen = set()
    result = []
    for item in items:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result


def dedupe_residue_paths(items: Sequence[str]) -> List[str]:
    """Dedupe residue files by normalized path identity, keeping first spelling."""
    seen = set()
    result = []
    for item in items:
        if isinstance(item, str) and item.strip():
            key = ("path", path_identity(item))
        else:
            key = ("raw", str(item))
        if key not in seen:
            seen.add(key)
            result.append(item)
    return result


def write_text_atomic(path: Any, content: str, what: str = "output") -> None:
    """Atomically write UTF-8 text to ``path``, preserving existing mode."""
    ensure_parent_dir(path, what)
    target = Path(str(path))
    # Policy: os.replace() replaces an existing symlink itself rather than
    # following it (path collision guards use realpath); a symlink target is
    # not treated as a regular file for mode preservation.
    mode = target_output_mode(target)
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
# Structure input/output helpers
# ---------------------------------------------------------------------------


def parse_structure_input(
    path: str,
    *,
    format_override: Optional[str] = None,
    hint: Optional[str] = None,
) -> Any:
    """Parse a PDB/mmCIF input file with a consistent CLI error surface."""
    if not path or not str(path).strip():
        raise CLIError("PDB input path must not be empty")
    try:
        canonical = _io.format_from_path(str(path), explicit=format_override)
    except ValueError as exc:
        message = str(exc)
        if hint:
            message += " ({})".format(hint)
        raise CLIError(message) from exc
    description = _io.structure_format_description(canonical)
    if not os.path.exists(path):
        raise CLIError("input {} file not found: '{}'".format(description, path))
    if not os.path.isfile(path):
        raise CLIError(
            "input {} path is not a regular file: '{}'".format(description, path)
        )
    try:
        return _io.parse_structure(str(path), format=canonical)
    except (OSError, ValueError) as exc:
        detail = exc.__cause__ if exc.__cause__ is not None else exc
        raise CLIError(
            "could not parse {} file '{}': {}".format(
                description, path, detail
            )
        ) from exc


def parse_pdb_structure(path: str) -> Any:
    """Compatibility alias for parsing a structure from a file path."""
    return parse_structure_input(path)


def serialize_structure(
    structure: Any,
    output_format: str,
    header_lines: Optional[Sequence[str]] = None,
) -> str:
    """Serialize a structure to PDB/mmCIF text or raise ``CLIError``."""
    try:
        return _io.structure_to_text(
            structure, output_format, header_lines=header_lines
        )
    except ValueError as exc:
        description = _io.structure_format_description(output_format)
        raise CLIError(
            "could not serialize {} output: {}".format(description, exc)
        ) from exc


def resolve_output_format(output: Any, explicit: Optional[str]) -> str:
    """Resolve the output format from an explicit option or file suffix."""
    if explicit is not None:
        return explicit
    suffix = os.path.splitext(str(output))[1].lower()
    if suffix in (".cif", ".mmcif"):
        return "mmcif"
    return "pdb"
