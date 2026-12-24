"""Strict JSON job spec, rotamers/stereoisomers and chemistry validation.

This module owns the schema_version 1 ``--spec`` document schema, strict JSON
parsing (duplicate keys and non-finite numbers rejected), and rotamers file
validation, stereoisomers file validation and the optional ``chemistry``
object.  Sequence/token parsing lives in :mod:`PeptideConstructor.cli.parse`.
"""

from __future__ import annotations

import json
import math
import numbers
import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

# Canonical fallback target for the is_finite_real_number compatibility seam.
from ..rotamers import is_finite_real_number
from ..chemistry import MAX_OPTIMIZATION_ITERATIONS
from ..io import MAX_COORDINATE_MAGNITUDE
from . import compat
from .common import (
    CHAIN_SPEC_KEYS,
    CLIError,
    OUTPUT_FORMATS,
    PRESET_SET,
    ROTAMER_KEY_RE,
    SPEC_KEYS,
    StrictJSONError,
)

_MAX_COORDINATE_TEXT = "{:.0f}".format(MAX_COORDINATE_MAGNITUDE)
_SS_ALLOWED_TEXT = "'l', 'a', 'b', 'la' or 'lb'"


# ---------------------------------------------------------------------------
# Strict JSON parsing
# ---------------------------------------------------------------------------


def json_object_no_duplicates(
    pairs: Sequence[Tuple[str, Any]]
) -> Dict[str, Any]:
    """JSON object hook that rejects duplicate keys."""
    result: Dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise StrictJSONError("duplicate JSON key '{}'".format(key))
        result[key] = value
    return result


def reject_json_constant(token: str) -> Any:
    """JSON constant hook rejecting NaN/Infinity tokens."""
    raise StrictJSONError(
        "non-finite JSON constant '{}' is not allowed".format(token)
    )


def strict_json_float(text: str) -> float:
    """JSON float hook rejecting non-finite numbers."""
    value = float(text)
    if not math.isfinite(value):
        raise StrictJSONError(
            "non-finite JSON number '{}' is not allowed".format(text)
        )
    return value


def find_non_finite_json(value: Any) -> Optional[str]:
    """Return the first non-finite float in nested JSON data, if any."""
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    if isinstance(value, dict):
        for item in value.values():
            found = find_non_finite_json(item)
            if found is not None:
                return found
    elif isinstance(value, list):
        for item in value:
            found = find_non_finite_json(item)
            if found is not None:
                return found
    return None


def is_non_finite_number(value: Any) -> bool:
    """Return True when ``value`` is a real number that is not finite."""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    if isinstance(value, numbers.Integral):
        return False
    try:
        return not math.isfinite(float(value))
    except (TypeError, ValueError, OverflowError):
        return True


def load_strict_json_document(path: str, what: str) -> Any:
    """Load a JSON document with duplicate keys and non-finite values rejected."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            data = json.load(
                handle,
                object_pairs_hook=json_object_no_duplicates,
                parse_constant=reject_json_constant,
                parse_float=strict_json_float,
            )
    except json.JSONDecodeError as exc:
        raise CLIError(
            "invalid JSON in {} '{}': {}".format(what, path, exc)
        ) from exc
    except UnicodeDecodeError as exc:
        raise CLIError(
            "invalid UTF-8 in {} '{}': {}".format(what, path, exc)
        ) from exc
    except StrictJSONError as exc:
        raise CLIError(
            "invalid {} '{}': {}".format(what, path, exc)
        ) from exc
    except OSError as exc:
        raise CLIError(
            "could not read {} '{}': {}".format(what, path, exc)
        ) from exc
    non_finite = find_non_finite_json(data)
    if non_finite is not None:
        raise CLIError(
            "invalid {} '{}': non-finite number '{}' is not allowed".format(
                what, path, non_finite
            )
        )
    return data


# ---------------------------------------------------------------------------
# Rotamers and job spec loading
# ---------------------------------------------------------------------------


def validate_rotamers_mapping_value(
    value: Any, label: str
) -> Dict[int, Tuple[float, ...]]:
    """Validate a JSON rotamers mapping into integer keys and float tuples."""
    if not isinstance(value, dict):
        raise CLIError(
            "{} must be a JSON object mapping residue index strings to "
            "lists of finite numbers".format(label)
        )
    normalized: Dict[int, Tuple[float, ...]] = {}
    for raw_key, raw_angles in value.items():
        if not isinstance(raw_key, str) or not ROTAMER_KEY_RE.fullmatch(raw_key):
            raise CLIError(
                "{} has invalid residue index key {!r}: keys must be "
                "canonical non-negative integer strings such as '0' or "
                "'2'".format(label, raw_key)
            )
        index = int(raw_key)
        if not isinstance(raw_angles, list):
            raise CLIError(
                "{0}[{1!r}] must be a list of finite numbers, got {2}".format(
                    label, raw_key, type(raw_angles).__name__
                )
            )
        angles: List[float] = []
        for angle_index, angle in enumerate(raw_angles):
            if isinstance(angle, bool) or not isinstance(angle, numbers.Real):
                raise CLIError(
                    "{}[{!r}][{}] must be a finite number, got {}".format(
                        label,
                        raw_key,
                        angle_index,
                        type(angle).__name__,
                    )
                )
            try:
                numeric = float(angle)
            except (TypeError, ValueError, OverflowError):
                raise CLIError(
                    "{}[{!r}][{}] must be a finite number".format(
                        label, raw_key, angle_index
                    )
                ) from None
            if not math.isfinite(numeric):
                raise CLIError(
                    "{}[{!r}][{}] must be a finite number".format(
                        label, raw_key, angle_index
                    )
                )
            angles.append(numeric)
        normalized[index] = tuple(angles)
    return normalized


def load_rotamers_file(path: str) -> Dict[int, Tuple[float, ...]]:
    """Load and validate a strict JSON rotamers file."""
    if not path or not str(path).strip():
        raise CLIError("rotamers file path must not be empty")
    if not os.path.exists(path):
        raise CLIError("rotamers file not found: '{}'".format(path))
    if not os.path.isfile(path):
        raise CLIError(
            "rotamers path is not a regular file: '{}'".format(path)
        )
    data = load_strict_json_document(path, "rotamers file")
    if not isinstance(data, dict):
        raise CLIError(
            "rotamers file '{}' must contain a JSON object".format(path)
        )
    try:
        return validate_rotamers_mapping_value(data, "rotamers")
    except CLIError as exc:
        raise CLIError(
            "invalid rotamers file '{}': {}".format(path, exc)
        ) from exc


def rotamers_to_manifest(
    rotamers: Optional[Dict[int, Sequence[float]]]
) -> Optional[Dict[str, List[float]]]:
    """Convert a parsed rotamers mapping to its manifest representation."""
    if rotamers is None:
        return None
    return {
        str(index): [float(angle) for angle in values]
        for index, values in sorted(rotamers.items())
    }


_STEREOISOMER_VARIANTS = ("default", "alternate")
_CHEMISTRY_FIELDS = (
    "add_hydrogens",
    "optimize",
    "force_field",
    "max_iters",
)
_FORCE_FIELDS = ("MMFF94", "UFF")


def validate_stereoisomers_mapping_value(
    value: Any, label: str
) -> Dict[int, str]:
    """Validate a JSON stereoisomers mapping into integer keys and variants."""
    if not isinstance(value, dict):
        raise CLIError(
            "{} must be a JSON object mapping residue index strings to "
            "'default' or 'alternate'".format(label)
        )
    normalized: Dict[int, str] = {}
    for raw_key, variant in value.items():
        if not isinstance(raw_key, str) or not ROTAMER_KEY_RE.fullmatch(
            raw_key
        ):
            raise CLIError(
                "{} has invalid residue index key {!r}: keys must be "
                "canonical non-negative integer strings such as '0' or "
                "'2'".format(label, raw_key)
            )
        index = int(raw_key)
        if (
            not isinstance(variant, str)
            or variant not in _STEREOISOMER_VARIANTS
        ):
            raise CLIError(
                "{0}[{1!r}] must be 'default' or 'alternate', got {2!r}".format(
                    label, raw_key, variant
                )
            )
        normalized[index] = variant
    return normalized


def load_stereoisomers_file(path: str) -> Dict[int, str]:
    """Load and validate a strict JSON stereoisomers file."""
    if not path or not str(path).strip():
        raise CLIError("stereoisomers file path must not be empty")
    if not os.path.exists(path):
        raise CLIError("stereoisomers file not found: '{}'".format(path))
    if not os.path.isfile(path):
        raise CLIError(
            "stereoisomers path is not a regular file: '{}'".format(path)
        )
    data = load_strict_json_document(path, "stereoisomers file")
    if not isinstance(data, dict):
        raise CLIError(
            "stereoisomers file '{}' must contain a JSON object".format(path)
        )
    try:
        return validate_stereoisomers_mapping_value(data, "stereoisomers")
    except CLIError as exc:
        raise CLIError(
            "invalid stereoisomers file '{}': {}".format(path, exc)
        ) from exc


def stereoisomers_to_manifest(
    stereoisomers: Optional[Dict[int, str]]
) -> Optional[Dict[str, str]]:
    """Convert a parsed stereoisomers mapping to its normalized manifest form."""
    if stereoisomers is None:
        return None
    return {
        str(index): stereoisomers[index]
        for index in sorted(stereoisomers)
    }


def validate_spec_chemistry(value: Any, path: str) -> Dict[str, Any]:
    """Validate the optional ``chemistry`` object of a job spec."""
    if not isinstance(value, dict):
        raise CLIError(
            "spec file '{}': 'chemistry' must be a JSON object with fields "
            "add_hydrogens, optimize, force_field and max_iters, got {}".format(
                path, type(value).__name__
            )
        )
    unknown = sorted(
        key for key in value.keys() if key not in _CHEMISTRY_FIELDS
    )
    if unknown:
        raise CLIError(
            "spec file '{}': 'chemistry' has unknown field(s): {}; allowed "
            "fields: {}".format(
                path,
                ", ".join(repr(key) for key in unknown),
                ", ".join(_CHEMISTRY_FIELDS),
            )
        )
    add_hydrogens = value.get("add_hydrogens", False)
    if not isinstance(add_hydrogens, bool):
        raise CLIError(
            "spec file '{}': 'chemistry.add_hydrogens' must be true or "
            "false, got {!r}".format(path, add_hydrogens)
        )
    optimize = value.get("optimize", False)
    if not isinstance(optimize, bool):
        raise CLIError(
            "spec file '{}': 'chemistry.optimize' must be true or false, "
            "got {!r}".format(path, optimize)
        )
    force_field = value.get("force_field", "MMFF94")
    if not isinstance(force_field, str):
        raise CLIError(
            "spec file '{}': 'chemistry.force_field' must be 'MMFF94' or "
            "'UFF', got {!r}".format(path, force_field)
        )
    normalized_force_field = force_field.strip().upper()
    if normalized_force_field not in _FORCE_FIELDS:
        raise CLIError(
            "spec file '{}': 'chemistry.force_field' must be 'MMFF94' or "
            "'UFF', got {!r}".format(path, force_field)
        )
    max_iters = value.get("max_iters", 200)
    if (
        isinstance(max_iters, bool)
        or not isinstance(max_iters, int)
        or max_iters < 1
        or max_iters > MAX_OPTIMIZATION_ITERATIONS
    ):
        raise CLIError(
            "spec file '{}': 'chemistry.max_iters' must be an integer >= 1 "
            "and <= {} (allowed range 1..{}), got {!r}".format(
                path,
                MAX_OPTIMIZATION_ITERATIONS,
                MAX_OPTIMIZATION_ITERATIONS,
                max_iters,
            )
        )
    if optimize and not add_hydrogens:
        raise CLIError(
            "spec file '{}': 'chemistry.optimize' requires "
            "'chemistry.add_hydrogens' to be true".format(path)
        )
    if "max_iters" in value and not optimize:
        raise CLIError(
            "spec file '{}': 'chemistry.max_iters' requires "
            "'chemistry.optimize' to be true".format(path)
        )
    return {
        "add_hydrogens": add_hydrogens,
        "optimize": optimize,
        "force_field": normalized_force_field,
        "max_iters": max_iters,
    }


def validate_spec_secondary_structure(
    secondary: Any, path: str, field_label: str
) -> None:
    """Validate the secondary_structure field of a job spec."""
    if not isinstance(secondary, (str, list)):
        raise CLIError(
            "spec file '{}': {} must be a preset string or a list of "
            "preset strings and/or [phi, psi_im1] pairs".format(
                path, field_label
            )
        )
    if isinstance(secondary, str):
        if secondary not in PRESET_SET:
            raise CLIError(
                "spec file '{}': invalid secondary_structure: {} must be "
                "one of {}, got {!r}".format(
                    path, field_label, _SS_ALLOWED_TEXT, secondary
                )
            )
        return
    base_label = field_label
    if (
        len(base_label) >= 2
        and base_label.startswith("'")
        and base_label.endswith("'")
    ):
        base_label = base_label[1:-1]
    for index, entry in enumerate(secondary):
        entry_label = "{}[{}]".format(base_label, index)
        if isinstance(entry, str):
            if entry not in PRESET_SET:
                raise CLIError(
                    "spec file '{}': invalid secondary_structure: {} must "
                    "be one of {}, got {!r}".format(
                        path, entry_label, _SS_ALLOWED_TEXT, entry
                    )
                )
            continue
        if isinstance(entry, (list, tuple)):
            if len(entry) != 2:
                raise CLIError(
                    "spec file '{}': invalid secondary_structure: {} must "
                    "be a [phi, psi_im1] pair of exactly two finite real "
                    "numbers, got length {}".format(
                        path, entry_label, len(entry)
                    )
                )
            for slot, part in enumerate(entry):
                is_finite = compat.call_legacy(
                    "is_finite_real_number",
                    globals(),
                    "is_finite_real_number",
                    part,
                )
                if not is_finite:
                    raise CLIError(
                        "spec file '{}': invalid secondary_structure: {} "
                        "pair value at slot {} must be a finite real number, "
                        "got {!r}".format(
                            path, entry_label, slot, part
                        )
                    )
            continue
        raise CLIError(
            "spec file '{}': invalid secondary_structure: {} must be a "
            "preset string or a [phi, psi_im1] pair of two finite real "
            "numbers, got {}".format(
                path, entry_label, type(entry).__name__
            )
        )


def validate_spec_chain_id(value: Any, path: str, index: int) -> str:
    """Validate one chain_id from a multi-chain job spec."""
    if not isinstance(value, str):
        raise CLIError(
            "spec file '{}': 'chains[{}]['chain_id']' must be a "
            "one-character string, got {}".format(
                path, index, type(value).__name__
            )
        )
    if (
        len(value) != 1
        or value.isspace()
        or not value.isprintable()
        or ord(value) > 127
    ):
        raise CLIError(
            "spec file '{}': 'chains[{}]['chain_id']' must be a single "
            "non-whitespace printable ASCII character, got {!r}".format(
                path, index, value
            )
        )
    return value


def validate_spec_offset(value: Any, path: str, index: int) -> List[float]:
    """Validate a chain ``offset`` field: three finite real numbers."""
    label = "chains[{}]['offset']".format(index)
    if not isinstance(value, list):
        raise CLIError(
            "spec file '{}': {} must be a list of 3 finite real numbers "
            "[dx, dy, dz], got {}".format(
                path, label, type(value).__name__
            )
        )
    if len(value) != 3:
        raise CLIError(
            "spec file '{}': {} must contain exactly 3 finite real numbers "
            "[dx, dy, dz], got length {}".format(path, label, len(value))
        )
    normalized: List[float] = []
    for axis, component in enumerate(value):
        is_finite = compat.call_legacy(
            "is_finite_real_number",
            globals(),
            "is_finite_real_number",
            component,
        )
        if not is_finite:
            raise CLIError(
                "spec file '{}': {}[{}] must be a finite real number, "
                "got {!r}".format(path, label, axis, component)
            )
        numeric = float(component)
        if abs(numeric) > MAX_COORDINATE_MAGNITUDE:
            raise CLIError(
                "spec file '{}': {}[{}] must be a finite real number with "
                "absolute value <= {}, got {!r}".format(
                    path, label, axis, _MAX_COORDINATE_TEXT, component
                )
            )
        normalized.append(numeric)
    return normalized


def load_spec(path: str) -> Dict[str, Any]:
    """Load and validate a schema_version 1 JSON job spec."""
    if not path or not str(path).strip():
        raise CLIError("spec path must not be empty")
    if not os.path.exists(path):
        raise CLIError("spec file not found: '{}'".format(path))
    if not os.path.isfile(path):
        raise CLIError("spec path is not a regular file: '{}'".format(path))
    data = load_strict_json_document(path, "spec file")
    if not isinstance(data, dict):
        raise CLIError("spec file '{}' must contain a JSON object".format(path))

    unknown = sorted(
        key for key in data.keys() if not isinstance(key, str) or key not in SPEC_KEYS
    )
    if unknown:
        raise CLIError(
            "spec file '{}': unknown field(s): {}; allowed fields: {}".format(
                path,
                ", ".join(repr(field) for field in unknown),
                ", ".join(sorted(SPEC_KEYS)),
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

    has_residues = "residues" in data
    has_chains = "chains" in data
    if has_residues and has_chains:
        raise CLIError(
            "spec file '{}': 'residues' and 'chains' are mutually exclusive; "
            "provide only one".format(path)
        )
    if not has_residues and not has_chains:
        raise CLIError(
            "spec file '{}': missing required field 'residues' (or 'chains' "
            "for multi-chain builds)".format(path)
        )

    spec: Dict[str, Any] = {"schema_version": 1}
    if has_chains:
        for field in (
            "secondary_structure",
            "cap",
            "rotamers",
            "stereoisomers",
        ):
            if field in data:
                raise CLIError(
                    "spec file '{}': '{}' cannot be combined with 'chains'; "
                    "set it inside each chain mapping".format(path, field)
                )
        chains_value = data["chains"]
        if not isinstance(chains_value, list) or not chains_value:
            raise CLIError(
                "spec file '{}': 'chains' must be a non-empty list of chain "
                "mappings".format(path)
            )
        chains: List[Dict[str, Any]] = []
        seen_ids: set = set()
        for index, entry in enumerate(chains_value):
            if not isinstance(entry, dict):
                raise CLIError(
                    "spec file '{}': 'chains[{}]' must be a JSON object "
                    "(mapping)".format(path, index)
                )
            chain_unknown = sorted(
                key
                for key in entry.keys()
                if not isinstance(key, str) or key not in CHAIN_SPEC_KEYS
            )
            if chain_unknown:
                raise CLIError(
                    "spec file '{}': 'chains[{}]' has unknown field(s): {}; "
                    "allowed fields: {}".format(
                        path,
                        index,
                        ", ".join(repr(key) for key in chain_unknown),
                        ", ".join(sorted(CHAIN_SPEC_KEYS)),
                    )
                )
            for required in ("chain_id", "residues"):
                if required not in entry:
                    raise CLIError(
                        "spec file '{}': 'chains[{}]' is missing required "
                        "field '{}'".format(path, index, required)
                    )
            chain_id = validate_spec_chain_id(
                entry["chain_id"], path, index
            )
            if chain_id in seen_ids:
                raise CLIError(
                    "spec file '{}': duplicate chain_id {!r} in 'chains' at "
                    "index {}".format(path, chain_id, index)
                )
            seen_ids.add(chain_id)
            chain_residues = entry["residues"]
            if not isinstance(chain_residues, (str, list)):
                raise CLIError(
                    "spec file '{}': 'chains[{}]['residues']' must be a "
                    "string or a list of residue tokens".format(path, index)
                )
            chain_spec: Dict[str, Any] = {
                "chain_id": chain_id,
                "residues": chain_residues,
            }
            if "secondary_structure" in entry:
                chain_secondary = entry["secondary_structure"]
                validate_spec_secondary_structure(
                    chain_secondary,
                    path,
                    "chains[{}]['secondary_structure']".format(index),
                )
                chain_spec["secondary_structure"] = chain_secondary
            if "cap" in entry:
                chain_cap = entry["cap"]
                if (
                    isinstance(chain_cap, bool)
                    or not isinstance(chain_cap, int)
                    or chain_cap not in (0, 1, 2, 3)
                ):
                    raise CLIError(
                        "spec file '{}': 'chains[{}]['cap']' must be an "
                        "integer in 0..3, got {!r}".format(
                            path, index, chain_cap
                        )
                    )
                chain_spec["cap"] = chain_cap
            if "rotamers" in entry:
                try:
                    chain_spec["rotamers"] = (
                        validate_rotamers_mapping_value(
                            entry["rotamers"],
                            "chains[{}]['rotamers']".format(index),
                        )
                    )
                except CLIError as exc:
                    raise CLIError(
                        "spec file '{}': {}".format(path, exc)
                    ) from exc
            if "stereoisomers" in entry:
                try:
                    chain_spec["stereoisomers"] = (
                        validate_stereoisomers_mapping_value(
                            entry["stereoisomers"],
                            "chains[{}]['stereoisomers']".format(index),
                        )
                    )
                except CLIError as exc:
                    raise CLIError(
                        "spec file '{}': {}".format(path, exc)
                    ) from exc
            if "offset" in entry:
                chain_spec["offset"] = validate_spec_offset(
                    entry["offset"], path, index
                )
            chains.append(chain_spec)
        spec["chains"] = chains
    else:
        residues = data["residues"]
        if not isinstance(residues, (str, list)):
            raise CLIError(
                "spec file '{}': 'residues' must be a string or a list of residue "
                "tokens".format(path)
            )
        spec["residues"] = residues
        if "cap" in data:
            cap = data["cap"]
            if (
                isinstance(cap, bool)
                or not isinstance(cap, int)
                or cap not in (0, 1, 2, 3)
            ):
                raise CLIError(
                    "spec file '{}': 'cap' must be an integer in 0..3, got {!r}".format(
                        path, cap
                    )
                )
            spec["cap"] = cap
        if "secondary_structure" in data:
            secondary = data["secondary_structure"]
            validate_spec_secondary_structure(
                secondary, path, "'secondary_structure'"
            )
            spec["secondary_structure"] = secondary
        if "rotamers" in data:
            try:
                spec["rotamers"] = validate_rotamers_mapping_value(
                    data["rotamers"], "rotamers"
                )
            except CLIError as exc:
                raise CLIError(
                    "spec file '{}': {}".format(path, exc)
                ) from exc
        if "stereoisomers" in data:
            try:
                spec["stereoisomers"] = (
                    validate_stereoisomers_mapping_value(
                        data["stereoisomers"], "stereoisomers"
                    )
                )
            except CLIError as exc:
                raise CLIError(
                    "spec file '{}': {}".format(path, exc)
                ) from exc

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
    if "format" in data:
        format_value = data["format"]
        if not isinstance(format_value, str) or format_value not in OUTPUT_FORMATS:
            raise CLIError(
                "spec file '{}': 'format' must be 'pdb' or 'mmcif', got {!r}".format(
                    path, format_value
                )
            )
        spec["format"] = format_value
    if "models" in data:
        models_value = data["models"]
        if (
            isinstance(models_value, bool)
            or not isinstance(models_value, int)
            or models_value < 1
        ):
            raise CLIError(
                "spec file '{}': 'models' must be an integer >= 1, got {!r}".format(
                    path, models_value
                )
            )
        spec["models"] = models_value
    if "spacing" in data:
        spacing_value = data["spacing"]
        spacing_is_finite = compat.call_legacy(
            "is_finite_real_number",
            globals(),
            "is_finite_real_number",
            spacing_value,
        )
        if (
            not spacing_is_finite
            or float(spacing_value) < 0.0
            or float(spacing_value) > MAX_COORDINATE_MAGNITUDE
        ):
            raise CLIError(
                "spec file '{}': 'spacing' must be a finite real number >= 0 "
                "and <= {}, got {!r}".format(
                    path, _MAX_COORDINATE_TEXT, spacing_value
                )
            )
        spec["spacing"] = float(spacing_value)
    if "layout" in data:
        layout_value = data["layout"]
        if not isinstance(layout_value, str):
            raise CLIError(
                "spec file '{}': 'layout' must be 'x' or 'origin', got "
                "{}".format(path, type(layout_value).__name__)
            )
        normalized_layout = layout_value.strip().lower()
        if normalized_layout not in ("x", "origin"):
            raise CLIError(
                "spec file '{}': 'layout' must be 'x' or 'origin', got "
                "{!r}".format(path, layout_value)
            )
        spec["layout"] = normalized_layout
    if "ccd_cache" in data:
        ccd_cache_value = data["ccd_cache"]
        if not isinstance(ccd_cache_value, str) or not ccd_cache_value.strip():
            raise CLIError(
                "spec file '{}': 'ccd_cache' must be a non-empty string".format(
                    path
                )
            )
        spec["ccd_cache"] = ccd_cache_value
    if "ccd_offline" in data:
        ccd_offline_value = data["ccd_offline"]
        if not isinstance(ccd_offline_value, bool):
            raise CLIError(
                "spec file '{}': 'ccd_offline' must be true or false".format(
                    path
                )
            )
        spec["ccd_offline"] = ccd_offline_value
    if "chemistry" in data:
        spec["chemistry"] = validate_spec_chemistry(
            data["chemistry"], path
        )
    return spec
