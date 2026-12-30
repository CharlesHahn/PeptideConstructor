"""Append, prepend, and insertion command for an existing PDB/mmCIF chain.

The command validates input/output collisions, parses the new residue tokens,
selects the requested model/chain, delegates terminal extension to
:func:`PeptideConstructor.append.append_residues` or internal insertion to
:func:`PeptideConstructor.append.insert_residues`, optionally validates the
result (sequence-aware when the final chain can be inferred), handles PDB
header preservation or regeneration, and writes the output atomically.
Header regeneration recognizes wrapped/backslash-continued generated ``USER``
records, strips continuation markers when reconstructing logical map entries
and decodes percent-encoded chain prefixes so alternate stereoisomer
annotations and ``alias_of`` entries survive repeated rewrites without stale
header growth.  Legacy raw single-character printable chain prefixes on
``Residues``/``Map`` entries are recognized too; a leading backslash is
disambiguated from the continuation marker statefully so a raw ``\\`` chain
ID keeps its stereo/alias annotation.  The original header style (plain
single-chain vs chain-prefixed) is preserved for single-chain ``chains``
specs.  Original alias entries are validated through the catalog and matched
by chain position, PDB name and chirality before being re-injected; stale,
invalid or unmatched alias annotations are normalized to the inferred
standard token (newly appended/inserted alias tokens are captured directly
by the CLI).  Unmarked hard-split legacy fragments (from headers written
before the backslash continuation wrapper existed) cannot be distinguished
from custom same-label lines and are preserved verbatim.  Without a valid
original ``Map`` ``alias_of`` entry (or a newly added CLI alias token), a
standard-equivalent alias cannot be recovered from the structure alone and
rewrite normalizes it to the inferred standard token.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import warnings
from typing import Any, Dict, Optional, Sequence

from .. import __version__
from .. import io as _io
# Canonical fallback targets for compat.call_legacy seams.
from ..api import validate_stereoisomers_mapping
from ..append import append_residues, insert_residues
from ..rotamers import validate_rotamer_mapping
from . import catalog as catalog_module
from . import common as common_module
from . import compat
from . import headers as headers_module
from . import parse as parse_module
from . import spec as spec_module
from .manifest import catalog_payload, validation_payload
from .common import (
    ASCII_LETTERS_RE,
    CAPS,
    CCD_PREFIX,
    CLIError,
    CUSTOM_PREFIX,
    call_or_none,
    dedupe_strings,
    ensure_parent_dir,
    path_identity,
    target_output_mode,
)


def _call_load_catalog(
    residue_files: Optional[Sequence[str]],
    *,
    ccd_cache: Optional[str],
    ccd_offline: bool,
) -> Any:
    return compat.call_legacy(
        "_load_catalog",
        vars(catalog_module),
        "load_catalog",
        residue_files,
        ccd_cache=ccd_cache,
        ccd_offline=ccd_offline,
    )


def _call_parse_sequence_value(value: Any, catalog: Any) -> Any:
    return compat.call_legacy(
        "_parse_sequence_value",
        vars(parse_module),
        "parse_sequence_value",
        value,
        catalog,
    )


def _call_parse_cli_ss(value: Optional[str], n_residues: int) -> Optional[Any]:
    return compat.call_legacy(
        "_parse_cli_ss",
        vars(parse_module),
        "parse_cli_ss",
        value,
        n_residues,
    )


def _call_load_rotamers_file(path: str) -> Dict[int, Any]:
    return compat.call_legacy(
        "_load_rotamers_file",
        vars(spec_module),
        "load_rotamers_file",
        path,
    )


def _call_load_stereoisomers_file(path: str) -> Dict[int, str]:
    return compat.call_legacy(
        "_load_stereoisomers_file",
        vars(spec_module),
        "load_stereoisomers_file",
        path,
    )


def _call_validate_stereoisomers_mapping(
    mapping: Any, sequence: Any, catalog: Any
) -> Any:
    return compat.call_legacy(
        "validate_stereoisomers_mapping",
        globals(),
        "validate_stereoisomers_mapping",
        mapping,
        sequence,
        catalog,
    )


def _call_validate_rotamer_mapping(
    rotamers_map: Any, sequence: Any, catalog: Any
) -> Any:
    return compat.call_legacy(
        "validate_rotamer_mapping",
        globals(),
        "validate_rotamer_mapping",
        rotamers_map,
        sequence,
        catalog,
    )


def _call_resolve_output_format(output: Any, explicit: Optional[str]) -> str:
    return compat.call_legacy(
        "_resolve_output_format",
        vars(common_module),
        "resolve_output_format",
        output,
        explicit,
    )


def _call_parse_structure_input(
    path: str,
    *,
    format_override: Optional[str] = None,
    hint: Optional[str] = None,
) -> Any:
    try:
        return compat.call_legacy(
            "_parse_structure_input",
            vars(common_module),
            "parse_structure_input",
            path,
            format_override=format_override,
            hint=hint,
        )
    except TypeError as exc:
        # Legacy compatibility seams may predate the format_override keyword.
        if "format_override" not in str(exc):
            raise
        return compat.call_legacy(
            "_parse_structure_input",
            vars(common_module),
            "parse_structure_input",
            path,
            hint=hint,
        )


def _call_append_residues(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "append_residues", globals(), "append_residues", *args, **kwargs
    )


def _call_insert_residues(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "insert_residues", globals(), "insert_residues", *args, **kwargs
    )


def _call_validate_structure(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "validate_structure",
        vars(common_module),
        "validate_structure",
        *args,
        **kwargs,
    )


def _call_serialize_structure(
    structure: Any,
    output_format: str,
    header_lines: Optional[Sequence[str]] = None,
) -> str:
    return compat.call_legacy(
        "_serialize_structure",
        vars(common_module),
        "serialize_structure",
        structure,
        output_format,
        header_lines=header_lines,
    )


def _call_write_text_atomic(
    path: Any, content: str, what: str = "output"
) -> None:
    compat.call_legacy(
        "_write_text_atomic",
        vars(common_module),
        "write_text_atomic",
        path,
        content,
        what=what,
    )


def _call_json_safe(value: Any) -> Any:
    return compat.call_legacy(
        "_json_safe", vars(common_module), "json_safe", value
    )


def _call_build_pdb_header(
    standard_only: bool,
    capped_sequence: Sequence[str],
    token_infos: Sequence[Any],
    cap: int,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> str:
    kwargs = {}
    if stereoisomers is not None:
        kwargs["stereoisomers"] = stereoisomers
    return compat.call_legacy(
        "_build_pdb_header",
        vars(headers_module),
        "build_pdb_header",
        standard_only,
        capped_sequence,
        token_infos,
        cap,
        **kwargs,
    )


def _call_build_multi_chain_pdb_header(
    chain_meta: Sequence[Dict[str, Any]], models: int
) -> str:
    return compat.call_legacy(
        "_build_multi_chain_pdb_header",
        vars(headers_module),
        "build_multi_chain_pdb_header",
        chain_meta,
        models,
    )


def modified_terminal_message(
    structure: Any,
    catalog: Any,
    chain_id: str,
    terminus: str = "C",
    model_id: int = 0,
) -> Optional[str]:
    """Describe a refused append caused by a modified terminal residue."""
    try:
        chain = structure[model_id][chain_id]
    except (KeyError, IndexError, TypeError):
        return None
    if not getattr(chain, "child_list", None):
        return None
    residue = (
        chain.child_list[0] if terminus == "N" else chain.child_list[-1]
    )
    if residue.id[0] != " ":
        return None
    name = residue.get_resname().strip()
    spec = call_or_none(catalog.spec_for_pdb_name, name)
    if spec is None:
        return None
    key = getattr(spec, "key", None) or name
    parent = getattr(spec, "parent", None)
    is_custom = isinstance(key, str) and key.startswith(CUSTOM_PREFIX)
    if not is_custom and call_or_none(catalog.is_custom_key, key):
        is_custom = True
    if isinstance(key, str) and key.startswith(CCD_PREFIX):
        kind = "CCD"
    else:
        kind = "custom" if is_custom else "library"
    if terminus == "N":
        return (
            "cannot prepend to N-terminal modified residue {} ({} key {!r}, "
            "parent {}): only the 20 standard amino acids can be extended; "
            "replace the terminal residue with a standard amino acid or "
            "extend a chain starting with one"
        ).format(name, kind, key, parent if parent is not None else "unknown")
    return (
        "cannot append to C-terminal modified residue {} ({} key {!r}, parent {}): "
        "only the 20 standard amino acids can be extended; replace the terminal "
        "residue with a standard amino acid or extend a chain ending in one"
    ).format(name, kind, key, parent if parent is not None else "unknown")


def check_append_output_collisions(
    output: Any,
    residue_files: Optional[Sequence[str]],
    rotamers_path: Optional[str] = None,
    stereoisomers_path: Optional[str] = None,
    manifest_path: Optional[str] = None,
    input_path: Optional[str] = None,
) -> None:
    """Refuse append outputs/manifests that would overwrite input files."""
    if output is None or not str(output).strip():
        return
    output_id = path_identity(output)
    for residue_path in dedupe_strings(list(residue_files or [])):
        if not isinstance(residue_path, str) or not residue_path.strip():
            continue
        if output_id == path_identity(residue_path):
            raise CLIError(
                "output path '{}' and --residue-file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    output, residue_path
                )
            )
    if (
        rotamers_path is not None
        and isinstance(rotamers_path, str)
        and rotamers_path.strip()
        and output_id == path_identity(rotamers_path)
    ):
        raise CLIError(
            "output path '{}' and --rotamers file '{}' refer to the same file "
            "(path collision); refusing to overwrite an input file".format(
                output, rotamers_path
                )
            )
    if (
        stereoisomers_path is not None
        and isinstance(stereoisomers_path, str)
        and stereoisomers_path.strip()
        and output_id == path_identity(stereoisomers_path)
    ):
        raise CLIError(
            "output path '{}' and --stereoisomers file '{}' refer to the same "
            "file (path collision); refusing to overwrite an input file".format(
                output, stereoisomers_path
            )
        )
    if manifest_path is None or not str(manifest_path).strip():
        return
    manifest_id = path_identity(manifest_path)
    if (
        input_path is not None
        and str(input_path).strip()
        and manifest_id == path_identity(input_path)
    ):
        raise CLIError(
            "manifest path '{}' and input file '{}' refer to the same file "
            "(path collision); refusing to overwrite an input file".format(
                manifest_path, input_path
            )
        )
    if output_id == manifest_id:
        raise CLIError(
            "output path '{}' and manifest path '{}' refer to the same file "
            "(path collision); choose different output and manifest paths".format(
                output, manifest_path
            )
        )
    for residue_path in dedupe_strings(list(residue_files or [])):
        if not isinstance(residue_path, str) or not residue_path.strip():
            continue
        if manifest_id == path_identity(residue_path):
            raise CLIError(
                "manifest path '{}' and --residue-file '{}' refer to the same "
                "file (path collision); refusing to overwrite an input file".format(
                    manifest_path, residue_path
                )
            )
    if (
        rotamers_path is not None
        and isinstance(rotamers_path, str)
        and rotamers_path.strip()
        and manifest_id == path_identity(rotamers_path)
    ):
        raise CLIError(
            "manifest path '{}' and --rotamers file '{}' refer to the same file "
            "(path collision); refusing to overwrite an input file".format(
                manifest_path, rotamers_path
            )
        )
    if (
        stereoisomers_path is not None
        and isinstance(stereoisomers_path, str)
        and stereoisomers_path.strip()
        and manifest_id == path_identity(stereoisomers_path)
    ):
        raise CLIError(
            "manifest path '{}' and --stereoisomers file '{}' refer to the same "
            "file (path collision); refusing to overwrite an input file".format(
                manifest_path, stereoisomers_path
            )
        )


def _reject_dash_paths(args: argparse.Namespace) -> None:
    """Reject ``-`` for path options without stdin/stdout semantics."""

    def reject(value: Any, what: str) -> None:
        if value is not None and str(value) == "-":
            raise CLIError(
                "{} '-' is not supported: provide a file path (stdin/stdout "
                "conventions are not implemented)".format(what)
            )

    reject(getattr(args, "input", None), "--input")
    reject(getattr(args, "output", None), "--output")
    reject(getattr(args, "manifest", None), "--manifest")
    residue_files = getattr(args, "residue_file", None) or []
    if isinstance(residue_files, (str, os.PathLike)):
        residue_files = [residue_files]
    for residue_path in residue_files:
        reject(residue_path, "--residue-file")
    reject(getattr(args, "rotamers", None), "--rotamers")
    reject(getattr(args, "stereoisomers", None), "--stereoisomers")
    reject(getattr(args, "ccd_cache", None), "--ccd-cache")


def _resolve_ccd_offline(args: argparse.Namespace) -> bool:
    if getattr(args, "ccd_online", None):
        return False
    return bool(getattr(args, "ccd_offline", None))


def _bare_sequence_note(raw: Any, parsed: Any, catalog: Any) -> Optional[str]:
    """Explain when a bare ``-s`` value was read as a legacy sequence."""
    if not isinstance(raw, str) or not getattr(parsed, "is_legacy", False):
        return None
    stripped = raw.strip()
    if not ASCII_LETTERS_RE.fullmatch(stripped):
        return None
    raw_upper = stripped.upper()
    if raw_upper not in CAPS:
        cached_ids = []
        provider = getattr(catalog, "ccd_provider", None)
        list_cached = getattr(provider, "list_cached_ids", None)
        if callable(list_cached):
            try:
                cached_ids = [
                    str(item).upper() for item in (list_cached() or [])
                ]
            except Exception:
                cached_ids = []
        if raw_upper not in cached_ids:
            return None
    labels = "-".join(
        "{}{}".format(index + 1, key)
        for index, key in enumerate(parsed.api_sequence)
    )
    return (
        "note: '-s {}' is interpreted as the legacy one-letter sequence {}; "
        "use ccd:{} if you meant a CCD component (caps are not added by append)"
    ).format(stripped, labels, raw_upper)


def _model_ids(structure: Any) -> Sequence[int]:
    try:
        return [model.id for model in structure.get_models()]
    except Exception:
        return []


def _resolve_chain_and_id(
    structure: Any,
    chain_id: Optional[str],
    model_id: int,
    *,
    quiet: bool = False,
) -> Any:
    try:
        model = structure[model_id]
    except (KeyError, IndexError, TypeError):
        available_models = list(_model_ids(structure))
        raise CLIError(
            "Model {} not found in the structure (available models: {})".format(
                model_id, available_models
            )
        ) from None
    available_chains = [chain.id for chain in model.get_chains()]
    if chain_id is not None:
        try:
            return model[chain_id], chain_id
        except KeyError:
            raise CLIError(
                "Chain {!r} not found in model {} (available chains: {})".format(
                    chain_id, model_id, available_chains
                )
            ) from None
    if len(available_chains) == 1:
        selected = available_chains[0]
        return model[selected], selected
    if "A" in available_chains:
        selected = "A"
        if not quiet:
            print(
                "note: structure has {} chains ({}); using chain 'A' in model "
                "{} (use --chain ID to select another)".format(
                    len(available_chains),
                    ", ".join(str(item) for item in available_chains),
                    model_id,
                ),
                file=sys.stderr,
            )
        return model[selected], selected
    raise CLIError(
        "Chain 'A' not found in model {} (available chains: {}); use --chain ID".format(
            model_id, available_chains
        )
    )


def _resolve_model_chain(
    structure: Any, chain_id: str, model_id: int
) -> Any:
    chain, _resolved = _resolve_chain_and_id(
        structure, chain_id, model_id, quiet=True
    )
    return chain


def _write_text_atomic_pair(
    output_path: Any,
    output_content: str,
    manifest_path: Any,
    manifest_content: str,
) -> None:
    """Prepare output and manifest temp files before replacing either target."""
    output_target = Path(str(output_path))
    manifest_target = Path(str(manifest_path))
    ensure_parent_dir(output_path, "output")
    ensure_parent_dir(manifest_path, "manifest")
    prepared = []
    try:
        for target, original_path, content, what in (
            (output_target, output_path, output_content, "output"),
            (manifest_target, manifest_path, manifest_content, "manifest"),
        ):
            mode = target_output_mode(target)
            try:
                fd, temp_name = tempfile.mkstemp(
                    prefix="." + target.name + ".",
                    suffix=".tmp",
                    dir=str(target.parent),
                )
            except OSError as exc:
                raise CLIError(
                    "could not write {} file '{}': {}".format(
                        what, original_path, exc
                    )
                ) from exc
            prepared.append((temp_name, what, original_path))
            try:
                with os.fdopen(
                    fd, "w", encoding="utf-8", newline="\n"
                ) as handle:
                    handle.write(content)
                os.chmod(temp_name, mode)
            except OSError as exc:
                raise CLIError(
                    "could not write {} file '{}': {}".format(
                        what, original_path, exc
                    )
                ) from exc
        output_temp = prepared[0][0]
        manifest_temp = prepared[1][0]
        try:
            os.replace(output_temp, str(output_target))
        except OSError as exc:
            raise CLIError(
                "could not write output file '{}': {}".format(
                    output_path, exc
                )
            ) from exc
        prepared[0] = (None, "output", output_path)
        try:
            os.replace(manifest_temp, str(manifest_target))
        except OSError as exc:
            raise CLIError(
                "could not write manifest file '{}': {}".format(
                    manifest_path, exc
                )
            ) from exc
        prepared[1] = (None, "manifest", manifest_path)
    finally:
        for temp_name, _what, _original_path in prepared:
            if temp_name is not None:
                try:
                    os.unlink(temp_name)
                except OSError:
                    pass


def _format_bool(value: bool) -> str:
    return "true" if value else "false"


def _sequence_labels(parsed: Any) -> str:
    return "-".join(str(token) for token in parsed.api_sequence)


def _validation_status_text(report: Any, in_place: bool) -> str:
    if report is None:
        status = "skipped"
    else:
        status = "{} error(s), {} warning(s)".format(
            len(report.errors), len(report.warnings)
        )
    if in_place:
        status += ", in place"
    return status


def _format_success_message(
    *,
    action: str,
    parsed: Any,
    chain_id: str,
    model_id: int,
    output: Any,
    report: Any,
    in_place: bool,
    insert_after: Optional[int],
) -> str:
    status = _validation_status_text(report, in_place)
    if action == "insert":
        return (
            "Inserted {} residue(s) after residue {} of chain {} (model {}) "
            "-> {} (validation: {})"
        ).format(
            parsed.length,
            insert_after,
            chain_id,
            model_id,
            output,
            status,
        )
    if action == "prepend":
        return (
            "Prepended {} residue(s) to N-terminus of chain {} (model {}) "
            "-> {} (validation: {})"
        ).format(parsed.length, chain_id, model_id, output, status)
    return (
        "Appended {} residue(s) to chain {} (model {}) -> {} "
        "(validation: {})"
    ).format(parsed.length, chain_id, model_id, output, status)


def _format_verbose_config(
    *,
    action: str,
    chain_id: str,
    model_id: int,
    output_format: str,
    validate_enabled: bool,
    header_mode: str,
    in_place: bool,
    output: Any,
    manifest_path: Optional[str],
    preserve_oxt: bool,
    insert_after: Optional[int],
    dry_run: bool,
) -> str:
    return (
        "verbose: append action={} chain={} model={} format={} validate={} "
        "header={} in_place={} output={} manifest={} preserve_oxt={} "
        "insert_after={} dry_run={}"
    ).format(
        action,
        chain_id,
        model_id,
        output_format,
        "on" if validate_enabled else "off",
        header_mode,
        _format_bool(in_place),
        output,
        manifest_path if manifest_path is not None else "none",
        _format_bool(preserve_oxt),
        "none" if insert_after is None else insert_after,
        _format_bool(dry_run),
    )


def _format_dry_run_plan(
    *,
    action: str,
    input_path: Any,
    output_path: Any,
    output_format: str,
    manifest_path: Optional[str],
    model_id: int,
    chain_id: str,
    parsed: Any,
    insert_after: Optional[int],
    preserve_oxt: bool,
    header_mode: str,
    validate_enabled: bool,
    in_place: bool,
) -> str:
    lines = [
        "Dry run: {}".format(action),
        "  action: {}".format(action),
        "  input: {}".format(input_path),
        "  output: {} ({})".format(output_path, output_format),
        "  manifest: {}".format(
            manifest_path if manifest_path is not None else "none"
        ),
        "  model: {}".format(model_id),
        "  chain: {}".format(chain_id),
        "  sequence: {} ({} residue(s))".format(
            _sequence_labels(parsed), parsed.length
        ),
        "  insert_after: {}".format(
            "none" if insert_after is None else insert_after
        ),
        "  preserve_oxt: {}".format(_format_bool(preserve_oxt)),
        "  header_mode: {}".format(header_mode),
        "  validate: {}".format("on" if validate_enabled else "off"),
        "  in_place: {}".format(_format_bool(in_place)),
    ]
    return "\n".join(lines)


def build_append_manifest(
    *,
    action: str,
    input_path: Any,
    output_path: Any,
    output_format: str,
    model_id: int,
    chain_id: str,
    parsed: Any,
    input_sequence: Any,
    insert_after: Optional[int],
    terminus: Optional[str],
    preserve_oxt: bool,
    header_mode: str,
    in_place: bool,
    catalog: Any,
    report: Any,
) -> Dict[str, Any]:
    """Build the JSON-serializable manifest payload for ``append``."""
    return {
        "schema_version": 1,
        "tool_version": __version__,
        "command": "append",
        "action": action,
        "input": str(input_path),
        "output": str(output_path),
        "format": output_format,
        "model_id": int(model_id),
        "chain_id": chain_id,
        "sequence": [str(token) for token in parsed.api_sequence],
        "input_sequence": str(input_sequence),
        "residue_count": int(parsed.length),
        "insert_after": insert_after,
        "terminus": None if action == "insert" else terminus,
        "preserve_oxt": bool(preserve_oxt),
        "header_mode": header_mode,
        "in_place": bool(in_place),
        "catalog": catalog_payload(catalog),
        "validation": (
            None if report is None else validation_payload(report)
        ),
    }


def _resolve_insert_position(
    chain: Any,
    chain_id: str,
    model_id: int,
    resnum: int,
) -> int:
    """Map ``--insert-after RESNUM`` to the 0-based internal insertion position."""
    matches = [
        (index, residue)
        for index, residue in enumerate(chain.child_list)
        if residue.id[1] == resnum
    ]
    if not matches:
        available_numbers = []
        for residue in chain.child_list:
            try:
                number = residue.id[1]
            except (IndexError, TypeError):
                continue
            if number not in available_numbers:
                available_numbers.append(number)
        raise CLIError(
            "cannot insert after residue {}: residue number {} was not found "
            "in chain {!r} (model {}; available residue numbers: {})".format(
                resnum,
                resnum,
                chain_id,
                model_id,
                ", ".join(str(number) for number in available_numbers)
                or "none",
            )
        )
    if len(matches) > 1:
        details = ", ".join(
            "{} (insertion code {!r})".format(residue.id[1], residue.id[2])
            for _index, residue in matches
        )
        raise CLIError(
            "cannot insert after residue {}: residue number {} is ambiguous "
            "in chain {!r} (model {}) because multiple residues share it: {}; "
            "choose a unique residue number".format(
                resnum, resnum, chain_id, model_id, details
            )
        )
    index, anchor = matches[0]
    anchor_id = anchor.get_id()
    anchor_name = anchor.get_resname().strip()
    if anchor_id[0] != " ":
        raise CLIError(
            "cannot insert after hetero residue {} {!r} (residue number {}, "
            "chain {!r}, model {}): only standard amino acid anchors are "
            "supported".format(
                anchor_name, anchor_id, resnum, chain_id, model_id
            )
        )
    if anchor_name in CAPS:
        raise CLIError(
            "cannot insert after terminal cap {} (residue number {}, chain "
            "{!r}, model {}): only standard amino acid anchors are "
            "supported".format(anchor_name, resnum, chain_id, model_id)
        )
    if index >= len(chain.child_list) - 1:
        raise CLIError(
            "cannot insert after residue {}: it is the C-terminal residue of "
            "chain {!r} (model {}); insertion is strictly internal between "
            "residues (use append with --terminus C to extend the C "
            "terminus)".format(resnum, chain_id, model_id)
        )
    return index + 1


def _read_header_lines(path: Any) -> Sequence[str]:
    try:
        return _io.read_pdb_header_lines(path)
    except (OSError, ValueError) as exc:
        raise CLIError(
            "could not read input header lines: {}".format(exc)
        ) from exc


_USER_MAP_PREFIX = "USER  Map : "
_ENCODED_CHAIN_PATTERN = r"(?:[A-Za-z0-9_-]|%[0-9A-F]{2})+"
_CHAIN_PREFIX_PATTERN = r"(?:(?:[A-Za-z0-9_-]|%[0-9A-F]{2})+|[!-~])"
_MAP_ENTRY_START_RE = re.compile(
    r"^(?:" + _CHAIN_PREFIX_PATTERN + r":)?\d+="
)
_CHAIN_PREFIXED_RESIDUES_ENTRY_RE = re.compile(
    r"^(?:" + _CHAIN_PREFIX_PATTERN + r")=\d+"
)
_CHAIN_PREFIXED_MAP_ENTRY_RE = re.compile(
    r"^(?:" + _CHAIN_PREFIX_PATTERN + r"):\d+="
)
_MAP_MARKED_ENTRY_RE = re.compile(
    r"^(?:(?P<chain>" + _CHAIN_PREFIX_PATTERN + r"):)?"
    r"(?P<position>\d+)=(?P<token>[^(),]+)\((?P<pdb>[A-Za-z0-9]{3}),"
)
_MAP_ALIAS_ENTRY_RE = re.compile(
    r"^(?:(?P<chain>" + _CHAIN_PREFIX_PATTERN + r"):)?"
    r"(?P<position>\d+)=(?P<token>[^(),]+)"
    r"\((?P<pdb>[A-Za-z0-9]{3}),alias_of=(?P<alias_of>[^(),]+)\)$"
)


def _strip_header_continuation_markers(body: str) -> str:
    """Strip leading/trailing backslash continuation markers from a record."""
    if body.startswith("\\"):
        body = body[1:]
    if body.endswith("\\"):
        body = body[:-1]
    return body


def _original_header_map_records(original_lines: Sequence[str]):
    """Reconstruct logical ``Map`` records across wrapped/continued lines.

    Wrapped continuation lines start with a field name (``parent=``,
    ``method=``, ``site=``, ``stereoisomer=`` or ``alias_of=``) or with a new
    entry start; overlong tokens/fields use the reserved backslash marker.
    A leading ``\\`` is treated as the continuation marker only when the
    preceding logical ``Map`` line ended with ``\\`` or the content is not a
    legacy raw ``\\`` chain entry start, so legacy raw single-character
    punctuation chain prefixes (including ``\\``) are reconstructed intact.
    """
    record_list = []
    pending = None
    continued = False
    for line in original_lines or []:
        if not isinstance(line, str):
            continue
        text = line.rstrip("\r\n")
        if not text.startswith(_USER_MAP_PREFIX):
            continue
        if not headers_module.is_generated_user_line(text):
            continue
        content = text[len(_USER_MAP_PREFIX):]
        if not content:
            continue
        ends_open = content.endswith("\\")
        if content.startswith("\\") and (
            continued or _MAP_ENTRY_START_RE.match(content) is None
        ):
            chunk = content[1:]
            if chunk.endswith("\\"):
                chunk = chunk[:-1]
            if pending is None:
                pending = chunk
            else:
                pending += chunk
            continued = ends_open
            continue
        chunk = content[:-1] if ends_open else content
        if _MAP_ENTRY_START_RE.match(chunk):
            if pending is not None:
                record_list.append(pending)
            pending = chunk
        elif pending is None:
            pending = chunk
        else:
            pending += chunk
        continued = ends_open
    if pending is not None:
        record_list.append(pending)
    return record_list


def _decode_header_chain(encoded_chain: str) -> Optional[str]:
    if re.fullmatch(_ENCODED_CHAIN_PATTERN, encoded_chain):
        try:
            return headers_module.decode_chain_id(encoded_chain)
        except ValueError:
            return None
    # Legacy raw single-character chain prefix from headers written before
    # percent encoding was introduced.
    return encoded_chain


def _original_header_alternate_positions(
    original_lines: Sequence[str], chain_id: str
):
    """Return ``(1-based chain position, residue name)`` pairs marked alternate.

    Map records are reconstructed across wrapped lines: leading/trailing
    backslash continuation markers are stripped before chunks are joined, and
    new entries are detected only on lines that begin a new generated entry
    rather than continuing a wrapped field or overlong token.  Percent-encoded
    chain prefixes are decoded and compared with the raw ``chain_id``; legacy
    raw single-character printable chain prefixes (including a leading ``\\``
    disambiguated from the continuation marker by state) are compared raw.
    """
    marked = []
    for record in _original_header_map_records(original_lines):
        for entry in record.split("; "):
            entry = entry.strip()
            if ",stereoisomer=alternate)" not in entry:
                continue
            match = _MAP_MARKED_ENTRY_RE.match(entry)
            if match is None:
                continue
            encoded_chain = match.group("chain")
            raw_position = match.group("position")
            pdb_name = match.group("pdb")
            if encoded_chain is not None:
                decoded_chain = _decode_header_chain(encoded_chain)
                if decoded_chain is None or decoded_chain != chain_id:
                    continue
            marked.append((int(raw_position), pdb_name.upper()))
    return marked


def _original_header_alias_entries(
    original_lines: Sequence[str], chain_id: str
):
    """Return original ``Map`` alias entries for one chain.

    Each returned item is ``(1-based chain position, token, pdb_name,
    alias_of)`` parsed from wrapped/continued map records.  Encoded chain
    prefixes are decoded; legacy raw single-character printable chain
    prefixes (including ``\\``) are compared raw.  Malformed entries are
    ignored by this parser; callers validate tokens against the catalog.
    """
    entries = []
    for record in _original_header_map_records(original_lines):
        for entry in record.split("; "):
            entry = entry.strip()
            if "alias_of=" not in entry:
                continue
            match = _MAP_ALIAS_ENTRY_RE.match(entry)
            if match is None:
                continue
            encoded_chain = match.group("chain")
            if encoded_chain is not None:
                decoded_chain = _decode_header_chain(encoded_chain)
                if decoded_chain is None or decoded_chain != chain_id:
                    continue
            entries.append(
                (
                    int(match.group("position")),
                    match.group("token"),
                    match.group("pdb").upper(),
                    match.group("alias_of"),
                )
            )
    return entries


def _validated_alias_entry_info(
    token: str,
    header_pdb: str,
    header_alias_of: str,
    catalog: Any,
):
    """Validate an original ``alias_of`` token; return its ``ResidueInfo``.

    Invalid/stale header annotations return ``None`` so rewriting falls back
    to the inferred standard token.  Built-in library data load errors are
    propagated rather than swallowed.
    """
    try:
        parsed = _call_parse_sequence_value(token, catalog)
    except CLIError as exc:
        if _io._is_library_data_error(exc):
            cause = exc.__cause__
            if cause is not None:
                raise cause from exc
            raise
        return None
    except FileNotFoundError:
        raise
    except (OSError, ValueError) as exc:
        if _io._is_library_data_error(exc):
            raise
        return None
    if len(parsed.tokens) != 1:
        return None
    info = parsed.tokens[0]
    if info.kind != "alias":
        return None
    equivalent = info.equivalent_to or info.resolved_key
    if not isinstance(equivalent, str) or not equivalent:
        return None
    pdb_name = getattr(info, "pdb_name", None)
    if not isinstance(pdb_name, str) or not pdb_name:
        return None
    if header_pdb.upper() != pdb_name.upper():
        return None
    if header_alias_of != equivalent:
        return None
    return info


def _current_non_cap_positions(chain: Any):
    mapping: Dict[int, int] = {}
    residues = []
    for residue in chain.child_list:
        try:
            name = residue.get_resname().strip()
        except AttributeError:
            continue
        if name in CAPS:
            continue
        mapping[id(residue)] = len(residues)
        residues.append(residue)
    return mapping, residues


def _alias_info_matches_residue(
    info: Any, residue: Any, inferred_token: Any
) -> bool:
    equivalent = info.equivalent_to or info.resolved_key
    pdb_name = getattr(info, "pdb_name", None)
    if not isinstance(equivalent, str) or not equivalent:
        return False
    if not isinstance(pdb_name, str) or not pdb_name:
        return False
    try:
        residue_name = residue.get_resname().strip().upper()
    except AttributeError:
        return False
    if residue_name != pdb_name.upper():
        return False
    if (
        not isinstance(inferred_token, str)
        or len(inferred_token) != 1
        or not inferred_token.isalpha()
    ):
        return False
    if inferred_token.upper() != equivalent.upper():
        return False
    chirality = getattr(info, "chirality", None)
    if chirality in ("L", "D"):
        if inferred_token.isupper() != (chirality == "L"):
            return False
    return True


def _alias_header_overrides(
    chain: Any,
    chain_id: str,
    tokens: Sequence[str],
    catalog: Any,
    original_lines: Optional[Sequence[str]],
    original_chain_residues: Optional[Sequence[Any]],
    added_alias_infos: Optional[Dict[int, Any]] = None,
) -> Dict[int, Any]:
    """Return validated alias token overrides keyed by non-cap position."""
    entries = _original_header_alias_entries(original_lines or [], chain_id)
    if not entries and not added_alias_infos:
        return {}
    current_index, current_residues = _current_non_cap_positions(chain)
    overrides: Dict[int, Any] = {}
    reference_residues = (
        list(original_chain_residues)
        if original_chain_residues is not None
        else list(chain.child_list)
    )
    for position, token, header_pdb, header_alias_of in entries:
        info = _validated_alias_entry_info(
            token, header_pdb, header_alias_of, catalog
        )
        if info is None:
            continue
        if not 1 <= position <= len(reference_residues):
            continue
        original_residue = reference_residues[position - 1]
        try:
            original_name = original_residue.get_resname().strip().upper()
        except AttributeError:
            continue
        if original_name != header_pdb or original_name != info.pdb_name.upper():
            continue
        index = current_index.get(id(original_residue))
        if index is None or index >= len(tokens):
            continue
        residue = current_residues[index]
        if not _alias_info_matches_residue(info, residue, tokens[index]):
            continue
        overrides[index] = replace(info, position=index)
    if added_alias_infos:
        for residue_id, info in added_alias_infos.items():
            index = current_index.get(residue_id)
            if index is None or index >= len(tokens):
                continue
            residue = current_residues[index]
            if not _alias_info_matches_residue(info, residue, tokens[index]):
                continue
            overrides[index] = replace(info, position=index)
    return overrides


def _original_header_uses_chain_prefix(
    original_lines: Optional[Sequence[str]]
) -> bool:
    """Return True when the original header used chain-prefixed records.

    Multi-chain/chains-spec builds emit ``chain=`` on ``Residues`` entries and
    ``chain:`` on ``Map`` entries even for a single chain; single-chain
    builds emit unprefixed ``Sequence``/``Residues``/``Map``.  The original
    style is detected from generated lines (including legacy raw chain
    prefixes) so a single-chain rewrite matches a fresh build of the same
    chain-based spec.
    """
    continued = {"Residues": False, "Map": False}
    for line in original_lines or []:
        if not isinstance(line, str):
            continue
        text = line.rstrip("\r\n")
        if text.startswith("USER  Residues : "):
            label = "Residues"
            prefix = "USER  Residues : "
            pattern = _CHAIN_PREFIXED_RESIDUES_ENTRY_RE
        elif text.startswith("USER  Map : "):
            label = "Map"
            prefix = "USER  Map : "
            pattern = _CHAIN_PREFIXED_MAP_ENTRY_RE
        else:
            continue
        if not headers_module.is_generated_user_line(text):
            continue
        body = text[len(prefix):]
        if not body:
            continued[label] = False
            continue
        ends_open = body.endswith("\\")
        if body.startswith("\\"):
            if continued[label] or not pattern.match(body):
                continued[label] = ends_open
                continue
            continued[label] = ends_open
            return True
        if pattern.match(body):
            return True
        continued[label] = ends_open
    return False


def _alternate_stereoisomer_header_map(
    structure: Any,
    chain_id: str,
    model_id: int,
    original_lines: Optional[Sequence[str]] = None,
    original_chain_residues: Optional[Sequence[Any]] = None,
) -> Dict[int, str]:
    """Detect in-memory alternate stereoisomer markers along one chain.

    In-memory markers are not serialized to PDB/mmCIF, so newly built or
    appended alternate residues are detected through their spec marker.  For
    pre-existing residues loaded from a file, existing ``USER Map`` entries
    carrying ``,stereoisomer=alternate`` are matched by chain position and
    residue name against the pre-modification residue objects.
    """
    try:
        chain = structure[model_id][chain_id]
    except (KeyError, IndexError, TypeError):
        return {}
    marked_ids = set()
    if original_lines and original_chain_residues is not None:
        marked_positions = _original_header_alternate_positions(
            original_lines, chain_id
        )
        for index, residue in enumerate(original_chain_residues):
            try:
                name = residue.get_resname().strip().upper()
            except AttributeError:
                continue
            if any(
                position == index + 1 and pdb_name == name
                for position, pdb_name in marked_positions
            ):
                marked_ids.add(id(residue))
    mapping: Dict[int, str] = {}
    index = 0
    for residue in chain.child_list:
        name = residue.get_resname().strip()
        if name in CAPS:
            continue
        marker = getattr(residue, "_peptideconstructor_residue_spec", None)
        provenance = getattr(marker, "provenance", None)
        getter = getattr(provenance, "get", None)
        metadata = getter("stereoisomer") if callable(getter) else None
        metadata_get = getattr(metadata, "get", None)
        variant = (
            metadata_get("variant") if callable(metadata_get) else None
        )
        if variant == "alternate" or id(residue) in marked_ids:
            mapping[index] = "alternate"
        index += 1
    return mapping


def _rewrite_header_lines(
    structure: Any,
    catalog: Any,
    chain_id: str,
    model_id: int,
    original_lines: Sequence[str],
    original_chain_residues: Optional[Sequence[Any]] = None,
    original_chain_residues_by_chain: Optional[Dict[str, Sequence[Any]]] = None,
    added_alias_infos: Optional[Dict[int, Any]] = None,
) -> Sequence[str]:
    """Regenerate USER header records for all polymer chains in the model.

    Header style (chain-prefixed ``Residues``/``Map`` records versus plain
    single-chain records) is detected from ``original_lines`` so rewriting a
    single-chain build from a ``chains`` spec matches a fresh build.  Legacy
    raw single-character chain prefixes and wrapped/continuation lines are
    recognized.  Alternate stereoisomer annotations and valid ``alias_of``
    entries are recovered from the original ``Map`` lines (plus
    ``added_alias_infos`` for alias residues added by the current CLI
    append/insert operation) and injected into the rebuilt metadata; stale,
    invalid or unmatched annotations are ignored and normalized to the
    inferred token.  Built-in residue library data load errors propagate
    instead of being reported as unknown residues.
    """
    try:
        model = structure[model_id]
    except (KeyError, IndexError, TypeError) as exc:
        raise CLIError(
            "cannot rewrite header for chain {!r} (model {}): model not "
            "found".format(chain_id, model_id)
        ) from exc
    polymer_chain_ids = [
        candidate.id
        for candidate in model.get_chains()
        if any(
            residue.get_id()[0] == " "
            for residue in candidate.child_list
        )
    ]
    if not polymer_chain_ids:
        raise CLIError(
            "cannot rewrite header for chain {!r} (model {}): model "
            "contains no polymer chains".format(chain_id, model_id)
        )
    metas: List[Dict[str, Any]] = []
    for candidate_id in polymer_chain_ids:
        if original_chain_residues_by_chain is not None:
            chain_original_residues = original_chain_residues_by_chain.get(
                candidate_id
            )
        elif candidate_id == chain_id:
            chain_original_residues = original_chain_residues
        else:
            chain_original_residues = list(model[candidate_id].child_list)
        if chain_original_residues is None:
            chain_original_residues = list(
                model[candidate_id].child_list
            )
        try:
            tokens = _io.infer_sequence_tokens(
                structure,
                chain_id=candidate_id,
                model_id=model_id,
                catalog=catalog,
                include_caps=False,
            )
            capped_tokens = _io.infer_sequence_tokens(
                structure,
                chain_id=candidate_id,
                model_id=model_id,
                catalog=catalog,
                include_caps=True,
            )
            cap_info = _io.infer_cap_info(
                structure, chain_id=candidate_id, model_id=model_id
            )
        except CLIError as exc:
            raise CLIError(
                "cannot rewrite header for chain {!r} (model {}): {}".format(
                    candidate_id, model_id, exc
                )
            ) from exc
        except FileNotFoundError:
            raise
        except (OSError, ValueError) as exc:
            if _io._is_library_data_error(exc):
                raise
            raise CLIError(
                "cannot rewrite header for chain {!r} (model {}): could not infer "
                "final sequence ({})".format(candidate_id, model_id, exc)
            ) from exc
        n_cap = cap_info.get("n_cap")
        c_cap = cap_info.get("c_cap")
        if n_cap and c_cap:
            cap = 1
        elif n_cap:
            cap = 2
        elif c_cap:
            cap = 3
        else:
            cap = 0
        try:
            parsed = _call_parse_sequence_value(list(tokens), catalog)
            alias_overrides = _alias_header_overrides(
                model[candidate_id],
                candidate_id,
                tokens,
                catalog,
                original_lines,
                chain_original_residues,
                added_alias_infos=(
                    added_alias_infos
                    if candidate_id == chain_id
                    else None
                ),
            )
            alternate_map = _alternate_stereoisomer_header_map(
                structure,
                candidate_id,
                model_id,
                original_lines=original_lines,
                original_chain_residues=chain_original_residues,
            )
        except CLIError as exc:
            raise CLIError(
                "cannot rewrite header for chain {!r} (model {}): {}".format(
                    candidate_id, model_id, exc
                )
            ) from exc
        except FileNotFoundError:
            raise
        except (OSError, ValueError) as exc:
            if _io._is_library_data_error(exc):
                raise
            raise CLIError(
                "cannot rewrite header for chain {!r} (model {}): could not infer "
                "final sequence ({})".format(candidate_id, model_id, exc)
            ) from exc
        token_infos = list(parsed.tokens)
        capped_sequence = list(capped_tokens)
        if alias_overrides:
            cap_offset = (
                1
                if capped_sequence and capped_sequence[0] == "ACE"
                else 0
            )
            for index, alias_info in alias_overrides.items():
                if 0 <= index < len(token_infos):
                    token_infos[index] = alias_info
                    capped_index = cap_offset + index
                    if capped_index < len(capped_sequence):
                        capped_sequence[capped_index] = alias_info.input_key
        standard_only = all(
            info.kind == "standard" for info in token_infos
        )
        metas.append(
            {
                "chain_id": candidate_id,
                "capped_sequence": capped_sequence,
                "token_infos": token_infos,
                "cap": cap,
                "stereoisomers": alternate_map,
                "standard_only": standard_only,
            }
        )
    model_count = len(list(_model_ids(structure))) or 1
    try:
        use_chain_prefixed_header = (
            len(metas) > 1
            or model_count > 1
            or _original_header_uses_chain_prefix(original_lines)
        )
        if use_chain_prefixed_header:
            header_text = _call_build_multi_chain_pdb_header(
                [
                    {
                        "chain_id": meta["chain_id"],
                        "capped_sequence": meta["capped_sequence"],
                        "token_infos": meta["token_infos"],
                        "cap": meta["cap"],
                        "stereoisomers": meta["stereoisomers"],
                    }
                    for meta in metas
                ],
                model_count,
            )
        else:
            meta = metas[0]
            header_text = _call_build_pdb_header(
                meta["standard_only"],
                meta["capped_sequence"],
                meta["token_infos"],
                meta["cap"],
                stereoisomers=meta["stereoisomers"] or None,
            )
    except CLIError as exc:
        raise CLIError(
            "cannot rewrite header for chain {!r} (model {}): {}".format(
                chain_id, model_id, exc
            )
        ) from exc
    generated_lines = header_text.splitlines()
    return headers_module.merge_rewritten_header_lines(
        original_lines, generated_lines
    )


def _validate_after_extension(
    structure: Any,
    catalog: Any,
    chain_id: str,
    model_id: int,
) -> Any:
    """Run sequence-aware validation, falling back to structure-only checks.

    Genuine unknown/unsupported residues or geometry-inference ``ValueError``
    errors fall back to geometry-only validation with a note.  Missing or
    corrupt built-in residue library data is not a best-effort fallback: it
    propagates so the CLI reports a clean data-path error and writes no
    output.
    """
    inferred_tokens = None
    inference_error = None
    try:
        inferred_tokens = _io.infer_sequence_tokens(
            structure,
            chain_id=chain_id,
            model_id=model_id,
            catalog=catalog,
            include_caps=False,
        )
        _io.infer_cap_info(
            structure, chain_id=chain_id, model_id=model_id
        )
    except FileNotFoundError:
        raise
    except (OSError, ValueError) as exc:
        if _io._is_library_data_error(exc):
            raise
        inferred_tokens = None
        inference_error = exc
    try:
        if inferred_tokens is not None:
            return _call_validate_structure(
                structure,
                sequence=inferred_tokens,
                model_id=model_id,
                chain_id=chain_id,
                catalog=catalog,
            )
        print(
            "note: sequence identity check skipped for chain {!r} (model {}): "
            "could not infer final sequence ({}); validating structure "
            "geometry only".format(chain_id, model_id, inference_error),
            file=sys.stderr,
        )
        return _call_validate_structure(
            structure,
            model_id=model_id,
            chain_id=chain_id,
            catalog=catalog,
        )
    except FileNotFoundError:
        raise
    except ValueError as exc:
        raise CLIError("validation failed: {}".format(exc)) from exc


def command_append(args: argparse.Namespace) -> int:
    """Run the ``append`` command."""
    _reject_dash_paths(args)
    quiet = bool(getattr(args, "quiet", False))
    verbose = bool(getattr(args, "verbose", False))
    dry_run = bool(getattr(args, "dry_run", False))
    validate_enabled = bool(getattr(args, "validate", True))
    fail_on_warnings = bool(getattr(args, "fail_on_warnings", False))
    in_place_flag = bool(getattr(args, "in_place", False))
    manifest_path = getattr(args, "manifest", None)
    input_path = getattr(args, "input", None)
    output_path = getattr(args, "output", None)
    residue_files = getattr(args, "residue_file", None)
    rotamers_path = getattr(args, "rotamers", None)
    stereoisomers_path = getattr(args, "stereoisomers", None)

    if fail_on_warnings and not validate_enabled:
        raise CLIError(
            "--fail-on-warnings requires validation (do not combine with "
            "--no-validate)"
        )
    if manifest_path is not None and not str(manifest_path).strip():
        raise CLIError("manifest path must not be empty")

    model_id = getattr(args, "model", 0)
    if (
        isinstance(model_id, bool)
        or not isinstance(model_id, int)
        or model_id < 0
    ):
        raise CLIError(
            "model must be an integer >= 0, got {!r}".format(model_id)
        )

    same_path = (
        input_path is not None
        and output_path is not None
        and path_identity(input_path) == path_identity(output_path)
    )
    if in_place_flag and not same_path:
        raise CLIError(
            "--in-place requires -o/--output to name the same file as "
            "-i/--input"
        )
    if same_path and not validate_enabled and not in_place_flag:
        raise CLIError(
            "in-place update with --no-validate requires --in-place"
        )
    in_place = same_path

    check_append_output_collisions(
        output_path,
        residue_files,
        rotamers_path,
        stereoisomers_path=stereoisomers_path,
        manifest_path=manifest_path,
        input_path=input_path,
    )

    insert_after = getattr(args, "insert_after", None)
    raw_terminus = getattr(args, "terminus", None)
    raw_preserve_oxt = getattr(args, "preserve_oxt", None)
    if insert_after is not None:
        if raw_terminus is not None:
            raise CLIError(
                "--insert-after cannot be combined with --terminus; insertion "
                "is strictly internal between residues (omit --terminus or "
                "use --terminus N without --insert-after to prepend)"
            )
        if raw_preserve_oxt is not None:
            raise CLIError(
                "--insert-after cannot be combined with "
                "--preserve-oxt/--no-preserve-oxt; OXT is carried with the "
                "rigid suffix"
            )
        action = "insert"
        terminus = None
    else:
        terminus = raw_terminus or "C"
        terminus = str(terminus).strip().upper()
        if terminus not in ("C", "N"):
            raise CLIError(
                "--terminus must be 'C' or 'N', got {!r}".format(raw_terminus)
            )
        action = "prepend" if terminus == "N" else "append"
    preserve_oxt = (
        True if raw_preserve_oxt is None else bool(raw_preserve_oxt)
    )

    rewrite_header = bool(getattr(args, "rewrite_header", False))
    preserve_header = bool(getattr(args, "preserve_header", True))
    if rewrite_header:
        header_mode = "rewrite"
    elif not preserve_header:
        header_mode = "drop"
    else:
        header_mode = "preserve"

    catalog = _call_load_catalog(
        residue_files,
        ccd_cache=getattr(args, "ccd_cache", None),
        ccd_offline=_resolve_ccd_offline(args),
    )
    parsed = _call_parse_sequence_value(args.sequence, catalog)
    if not quiet:
        bare_note = _bare_sequence_note(args.sequence, parsed, catalog)
        if bare_note:
            print(bare_note, file=sys.stderr)

    ss_value = getattr(args, "ss", None)
    if ss_value is not None:
        ss_arg = _call_parse_cli_ss(ss_value, parsed.length)
    else:
        ss_arg = "l"

    rotamers_map = None
    if rotamers_path is not None:
        rotamers_map = _call_load_rotamers_file(rotamers_path)
        try:
            rotamers_map = _call_validate_rotamer_mapping(
                rotamers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            raise CLIError("invalid rotamers: {}".format(exc)) from exc

    stereoisomers_map = None
    if stereoisomers_path is not None:
        stereoisomers_map = _call_load_stereoisomers_file(
            stereoisomers_path
        )
        try:
            stereoisomers_map = _call_validate_stereoisomers_mapping(
                stereoisomers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            raise CLIError(
                "invalid stereoisomers: {}".format(exc)
            ) from exc

    format_arg = getattr(args, "format", None)
    if isinstance(format_arg, str):
        format_arg = format_arg.strip().lower() or None
    output_format = _call_resolve_output_format(output_path, format_arg)
    input_format = getattr(args, "input_format", None)
    if isinstance(input_format, str):
        input_format = input_format.strip().lower() or None
    structure = _call_parse_structure_input(
        input_path,
        format_override=input_format,
        hint=(
            "use --input-format pdb|mmcif for other suffixes"
            if input_format is None
            else None
        ),
    )
    chain, chain_id = _resolve_chain_and_id(
        structure, getattr(args, "chain", None), model_id, quiet=quiet
    )
    original_chain_residues = list(chain.child_list)
    original_chain_residues_by_chain = {
        candidate.id: list(candidate.child_list)
        for candidate in structure[model_id].get_chains()
    }
    original_chain_residues_by_chain[chain_id] = original_chain_residues
    insert_position = None
    if insert_after is not None:
        insert_position = _resolve_insert_position(
            chain, chain_id, model_id, insert_after
        )
    if verbose:
        print(
            _format_verbose_config(
                action=action,
                chain_id=chain_id,
                model_id=model_id,
                output_format=output_format,
                validate_enabled=validate_enabled,
                header_mode=header_mode,
                in_place=in_place,
                output=output_path,
                manifest_path=manifest_path,
                preserve_oxt=preserve_oxt,
                insert_after=insert_after,
                dry_run=dry_run,
            ),
            file=sys.stderr,
        )
    header_lines = None
    stereo_kwargs = (
        {"stereoisomers": stereoisomers_map}
        if stereoisomers_map is not None
        else {}
    )
    try:
        with warnings.catch_warnings():
            # Biopython's calc_dihedral warns (0/0) on exactly planar
            # peptide geometry when placing OXT; the angle is still pi.
            warnings.filterwarnings(
                "ignore",
                message="invalid value encountered in scalar divide",
                category=RuntimeWarning,
                module=r"Bio\.PDB\.vectors",
            )
            if insert_position is not None:
                _call_insert_residues(
                    structure,
                    parsed.api_sequence,
                    insert_position,
                    chain_id=chain_id,
                    model_id=model_id,
                    catalog=catalog,
                    rotamers=rotamers_map,
                    secondary_structure=ss_arg,
                    **stereo_kwargs,
                )
            else:
                _call_append_residues(
                    structure,
                    parsed.api_sequence,
                    secondary_structure=ss_arg,
                    rotamers=rotamers_map,
                    chain_id=chain_id,
                    model_id=model_id,
                    preserve_oxt=preserve_oxt,
                    catalog=catalog,
                    terminus=terminus,
                    **stereo_kwargs,
                )
    except ValueError as exc:
        terminal_message = None
        if insert_position is None:
            terminal_message = modified_terminal_message(
                structure,
                catalog,
                chain_id,
                terminus=terminus,
                model_id=model_id,
            )
        if terminal_message is not None:
            raise CLIError(terminal_message) from exc
        raise CLIError(str(exc)) from exc

    report = None
    validation_failed = False
    if validate_enabled:
        report = _validate_after_extension(
            structure, catalog, chain_id, model_id
        )
        if report.errors:
            print(report.summary(), file=sys.stderr)
            validation_failed = True
        elif report.warnings:
            print(report.summary(), file=sys.stderr)
            if fail_on_warnings:
                validation_failed = True

    if dry_run:
        ensure_parent_dir(output_path, "output")
        if manifest_path is not None:
            ensure_parent_dir(manifest_path, "manifest")
        print(
            _format_dry_run_plan(
                action=action,
                input_path=input_path,
                output_path=output_path,
                output_format=output_format,
                manifest_path=manifest_path,
                model_id=model_id,
                chain_id=chain_id,
                parsed=parsed,
                insert_after=insert_after,
                preserve_oxt=preserve_oxt,
                header_mode=header_mode,
                validate_enabled=validate_enabled,
                in_place=in_place,
            )
        )
        return 1 if validation_failed else 0
    if validation_failed:
        return 1

    if rewrite_header:
        original_lines = _read_header_lines(input_path)
        added_alias_infos = None
        if any(info.kind == "alias" for info in parsed.tokens):
            final_chain = structure[model_id][chain_id]
            original_ids = {
                id(residue) for residue in original_chain_residues
            }
            new_residues = [
                residue
                for residue in final_chain.child_list
                if id(residue) not in original_ids
                and residue.get_resname().strip() not in CAPS
            ]
            if len(new_residues) == len(parsed.tokens):
                candidate_aliases = {}
                for residue, info in zip(new_residues, parsed.tokens):
                    if info.kind != "alias":
                        continue
                    pdb_name = getattr(info, "pdb_name", None)
                    if not isinstance(pdb_name, str) or not pdb_name:
                        continue
                    if (
                        residue.get_resname().strip().upper()
                        != pdb_name.upper()
                    ):
                        continue
                    candidate_aliases[id(residue)] = info
                if candidate_aliases:
                    added_alias_infos = candidate_aliases
        header_lines = _rewrite_header_lines(
            structure,
            catalog,
            chain_id,
            model_id,
            original_lines,
            original_chain_residues=original_chain_residues,
            original_chain_residues_by_chain=original_chain_residues_by_chain,
            added_alias_infos=added_alias_infos,
        )
    elif preserve_header:
        header_lines = _read_header_lines(input_path)

    output_text = _call_serialize_structure(
        structure, output_format, header_lines=header_lines
    )
    if manifest_path is not None:
        manifest = build_append_manifest(
            action=action,
            input_path=input_path,
            output_path=output_path,
            output_format=output_format,
            model_id=model_id,
            chain_id=chain_id,
            parsed=parsed,
            input_sequence=args.sequence,
            insert_after=insert_after,
            terminus=terminus,
            preserve_oxt=preserve_oxt,
            header_mode=header_mode,
            in_place=in_place,
            catalog=catalog,
            report=report,
        )
        manifest_text = (
            json.dumps(_call_json_safe(manifest), indent=2, allow_nan=False)
            + "\n"
        )
        _write_text_atomic_pair(
            output_path, output_text, manifest_path, manifest_text
        )
    else:
        _call_write_text_atomic(output_path, output_text, what="output")
    if not quiet:
        print(
            _format_success_message(
                action=action,
                parsed=parsed,
                chain_id=chain_id,
                model_id=model_id,
                output=output_path,
                report=report,
                in_place=in_place,
                insert_after=insert_after,
            )
        )
    return 0
