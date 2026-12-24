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
import re
import sys
import warnings
from typing import Any, Dict, Optional, Sequence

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
from .common import (
    CAPS,
    CCD_PREFIX,
    CLIError,
    CUSTOM_PREFIX,
    call_or_none,
    dedupe_strings,
    path_identity,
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


def _call_parse_structure_input(path: str, *, hint: Optional[str] = None) -> Any:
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
) -> None:
    """Refuse append outputs that would overwrite input files."""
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


def _model_ids(structure: Any) -> Sequence[int]:
    try:
        return [model.id for model in structure.get_models()]
    except Exception:
        return []


def _resolve_model_chain(
    structure: Any, chain_id: str, model_id: int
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
    try:
        return model[chain_id]
    except KeyError:
        available_chains = [chain.id for chain in model.get_chains()]
        raise CLIError(
            "Chain {!r} not found in model {} (available chains: {})".format(
                chain_id, model_id, available_chains
            )
        ) from None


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
    check_append_output_collisions(
        args.output,
        args.residue_file,
        args.rotamers,
        stereoisomers_path=getattr(args, "stereoisomers", None),
    )
    insert_after = getattr(args, "insert_after", None)
    if insert_after is not None and args.terminus != "C":
        raise CLIError(
            "--insert-after cannot be combined with --terminus N; insertion "
            "is strictly internal between residues (use append with "
            "--terminus N to prepend residues)"
        )
    catalog = _call_load_catalog(
        args.residue_file,
        ccd_cache=args.ccd_cache,
        ccd_offline=bool(args.ccd_offline),
    )
    parsed = _call_parse_sequence_value(args.sequence, catalog)

    if args.ss is not None:
        ss_arg = _call_parse_cli_ss(args.ss, parsed.length)
    else:
        ss_arg = "l"

    rotamers_map = None
    if args.rotamers is not None:
        rotamers_map = _call_load_rotamers_file(args.rotamers)
        try:
            rotamers_map = _call_validate_rotamer_mapping(
                rotamers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            raise CLIError("invalid rotamers: {}".format(exc)) from exc

    stereoisomers_map = None
    stereo_path = getattr(args, "stereoisomers", None)
    if stereo_path is not None:
        stereoisomers_map = _call_load_stereoisomers_file(stereo_path)
        try:
            stereoisomers_map = _call_validate_stereoisomers_mapping(
                stereoisomers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            raise CLIError(
                "invalid stereoisomers: {}".format(exc)
            ) from exc

    output_format = _call_resolve_output_format(args.output, args.format)
    structure = _call_parse_structure_input(
        args.input,
        hint="input format is inferred from the file suffix "
        "(.pdb/.ent/.cif/.mmcif)",
    )
    model_id = getattr(args, "model", 0)
    if (
        isinstance(model_id, bool)
        or not isinstance(model_id, int)
        or model_id < 0
    ):
        raise CLIError(
            "model must be an integer >= 0, got {!r}".format(model_id)
        )
    chain = _resolve_model_chain(structure, args.chain, model_id)
    original_chain_residues = list(chain.child_list)
    original_chain_residues_by_chain = {
        candidate.id: list(candidate.child_list)
        for candidate in structure[model_id].get_chains()
    }
    original_chain_residues_by_chain[args.chain] = original_chain_residues
    insert_position = None
    if insert_after is not None:
        insert_position = _resolve_insert_position(
            chain, args.chain, model_id, insert_after
        )
    header_lines = None
    rewrite_header = bool(getattr(args, "rewrite_header", False))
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
                    chain_id=args.chain,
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
                    chain_id=args.chain,
                    model_id=model_id,
                    preserve_oxt=args.preserve_oxt,
                    catalog=catalog,
                    terminus=args.terminus,
                    **stereo_kwargs,
                )
    except ValueError as exc:
        terminal_message = None
        if insert_position is None:
            terminal_message = modified_terminal_message(
                structure,
                catalog,
                args.chain,
                terminus=args.terminus,
                model_id=model_id,
            )
        if terminal_message is not None:
            raise CLIError(terminal_message) from exc
        raise CLIError(str(exc)) from exc

    if args.validate:
        report = _validate_after_extension(
            structure, catalog, args.chain, model_id
        )
        if report.errors:
            print(report.summary(), file=sys.stderr)
            return 1
        if report.warnings:
            print(report.summary(), file=sys.stderr)

    if rewrite_header:
        original_lines = _read_header_lines(args.input)
        added_alias_infos = None
        if any(info.kind == "alias" for info in parsed.tokens):
            final_chain = structure[model_id][args.chain]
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
            args.chain,
            model_id,
            original_lines,
            original_chain_residues=original_chain_residues,
            original_chain_residues_by_chain=original_chain_residues_by_chain,
            added_alias_infos=added_alias_infos,
        )
    elif args.preserve_header:
        header_lines = _read_header_lines(args.input)

    output_text = _call_serialize_structure(
        structure, output_format, header_lines=header_lines
    )
    _call_write_text_atomic(args.output, output_text, what="output")
    if insert_position is not None:
        print(
            "Inserted {} residue(s) -> {}".format(
                parsed.length, args.output
            )
        )
    else:
        print(
            "Appended {} residue(s) -> {}".format(parsed.length, args.output)
        )
    return 0
