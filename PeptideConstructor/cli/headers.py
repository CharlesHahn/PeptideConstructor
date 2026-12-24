"""PDB header record construction from resolved residue metadata.

The CLI writes ``USER`` header records describing the capped sequence and
modified-residue map, annotating explicitly selected alternate stereoisomers
inside Map entries and writing ``alias_of=`` entries for standard-equivalent
library aliases.  This module owns wrapping, chain encoding, sanitization
checks, generated-line grammar and mapping entries so header formatting stays
independent from build commands.  Rewrite parsing in the append command
recovers valid original ``stereoisomer=alternate`` and ``alias_of=``
annotations; stale, invalid or unmatched alias annotations are normalized to
the inferred token on rewrite.

Wrapping and grammar
--------------------
Every generated line starts with ``USER  <label> : `` and is at most ``width``
columns (default 80).  Logical content is wrapped only at safe boundaries:
between residue labels (``-``) and chains (``; ``) for ``Residues``/``Sequence``
and between map entries (``; ``) and fields (``,``) for ``Map``.  Residue
labels are wrapped as atomic tokens, so a custom ID such as ``MY-RES`` is not
split at its internal hyphen.  The historical greedy split points are kept
byte-for-byte for all normal safe inputs.

``wrap_user_record`` callers in the CLI supply structured atom boundaries
(``_HeaderContent``) built from already-resolved tokens.  When a legacy raw
``content`` string is passed without ``atoms``, the ``Residues`` fallback is
best-effort: a hyphen inside a ``custom:`` ID followed by a label-like suffix
(for example ``1custom:A-2B-3K``) is ambiguous between one custom token and
multiple residue labels, because raw text carries no token boundaries.  The
fallback keeps hyphenated ``custom:`` IDs together (the longest custom-ID
interpretation); callers that need exact token boundaries should pass
``atoms`` or use the CLI builders.

An indivisible token or field that cannot fit on one line even alone is
continued with a reserved backslash marker: the preceding physical line ends
with ``\\`` and each continuation line begins with ``\\`` (an intermediate
continuation ends with ``\\`` as well).  The markers are not part of the
logical content; removing a trailing ``\\`` from each line and a leading
``\\`` from continuation lines restores the exact concatenated content.
Backslash never appears in any generated token or field value, so continuation
lines are unambiguous.  A custom same-label ``USER`` annotation that starts
with ``\\`` (or ends with ``\\``) is therefore treated as an extension of the
generated record and replaced by ``--rewrite-header``.

Chain IDs
---------
Multi-chain ``Residues`` and ``Map`` prefixes use percent-encoding for chain
IDs: characters in ``[A-Za-z0-9_-]`` are written verbatim and every other byte
(including ``%`` itself, ``:``, ``=``, ``;``, ``,``, ``(`` and ``)``) is
written as uppercase ``%XX``.  Normal alphanumeric chain IDs are unchanged.
:func:`encode_chain_id` and :func:`decode_chain_id` implement this scheme;
rewrite parsing decodes the prefix and compares raw chain IDs.

For compatibility with headers written before percent encoding, generated
record recognition also accepts a legacy raw single printable ASCII chain
prefix (``!``..``~``) on ``Residues`` and ``Map`` entry starts, both on the
first entry and after a ``; `` chain separator.  A legacy raw ``\\`` chain ID
is disambiguated from the reserved continuation marker in rewrite parsing by
state: a leading ``\\`` is a continuation marker only when the preceding
logical ``Map`` line ended with ``\\`` or the content is not a legacy entry
start.  New headers always emit the percent-encoded form.

Generated-line recognition
--------------------------
:func:`is_generated_user_line` recognizes the generated ``Sequence``,
``Residues``, ``Map``, ``Models`` and ``generated at`` grammars, including
backslash continuation lines and legacy raw single-character chain prefixes
on ``Residues``/``Map`` entry starts, while leaving custom same-label lines
such as ``USER  Sequence : custom user line`` untouched.  A manual line that
mimics the generated grammar (for example ``USER  Map : 2=old(...)``) is
treated as a generated record and replaced on rewrite.  Unmarked
pre-backslash-wrapper hard-split fragments that do not themselves match the
generated grammar (for example an unmarked mid-field continuation line)
cannot be distinguished from custom same-label lines and are preserved
verbatim.
"""

from __future__ import annotations

import re
import string
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import compat
from .catalog import ResidueInfo
from .common import CLIError, CONTROL_CHARS_RE


_CONTINUATION_MARKER = "\\"
_SAFE_CHAIN_CHARS = frozenset(string.ascii_letters + string.digits + "_-")
_ENCODED_CHAIN_PATTERN = r"(?:[A-Za-z0-9_-]|%[0-9A-F]{2})+"
# Generated prefixes use _ENCODED_CHAIN_PATTERN; the single-printable-character
# alternative keeps legacy raw punctuation chain prefixes from older headers
# recognizable for replacement on rewrite.
_CHAIN_PREFIX_PATTERN = (
    r"(?:(?:[A-Za-z0-9_-]|%[0-9A-F]{2})+|[!-~])"
)
_RESIDUE_KEY_CHARS = r"[A-Za-z0-9_:.+-]"
_RESIDUE_ENTRY = (
    r"(?:" + _CHAIN_PREFIX_PATTERN + r"=)?\d+"
    + _RESIDUE_KEY_CHARS
    + r"+"
)

_SEQUENCE_LINE_RE = re.compile(
    r"^USER  Sequence : \d+(?:ACE|NME|[A-Za-z])"
    r"(?:-\d+(?:ACE|NME|[A-Za-z]))*-? ?$"
)
_RESIDUES_LINE_RE = re.compile(
    r"^USER  Residues : "
    + _RESIDUE_ENTRY
    + r"(?:(?:-|; )"
    + _RESIDUE_ENTRY
    + r")*(?:-|;)? ?$"
)
_MAP_ENTRY_START_RE = re.compile(
    r"^(?:" + _CHAIN_PREFIX_PATTERN + r":)?\d+="
)
_MAP_ENTRY_START_AT_RE = re.compile(
    r"(?:" + _CHAIN_PREFIX_PATTERN + r":)?\d+="
)
_MAP_CONTINUATION_RE = re.compile(
    r"^(?:parent|method|site|stereoisomer|alias_of)="
)
_MAP_BODY_CHARS = frozenset(
    string.ascii_letters + string.digits + "_:.=+(),;-"
)
_PERCENT_ESCAPE_RE = re.compile(r"%[0-9A-F]{2}")
_MODELS_LINE_RE = re.compile(r"^USER  Models : \d+ ?$")
_GENERATED_AT_LINE_RE = re.compile(
    r"^USER  generated at \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} ?$"
)


class _HeaderContent(str):
    """Logical header content carrying explicit wrapping atom boundaries."""

    _atoms: Tuple[str, ...]

    def __new__(cls, text: str, atoms: Sequence[str]):
        obj = super().__new__(cls, text)
        obj._atoms = tuple(str(atom) for atom in atoms)
        return obj


def encode_chain_id(chain_id: Any) -> str:
    """Percent-encode a chain ID for ``Residues``/``Map`` header prefixes.

    Characters in ``[A-Za-z0-9_-]`` are kept; all other characters are encoded
    as uppercase ``%XX`` UTF-8 bytes (so ``%`` becomes ``%25``).  Normal
    alphanumeric IDs are returned unchanged.
    """
    if not isinstance(chain_id, str):
        chain_id = str(chain_id)
    if CONTROL_CHARS_RE.search(chain_id):
        raise CLIError(
            "refusing to write PDB USER record with embedded control "
            "characters in chain ID"
        )
    pieces: List[str] = []
    for character in chain_id:
        if character in _SAFE_CHAIN_CHARS:
            pieces.append(character)
        else:
            for byte in character.encode("utf-8"):
                pieces.append("%{:02X}".format(byte))
    return "".join(pieces)


def decode_chain_id(encoded: str) -> str:
    """Decode a percent-encoded chain ID prefix back to the raw chain ID."""
    if not isinstance(encoded, str):
        raise ValueError(
            "encoded chain ID must be a string, got {}".format(
                type(encoded).__name__
            )
        )
    data = bytearray()
    index = 0
    length = len(encoded)
    while index < length:
        character = encoded[index]
        if character == "%":
            if index + 2 >= length:
                raise ValueError(
                    "invalid percent-encoded chain ID {!r}".format(encoded)
                )
            pair = encoded[index + 1 : index + 3]
            if len(pair) != 2 or not re.fullmatch(r"[0-9A-F]{2}", pair):
                raise ValueError(
                    "invalid percent-encoded chain ID {!r}".format(encoded)
                )
            data.append(int(pair, 16))
            index += 3
        elif character in _SAFE_CHAIN_CHARS:
            data.extend(character.encode("utf-8"))
            index += 1
        else:
            raise ValueError(
                "invalid percent-encoded chain ID {!r}".format(encoded)
            )
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(
            "invalid percent-encoded chain ID {!r}: {}".format(encoded, exc)
        ) from exc


def _continues(body: str) -> bool:
    return body.startswith(_CONTINUATION_MARKER)


def _is_continuation_body(body: str) -> bool:
    if not body.startswith(_CONTINUATION_MARKER):
        return False
    rest = body[1:]
    if rest.endswith(_CONTINUATION_MARKER):
        rest = rest[:-1]
    return _is_generated_body_text(rest)


def _is_generated_body_text(text: str) -> bool:
    """Return True for printable ASCII content without the marker character."""
    return bool(text) and all(
        " " <= character <= "~" and character != _CONTINUATION_MARKER
        for character in text
    )


def _is_generated_map_tail(tail: str) -> bool:
    """Validate the remainder of a generated ``Map`` line body.

    Ordinary characters follow the historical generated-field character set.
    After a ``; `` chain/entry separator, a legacy raw single printable ASCII
    chain prefix (which may be punctuation outside that set) is accepted when
    it starts a valid ``<chain>:<position>=`` entry; the raw prefix itself is
    consumed by :data:`_MAP_ENTRY_START_AT_RE`.
    """
    index = 0
    length = len(tail)
    while index < length:
        if tail.startswith("; ", index):
            index += 2
            if index >= length:
                return True
            entry_match = _MAP_ENTRY_START_AT_RE.match(tail, index)
            if entry_match is not None:
                index = entry_match.end()
                continue
        character = tail[index]
        if character == "%":
            escape = _PERCENT_ESCAPE_RE.match(tail, index)
            if escape is not None:
                index = escape.end()
                continue
            return False
        if character in _MAP_BODY_CHARS:
            index += 1
            continue
        return False
    return True


def is_generated_user_line(line: str) -> bool:
    """Return True for ``USER`` records generated by the CLI header writer.

    Generated records are ``USER  Sequence : ...``, ``USER  Residues : ...``,
    ``USER  Map : ...``, ``USER  Models : ...`` and
    ``USER  generated at YYYY-MM-DD HH:MM:SS ``.  A line is matched only when
    its content follows the generated record grammar, including backslash
    continuation lines emitted for overlong tokens/fields and legacy raw
    single-character printable chain prefixes on ``Residues``/``Map`` entry
    starts (first entry and after ``; ``), so unrelated or same-label custom
    annotations (such as ``USER  Sequence : custom user line``) are kept by
    header rewriting.  Custom lines that mimic the generated grammar or use
    the reserved leading/trailing backslash continuation marker are treated
    as generated records.
    """
    if not isinstance(line, str):
        return False
    text = line.rstrip("\r\n")
    if not text.startswith("USER"):
        return False
    if _GENERATED_AT_LINE_RE.match(text):
        return True
    if _MODELS_LINE_RE.match(text):
        return True
    for label, normal_re in (
        ("Sequence", _SEQUENCE_LINE_RE),
        ("Residues", _RESIDUES_LINE_RE),
    ):
        prefix = "USER  {} : ".format(label)
        if not text.startswith(prefix):
            continue
        body = text[len(prefix):]
        if not body:
            return label == "Residues"
        if _continues(body):
            return _is_continuation_body(body)
        if body.endswith(_CONTINUATION_MARKER):
            return _is_generated_body_text(body[:-1])
        return bool(normal_re.match(text))
    map_prefix = "USER  Map : "
    if text.startswith(map_prefix):
        body = text[len(map_prefix):]
        if not body:
            return True
        if _continues(body):
            return _is_continuation_body(body)
        if body.endswith(_CONTINUATION_MARKER):
            inner = body[:-1]
            return _is_generated_body_text(inner)
        match = _MAP_ENTRY_START_RE.match(body)
        if match is None:
            match = _MAP_CONTINUATION_RE.match(body)
        if match is None:
            return False
        return _is_generated_map_tail(body[match.end():])
    if text == "USER  Residues :":
        return True
    return False


def merge_rewritten_header_lines(
    original_lines: Sequence[str], generated_lines: Sequence[str]
) -> List[str]:
    """Combine preserved original header lines with regenerated USER records.

    Original header lines are kept verbatim except for previously generated
    ``USER`` records (see :func:`is_generated_user_line`), including legacy
    raw chain-prefixed records and marked continuation lines, which are
    replaced by ``generated_lines`` appended at the end of the preamble.
    Unmarked hard-split fragments from pre-backslash-wrapper headers that do
    not match the generated grammar are indistinguishable from custom
    same-label lines and are preserved verbatim.
    """
    preserved = [
        line
        for line in (original_lines or [])
        if not is_generated_user_line(line)
    ]
    return preserved + [line for line in generated_lines if isinstance(line, str)]


def _slice_atoms(text: str, boundaries: Sequence[int]) -> List[str]:
    if not text:
        return []
    atoms: List[str] = []
    previous = 0
    for boundary in sorted(set(boundaries)):
        if boundary <= previous or boundary >= len(text):
            continue
        atoms.append(text[previous:boundary])
        previous = boundary
    atoms.append(text[previous:])
    return atoms


def _split_at_delimiters(text: str, break_delimiters: Sequence[str]) -> List[str]:
    delimiters = [
        delimiter
        for delimiter in (break_delimiters or ())
        if isinstance(delimiter, str) and delimiter
    ]
    if not text:
        return []
    if not delimiters:
        return [text]
    boundaries: List[int] = []
    index = 0
    length = len(text)
    while index < length:
        matched = None
        for delimiter in delimiters:
            if text.startswith(delimiter, index):
                if matched is None or len(delimiter) > len(matched):
                    matched = delimiter
        if matched is None:
            index += 1
            continue
        end = index + len(matched)
        if end < length:
            boundaries.append(end)
        index = end
    return _slice_atoms(text, boundaries)


_RAW_RESIDUE_KEY_PATTERN = (
    r"(?:custom:[A-Za-z0-9_-]+|ccd:[A-Za-z0-9_-]+|"
    r"[A-Za-z]:[A-Za-z0-9_.+-]+|[A-Za-z]|ACE|NME)"
)
_RAW_RESIDUE_ENTRY_RE = re.compile(
    r"^(?:" + _ENCODED_CHAIN_PATTERN + r"=)?\d+"
    + _RAW_RESIDUE_KEY_PATTERN
    + r"$"
)
_RAW_CUSTOM_ENTRY_PREFIX_RE = re.compile(
    r"^(?:" + _ENCODED_CHAIN_PATTERN + r"=)?\d+custom:"
)


def _raw_residue_label_starts_at(text: str, position: int) -> bool:
    if position >= len(text) or not text[position].isdigit():
        return False
    match = re.match(r"\d+", text[position:])
    if match is None:
        return False
    rest = text[position + match.end():]
    if not rest:
        return False
    if rest.startswith("custom:"):
        tail = rest[len("custom:"):]
        return bool(tail) and bool(re.match(r"[A-Za-z0-9_-]", tail))
    if rest.startswith("ccd:"):
        tail = rest[len("ccd:"):]
        return bool(tail) and bool(re.match(r"[A-Za-z0-9_-]", tail))
    if len(rest) >= 2 and rest[0].isalpha() and rest[1] == ":":
        return len(rest) >= 3 and bool(
            re.match(r"[A-Za-z0-9_.+-]", rest[2])
        )
    if rest.startswith("ACE") or rest.startswith("NME"):
        return len(rest) == 3 or rest[3] in "-;"
    if rest[0].isalpha():
        return len(rest) == 1 or rest[1] in "-;"
    return False


def _atomize_residues(text: str, break_delimiters: Sequence[str]) -> List[str]:
    delimiters = set(break_delimiters or ())
    if "-" not in delimiters and "; " not in delimiters:
        return _split_at_delimiters(text, break_delimiters)
    if not text:
        return []
    boundaries: List[int] = []
    token_start = 0
    index = 0
    length = len(text)
    while index < length:
        if "; " in delimiters and text.startswith("; ", index):
            end = index + 2
            if end < length:
                boundaries.append(end)
            token_start = end
            index = end
            continue
        if "-" in delimiters and text[index] == "-":
            current = text[token_start:index]
            if _RAW_RESIDUE_ENTRY_RE.fullmatch(
                current
            ) and not _RAW_CUSTOM_ENTRY_PREFIX_RE.match(current) and (
                _raw_residue_label_starts_at(text, index + 1)
            ):
                end = index + 1
                if end < length:
                    boundaries.append(end)
                token_start = end
        index += 1
    return _slice_atoms(text, boundaries)


def _atomize_content(
    label: str, text: str, break_delimiters: Sequence[str]
) -> List[str]:
    if label == "Residues":
        return _atomize_residues(text, break_delimiters)
    return _split_at_delimiters(text, break_delimiters)


def _continuation_bodies(atom: str, available: int) -> List[str]:
    if available < 3:
        raise CLIError(
            "USER record width is too small to continue an overlong token "
            "with backslash markers"
        )
    first_capacity = available - 1
    continuation_capacity = available - 2
    final_capacity = available - 1
    bodies: List[str] = []
    remaining = atom
    first = remaining[:first_capacity]
    remaining = remaining[first_capacity:]
    bodies.append(first + _CONTINUATION_MARKER)
    while len(remaining) > final_capacity:
        chunk = remaining[:continuation_capacity]
        remaining = remaining[continuation_capacity:]
        bodies.append(
            _CONTINUATION_MARKER + chunk + _CONTINUATION_MARKER
        )
    bodies.append(_CONTINUATION_MARKER + remaining)
    return bodies


def wrap_user_record(
    label: str,
    content: str,
    break_delimiters: Sequence[str],
    width: int = 80,
    *,
    atoms: Optional[Sequence[str]] = None,
) -> List[str]:
    """Wrap a PDB ``USER`` record body to ``width`` columns on safe boundaries.

    ``content`` is the logical record content.  When it carries structured
    atom boundaries (``_HeaderContent``) or ``atoms`` is supplied, those
    atomic tokens are wrapped without splitting inside a token; otherwise the
    delimiter occurrences are used as boundaries (with residue-token-aware
    handling for the ``Residues`` label).  Normal short content returns one
    unchanged ``USER`` line.  Overlong atoms use the backslash continuation
    convention documented in the module docstring.

    Raw ``content`` without structured boundaries is a best-effort fallback:
    it has no information about token boundaries, so hyphenated ``custom:``
    IDs followed by a label-like suffix (for example ``1custom:A-2B-3K``) are
    ambiguous between one custom token and several residue labels.  The
    fallback keeps such hyphenated ``custom:`` IDs together (longest
    custom-ID interpretation) and may therefore keep what were separate
    labels in one atom; CLI callers must supply structured atoms built from
    resolved residue tokens for exact wrapping.
    """
    if isinstance(content, str):
        text = content
    else:
        text = str(content)
    if CONTROL_CHARS_RE.search(text):
        raise CLIError(
            "refusing to write PDB USER {} record with embedded control "
            "characters".format(label)
        )
    prefix = "USER  {} : ".format(label)
    available = width - len(prefix)
    if available < 1:
        available = 1
    raw_atoms = atoms if atoms is not None else getattr(content, "_atoms", None)
    if raw_atoms is not None:
        atom_list = [str(atom) for atom in raw_atoms]
        if "".join(atom_list) != str(text):
            raise CLIError(
                "USER {} record atom boundaries do not match its content".format(
                    label
                )
            )
    else:
        atom_list = _atomize_content(label, str(text), break_delimiters)
    if any(len(atom) > available for atom in atom_list) and available < 3:
        raise CLIError(
            "refusing to write PDB USER {} record: width {} is too small "
            "for an overlong token continuation".format(label, width)
        )
    line_bodies: List[str] = []
    current = ""
    for atom in atom_list:
        if len(atom) <= available:
            if current and len(current) + len(atom) > available:
                line_bodies.append(current)
                current = ""
            current += atom
        else:
            if current:
                line_bodies.append(current)
                current = ""
            line_bodies.extend(_continuation_bodies(atom, available))
    if current or not line_bodies:
        line_bodies.append(current)
    return [prefix + body + "\n" for body in line_bodies]


def format_map_entry(
    info: ResidueInfo,
    position: int,
    stereoisomer: Optional[str] = None,
) -> str:
    """Format one modified-residue map entry for the PDB header.

    ``stereoisomer="alternate"`` appends ``,stereoisomer=alternate`` inside
    the entry parentheses; default and omitted selections are unchanged.
    """
    if info.kind == "alias":
        equivalent = info.equivalent_to or info.resolved_key
        return "{position}={token}({pdb},alias_of={equivalent})".format(
            position=position,
            token=info.input_key,
            pdb=info.pdb_name,
            equivalent=equivalent,
        )
    method = info.method
    if method is None and info.kind == "custom":
        method = "custom"
    site_part = ",site={}".format(info.site) if info.site else ""
    token = info.input_key
    if info.kind == "ccd" and info.resolved_key:
        token = info.resolved_key
    stereoisomer_part = (
        ",stereoisomer=alternate"
        if stereoisomer == "alternate"
        else ""
    )
    return (
        "{position}={token}({pdb},parent={parent},method={method}{site}"
        "{stereoisomer})".format(
            position=position,
            token=token,
            pdb=info.pdb_name,
            parent=info.parent,
            method=method,
            site=site_part,
            stereoisomer=stereoisomer_part,
        )
    )


def build_map_entries(
    token_infos: Sequence[ResidueInfo],
    cap: int,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> List[str]:
    """Build formatted map entries for all non-standard residue tokens."""
    offset = 1 if cap in (1, 2) else 0
    stereoisomer_map = stereoisomers or {}
    entries = []
    for info in token_infos:
        if info.kind == "standard":
            continue
        position = offset + info.position + 1
        entries.append(
            format_map_entry(
                info,
                position,
                stereoisomer_map.get(info.position),
            )
        )
    return entries


def _residue_label_atoms(labels: Sequence[str]) -> List[str]:
    if not labels:
        return []
    atoms = [label + "-" for label in labels[:-1]]
    atoms.append(labels[-1])
    return atoms


def _split_map_entry_atoms(entry: str) -> List[str]:
    atoms: List[str] = []
    start = 0
    for index, character in enumerate(entry):
        if character == ",":
            atoms.append(entry[start : index + 1])
            start = index + 1
    atoms.append(entry[start:])
    return atoms


def _map_entry_atoms(entries: Sequence[str]) -> List[str]:
    atoms: List[str] = []
    for index, entry in enumerate(entries):
        parts = _split_map_entry_atoms(entry)
        if index < len(entries) - 1:
            parts[-1] += "; "
        atoms.extend(parts)
    return atoms


def _wrap_record(label: str, content: str, delimiters: Sequence[str]) -> List[str]:
    return compat.call_legacy(
        "_wrap_user_record",
        globals(),
        "wrap_user_record",
        label,
        content,
        break_delimiters=delimiters,
    )


def build_pdb_header(
    standard_only: bool,
    capped_sequence: Sequence[str],
    token_infos: Sequence[ResidueInfo],
    cap: int,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> str:
    """Build PDB ``USER`` header records for a single-chain build."""
    timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
    label_entries = [
        "{}{}".format(index + 1, key) for index, key in enumerate(capped_sequence)
    ]
    sequence_content = "-".join(label_entries)
    if CONTROL_CHARS_RE.search(sequence_content):
        raise CLIError(
            "refusing to write PDB USER Sequence record with embedded control "
            "characters"
        )
    residue_atoms = _residue_label_atoms(label_entries)
    if standard_only:
        # The trailing space preserves the historical standard-only record
        # style while routing long sequences through the shared wrapper.
        content_text = sequence_content + " "
        if residue_atoms:
            residue_atoms[-1] += " "
        else:
            residue_atoms = [content_text]
        lines = _wrap_record(
            "Sequence",
            _HeaderContent(content_text, residue_atoms),
            delimiters=("-",),
        )
        lines.append("USER  generated at {} \n".format(timestamp))
        return "".join(lines)

    lines = _wrap_record(
        "Residues",
        _HeaderContent(sequence_content, residue_atoms),
        delimiters=("-",),
    )
    entries = build_map_entries(
        token_infos, cap, stereoisomers=stereoisomers
    )
    map_content = "; ".join(entries)
    lines += _wrap_record(
        "Map",
        _HeaderContent(map_content, _map_entry_atoms(entries)),
        delimiters=("; ", ","),
    )
    lines.append("USER  generated at {} \n".format(timestamp))
    return "".join(lines)


def build_multi_chain_pdb_header(
    chain_meta: Sequence[Dict[str, Any]], models: int
) -> str:
    """Build PDB ``USER`` header records for a multi-chain/multi-model build."""
    timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
    residues_parts: List[str] = []
    residue_atoms: List[str] = []
    map_entries: List[str] = []
    chain_count = len(chain_meta)
    for chain_index, meta in enumerate(chain_meta):
        chain_key = encode_chain_id(meta["chain_id"])
        capped = meta["capped_sequence"]
        stereoisomer_map = meta.get("stereoisomers") or {}
        labels = [
            "{}{}".format(index + 1, key) for index, key in enumerate(capped)
        ]
        residues_parts.append(
            "{}={}".format(chain_key, "-".join(labels))
        )
        prefix = chain_key + "="
        if not labels:
            suffix = "; " if chain_index < chain_count - 1 else ""
            residue_atoms.append(prefix + suffix)
        else:
            for label_index, label in enumerate(labels):
                text = (prefix if label_index == 0 else "") + label
                if label_index < len(labels) - 1:
                    suffix = "-"
                elif chain_index < chain_count - 1:
                    suffix = "; "
                else:
                    suffix = ""
                residue_atoms.append(text + suffix)
        offset = 1 if meta["cap"] in (1, 2) else 0
        for info in meta["token_infos"]:
            if info.kind == "standard":
                continue
            position = offset + info.position + 1
            map_entries.append(
                "{}:{}".format(
                    chain_key,
                    format_map_entry(
                        info,
                        position,
                        stereoisomer_map.get(info.position),
                    ),
                )
            )
    residue_content = "; ".join(residues_parts)
    lines = _wrap_record(
        "Residues",
        _HeaderContent(residue_content, residue_atoms),
        delimiters=("-", "; "),
    )
    if map_entries:
        map_content = "; ".join(map_entries)
        lines += _wrap_record(
            "Map",
            _HeaderContent(map_content, _map_entry_atoms(map_entries)),
            delimiters=("; ", ","),
        )
    if models > 1:
        lines.append("USER  Models : {} \n".format(models))
    lines.append("USER  generated at {} \n".format(timestamp))
    return "".join(lines)
