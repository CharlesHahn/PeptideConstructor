"""Sequence/token parsing and secondary-structure preset parsing.

This module turns raw CLI or spec residue values into resolved
:class:`~PeptideConstructor.cli.catalog.ResidueInfo` tokens and parses
secondary structure presets.  Strict JSON spec/rotamers loading lives in
:mod:`PeptideConstructor.cli.spec`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional

from . import catalog as catalog_module
from . import compat
from .catalog import ResidueInfo
from .common import (
    ASCII_LETTERS_RE,
    CAPS,
    CCD_PREFIX,
    CLIError,
    CUSTOM_PREFIX,
    ONE_LETTER_RE,
    PRESET_SET,
    TOKEN_SPLIT_RE,
    format_suggestions,
)


@dataclass
class ParsedSequence:
    """Result of parsing a sequence string or token list."""

    api_sequence: Any
    input_value: Any
    tokens: List[ResidueInfo]
    is_legacy: bool
    standard_only: bool

    @property
    def length(self) -> int:
        return len(self.api_sequence)


def _catalog_metadata_index(catalog: Any) -> Dict[str, Dict[str, Any]]:
    return compat.call_legacy(
        "_metadata_index",
        vars(catalog_module),
        "metadata_index",
        catalog,
    )


def _catalog_safe_suggestions(catalog: Any, token: str) -> List[str]:
    return compat.call_legacy(
        "_safe_suggestions",
        vars(catalog_module),
        "safe_suggestions",
        catalog,
        token,
    )


def _resolve_token(
    token: str,
    position: int,
    catalog: Any,
    meta_index: Dict[str, Dict[str, Any]],
    prefix: str,
) -> ResidueInfo:
    return compat.call_legacy(
        "_resolve_known_token",
        vars(catalog_module),
        "resolve_known_token",
        token,
        position,
        catalog,
        meta_index,
        prefix,
    )


def parse_token(
    token: str,
    position: int,
    catalog: Any,
    meta_index: Dict[str, Dict[str, Any]],
    prefix: str,
) -> ResidueInfo:
    """Validate and resolve one residue token into catalog metadata."""
    position_1 = position + 1
    if token == "":
        raise CLIError(
            "{}invalid residue token at position {}: token must not be empty".format(
                prefix, position_1
            )
        )
    if token in CAPS:
        raise CLIError(
            "{}invalid residue token {!r} at position {}: ACE and NME are terminal "
            "caps and cannot be sequence items; control capping with --cap "
            "(0: none, 1: ACE+NME, 2: ACE only, 3: NME only)".format(
                prefix, token, position_1
            )
        )
    if token.startswith(CCD_PREFIX):
        ccd_id = token[len(CCD_PREFIX):]
        if not ccd_id or not ccd_id.strip():
            raise CLIError(
                "{}invalid residue token {!r} at position {}: CCD residue keys "
                "must include a component ID after 'ccd:' (use 'ccd:<ID>' such "
                "as 'ccd:SEP')".format(prefix, token, position_1)
            )
        return _resolve_token(token, position, catalog, meta_index, prefix)
    if token.startswith(CUSTOM_PREFIX):
        custom_id = token[len(CUSTOM_PREFIX):]
        if not custom_id or not custom_id.strip():
            raise CLIError(
                "{}invalid residue token {!r} at position {}: custom residue keys "
                "must include an ID after 'custom:' (use 'custom:<ID>')".format(
                    prefix, token, position_1
                )
            )
        return _resolve_token(token, position, catalog, meta_index, prefix)
    if ONE_LETTER_RE.match(token):
        return _resolve_token(token, position, catalog, meta_index, prefix)
    if ":" in token:
        return _resolve_token(token, position, catalog, meta_index, prefix)
    # Multi-letter bare token (e.g. "AKSK" or "MYRES" inside a token list).
    suggestions = [
        item
        for item in _catalog_safe_suggestions(catalog, token)
        if item.startswith(CUSTOM_PREFIX)
    ]
    message = (
        "{}invalid residue token {!r} at position {}: multi-letter tokens without "
        "':' are not residue keys; use single-letter standard codes, a built-in "
        "'parent:method' key (e.g. 'S:phosphorylation'), or 'custom:<ID>' for "
        "custom residues, or 'ccd:<ID>' for a CCD component (a bare letters-only "
        "string such as 'AKSK' is treated as a legacy one-letter sequence)".format(
            prefix, token, position_1
        )
    )
    message += format_suggestions(suggestions)
    raise CLIError(message)


def parse_sequence_value(
    value: Any, catalog: Any, prefix: str = ""
) -> ParsedSequence:
    """Parse a sequence string or list of residue tokens."""
    if isinstance(value, (list, tuple)):
        if len(value) == 0:
            raise CLIError(
                "{}sequence must not contain an empty residue list".format(prefix)
            )
        meta_index = _catalog_metadata_index(catalog)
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
                compat.call_legacy(
                    "_parse_token",
                    globals(),
                    "parse_token",
                    token,
                    index,
                    catalog,
                    meta_index,
                    prefix,
                )
            )
        tokens_list = [info.input_key for info in tokens]
        standard_only = all(info.kind == "standard" for info in tokens)
        return ParsedSequence(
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

    if ASCII_LETTERS_RE.fullmatch(stripped):
        # Historical one-letter sequence mode; validate every character so bad
        # letters report a 1-based position and catalog suggestions, then pass
        # the stripped letters-only string through unchanged.
        meta_index = _catalog_metadata_index(catalog)
        tokens = [
            compat.call_legacy(
                "_parse_token",
                globals(),
                "parse_token",
                char,
                index,
                catalog,
                meta_index,
                prefix,
            )
            for index, char in enumerate(stripped)
        ]
        return ParsedSequence(
            api_sequence=stripped,
            input_value=value,
            tokens=tokens,
            is_legacy=True,
            standard_only=True,
        )

    raw_tokens = TOKEN_SPLIT_RE.split(stripped)
    if all(token == "" for token in raw_tokens):
        raise CLIError(
            "{}sequence must not be empty or contain only separators".format(prefix)
        )
    if any(token == "" for token in raw_tokens):
        raise CLIError(
            "{}sequence contains an empty residue token; check commas and "
            "whitespace separators".format(prefix)
        )
    meta_index = _catalog_metadata_index(catalog)
    tokens = [
        compat.call_legacy(
            "_parse_token",
            globals(),
            "parse_token",
            token,
            index,
            catalog,
            meta_index,
            prefix,
        )
        for index, token in enumerate(raw_tokens)
    ]
    standard_only = all(info.kind == "standard" for info in tokens)
    return ParsedSequence(
        api_sequence=[info.input_key for info in tokens],
        input_value=value,
        tokens=tokens,
        is_legacy=False,
        standard_only=standard_only,
    )


def legacy_residue_infos(
    sequence_string: str,
    catalog: Any,
    prefix: str = "",
) -> List[ResidueInfo]:
    """Resolve legacy one-letter sequence characters to residue metadata."""
    meta_index = _catalog_metadata_index(catalog)
    return [
        compat.call_legacy(
            "_parse_token",
            globals(),
            "parse_token",
            char,
            index,
            catalog,
            meta_index,
            prefix,
        )
        for index, char in enumerate(sequence_string)
    ]


def capped_sequence_tokens(api_sequence: Any, cap: int) -> List[str]:
    """Return the display tokens for a sequence with the requested cap mode."""
    residues = list(api_sequence)
    if cap == 1:
        return ["ACE"] + residues + ["NME"]
    if cap == 2:
        return ["ACE"] + residues
    if cap == 3:
        return residues + ["NME"]
    return residues


def parse_cli_ss(value: Optional[str], n_residues: int) -> Optional[Any]:
    """Parse a CLI secondary-structure preset string."""
    if value is None:
        return None
    if not isinstance(value, str):
        raise CLIError("--ss must be a string")
    text = value.strip()
    if not text:
        raise CLIError("secondary structure must not be empty")
    if text in PRESET_SET:
        return text
    tokens = TOKEN_SPLIT_RE.split(text)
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
        if token not in PRESET_SET:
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
