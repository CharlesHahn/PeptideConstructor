"""PeptideConstructor command line interface package.

The historical monolithic :mod:`PeptideConstructor.PCcli` module is now a thin
compatibility shim re-exporting the public entry point and legacy helpers from
this package.  ``main`` owns argument dispatch and error-to-exit-code mapping;
command implementations live in cohesive submodules, and ``seq2pep`` remains
available as the historical CLI convenience re-export.
"""

from __future__ import annotations

import argparse
import difflib
import json
import re
import sys
from typing import Any, Callable, Dict, Optional, Sequence, Tuple

from .. import __version__
from ..api import seq2pep
from . import append as append_module
from . import build as build_module
from . import common as common_module
from . import compat
from . import list_show as list_show_module
from . import validate as validate_module
from .common import CLIError, SUBCOMMANDS
from .parsers import (
    create_build_parser,
    create_command_parser,
    create_root_parser,
)

__all__ = ["CLIError", "main", "seq2pep"]

_COMMAND_HANDLERS: Dict[str, Callable[[Any], int]] = {
    "build": build_module.command_build,
    "append": append_module.command_append,
    "validate": validate_module.command_validate,
    "list": list_show_module.command_list,
    "show": list_show_module.command_show,
}

_GLOBAL_FLAG_TOKENS = frozenset(
    ("-q", "--quiet", "-v", "--verbose", "--dry-run")
)
_NEGATIVE_NUMBER_RE = re.compile(r"^-\d+$|^-\d*\.\d+$")
_HELP_OPTION_NAMES = frozenset(("-h", "--help"))
_VERSION_OPTION_NAMES = frozenset(("--version",))


def _print_error(message: str) -> None:
    compat.call_legacy(
        "_print_error", vars(common_module), "print_error", message
    )


def _resolve_handler(args: Any, is_subcommand: bool) -> Callable[[Any], int]:
    if is_subcommand:
        handlers = compat.resolve_legacy(
            "_COMMAND_HANDLERS", globals(), "_COMMAND_HANDLERS"
        )
        return handlers[args.command]
    return compat.resolve_legacy(
        "_command_build", vars(build_module), "command_build"
    )


def _system_exit_code(exc: SystemExit) -> int:
    code = exc.code
    if code is None:
        return 0
    if isinstance(code, int):
        return code
    return 1


def _extract_leading_global_flags(
    arguments: Sequence[str],
) -> Tuple[list, list]:
    """Move leading global flags ahead of the subcommand into the flag list."""
    flags = []
    index = 0
    while index < len(arguments):
        token = arguments[index]
        if token == "--":
            break
        if token in _GLOBAL_FLAG_TOKENS:
            flags.append(token)
            index += 1
            continue
        if (
            token.startswith("-")
            and not token.startswith("--")
            and len(token) > 1
            and set(token[1:]) <= {"q", "v"}
        ):
            flags.append(token)
            index += 1
            continue
        break
    return flags, list(arguments[index:])


def _unknown_command_error(
    root_parser: argparse.ArgumentParser, name: str
) -> None:
    candidates = list(SUBCOMMANDS) + ["help"]
    matches = difflib.get_close_matches(name, candidates, n=1, cutoff=0.6)
    if matches:
        suffix = "did you mean '{}'?".format(matches[0])
    else:
        suffix = "supported commands: {}".format(
            ", ".join(tuple(SUBCOMMANDS) + ("help",))
        )
    root_parser.error("unknown command '{}' ({})".format(name, suffix))


def _print_version() -> None:
    print("PCcli {}".format(__version__))


def _handle_help_command(
    tokens: Sequence[str], root_parser: argparse.ArgumentParser
) -> None:
    if not tokens:
        root_parser.print_help()
        return
    first = tokens[0]
    if first in _HELP_OPTION_NAMES:
        root_parser.print_help()
        return
    if first in _VERSION_OPTION_NAMES:
        _print_version()
        return
    if first == "help":
        root_parser.print_help()
        return
    if first in SUBCOMMANDS:
        if len(tokens) > 1:
            extras = tokens[1:]
            if all(token in _HELP_OPTION_NAMES for token in extras):
                create_command_parser(first).print_help()
                return
            root_parser.error(
                "unrecognized arguments: {}".format(" ".join(extras))
            )
        create_command_parser(first).print_help()
        return
    if first.startswith("-"):
        root_parser.error(
            "unrecognized arguments: {}".format(" ".join(tokens))
        )
    _unknown_command_error(root_parser, first)


def _resolve_invocation(
    global_flags: Sequence[str],
    rest: Sequence[str],
    root_parser: argparse.ArgumentParser,
) -> Optional[Tuple[argparse.ArgumentParser, list, Optional[str], bool]]:
    """Choose the parser and argv for a validated invocation.

    Returns ``None`` when root help or version output has already been
    printed.  Unknown commands raise ``SystemExit`` through ``parser.error``.
    """
    if not rest:
        parser = create_build_parser()
        return parser, list(global_flags), None, False
    first = rest[0]
    if first in _HELP_OPTION_NAMES:
        root_parser.print_help()
        return None
    if first in _VERSION_OPTION_NAMES:
        _print_version()
        return None
    if first == "help":
        _handle_help_command(rest[1:], root_parser)
        return None
    if first in SUBCOMMANDS:
        parser = create_command_parser(first)
        return parser, list(global_flags) + list(rest[1:]), first, True
    if first.startswith("-"):
        parser = create_build_parser()
        return parser, list(global_flags) + list(rest), None, False
    _unknown_command_error(root_parser, first)
    return None


def _action_takes_value(action: argparse.Action) -> bool:
    return action.nargs != 0


def _is_option_value_token(token: str) -> bool:
    """Return True when ``token`` is consumed as a value by a prior option."""
    if token == "-":
        return True
    if not token.startswith("-"):
        return True
    return bool(_NEGATIVE_NUMBER_RE.match(token))


def _scan_argv_options(
    parser: argparse.ArgumentParser, argv: Sequence[str]
) -> Tuple[list, bool]:
    """Pre-scan argv for unknown option tokens before argparse validation.

    Returns ``(unknown_tokens, help_or_version_seen)``.  The scan understands
    ``--opt=value``, attached short-option values (``-sAK``), options that
    consume a separate value (so values like ``-1`` or ``-`` are not mistaken
    for options), combined short flags (``-qv``), and the ``--`` terminator.
    """
    known = {
        option: action
        for action in getattr(parser, "_actions", [])
        for option in action.option_strings
    }
    short_value_options = sorted(
        (
            option
            for option, action in known.items()
            if option.startswith("-")
            and not option.startswith("--")
            and _action_takes_value(action)
        ),
        key=len,
        reverse=True,
    )
    single_char_no_value = {
        option
        for option, action in known.items()
        if option.startswith("-")
        and not option.startswith("--")
        and len(option) == 2
        and not _action_takes_value(action)
    }
    unknown = []
    help_or_version = False
    index = 0
    total = len(argv)
    while index < total:
        token = argv[index]
        if token == "--":
            break
        if token == "-" or _NEGATIVE_NUMBER_RE.match(token):
            index += 1
            continue
        if not token.startswith("-"):
            index += 1
            continue
        if token.startswith("--"):
            name, separator, _value = token.partition("=")
            action = known.get(name)
            if action is None:
                unknown.append(name)
                index += 1
                continue
            if (
                name in _HELP_OPTION_NAMES
                or name in _VERSION_OPTION_NAMES
                or isinstance(
                    action, (argparse._HelpAction, argparse._VersionAction)
                )
            ):
                help_or_version = True
                index += 1
                continue
            index += 1
            if _action_takes_value(action) and not separator:
                if index < total and _is_option_value_token(argv[index]):
                    index += 1
            continue
        action = known.get(token)
        if action is not None:
            if (
                token in _HELP_OPTION_NAMES
                or token in _VERSION_OPTION_NAMES
                or isinstance(
                    action, (argparse._HelpAction, argparse._VersionAction)
                )
            ):
                help_or_version = True
                index += 1
                continue
            index += 1
            if _action_takes_value(action):
                if index < total and _is_option_value_token(argv[index]):
                    index += 1
            continue
        matched_prefix = None
        for option in short_value_options:
            if token.startswith(option) and len(token) > len(option):
                matched_prefix = option
                break
        if matched_prefix is not None:
            index += 1
            continue
        body = token[1:]
        if body and all(
            ("-" + character) in single_char_no_value for character in body
        ):
            if "h" in body:
                help_or_version = True
            index += 1
            continue
        unknown.append(token)
        index += 1
    return unknown, help_or_version


def _suggest_option(
    parser: argparse.ArgumentParser, token: str
) -> Optional[str]:
    if not token.startswith("-"):
        return None
    options = []
    seen = set()
    for action in getattr(parser, "_actions", []):
        for option in action.option_strings:
            if option not in seen:
                seen.add(option)
                options.append(option)
    prefix_matches = [
        option
        for option in options
        if option.startswith(token) and len(option) > len(token)
    ]
    if prefix_matches:
        return min(prefix_matches, key=len)
    pool = (
        [option for option in options if option.startswith("--")]
        if token.startswith("--")
        else options
    )
    matches = difflib.get_close_matches(token, pool, n=1, cutoff=0.75)
    return matches[0] if matches else None


def _precheck_invocation(
    parser: argparse.ArgumentParser,
    argv: Sequence[str],
    command_name: Optional[str],
) -> None:
    unknown, help_or_version = _scan_argv_options(parser, argv)
    if help_or_version or not unknown:
        return
    if command_name in ("list", "show") and any(
        token == "--dry-run" or token.startswith("--dry-run=")
        for token in unknown
    ):
        parser.error(
            "--dry-run is not supported for '{}'".format(command_name)
        )
    message = "unrecognized arguments: {}".format(" ".join(unknown))
    if len(unknown) == 1:
        suggestion = _suggest_option(parser, unknown[0])
        if suggestion:
            message += " (did you mean '{}'?)".format(suggestion)
    parser.error(message)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the PCcli command line interface and return an exit code."""
    arguments = list(sys.argv[1:]) if argv is None else list(argv)
    root_parser = create_root_parser()

    if not arguments:
        root_parser.print_help()
        return 0

    global_flags, rest = _extract_leading_global_flags(arguments)
    try:
        invocation = _resolve_invocation(global_flags, rest, root_parser)
    except SystemExit as exc:
        return _system_exit_code(exc)
    if invocation is None:
        return 0
    parser, parse_arguments, command_name, is_subcommand = invocation

    try:
        _precheck_invocation(parser, parse_arguments, command_name)
        args = parser.parse_args(parse_arguments)
        if getattr(args, "quiet", False) and getattr(args, "verbose", False):
            parser.error("--quiet and --verbose are mutually exclusive")
    except SystemExit as exc:
        return _system_exit_code(exc)

    try:
        handler = _resolve_handler(args, is_subcommand)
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
