"""PeptideConstructor command line interface package.

The historical monolithic :mod:`PeptideConstructor.PCcli` module is now a thin
compatibility shim re-exporting the public entry point and legacy helpers from
this package.  ``main`` owns argument dispatch and error-to-exit-code mapping;
command implementations live in cohesive submodules, and ``seq2pep`` remains
available as the historical CLI convenience re-export.
"""

from __future__ import annotations

import json
import sys
from typing import Any, Callable, Dict, Optional, Sequence

from .. import __version__
from ..api import seq2pep
from . import append as append_module
from . import build as build_module
from . import common as common_module
from . import compat
from . import list_show as list_show_module
from . import validate as validate_module
from .common import CLIError, SUBCOMMANDS
from .parsers import create_build_parser, create_root_parser

__all__ = ["CLIError", "main", "seq2pep"]

_COMMAND_HANDLERS: Dict[str, Callable[[Any], int]] = {
    "build": build_module.command_build,
    "append": append_module.command_append,
    "validate": validate_module.command_validate,
    "list": list_show_module.command_list,
    "show": list_show_module.command_show,
}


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


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the PCcli command line interface and return an exit code."""
    arguments = list(sys.argv[1:]) if argv is None else list(argv)
    root_parser = create_root_parser()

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

    is_subcommand = first in SUBCOMMANDS
    parser = root_parser if is_subcommand else create_build_parser()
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
