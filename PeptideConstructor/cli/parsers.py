"""Argument parser builders for the PCcli command line interface.

All subcommand and legacy build argument definitions live here so the entry
point module only handles dispatch and error reporting.  Parsers disable
option abbreviation (``allow_abbrev=False``), accept the shared global/CCD/
validation flags, and expose standalone command parsers via
:func:`create_command_parser` so subcommand errors always print the
subcommand usage line.
"""

from __future__ import annotations

import argparse
import math
import textwrap
from typing import Any, Optional, Sequence

from .. import __version__
from .common import OUTPUT_FORMATS, TERMINI

REPORT_FORMATS = ("text", "json")
LIST_FORMATS = ("table", "json", "csv")
CAP_MODES = (
    ("none", 0),
    ("ace_nme", 1),
    ("ace", 2),
    ("nme", 3),
)
_CAP_NAME_TO_MODE = dict(CAP_MODES)
_CAP_CHOICES_TEXT = "0, 1, 2, 3, none, ace_nme, ace, nme"


class _HelpFormatter(argparse.HelpFormatter):
    """Help formatter that wraps text but preserves intentional line breaks."""

    def _fill_text(self, text: str, width: int, indent: str) -> str:
        lines = []
        for raw_line in text.splitlines():
            if not raw_line.strip():
                lines.append("")
                continue
            leading = raw_line[: len(raw_line) - len(raw_line.lstrip())]
            content = raw_line.strip()
            wrapped = textwrap.fill(
                content,
                width=max(width - len(leading), 11),
                initial_indent=indent + leading,
                subsequent_indent=indent + leading,
                break_on_hyphens=False,
                break_long_words=False,
            )
            lines.append(wrapped)
        return "\n".join(lines)

    def _split_lines(self, text: str, width: int) -> list:
        return textwrap.wrap(
            text,
            width,
            break_on_hyphens=False,
            break_long_words=False,
        )


class _PCcliArgumentParser(argparse.ArgumentParser):
    """ArgumentParser enforcing the global quiet/verbose mutual exclusion."""

    def parse_known_args(self, args=None, namespace=None):
        parsed, extras = super().parse_known_args(args, namespace)
        if getattr(parsed, "quiet", False) and getattr(
            parsed, "verbose", False
        ):
            self.error("--quiet and --verbose are mutually exclusive")
        return parsed, extras


def _invalid_choice_message(
    text: Any, valid: Sequence[str]
) -> str:
    choices = ", ".join("'{}'".format(value) for value in valid)
    return "invalid choice: {!r} (choose from {})".format(str(text), choices)


def _normalized_choice_arg(
    text: str, valid: Sequence[str]
) -> str:
    raw = str(text).strip()
    normalized = raw.lower()
    if normalized not in valid:
        raise argparse.ArgumentTypeError(
            _invalid_choice_message(raw, valid)
        )
    return normalized


def positive_int_arg(text: str) -> int:
    """argparse type for positive integers (``--models``)."""
    try:
        value = int(text)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError(
            "models must be an integer >= 1"
        ) from None
    if value < 1:
        raise argparse.ArgumentTypeError("models must be an integer >= 1")
    return value


def nonnegative_int_arg(text: str) -> int:
    """argparse type for 0-based non-negative model indexes."""
    try:
        value = int(text)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError(
            "model index must be an integer >= 0"
        ) from None
    if value < 0:
        raise argparse.ArgumentTypeError(
            "model index must be an integer >= 0"
        )
    return value


def nonnegative_finite_float_arg(text: str) -> float:
    """argparse type for finite non-negative floats (``--spacing``)."""
    try:
        value = float(text)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError(
            "spacing must be a finite real number >= 0"
        ) from None
    if not math.isfinite(value) or value < 0.0:
        raise argparse.ArgumentTypeError(
            "spacing must be a finite real number >= 0"
        )
    return value


def terminus_arg(text: str) -> str:
    """argparse type normalizing ``--terminus`` input."""
    return str(text).strip().upper()


def force_field_arg(text: str) -> str:
    """argparse type for ``--optimize`` force fields (case-insensitive)."""
    normalized = str(text).strip().upper()
    if normalized not in ("MMFF94", "UFF"):
        raise argparse.ArgumentTypeError(
            "optimize force field must be MMFF94 or UFF"
        )
    return normalized


def max_iters_arg(text: str) -> int:
    """argparse type for positive optimizer iteration counts."""
    try:
        value = int(text)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError(
            "--max-iters must be an integer >= 1"
        ) from None
    if value < 1:
        raise argparse.ArgumentTypeError(
            "--max-iters must be an integer >= 1"
        )
    return value


def layout_arg(text: str) -> str:
    """argparse type for chain layout, normalized to lowercase."""
    normalized = str(text).strip().lower()
    if normalized not in ("x", "origin"):
        raise argparse.ArgumentTypeError("layout must be 'x' or 'origin'")
    return normalized


def structure_format_arg(text: str) -> str:
    """argparse type normalizing structure formats (pdb/mmcif)."""
    return _normalized_choice_arg(text, OUTPUT_FORMATS)


def format_arg(text: str) -> str:
    """Alias of :func:`structure_format_arg` for structure format options."""
    return structure_format_arg(text)


def report_format_arg(text: str) -> str:
    """argparse type normalizing text/json report formats."""
    return _normalized_choice_arg(text, REPORT_FORMATS)


def list_format_arg(text: str) -> str:
    """argparse type normalizing table/json/csv list output formats."""
    return _normalized_choice_arg(text, LIST_FORMATS)


def cap_arg(text: str) -> int:
    """argparse type accepting cap mode numbers or case-insensitive names."""
    raw = str(text).strip()
    lowered = raw.lower()
    if lowered in _CAP_NAME_TO_MODE:
        return _CAP_NAME_TO_MODE[lowered]
    try:
        value = int(raw)
    except (TypeError, ValueError):
        value = None
    if value is not None and value in (0, 1, 2, 3):
        return value
    raise argparse.ArgumentTypeError(
        "invalid choice: {!r} (choose from {})".format(raw, _CAP_CHOICES_TEXT)
    )


# ---------------------------------------------------------------------------
# Shared argument groups
# ---------------------------------------------------------------------------


def _add_version_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--version",
        action="version",
        version="PCcli {}".format(__version__),
    )


def add_global_arguments(
    parser: argparse.ArgumentParser,
    include_dry_run: bool = False,
    dry_run_help: Optional[str] = None,
) -> None:
    """Add ``--quiet``/``--verbose`` and optional ``--dry-run`` flags."""
    parser.add_argument(
        "-q",
        "--quiet",
        dest="quiet",
        action="store_true",
        default=False,
        help=(
            "suppress informational stdout (success banner/notes); warnings "
            "and errors still go to stderr"
        ),
    )
    parser.add_argument(
        "-v",
        "--verbose",
        dest="verbose",
        action="store_true",
        default=False,
        help="print effective settings to stderr",
    )
    if include_dry_run:
        parser.add_argument(
            "--dry-run",
            dest="dry_run",
            action="store_true",
            default=False,
            help=dry_run_help or "print the resolved plan without writing files",
        )


def _add_standard_arguments(
    parser: argparse.ArgumentParser,
    *,
    include_dry_run: bool,
    dry_run_help: Optional[str] = None,
) -> None:
    add_global_arguments(
        parser, include_dry_run=include_dry_run, dry_run_help=dry_run_help
    )
    _add_version_argument(parser)


_CCD_CACHE_HELP = (
    "directory holding wwPDB CCD <ID>.cif cache files for 'ccd:<ID>' "
    "residue keys (default: PEPTIDECONSTRUCTOR_CCD_CACHE or the user cache "
    "directory; created only when a fetched CIF is written)"
)
_CCD_OFFLINE_HELP = (
    "never access the network for 'ccd:<ID>' residues; missing cache entries "
    "raise an error"
)
_CCD_ONLINE_HELP = (
    "allow network access for ccd:<ID> when cached CIF missing (overrides "
    "spec ccd_offline:true in build)"
)
_LIST_CCD_CACHE_HELP = (
    "directory holding wwPDB CCD <ID>.cif cache files for 'ccd:<ID>' "
    "residue keys (default: PEPTIDECONSTRUCTOR_CCD_CACHE or the user cache "
    "directory); cached entries are listed with --include-ccd and missing "
    "entries are never fetched by list"
)
_LIST_CCD_OFFLINE_HELP = (
    "accepted for consistency with other commands; list never accesses the "
    "network and never fetches missing CCD entries (cached entries are "
    "listed with --include-ccd, missing entries are skipped)"
)
_LIST_CCD_ONLINE_HELP = (
    "accepted for consistency with other commands; list never accesses the "
    "network and never fetches missing CCD entries"
)


def add_ccd_arguments(
    parser: argparse.ArgumentParser,
    help_suffix: str = "",
    *,
    cache_help: Optional[str] = None,
    offline_help: Optional[str] = None,
    online_help: Optional[str] = None,
) -> None:
    """Add mutually exclusive ``--ccd-offline``/``--ccd-online`` and cache."""
    parser.add_argument(
        "--ccd-cache",
        dest="ccd_cache",
        default=None,
        metavar="DIR",
        help=(_CCD_CACHE_HELP if cache_help is None else cache_help)
        + help_suffix,
    )
    ccd_group = parser.add_mutually_exclusive_group()
    ccd_group.add_argument(
        "--ccd-offline",
        dest="ccd_offline",
        action="store_true",
        default=None,
        help=(_CCD_OFFLINE_HELP if offline_help is None else offline_help)
        + help_suffix,
    )
    ccd_group.add_argument(
        "--ccd-online",
        dest="ccd_online",
        action="store_true",
        default=None,
        help=(_CCD_ONLINE_HELP if online_help is None else online_help)
        + help_suffix,
    )


# ---------------------------------------------------------------------------
# Build (legacy mode shares these arguments)
# ---------------------------------------------------------------------------

_BUILD_DESCRIPTION = (
    "Build a peptide PDB or mmCIF file from a sequence or a JSON job spec "
    "(including multi-chain/multi-model specs and CCD/custom residue keys). "
    "Validation is on by default; use --no-validate to skip it. --chain-id "
    "sets the chain ID for a single-chain build; multi-chain definitions and "
    "per-chain 'offset' values are spec-only."
)

_BUILD_EPILOG = """\
Examples:
  PCcli build -s AKSK -o peptide.pdb --cap ace_nme --chain-id A
  PCcli build -s A,ccd:SEP,K -o modified.cif --format mmcif --ccd-cache ./ccd-cache
  PCcli build --spec job.json --validate --fail-on-warnings
  PCcli build -s AK -o out.pdb --dry-run --verbose
"""

_APPEND_DESCRIPTION = (
    "Append residues to the C-terminus (or prepend to the N-terminus with "
    "--terminus N), or insert residues strictly inside a chain with "
    "--insert-after RESNUM, of an existing PDB or mmCIF chain; terminal/"
    "boundary residues must be standard amino acids. Validation is on by "
    "default (--no-validate skips it). PDB input header records are preserved "
    "by default for PDB output or as mmCIF #PCHEADER comment metadata; "
    "--rewrite-header regenerates USER records for the final chain in both "
    "formats."
)

_APPEND_EPILOG = """\
Examples:
  PCcli append -i peptide.pdb -o extended.pdb -s AK
  PCcli append -i peptide.pdb -o extended.pdb -s ccd:SEP --ccd-cache ./ccd-cache --no-validate --manifest append.json
  PCcli append -i peptide.pdb -o inserted.pdb -s G --insert-after 2
  PCcli append -i peptide.pdb -o peptide.pdb -s K --in-place --no-validate
"""

_VALIDATE_DESCRIPTION = (
    "Validate backbone geometry, caps, chirality, side chains and clashes of "
    "a PDB or mmCIF file. Errors exit 1; warnings exit 0 unless "
    "--fail-on-warnings. Reports can be printed or written to a file with "
    "-o/--output."
)

_VALIDATE_EPILOG = """\
Examples:
  PCcli validate peptide.pdb
  PCcli validate peptide.pdb --all-chains --json
  PCcli validate peptide.pdb --format json --output report.json
  PCcli validate peptide.pdb --chain B --model-index 1 --fail-on-warnings
"""

_LIST_DESCRIPTION = (
    "List modified-residue library entries. With no filters a compact "
    "overview is shown; filters print a table, JSON or CSV. list never "
    "accesses the network and never fetches missing CCD entries; cached CCD "
    "entries are included only with --include-ccd."
)

_LIST_EPILOG = """\
Examples:
  PCcli list
  PCcli list --search phosphorylation --output-format json
  PCcli list --include-ccd --ccd-cache ./ccd-cache --format csv
  PCcli list --parent S --method phosphorylation
"""

_SHOW_DESCRIPTION = (
    "Show definition details for a single residue key (including "
    "'ccd:<ID>' with --ccd-cache/--ccd-offline). Use --format json or --json "
    "for machine-readable output."
)

_SHOW_EPILOG = """\
Examples:
  PCcli show A
  PCcli show S:phosphorylation --format json
  PCcli show ccd:SEP --ccd-cache ./ccd-cache
  PCcli show custom:MYRES --residue-file residues.json
"""

_ROOT_EPILOG = """\
Examples:
  PCcli build -s AKSK -o peptide.pdb --cap ace_nme --chain-id A
  PCcli append -i peptide.pdb -o extended.pdb -s AK
  PCcli validate peptide.pdb --all-chains --format json
  PCcli list --search phosphorylation --output-format json
  PCcli show ccd:SEP --ccd-cache ./ccd-cache --format json
  PCcli help build

Exit codes:
  0 success
  1 runtime/data/validation failure
  2 usage/argument error
  --fail-on-warnings exits 1 on warnings

Environment:
  PEPTIDECONSTRUCTOR_CCD_CACHE  default CCD CIF cache directory.

Shell completion scripts:
  scripts/PCcli_completion.bash
  scripts/PCcli_completion.zsh

Global flags -q/--quiet, -v/--verbose and --dry-run (build/append/validate) may be given before or after the command name.

Legacy mode: when the first argument starts with '-', arguments are treated as the build command, e.g. 'PCcli -s AKSK -o out.pdb -ss a -cap 1'. Run 'PCcli COMMAND --help' or 'PCcli help COMMAND' for command-specific options.
"""


def add_build_arguments(parser: argparse.ArgumentParser) -> None:
    """Add all options shared by legacy mode and the ``build`` subcommand."""
    parser.add_argument(
        "-s",
        "--sequence",
        dest="sequence",
        default=None,
        metavar="SEQ",
        help=(
            "one-letter sequence (legacy) or comma/whitespace-separated residue "
            "tokens such as 'A,S:phosphorylation,K', 'A,custom:MYRES,K' or "
            "'A,ccd:SEP,K'. Bare letters-only strings including 'ACE', 'NME' "
            "and 'SEP' are interpreted as legacy one-letter sequences (e.g. "
            "Ala-Cys-Glu, Asn-Met-Glu, Ser-Glu-Pro); use --cap for ACE/NME "
            "caps, 'ccd:<ID>' for CCD components, 'parent:method' for library "
            "residues, or comma/space-separated tokens for mixed sequences"
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="output",
        default=None,
        metavar="FILE",
        help=(
            "output structure file, PDB by default or mmCIF when the suffix "
            "is .cif/.mmcif or --format mmcif is given (may also be supplied "
            "by --spec)"
        ),
    )
    parser.add_argument(
        "-cap",
        "--cap",
        dest="cap",
        type=cap_arg,
        default=None,
        metavar="{0,1,2,3,none,ace_nme,ace,nme}",
        help=(
            "capping mode: none/0 none, ace_nme/1 ACE+NME, ace/2 ACE only, "
            "nme/3 NME only (case-insensitive names; default 0 unless "
            "supplied by --spec)"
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
            "secondary structure preset(s) (case-sensitive): l = keep "
            "geometry defaults, a = right-handed alpha-helix, b = beta "
            "sheet, la = left-handed helix, lb = mirror beta sheet; use one "
            "preset for all residues or one per input residue separated by "
            "commas/whitespace (e.g. 'a,b,l'); explicit (phi, psi) pairs are "
            "only accepted in a --spec file"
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
        help=(
            "JSON job spec (schema_version 1); multi-chain 'chains' "
            "definitions and per-chain 'offset' are only supported in specs"
        ),
    )
    parser.add_argument(
        "--manifest",
        dest="manifest",
        default=None,
        metavar="FILE",
        help="write a JSON manifest describing the build",
    )
    validate_group = parser.add_mutually_exclusive_group()
    validate_group.add_argument(
        "--validate",
        dest="validate_flag",
        action="store_true",
        default=False,
        help=(
            "run structure validation before writing output (default; "
            "mutually exclusive with --no-validate)"
        ),
    )
    validate_group.add_argument(
        "--no-validate",
        dest="no_validate",
        action="store_true",
        default=False,
        help=(
            "skip automatic structure validation before writing output "
            "(mutually exclusive with --validate)"
        ),
    )
    parser.add_argument(
        "--fail-on-warnings",
        dest="fail_on_warnings",
        action="store_true",
        default=False,
        help=(
            "exit 1 when validation reports warnings (requires validation; "
            "no output is written on failure)"
        ),
    )
    parser.add_argument(
        "--rotamers",
        dest="rotamers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based input residue index strings (not "
            "1-based PDB residue numbers/header positions; e.g. \"0\") to "
            "lists of finite rotamer angles; overrides a spec 'rotamers' field"
        ),
    )
    parser.add_argument(
        "--stereoisomers",
        dest="stereoisomers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based input residue index strings (not "
            "1-based PDB residue numbers/header positions; e.g. \"1\") to "
            "'default' or 'alternate' for eligible built-in library products; "
            "overrides a spec 'stereoisomers' field"
        ),
    )
    parser.add_argument(
        "--add-hydrogens",
        dest="add_hydrogens",
        action="store_true",
        default=None,
        help=(
            "add explicit hydrogens to all standard chains/models of the "
            "peptide with RDKit (uncapped standard residues only; heavy-atom "
            "coordinates unchanged)"
        ),
    )
    parser.add_argument(
        "--optimize",
        dest="optimize",
        type=force_field_arg,
        default=None,
        metavar="{MMFF94,UFF}",
        help=(
            "optimize hydrogenated coordinates with the given force field "
            "(MMFF94 or UFF, case-insensitive); implies --add-hydrogens and "
            "requires standard uncapped peptide chain(s)"
        ),
    )
    parser.add_argument(
        "--max-iters",
        dest="max_iters",
        type=max_iters_arg,
        default=None,
        metavar="N",
        help=(
            "maximum force-field minimization iterations (integer in "
            "[1, 1000000], default 200); requires --optimize or spec "
            "chemistry.optimize"
        ),
    )
    parser.add_argument(
        "--format",
        dest="format",
        type=structure_format_arg,
        default=None,
        metavar="{pdb,mmcif}",
        help=(
            "output structure format (pdb or mmcif, case-insensitive); "
            "overrides the spec 'format' field and automatic .cif/.mmcif "
            "suffix inference"
        ),
    )
    parser.add_argument(
        "--models",
        dest="models",
        type=positive_int_arg,
        default=None,
        metavar="N",
        help=(
            "number of models to write (count, integer >= 1, default 1; "
            "values > 1 use the multi-model builder and may also come from "
            "spec 'models'; contrast with append/validate --model, which "
            "selects a 0-based model index)"
        ),
    )
    parser.add_argument(
        "--spacing",
        dest="spacing",
        type=nonnegative_finite_float_arg,
        default=None,
        metavar="ANGSTROM",
        help=(
            "gap in Angstrom between consecutive chains along +x when "
            "multiple chains/models are built (finite real in [0, 1000000], "
            "default 10.0; may also come from spec 'spacing'); has no effect "
            "for a single-chain build (a note is printed to stderr; used to "
            "position multiple chains)"
        ),
    )
    parser.add_argument(
        "--layout",
        dest="layout",
        type=layout_arg,
        default=None,
        metavar="{x,origin}",
        help=(
            "chain placement layout for multi-chain builds: 'x' (default, "
            "pack consecutive chains along +x with --spacing) or 'origin' "
            "(build every chain at its own coordinates; per-chain spec "
            "'offset' values are applied after either layout); case- and "
            "whitespace-insensitive; has no effect for a single-chain build "
            "(a note is printed to stderr; used to position multiple chains)"
        ),
    )
    parser.add_argument(
        "--chain-id",
        dest="chain_id",
        default=None,
        metavar="ID",
        help=(
            "chain ID for a single-chain build (default A); cannot be "
            "combined with a multi-chain 'chains' spec (multi-chain "
            "definitions and per-chain 'offset' are spec-only)"
        ),
    )
    add_ccd_arguments(parser)
    add_global_arguments(
        parser,
        include_dry_run=True,
        dry_run_help="print the resolved plan without writing files",
    )
    _add_version_argument(parser)


def create_build_parser() -> argparse.ArgumentParser:
    """Create the parser used for legacy no-subcommand invocations."""
    parser = _PCcliArgumentParser(
        prog="PCcli",
        description=(
            "Build a peptide structure (PDB or mmCIF) from a sequence or JSON "
            "job spec, with optional custom/CCD residues, rotamers, capping "
            "and multi-chain/multi-model specs. This is also the default "
            "command when no subcommand is given, so legacy invocations such "
            "as 'PCcli -s AKSK -o out.pdb' keep working."
        ),
        epilog=_BUILD_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    add_build_arguments(parser)
    return parser


# ---------------------------------------------------------------------------
# Append
# ---------------------------------------------------------------------------


def _add_append_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-i", "--input", dest="input", required=True, metavar="INPUT",
        help="existing PDB (.pdb/.ent) or mmCIF (.cif/.mmcif) file to extend",
    )
    parser.add_argument(
        "-o", "--output", dest="output", required=True, metavar="FILE",
        help=(
            "output structure file, PDB or mmCIF inferred from the suffix "
            "unless --format is given (may equal --input only with --in-place)"
        ),
    )
    parser.add_argument(
        "-s", "--sequence", dest="sequence", required=True, metavar="SEQ",
        help=(
            "legacy one-letter sequence or comma/whitespace-separated residue "
            "tokens (standard, library, alias, custom or ccd:<ID>) to add"
        ),
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    parser.add_argument(
        "--chain", dest="chain", default=None, metavar="CHAIN",
        help=(
            "chain to extend (default: auto-select if the structure has a "
            "single chain, otherwise 'A')"
        ),
    )
    parser.add_argument(
        "--model", "--model-index", dest="model", type=nonnegative_int_arg,
        default=0, metavar="INDEX",
        help=(
            "0-based model index containing the chain to modify (integer >= "
            "0, default 0; other models are left unchanged); alias: "
            "--model-index"
        ),
    )
    parser.add_argument(
        "--insert-after", dest="insert_after", type=int, default=None,
        metavar="RESNUM",
        help=(
            "insert the new residues strictly inside the chain immediately "
            "after the unique residue whose sequence number (residue.id[1], "
            "ignoring insertion codes) equals RESNUM. The anchor and the "
            "following residue must be standard amino acids; cannot be "
            "combined with --terminus (any explicit value) or "
            "--preserve-oxt/--no-preserve-oxt, and cannot be used after the "
            "C-terminal residue"
        ),
    )
    oxt_group = parser.add_mutually_exclusive_group()
    oxt_group.add_argument(
        "--preserve-oxt", dest="preserve_oxt", action="store_true",
        default=None,
        help=(
            "re-add OXT to the new C-terminus when the old terminus had OXT "
            "(default when neither flag is given)"
        ),
    )
    oxt_group.add_argument(
        "--no-preserve-oxt", dest="preserve_oxt", action="store_false",
        default=None,
        help="remove the old OXT and do not add one to the new terminus",
    )
    parser.set_defaults(preserve_oxt=None)
    parser.add_argument(
        "-ss", "--ss", "--secondary-structure", dest="ss", default=None,
        metavar="SS",
        help=(
            "secondary structure preset(s) for appended/inserted residues "
            "(case-sensitive): l = keep geometry defaults, a = right-handed "
            "alpha-helix, b = beta sheet, la = left-handed helix, lb = mirror "
            "beta sheet; use one preset for all added residues or one per "
            "added residue separated by commas/whitespace (e.g. 'a,b'); "
            "explicit (phi, psi) pairs are only accepted in a --spec file"
        ),
    )
    validate_group = parser.add_mutually_exclusive_group()
    validate_group.add_argument(
        "--validate", dest="validate", action="store_true", default=True,
        help=(
            "validate the resulting structure before writing output "
            "(default; mutually exclusive with --no-validate)"
        ),
    )
    validate_group.add_argument(
        "--no-validate", dest="validate", action="store_false",
        help=(
            "skip validating the resulting structure before writing output "
            "(validation is on by default)"
        ),
    )
    parser.set_defaults(validate=True)
    parser.add_argument(
        "--rotamers", dest="rotamers", default=None, metavar="FILE",
        help=(
            "JSON file mapping 0-based input residue index strings for "
            "appended/inserted residues (not 1-based PDB residue numbers/"
            "header positions) to lists of finite rotamer angles"
        ),
    )
    parser.add_argument(
        "--stereoisomers",
        dest="stereoisomers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based input residue index strings for "
            "appended/inserted residues (not 1-based PDB residue numbers/"
            "header positions) to 'default' or 'alternate' for eligible "
            "built-in library products"
        ),
    )
    parser.add_argument(
        "--format", dest="format", type=structure_format_arg,
        default=None, metavar="{pdb,mmcif}",
        help=(
            "output structure format (pdb or mmcif, case-insensitive); "
            "overrides .cif/.mmcif suffix inference"
        ),
    )
    parser.add_argument(
        "--input-format", dest="input_format", type=structure_format_arg,
        default=None, metavar="{pdb,mmcif}",
        help=(
            "explicit input structure format (pdb or mmcif, case-insensitive); "
            "default is inferred from the input file suffix "
            "(.pdb/.ent/.cif/.mmcif)"
        ),
    )
    parser.add_argument(
        "--terminus", dest="terminus", type=terminus_arg,
        choices=list(TERMINI), default=None,
        help=(
            "terminus to extend: C to append after the C terminus (default C) "
            "or N to prepend before the N terminus (case-insensitive); "
            "prepended residues receive residue numbers below the first "
            "existing residue (negative numbers when the chain starts at 1); "
            "use --rewrite-header to update header records; an explicit "
            "--terminus cannot be combined with --insert-after"
        ),
    )
    parser.add_argument(
        "--manifest", dest="manifest", default=None, metavar="FILE",
        help="write a JSON manifest describing the append/insertion result",
    )
    parser.add_argument(
        "--fail-on-warnings", dest="fail_on_warnings", action="store_true",
        default=False,
        help=(
            "exit 1 when validation reports warnings (requires validation; "
            "no output is written on failure)"
        ),
    )
    parser.add_argument(
        "--in-place", dest="in_place", action="store_true", default=False,
        help=(
            "allow updating the input file in place: -o/--output must name "
            "the same file as -i/--input; use --in-place as an explicit "
            "safety flag when combining an in-place update with "
            "--no-validate"
        ),
    )
    header_group = parser.add_mutually_exclusive_group()
    header_group.add_argument(
        "--preserve-header", dest="preserve_header", action="store_true",
        help=(
            "preserve input header/USER metadata verbatim in PDB output or "
            "as mmCIF #PCHEADER comment metadata (default)"
        ),
    )
    header_group.add_argument(
        "--no-preserve-header", dest="preserve_header", action="store_false",
        help="drop input header/USER metadata records from the output",
    )
    header_group.add_argument(
        "--rewrite-header", dest="rewrite_header", action="store_true",
        help=(
            "regenerate USER Sequence or USER Residues/Map header records for "
            "the final chain (including appended/inserted/caps/modified "
            "residues), preserving non-USER original header lines and "
            "replacing previously generated USER records; PDB output carries "
            "them as USER records and mmCIF output as #PCHEADER comment "
            "metadata (mutually exclusive with "
            "--preserve-header/--no-preserve-header)"
        ),
    )
    parser.set_defaults(preserve_header=True, rewrite_header=False)
    add_ccd_arguments(parser)


def _populate_append_parser(parser: argparse.ArgumentParser) -> None:
    _add_append_arguments(parser)
    _add_standard_arguments(
        parser,
        include_dry_run=True,
        dry_run_help="print the resolved plan without writing files",
    )


def add_append_parser(subparsers: Any) -> None:
    """Register the ``append`` subparser."""
    parser = subparsers.add_parser(
        "append",
        help="append, prepend or insert residues in an existing PDB/mmCIF chain",
        description=_APPEND_DESCRIPTION,
        epilog=_APPEND_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    _populate_append_parser(parser)


# ---------------------------------------------------------------------------
# Validate
# ---------------------------------------------------------------------------


def _add_validate_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "input", metavar="INPUT",
        help="PDB or mmCIF file to validate (format inferred from suffix)",
    )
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
        help="print a machine-readable JSON report only (alias for --format json)",
    )
    parser.add_argument(
        "--format", dest="format", type=report_format_arg,
        default=None, metavar="{text,json}",
        help=(
            "report format: text (human-readable, default) or json "
            "(machine-readable; --json is an alias for --format json); "
            "case-insensitive"
        ),
    )
    parser.add_argument(
        "-o", "--output", dest="output", default=None, metavar="FILE",
        help=(
            "write the validation report to FILE instead of stdout (text by "
            "default or JSON with --format json/--json)"
        ),
    )
    parser.add_argument(
        "--fail-on-warnings", dest="fail_on_warnings", action="store_true",
        help="exit 1 when warnings are reported (errors always exit 1)",
    )
    parser.add_argument(
        "--chain", dest="chain", default=None, metavar="CHAIN",
        help=(
            "chain to validate (default: auto-select if the structure has a "
            "single chain, otherwise A; for multi-chain structures narrowing "
            "validation to one chain prints a note unless --all-chains)"
        ),
    )
    parser.add_argument(
        "--model", "--model-index", dest="model", type=nonnegative_int_arg,
        default=None, metavar="INDEX",
        help=(
            "0-based model index to validate (integer >= 0, default 0); "
            "alias: --model-index"
        ),
    )
    parser.add_argument(
        "--all-models", dest="all_models", action="store_true",
        help=(
            "validate every model in the structure for the selected chain "
            "(or for every chain with --all-chains)"
        ),
    )
    parser.add_argument(
        "--all-chains", dest="all_chains", action="store_true",
        help=(
            "validate every chain in the selected model (or in every model "
            "with --all-models) and report inter-chain clashes; cannot be "
            "combined with -s/--sequence or --chain"
        ),
    )
    parser.add_argument(
        "--input-format", dest="input_format", type=structure_format_arg,
        default=None, metavar="{pdb,mmcif}",
        help=(
            "explicit input structure format (pdb or mmcif, case-insensitive); "
            "default is inferred from the file suffix (.pdb/.ent/.cif/.mmcif)"
        ),
    )
    add_ccd_arguments(parser)


def _populate_validate_parser(parser: argparse.ArgumentParser) -> None:
    _add_validate_arguments(parser)
    _add_standard_arguments(
        parser,
        include_dry_run=True,
        dry_run_help="print the resolved plan without writing files",
    )


def add_validate_parser(subparsers: Any) -> None:
    """Register the ``validate`` subparser."""
    parser = subparsers.add_parser(
        "validate",
        help="check geometry and stereochemistry of a PDB or mmCIF structure",
        description=_VALIDATE_DESCRIPTION,
        epilog=_VALIDATE_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    _populate_validate_parser(parser)


# ---------------------------------------------------------------------------
# List
# ---------------------------------------------------------------------------


def _add_list_arguments(parser: argparse.ArgumentParser) -> None:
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
        "--output-format", "--format", dest="format",
        type=list_format_arg, default=None, metavar="{table,json,csv}",
        help=(
            "output format: table (default), json or csv (case-insensitive); "
            "--output-format is preferred (--format is retained as an alias)"
        ),
    )
    parser.add_argument(
        "--json", dest="json_output", action="store_true", default=False,
        help="shortcut for --output-format json (machine-readable JSON output)",
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    add_ccd_arguments(
        parser,
        cache_help=_LIST_CCD_CACHE_HELP,
        offline_help=_LIST_CCD_OFFLINE_HELP,
        online_help=_LIST_CCD_ONLINE_HELP,
    )
    parser.add_argument(
        "--include-ccd", "--ccd", dest="include_ccd", action="store_true",
        help=(
            "include cached/resolved CCD components from the CCD cache in the "
            "listing (default output unchanged)"
        ),
    )
    parser.add_argument(
        "--include-unsupported-ccd", dest="include_unsupported_ccd",
        action="store_true",
        help=(
            "also include cached CCD components that could not be converted "
            "(implies --include-ccd)"
        ),
    )
    parser.add_argument(
        "--source", dest="source",
        choices=["all", "builtin", "custom", "ccd"], default=None,
        help=(
            "filter listed entries by source: builtin, custom or ccd "
            "(default all entries)"
        ),
    )


def _populate_list_parser(parser: argparse.ArgumentParser) -> None:
    _add_list_arguments(parser)
    _add_standard_arguments(parser, include_dry_run=False)


def add_list_parser(subparsers: Any) -> None:
    """Register the ``list`` subparser."""
    parser = subparsers.add_parser(
        "list",
        help="list or search modified-residue library entries",
        description=_LIST_DESCRIPTION,
        epilog=_LIST_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    _populate_list_parser(parser)


# ---------------------------------------------------------------------------
# Show
# ---------------------------------------------------------------------------


def _add_show_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "key", metavar="KEY",
        help="residue key to inspect (e.g. A, S:phosphorylation, custom:MYRES, ccd:SEP)",
    )
    parser.add_argument(
        "--json", dest="json_output", action="store_true",
        help="print a machine-readable JSON object only (alias for --format json)",
    )
    parser.add_argument(
        "--format", dest="format", type=report_format_arg,
        default=None, metavar="{text,json}",
        help=(
            "output format: text (human-readable, default) or json "
            "(machine-readable; --json is an alias for --format json); "
            "case-insensitive"
        ),
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    add_ccd_arguments(parser)


def _populate_show_parser(parser: argparse.ArgumentParser) -> None:
    _add_show_arguments(parser)
    _add_standard_arguments(parser, include_dry_run=False)


def add_show_parser(subparsers: Any) -> None:
    """Register the ``show`` subparser."""
    parser = subparsers.add_parser(
        "show",
        help=(
            "show details of one standard, library, alias, custom or CCD "
            "residue key"
        ),
        description=_SHOW_DESCRIPTION,
        epilog=_SHOW_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    _populate_show_parser(parser)


# ---------------------------------------------------------------------------
# Root and standalone command parsers
# ---------------------------------------------------------------------------


def _add_build_parser(subparsers: Any) -> None:
    parser = subparsers.add_parser(
        "build",
        help="build a peptide structure (PDB/mmCIF) from a sequence or JSON job spec",
        description=_BUILD_DESCRIPTION,
        epilog=_BUILD_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    add_build_arguments(parser)


def _add_help_parser(subparsers: Any) -> None:
    subparsers.add_parser(
        "help",
        help="show root help or help for a command",
        description=(
            "Show the root PCcli help, or the help for one command "
            "('PCcli help build')."
        ),
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )


def create_command_parser(name: str) -> argparse.ArgumentParser:
    """Create a standalone parser for one subcommand (``usage: PCcli <name>``)."""
    if name == "build":
        parser = _PCcliArgumentParser(
            prog="PCcli build",
            description=_BUILD_DESCRIPTION,
            epilog=_BUILD_EPILOG,
            formatter_class=_HelpFormatter,
            allow_abbrev=False,
        )
        add_build_arguments(parser)
    elif name == "append":
        parser = _PCcliArgumentParser(
            prog="PCcli append",
            description=_APPEND_DESCRIPTION,
            epilog=_APPEND_EPILOG,
            formatter_class=_HelpFormatter,
            allow_abbrev=False,
        )
        _populate_append_parser(parser)
    elif name == "validate":
        parser = _PCcliArgumentParser(
            prog="PCcli validate",
            description=_VALIDATE_DESCRIPTION,
            epilog=_VALIDATE_EPILOG,
            formatter_class=_HelpFormatter,
            allow_abbrev=False,
        )
        _populate_validate_parser(parser)
    elif name == "list":
        parser = _PCcliArgumentParser(
            prog="PCcli list",
            description=_LIST_DESCRIPTION,
            epilog=_LIST_EPILOG,
            formatter_class=_HelpFormatter,
            allow_abbrev=False,
        )
        _populate_list_parser(parser)
    elif name == "show":
        parser = _PCcliArgumentParser(
            prog="PCcli show",
            description=_SHOW_DESCRIPTION,
            epilog=_SHOW_EPILOG,
            formatter_class=_HelpFormatter,
            allow_abbrev=False,
        )
        _populate_show_parser(parser)
    else:
        raise ValueError("unknown command: {!r}".format(name))
    parser.set_defaults(command=name)
    return parser


def create_root_parser() -> argparse.ArgumentParser:
    """Create the root parser with all PCcli subcommands."""
    parser = _PCcliArgumentParser(
        prog="PCcli",
        description=(
            "PeptideConstructor command line interface: build, extend, validate "
            "and inspect (DL-)peptide structures and the modified-residue library."
        ),
        epilog=_ROOT_EPILOG,
        formatter_class=_HelpFormatter,
        allow_abbrev=False,
    )
    _add_version_argument(parser)
    add_global_arguments(
        parser,
        include_dry_run=True,
        dry_run_help="print the resolved plan without writing files",
    )
    subparsers = parser.add_subparsers(dest="command", metavar="COMMAND")
    _add_build_parser(subparsers)
    add_append_parser(subparsers)
    add_validate_parser(subparsers)
    add_list_parser(subparsers)
    add_show_parser(subparsers)
    _add_help_parser(subparsers)
    return parser
