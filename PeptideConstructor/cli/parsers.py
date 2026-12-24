"""Argument parser builders for the PCcli command line interface.

All subcommand and legacy build argument definitions live here so the entry
point module only handles dispatch and error reporting.  Help text, defaults,
and option names are preserved verbatim from the historical CLI.
"""

from __future__ import annotations

import argparse
import math
from typing import Any

from .. import __version__
from .common import OUTPUT_FORMATS, TERMINI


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
            "max_iters must be an integer >= 1"
        ) from None
    if value < 1:
        raise argparse.ArgumentTypeError(
            "max_iters must be an integer >= 1"
        )
    return value


def layout_arg(text: str) -> str:
    """argparse type for chain layout, normalized to lowercase."""
    normalized = str(text).strip().lower()
    if normalized not in ("x", "origin"):
        raise argparse.ArgumentTypeError("layout must be 'x' or 'origin'")
    return normalized


def add_ccd_arguments(
    parser: argparse.ArgumentParser, help_suffix: str = ""
) -> None:
    """Add the shared ``--ccd-cache``/``--ccd-offline`` options."""
    parser.add_argument(
        "--ccd-cache",
        dest="ccd_cache",
        default=None,
        metavar="DIR",
        help=(
            "directory holding wwPDB CCD <ID>.cif cache files for 'ccd:<ID>' "
            "residue keys (default: PEPTIDECONSTRUCTOR_CCD_CACHE or the user "
            "cache directory; created only when a fetched CIF is written)"
            + help_suffix
        ),
    )
    parser.add_argument(
        "--ccd-offline",
        dest="ccd_offline",
        action="store_true",
        default=None,
        help=(
            "never access the network for 'ccd:<ID>' residues; missing cache "
            "entries raise an error" + help_suffix
        ),
    )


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
            "'A,ccd:SEP,K' (bare letters-only strings like 'SEP' remain the "
            "legacy Ser-Glu-Pro sequence)"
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
    parser.add_argument(
        "--rotamers",
        dest="rotamers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based residue index strings (e.g. \"0\") to "
            "lists of finite rotamer angles; overrides a spec 'rotamers' field"
        ),
    )
    parser.add_argument(
        "--stereoisomers",
        dest="stereoisomers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based residue index strings (e.g. \"1\") to "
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
            "add explicit hydrogens to the selected standard peptide chain(s) "
            "with RDKit (uncapped standard residues only; heavy-atom "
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
        choices=list(OUTPUT_FORMATS),
        default=None,
        help=(
            "output structure format (pdb or mmcif); overrides the spec "
            "'format' field and automatic .cif/.mmcif suffix inference"
        ),
    )
    parser.add_argument(
        "--models",
        dest="models",
        type=positive_int_arg,
        default=None,
        metavar="N",
        help=(
            "number of models to write (integer >= 1, default 1; values > 1 "
            "use the multi-model builder and may also come from spec 'models')"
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
            "default 10.0; may also come from spec 'spacing')"
        ),
    )
    parser.add_argument(
        "--layout",
        dest="layout",
        type=layout_arg,
        choices=["x", "origin"],
        default=None,
        help=(
            "chain placement layout for multi-chain builds: 'x' (default, "
            "pack consecutive chains along +x with --spacing) or 'origin' "
            "(build every chain at its own coordinates; per-chain spec "
            "'offset' values are applied after either layout); case- and "
            "whitespace-insensitive"
        ),
    )
    add_ccd_arguments(parser)


def create_build_parser() -> argparse.ArgumentParser:
    """Create the parser used for legacy no-subcommand invocations."""
    parser = argparse.ArgumentParser(
        prog="PCcli",
        description=(
            "Build a peptide structure (PDB or mmCIF) from a sequence or JSON "
            "job spec, with optional custom/CCD residues, rotamers, capping "
            "and multi-chain/multi-model specs. This is also the default "
            "command when no subcommand is given, so legacy invocations such "
            "as 'PCcli -s AKSK -o out.pdb' keep working."
        ),
    )
    add_build_arguments(parser)
    return parser


def add_append_parser(subparsers: Any) -> None:
    """Register the ``append`` subparser."""
    parser = subparsers.add_parser(
        "append",
        help="append, prepend or insert residues in an existing PDB/mmCIF chain",
        description=(
            "Append residues to the C-terminus (or prepend to the N-terminus "
            "with --terminus N), or insert residues strictly inside a chain "
            "with --insert-after RESNUM, of an existing PDB or mmCIF chain; "
            "terminal/boundary residues must be standard amino acids. PDB "
            "input header records are preserved by default for PDB output or "
            "as mmCIF #PCHEADER comment metadata; --rewrite-header "
            "regenerates USER records for the final chain in both formats."
        ),
    )
    parser.add_argument(
        "-i", "--input", dest="input", required=True, metavar="INPUT",
        help="existing PDB (.pdb/.ent) or mmCIF (.cif/.mmcif) file to extend",
    )
    parser.add_argument(
        "-o", "--output", dest="output", required=True, metavar="FILE",
        help=(
            "output structure file, PDB or mmCIF inferred from the suffix "
            "unless --format is given (may equal --input for an in-place "
            "update)"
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
        "--chain", dest="chain", default="A", metavar="CHAIN",
        help="chain to extend (default A)",
    )
    parser.add_argument(
        "--model", dest="model", type=int, default=0, metavar="MODEL",
        help=(
            "model index containing the chain to modify (integer >= 0, "
            "default 0; other models are left unchanged)"
        ),
    )
    parser.add_argument(
        "--insert-after", dest="insert_after", type=int, default=None,
        metavar="RESNUM",
        help=(
            "insert the new residues strictly inside the chain immediately "
            "after the unique residue whose sequence number (residue.id[1], "
            "ignoring insertion codes) equals RESNUM. The anchor and the "
            "following residue must be standard amino acids; insertion is "
            "internal only (cannot be combined with --terminus N or used "
            "after the C-terminal residue)"
        ),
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
    parser.add_argument(
        "--rotamers", dest="rotamers", default=None, metavar="FILE",
        help=(
            "JSON file mapping 0-based appended residue index strings to "
            "lists of finite rotamer angles"
        ),
    )
    parser.add_argument(
        "--stereoisomers",
        dest="stereoisomers",
        default=None,
        metavar="FILE",
        help=(
            "JSON file mapping 0-based appended/inserted residue index "
            "strings to 'default' or 'alternate' for eligible built-in "
            "library products"
        ),
    )
    parser.add_argument(
        "--format", dest="format", choices=list(OUTPUT_FORMATS),
        default=None,
        help=(
            "output structure format (pdb or mmcif); overrides .cif/.mmcif "
            "suffix inference"
        ),
    )
    parser.add_argument(
        "--terminus", dest="terminus", type=terminus_arg,
        choices=list(TERMINI), default="C",
        help=(
            "terminus to extend: C to append after the C terminus (default) "
            "or N to prepend before the N terminus (case-insensitive)"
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


def add_validate_parser(subparsers: Any) -> None:
    """Register the ``validate`` subparser."""
    parser = subparsers.add_parser(
        "validate",
        help="check geometry and stereochemistry of a PDB or mmCIF structure",
        description=(
            "Validate backbone geometry, caps, chirality, side chains and "
            "clashes of a PDB or mmCIF file. Errors exit 1; warnings exit 0 "
            "unless --fail-on-warnings."
        ),
    )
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
        help="print a machine-readable JSON report only",
    )
    parser.add_argument(
        "--fail-on-warnings", dest="fail_on_warnings", action="store_true",
        help="exit 1 when warnings are reported (errors always exit 1)",
    )
    parser.add_argument(
        "--chain", dest="chain", default=None, metavar="CHAIN",
        help="chain to validate (default A)",
    )
    parser.add_argument(
        "--model", dest="model", type=int, default=None, metavar="MODEL",
        help="model index to validate (default 0)",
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
        "--input-format", dest="input_format",
        choices=list(OUTPUT_FORMATS), default=None,
        help=(
            "explicit input structure format (pdb or mmcif); default is "
            "inferred from the file suffix (.pdb/.ent/.cif/.mmcif)"
        ),
    )
    add_ccd_arguments(parser)


def add_list_parser(subparsers: Any) -> None:
    """Register the ``list`` subparser."""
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
    add_ccd_arguments(
        parser,
        help_suffix=(
            " (cached CCD entries are listed with --include-ccd; missing "
            "entries are never fetched by list)"
        ),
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


def add_show_parser(subparsers: Any) -> None:
    """Register the ``show`` subparser."""
    parser = subparsers.add_parser(
        "show",
        help=(
            "show details of one standard, library, alias, custom or CCD "
            "residue key"
        ),
        description=(
            "Show definition details for a single residue key (including "
            "'ccd:<ID>' with --ccd-cache/--ccd-offline)."
        ),
    )
    parser.add_argument(
        "key", metavar="KEY",
        help="residue key to inspect (e.g. A, S:phosphorylation, custom:MYRES, ccd:SEP)",
    )
    parser.add_argument(
        "--json", dest="json_output", action="store_true",
        help="print a machine-readable JSON object only",
    )
    parser.add_argument(
        "--residue-file", dest="residue_file", action="append", default=None,
        metavar="FILE", help="JSON file defining custom residues (repeatable)",
    )
    add_ccd_arguments(parser)


def create_root_parser() -> argparse.ArgumentParser:
    """Create the root parser with all PCcli subcommands."""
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
        help="build a peptide structure (PDB/mmCIF) from a sequence or JSON job spec",
        description=(
            "Build a peptide PDB or mmCIF file from a sequence or a JSON job "
            "spec (including multi-chain/multi-model specs and CCD/custom "
            "residue keys)."
        ),
    )
    add_build_arguments(build_parser)
    add_append_parser(subparsers)
    add_validate_parser(subparsers)
    add_list_parser(subparsers)
    add_show_parser(subparsers)
    return parser
