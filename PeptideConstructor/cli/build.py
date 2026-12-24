"""Build command orchestration, validation and manifest generation.

This module resolves CLI/spec inputs, drives single- or multi-chain/multi-model
construction through :mod:`PeptideConstructor.api` (including stereoisomer
selection), optionally runs the RDKit chemistry post-processor, runs optional
validation, and writes the structure and optional JSON manifest. Each output
file is written atomically via a temporary file and ``os.replace``, but the
output+manifest pair is not transactional: if writing the manifest fails after
the structure was written, the output file may already have been replaced.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

# These imports are the canonical fallback targets for compatibility seams
# in compat.call_legacy (monkeypatching the PCcli shim overrides them at runtime).
from ..api import (
    build_multi_chain,
    build_peptide,
    validate_stereoisomers_mapping,
)
from ..chemistry import (
    MAX_OPTIMIZATION_ITERATIONS,
    postprocess_structure_with_report,
)
from ..io import MAX_COORDINATE_MAGNITUDE
from ..rotamers import is_finite_real_number, validate_rotamer_mapping
from . import catalog as catalog_module
from . import common as common_module
from . import compat
from . import headers as headers_module
from . import parse as parse_module
from . import spec as spec_module
from .catalog import ResidueInfo
from .common import (
    CLIError,
    dedupe_residue_paths,
    ensure_parent_dir,
)
from .manifest import (
    add_interchain_validation_issues,
    build_multi_manifest,
    build_single_manifest,
    chain_manifest_entry,
    multi_model_validation_payload,
    multi_validation_payload,
    multi_validation_summary_text,
    single_model_validation_payload,
    single_model_validation_summary_text,
)


@dataclass
class BuildInputs:
    """Merged CLI/spec inputs for the build command."""

    residues_value: Any
    residues_from_spec: bool
    chains_value: Optional[List[Dict[str, Any]]]
    chains_from_spec: bool
    spec_path: Optional[str]
    output: Any
    cap: int
    ss_cli: Optional[str]
    ss_spec: Any
    ss_from_spec: bool
    manifest_path: Optional[str]
    residue_files: List[str]
    validation_enabled: bool
    rotamers: Optional[Dict[int, Tuple[float, ...]]]
    rotamers_path: Optional[str]
    format_explicit: Optional[str]
    ccd_cache: Optional[str]
    ccd_offline: bool
    models: int
    spacing: float
    layout: str
    stereoisomers: Optional[Dict[int, str]] = None
    stereoisomers_path: Optional[str] = None
    chemistry: Optional[Dict[str, Any]] = None


def check_build_path_collisions(inputs: BuildInputs) -> None:
    """Refuse build outputs/manifests that would overwrite each other or inputs."""
    output_id = common_module.path_identity(inputs.output)
    manifest_id = (
        common_module.path_identity(inputs.manifest_path)
        if inputs.manifest_path is not None
        else None
    )
    spec_id = (
        common_module.path_identity(inputs.spec_path)
        if inputs.spec_path is not None
        else None
    )
    rotamers_id = (
        common_module.path_identity(inputs.rotamers_path)
        if inputs.rotamers_path is not None
        else None
    )
    stereoisomers_id = (
        common_module.path_identity(inputs.stereoisomers_path)
        if inputs.stereoisomers_path is not None
        else None
    )
    residue_ids = [
        (path, common_module.path_identity(path))
        for path in inputs.residue_files
    ]
    if manifest_id is not None and output_id == manifest_id:
        raise CLIError(
            "output path '{}' and manifest path '{}' refer to the same file "
            "(path collision); choose different output and manifest paths".format(
                inputs.output, inputs.manifest_path
            )
        )
    if spec_id is not None:
        if output_id == spec_id:
            raise CLIError(
                "output path '{}' and --spec file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.output, inputs.spec_path
                )
            )
        if manifest_id is not None and manifest_id == spec_id:
            raise CLIError(
                "manifest path '{}' and --spec file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.manifest_path, inputs.spec_path
                )
            )
    for residue_path, residue_id in residue_ids:
        if output_id == residue_id:
            raise CLIError(
                "output path '{}' and --residue-file '{}' refer to the same file "
                "(path collision); refusing to overwrite an input file".format(
                    inputs.output, residue_path
                )
            )
        if manifest_id is not None and manifest_id == residue_id:
            raise CLIError(
                "manifest path '{}' and --residue-file '{}' refer to the same "
                "file (path collision); refusing to overwrite an input file".format(
                    inputs.manifest_path, residue_path
                )
            )
    if rotamers_id is not None:
        if output_id == rotamers_id:
            raise CLIError(
                "output path '{}' and --rotamers file '{}' refer to the same "
                "file (path collision); refusing to overwrite an input file".format(
                    inputs.output, inputs.rotamers_path
                )
            )
        if manifest_id is not None and manifest_id == rotamers_id:
            raise CLIError(
                "manifest path '{}' and --rotamers file '{}' refer to the same "
                "file (path collision); refusing to overwrite an input file".format(
                    inputs.manifest_path, inputs.rotamers_path
                )
            )
    if stereoisomers_id is not None:
        if output_id == stereoisomers_id:
            raise CLIError(
                "output path '{}' and --stereoisomers file '{}' refer to the "
                "same file (path collision); refusing to overwrite an input "
                "file".format(
                    inputs.output, inputs.stereoisomers_path
                )
            )
        if manifest_id is not None and manifest_id == stereoisomers_id:
            raise CLIError(
                "manifest path '{}' and --stereoisomers file '{}' refer to "
                "the same file (path collision); refusing to overwrite an "
                "input file".format(
                    inputs.manifest_path, inputs.stereoisomers_path
                )
            )


def _call_is_finite_real_number(value: Any) -> bool:
    return compat.call_legacy(
        "is_finite_real_number",
        globals(),
        "is_finite_real_number",
        value,
    )


def _call_load_spec(path: str) -> Dict[str, Any]:
    return compat.call_legacy(
        "_load_spec", vars(spec_module), "load_spec", path
    )


def _call_load_rotamers_file(path: str) -> Dict[int, Tuple[float, ...]]:
    return compat.call_legacy(
        "_load_rotamers_file", vars(spec_module), "load_rotamers_file", path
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
) -> Dict[int, str]:
    return compat.call_legacy(
        "validate_stereoisomers_mapping",
        globals(),
        "validate_stereoisomers_mapping",
        mapping,
        sequence,
        catalog,
    )


def _call_postprocess_structure_with_report(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "postprocess_structure_with_report",
        globals(),
        "postprocess_structure_with_report",
        *args,
        **kwargs,
    )


def _call_parse_sequence_value(
    value: Any, catalog: Any, prefix: str = ""
) -> ParsedSequence:
    return compat.call_legacy(
        "_parse_sequence_value",
        vars(parse_module),
        "parse_sequence_value",
        value,
        catalog,
        prefix=prefix,
    )


def _call_parse_cli_ss(value: Optional[str], n_residues: int) -> Optional[Any]:
    return compat.call_legacy(
        "_parse_cli_ss",
        vars(parse_module),
        "parse_cli_ss",
        value,
        n_residues,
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


def _call_build_multi_chain(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "build_multi_chain", globals(), "build_multi_chain", *args, **kwargs
    )


def _call_build_peptide(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "build_peptide", globals(), "build_peptide", *args, **kwargs
    )


def _call_validate_structure(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "validate_structure",
        vars(common_module),
        "validate_structure",
        *args,
        **kwargs,
    )


def _call_check_interchain_clashes(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "check_interchain_clashes",
        vars(common_module),
        "check_interchain_clashes",
        *args,
        **kwargs,
    )


def _structure_model_ids(structure: Any) -> List[int]:
    try:
        return [model.id for model in structure.get_models()]
    except Exception:
        return [0]


def _call_legacy_residue_infos(
    sequence: str, catalog: Any, prefix: str = ""
) -> List[ResidueInfo]:
    return compat.call_legacy(
        "_legacy_residue_infos",
        vars(parse_module),
        "legacy_residue_infos",
        sequence,
        catalog,
        prefix,
    )


def _call_capped_sequence_tokens(
    api_sequence: Any, cap: int
) -> List[str]:
    return compat.call_legacy(
        "_capped_sequence_tokens",
        vars(parse_module),
        "capped_sequence_tokens",
        api_sequence,
        cap,
    )


def _call_resolve_output_format(
    output: Any, explicit: Optional[str]
) -> str:
    return compat.call_legacy(
        "_resolve_output_format",
        vars(common_module),
        "resolve_output_format",
        output,
        explicit,
    )


def _call_build_pdb_header(
    standard_only: bool,
    capped_sequence: Sequence[str],
    token_infos: Sequence[ResidueInfo],
    cap: int,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> str:
    args = (
        standard_only,
        capped_sequence,
        token_infos,
        cap,
    )
    kwargs = {}
    if stereoisomers is not None:
        kwargs["stereoisomers"] = stereoisomers
    return compat.call_legacy(
        "_build_pdb_header",
        vars(headers_module),
        "build_pdb_header",
        *args,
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


def _resolve_chemistry_settings(
    args: argparse.Namespace, spec: Optional[Dict[str, Any]]
) -> Optional[Dict[str, Any]]:
    """Merge spec ``chemistry`` settings with CLI flags; None when unused."""
    spec_chemistry = spec.get("chemistry") if spec is not None else None
    cli_add_hydrogens = getattr(args, "add_hydrogens", None)
    cli_optimize = getattr(args, "optimize", None)
    cli_max_iters = getattr(args, "max_iters", None)
    requested = (
        spec_chemistry is not None
        or cli_add_hydrogens is True
        or cli_optimize is not None
        or cli_max_iters is not None
    )
    if not requested:
        return None
    if spec_chemistry is not None:
        add_hydrogens = bool(spec_chemistry.get("add_hydrogens", False))
        optimize = bool(spec_chemistry.get("optimize", False))
        force_field = spec_chemistry.get("force_field", "MMFF94")
        max_iters = spec_chemistry.get("max_iters", 200)
    else:
        add_hydrogens = False
        optimize = False
        force_field = "MMFF94"
        max_iters = 200
    if cli_add_hydrogens is True:
        add_hydrogens = True
    if cli_optimize is not None:
        optimize = True
        force_field = cli_optimize
        add_hydrogens = True
    if cli_max_iters is not None:
        max_iters = cli_max_iters
    if (
        isinstance(max_iters, bool)
        or not isinstance(max_iters, int)
        or max_iters < 1
        or max_iters > MAX_OPTIMIZATION_ITERATIONS
    ):
        raise CLIError(
            "max_iters must be an integer >= 1 and <= {} (allowed range "
            "1..{}), got {!r}".format(
                MAX_OPTIMIZATION_ITERATIONS,
                MAX_OPTIMIZATION_ITERATIONS,
                max_iters,
            )
        )
    if cli_max_iters is not None and not optimize:
        raise CLIError(
            "--max-iters requires optimization; pass --optimize MMFF94 or "
            "UFF or set chemistry.optimize in the spec file"
        )
    if optimize and not add_hydrogens:
        raise CLIError(
            "chemistry optimization requires add_hydrogens=true; pass "
            "--add-hydrogens or set chemistry.add_hydrogens in the spec file"
        )
    if not add_hydrogens and not optimize:
        # No-op chemistry request: skip RDKit entirely (manifest chemistry
        # stays null and modified/nonstandard structures are not rejected).
        return None
    return {
        "add_hydrogens": add_hydrogens,
        "optimize": optimize,
        "force_field": force_field,
        "max_iters": max_iters,
    }


def _chemistry_manifest_payload(
    settings: Dict[str, Any], reports: Sequence[Dict[str, Any]]
) -> Dict[str, Any]:
    """Build the JSON-safe manifest ``chemistry`` payload.

    The payload always carries the shared backend/options fields and a
    ``reports`` list with one backend report per processed model/chain. For
    a single processed model/chain the backend report fields (energies,
    convergence, atom counts, ...) are also exposed at the top level.
    """
    first = reports[0]
    payload: Dict[str, Any] = {
        "backend": first["backend"],
        "add_hydrogens": first["add_hydrogens"],
        "optimize": first["optimize"],
        "force_field": first["force_field"],
        "max_iters": first["max_iters"],
        "reports": [dict(report) for report in reports],
    }
    if len(reports) == 1:
        payload.update(dict(first))
        payload["reports"] = [dict(first)]
    return payload


def _apply_chemistry_postprocessing(
    structure: Any, settings: Optional[Dict[str, Any]]
) -> Tuple[Any, Optional[Dict[str, Any]]]:
    """Apply the RDKit backend per model/chain before validation/writing."""
    if settings is None:
        return structure, None
    if not settings.get("add_hydrogens") and not settings.get("optimize"):
        return structure, None
    current = structure
    reports: List[Dict[str, Any]] = []
    model_ids = _structure_model_ids(current)
    for model_id in model_ids:
        try:
            chain_ids = [
                chain.id for chain in current[model_id].get_chains()
            ]
        except (AttributeError, IndexError, KeyError, TypeError) as exc:
            raise CLIError(
                "chemistry post-processing failed: model {} not found".format(
                    model_id
                )
            ) from exc
        for chain_id in chain_ids:
            try:
                current, report = _call_postprocess_structure_with_report(
                    current,
                    backend="rdkit",
                    add_hydrogens=settings["add_hydrogens"],
                    optimize=settings["optimize"],
                    force_field=settings["force_field"],
                    max_iters=settings["max_iters"],
                    model_id=model_id,
                    chain_id=chain_id,
                )
            except ImportError as exc:
                raise CLIError(
                    "chemistry post-processing failed: {}".format(exc)
                ) from exc
            except ValueError as exc:
                raise CLIError(
                    "chemistry post-processing failed for model {} chain "
                    "{!r}: {}".format(model_id, chain_id, exc)
                ) from exc
            reports.append(report)
    return current, _chemistry_manifest_payload(settings, reports)


def resolve_build_inputs(args: argparse.Namespace) -> BuildInputs:
    """Merge CLI flags and optional spec file into :class:`BuildInputs`."""
    if args.spec is not None and args.sequence is not None:
        raise CLIError(
            "--spec and -s/--sequence cannot be used together; provide residues "
            "either in the spec file or on the command line"
        )
    spec = None
    if args.spec is not None:
        spec = _call_load_spec(args.spec)

    chains_from_spec = spec is not None and "chains" in spec
    if chains_from_spec:
        for flag, value, field in (
            ("--cap", args.cap, "cap"),
            ("--ss/--secondary-structure", args.ss, "secondary_structure"),
            ("--rotamers", args.rotamers, "rotamers"),
            (
                "--stereoisomers",
                getattr(args, "stereoisomers", None),
                "stereoisomers",
            ),
        ):
            if value is not None:
                raise CLIError(
                    "{} cannot be used with a spec file that defines "
                    "'chains'; set '{}' on each chain instead".format(
                        flag, field
                    )
                )

    residues_from_spec = spec is not None and not chains_from_spec
    chains_value: Optional[List[Dict[str, Any]]] = None
    if chains_from_spec:
        residues_value = None
        chains_value = spec["chains"]
    elif residues_from_spec:
        residues_value = spec["residues"]
    else:
        residues_value = args.sequence
    if residues_value is None and chains_value is None:
        raise CLIError("no sequence specified; use -s/--sequence or --spec")

    output = args.output
    if output is None and spec is not None:
        output = spec.get("output")

    cap = args.cap
    if cap is None:
        cap = spec.get("cap", 0) if residues_from_spec else 0

    manifest_path = args.manifest
    if manifest_path is None and spec is not None:
        manifest_path = spec.get("manifest")

    ss_from_spec = residues_from_spec and "secondary_structure" in spec
    ss_spec = spec.get("secondary_structure") if ss_from_spec else None

    residue_files: List[str] = []
    if spec is not None:
        residue_files.extend(spec.get("residue_files", []))
    if args.residue_file:
        residue_files.extend(args.residue_file)
    residue_files = dedupe_residue_paths(residue_files)

    spec_validate = spec.get("validate", True) if spec is not None else True
    validation_enabled = (not args.no_validate) and bool(spec_validate)

    models = (
        args.models
        if args.models is not None
        else (spec.get("models", 1) if spec is not None else 1)
    )
    if (
        isinstance(models, bool)
        or not isinstance(models, int)
        or models < 1
    ):
        raise CLIError("models must be an integer >= 1, got {!r}".format(models))
    spacing = (
        args.spacing
        if args.spacing is not None
        else (spec.get("spacing", 10.0) if spec is not None else 10.0)
    )
    if (
        not _call_is_finite_real_number(spacing)
        or float(spacing) < 0.0
        or float(spacing) > MAX_COORDINATE_MAGNITUDE
    ):
        raise CLIError(
            "spacing must be a finite real number >= 0 and <= {}, got "
            "{!r}".format(int(MAX_COORDINATE_MAGNITUDE), spacing)
        )
    spacing_value = float(spacing)
    layout = (
        args.layout
        if args.layout is not None
        else (spec.get("layout", "x") if spec is not None else "x")
    )
    if not isinstance(layout, str):
        raise CLIError(
            "layout must be 'x' or 'origin', got {}".format(
                type(layout).__name__
            )
        )
    normalized_layout = layout.strip().lower()
    if normalized_layout not in ("x", "origin"):
        raise CLIError(
            "layout must be 'x' or 'origin', got {!r}".format(layout)
        )
    layout = normalized_layout

    format_explicit = (
        args.format
        if args.format is not None
        else (spec.get("format") if spec is not None else None)
    )
    ccd_cache = (
        args.ccd_cache
        if args.ccd_cache is not None
        else (spec.get("ccd_cache") if spec is not None else None)
    )
    if ccd_cache is not None and (
        not isinstance(ccd_cache, str) or not ccd_cache.strip()
    ):
        raise CLIError("CCD cache path must not be empty")
    spec_ccd_offline = (
        bool(spec.get("ccd_offline", False)) if spec is not None else False
    )
    ccd_offline = bool(args.ccd_offline) or spec_ccd_offline

    rotamers: Optional[Dict[int, Tuple[float, ...]]] = None
    rotamers_path: Optional[str] = None
    if not chains_from_spec:
        rotamers_path = args.rotamers
        if args.rotamers is not None:
            rotamers = _call_load_rotamers_file(args.rotamers)
        elif spec is not None and "rotamers" in spec:
            rotamers = spec["rotamers"]

    stereoisomers: Optional[Dict[int, str]] = None
    stereoisomers_path: Optional[str] = None
    if not chains_from_spec:
        args_stereoisomers = getattr(args, "stereoisomers", None)
        if args_stereoisomers is not None:
            stereoisomers_path = args_stereoisomers
            stereoisomers = _call_load_stereoisomers_file(
                args_stereoisomers
            )
        elif spec is not None and "stereoisomers" in spec:
            stereoisomers = spec["stereoisomers"]

    chemistry = _resolve_chemistry_settings(args, spec)

    return BuildInputs(
        residues_value=residues_value,
        residues_from_spec=residues_from_spec,
        chains_value=chains_value,
        chains_from_spec=chains_from_spec,
        spec_path=args.spec,
        output=output,
        cap=cap,
        ss_cli=args.ss,
        ss_spec=ss_spec,
        ss_from_spec=ss_from_spec,
        manifest_path=manifest_path,
        residue_files=residue_files,
        validation_enabled=validation_enabled,
        rotamers=rotamers,
        rotamers_path=rotamers_path,
        format_explicit=format_explicit,
        ccd_cache=ccd_cache,
        ccd_offline=ccd_offline,
        models=models,
        spacing=spacing_value,
        layout=layout,
        stereoisomers=stereoisomers,
        stereoisomers_path=stereoisomers_path,
        chemistry=chemistry,
    )


def command_build(args: argparse.Namespace) -> int:
    """Run the ``build`` command."""
    inputs = resolve_build_inputs(args)
    catalog = compat.call_legacy(
        "_load_catalog",
        vars(catalog_module),
        "load_catalog",
        inputs.residue_files,
        ccd_cache=inputs.ccd_cache,
        ccd_offline=inputs.ccd_offline,
    )
    if inputs.chains_from_spec:
        return build_multi_chain_command(inputs, catalog)
    return build_single_chain_command(inputs, catalog)


def extract_output_settings(
    inputs: BuildInputs,
) -> Tuple[Any, Optional[str], str]:
    """Validate build output/manifest paths and resolve the output format."""
    output = inputs.output
    if output is None:
        raise CLIError(
            "no output path specified; use -o/--output or set 'output' in the "
            "spec file"
        )
    if not str(output).strip():
        raise CLIError("output path must not be empty")
    manifest_path = inputs.manifest_path
    if manifest_path is not None and not str(manifest_path).strip():
        raise CLIError("manifest path must not be empty")
    inputs.output = output
    inputs.manifest_path = manifest_path
    check_build_path_collisions(inputs)
    output_format = _call_resolve_output_format(
        output, inputs.format_explicit
    )
    return output, manifest_path, output_format


def build_single_chain_command(inputs: BuildInputs, catalog: Any) -> int:
    """Execute a single-chain build from merged inputs."""
    prefix = ""
    if inputs.residues_from_spec and inputs.spec_path:
        prefix = "spec file '{}': ".format(inputs.spec_path)
    parsed = _call_parse_sequence_value(
        inputs.residues_value, catalog, prefix=prefix
    )

    if inputs.ss_cli is not None:
        ss_arg = _call_parse_cli_ss(inputs.ss_cli, parsed.length)
    elif inputs.ss_from_spec:
        ss_arg = inputs.ss_spec
    else:
        ss_arg = "l"

    rotamers_map = inputs.rotamers
    if rotamers_map is not None:
        try:
            rotamers_map = _call_validate_rotamer_mapping(
                rotamers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            if (
                inputs.rotamers_path is None
                and inputs.residues_from_spec
                and inputs.spec_path
            ):
                raise CLIError(
                    "spec file '{}': invalid rotamers: {}".format(
                        inputs.spec_path, exc
                    )
                ) from exc
            raise CLIError("invalid rotamers: {}".format(exc)) from exc

    stereoisomers_map = inputs.stereoisomers
    if stereoisomers_map is not None:
        try:
            stereoisomers_map = _call_validate_stereoisomers_mapping(
                stereoisomers_map, parsed.api_sequence, catalog
            )
        except ValueError as exc:
            if (
                inputs.stereoisomers_path is None
                and inputs.residues_from_spec
                and inputs.spec_path
            ):
                raise CLIError(
                    "spec file '{}': invalid stereoisomers: {}".format(
                        inputs.spec_path, exc
                    )
                ) from exc
            if inputs.stereoisomers_path is not None:
                raise CLIError(
                    "invalid stereoisomers file '{}': {}".format(
                        inputs.stereoisomers_path, exc
                    )
                ) from exc
            raise CLIError(
                "invalid stereoisomers: {}".format(exc)
            ) from exc

    extract_output_settings(inputs)
    use_multi_chain = inputs.models > 1
    capped_sequence = _call_capped_sequence_tokens(
        parsed.api_sequence, inputs.cap
    )
    if use_multi_chain:
        single_chain_mapping = {
            "chain_id": "A",
            "sequence": parsed.api_sequence,
            "secondary_structure": ss_arg,
            "cap": inputs.cap,
            "rotamers": rotamers_map,
        }
        if stereoisomers_map is not None:
            single_chain_mapping["stereoisomers"] = stereoisomers_map
        try:
            structure = _call_build_multi_chain(
                [single_chain_mapping],
                catalog=catalog,
                spacing=inputs.spacing,
                models=inputs.models,
                layout=inputs.layout,
            )
        except ValueError as exc:
            message = str(exc)
            single_prefix = (
                "Invalid chain at index 0 (chain_id='A'): "
            )
            if message.startswith(single_prefix):
                message = message[len(single_prefix):]
            if message.startswith(
                "secondary_structure"
            ) or message.startswith("ss must be"):
                raise CLIError(
                    "{}invalid secondary_structure: {}".format(
                        prefix, message
                    )
                ) from exc
            raise CLIError(message) from exc
    else:
        build_kwargs = {
            "secondary_structure": ss_arg,
            "cap": inputs.cap,
            "rotamers": rotamers_map,
        }
        if stereoisomers_map is not None:
            build_kwargs["stereoisomers"] = stereoisomers_map
        try:
            structure = _call_build_peptide(
                parsed.api_sequence,
                catalog=catalog,
                **build_kwargs,
            )
        except ValueError as exc:
            message = str(exc)
            if message.startswith(
                "secondary_structure"
            ) or message.startswith("ss must be"):
                raise CLIError(
                    "{}invalid secondary_structure: {}".format(
                        prefix, message
                    )
                ) from exc
            raise CLIError(message) from exc

    structure, chemistry_payload = _apply_chemistry_postprocessing(
        structure, inputs.chemistry
    )

    report = None
    validation_payload_override = None
    if inputs.validation_enabled:
        model_ids = _structure_model_ids(structure)
        model_reports: List[Tuple[int, Any]] = []
        try:
            for model_id in model_ids:
                model_report = _call_validate_structure(
                    structure,
                    sequence=parsed.api_sequence,
                    model_id=model_id,
                    catalog=catalog,
                    chain_id="A",
                )
                model_reports.append((model_id, model_report))
        except ValueError as exc:
            raise CLIError("validation failed: {}".format(exc)) from exc
        if len(model_reports) == 1:
            report = model_reports[0][1]
            if report.errors:
                print(report.summary(), file=sys.stderr)
                return 1
            if report.warnings:
                print(report.summary(), file=sys.stderr)
        else:
            total_errors = sum(
                len(model_report.errors)
                for _model_id, model_report in model_reports
            )
            total_warnings = sum(
                len(model_report.warnings)
                for _model_id, model_report in model_reports
            )
            if total_errors or total_warnings:
                print(
                    single_model_validation_summary_text(model_reports),
                    file=sys.stderr,
                )
            if total_errors:
                return 1
            validation_payload_override = single_model_validation_payload(
                model_reports
            )

    token_infos = parsed.tokens
    if parsed.is_legacy and not token_infos:
        token_infos = _call_legacy_residue_infos(
            parsed.api_sequence, catalog, prefix
        )

    ensure_parent_dir(inputs.output, "output")
    if inputs.manifest_path is not None:
        ensure_parent_dir(inputs.manifest_path, "manifest")

    output_format = _call_resolve_output_format(
        inputs.output, inputs.format_explicit
    )
    header_lines = None
    if use_multi_chain:
        header_text = _call_build_multi_chain_pdb_header(
            [
                {
                    "chain_id": "A",
                    "capped_sequence": capped_sequence,
                    "token_infos": token_infos,
                    "cap": inputs.cap,
                    "stereoisomers": stereoisomers_map,
                }
            ],
            inputs.models,
        )
    else:
        header_text = _call_build_pdb_header(
            parsed.standard_only,
            capped_sequence,
            token_infos,
            inputs.cap,
            stereoisomers=stereoisomers_map,
        )
    header_lines = header_text.splitlines()
    output_text = _call_serialize_structure(
        structure, output_format, header_lines=header_lines
    )
    _call_write_text_atomic(inputs.output, output_text, what="output")

    if inputs.manifest_path is not None:
        chains_entry = None
        if use_multi_chain:
            chains_entry = chain_manifest_entry(
                "A",
                parsed,
                token_infos,
                inputs.cap,
                ss_arg,
                rotamers_map,
                stereoisomers=stereoisomers_map,
            )
        manifest = build_single_manifest(
            parsed,
            token_infos,
            inputs,
            ss_arg,
            report,
            catalog,
            output_format,
            rotamers_map,
            chains_entry=chains_entry,
            validation_payload_override=validation_payload_override,
            stereoisomers=stereoisomers_map,
            chemistry=chemistry_payload,
        )
        manifest_text = (
            json.dumps(_call_json_safe(manifest), indent=2, allow_nan=False) + "\n"
        )
        _call_write_text_atomic(
            inputs.manifest_path, manifest_text, what="manifest"
        )

    labels = "-".join(
        "{}{}".format(index + 1, key)
        for index, key in enumerate(capped_sequence)
    )
    print(
        " ==> Peptide {} has been generated and saved to {}. \n ==> May you good day !".format(
            labels, inputs.output
        )
    )
    return 0


def _format_multi_chain_build_error(
    message: str,
    inputs: BuildInputs,
    chains_meta: Sequence[Dict[str, Any]],
) -> str:
    """Add spec/chain context and normalize secondary-structure wording."""
    spec_context = (
        "spec file '{}': ".format(inputs.spec_path)
        if inputs.spec_path
        else ""
    )
    for index, meta in enumerate(chains_meta):
        api_prefix = "Invalid chain at index {} (chain_id={!r}): ".format(
            index, meta["chain_id"]
        )
        if not message.startswith(api_prefix):
            continue
        detail = message[len(api_prefix):]
        chain_context = "chains[{}] (chain_id={!r})".format(
            index, meta["chain_id"]
        )
        if detail.startswith("secondary_structure") or detail.startswith(
            "ss must be"
        ):
            return "{}{}: invalid secondary_structure: {}".format(
                spec_context, chain_context, detail
            )
        return "{}{}: {}".format(spec_context, chain_context, detail)
    return spec_context + message


def build_multi_chain_command(inputs: BuildInputs, catalog: Any) -> int:
    """Execute a multi-chain build from spec chain definitions."""
    chains_meta: List[Dict[str, Any]] = []
    chain_mappings: List[Dict[str, Any]] = []
    for index, chain_spec in enumerate(inputs.chains_value or []):
        chain_id = chain_spec["chain_id"]
        chain_prefix = "spec file '{}': chains[{}] (chain_id={!r}): ".format(
            inputs.spec_path, index, chain_id
        )
        parsed = _call_parse_sequence_value(
            chain_spec["residues"], catalog, prefix=chain_prefix
        )
        ss_arg = chain_spec.get("secondary_structure", "l")
        cap = chain_spec.get("cap", 0)
        rotamers_map = chain_spec.get("rotamers")
        if rotamers_map is not None:
            try:
                rotamers_map = _call_validate_rotamer_mapping(
                    rotamers_map, parsed.api_sequence, catalog
                )
            except ValueError as exc:
                raise CLIError(
                    "{}invalid rotamers: {}".format(chain_prefix, exc)
                ) from exc
        stereoisomers_map = chain_spec.get("stereoisomers")
        if stereoisomers_map is not None:
            try:
                stereoisomers_map = (
                    _call_validate_stereoisomers_mapping(
                        stereoisomers_map, parsed.api_sequence, catalog
                    )
                )
            except ValueError as exc:
                raise CLIError(
                    "{}invalid stereoisomers: {}".format(
                        chain_prefix, exc
                    )
                ) from exc
        token_infos = parsed.tokens
        if parsed.is_legacy and not token_infos:
            token_infos = _call_legacy_residue_infos(
                parsed.api_sequence, catalog, chain_prefix
            )
        capped_sequence = _call_capped_sequence_tokens(
            parsed.api_sequence, cap
        )
        chains_meta.append(
            {
                "chain_id": chain_id,
                "parsed": parsed,
                "token_infos": token_infos,
                "capped_sequence": capped_sequence,
                "cap": cap,
                "ss_arg": ss_arg,
                "rotamers": rotamers_map,
                "stereoisomers": stereoisomers_map,
                "offset": chain_spec.get("offset"),
            }
        )
        mapping = {
            "chain_id": chain_id,
            "sequence": parsed.api_sequence,
            "secondary_structure": ss_arg,
            "cap": cap,
            "rotamers": rotamers_map,
        }
        if stereoisomers_map is not None:
            mapping["stereoisomers"] = stereoisomers_map
        if chain_spec.get("offset") is not None:
            mapping["offset"] = chain_spec["offset"]
        chain_mappings.append(mapping)

    extract_output_settings(inputs)
    try:
        structure = _call_build_multi_chain(
            chain_mappings,
            catalog=catalog,
            spacing=inputs.spacing,
            models=inputs.models,
            layout=inputs.layout,
        )
    except ValueError as exc:
        raise CLIError(
            _format_multi_chain_build_error(str(exc), inputs, chains_meta)
        ) from exc

    structure, chemistry_payload = _apply_chemistry_postprocessing(
        structure, inputs.chemistry
    )

    chain_reports: List[Tuple[str, Any]] = []
    model_ids = _structure_model_ids(structure)
    reports_by_chain_model: Dict[str, Dict[int, Any]] = {
        meta["chain_id"]: {} for meta in chains_meta
    }
    interchain_reports: List[Tuple[int, Any]] = []
    if inputs.validation_enabled:
        for meta in chains_meta:
            chain_id = meta["chain_id"]
            for model_id in model_ids:
                try:
                    report = _call_validate_structure(
                        structure,
                        sequence=meta["parsed"].api_sequence,
                        model_id=model_id,
                        catalog=catalog,
                        chain_id=chain_id,
                    )
                except ValueError as exc:
                    raise CLIError(
                        "validation failed for chain {!r}: {}".format(
                            chain_id, exc
                        )
                    ) from exc
                reports_by_chain_model[chain_id][model_id] = report
        if len(model_ids) == 1:
            model_id = model_ids[0]
            chain_reports = [
                (
                    meta["chain_id"],
                    reports_by_chain_model[meta["chain_id"]][model_id],
                )
                for meta in chains_meta
            ]
            if len(chains_meta) > 1:
                try:
                    interchain_report = _call_check_interchain_clashes(
                        structure,
                        model_id=model_id,
                        chain_ids=[meta["chain_id"] for meta in chains_meta],
                    )
                except (TypeError, ValueError) as exc:
                    raise CLIError(
                        "validation failed: {}".format(exc)
                    ) from exc
                if getattr(interchain_report, "issues", None):
                    interchain_reports.append((model_id, interchain_report))
        else:
            for model_id in model_ids:
                if len(chains_meta) > 1:
                    try:
                        interchain_report = _call_check_interchain_clashes(
                            structure,
                            model_id=model_id,
                            chain_ids=[
                                meta["chain_id"] for meta in chains_meta
                            ],
                        )
                    except (TypeError, ValueError) as exc:
                        raise CLIError(
                            "validation failed: {}".format(exc)
                        ) from exc
                    if getattr(interchain_report, "issues", None):
                        interchain_reports.append(
                            (model_id, interchain_report)
                        )
        chain_reports_for_summary: Sequence[Tuple[str, Any]]
        if len(model_ids) == 1:
            chain_reports_for_summary = chain_reports
            summary_text = multi_validation_summary_text(
                chain_reports_for_summary,
                interchain_reports=interchain_reports,
            )
        else:
            chain_reports_for_summary = [
                (
                    meta["chain_id"],
                    reports_by_chain_model[meta["chain_id"]][model_ids[0]],
                )
                for meta in chains_meta
            ]
            summary_text = multi_validation_summary_text(
                chain_reports_for_summary,
                model_ids=model_ids,
                reports_by_chain_model={
                    chain_id: [
                        (model_id, reports_by_chain_model[chain_id][model_id])
                        for model_id in model_ids
                    ]
                    for chain_id in reports_by_chain_model
                },
                interchain_reports=interchain_reports,
            )
        total_errors = sum(
            len(report.errors)
            for reports in reports_by_chain_model.values()
            for report in reports.values()
        ) + sum(
            len(report.errors) for _model_id, report in interchain_reports
        )
        total_warnings = sum(
            len(report.warnings)
            for reports in reports_by_chain_model.values()
            for report in reports.values()
        ) + sum(
            len(report.warnings) for _model_id, report in interchain_reports
        )
        if total_errors:
            print(summary_text, file=sys.stderr)
            return 1
        if total_warnings:
            print(summary_text, file=sys.stderr)
        if len(model_ids) == 1:
            validation_payload = multi_validation_payload(chain_reports)
            add_interchain_validation_issues(
                validation_payload, interchain_reports
            )
        else:
            validation_payload = multi_model_validation_payload(
                [meta["chain_id"] for meta in chains_meta],
                model_ids,
                reports_by_chain_model,
                interchain_reports,
            )
    else:
        validation_payload = multi_validation_payload(
            [(meta["chain_id"], None) for meta in chains_meta]
        )

    ensure_parent_dir(inputs.output, "output")
    if inputs.manifest_path is not None:
        ensure_parent_dir(inputs.manifest_path, "manifest")

    output_format = _call_resolve_output_format(
        inputs.output, inputs.format_explicit
    )
    header_lines = None
    header_text = _call_build_multi_chain_pdb_header(
        [
            {
                "chain_id": meta["chain_id"],
                "capped_sequence": meta["capped_sequence"],
                "token_infos": meta["token_infos"],
                "cap": meta["cap"],
                "stereoisomers": meta["stereoisomers"],
            }
            for meta in chains_meta
        ],
        inputs.models,
    )
    header_lines = header_text.splitlines()
    output_text = _call_serialize_structure(
        structure, output_format, header_lines=header_lines
    )
    _call_write_text_atomic(inputs.output, output_text, what="output")

    if inputs.manifest_path is not None:
        chain_entries = [
            chain_manifest_entry(
                meta["chain_id"],
                meta["parsed"],
                meta["token_infos"],
                meta["cap"],
                meta["ss_arg"],
                meta["rotamers"],
                meta.get("offset"),
                stereoisomers=meta["stereoisomers"],
            )
            for meta in chains_meta
        ]
        manifest = build_multi_manifest(
            chain_entries,
            inputs,
            validation_payload,
            catalog,
            output_format,
            chemistry=chemistry_payload,
        )
        manifest_text = (
            json.dumps(_call_json_safe(manifest), indent=2, allow_nan=False) + "\n"
        )
        _call_write_text_atomic(
            inputs.manifest_path, manifest_text, what="manifest"
        )

    labels = "; ".join(
        "{}:{}".format(
            meta["chain_id"],
            "-".join(
                "{}{}".format(index + 1, key)
                for index, key in enumerate(meta["capped_sequence"])
            ),
        )
        for meta in chains_meta
    )
    print(
        " ==> Peptide {} has been generated and saved to {}. \n ==> May you good day !".format(
            labels, inputs.output
        )
    )
    return 0
