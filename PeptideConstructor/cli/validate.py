"""Validate command for checking geometry/stereochemistry of a structure."""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import catalog as catalog_module
from . import common as common_module
from . import compat
from . import parse as parse_module
from .common import CLIError


def _call_load_catalog(
    residue_files: Any,
    *,
    ccd_cache: Any,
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


def _call_parse_structure_input(
    path: str,
    *,
    format_override: Any = None,
    hint: Any = None,
) -> Any:
    return compat.call_legacy(
        "_parse_structure_input",
        vars(common_module),
        "parse_structure_input",
        path,
        format_override=format_override,
        hint=hint,
    )


def _call_validate_structure(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "validate_structure",
        vars(common_module),
        "validate_structure",
        *args,
        **kwargs,
    )


def _call_json_safe(value: Any) -> Any:
    return compat.call_legacy(
        "_json_safe", vars(common_module), "json_safe", value
    )


def _call_check_interchain_clashes(*args: Any, **kwargs: Any) -> Any:
    return compat.call_legacy(
        "check_interchain_clashes",
        vars(common_module),
        "check_interchain_clashes",
        *args,
        **kwargs,
    )


def _call_write_text_atomic(path: Any, content: str, what: str = "output") -> None:
    compat.call_legacy(
        "_write_text_atomic",
        vars(common_module),
        "write_text_atomic",
        path,
        content,
        what,
    )


@dataclass(frozen=True)
class ValidateScope:
    """Resolved model/chain selection for one ``validate`` invocation."""

    model_ids: Tuple[int, ...]
    chain_id: Optional[str]
    all_models: bool
    all_chains: bool


def _structure_models(structure: Any) -> List[Any]:
    try:
        return list(structure.get_models())
    except AttributeError:
        return list(structure)


def _structure_model_ids(structure: Any) -> List[int]:
    return [model.id for model in _structure_models(structure)]


def _model_chain_ids(structure: Any, model_id: int) -> List[str]:
    available = _structure_model_ids(structure)
    if model_id not in available:
        raise CLIError(
            "Model {} not found in the structure (available models: {})".format(
                model_id, available
            )
        )
    try:
        model = structure[model_id]
    except (KeyError, IndexError, TypeError):
        raise CLIError(
            "Model {} not found in the structure (available models: {})".format(
                model_id, available
            )
        ) from None
    return [chain.id for chain in model.get_chains()]


def _normalized_format(value: Any) -> Optional[str]:
    if value is None:
        return None
    return str(value).strip().lower()


def _resolve_json_mode(args: argparse.Namespace) -> bool:
    json_flag = bool(getattr(args, "json_output", False))
    fmt = _normalized_format(getattr(args, "format", None))
    if fmt not in (None, "text", "json"):
        raise CLIError(
            "unknown validate output format {!r} (expected text or json)".format(
                getattr(args, "format", None)
            )
        )
    if json_flag and fmt == "text":
        raise CLIError("--json cannot be combined with --format text")
    return json_flag or fmt == "json"


def _fail_on_warnings(args: argparse.Namespace) -> bool:
    return bool(getattr(args, "fail_on_warnings", False))


def _reject_reserved_dash_path(value: Any, what: str) -> None:
    """Reject the reserved ``'-'`` path: stdin/stdout modes do not exist."""
    if isinstance(value, str) and value.strip() == "-":
        raise CLIError(
            "{} '-' is not supported: provide a file path (stdin/stdout "
            "conventions are not implemented)".format(what)
        )


def _reject_dash_paths(args: argparse.Namespace) -> None:
    """Reject ``-`` for every validate path option without stdin semantics."""
    _reject_reserved_dash_path(getattr(args, "input", None), "input")
    residue_files = getattr(args, "residue_file", None) or []
    if isinstance(residue_files, (str, os.PathLike)):
        residue_files = [residue_files]
    for path in residue_files:
        _reject_reserved_dash_path(path, "--residue-file")
    _reject_reserved_dash_path(
        getattr(args, "ccd_cache", None), "--ccd-cache"
    )
    _reject_reserved_dash_path(getattr(args, "output", None), "--output")


def _prepare_validate_output(args: argparse.Namespace) -> Optional[str]:
    output = getattr(args, "output", None)
    if output is None:
        return None
    text = str(output)
    if not text.strip():
        raise CLIError("output path must not be empty")
    input_path = getattr(args, "input", None)
    if input_path is not None and (
        common_module.path_identity(text)
        == common_module.path_identity(input_path)
    ):
        raise CLIError(
            "--output path must not be the same as the input path: '{}'".format(
                text
            )
        )
    common_module.ensure_parent_dir(text, "output")
    return text


def _resolved_input_format(args: argparse.Namespace) -> str:
    explicit = getattr(args, "input_format", None)
    if explicit is not None:
        return str(explicit).strip().lower()
    suffix = os.path.splitext(str(getattr(args, "input", "")))[1].lower()
    if suffix in (".cif", ".mmcif"):
        return "mmcif"
    return "pdb"


def _sequence_display(args: argparse.Namespace) -> str:
    sequence = getattr(args, "sequence", None)
    if sequence is None:
        return "none"
    return common_module.sanitize_display(str(sequence))


def _verbose_line(
    args: argparse.Namespace,
    *,
    scope: ValidateScope,
    input_format: str,
    output_path: Optional[str],
    json_mode: bool,
) -> str:
    model_label = "all" if scope.all_models else str(scope.model_ids[0])
    chain_label = "all" if scope.all_chains else str(scope.chain_id)
    return (
        "verbose: validate input={} format={} model={} chain={} sequence={} "
        "fail_on_warnings={} output={} json={}"
    ).format(
        common_module.sanitize_display(getattr(args, "input", "")),
        input_format,
        model_label,
        chain_label,
        _sequence_display(args),
        str(_fail_on_warnings(args)).lower(),
        output_path if output_path is not None else "stdout",
        str(bool(json_mode)).lower(),
    )


def _dry_run_plan(
    args: argparse.Namespace,
    *,
    scope: ValidateScope,
    input_format: str,
    output_path: Optional[str],
    json_mode: bool,
) -> str:
    model_label = "all" if scope.all_models else str(scope.model_ids[0])
    if scope.all_chains:
        chain_label = "all"
    else:
        chain_label = "'{}'".format(
            common_module.sanitize_display(scope.chain_id)
        )
    lines = [
        "Dry run: validate",
        "  input: {}".format(
            common_module.sanitize_display(getattr(args, "input", ""))
        ),
        "  format: {}".format(input_format),
        "  model: {}".format(model_label),
        "  chain: {}".format(chain_label),
        "  sequence: {}".format(_sequence_display(args)),
        "  fail_on_warnings: {}".format(
            str(_fail_on_warnings(args)).lower()
        ),
        "  output: {}".format(
            output_path if output_path is not None else "stdout"
        ),
        "  json: {}".format(str(bool(json_mode)).lower()),
    ]
    return "\n".join(lines)


def _check_chain_available(
    structure: Any,
    model_ids: Sequence[int],
    chain_model_id: int,
    chain_id: str,
    available_chains: Sequence[str],
) -> None:
    if chain_id not in available_chains:
        raise CLIError(
            "Chain {!r} not found in model {} (available chains: {}); use "
            "--chain ID or --all-chains".format(
                chain_id, chain_model_id, list(available_chains)
            )
        )
    for model_id in model_ids:
        if model_id == chain_model_id:
            continue
        model_chains = _model_chain_ids(structure, model_id)
        if chain_id not in model_chains:
            raise CLIError(
                "Chain {!r} not found in model {} (available chains: {}); "
                "use --chain ID or --all-chains".format(
                    chain_id, model_id, model_chains
                )
            )


def _resolve_validate_scope(
    args: argparse.Namespace, structure: Any
) -> ValidateScope:
    all_models = bool(getattr(args, "all_models", False))
    all_chains = bool(getattr(args, "all_chains", False))
    quiet = bool(getattr(args, "quiet", False))
    notes: List[str] = []
    model_ids = _structure_model_ids(structure)
    if not model_ids:
        raise CLIError("structure contains no models")
    model_arg = getattr(args, "model", None)
    if all_models:
        selected_model_ids = list(model_ids)
        selected_model_id = None
        chain_model_id = model_ids[0]
    else:
        if model_arg is not None:
            selected_model_id = model_arg
            if selected_model_id not in model_ids:
                raise CLIError(
                    "Model {} not found in the structure (available models: "
                    "{})".format(selected_model_id, model_ids)
                )
        else:
            selected_model_id = 0
            if selected_model_id not in model_ids:
                raise CLIError(
                    "Model {} not found in the structure (available models: "
                    "{})".format(selected_model_id, model_ids)
                )
            if len(model_ids) > 1 and not quiet:
                notes.append(
                    "note: structure has {} models; validating model 0 only "
                    "(use --all-models to validate every model)".format(
                        len(model_ids)
                    )
                )
        selected_model_ids = [selected_model_id]
        chain_model_id = selected_model_id
    available_chains = _model_chain_ids(structure, chain_model_id)
    if all_chains:
        for note in notes:
            print(note, file=sys.stderr)
        return ValidateScope(
            model_ids=tuple(selected_model_ids),
            chain_id=None,
            all_models=all_models,
            all_chains=True,
        )
    chain_arg = getattr(args, "chain", None)
    if chain_arg is not None:
        chain_id = chain_arg
        _check_chain_available(
            structure,
            selected_model_ids,
            chain_model_id,
            chain_id,
            available_chains,
        )
    elif len(available_chains) == 1:
        chain_id = available_chains[0]
        _check_chain_available(
            structure,
            selected_model_ids,
            chain_model_id,
            chain_id,
            available_chains,
        )
    elif "A" in available_chains:
        chain_id = "A"
        if not quiet:
            if all_models:
                notes.append(
                    "note: structure has {} chains ({}); validating chain 'A' "
                    "across all models only (use --all-chains to validate all "
                    "chains, or --chain ID)".format(
                        len(available_chains),
                        ", ".join(str(chain) for chain in available_chains),
                    )
                )
            else:
                notes.append(
                    "note: structure has {} chains ({}); validating chain 'A' "
                    "in model {} only (use --all-chains to validate all "
                    "chains, or --chain ID)".format(
                        len(available_chains),
                        ", ".join(str(chain) for chain in available_chains),
                        selected_model_id,
                    )
                )
        _check_chain_available(
            structure,
            selected_model_ids,
            chain_model_id,
            chain_id,
            available_chains,
        )
    else:
        raise CLIError(
            "Chain 'A' not found in model {} (available chains: {}); use "
            "--chain ID or --all-chains".format(
                chain_model_id, available_chains
            )
        )
    for note in notes:
        print(note, file=sys.stderr)
    return ValidateScope(
        model_ids=tuple(selected_model_ids),
        chain_id=chain_id,
        all_models=all_models,
        all_chains=False,
    )


def _issue_dict(
    issue: Any,
    *,
    chain_id: Optional[str] = None,
    model_id: Optional[int] = None,
    include_chain: bool = False,
    include_model: bool = False,
) -> Dict[str, Any]:
    payload = common_module.issue_to_dict(issue)
    if include_chain:
        payload["chain_id"] = chain_id
    if include_model:
        payload["model_id"] = model_id
    return payload


def _format_issue_line(
    issue: Any,
    *,
    chain_id: Optional[str] = None,
    model_id: Optional[int] = None,
    interchain: bool = False,
) -> str:
    location_parts = []
    if interchain:
        location_parts.append("interchain")
    elif chain_id is not None:
        location_parts.append("chain {}".format(chain_id))
    if model_id is not None:
        location_parts.append("model {}".format(model_id))
    if not interchain:
        if issue.residue_id is not None:
            location_parts.append("residue {}".format(issue.residue_id))
        else:
            location_parts.append("structure")
    location = " ".join(location_parts) if location_parts else "structure"
    detail = ""
    if issue.value is not None and issue.expected is not None:
        detail = " (value={:.3f}, expected={:.3f})".format(
            issue.value, issue.expected
        )
    return "- [{}] {} @ {}: {}{}".format(
        issue.severity, issue.code, location, issue.message, detail
    )


def _single_summary_text(
    report: Any, *, model_id: int, chain_id: str
) -> str:
    errors = len(report.errors)
    warnings = len(report.warnings)
    if not report.issues:
        return "Validation OK: 0 errors, 0 warnings (model {}, chain {!r})".format(
            model_id, chain_id
        )
    lines = [
        "Validation: {} error(s), {} warning(s) (model {}, chain {!r}).".format(
            errors, warnings, model_id, chain_id
        )
    ]
    for issue in report.issues:
        lines.append(_format_issue_line(issue))
    return "\n".join(lines)


def _scoped_summary_text(
    total_errors: int,
    total_warnings: int,
    records: Sequence[Tuple[Any, Optional[str], Optional[int], bool]],
    scope_phrase: str,
) -> str:
    if not records:
        return "Validation OK: 0 errors, 0 warnings{}.".format(scope_phrase)
    lines = [
        "Validation: {} error(s), {} warning(s){}.".format(
            total_errors, total_warnings, scope_phrase
        )
    ]
    for issue, chain_id, model_id, interchain in records:
        lines.append(
            _format_issue_line(
                issue,
                chain_id=chain_id,
                model_id=model_id,
                interchain=interchain,
            )
        )
    return "\n".join(lines)


def _validate_payload(
    *,
    ok: bool,
    errors: int,
    warnings: int,
    warnings_as_errors: bool,
    summary: str,
    issues: List[Dict[str, Any]],
    model_id: Optional[int],
    chain_id: Optional[str],
    extra: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    passed = bool(ok) and not (
        warnings_as_errors and warnings > 0
    )
    payload: Dict[str, Any] = {
        "schema_version": 1,
        "ok": bool(ok),
        "passed": passed,
        "warnings_as_errors": bool(warnings_as_errors),
        "summary": summary,
        "errors": errors,
        "warnings": warnings,
        "issues": issues,
        "model_id": model_id,
        "chain_id": chain_id,
    }
    if extra:
        payload.update(extra)
    return payload


def _emit_json_error(args: argparse.Namespace, exc: CLIError) -> None:
    message = str(exc)
    payload = _validate_payload(
        ok=False,
        errors=1,
        warnings=0,
        warnings_as_errors=_fail_on_warnings(args),
        summary="error: {}".format(message),
        issues=[
            {
                "severity": "error",
                "code": "cli_error",
                "residue_id": None,
                "message": message,
                "value": None,
                "expected": None,
            }
        ],
        model_id=None,
        chain_id=None,
        extra={"error": message},
    )
    print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))


def _emit_validate_output(
    args: argparse.Namespace,
    *,
    json_mode: bool,
    payload: Dict[str, Any],
    summary: str,
    output_path: Optional[str],
    failed: bool,
) -> None:
    quiet = bool(getattr(args, "quiet", False))
    if json_mode:
        text = json.dumps(
            _call_json_safe(payload), indent=2, allow_nan=False
        )
        if output_path is not None:
            _call_write_text_atomic(output_path, text + "\n", "output")
            return
        print(text)
        return
    if output_path is not None:
        _call_write_text_atomic(output_path, summary + "\n", "output")
        if quiet and failed:
            print(summary, file=sys.stderr)
        return
    if quiet:
        if failed:
            print(summary, file=sys.stderr)
        return
    print(summary)


def _exit_code(
    total_errors: int, total_warnings: int, fail_on_warnings: bool
) -> int:
    if total_errors:
        return 1
    if fail_on_warnings and total_warnings:
        return 1
    return 0


def _command_validate_single(
    args: argparse.Namespace,
    structure: Any,
    seq_arg: Any,
    catalog: Any,
    *,
    scope: Optional[ValidateScope] = None,
    json_mode: Optional[bool] = None,
    output_path: Optional[str] = None,
) -> int:
    if scope is None:
        scope = _resolve_validate_scope(args, structure)
    if json_mode is None:
        json_mode = _resolve_json_mode(args)
    if output_path is None:
        output_path = _prepare_validate_output(args)
    model_id = scope.model_ids[0]
    chain_id = scope.chain_id
    try:
        report = _call_validate_structure(
            structure,
            sequence=seq_arg,
            model_id=model_id,
            chain_id=chain_id,
            catalog=catalog,
        )
    except ValueError as exc:
        raise CLIError(str(exc)) from exc

    errors = len(report.errors)
    warnings = len(report.warnings)
    warnings_as_errors = _fail_on_warnings(args)
    summary = _single_summary_text(
        report, model_id=model_id, chain_id=chain_id
    )
    payload = _validate_payload(
        ok=bool(report.ok),
        errors=errors,
        warnings=warnings,
        warnings_as_errors=warnings_as_errors,
        summary=summary,
        issues=[
            common_module.issue_to_dict(issue) for issue in report.issues
        ],
        model_id=model_id,
        chain_id=chain_id,
    )
    _emit_validate_output(
        args,
        json_mode=json_mode,
        payload=payload,
        summary=summary,
        output_path=output_path,
        failed=bool(errors) or (warnings_as_errors and bool(warnings)),
    )
    return _exit_code(errors, warnings, warnings_as_errors)


def _command_validate_all_models(
    args: argparse.Namespace,
    structure: Any,
    seq_arg: Any,
    catalog: Any,
    *,
    scope: Optional[ValidateScope] = None,
    json_mode: Optional[bool] = None,
    output_path: Optional[str] = None,
) -> int:
    if scope is None:
        scope = _resolve_validate_scope(args, structure)
    if json_mode is None:
        json_mode = _resolve_json_mode(args)
    if output_path is None:
        output_path = _prepare_validate_output(args)
    chain_id = scope.chain_id
    model_ids = _structure_model_ids(structure)
    model_entries: List[Dict[str, Any]] = []
    aggregated_issues: List[Dict[str, Any]] = []
    summary_records: List[Tuple[Any, Optional[str], Optional[int], bool]] = []
    total_errors = 0
    total_warnings = 0
    all_ok = True
    for model_id in model_ids:
        try:
            report = _call_validate_structure(
                structure,
                sequence=seq_arg,
                model_id=model_id,
                chain_id=chain_id,
                catalog=catalog,
            )
        except ValueError as exc:
            raise CLIError(str(exc)) from exc
        model_ok = bool(report.ok)
        model_errors = len(report.errors)
        model_warnings = len(report.warnings)
        all_ok = all_ok and model_ok
        total_errors += model_errors
        total_warnings += model_warnings
        model_issue_payloads = []
        for issue in report.issues:
            plain = common_module.issue_to_dict(issue)
            model_issue_payloads.append(plain)
            aggregated_issues.append(
                _issue_dict(
                    issue,
                    chain_id=chain_id,
                    model_id=model_id,
                    include_chain=True,
                    include_model=True,
                )
            )
            summary_records.append((issue, chain_id, model_id, False))
        model_entries.append(
            {
                "model_id": model_id,
                "chain_id": chain_id,
                "ok": model_ok,
                "errors": model_errors,
                "warnings": model_warnings,
                "issues": model_issue_payloads,
            }
        )

    warnings_as_errors = _fail_on_warnings(args)
    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} model(s) for chain {!r}".format(len(model_ids), chain_id),
    )
    payload = _validate_payload(
        ok=all_ok,
        errors=total_errors,
        warnings=total_warnings,
        warnings_as_errors=warnings_as_errors,
        summary=summary,
        issues=aggregated_issues,
        model_id=None,
        chain_id=chain_id,
        extra={
            "model_ids": list(model_ids),
            "models": model_entries,
        },
    )
    _emit_validate_output(
        args,
        json_mode=json_mode,
        payload=payload,
        summary=summary,
        output_path=output_path,
        failed=bool(total_errors)
        or (warnings_as_errors and bool(total_warnings)),
    )
    return _exit_code(total_errors, total_warnings, warnings_as_errors)


def _command_validate_all_chains(
    args: argparse.Namespace,
    structure: Any,
    catalog: Any,
    *,
    scope: Optional[ValidateScope] = None,
    json_mode: Optional[bool] = None,
    output_path: Optional[str] = None,
) -> int:
    if scope is None:
        scope = _resolve_validate_scope(args, structure)
    if json_mode is None:
        json_mode = _resolve_json_mode(args)
    if output_path is None:
        output_path = _prepare_validate_output(args)
    model_id = scope.model_ids[0]
    chain_ids = _model_chain_ids(structure, model_id)
    chain_entries: List[Dict[str, Any]] = []
    aggregated_issues: List[Dict[str, Any]] = []
    summary_records: List[Tuple[Any, Optional[str], Optional[int], bool]] = []
    total_errors = 0
    total_warnings = 0
    all_ok = True
    for chain_id in chain_ids:
        try:
            report = _call_validate_structure(
                structure,
                sequence=None,
                model_id=model_id,
                chain_id=chain_id,
                catalog=catalog,
            )
        except ValueError as exc:
            raise CLIError(str(exc)) from exc
        chain_ok = bool(report.ok)
        chain_errors = len(report.errors)
        chain_warnings = len(report.warnings)
        all_ok = all_ok and chain_ok
        total_errors += chain_errors
        total_warnings += chain_warnings
        chain_issue_payloads = []
        for issue in report.issues:
            chain_issue_payloads.append(common_module.issue_to_dict(issue))
            aggregated_issues.append(
                _issue_dict(
                    issue,
                    chain_id=chain_id,
                    model_id=model_id,
                    include_chain=True,
                    include_model=False,
                )
            )
            summary_records.append((issue, chain_id, model_id, False))
        chain_entries.append(
            {
                "chain_id": chain_id,
                "ok": chain_ok,
                "errors": chain_errors,
                "warnings": chain_warnings,
                "issues": chain_issue_payloads,
            }
        )

    try:
        interchain_report = _call_check_interchain_clashes(
            structure, model_id=model_id, chain_ids=chain_ids
        )
    except (TypeError, ValueError) as exc:
        raise CLIError("validation failed: {}".format(exc)) from exc
    interchain_payloads = []
    for issue in getattr(interchain_report, "issues", []):
        interchain_issue = _issue_dict(
            issue,
            chain_id=None,
            model_id=model_id,
            include_chain=True,
            include_model=True,
        )
        interchain_payloads.append(interchain_issue)
        aggregated_issues.append(dict(interchain_issue))
        summary_records.append((issue, None, model_id, True))
        if issue.severity == "error":
            total_errors += 1
            all_ok = False
        elif issue.severity == "warning":
            total_warnings += 1

    warnings_as_errors = _fail_on_warnings(args)
    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} chain(s) in model {}".format(len(chain_ids), model_id),
    )
    payload = _validate_payload(
        ok=all_ok,
        errors=total_errors,
        warnings=total_warnings,
        warnings_as_errors=warnings_as_errors,
        summary=summary,
        issues=aggregated_issues,
        model_id=model_id,
        chain_id=None,
        extra={
            "chain_ids": list(chain_ids),
            "chains": chain_entries,
            "interchain_clashes": interchain_payloads,
        },
    )
    _emit_validate_output(
        args,
        json_mode=json_mode,
        payload=payload,
        summary=summary,
        output_path=output_path,
        failed=bool(total_errors)
        or (warnings_as_errors and bool(total_warnings)),
    )
    return _exit_code(total_errors, total_warnings, warnings_as_errors)


def _command_validate_all_models_chains(
    args: argparse.Namespace,
    structure: Any,
    catalog: Any,
    *,
    scope: Optional[ValidateScope] = None,
    json_mode: Optional[bool] = None,
    output_path: Optional[str] = None,
) -> int:
    if scope is None:
        scope = _resolve_validate_scope(args, structure)
    if json_mode is None:
        json_mode = _resolve_json_mode(args)
    if output_path is None:
        output_path = _prepare_validate_output(args)
    model_ids = _structure_model_ids(structure)
    model_entries: List[Dict[str, Any]] = []
    aggregated_issues: List[Dict[str, Any]] = []
    summary_records: List[Tuple[Any, Optional[str], Optional[int], bool]] = []
    interchain_payloads: List[Dict[str, Any]] = []
    chain_order: List[str] = []
    chain_reports: Dict[str, List[Tuple[int, Any]]] = {}
    total_errors = 0
    total_warnings = 0
    all_ok = True
    for model_id in model_ids:
        chain_ids = _model_chain_ids(structure, model_id)
        model_chain_entries: List[Dict[str, Any]] = []
        model_issues: List[Dict[str, Any]] = []
        model_errors = 0
        model_warnings = 0
        model_ok = True
        for chain_id in chain_ids:
            try:
                report = _call_validate_structure(
                    structure,
                    sequence=None,
                    model_id=model_id,
                    chain_id=chain_id,
                    catalog=catalog,
                )
            except ValueError as exc:
                raise CLIError(str(exc)) from exc
            if chain_id not in chain_reports:
                chain_reports[chain_id] = []
                chain_order.append(chain_id)
            chain_reports[chain_id].append((model_id, report))
            chain_issues = []
            for issue in report.issues:
                chain_issue = _issue_dict(
                    issue,
                    chain_id=chain_id,
                    model_id=model_id,
                    include_chain=True,
                    include_model=True,
                )
                chain_issues.append(common_module.issue_to_dict(issue))
                model_issues.append(dict(chain_issue))
                aggregated_issues.append(dict(chain_issue))
                summary_records.append((issue, chain_id, model_id, False))
                if issue.severity == "error":
                    model_errors += 1
                elif issue.severity == "warning":
                    model_warnings += 1
            if not report.ok:
                model_ok = False
            model_chain_entries.append(
                {
                    "chain_id": chain_id,
                    "ok": bool(report.ok),
                    "errors": len(report.errors),
                    "warnings": len(report.warnings),
                    "issues": chain_issues,
                }
            )
        try:
            interchain_report = _call_check_interchain_clashes(
                structure, model_id=model_id, chain_ids=chain_ids
            )
        except (TypeError, ValueError) as exc:
            raise CLIError("validation failed: {}".format(exc)) from exc
        for issue in getattr(interchain_report, "issues", []):
            interchain_issue = _issue_dict(
                issue,
                chain_id=None,
                model_id=model_id,
                include_chain=True,
                include_model=True,
            )
            interchain_payloads.append(interchain_issue)
            model_issues.append(dict(interchain_issue))
            aggregated_issues.append(dict(interchain_issue))
            summary_records.append((issue, None, model_id, True))
            if issue.severity == "error":
                model_errors += 1
                model_ok = False
            elif issue.severity == "warning":
                model_warnings += 1
        total_errors += model_errors
        total_warnings += model_warnings
        all_ok = all_ok and model_ok
        model_entries.append(
            {
                "model_id": model_id,
                "ok": model_ok,
                "errors": model_errors,
                "warnings": model_warnings,
                "issues": model_issues,
                "chains": model_chain_entries,
            }
        )

    chain_entries: List[Dict[str, Any]] = []
    for chain_id in chain_order:
        entries = chain_reports[chain_id]
        chain_errors = 0
        chain_warnings = 0
        chain_ok = True
        chain_issue_payloads = []
        chain_model_entries = []
        for model_id, report in entries:
            if not report.ok:
                chain_ok = False
            chain_errors += len(report.errors)
            chain_warnings += len(report.warnings)
            model_issues = []
            for issue in report.issues:
                plain = common_module.issue_to_dict(issue)
                model_issues.append(plain)
                chain_issue_payloads.append(
                    dict(
                        plain,
                        model_id=model_id,
                    )
                )
            chain_model_entries.append(
                {
                    "model_id": model_id,
                    "ok": bool(report.ok),
                    "errors": len(report.errors),
                    "warnings": len(report.warnings),
                    "issues": model_issues,
                }
            )
        chain_entries.append(
            {
                "chain_id": chain_id,
                "ok": chain_ok,
                "errors": chain_errors,
                "warnings": chain_warnings,
                "issues": chain_issue_payloads,
                "models": chain_model_entries,
            }
        )

    warnings_as_errors = _fail_on_warnings(args)
    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} chain(s) and {} model(s)".format(
            len(chain_order), len(model_ids)
        ),
    )
    payload = _validate_payload(
        ok=all_ok,
        errors=total_errors,
        warnings=total_warnings,
        warnings_as_errors=warnings_as_errors,
        summary=summary,
        issues=aggregated_issues,
        model_id=None,
        chain_id=None,
        extra={
            "model_ids": list(model_ids),
            "chain_ids": list(chain_order),
            "chains": chain_entries,
            "models": model_entries,
            "interchain_clashes": interchain_payloads,
        },
    )
    _emit_validate_output(
        args,
        json_mode=json_mode,
        payload=payload,
        summary=summary,
        output_path=output_path,
        failed=bool(total_errors)
        or (warnings_as_errors and bool(total_warnings)),
    )
    return _exit_code(total_errors, total_warnings, warnings_as_errors)


def _run_validate_command(
    args: argparse.Namespace, json_mode: bool
) -> int:
    all_models = bool(getattr(args, "all_models", False))
    all_chains = bool(getattr(args, "all_chains", False))
    chain_arg = getattr(args, "chain", None)
    sequence = getattr(args, "sequence", None)
    model_arg = getattr(args, "model", None)
    if all_chains and chain_arg is not None:
        raise CLIError(
            "--chain cannot be combined with --all-chains; omit --chain to "
            "validate every chain"
        )
    if all_chains and sequence is not None:
        raise CLIError(
            "-s/--sequence cannot be combined with --all-chains; validate "
            "individual chains with --chain and -s, or omit -s to validate "
            "every chain"
        )
    if all_models and model_arg is not None:
        raise CLIError(
            "--model cannot be combined with --all-models; omit --model to "
            "validate every model"
        )
    output_path = _prepare_validate_output(args)
    catalog = _call_load_catalog(
        getattr(args, "residue_file", None),
        ccd_cache=getattr(args, "ccd_cache", None),
        ccd_offline=bool(getattr(args, "ccd_offline", False)),
    )
    seq_arg = None
    if sequence is not None:
        parsed = _call_parse_sequence_value(sequence, catalog)
        seq_arg = parsed.api_sequence
    input_format = getattr(args, "input_format", None)
    structure = _call_parse_structure_input(
        args.input,
        format_override=input_format,
        hint=(
            "use --input-format pdb|mmcif for other suffixes"
            if input_format is None
            else None
        ),
    )
    scope = _resolve_validate_scope(args, structure)
    resolved_format = _resolved_input_format(args)
    if bool(getattr(args, "verbose", False)):
        print(
            _verbose_line(
                args,
                scope=scope,
                input_format=resolved_format,
                output_path=output_path,
                json_mode=json_mode,
            ),
            file=sys.stderr,
        )
    if bool(getattr(args, "dry_run", False)):
        print(
            _dry_run_plan(
                args,
                scope=scope,
                input_format=resolved_format,
                output_path=output_path,
                json_mode=json_mode,
            )
        )
        return 0
    if all_models and all_chains:
        return _command_validate_all_models_chains(
            args,
            structure,
            catalog,
            scope=scope,
            json_mode=json_mode,
            output_path=output_path,
        )
    if all_models:
        return _command_validate_all_models(
            args,
            structure,
            seq_arg,
            catalog,
            scope=scope,
            json_mode=json_mode,
            output_path=output_path,
        )
    if all_chains:
        return _command_validate_all_chains(
            args,
            structure,
            catalog,
            scope=scope,
            json_mode=json_mode,
            output_path=output_path,
        )
    return _command_validate_single(
        args,
        structure,
        seq_arg,
        catalog,
        scope=scope,
        json_mode=json_mode,
        output_path=output_path,
    )


def command_validate(args: argparse.Namespace) -> int:
    """Run the ``validate`` command."""
    json_mode = _resolve_json_mode(args)
    try:
        _reject_dash_paths(args)
        return _run_validate_command(args, json_mode)
    except CLIError as exc:
        if json_mode:
            _emit_json_error(args, exc)
            return 1
        raise
