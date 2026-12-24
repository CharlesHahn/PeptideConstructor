"""Validate command for checking geometry/stereochemistry of a structure."""

from __future__ import annotations

import argparse
import json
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


def _scoped_summary_text(
    total_errors: int,
    total_warnings: int,
    records: Sequence[Tuple[Any, Optional[str], Optional[int], bool]],
    scope_phrase: str,
) -> str:
    if not records:
        return "Validation OK: 0 errors, 0 warnings"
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


def _emit_payload(args: argparse.Namespace, payload: Dict[str, Any], summary: str) -> None:
    if args.json_output:
        print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
    else:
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
) -> int:
    model_id = 0 if args.model is None else args.model
    chain_id = "A" if args.chain is None else args.chain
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

    summary = common_module.validation_summary_text(report)
    if args.json_output:
        payload = {
            "ok": bool(report.ok),
            "summary": summary,
            "errors": len(report.errors),
            "warnings": len(report.warnings),
            "issues": [common_module.issue_to_dict(issue) for issue in report.issues],
        }
        print(json.dumps(_call_json_safe(payload), indent=2, allow_nan=False))
    else:
        print(summary)
    if report.errors:
        return 1
    if args.fail_on_warnings and report.warnings:
        return 1
    return 0


def _command_validate_all_models(
    args: argparse.Namespace,
    structure: Any,
    seq_arg: Any,
    catalog: Any,
) -> int:
    chain_id = "A" if args.chain is None else args.chain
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

    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} model(s) for chain {!r}".format(len(model_ids), chain_id),
    )
    payload = {
        "ok": all_ok,
        "summary": summary,
        "errors": total_errors,
        "warnings": total_warnings,
        "issues": aggregated_issues,
        "chain_id": chain_id,
        "models": model_entries,
    }
    _emit_payload(args, payload, summary)
    return _exit_code(total_errors, total_warnings, args.fail_on_warnings)


def _command_validate_all_chains(
    args: argparse.Namespace,
    structure: Any,
    catalog: Any,
) -> int:
    model_id = 0 if args.model is None else args.model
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

    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} chain(s) in model {}".format(len(chain_ids), model_id),
    )
    payload = {
        "ok": all_ok,
        "summary": summary,
        "errors": total_errors,
        "warnings": total_warnings,
        "issues": aggregated_issues,
        "chains": chain_entries,
        "interchain_clashes": interchain_payloads,
        "model_id": model_id,
    }
    _emit_payload(args, payload, summary)
    return _exit_code(total_errors, total_warnings, args.fail_on_warnings)


def _command_validate_all_models_chains(
    args: argparse.Namespace,
    structure: Any,
    catalog: Any,
) -> int:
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

    summary = _scoped_summary_text(
        total_errors,
        total_warnings,
        summary_records,
        " across {} chain(s) and {} model(s)".format(
            len(chain_order), len(model_ids)
        ),
    )
    payload = {
        "ok": all_ok,
        "summary": summary,
        "errors": total_errors,
        "warnings": total_warnings,
        "issues": aggregated_issues,
        "chains": chain_entries,
        "models": model_entries,
        "interchain_clashes": interchain_payloads,
    }
    _emit_payload(args, payload, summary)
    return _exit_code(total_errors, total_warnings, args.fail_on_warnings)


def command_validate(args: argparse.Namespace) -> int:
    """Run the ``validate`` command."""
    all_models = bool(getattr(args, "all_models", False))
    all_chains = bool(getattr(args, "all_chains", False))
    if all_chains and args.chain is not None:
        raise CLIError(
            "--chain cannot be combined with --all-chains; omit --chain to "
            "validate every chain"
        )
    if all_chains and args.sequence is not None:
        raise CLIError(
            "-s/--sequence cannot be combined with --all-chains; validate "
            "individual chains with --chain and -s, or omit -s to validate "
            "every chain"
        )
    if all_models and args.model is not None:
        raise CLIError(
            "--model cannot be combined with --all-models; omit --model to "
            "validate every model"
        )
    catalog = _call_load_catalog(
        args.residue_file,
        ccd_cache=args.ccd_cache,
        ccd_offline=bool(args.ccd_offline),
    )
    seq_arg = None
    if args.sequence is not None:
        parsed = _call_parse_sequence_value(args.sequence, catalog)
        seq_arg = parsed.api_sequence
    structure = _call_parse_structure_input(
        args.input,
        format_override=args.input_format,
        hint=(
            "use --input-format pdb|mmcif for other suffixes"
            if args.input_format is None
            else None
        ),
    )
    if all_models and all_chains:
        return _command_validate_all_models_chains(
            args, structure, catalog
        )
    if all_models:
        return _command_validate_all_models(
            args, structure, seq_arg, catalog
        )
    if all_chains:
        return _command_validate_all_chains(args, structure, catalog)
    return _command_validate_single(args, structure, seq_arg, catalog)
