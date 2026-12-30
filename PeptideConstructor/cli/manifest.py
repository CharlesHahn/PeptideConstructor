"""Manifest payload builders for CLI build commands.

The manifest records the resolved residue tokens, capping, secondary structure,
rotamers, stereoisomers, optional chemistry post-processing reports, models/
spacing, output format, catalog metadata and validation results.  This module
keeps those pure payload builders separate from build input merging and file
writing in :mod:`PeptideConstructor.cli.build`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Dict, List, Optional, Sequence, Tuple

from .. import __version__
from .catalog import ResidueInfo
from .common import issue_to_dict, provenance_to_dict
from .parse import ParsedSequence
from .spec import rotamers_to_manifest, stereoisomers_to_manifest

if TYPE_CHECKING:  # pragma: no cover - typing-only import avoids a cycle
    from .build import BuildInputs


def manifest_residue_entry(
    info: ResidueInfo,
    stereoisomer: Optional[str] = None,
) -> Dict[str, Any]:
    """Convert one resolved residue token to its manifest entry.

    When ``stereoisomer="alternate"`` the entry gains an optional
    ``"stereoisomer": "alternate"`` field; entries without an alternate
    selection keep the historical schema unchanged.
    """
    entry = {
        "position": info.position,
        "input_key": info.input_key,
        "resolved_key": info.resolved_key,
        "kind": info.kind,
        "pdb_name": info.pdb_name,
        "chirality": info.chirality,
        "parent": info.parent,
        "method": info.method,
        "site": info.site,
        "equivalent_to": info.equivalent_to,
        "provenance": provenance_to_dict(info.provenance),
    }
    if stereoisomer == "alternate":
        entry["stereoisomer"] = "alternate"
    return entry


def _manifest_residue_entries(
    token_infos: Sequence[ResidueInfo],
    stereoisomers: Optional[Dict[int, str]] = None,
) -> List[Dict[str, Any]]:
    stereoisomer_map = stereoisomers or {}
    return [
        manifest_residue_entry(
            info, stereoisomer=stereoisomer_map.get(info.position)
        )
        for info in token_infos
    ]


def validation_payload(report: Any) -> Dict[str, Any]:
    """Convert a validation report (or None) to a manifest JSON mapping."""
    if report is None:
        return {
            "ok": None,
            "errors": 0,
            "warnings": 0,
            "issues": [],
        }
    return {
        "ok": bool(report.ok),
        "errors": len(report.errors),
        "warnings": len(report.warnings),
        "issues": [issue_to_dict(issue) for issue in report.issues],
    }


def single_model_validation_payload(
    model_reports: Sequence[Tuple[int, Any]],
    chain_id: str = "A",
) -> Dict[str, Any]:
    """Aggregate one chain validated across several models of a structure."""
    issues = []
    errors = 0
    warnings = 0
    all_ok = True
    any_report = False
    for model_id, report in model_reports:
        if report is None:
            continue
        any_report = True
        errors += len(report.errors)
        warnings += len(report.warnings)
        all_ok = all_ok and bool(report.ok)
        for issue in report.issues:
            payload = issue_to_dict(issue)
            payload["chain_id"] = chain_id
            payload["model_id"] = model_id
            issues.append(payload)
    return {
        "ok": all_ok if any_report else None,
        "errors": errors,
        "warnings": warnings,
        "issues": issues,
    }


def single_model_validation_summary_text(
    model_reports: Sequence[Tuple[int, Any]],
    chain_id: str = "A",
) -> str:
    """Format a human-readable single-chain multi-model validation summary."""
    errors = sum(len(report.errors) for _, report in model_reports)
    warnings = sum(len(report.warnings) for _, report in model_reports)
    lines = [
        "Validation: {} error(s), {} warning(s) across {} model(s).".format(
            errors, warnings, len(model_reports)
        )
    ]
    for model_id, report in model_reports:
        for issue in report.issues:
            location = (
                "residue {}".format(issue.residue_id)
                if issue.residue_id is not None
                else "structure"
            )
            detail = ""
            if issue.value is not None and issue.expected is not None:
                detail = " (value={:.3f}, expected={:.3f})".format(
                    issue.value, issue.expected
                )
            lines.append(
                "- [{}] {} @ model {} chain {} {}: {}{}".format(
                    issue.severity,
                    issue.code,
                    model_id,
                    chain_id,
                    location,
                    issue.message,
                    detail,
                )
            )
    return "\n".join(lines)


def multi_validation_payload(
    chain_reports: Sequence[Tuple[str, Any]]
) -> Dict[str, Any]:
    """Aggregate per-chain validation reports for the manifest."""
    chains_payload = []
    aggregated_issues = []
    errors = 0
    warnings = 0
    all_ok = True
    any_report = False
    for chain_id, report in chain_reports:
        if report is None:
            chains_payload.append(
                {
                    "chain_id": chain_id,
                    "ok": None,
                    "errors": 0,
                    "warnings": 0,
                    "issues": [],
                }
            )
            continue
        any_report = True
        issue_payloads = []
        for issue in report.issues:
            issue_payload = issue_to_dict(issue)
            issue_payloads.append(issue_payload)
            aggregated = dict(issue_payload)
            aggregated["chain_id"] = chain_id
            aggregated_issues.append(aggregated)
        chain_errors = len(report.errors)
        chain_warnings = len(report.warnings)
        errors += chain_errors
        warnings += chain_warnings
        all_ok = all_ok and bool(report.ok)
        chains_payload.append(
            {
                "chain_id": chain_id,
                "ok": bool(report.ok),
                "errors": chain_errors,
                "warnings": chain_warnings,
                "issues": issue_payloads,
            }
        )
    return {
        "ok": all_ok if any_report else None,
        "errors": errors,
        "warnings": warnings,
        "issues": aggregated_issues,
        "chains": chains_payload,
    }


def add_interchain_validation_issues(
    payload: Dict[str, Any],
    interchain_reports: Optional[Sequence[Tuple[int, Any]]],
) -> Dict[str, Any]:
    """Append inter-chain clash warnings to a legacy validation payload."""
    interchain_payloads = []
    for model_id, report in interchain_reports or []:
        for issue in getattr(report, "issues", []):
            payload_issue = issue_to_dict(issue)
            payload_issue["chain_id"] = None
            payload_issue["model_id"] = model_id
            interchain_payloads.append(payload_issue)
            payload["issues"].append(dict(payload_issue))
            if issue.severity == "error":
                payload["errors"] += 1
                payload["ok"] = False
            elif issue.severity == "warning":
                payload["warnings"] += 1
    if interchain_payloads:
        payload["interchain_clashes"] = interchain_payloads
    return payload


def multi_model_validation_payload(
    chain_ids: Sequence[str],
    model_ids: Sequence[int],
    reports_by_chain_model: Dict[str, Dict[int, Any]],
    interchain_reports: Optional[Sequence[Tuple[int, Any]]] = None,
) -> Dict[str, Any]:
    """Aggregate per-chain/per-model reports into the multi-chain manifest shape."""
    interchain_by_model: Dict[int, List[Dict[str, Any]]] = {
        model_id: [] for model_id in model_ids
    }
    for model_id, report in interchain_reports or []:
        for issue in getattr(report, "issues", []):
            payload_issue = issue_to_dict(issue)
            payload_issue["chain_id"] = None
            payload_issue["model_id"] = model_id
            interchain_by_model.setdefault(model_id, []).append(
                payload_issue
            )

    chains_payload = []
    aggregated_issues = []
    total_errors = 0
    total_warnings = 0
    all_ok = True
    any_report = False
    for chain_id in chain_ids:
        chain_issues = []
        chain_errors = 0
        chain_warnings = 0
        chain_ok = True
        any_chain_report = False
        chain_model_entries = []
        for model_id in model_ids:
            report = reports_by_chain_model[chain_id][model_id]
            any_chain_report = True
            any_report = True
            model_issues = []
            for issue in report.issues:
                plain = issue_to_dict(issue)
                model_issues.append(plain)
                chain_issue = dict(plain)
                chain_issue["model_id"] = model_id
                chain_issues.append(chain_issue)
                aggregated = dict(plain)
                aggregated["chain_id"] = chain_id
                aggregated["model_id"] = model_id
                aggregated_issues.append(aggregated)
            chain_errors += len(report.errors)
            chain_warnings += len(report.warnings)
            chain_ok = chain_ok and bool(report.ok)
            chain_model_entries.append(
                {
                    "model_id": model_id,
                    "ok": bool(report.ok),
                    "errors": len(report.errors),
                    "warnings": len(report.warnings),
                    "issues": model_issues,
                }
            )
        chains_payload.append(
            {
                "chain_id": chain_id,
                "ok": chain_ok if any_chain_report else None,
                "errors": chain_errors,
                "warnings": chain_warnings,
                "issues": chain_issues,
                "models": chain_model_entries,
            }
        )
        total_errors += chain_errors
        total_warnings += chain_warnings
        all_ok = all_ok and (chain_ok if any_chain_report else True)

    models_payload = []
    for model_id in model_ids:
        model_issues = []
        model_errors = 0
        model_warnings = 0
        model_ok = True
        any_model_report = False
        model_chains = []
        for chain_id in chain_ids:
            report = reports_by_chain_model[chain_id][model_id]
            any_model_report = True
            any_report = True
            chain_issue_payloads = []
            for issue in report.issues:
                plain = issue_to_dict(issue)
                chain_issue_payloads.append(plain)
                annotated = dict(plain)
                annotated["chain_id"] = chain_id
                annotated["model_id"] = model_id
                model_issues.append(annotated)
            model_errors += len(report.errors)
            model_warnings += len(report.warnings)
            model_ok = model_ok and bool(report.ok)
            model_chains.append(
                {
                    "chain_id": chain_id,
                    "ok": bool(report.ok),
                    "errors": len(report.errors),
                    "warnings": len(report.warnings),
                    "issues": chain_issue_payloads,
                }
            )
        for interchain_issue in interchain_by_model.get(model_id, []):
            model_issues.append(dict(interchain_issue))
            if interchain_issue["severity"] == "error":
                model_errors += 1
                model_ok = False
            elif interchain_issue["severity"] == "warning":
                model_warnings += 1
        models_payload.append(
            {
                "model_id": model_id,
                "ok": model_ok if any_model_report else None,
                "errors": model_errors,
                "warnings": model_warnings,
                "issues": model_issues,
                "chains": model_chains,
            }
        )

    interchain_all = []
    for model_id in model_ids:
        for interchain_issue in interchain_by_model.get(model_id, []):
            interchain_all.append(dict(interchain_issue))
            aggregated_issues.append(dict(interchain_issue))
            if interchain_issue["severity"] == "error":
                total_errors += 1
                all_ok = False
            elif interchain_issue["severity"] == "warning":
                total_warnings += 1

    payload: Dict[str, Any] = {
        "ok": all_ok if any_report else None,
        "errors": total_errors,
        "warnings": total_warnings,
        "issues": aggregated_issues,
        "chains": chains_payload,
        "models": models_payload,
    }
    if interchain_all:
        payload["interchain_clashes"] = interchain_all
    return payload


def multi_validation_summary_text(
    chain_reports: Sequence[Tuple[str, Any]],
    *,
    model_ids: Optional[Sequence[int]] = None,
    reports_by_chain_model: Optional[
        Dict[str, Sequence[Tuple[int, Any]]]
    ] = None,
    interchain_reports: Optional[Sequence[Tuple[int, Any]]] = None,
) -> str:
    """Format a human-readable multi-chain validation summary."""
    interchain_reports = [
        (model_id, report)
        for model_id, report in (interchain_reports or [])
        if getattr(report, "issues", None)
    ]
    model_count = len(model_ids) if model_ids else 1
    if reports_by_chain_model is not None and model_count > 1:
        errors = 0
        warnings = 0
        for chain_id, _report in chain_reports:
            for _model_id, report in reports_by_chain_model.get(chain_id, []):
                errors += len(report.errors)
                warnings += len(report.warnings)
        for _model_id, report in interchain_reports:
            errors += len(report.errors)
            warnings += len(report.warnings)
        lines = [
            "Validation: {} error(s), {} warning(s) across {} chain(s) and "
            "{} model(s).".format(
                errors, warnings, len(chain_reports), model_count
            )
        ]
        for chain_id, _report in chain_reports:
            for model_id, report in reports_by_chain_model.get(chain_id, []):
                for issue in report.issues:
                    location = (
                        "residue {}".format(issue.residue_id)
                        if issue.residue_id is not None
                        else "structure"
                    )
                    detail = ""
                    if (
                        issue.value is not None
                        and issue.expected is not None
                    ):
                        detail = " (value={:.3f}, expected={:.3f})".format(
                            issue.value, issue.expected
                        )
                    lines.append(
                        "- [{}] {} @ chain {} model {} {}: {}{}".format(
                            issue.severity,
                            issue.code,
                            chain_id,
                            model_id,
                            location,
                            issue.message,
                            detail,
                        )
                    )
        for model_id, report in interchain_reports:
            for issue in report.issues:
                detail = ""
                if issue.value is not None and issue.expected is not None:
                    detail = " (value={:.3f}, expected={:.3f})".format(
                        issue.value, issue.expected
                    )
                lines.append(
                    "- [{}] {} @ model {} interchain: {}{}".format(
                        issue.severity,
                        issue.code,
                        model_id,
                        issue.message,
                        detail,
                    )
                )
        return "\n".join(lines)

    errors = sum(len(report.errors) for _, report in chain_reports)
    warnings = sum(len(report.warnings) for _, report in chain_reports)
    for _model_id, report in interchain_reports:
        errors += len(report.errors)
        warnings += len(report.warnings)
    lines = [
        "Validation: {} error(s), {} warning(s) across {} chain(s).".format(
            errors, warnings, len(chain_reports)
        )
    ]
    for chain_id, report in chain_reports:
        for issue in report.issues:
            location = (
                "residue {}".format(issue.residue_id)
                if issue.residue_id is not None
                else "structure"
            )
            detail = ""
            if issue.value is not None and issue.expected is not None:
                detail = " (value={:.3f}, expected={:.3f})".format(
                    issue.value, issue.expected
                )
            lines.append(
                "- [{}] {} @ chain {} {}: {}{}".format(
                    issue.severity,
                    issue.code,
                    chain_id,
                    location,
                    issue.message,
                    detail,
            )
        )
    for _model_id, report in interchain_reports:
        for issue in report.issues:
            detail = ""
            if issue.value is not None and issue.expected is not None:
                detail = " (value={:.3f}, expected={:.3f})".format(
                    issue.value, issue.expected
                )
            lines.append(
                "- [{}] {} @ interchain: {}{}".format(
                    issue.severity,
                    issue.code,
                    issue.message,
                    detail,
                )
            )
    return "\n".join(lines)


def chain_manifest_entry(
    chain_id: str,
    parsed: ParsedSequence,
    token_infos: Sequence[ResidueInfo],
    cap: int,
    ss_arg: Any,
    rotamers: Optional[Dict[int, Sequence[float]]],
    offset: Optional[Sequence[float]] = None,
    stereoisomers: Optional[Dict[int, str]] = None,
) -> Dict[str, Any]:
    """Build the per-chain manifest entry for multi-chain builds."""
    return {
        "chain_id": chain_id,
        "input": parsed.input_value,
        "cap": cap,
        "secondary_structure": ss_arg,
        "rotamers": rotamers_to_manifest(rotamers),
        "stereoisomers": stereoisomers_to_manifest(stereoisomers),
        "offset": (
            [float(value) for value in offset]
            if offset is not None
            else None
        ),
        "residues": _manifest_residue_entries(token_infos, stereoisomers),
    }


def catalog_payload(catalog: Any) -> Dict[str, Any]:
    """Return catalog metadata for the manifest, tolerating absent support."""
    try:
        return catalog.catalog_info()
    except Exception:
        return {}


def build_single_manifest(
    parsed: ParsedSequence,
    token_infos: Sequence[ResidueInfo],
    inputs: BuildInputs,
    ss_arg: Any,
    report: Any,
    catalog: Any,
    output_format: str,
    rotamers: Optional[Dict[int, Sequence[float]]],
    chains_entry: Optional[Dict[str, Any]] = None,
    validation_payload_override: Optional[Dict[str, Any]] = None,
    stereoisomers: Optional[Dict[int, str]] = None,
    chemistry: Optional[Dict[str, Any]] = None,
    chain_id: Optional[str] = None,
) -> Dict[str, Any]:
    """Build the manifest mapping for a single-chain build."""
    resolved_chain_id = (
        chain_id if chain_id is not None else getattr(inputs, "chain_id", "A")
    )
    manifest = {
        "schema_version": 1,
        "tool_version": __version__,
        "input": parsed.input_value,
        "chain_id": resolved_chain_id,
        "position_base": 0,
        "residues": _manifest_residue_entries(token_infos, stereoisomers),
        "cap": inputs.cap,
        "secondary_structure": ss_arg,
        "rotamers": rotamers_to_manifest(rotamers),
        "stereoisomers": stereoisomers_to_manifest(stereoisomers),
        "models": inputs.models,
        "spacing": inputs.spacing,
        "layout": getattr(inputs, "layout", "x"),
        "format": output_format,
        "output": inputs.output,
        "catalog": catalog_payload(catalog),
        "validation": (
            validation_payload_override
            if validation_payload_override is not None
            else validation_payload(report)
        ),
        "chemistry": chemistry,
    }
    if chains_entry is not None:
        manifest["chains"] = [chains_entry]
    return manifest


def build_multi_manifest(
    chain_entries: Sequence[Dict[str, Any]],
    inputs: BuildInputs,
    validation_payload: Dict[str, Any],
    catalog: Any,
    output_format: str,
    chemistry: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Build the manifest mapping for a multi-chain build."""
    return {
        "schema_version": 1,
        "tool_version": __version__,
        "input": [entry["input"] for entry in chain_entries],
        "position_base": 0,
        "chains": list(chain_entries),
        "rotamers": None,
        "stereoisomers": None,
        "models": inputs.models,
        "spacing": inputs.spacing,
        "layout": getattr(inputs, "layout", "x"),
        "format": output_format,
        "output": inputs.output,
        "catalog": catalog_payload(catalog),
        "validation": validation_payload,
        "chemistry": chemistry,
    }
