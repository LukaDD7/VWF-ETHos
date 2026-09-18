from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

from pydantic import BaseModel


def _jsonable(value: Any) -> Any:
    if isinstance(value, BaseModel):
        return value.model_dump(mode="json")
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, datetime):
        return value.isoformat()
    if isinstance(value, list):
        return [_jsonable(item) for item in value]
    if isinstance(value, dict):
        return {key: _jsonable(item) for key, item in value.items()}
    return value


def _format_scalar(value: Any) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    if value is None:
        return "not available"
    return str(value)


def _format_key_value_summary(value: Any) -> str:
    if isinstance(value, str) and value.lstrip().startswith("{"):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            pass
    if not isinstance(value, dict):
        return _format_scalar(value)
    preferred = ("absolute_max", "signed_max", "signed_min", "maximum", "minimum")
    keys = [key for key in preferred if key in value]
    keys.extend(key for key in value if key not in keys)
    return "; ".join(f"{key}={_format_scalar(value[key])}" for key in keys)


def _metric_priority(key: str) -> tuple[int, str]:
    lowered = key.casefold()
    if "primary_value" in lowered:
        rank = 0
    elif "tail" in lowered and any(
        term in lowered for term in ("rmsd", "rmsf", "contact", "distance", "gyration")
    ):
        rank = 1
    elif any(
        term in lowered
        for term in ("rmsd", "rmsf", "contact", "distance", "saltbridge", "iptm", "ptm")
    ):
        rank = 2
    elif "mean" in lowered:
        rank = 3
    else:
        rank = 9
    return rank, lowered


def _measurement_rows(case: Any, reference: Any, difference: Any, *, max_items: int = 6) -> list[list[str]]:
    dictionaries = [value if isinstance(value, dict) else {} for value in (case, reference, difference)]
    keys = sorted(set().union(*(value.keys() for value in dictionaries)), key=_metric_priority)
    if keys:
        return [
            [
                f"`{key}`",
                _format_scalar(dictionaries[0].get(key)),
                _format_scalar(dictionaries[1].get(key)),
                _format_scalar(dictionaries[2].get(key)),
            ]
            for key in keys[:max_items]
        ]
    return [["selected value", _format_scalar(case), _format_scalar(reference), _format_scalar(difference)]]


def _markdown_cell(value: Any) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ")


def _demote_headings(markdown: str) -> str:
    return "\n".join("#" + line if line.startswith("#") else line for line in markdown.splitlines())


class RunArchive:
    """Complete on-disk archive for one LangGraph run."""

    def __init__(self, run_id: str, archive_root: str | Path):
        self.run_id = run_id
        self.root = Path(archive_root) / run_id
        self.root.mkdir(parents=True, exist_ok=True)
        self.cases_dir = self.root / "cases"
        self.cases_dir.mkdir(exist_ok=True)
        self.checkpoint_db = self.root / "checkpoints.sqlite"
        self.manifest_path = self.root / "run_manifest.json"

    def case_dir(self, case_id: str) -> Path:
        path = self.cases_dir / case_id
        path.mkdir(parents=True, exist_ok=True)
        return path

    def write_debug_event(self, case_id: str, event: dict[str, Any]) -> None:
        path = self.case_dir(case_id) / "debug_trace.jsonl"
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(_jsonable(event), ensure_ascii=False, default=str) + "\n")

    def write_state_history(self, case_id: str, history: list[dict[str, Any]]) -> None:
        path = self.case_dir(case_id) / "state_history.jsonl"
        with path.open("w", encoding="utf-8") as handle:
            for snapshot in history:
                handle.write(json.dumps(_jsonable(snapshot), ensure_ascii=False, default=str) + "\n")

    def write_final_state(self, case_id: str, state: dict[str, Any]) -> None:
        path = self.case_dir(case_id) / "final_state.json"
        path.write_text(json.dumps(_jsonable(state), ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    def write_json_artifact(self, case_id: str, name: str, value: Any) -> None:
        if not name.endswith(".json"):
            raise ValueError("JSON artifact name must end with .json")
        path = self.case_dir(case_id) / name
        path.write_text(
            json.dumps(_jsonable(value), ensure_ascii=False, indent=2, default=str) + "\n",
            encoding="utf-8",
        )

    def write_report(self, case_id: str, final_opinion: Any) -> None:
        data = _jsonable(final_opinion)
        json_path = self.case_dir(case_id) / "final_report.json"
        json_path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
        markdown = self._report_markdown(case_id, data)
        (self.case_dir(case_id) / "final_report.md").write_text(markdown, encoding="utf-8")

    def write_manifest(self, metadata: dict[str, Any]) -> None:
        payload = {
            "run_id": self.run_id,
            "created_at": datetime.now(timezone.utc).isoformat(),
            **metadata,
        }
        self.manifest_path.write_text(json.dumps(_jsonable(payload), ensure_ascii=False, indent=2), encoding="utf-8")

    @staticmethod
    def _report_markdown(case_id: str, data: dict[str, Any]) -> str:
        lines = [
            f"# VWD Research Report — {case_id}",
            "",
            f"- Overall confidence: **{data.get('confidence', 'low')}**",
            f"- Autonomous classification withheld: **{data.get('abstention')}**",
            f"- Expert review required: **{data.get('expert_review_required')}**",
            "",
            "## Agent synthesis (conclusion)",
            "",
            _demote_headings(str(data.get("opinion", ""))),
            "",
            "## Candidate subtypes",
            "",
            "- " + (", ".join(data.get("candidate_subtypes", [])) or "N/A"),
        ]
        assessments = data.get("subtype_assessments", [])
        if assessments:
            lines.extend(["", "## Subtype assessments", ""])
            for assessment in assessments:
                lines.append(
                    f"- {assessment.get('subtype')}: {assessment.get('confidence')} — "
                    f"{assessment.get('interpretation')}"
                )
        computational = data.get("computational_assessments", [])
        if computational:
            lines.extend(
                [
                    "",
                    "## Structured computational evidence",
                    "",
                    "> **Reading rule:** Observed data are copied from the source artifact. Mechanistic interpretation is a hypothesis derived from those data. Evidence boundary states what the calculation cannot establish.",
                    "",
                ]
            )
            modalities = data.get("modality_assessments", [])
            md_layers = data.get("md_layer_assessments", [])
            for assessment in computational:
                source_name = str(assessment.get("source_name") or "computational result")
                source_lower = source_name.casefold()
                evidence_ref = assessment.get("evidence_ref")
                lines.extend([f"### {source_name}", "", f"Evidence: `{evidence_ref}`", ""])

                source_modalities = [item for item in modalities if item.get("evidence_ref") == evidence_ref]
                source_md_layers = [item for item in md_layers if item.get("evidence_ref") == evidence_ref]
                if "alphagenome" in source_lower and source_modalities:
                    lines.extend(
                        [
                            "#### Observed data",
                            "",
                            "| Modality | Selected measurement | Scope | Observed value/comparison |",
                            "|---|---|---|---|",
                        ]
                    )
                    for item in source_modalities:
                        codes = ", ".join(f"`{code}`" for code in item.get("measurement_codes", []))
                        if item.get("paired_measurement_disposition") == "selected":
                            observed = (
                                f"REF={_format_scalar(item.get('ref_value'))}; "
                                f"ALT={_format_scalar(item.get('alt_value'))}; "
                                f"difference={_format_scalar(item.get('delta_value'))} "
                                f"{item.get('units') or ''}"
                            ).rstrip()
                        else:
                            observed = _format_key_value_summary(
                                item.get("observed_comparison") or "not available"
                            )
                        lines.append(
                            "| "
                            + " | ".join(
                                _markdown_cell(value)
                                for value in (
                                    item.get("modality"),
                                    codes,
                                    item.get("comparison_scope"),
                                    observed,
                                )
                            )
                            + " |"
                        )
                    lines.append("")
                    boundaries = list(
                        dict.fromkeys(
                            limitation
                            for item in source_modalities
                            for limitation in item.get("limitations", [])
                        )
                    )
                elif "md" in source_lower and source_md_layers:
                    boundaries = []
                    for item in source_md_layers:
                        lines.extend(
                            [
                                f"#### `{item.get('measurement_code')}`",
                                "",
                                f"Status: **{item.get('status')}**; comparison: **{item.get('comparison_kind')}**",
                                "",
                            ]
                        )
                        if item.get("comparison_kind") == "unavailable":
                            lines.extend(
                                [
                                    "**Observed data:** This layer is unavailable or excluded; no numerical result is used.",
                                    "",
                                ]
                            )
                        else:
                            lines.extend(
                                [
                                    "**Observed data**",
                                    "",
                                    "| Metric | Case | Matched WT/reference | Case − reference |",
                                    "|---|---:|---:|---:|",
                                ]
                            )
                            for row in _measurement_rows(
                                item.get("case_value"),
                                item.get("reference_value"),
                                item.get("observed_difference"),
                            ):
                                lines.append("| " + " | ".join(_markdown_cell(value) for value in row) + " |")
                            lines.append("")
                        lines.extend(
                            [
                                f"**Physical meaning:** {item.get('physical_meaning')}",
                                "",
                                f"**Mechanistic interpretation (hypothesis):** {item.get('mechanism_interpretation')}",
                                "",
                                f"**Evidence weight:** {item.get('mechanism_contribution')} / {item.get('confidence')}",
                                "",
                            ]
                        )
                        item_boundaries = item.get("alternative_explanations", [])
                        if item_boundaries:
                            lines.append("**Evidence boundary / alternatives:** " + "; ".join(map(str, item_boundaries)))
                            lines.append("")
                        boundaries.extend(item_boundaries)
                    continue
                else:
                    boundaries = []
                    lines.extend(
                        [
                            "#### Observed data",
                            "",
                            str(assessment.get("observed_result")),
                            "",
                            "#### Reference and difference",
                            "",
                            str(assessment.get("reference_comparison")),
                            "",
                        ]
                    )

                lines.extend(
                    [
                        "#### Mechanistic interpretation (hypothesis)",
                        "",
                        str(assessment.get("mechanism_interpretation")),
                        "",
                        "#### Evidence boundary",
                        "",
                        f"Role: **{assessment.get('signal_assessment')}**; confidence: **{assessment.get('confidence')}**.",
                        "",
                    ]
                )
                alternatives = assessment.get("alternative_explanations", [])
                if alternatives:
                    lines.append("**Alternative explanations:** " + "; ".join(map(str, alternatives)))
                    lines.append("")
                if "alphagenome" in source_lower and boundaries:
                    lines.append("**Scope limitations:** " + "; ".join(map(str, boundaries)))
                    lines.append("")
                lines.append("")
        actions = data.get("recommended_actions", [])
        if actions:
            lines.extend(["", "## Recommended next steps", ""])
            for action in actions:
                lines.append(
                    f"- {action.get('rank')}. {action.get('action_code')}: {action.get('rationale')}"
                )
        lines.extend(["", "## Evidence references", ""])
        lines.extend(f"- `{ref}`" for ref in data.get("supporting_evidence", []))
        lines.extend(["", "## Missing information", ""])
        lines.extend(f"- {item}" for item in data.get("missing_information", []))
        lines.extend(["", "## Limitations", ""])
        lines.extend(f"- {item}" for item in data.get("limitations", []))
        return "\n".join(lines) + "\n"
