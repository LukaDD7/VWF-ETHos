from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import re
import math
from typing import Any

import pandas as pd

from .schemas import (
    ClinicalContext,
    DDAVPSeries,
    FirstLevelLabs,
    MissingReason,
    ObservedValue,
    PatientCase,
    VariantContext,
)


_MISSING_TOKENS = {
    "": MissingReason.NOT_RECORDED,
    "na": MissingReason.NOT_AVAILABLE,
    "n/a": MissingReason.NOT_AVAILABLE,
    "nan": MissingReason.NOT_AVAILABLE,
    "not_done": MissingReason.NOT_DONE,
    "not_available": MissingReason.NOT_AVAILABLE,
    "pending": MissingReason.PENDING,
}


def parse_case_ref(raw: Any) -> tuple[str, int, bool]:
    """Normalize CASE_###[_VARIANT_n][_BENIGN] identifiers."""
    text = str(raw).strip()
    match = re.fullmatch(
        r"(CASE(?:_[A-Z0-9]+)*?_\d+)(?:_VARIANT_(\d+))?(?:_(BENIGN))?",
        text,
        flags=re.IGNORECASE,
    )
    if not match:
        raise ValueError(f"Unexpected case identifier: {text!r}")
    patient_id = match.group(1).upper()
    variant_index = int(match.group(2) or 1)
    benign = bool(match.group(3))
    return patient_id, variant_index, benign


def observed_value(cell: Any, *, unit: str | None = None, reference_range: str | None = None) -> ObservedValue:
    if cell is None:
        return ObservedValue(raw="", observed=False, unit=unit, reference_range=reference_range, missing_reason=MissingReason.NOT_RECORDED)
    if isinstance(cell, (int, float)):
        if not math.isfinite(float(cell)):
            return ObservedValue(raw=str(cell), observed=False, unit=unit, reference_range=reference_range,
                                 missing_reason=MissingReason.NOT_AVAILABLE)
        return ObservedValue(raw=str(cell), value=float(cell), observed=True, unit=unit, reference_range=reference_range)
    raw = str(cell).strip()
    missing = _MISSING_TOKENS.get(raw.casefold())
    if missing is not None:
        return ObservedValue(raw=raw, observed=False, unit=unit, reference_range=reference_range, missing_reason=missing)
    try:
        return ObservedValue(raw=raw, value=float(raw), observed=True, unit=unit, reference_range=reference_range)
    except ValueError:
        return ObservedValue(raw=raw, observed=False, unit=unit, reference_range=reference_range, missing_reason=MissingReason.NOT_RECORDED)


def _optional_text(row: dict[str, Any], column: str) -> str | None:
    value = row.get(column, "")
    text = str(value).strip()
    return None if not text or text.casefold() in {"na", "n/a", "nan", "none"} else text


def assay_observed_value(row: dict[str, Any], column: str, number_format: str | None = None) -> ObservedValue:
    """Preserve explicit assay metadata; never guess percentages from magnitude."""
    raw = row.get(column)
    unit = _optional_text(row, column + "单位")
    percent_text = isinstance(raw, str) and raw.strip().endswith("%")
    # Ignore quoted/escaped literal percent signs in Excel number formats.
    fmt = re.sub(r'"[^"]*"|\\.', '', number_format or "")
    percent_format = "%" in fmt and isinstance(raw, (int, float))
    value = observed_value(raw.strip()[:-1] if percent_text else raw, unit=unit,
                           reference_range=_optional_text(row, column + "参考范围"))
    if (percent_text or percent_format) and unit not in {None, "%"}:
        raise ValueError("Conflicting assay percentage and declared unit")
    if percent_text or percent_format:
        value.unit = "%"
        value.raw = str(raw)
        if value.observed and percent_format:
            value.value *= 100
        value.normalization_note = "explicit percent text" if percent_text else "Excel percent format: stored fraction multiplied by 100"
    value.source_number_format = number_format
    value.method = _optional_text(row, column + "方法")
    concentration = _optional_text(row, column + "刺激浓度mg/mL")
    if concentration is not None:
        concentration_value = float(concentration)
        if not math.isfinite(concentration_value) or concentration_value <= 0:
            raise ValueError("Invalid reagent concentration")
        value.reagent_concentration_mg_ml = concentration_value
    return value


def _optional_int(row: dict[str, Any], column: str) -> int | None:
    value = row.get(column, "")
    if value in (None, ""):
        return None
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


_SUBTYPE_TOKEN = r"(?:2\s*[ABMN]|III|II\s*[ABMN]?|I|Ⅲ|Ⅱ\s*[ABMN]?|Ⅰ|1|3)"
_LETTERED_SUBTYPE_TOKEN = r"(?:2\s*[ABMN]|II\s*[ABMN]|Ⅱ\s*[ABMN])"
_VWD_NAME = r"(?:VWD|von\s+Willebrand(?:\s+disease)?|血管性血友病)"
_SUBTYPE_LABEL_PATTERNS = [
    # English order: "type 2B VWD", "type 2B von Willebrand disease",
    # including common Roman-numeral spellings such as "type IIb VWD".
    re.compile(rf"\btype\s*{_SUBTYPE_TOKEN}\b\s*{_VWD_NAME}", re.IGNORECASE),
    # Lettered 2A/2B/2M/2N labels are VWD-specific enough to mask even when
    # the author omitted the disease name.  Numeric type 1/3 labels are not:
    # matching them alone would erase unrelated conditions such as diabetes.
    re.compile(rf"\btype\s*{_LETTERED_SUBTYPE_TOKEN}\b", re.IGNORECASE),
    # Disease-first order: "VWD type 2B", "VWD-2B", or
    # "von Willebrand disease 2B".
    re.compile(
        rf"{_VWD_NAME}\s*[-:/]?\s*(?:type\s*)?{_SUBTYPE_TOKEN}\s*(?:型|亚型)?",
        re.IGNORECASE,
    ),
    # Subtype-first order: "2B VWD", "2B亚型VWD", and the corresponding
    # Chinese disease name. This also covers phrases such as "考虑2B VWD".
    re.compile(
        rf"(?<![A-Za-z0-9]){_SUBTYPE_TOKEN}\s*(?:型|亚型)?\s*{_VWD_NAME}(?![A-Za-z0-9])",
        re.IGNORECASE,
    ),
    # Diagnosis-language shorthand without a repeated disease name.
    re.compile(
        rf"(?:提示|诊断|考虑|符合|确诊|倾向)\s*(?:为)?\s*"
        rf"{_LETTERED_SUBTYPE_TOKEN}\s*(?:型|亚型|轴)?",
        re.IGNORECASE,
    ),
    # Standalone Chinese subtype/axis labels, including the author-hint form
    # "2B轴" and Unicode Roman numerals.
    re.compile(
        rf"(?<![A-Za-z0-9]){_LETTERED_SUBTYPE_TOKEN}\s*(?:型|亚型|轴)(?![A-Za-z0-9])",
        re.IGNORECASE,
    ),
]


def mask_evaluation_text(value: str | None) -> str | None:
    """Remove explicit retrospective subtype labels from otherwise valid history."""
    if not value:
        return value
    masked = value
    for pattern in _SUBTYPE_LABEL_PATTERNS:
        masked = pattern.sub("[MASKED_EVALUATION_LABEL]", masked)
    return masked


def _public_case_id(workbook_sha256: str, source_case_id: str) -> str:
    digest = sha256(f"{workbook_sha256}|{source_case_id}".encode("utf-8")).hexdigest()[:12].upper()
    return f"EVAL-{digest}"


class LocalWorkbookProvider:
    name = "local_workbook"
    version = "deidentified_v3"

    def __init__(self, workbook_path: str | Path):
        self.path = Path(workbook_path)
        self.sha256 = sha256(self.path.read_bytes()).hexdigest()

    def load_cases(self) -> tuple[list[PatientCase], dict[str, Any]]:
        pre = pd.read_excel(self.path, sheet_name="1.基因前", keep_default_na=False)
        post = pd.read_excel(self.path, sheet_name="2.基因后", keep_default_na=False)
        context = (
            pd.read_excel(self.path, sheet_name="3.临床上下文", keep_default_na=False)
            if "3.临床上下文" in pd.ExcelFile(self.path).sheet_names
            else pd.DataFrame()
        )
        pre.columns = [str(column).strip() for column in pre.columns]
        post.columns = [str(column).strip() for column in post.columns]
        if not context.empty:
            context.columns = [str(column).strip() for column in context.columns]
        context_groups: dict[str, dict[str, Any]] = {}
        context_formats: dict[str, dict[str, str]] = {}
        if not context.empty:
            # Read-only access to the source styles; do not modify or regenerate patient workbooks.
            with pd.ExcelFile(self.path) as excel:
                sheet = excel.book["3.临床上下文"]
                rows = iter(sheet.iter_rows())
                headers = [str(cell.value).strip() for cell in next(rows)]
                for cells in rows:
                    row_id = cells[headers.index("研究病例ID")].value
                    if row_id:
                        patient_id, _, _ = parse_case_ref(row_id)
                        context_formats[patient_id] = {header: cell.number_format for header, cell in zip(headers, cells)}
        for _, row in context.iterrows():
            patient_id, _, _ = parse_case_ref(row["研究病例ID"])
            context_groups[patient_id] = row.to_dict()

        pre_groups: dict[str, list[dict[str, Any]]] = {}
        post_groups: dict[str, list[dict[str, Any]]] = {}
        for _, row in pre.iterrows():
            patient_id, _, _ = parse_case_ref(row["研究病例ID"])
            pre_groups.setdefault(patient_id, []).append(row.to_dict())
        for _, row in post.iterrows():
            patient_id, _, _ = parse_case_ref(row["研究病例ID"])
            post_groups.setdefault(patient_id, []).append(row.to_dict())

        if set(pre_groups) != set(post_groups):
            raise ValueError(
                "First-level/genetic patient sets differ: "
                f"only_pre={sorted(set(pre_groups) - set(post_groups))}, "
                f"only_post={sorted(set(post_groups) - set(pre_groups))}"
            )

        cases: list[PatientCase] = []
        for source_patient_id in sorted(pre_groups):
            patient_id = _public_case_id(self.sha256, source_patient_id)
            pre_rows = pre_groups[source_patient_id]
            post_rows = post_groups[source_patient_id]
            first = pre_rows[0]
            first_level = FirstLevelLabs(
                vwf_ag=observed_value(first["VWF:Ag"], unit=_optional_text(first, "VWF:Ag单位"), reference_range=_optional_text(first, "VWF:Ag参考范围")),
                vwf_act=observed_value(first["VWF:Act"], unit=_optional_text(first, "VWF:Act单位"), reference_range=_optional_text(first, "VWF:Act参考范围")),
                fviii_c=observed_value(first["FVIII:C"], unit=_optional_text(first, "FVIII:C单位"), reference_range=_optional_text(first, "FVIII:C参考范围")),
                platelet_count=observed_value(first["血小板计数"], unit=_optional_text(first, "血小板计数单位"), reference_range=_optional_text(first, "血小板计数参考范围")),
            )
            variants = [
                VariantContext(
                    source_row_id=f"{patient_id}_VARIANT_{variant_index}",
                    source_lookup_id=str(row["研究病例ID"]).strip(),
                    variant_index=variant_index,
                    hgvs_c=_optional_text(row, "核苷酸改变"),
                    hgvs_p=_optional_text(row, "氨基酸改变"),
                    chromosomal_position=_optional_text(row, "染色体位置"),
                    gene=_optional_text(row, "突变基因") or "VWF",
                    variant_type=_optional_text(row, "变异类型"),
                    zygosity=_optional_text(row, "合子状态"),
                    reported_phase=_optional_text(row, "报告相位"),
                    # The company-supplied ACMG/HGMD interpretation is a target
                    # label for this evaluation, not an admissible input feature.
                    reported_acmg=None,
                    genome_build=_optional_text(row, "归一化基因组版本"),
                    hg38_chromosome=_optional_text(row, "hg38染色体"),
                    hg38_position=_optional_int(row, "hg38位置"),
                    hg38_ref=_optional_text(row, "hg38_REF"),
                    hg38_alt=_optional_text(row, "hg38_ALT"),
                    alphagenome_request_status=_optional_text(row, "AlphaGenome请求状态"),
                    boltz_request_status=_optional_text(row, "Boltz请求状态"),
                    benign_reported=False,
                )
                for row in post_rows
                for _, variant_index, benign in [parse_case_ref(row["研究病例ID"])]
            ]
            variants.sort(key=lambda variant: variant.variant_index)
            if len(variants) > 1 or any("复合" in (variant.zygosity or "") for variant in variants):
                for variant in variants:
                    variant.phase_status = "unknown"
            context_row = context_groups.get(source_patient_id, {})
            ddavp = DDAVPSeries(
                vwf_ag_pre=observed_value(context_row.get("DDAVP_VWF:Ag_输注前")),
                vwf_ag_0_5h=observed_value(context_row.get("DDAVP_VWF:Ag_0.5h")),
                vwf_ag_1h=observed_value(context_row.get("DDAVP_VWF:Ag_1h")),
                vwf_ag_4h=observed_value(context_row.get("DDAVP_VWF:Ag_4h")),
                vwf_act_pre=observed_value(context_row.get("DDAVP_VWF:Act_输注前")),
                vwf_act_0_5h=observed_value(context_row.get("DDAVP_VWF:Act_0.5h")),
                vwf_act_1h=observed_value(context_row.get("DDAVP_VWF:Act_1h")),
                vwf_act_4h=observed_value(context_row.get("DDAVP_VWF:Act_4h")),
                fviii_c_pre=observed_value(context_row.get("DDAVP_FVIII:C_输注前")),
                fviii_c_0_5h=observed_value(context_row.get("DDAVP_FVIII:C_0.5h")),
                fviii_c_1h=observed_value(context_row.get("DDAVP_FVIII:C_1h")),
                fviii_c_4h=observed_value(context_row.get("DDAVP_FVIII:C_4h")),
                reported_response=_optional_text(context_row, "DDAVP报告反应性"),
            )
            clinical_context = ClinicalContext(
                sex=_optional_text(context_row, "性别"),
                age_text=_optional_text(context_row, "年龄"),
                disease_course=mask_evaluation_text(_optional_text(context_row, "病程")),
                symptoms=mask_evaluation_text(_optional_text(context_row, "主要症状")),
                family_history=mask_evaluation_text(_optional_text(context_row, "家族史")),
                isth_bat=observed_value(context_row.get("ISTH-BAT")),
                high_dose_ristocetin=assay_observed_value(context_row, "高浓度瑞斯托霉素血小板聚集",
                    context_formats.get(source_patient_id, {}).get("高浓度瑞斯托霉素血小板聚集")),
                low_dose_ristocetin=assay_observed_value(context_row, "低浓度瑞斯托霉素血小板聚集",
                    context_formats.get(source_patient_id, {}).get("低浓度瑞斯托霉素血小板聚集")),
                ddavp=ddavp,
                prior_treatment=mask_evaluation_text(_optional_text(context_row, "既往治疗")),
                comorbidity=mask_evaluation_text(_optional_text(context_row, "共病")),
                parental_phenotype=mask_evaluation_text(_optional_text(context_row, "父母表型")),
                interpretation_constraints=[],
            )
            cases.append(
                PatientCase(
                    patient_id=patient_id,
                    source_lookup_id=source_patient_id,
                    episode_id=f"{patient_id}_EPISODE_1",
                    source_row_ids=[variant.source_row_id for variant in variants],
                    first_level=first_level,
                    variants=variants,
                    clinical_context=clinical_context,
                )
            )

        audit = {
            # The filename itself can encode the retrospective cohort label
            # (for example, "type2b"). Persist only the content hash.
            "workbook_path": "[MASKED_LOCAL_WORKBOOK]",
            "workbook_sha256": self.sha256,
            "first_level_rows": len(pre),
            "variant_rows": len(post),
            "unique_patients": len(cases),
            "multi_variant_patients": sum(len(case.variants) > 1 for case in cases),
            "clinical_context_rows": len(context),
            "evaluation_labels_masked": True,
            "masked_fields": [
                "source case/row identifiers",
                "reported ACMG/HGMD classification",
                "benign control marker",
                "author interpretation constraints",
                "explicit subtype labels in free text",
            ],
        }
        return cases, audit
