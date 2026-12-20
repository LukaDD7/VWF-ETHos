#!/usr/bin/env python3
"""Build a clinician review packet from local snapshots or convert signed XLSX rows to JSON."""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Any, get_args
from zipfile import ZipFile

from pydantic import ValidationError

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from vwf_agent.excel_ingest import load_clinvar_hgmd_merge, read_xlsx_sheet, select_pilot_vus_cohort
from vwf_agent.review_writeback import ReviewDecision
from vwf_agent.schemas import CaseSubtypeCard06B, PathogenicityCard06A, ReviewConflictLogEntry
from vwf_agent.store import sha256_file

PHASE45 = ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase45_local_cohorts"
COVERAGE = ROOT / "outputs/pilot_exon28_e2e_live50_v2_phase43_coverage/phase43_coverage_summary.json"
MERGE = ROOT / "data/raw/Clinvar_HGMD_merge_20260312.xlsx"
DELIVERY = ROOT / "docs/deliverables"
ARTIFACT_RUNTIME = Path.home() / ".cache/codex-runtimes/codex-primary-runtime/dependencies/node"
WORKBOOK = "pilot50_clinician_review_bundle.xlsx"
BRIEF = "pilot50_clinician_review_brief.md"

SUMMARY_SHEET = "总览_Summary"
VARIANT_SHEET = "50变异证据卡片_06A"
CASE_SHEET = "病例与家系证据_06B"
CONFLICT_SHEET = "冲突与待复核清单_Conflicts"
SIGNOFF_SHEET = "专家签字模板_Signoff_Template"
SHEETS = (SUMMARY_SHEET, VARIANT_SHEET, CASE_SHEET, CONFLICT_SHEET, SIGNOFF_SHEET)
SIGNOFF_FIELDS = tuple(ReviewDecision.model_fields)
SIGNOFF_METADATA = {"target_type", "target_id", "review_record_type"}

_COVERAGE_LABEL = {
    "FULLTEXT_XML_MATCHED": "全文匹配",
    "ABSTRACT_ONLY_MATCHED": "仅摘要匹配",
    "FETCHED_NO_MATCH": "已取回，未匹配",
    "CONFLICT_ONLY": "仅命中冲突等位基因",
    "STILL_UNAVAILABLE": "文献未取得",
}
_CARD_STATUS = {
    "CANDIDATE_READY": "候选已生成",
    "NEEDS_HUMAN_REVIEW": "待人工复核",
    "REASSESSMENT_PENDING": "待补证据后重评",
    "RETAINED_VUS": "复核后保留 VUS",
    "EXPERT_SIGNED_OFF": "专家已签字",
}
_CASE_COHORT = {"BRNO-VWD": "BRNO-VWD", "Heart_of_Europe": "Heart of Europe（HOE）"}
_FOCUS_VARIANTS = ("c.4277G>C", "c.4196G>A", "c.3797C>A")
_SECRET_PATTERN = re.compile(
    rb"""(?ix)(?:\bsk-(?:proj-|live-|test-)?[a-z0-9_-]{16,}
        |\bbearer[\s:]+[a-z0-9_.-]{20,}
        |(?:api[_ -]?key|apikey)\s*["']?\s*[:=]\s*["']?[a-z0-9_-]{20,})"""
)


def credential_pattern_hits(path: Path) -> int:
    """Count credential-like strings in the saved deliverable without loading secrets."""
    if path.suffix.lower() == ".xlsx":
        with ZipFile(path) as archive:
            return sum(len(_SECRET_PATTERN.findall(archive.read(member))) for member in archive.namelist())
    return len(_SECRET_PATTERN.findall(path.read_bytes()))


def _json(path: Path) -> Any:
    return json.loads(path.read_bytes())


def _lines(values) -> str | None:
    items = list(dict.fromkeys(value for value in values if value))
    return "\n".join(items) if items else None


def _counts(values) -> str | None:
    return _lines(f"{label} × {count}" for label, count in Counter(values).items())


def _scope_counts(merge_path: Path, pilot_keys: set[str], expected_hash: str) -> tuple[int, int, int, int]:
    """Reproduce the inspect-merge conflict selection from the audited workbook."""
    if sha256_file(merge_path) != expected_hash:
        raise ValueError("Merged workbook SHA-256 does not match the Phase 4.5 manifest")
    alleles = load_clinvar_hgmd_merge(merge_path)
    core = select_pilot_vus_cohort(alleles, exon_filter=None, require_hgmd_dm=True, limit=len(alleles))
    by_key = {allele.allele_key: allele for allele in core}
    if len(by_key) != len(core) or not pilot_keys <= by_key.keys():
        raise ValueError("Phase 4.5 pilot keys do not reconcile to the ClinVar VUS / HGMD DM/DM? set")
    if any(by_key[key].exon != 28 for key in pilot_keys):
        raise ValueError("Phase 4.5 pilot includes a variant outside Exon 28")
    remaining = [allele for allele in core if allele.allele_key not in pilot_keys]
    same_exon = sum(allele.exon == 28 and bool(allele.hgmd_publications) for allele in remaining)
    other_exons = sum(allele.exon != 28 and bool(allele.hgmd_publications) for allele in remaining)
    no_pmid = sum(not allele.hgmd_publications for allele in remaining)
    return len(core), same_exon, other_exons, no_pmid


def _coverage_rows(path: Path, variants: dict) -> dict:
    rows = _json(path)["coverage_after"]["variants"]
    by_key = {row["allele_key"]: row for row in rows}
    if len(rows) != len(by_key) or by_key.keys() != variants.keys():
        raise ValueError("Phase 4.3 literature coverage and Phase 4.5 pilot have different allele keys")
    if any(row["variant"] != variants[key]["canonical_hgvs_c"] for key, row in by_key.items()):
        raise ValueError("Literature coverage HGVS labels do not reconcile to the pilot")
    return {key: row["after_category"] for key, row in by_key.items()}


def _adopted_evidence(card: PathogenicityCard06A) -> str | None:
    return _lines(
        f"{item.code} ({item.strength})"
        + (f" | PMID {item.source_pmid}" if item.source_pmid else "")
        + f" | {item.source_locator}"
        + (f"\n{item.verbatim_quote}" if item.verbatim_quote else "")
        for item in card.adopted_evidence
    )


def _variant_rows(cards: list[PathogenicityCard06A], variants: dict, coverage: dict) -> list[list]:
    rows = []
    for card in cards:
        allele = variants[card.allele_key]
        rows.append([
            allele["canonical_hgvs_c"], allele.get("canonical_hgvs_p"), card.candidate_class,
            _CARD_STATUS[card.status], len(card.adopted_evidence),
            _counts(item.code for item in card.adopted_evidence), card.tavtigian_points,
            _COVERAGE_LABEL[coverage[card.allele_key]],
            _lines([*card.conflicts, *card.human_review_reasons]), card.disease_subtype,
            card.inheritance_mode, card.baseline_clinvar_class, card.baseline_hgmd_tag,
            len(card.excluded_evidence), _counts(item.exclusion_reason or "未注明原因" for item in card.excluded_evidence),
            _adopted_evidence(card), _lines(card.missing_evidence),
            card.expert_signoff.final_conclusion if card.expert_signoff.signed_off else None,
            card.card_id, card.allele_key,
        ])
    return rows


def _case_rows(cases: list[CaseSubtypeCard06B], variants: dict, local_audit: dict) -> list[list]:
    labels = {key: row["canonical_hgvs_c"] for key, row in variants.items()}
    labels.update({f"NM_000552.5:{label}": label for label in labels.values()})
    case_labels: dict[str, list[str]] = {}
    for match in local_audit["matched_pilot_variants"]:
        for uid in match["independent_case_ids"]:
            case_labels.setdefault(uid, []).append(match["canonical_hgvs_c"])

    rows = []
    for card in cases:
        local = card.local_cohort_records
        pilot_variants = [labels[key] for key in card.allele_keys if key in labels]
        pilot_variants.extend(case_labels.get(card.case_uid, ()))
        related = _lines(card.cross_paper_overlap_ids)
        if related is None and local:
            related = "无疑似重叠标记"
        raw_labs = [
            f"{record.case_uid} | " + " / ".join(
                f"{lab.assay_name_raw or lab.assay_name} "
                + (
                    lab.text_value or f"{lab.value:g}"
                    if lab.value is not None
                    else lab.text_value or lab.status
                )
                + (f" {lab.unit}" if lab.unit and lab.value is not None else "")
                for lab in record.labs
            )
            for record in local if record.labs
        ]
        multimers = [
            f"{record.case_uid} | " + " / ".join(
                f"{mm.assay_method} {mm.raw_text or mm.status}" for mm in record.multimer_results
            )
            for record in local if record.multimer_results
        ]
        original_locs = (
            [location for record in local for location in [record.source_locator, *record.merged_duplicate_locators]]
            if local else [card.source_locator]
        )
        rows.append([
            card.case_uid, _lines(pilot_variants),
            _CASE_COHORT.get(card.cohort_id, card.cohort_id),
            card.lab_phenotype, card.author_final_subtype, card.agent_candidate_subtype,
            "是" if card.human_review_required else "否", card.zygosity, card.phase,
            related, _lines(multimers), _lines(raw_labs),
            _lines([*card.supporting_findings, *card.differential_notes]),
            _lines([*card.human_review_reasons, *card.missing_tests]),
            _lines(
                f"{record.case_uid} | {_lines(record.source_footnotes)}"
                for record in local if record.source_footnotes
            ),
            card.source_pmid, _lines(original_locs), _lines(card.allele_keys),
        ])
    return rows


def _conflict_rows(reviews: list[ReviewConflictLogEntry], cards: list[PathogenicityCard06A],
                   cases: list[CaseSubtypeCard06B], variants: dict) -> list[list]:
    by_card_id = {card.card_id: card for card in cards}
    allele_card_count = Counter(card.allele_key for card in cards)
    by_allele = {card.allele_key: card for card in cards if allele_card_count[card.allele_key] == 1}
    case_ids = {card.case_uid for card in cases}
    rows = []
    for review in reviews:
        target_id = review.target_id
        label = None
        if review.target_type == "VARIANT_06A":
            card = by_card_id.get(target_id) or by_allele.get(target_id)
            signoff_target = card.card_id if card else None
            label = variants[card.allele_key]["canonical_hgvs_c"] if card else None
        else:
            signoff_target = target_id if target_id in case_ids else None
            label = signoff_target
        rows.append([
            label or "技术记录", review.entry_id, review.target_type if signoff_target else "技术回执",
            _lines(review.conflict_categories), review.agent_candidate, _lines(review.missing_evidence),
            review.final_signed_conclusion, signoff_target, target_id,
        ])
    # Bring reviewable targets before technical receipts without losing source IDs.
    return sorted(rows, key=lambda row: (row[7] is None, row[0] not in _FOCUS_VARIANTS))


def _focus_notes(cards: list[PathogenicityCard06A], variants: dict, local_audit: dict) -> list[tuple[str, str]]:
    cards_by_hgvs = {variants[card.allele_key]["canonical_hgvs_c"]: card for card in cards}
    c4277, c4196, c3797 = _FOCUS_VARIANTS
    notes = []
    for conflict in cards_by_hgvs[c4277].conflicts:
        position = re.search(
            r"in (PMC\d+) Table (\d+) row (\d+), which reports (p\.\w+), "
            r"while the discussion reports (p\.\w+)", conflict,
        )
        if position:
            pmc, table, row, table_protein, text_protein = position.groups()
            notes.append((c4277, f"{pmc} 表 {table} 第 {row} 行写 {table_protein}，正文写 {text_protein}。请核对原表与正文。"))
            break
    card = cards_by_hgvs[c4196]
    pathogenic = dict.fromkeys(item.code for item in card.adopted_evidence if item.direction == "PATHOGENIC")
    benign = dict.fromkeys(item.code for item in card.adopted_evidence if item.direction == "BENIGN")
    if pathogenic and benign:
        notes.append((
            c4196, f"{'、'.join(pathogenic)} 支持致病，{'、'.join(benign)} 支持良性。请复核相位、病例归属与功能实验。",
        ))
    for warning in local_audit["parsing_warnings"]:
        if f"PILOT_SOURCE_PROTEIN_CONFLICT:{c3797} " not in warning:
            continue
        position = re.search(
            r"PDF p\.(\d+), Family \d+, Patient (\d+):.+? is reported as "
            r"(p\.\w+); pilot annotation is (p\.\w+)", warning,
        )
        if position:
            page, patient, reported, canonical = position.groups()
            notes.append((c3797, f"BRNO 附录 A 第 {page} 页 P{patient} 写 {reported}，试点等位基因标注为 {canonical}。请核对原表。"))
            break
    if len(notes) != len(_FOCUS_VARIANTS):
        raise ValueError("A requested focus conflict is absent from the audit snapshot")
    return notes


def build_packet(source_dir: Path, coverage_path: Path, merge_path: Path) -> tuple[dict, str]:
    """Read the authoritative Phase 4.5 cards and reconcile coverage and cohort scope."""
    audit = _json(source_dir / "e2e_audit_summary.json")
    local = _json(source_dir / "local_cohorts_audit.json")
    manifest = _json(source_dir / "manifest.json")
    cards = [PathogenicityCard06A.model_validate(row) for row in _json(source_dir / "variant_evidence_cards.json")]
    cases = [CaseSubtypeCard06B.model_validate(row) for row in _json(source_dir / "case_family_evidence_table.json")]
    reviews = [ReviewConflictLogEntry.model_validate(row) for row in _json(source_dir / "review_conflict_log.json")]
    variants = {row["allele_key"]: row for row in audit["variants"]}
    n = len(variants)
    if (
        n != len(audit["variants"]) or len(cards) != n or {card.allele_key for card in cards} != variants.keys()
        or n != audit["selected_allele_count"] or n != manifest["n_06a_cards"]
        or len(cases) != audit["case_family_row_count"] or len(cases) != manifest["n_06b_cards"]
        or len({card.card_id for card in cards}) != n
        or len({card.case_uid for card in cases}) != len(cases)
        or len({review.entry_id for review in reviews}) != len(reviews)
        or not audit["run_id"] == local["run_id"] == manifest["run_id"]
    ):
        raise ValueError("Phase 4.5 cards, audit or manifest do not reconcile")

    coverage = _coverage_rows(coverage_path, variants)
    missing = [
        (row["canonical_hgvs_c"], row.get("canonical_hgvs_p"), ", ".join(row["unioned_pmids"]))
        for key, row in variants.items() if coverage[key] == "STILL_UNAVAILABLE"
    ]
    date = datetime.fromisoformat(manifest["generated_at_iso"]).date().isoformat()
    core, first, second, third = _scope_counts(merge_path, set(variants), manifest["input_file_hashes"][MERGE.name])
    remaining = core - n
    classes = Counter(card.candidate_class for card in cards)
    adopted = sum(len(card.adopted_evidence) for card in cards)
    upgraded = classes["P"] + classes["LP"]
    overlaps = local["cross_paper_overlaps"]
    dup = local["pdfs"]["BRNO_AppendixA_2019.pdf"]["footnote_duplicate_patient_ids"]
    pdf_local = local["matched_independent_case_count"]
    if (
        adopted != audit["adopted_evidence_count_after"] or upgraded != audit["candidate_upgrade_count"]
        or len(overlaps) != local["cross_paper_overlap_count"] or pdf_local != audit["local_case_count"]
        or first + second + third != remaining
    ):
        raise ValueError("Phase 4.5 evidence counts or conflict cohort batches do not reconcile")

    focus = _focus_notes(cards, variants, local)
    class_text = "候选分类均为 VUS（临床意义未明）" if classes == {"VUS": n} else (
        "候选分类为 " + "、".join(f"{count} 个 {value}" for value, count in sorted(classes.items()))
    )
    batch_rows = [
        ["第一批", first, "外显子 28 且有 HGMD PMID。沿用本轮路径，先归集已有全文与病例证据。"],
        ["第二批", second, "其他外显子且有 HGMD PMID。按外显子分组，优先有原始病例、家系或功能资料的变异。"],
        ["第三批", third, "缺 HGMD PMID。先由合作者补齐出处，再判断是否进入证据抽取。"],
    ]
    summary_tables = [
        {"headers": ["指标", "数量", "口径"], "rows": [
            ["核心冲突变异", core, "合并表 ClinVar VUS 与 HGMD DM 或 DM? 的同一等位基因"],
            ["已完成外显子 28 试点", n, f"{class_text}。"],
            ["待纳入核心集", remaining, "详见下方范围提案"],
            ["06A 采纳证据", adopted, "按变异卡证据条目计"],
            ["候选升为 P 或 LP", upgraded, "按 06A 候选分类计"],
            ["06B 病例与家系证据", len(cases), f"其中 {pdf_local} 条来自本地队列。"],
            ["跨论文疑似共享病例对", len(overlaps), "全队列筛查。每组只计一次。"],
            ["BRNO 脚注重复患者", len(dup), "£ 标记。保留原始位置，每名患者只计一次。"],
            ["文献仍不可用的变异", len(missing), "历史覆盖分类为 STILL_UNAVAILABLE。"],
        ]},
        {"title": "优先复核", "headers": ["变异", "复核事项", "临床动作"], "rows": [
            [hgvs, "证据冲突", note] for hgvs, note in focus
        ]},
        {"title": "文献仍不可用", "headers": ["HGVS c.", "HGVS p.", "待获取 PMID"], "rows": missing},
        {"title": "跨论文疑似重叠", "headers": ["BRNO 病例 ID", "HOE 病例 ID", "比对依据"], "rows": [
            [row["brno_case_uid"], row["hoe_case_uid"], row["reason"]] for row in overlaps
        ]},
        {"title": "下一批范围提案", "headers": ["批次", "变异数", "优先级依据"], "rows": batch_rows},
    ]
    variant_rows = _variant_rows(cards, variants, coverage)
    case_rows = _case_rows(cases, variants, local)
    conflict_rows = _conflict_rows(reviews, cards, cases, variants)
    targets = [("VARIANT_06A", card.card_id) for card in cards] + [("CASE_06B", card.case_uid) for card in cases]
    signoff = [
        [
            {"target_type": kind, "target_id": uid, "review_record_type": "HUMAN_REVIEW"}.get(field)
            for field in SIGNOFF_FIELDS
        ]
        for kind, uid in targets
    ]
    payload = {
        "snapshot": f"Phase 4.5 数据快照（{date} UTC）",
        "summary_tables": summary_tables,
        "variants": variant_rows, "cases": case_rows, "conflicts": conflict_rows, "signoff": signoff,
        "signoff_fields": SIGNOFF_FIELDS,
        "target_types": get_args(ReviewDecision.model_fields["target_type"].annotation),
        "record_types": get_args(ReviewDecision.model_fields["review_record_type"].annotation),
        "sheet_names": SHEETS,
    }
    pending_scope = "、".join(f"`{hgvs}`（PMID {pmids}）" for hgvs, _, pmids in missing)
    matched_overlap = local["matched_cross_paper_overlap_group_count"]
    overlap_note = "疑似重叠均位于 pilot 病例表范围之外。" if matched_overlap == 0 else (
        f"其中 {matched_overlap} 组涉及 pilot，组内来源可在病例表核对。"
    )
    brief = "\n".join([
        "# VWF 外显子 28 试点审阅摘要",
        "",
        f"Phase 4.5 数据快照（{date} UTC）",
        "",
        f"**{n} 个变异完成全链路，{class_text}。** "
        f"06A 采纳 {adopted} 条证据，{upgraded} 个候选升为 P/LP。正式结论由专家签字回写。",
        "",
        f"已完成文献匹配、结构化抽取与证据门禁、预测器接入、06A 重评及 06B 分型。"
        f"{len(cases)} 条病例与家系证据中，{pdf_local} 条来自 BRNO 或 Heart of Europe 补表。"
        f"全队列筛出 {len(overlaps)} 对疑似跨论文共享病例和 {len(dup)} 名 BRNO 脚注重复患者（£）。"
        f"{overlap_note}专家签字支持双人意见与仲裁，原始证据和候选结论保留在源快照。",
        "",
        "## 优先复核",
        "",
        *(f"- **{hgvs}** {note}" for hgvs, note in focus),
        "",
        f"**{len(missing)} 个变异的文献仍不可用**，请协助取得全文或补表。{pending_scope}。",
        "",
        "## 请医生确认下一批范围",
        "",
        f"ClinVar VUS 与 HGMD DM/DM? 核心冲突集共 **{core}** 个。本轮已跑 **{n}** 个，待纳入 **{remaining}** 个。",
        "",
        *(f"- **{name}（{size} 个）** {note}" for name, size, note in batch_rows),
        "",
        "请确认首批是否覆盖全部外显子 28 待纳入变异，以及由谁协调文献获取与冲突仲裁。",
        "签字请填写 [Excel 审阅包](pilot50_clinician_review_bundle.xlsx) 的专家签字页，记录结论、签字人和带时区的时间。",
        "",
    ])
    return payload, brief


def export_bundle(source_dir: Path, coverage_path: Path, merge_path: Path, output_dir: Path,
                  *, node: Path, node_modules: Path, preview_dir: Path | None = None) -> None:
    source_dir, output_dir = source_dir.resolve(), output_dir.resolve()
    if output_dir == source_dir or source_dir in output_dir.parents or output_dir in source_dir.parents:
        raise ValueError("The delivery directory must be separate from the Phase 4.5 snapshot")
    if not (node_modules / "@oai/artifact-tool/package.json").is_file():
        raise FileNotFoundError("Local @oai/artifact-tool is required. Pass its directory via --node-modules.")
    payload, brief = build_packet(source_dir, coverage_path, merge_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".phase52-", dir=output_dir) as tmp:
        work = Path(tmp)
        book, md = work / WORKBOOK, work / BRIEF
        builder = work / "phase52_build_workbook.mjs"
        builder.write_bytes(Path(__file__).with_name(builder.name).read_bytes())
        (work / "node_modules").symlink_to(node_modules.resolve(), target_is_directory=True)
        input_json = work / "packet.json"
        input_json.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        command = [str(node), str(builder), str(input_json), str(book)]
        if preview_dir is not None:
            command.append(str(preview_dir))
        subprocess.run(command, check=True)
        md.write_text(brief, encoding="utf-8")
        if credential_pattern_hits(book) + credential_pattern_hits(md):
            raise ValueError("Credential-like text found in Phase 5.2 deliverables")
        book.replace(output_dir / WORKBOOK)
        md.replace(output_dir / BRIEF)


def read_signoff_workbook(workbook: Path) -> list[ReviewDecision]:
    """Validate edited rows against the existing Phase 5.1 wire contract."""
    rows = read_xlsx_sheet(workbook, SIGNOFF_SHEET, reject_formulas=True)
    start = next(
        (index for index, row in enumerate(rows) if tuple(row[1:1 + len(SIGNOFF_FIELDS)]) == SIGNOFF_FIELDS),
        None,
    )
    if start is None:
        raise ValueError("The signoff sheet does not have the Phase 5.1 decision columns")
    decisions = []
    seen_targets = set()
    for row in rows[start + 1:]:
        values = row[1:1 + len(SIGNOFF_FIELDS)]
        payload = {field: value for field, value in zip(SIGNOFF_FIELDS, values) if value not in (None, "")}
        if not any(str(value).strip() for field, value in payload.items() if field not in SIGNOFF_METADATA):
            continue
        try:
            decision = ReviewDecision.model_validate(payload)
        except ValidationError as exc:
            details = ", ".join(
                f"{'.'.join(map(str, error['loc'])) or 'arbitration'} ({error['type']})"
                for error in exc.errors(include_url=False, include_context=False, include_input=False)
            )
            target = payload.get("target_id", "(missing)")
            raise ValueError(f"Incomplete or invalid signoff for {target}: {details}") from None
        key = (decision.target_type, decision.target_id)
        if key in seen_targets:
            raise ValueError(f"Duplicate signed target in workbook: {decision.target_id}")
        seen_targets.add(key)
        decisions.append(decision)
    if not decisions:
        raise ValueError("No signed decision rows in the workbook")
    return decisions


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(dest="command", required=True)
    export = cmds.add_parser("export", help="Build the XLSX and the one-page Markdown brief")
    export.add_argument("--source-dir", type=Path, default=PHASE45)
    export.add_argument("--coverage-json", type=Path, default=COVERAGE)
    export.add_argument("--merge-excel", type=Path, default=MERGE)
    export.add_argument("--output-dir", type=Path, default=DELIVERY)
    export.add_argument("--node", type=Path, default=ARTIFACT_RUNTIME / "bin/node")
    export.add_argument("--node-modules", type=Path, default=ARTIFACT_RUNTIME / "node_modules")
    export.add_argument("--preview-dir", type=Path)
    signoff = cmds.add_parser("decisions", help="Validate completed XLSX rows and write a Phase 5.1 JSON array")
    signoff.add_argument("--workbook", type=Path, required=True)
    signoff.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()

    if args.command == "export":
        export_bundle(
            args.source_dir, args.coverage_json, args.merge_excel, args.output_dir.resolve(),
            node=args.node, node_modules=args.node_modules, preview_dir=args.preview_dir,
        )
    else:
        decisions = read_signoff_workbook(args.workbook)
        with args.output_json.open("x", encoding="utf-8") as file:
            json.dump([decision.model_dump(mode="json") for decision in decisions], file, ensure_ascii=False, indent=2)
            file.write("\n")
        print(f"Validated {len(decisions)} review decisions.")


if __name__ == "__main__":
    main()
