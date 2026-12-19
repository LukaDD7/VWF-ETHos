"""Explicit 6-stage deterministic state machine for VWF/VWD reassessment.

Stages (strictly ordered, checkpointed in SQLite):
1. INGEST_AND_NORMALIZE      -> Canonical GRCh38/MANE alleles + VWFP1 tagging
2. RETRIEVE_EVIDENCE         -> Merge Excel / local cohorts / (Phase 2 opt-in APIs)
3. EXTRACT_STRUCTURED        -> Deduplicate cases + optional isolated LLM extractor
4. EVALUATE_06A_PATHOGENICITY -> Pure deterministic ClinGen VCEP / ACMG 06A engine
5. EVALUATE_06B_SUBTYPING    -> Pure deterministic 2021 VWD guideline 06B engine
6. EXPORT_DELIVERABLES       -> 4 Excel-spec deliverables + Manifest + Receipts
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from .llm_extractor import deduplicate_cases
from .reporter import export_deliverables
from .rules_06a import RULE_REGISTRY, evaluate_06a
from .rules_06b import evaluate_06b
from .schemas import (
    CaseFamilyRecord,
    CaseSubtypeCard06B,
    DiseaseSubtypeScope,
    EvidenceItem,
    InheritanceMode,
    NormalizedAllele,
    PathogenicityCard06A,
    RunManifest,
    TechnicalCallReceipt,
)
from .store import CheckpointStore, sha256_file, utc_now_iso

StageName = Literal[
    "INGEST_AND_NORMALIZE",
    "RETRIEVE_EVIDENCE",
    "EXTRACT_STRUCTURED",
    "EVALUATE_06A_PATHOGENICITY",
    "EVALUATE_06B_SUBTYPING",
    "EXPORT_DELIVERABLES",
]


@dataclass
class AssessmentTarget:
    """One 06A assessment unit: allele x disease_subtype x inheritance_mode."""

    allele: NormalizedAllele
    disease_subtype: DiseaseSubtypeScope
    inheritance_mode: InheritanceMode
    evidence_items: list[EvidenceItem] = field(default_factory=list)


@dataclass
class PipelineResult:
    manifest: RunManifest
    cards_06a: list[PathogenicityCard06A]
    cards_06b: list[CaseSubtypeCard06B]
    receipts: list[TechnicalCallReceipt]
    exported_files: dict[str, Path]


class VwfReassessmentPipeline:
    """Minimal, deterministic-core state machine with SQLite checkpointing."""

    def __init__(
        self,
        *,
        run_id: str,
        output_dir: Path,
        execution_mode: Literal["deterministic", "live_llm"] = "deterministic",
        enable_tavtigian_auxiliary: bool = True,
    ) -> None:
        self.run_id = run_id
        self.output_dir = output_dir
        self.execution_mode = execution_mode
        self.enable_tavtigian_auxiliary = enable_tavtigian_auxiliary
        self.store = CheckpointStore(output_dir / "state.sqlite3")

    def run(
        self,
        *,
        targets: list[AssessmentTarget],
        cases: list[CaseFamilyRecord],
        input_files: list[Path] | None = None,
        receipts: list[TechnicalCallReceipt] | None = None,
    ) -> PipelineResult:
        all_receipts = list(receipts or [])

        # Stage 1: Ingest & Normalize checkpoint
        alleles = [t.allele for t in targets]
        self.store.save_checkpoint(
            self.run_id,
            "INGEST_AND_NORMALIZE",
            "DONE",
            {"allele_keys": [a.allele_key for a in alleles]},
        )

        # Stage 2: Retrieve Evidence checkpoint
        total_ev = sum(len(t.evidence_items) for t in targets)
        self.store.save_checkpoint(
            self.run_id,
            "RETRIEVE_EVIDENCE",
            "DONE",
            {"n_evidence_items": total_ev, "n_raw_cases": len(cases)},
        )

        # Stage 3: Deduplicate cases (preserving multi-table locators & distinct patients)
        deduped_cases = deduplicate_cases(cases)
        self.store.save_checkpoint(
            self.run_id,
            "EXTRACT_STRUCTURED",
            "DONE",
            {"n_deduped_cases": len(deduped_cases)},
        )

        # Stage 4: Deterministic 06A Pathogenicity Reassessment
        cards_06a: list[PathogenicityCard06A] = []
        for t in targets:
            card = evaluate_06a(
                allele=t.allele,
                disease_subtype=t.disease_subtype,
                inheritance_mode=t.inheritance_mode,
                evidence_items=t.evidence_items,
                enable_tavtigian_auxiliary=self.enable_tavtigian_auxiliary,
            )
            cards_06a.append(card)
        self.store.save_checkpoint(
            self.run_id,
            "EVALUATE_06A_PATHOGENICITY",
            "DONE",
            {"card_ids": [c.card_id for c in cards_06a]},
        )

        # Stage 5: Deterministic 06B Case Subtyping
        cards_06b: list[CaseSubtypeCard06B] = [evaluate_06b(c) for c in deduped_cases]
        self.store.save_checkpoint(
            self.run_id,
            "EVALUATE_06B_SUBTYPING",
            "DONE",
            {"case_uids": [c.case_uid for c in cards_06b]},
        )

        # Stage 6: Build Manifest & Export all 4 Deliverables
        file_hashes: dict[str, str] = {}
        for p in input_files or []:
            if p.exists() and p.is_file():
                file_hashes[p.name] = sha256_file(p)

        for r in all_receipts:
            self.store.save_receipt(self.run_id, r.call_key, r.model_dump())

        manifest = RunManifest(
            run_id=self.run_id,
            generated_at_iso=utc_now_iso(),
            execution_mode=self.execution_mode,
            frozen_rules={k: str(v["version"]) for k, v in RULE_REGISTRY.items()},
            input_file_hashes=file_hashes,
            n_alleles=len(alleles),
            n_cases=len(deduped_cases),
            n_06a_cards=len(cards_06a),
            n_06b_cards=len(cards_06b),
        )
        exported = export_deliverables(
            output_dir=self.output_dir,
            manifest=manifest,
            alleles=alleles,
            cards_06a=cards_06a,
            cards_06b=cards_06b,
            receipts=all_receipts,
        )
        self.store.save_checkpoint(
            self.run_id,
            "EXPORT_DELIVERABLES",
            "DONE",
            {"files": sorted(exported.keys())},
        )
        return PipelineResult(
            manifest=manifest,
            cards_06a=cards_06a,
            cards_06b=cards_06b,
            receipts=all_receipts,
            exported_files=exported,
        )
