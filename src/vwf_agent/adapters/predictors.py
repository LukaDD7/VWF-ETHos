"""Offline lookup and evidence conversion for precomputed GRCh38 predictors."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from ..schemas import EvidenceItem, NormalizedAllele, RuleSetId, Wire


class PredictorScores(Wire):
    chrom: str
    pos: int
    ref: str
    alt: str
    revel: float | None = None
    spliceai_max: float | None = None
    alphamissense: float | None = None
    cadd_phred: float | None = None
    found: bool = True
    source_locator: str


def _normal_chrom(value: str) -> str:
    cleaned = value.strip().lower()
    return cleaned[3:] if cleaned.startswith("chr") else cleaned


def _optional_score(value: str | None, *, column: str, row_number: int) -> float | None:
    if value is None or not value.strip() or value.strip().upper() in {"NA", "N/A", "NONE", "."}:
        return None
    try:
        result = float(value)
    except ValueError as exc:
        raise ValueError(f"PREDICTOR_INVALID_SCORE:{column}:row={row_number}") from exc
    if not math.isfinite(result):
        raise ValueError(f"PREDICTOR_INVALID_SCORE:{column}:row={row_number}")
    return result


class PredictorSliceAdapter:
    """Read an explicitly local GRCh38 CSV or tab-separated predictor slice."""

    REQUIRED_COLUMNS = {
        "chrom",
        "pos",
        "ref",
        "alt",
        "revel",
        "spliceai_max",
        "alphamissense",
        "cadd_phred",
    }

    def __init__(self, slice_path: Path) -> None:
        self.slice_path = slice_path
        self._scores: dict[tuple[str, int, str, str], PredictorScores] = {}
        delimiter = "\t" if slice_path.suffix.lower() in {".tsv", ".tab"} else ","

        with slice_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames is None:
                raise ValueError("PREDICTOR_SLICE_MISSING_HEADER")
            names = {name.strip().lower() for name in reader.fieldnames if name}
            missing = sorted(self.REQUIRED_COLUMNS - names)
            if missing:
                raise ValueError(f"PREDICTOR_SLICE_MISSING_COLUMNS:{','.join(missing)}")

            for row_number, row in enumerate(reader, start=2):
                normalized = {key.strip().lower(): value for key, value in row.items() if key}
                chrom = _normal_chrom(normalized.get("chrom") or "")
                ref = (normalized.get("ref") or "").strip().upper()
                alt = (normalized.get("alt") or "").strip().upper()
                pos_text = (normalized.get("pos") or "").strip()
                try:
                    pos = int(pos_text)
                except ValueError as exc:
                    raise ValueError(f"PREDICTOR_INVALID_POSITION:row={row_number}") from exc
                if not chrom or not ref or not alt or pos <= 0:
                    raise ValueError(f"PREDICTOR_INVALID_VARIANT_KEY:row={row_number}")

                key = (chrom, pos, ref, alt)
                if key in self._scores:
                    raise ValueError(
                        f"PREDICTOR_DUPLICATE_VARIANT_COORDINATES:{chrom}:{pos}:{ref}>{alt}"
                    )
                self._scores[key] = PredictorScores(
                    chrom=chrom,
                    pos=pos,
                    ref=ref,
                    alt=alt,
                    revel=_optional_score(normalized.get("revel"), column="revel", row_number=row_number),
                    spliceai_max=_optional_score(
                        normalized.get("spliceai_max"), column="spliceai_max", row_number=row_number
                    ),
                    alphamissense=_optional_score(
                        normalized.get("alphamissense"), column="alphamissense", row_number=row_number
                    ),
                    cadd_phred=_optional_score(
                        normalized.get("cadd_phred"), column="cadd_phred", row_number=row_number
                    ),
                    source_locator=f"{slice_path.name}:row#{row_number}",
                )

    def lookup(self, allele: NormalizedAllele) -> PredictorScores:
        """Return the exact coordinate match, or an explicit not-found record."""
        if allele.grch38_pos is None or not allele.grch38_ref or not allele.grch38_alt:
            return PredictorScores(
                chrom=_normal_chrom(allele.grch38_chrom or "12"),
                pos=allele.grch38_pos or 0,
                ref=(allele.grch38_ref or "").upper(),
                alt=(allele.grch38_alt or "").upper(),
                found=False,
                source_locator=f"{self.slice_path.name}:NO_GRCH38_COORDINATES",
            )
        key = (
            _normal_chrom(allele.grch38_chrom or "12"),
            allele.grch38_pos,
            allele.grch38_ref.upper(),
            allele.grch38_alt.upper(),
        )
        return self._scores.get(
            key,
            PredictorScores(
                chrom=key[0],
                pos=key[1],
                ref=key[2],
                alt=key[3],
                found=False,
                source_locator=f"{self.slice_path.name}:NOT_FOUND:{key[0]}:{key[1]}:{key[2]}>{key[3]}",
            ),
        )


def build_predictor_evidence_items(
    allele: NormalizedAllele,
    scores: PredictorScores,
    *,
    rule_set_id: RuleSetId,
) -> list[EvidenceItem]:
    """Convert only threshold-qualified predictor scores into candidate criteria."""
    if not scores.found:
        return []

    items: list[EvidenceItem] = []

    def add_item(
        *,
        predictor: str,
        score: float,
        code: str,
        direction: str,
        strength: str,
        predictor_family: str,
    ) -> None:
        items.append(
            EvidenceItem(
                evidence_id=f"PREDICTOR_{predictor}_{allele.allele_key}",
                allele_key=allele.allele_key,
                category="COMPUTATIONAL",
                code=code,
                direction=direction,  # type: ignore[arg-type]
                strength=strength,  # type: ignore[arg-type]
                dedup_entity_key=f"PREDICTOR:{predictor}:{allele.allele_key}",
                predictor_family=predictor_family,
                source_type="PREDICTOR",
                source_locator=(
                    f"{scores.source_locator}; {predictor}={score:g}; rule_set={rule_set_id}"
                ),
            )
        )

    revel_supports_pp3 = scores.revel is not None and scores.revel >= 0.644
    splice_supports_pp3 = scores.spliceai_max is not None and scores.spliceai_max >= 0.5

    if revel_supports_pp3:
        family = "MISSENSE_CONSERVATION" if scores.alphamissense is not None else "MISSENSE_OR_SPLICING"
        add_item(
            predictor="REVEL",
            score=scores.revel,
            code="PP3_Supporting",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            predictor_family=family,
        )
        if scores.alphamissense is not None:
            add_item(
                predictor="AlphaMissense",
                score=scores.alphamissense,
                code="PP3_Supporting",
                direction="PATHOGENIC",
                strength="SUPPORTING",
                predictor_family="MISSENSE_CONSERVATION",
            )
    elif splice_supports_pp3:
        add_item(
            predictor="SpliceAI",
            score=scores.spliceai_max,
            code="PP3_Supporting",
            direction="PATHOGENIC",
            strength="SUPPORTING",
            predictor_family="MISSENSE_OR_SPLICING",
        )
    elif (
        scores.revel is not None
        and scores.revel <= 0.290
        and (scores.spliceai_max is None or scores.spliceai_max < 0.1)
    ):
        add_item(
            predictor="REVEL_SpliceAI",
            score=scores.revel,
            code="BP4_Supporting",
            direction="BENIGN",
            strength="SUPPORTING",
            predictor_family="MISSENSE_OR_SPLICING",
        )

    return items
