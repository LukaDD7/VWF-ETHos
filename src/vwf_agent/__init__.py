"""VWF/VWD Variant Pathogenicity (06A) & Case Subtyping (06B) Agent.

Design principles (aligned with PDAC v3.0):
- Zero-improvisation Pydantic v2 Wire schemas (extra="forbid")
- Hard deterministic/semantic boundary: all ACMG/ClinGen 06A & 2021 VWD 06B
  rules execute in pure deterministic Python; LLM is strictly isolated to
  structured literature extraction & conflict explanation behind an explicit
  --execute gate.
- Immutable provenance, SQLite checkpointing, and reproducible run receipts.
"""

__version__ = "0.1.0"
