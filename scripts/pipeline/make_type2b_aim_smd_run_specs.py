#!/usr/bin/env python3
"""Generate pilot OpenMM SMD specs from WT/variant reviewed exports."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


DEFAULT_CONFIG = Path(__file__).resolve().parents[2] / "protocols/type2b_aim_md_20261214/study.json"


def resolve_manifest_path(value: str, base: Path) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (base / path).resolve()


def make_specs(config_path: Path, systems_manifest_path: Path, output_dir: Path, platform: str) -> int:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    manifest = json.loads(systems_manifest_path.read_text(encoding="utf-8"))
    variants = config["aim_smd"]["pilot_variants"]
    systems = manifest.get("systems", {})
    if set(systems) != set(variants):
        raise ValueError(
            f"SMD pilot manifest variants mismatch. Expected {sorted(variants)}, found {sorted(systems)}"
        )
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(f"{output_dir} must be empty or absent")
    output_dir.mkdir(parents=True, exist_ok=True)
    spec_dir = output_dir / "specs"
    spec_dir.mkdir(exist_ok=True)
    base = systems_manifest_path.resolve().parent
    target_dir = spec_dir.resolve()
    replicates = int(config["aim_smd"]["pilot_repeats_per_conformer"])
    if replicates < 1:
        raise ValueError("pilot_repeats_per_conformer must be positive")
    written = 0

    for variant_index, variant in enumerate(variants):
        entry = systems[variant].get("A")
        if entry is None:
            raise ValueError(f"{variant}: the free A-system SMD export is missing")
        conformers = entry.get("conformers", {})
        if set(conformers) != {"compact", "extended"}:
            raise ValueError(f"{variant}: provide reviewed compact and extended A-system exports")
        for conformer_index, conformer in enumerate(("compact", "extended")):
            export = conformers[conformer]
            source_dir = resolve_manifest_path(export["directory"], base)
            system_xml = resolve_manifest_path(export["system_xml"], source_dir)
            positions_pdb = resolve_manifest_path(export["positions_pdb"], source_dir)
            for replicate_index in range(replicates):
                replicate_id = f"rep{replicate_index + 1:02d}"
                seed = 202601 + variant_index * 1000 + conformer_index * 100 + replicate_index
                run_id = f"{variant}_A_{conformer}_{replicate_id}"
                spec = {
                    "study_id": config["study_id"],
                    "run": {
                        "run_id": run_id,
                        "variant": variant,
                        "system": "A",
                        "conformer": conformer,
                        "replicate_id": replicate_id,
                        "velocity_seed": seed,
                    },
                    "inputs": {
                        "system_xml": os.path.relpath(system_xml, target_dir),
                        "positions_pdb": os.path.relpath(positions_pdb, target_dir),
                        "vwf_chain_id": str(export.get("vwf_chain_id", "A")),
                        "n_anchor_residue_id": str(export.get("n_anchor_residue_id", "1238")),
                        "c_anchor_residue_id": str(export.get("c_anchor_residue_id", "1493")),
                    },
                    "smd": {
                        "spring_k_kj_mol_nm2": config["aim_smd"]["spring_k_kj_mol_nm2"],
                        "speed_nm_ns": config["aim_smd"]["speed_nm_ns"],
                        "target_nm": config["aim_smd"]["initial_target_nm"],
                        "force_stride_ps": config["aim_smd"]["force_stride_ps"],
                        "coordinate_stride_ps": config["aim_smd"]["coordinate_stride_ps"],
                        "checkpoint_interval_ps": 500.0,
                    },
                    "openmm": {
                        "platform": platform,
                        "properties": {"Precision": "mixed"},
                    },
                    "failure_hold_seconds": 7200,
                    "output_dir": f"../runs/{variant}/A/{conformer}/{replicate_id}",
                }
                spec_path = spec_dir / f"{run_id}.json"
                spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
                written += 1
    print(f"Wrote {written} pilot SMD run specs to {spec_dir}")
    return written


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--systems-manifest", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--platform", default="CUDA")
    args = parser.parse_args()
    try:
        make_specs(args.config, args.systems_manifest, args.out_dir, args.platform)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"SMD-spec generation failed: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
