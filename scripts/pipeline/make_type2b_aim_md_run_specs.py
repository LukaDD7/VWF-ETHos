#!/usr/bin/env python3
"""Generate explicit MD replicate specs from reviewed CHARMM-GUI system exports."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


DEFAULT_CONFIG = Path(__file__).resolve().parents[2] / "protocols/type2b_aim_md_20261214/study.json"


def relative_path(value: str, base: Path, target: Path) -> str:
    path = Path(value)
    resolved = (base / path).resolve() if not path.is_absolute() else path.resolve()
    return os.path.relpath(resolved, target)


def write_run_specs(config_path: Path, systems_manifest_path: Path, output_dir: Path, gmx: str) -> int:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    manifest = json.loads(systems_manifest_path.read_text(encoding="utf-8"))
    variants = list(config["variants"])
    systems = manifest.get("systems", {})
    expected_variants = set(variants)
    if set(systems) != expected_variants:
        raise ValueError(
            f"systems manifest variants mismatch. Expected {sorted(expected_variants)}, found {sorted(systems)}"
        )
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(f"{output_dir} must be empty or absent")
    output_dir.mkdir(parents=True, exist_ok=True)
    spec_dir = output_dir / "specs"
    spec_dir.mkdir(exist_ok=True)
    base = systems_manifest_path.resolve().parent
    spec_base = spec_dir.resolve()
    replicate_plan = config["equilibrium_md"]["initial_replicates"]
    written = 0

    for variant in variants:
        variant_systems = systems[variant]
        if set(variant_systems) != {"A", "B"}:
            raise ValueError(f"{variant}: expected system entries A and B")
        for system_id in ("A", "B"):
            entry = variant_systems[system_id]
            source_dir = (base / entry["directory"]).resolve()
            starts = entry["starting_coordinates"]
            if set(starts) != {"compact", "extended"}:
                raise ValueError(f"{variant}/{system_id}: starting_coordinates needs compact and extended")
            for replicate in replicate_plan:
                conformer = replicate["conformer"]
                replicate_id = replicate["id"]
                spec_name = f"{variant}_{system_id}_{conformer}_{replicate_id}.json"
                run_id = f"{variant}_{system_id}_{conformer}_{replicate_id}"
                spec = {
                    "study_id": config["study_id"],
                    "run": {
                        "run_id": run_id,
                        "variant": variant,
                        "system": system_id,
                        "conformer": conformer,
                        "replicate_id": replicate_id,
                        "velocity_seed": int(replicate["velocity_seed"]),
                    },
                    "inputs": {
                        "directory": os.path.relpath(source_dir, spec_base),
                        "coordinates": relative_path(starts[conformer], source_dir, source_dir),
                        "topology": relative_path(entry["topology"], source_dir, source_dir),
                        "index": relative_path(entry["index"], source_dir, source_dir),
                        "mdp_directory": relative_path(entry.get("mdp_directory", "mdp"), source_dir, source_dir),
                    },
                    "production_ns": config["equilibrium_md"]["production_initial_ns"],
                    "failure_hold_seconds": 7200,
                    "gromacs": {"command": gmx, "mdrun_args": []},
                    "output_dir": f"../runs/{variant}/{system_id}/{conformer}/{replicate_id}",
                }
                target = spec_dir / spec_name
                target.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
                written += 1
    print(f"Wrote {written} run specs to {spec_dir}")
    return written


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--systems-manifest", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--gmx", default="gmx")
    args = parser.parse_args()
    try:
        write_run_specs(args.config, args.systems_manifest, args.out_dir, args.gmx)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"Run-spec generation failed: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
