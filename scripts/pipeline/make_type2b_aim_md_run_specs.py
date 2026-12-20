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


def check_entries(entries: dict, expected: set[str], label: str, allow_partial: bool) -> None:
    names = set(entries)
    if not names or names - expected or (not allow_partial and names != expected):
        requirement = "a non-empty subset of" if allow_partial else "exactly"
        raise ValueError(f"{label}: expected {requirement} {sorted(expected)}, found {sorted(names)}")


def write_run_specs(
    config_path: Path, systems_manifest_path: Path, output_dir: Path, gmx: str, *, allow_partial: bool = False
) -> int:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    manifest = json.loads(systems_manifest_path.read_text(encoding="utf-8"))
    variants = list(config["variants"])
    systems = manifest.get("systems", {})
    check_entries(systems, set(variants), "systems manifest variants", allow_partial)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(f"{output_dir} must be empty or absent")
    base = systems_manifest_path.resolve().parent
    spec_dir = (output_dir / "specs").resolve()
    replicate_plan = config["equilibrium_md"]["initial_replicates"]
    conformers = {replicate["conformer"] for replicate in replicate_plan}
    run_specs = []

    for variant in variants:
        if variant not in systems:
            continue
        variant_systems = systems[variant]
        check_entries(variant_systems, {"A", "B"}, variant, allow_partial)
        for system_id in ("A", "B"):
            if system_id not in variant_systems:
                continue
            entry = variant_systems[system_id]
            if "conformers" in entry:
                exports = entry["conformers"]
            else:
                exports = {
                    name: {**entry, "coordinates": coordinates}
                    for name, coordinates in entry["starting_coordinates"].items()
                }
            check_entries(exports, conformers, f"{variant}/{system_id} conformers", allow_partial)
            for replicate in replicate_plan:
                conformer = replicate["conformer"]
                if conformer not in exports:
                    continue
                export = exports[conformer]
                source_dir = (base / export["directory"]).resolve()
                replicate_id = replicate["id"]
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
                        "directory": os.path.relpath(source_dir, spec_dir),
                        "coordinates": relative_path(export["coordinates"], source_dir, source_dir),
                        "topology": relative_path(export["topology"], source_dir, source_dir),
                        "index": relative_path(export["index"], source_dir, source_dir),
                        "mdp_directory": relative_path(export.get("mdp_directory", "mdp"), source_dir, source_dir),
                    },
                    "production_ns": config["equilibrium_md"]["production_initial_ns"],
                    "failure_hold_seconds": 7200,
                    "gromacs": {"command": gmx, "mdrun_args": []},
                    "output_dir": f"../runs/{variant}/{system_id}/{conformer}/{replicate_id}",
                }
                run_specs.append((run_id, spec))
    spec_dir.mkdir(parents=True)
    for run_id, spec in run_specs:
        target = spec_dir / f"{run_id}.json"
        with target.open("x", encoding="utf-8") as handle:
            handle.write(json.dumps(spec, indent=2) + "\n")
    print(f"Wrote {len(run_specs)} run specs to {spec_dir}")
    return len(run_specs)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--systems-manifest", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--allow-partial", action="store_true", help="Write only the reviewed exports present in the manifest")
    args = parser.parse_args()
    try:
        write_run_specs(args.config, args.systems_manifest, args.out_dir, args.gmx, allow_partial=args.allow_partial)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"Run-spec generation failed: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
