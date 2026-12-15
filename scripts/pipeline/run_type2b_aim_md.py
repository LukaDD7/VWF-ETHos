#!/usr/bin/env python3
"""Run one prepared Type 2B AIM-A1 GROMACS replicate with checkpoint recovery."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


STAGES = (
    ("em", 0.0),
    ("nvt", 1000.0),
    ("npt1", 500.0),
    ("npt2", 100.0),
    ("npt3", 10.0),
    ("npt4", 0.0),
    ("prod", 0.0),
)


def timestamp() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_mdp(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        content = line.split(";", 1)[0].strip()
        if not content or "=" not in content:
            continue
        key, value = content.split("=", 1)
        values[key.strip().lower()] = value.strip()
    return values


def as_float(values: dict[str, str], key: str, path: Path) -> float:
    try:
        return float(values[key].split()[0])
    except (KeyError, ValueError) as exc:
        raise ValueError(f"{path}: expected numeric MDP field {key}") from exc


def as_int(values: dict[str, str], key: str, path: Path) -> int:
    value = as_float(values, key, path)
    if not value.is_integer():
        raise ValueError(f"{path}: expected integer MDP field {key}")
    return int(value)


def validate_mdp(path: Path, stage: str, production_ns: float) -> dict[str, str]:
    values = parse_mdp(path)
    expected_integrator = "steep" if stage == "em" else "md"
    if values.get("integrator", "").lower() != expected_integrator:
        raise ValueError(f"{path}: integrator must be {expected_integrator}")

    if stage == "em":
        if as_int(values, "nsteps", path) != 50000:
            raise ValueError(f"{path}: energy minimization must use 50000 steps")
        if not math.isclose(as_float(values, "emtol", path), 100.0, abs_tol=1e-9):
            raise ValueError(f"{path}: emtol must be 100 kJ mol-1 nm-1")
        return values

    expected_dt = 0.001 if stage == "nvt" else 0.002
    expected_steps = 125000 if stage == "nvt" else 250000 if stage.startswith("npt") else None
    if stage == "prod":
        expected_steps = round(production_ns * 1000.0 / expected_dt)
    if expected_steps is None or as_int(values, "nsteps", path) != expected_steps:
        raise ValueError(f"{path}: nsteps does not match the study stage duration")
    if not math.isclose(as_float(values, "dt", path), expected_dt, abs_tol=1e-12):
        raise ValueError(f"{path}: dt must be {expected_dt} ps")

    expected_temperature = 310.15
    temperatures = [float(item) for item in re.findall(r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?", values.get("ref_t", ""))]
    if not temperatures or any(not math.isclose(item, expected_temperature, abs_tol=1e-6) for item in temperatures):
        raise ValueError(f"{path}: ref_t must be 310.15 K for every temperature group")
    if not math.isclose(as_float(values, "tau_t", path), 1.0, abs_tol=1e-9):
        raise ValueError(f"{path}: tau_t must be 1 ps")

    expected_coupling = "v-rescale" if stage != "prod" else "nose-hoover"
    if values.get("tcoupl", "").lower().replace("é", "e") != expected_coupling:
        raise ValueError(f"{path}: tcoupl must be {expected_coupling}")
    if stage == "nvt":
        if values.get("pcoupl", "").lower() != "no":
            raise ValueError(f"{path}: NVT must disable pressure coupling")
        if values.get("gen_vel", "").lower() not in {"yes", "true"}:
            raise ValueError(f"{path}: NVT must generate independent replicate velocities")
    else:
        expected_pressure = "c-rescale" if stage.startswith("npt") else "parrinello-rahman"
        if values.get("pcoupl", "").lower() != expected_pressure:
            raise ValueError(f"{path}: pcoupl must be {expected_pressure}")
        if not math.isclose(as_float(values, "ref_p", path), 1.0, abs_tol=1e-9):
            raise ValueError(f"{path}: ref_p must be 1 bar")
        if not math.isclose(as_float(values, "tau_p", path), 5.0, abs_tol=1e-9):
            raise ValueError(f"{path}: tau_p must be 5 ps")
        if not math.isclose(as_float(values, "compressibility", path), 4.5e-5, rel_tol=1e-6):
            raise ValueError(f"{path}: compressibility must be 4.5e-5 bar-1")
        if stage == "prod" and values.get("gen_vel", "").lower() not in {"no", "false"}:
            raise ValueError(f"{path}: production must continue velocities from NPT")
        if stage == "prod":
            required_strides = {
                "nstxout-compressed": 5000,
                "nstenergy": 1000,
                "nstlog": 1000,
            }
            for key, expected in required_strides.items():
                if as_int(values, key, path) != expected:
                    raise ValueError(f"{path}: {key} must be {expected}")

    if values.get("coulombtype", "").lower() != "pme":
        raise ValueError(f"{path}: coulombtype must be PME")
    if not math.isclose(as_float(values, "rcoulomb", path), 1.2, abs_tol=1e-9):
        raise ValueError(f"{path}: rcoulomb must be 1.2 nm")
    if not math.isclose(as_float(values, "rvdw", path), 1.2, abs_tol=1e-9):
        raise ValueError(f"{path}: rvdw must be 1.2 nm")
    if values.get("vdw-modifier", "").lower() != "force-switch":
        raise ValueError(f"{path}: vdw-modifier must be Force-switch")
    if not math.isclose(as_float(values, "rvdw-switch", path), 1.0, abs_tol=1e-9):
        raise ValueError(f"{path}: rvdw-switch must be 1.0 nm")
    if values.get("constraints", "").lower() != "h-bonds":
        raise ValueError(f"{path}: constraints must be h-bonds")
    if as_int(values, "lincs-order", path) != 4 or as_int(values, "lincs-iter", path) != 1:
        raise ValueError(f"{path}: LINCS must use order 4 and 1 iteration")
    return values


def position_restraint_constants(path: Path) -> list[float]:
    constants: list[float] = []
    in_section = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        clean = line.split(";", 1)[0].strip()
        if clean.startswith("[") and clean.endswith("]"):
            in_section = clean[1:-1].strip().lower() == "position_restraints"
            continue
        if not in_section or not clean:
            continue
        fields = clean.split()
        if len(fields) < 5:
            continue
        try:
            constants.extend(float(item) for item in fields[-3:])
        except ValueError:
            continue
    return constants


def validate_restraints(path: Path, expected_k: float, stage: str) -> None:
    constants = position_restraint_constants(path)
    if stage == "prod" and constants:
        raise ValueError("prod: expanded topology must not contain a position-restraint section")
    if expected_k == 0.0:
        if any(abs(value) > 1e-8 for value in constants):
            raise ValueError(f"{stage}: expanded topology still has active position restraints")
        return
    if not constants or any(not math.isclose(value, expected_k, rel_tol=1e-6, abs_tol=1e-6) for value in constants):
        raise ValueError(f"{stage}: expanded topology position restraints do not all equal {expected_k:g}")


def atomic_json(path: Path, value: dict[str, Any]) -> None:
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def resolve_file(base: Path, value: str, label: str) -> Path:
    path = (base / value).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"missing {label}: {path}")
    return path


def run_command(command: list[str], cwd: Path, log_path: Path, label: str) -> None:
    with log_path.open("a", encoding="utf-8") as log:
        log.write(f"\n[{timestamp()}] {label}\n$ {shlex.join(command)}\n")
        log.flush()
        result = subprocess.run(command, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"{label} exited with status {result.returncode}. See {log_path}")


def set_velocity_seed(source: Path, destination: Path, seed: int) -> None:
    lines = source.read_text(encoding="utf-8").splitlines()
    output: list[str] = []
    replaced = False
    for line in lines:
        if line.split(";", 1)[0].strip().lower().startswith("gen_seed"):
            if not replaced:
                output.append(f"gen_seed = {seed}")
                replaced = True
        else:
            output.append(line)
    if not replaced:
        output.append(f"gen_seed = {seed}")
    destination.write_text("\n".join(output) + "\n", encoding="utf-8")


def run_replicate(spec_path: Path) -> int:
    spec_path = spec_path.resolve()
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    base = spec_path.parent
    run = spec["run"]
    inputs = spec["inputs"]
    output_dir = (base / spec["output_dir"]).resolve()
    system_dir = (base / inputs["directory"]).resolve()
    coordinates = resolve_file(system_dir, inputs["coordinates"], "starting coordinates")
    topology = resolve_file(system_dir, inputs["topology"], "topology")
    index = resolve_file(system_dir, inputs["index"], "index file")
    mdp_dir = (system_dir / inputs.get("mdp_directory", "mdp")).resolve()
    if not mdp_dir.is_dir():
        raise FileNotFoundError(f"missing MDP directory: {mdp_dir}")

    stage_mdps = {stage: resolve_file(mdp_dir, f"{stage}.mdp", f"{stage} MDP") for stage, _ in STAGES}
    production_ns = float(spec["production_ns"])
    if production_ns <= 0:
        raise ValueError("production_ns must be positive")
    for stage, _ in STAGES:
        validate_mdp(stage_mdps[stage], stage, production_ns)

    gmx = spec.get("gromacs", {}).get("command", "gmx")
    mdrun_args = [str(item) for item in spec.get("gromacs", {}).get("mdrun_args", [])]
    if not gmx:
        raise ValueError("gromacs.command must name the GROMACS executable")
    for key in ("variant", "system", "conformer", "replicate_id", "velocity_seed"):
        if key not in run:
            raise ValueError(f"run metadata is missing {key}")
    if run["system"] not in {"A", "B"} or run["conformer"] not in {"compact", "extended"}:
        raise ValueError("system must be A/B and conformer must be compact/extended")
    if int(run["velocity_seed"]) <= 0:
        raise ValueError("velocity_seed must be positive")

    output_dir.mkdir(parents=True, exist_ok=True)
    status_path = output_dir / "run_status.json"
    lock_path = output_dir / ".run.lock"
    spec_hash = sha256_file(spec_path)
    if status_path.exists():
        previous = json.loads(status_path.read_text(encoding="utf-8"))
        if previous.get("run_spec_sha256") != spec_hash:
            raise RuntimeError(f"{output_dir} contains a different run spec")
    current_stage = "preflight"
    try:
        lock_fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except FileExistsError as exc:
        raise RuntimeError(f"run is already locked: {lock_path}") from exc
    os.write(lock_fd, f"pid={os.getpid()} started={timestamp()}\n".encode())
    os.close(lock_fd)

    run_log = output_dir / "run.log"
    mdp_out = output_dir / "mdp"
    mdp_out.mkdir(exist_ok=True)
    for stage, source in stage_mdps.items():
        destination = mdp_out / f"{stage}.mdp"
        if stage == "nvt":
            set_velocity_seed(source, destination, int(run["velocity_seed"]))
        else:
            destination.write_bytes(source.read_bytes())

    try:
        version_log = output_dir / "gromacs_version.txt"
        version = subprocess.run([gmx, "--version"], capture_output=True, text=True, check=False)
        version_log.write_text(version.stdout + version.stderr, encoding="utf-8")
        if version.returncode != 0:
            raise RuntimeError(f"cannot run {gmx} --version")

        atomic_json(status_path, {
            "status": "running", "stage": "preflight", "updated_at": timestamp(),
            "run_spec_sha256": spec_hash, "run": run, "production_ns": production_ns,
            "gromacs_version_file": version_log.name,
        })

        for stage_index, (stage, expected_k) in enumerate(STAGES):
            current_stage = stage
            stage_gro = output_dir / f"{stage}.gro"
            stage_cpt = output_dir / f"{stage}.cpt"
            stage_tpr = output_dir / f"{stage}.tpr"
            previous_stage = STAGES[stage_index - 1][0] if stage_index else None
            start_gro = output_dir / f"{previous_stage}.gro" if previous_stage else coordinates
            checkpoint = output_dir / f"{previous_stage}.cpt" if previous_stage and stage != "nvt" else None
            if stage == "nvt":
                checkpoint = None
            if stage != "em" and not start_gro.is_file():
                raise FileNotFoundError(f"{stage}: missing previous-stage coordinates {start_gro}")
            if checkpoint and not checkpoint.is_file():
                raise FileNotFoundError(f"{stage}: missing previous checkpoint {checkpoint}")

            if stage_gro.is_file() and stage_cpt.is_file():
                atomic_json(status_path, {
                    "status": "running", "stage": stage, "updated_at": timestamp(),
                    "run_spec_sha256": spec_hash, "run": run, "skipped_existing": True,
                })
                continue

            if stage_tpr.is_file() and not stage_cpt.is_file():
                partial_outputs = [
                    output_dir / f"{stage}.log", output_dir / f"{stage}.edr",
                    output_dir / f"{stage}.xtc", output_dir / f"{stage}.trr",
                ]
                if any(path.exists() for path in partial_outputs):
                    raise RuntimeError(
                        f"{stage}: partial output has no checkpoint. Preserve it for inspection before retrying"
                    )

            grompp_log = output_dir / f"grompp_{stage}.log"
            expanded_topology = output_dir / f"{stage}.expanded.top"
            resolved_mdp = output_dir / f"{stage}.resolved.mdp"
            command = [
                gmx, "grompp", "-f", str(mdp_out / f"{stage}.mdp"),
                "-c", str(start_gro), "-p", str(topology), "-n", str(index),
                "-o", str(stage_tpr), "-po", str(resolved_mdp), "-pp", str(expanded_topology),
            ]
            if expected_k > 0 or (stage.startswith("npt") and expected_k == 0):
                command.extend(["-r", str(start_gro)])
            if checkpoint:
                command.extend(["-t", str(checkpoint)])
            run_command(command, system_dir, grompp_log, f"grompp {stage}")

            validate_mdp(resolved_mdp, stage, production_ns)
            validate_restraints(expanded_topology, expected_k, stage)
            atomic_json(status_path, {
                "status": "running", "stage": stage, "updated_at": timestamp(),
                "run_spec_sha256": spec_hash, "run": run,
                "gromacs_version": version.stdout.splitlines()[0:8],
            })
            mdrun_log = output_dir / f"mdrun_{stage}.stdout.log"
            mdrun_command = [gmx, "mdrun", "-deffnm", str(output_dir / stage), "-cpt", "15", *mdrun_args]
            if stage_cpt.is_file():
                mdrun_command.extend(["-cpi", str(stage_cpt), "-append"])
            run_command(mdrun_command, system_dir, mdrun_log, f"mdrun {stage}")
            if not stage_gro.is_file():
                raise RuntimeError(f"{stage}: GROMACS exited successfully without {stage_gro.name}")
            if stage != "prod" and not stage_cpt.is_file():
                raise RuntimeError(f"{stage}: checkpoint {stage_cpt.name} is required for continuation")

        atomic_json(status_path, {
            "status": "completed", "stage": "prod", "updated_at": timestamp(),
            "run_spec_sha256": spec_hash, "run": run, "production_ns": production_ns,
        })
        return 0
    except Exception as exc:
        atomic_json(status_path, {
            "status": "failed", "stage": current_stage, "updated_at": timestamp(),
            "run_spec_sha256": spec_hash, "run": run,
            "error_type": type(exc).__name__, "error": str(exc),
        })
        with run_log.open("a", encoding="utf-8") as log:
            log.write(f"\n[{timestamp()}] FAILURE {type(exc).__name__}: {exc}\n")
        raise
    finally:
        try:
            lock_path.unlink()
        except FileNotFoundError:
            pass


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-spec", type=Path, required=True)
    parser.add_argument(
        "--failure-hold-seconds", type=int,
        help="override the run spec's failure hold, defaulting to 7200 seconds",
    )
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    if args.failure_hold_seconds is not None and args.failure_hold_seconds < 0:
        parser.error("--failure-hold-seconds must be nonnegative")
    if args.validate_only:
        spec = json.loads(args.run_spec.read_text(encoding="utf-8"))
        run = spec["run"]
        if not spec.get("inputs") or not spec.get("output_dir") or not run.get("run_id"):
            parser.error("run spec must define run.run_id, inputs, and output_dir")
        base = args.run_spec.resolve().parent
        system_dir = (base / spec["inputs"]["directory"]).resolve()
        for value, label in (
            (spec["inputs"]["coordinates"], "coordinates"),
            (spec["inputs"]["topology"], "topology"),
            (spec["inputs"]["index"], "index"),
        ):
            resolve_file(system_dir, value, label)
        mdp_dir = system_dir / spec["inputs"].get("mdp_directory", "mdp")
        production_ns = float(spec["production_ns"])
        for stage, _ in STAGES:
            validate_mdp(resolve_file(mdp_dir, f"{stage}.mdp", f"{stage} MDP"), stage, production_ns)
        print(f"Preflight inputs and MDP contracts are valid for {run['run_id']}")
        return 0
    try:
        return run_replicate(args.run_spec)
    except Exception as exc:
        print(f"Type 2B MD failed: {exc}", file=sys.stderr, flush=True)
        try:
            spec = json.loads(args.run_spec.read_text(encoding="utf-8"))
            output_dir = (args.run_spec.resolve().parent / spec["output_dir"]).resolve()
            status_path = output_dir / "run_status.json"
            status = json.loads(status_path.read_text(encoding="utf-8")) if status_path.is_file() else {}
            if status.get("status") != "failed":
                output_dir.mkdir(parents=True, exist_ok=True)
                status = {
                    "status": "failed", "stage": status.get("stage", "preflight"),
                    "updated_at": timestamp(), "run": spec.get("run", {}),
                    "error_type": type(exc).__name__, "error": str(exc),
                }
                atomic_json(status_path, status)
            hold = int(
                spec.get("failure_hold_seconds", 7200)
                if args.failure_hold_seconds is None else args.failure_hold_seconds
            )
            if hold > 0:
                print(f"Run failed. Preserving this task for {hold} seconds for debugging.", flush=True)
                time.sleep(hold)
        except (OSError, ValueError, KeyError, TypeError):
            pass
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
