#!/usr/bin/env python3
"""Run one AIM-terminal OpenMM SMD replicate from a reviewed system export."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any


FORCE_GROUP = 31
KJ_MOL_NM_TO_PN = 1.66054


def timestamp() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, value: dict[str, Any]) -> None:
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def resolve_file(base: Path, value: str, label: str) -> Path:
    path = (base / value).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"missing {label}: {path}")
    return path


def select_anchor(topology: Any, system: Any, chain_id: str, residue_id: str, expected_name: str) -> tuple[list[int], list[float]]:
    matches = [
        residue
        for chain in topology.chains()
        if chain.id == chain_id
        for residue in chain.residues()
        if str(residue.id) == str(residue_id)
    ]
    if len(matches) != 1:
        raise ValueError(
            f"expected one chain {chain_id} residue {residue_id}, found {len(matches)}"
        )
    residue = matches[0]
    if residue.name.upper() != expected_name:
        raise ValueError(
            f"chain {chain_id} residue {residue_id} must be {expected_name}, found {residue.name}"
        )
    import openmm.unit as unit

    indices: list[int] = []
    masses: list[float] = []
    for atom in residue.atoms():
        mass = system.getParticleMass(atom.index).value_in_unit(unit.amu)
        if mass <= 0:
            continue
        indices.append(atom.index)
        masses.append(float(mass))
    if not indices:
        raise ValueError(f"anchor residue {chain_id}:{residue_id} contains no massive atoms")
    return indices, masses


def mass_center_nm(positions_nm: Any, indices: list[int], masses: list[float]) -> Any:
    import numpy as np

    selected = positions_nm[indices]
    weights = np.asarray(masses, dtype=float)
    return np.average(selected, axis=0, weights=weights)


def write_force_row(writer: csv.writer, handle: Any, time_ps: float, z_nm: float, target_nm: float, force_kj: float) -> None:
    writer.writerow((
        f"{time_ps:.3f}", f"{z_nm:.6f}", f"{target_nm:.6f}",
        f"{force_kj:.6f}", f"{force_kj * KJ_MOL_NM_TO_PN:.6f}",
    ))
    handle.flush()


def coordinate_reporter(app: Any, output_dir: Path, segment_index: int, interval: int) -> Any:
    class SegmentReporter(app.DCDReporter):
        def close(self) -> None:
            self._out.close()

    path = output_dir / f"coords_segment_{segment_index:05d}.dcd"
    return SegmentReporter(str(path), interval, append=False, enforcePeriodicBox=False)


def trim_output_to_time(path: Path, max_time_ps: float, time_column: int, delimiter: str) -> None:
    if not path.is_file():
        return
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    if len(lines) <= 1:
        return
    kept = [lines[0]]
    for line in lines[1:]:
        fields = line.rstrip("\r\n").split(delimiter)
        try:
            row_time = float(fields[time_column])
        except (IndexError, ValueError):
            break
        if row_time > max_time_ps + 1e-6:
            break
        kept.append(line)
    if len(kept) == len(lines):
        return
    archived = path.with_name(f"{path.name}.partial-{timestamp().replace(':', '')}")
    path.rename(archived)
    path.write_text("".join(kept), encoding="utf-8")


def run_replicate(spec_path: Path, resume: bool) -> int:
    import numpy as np
    import openmm
    import openmm.app as app
    import openmm.unit as unit

    spec_path = spec_path.resolve()
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    base = spec_path.parent
    run = spec["run"]
    inputs = spec["inputs"]
    parameters = spec["smd"]
    openmm_config = spec.get("openmm", {})
    system_xml = resolve_file(base, inputs["system_xml"], "OpenMM system XML")
    positions_path = resolve_file(base, inputs["positions_pdb"], "starting PDB coordinates")
    output_dir = (base / spec["output_dir"]).resolve()

    required_run = ("run_id", "variant", "system", "conformer", "replicate_id", "velocity_seed")
    missing = [key for key in required_run if key not in run]
    if missing:
        raise ValueError(f"run metadata is missing {', '.join(missing)}")
    if run["system"] != "A":
        raise ValueError("AIM-terminal SMD is defined for the free A system")
    if run["conformer"] not in {"compact", "extended"}:
        raise ValueError("conformer must be compact or extended")
    if int(run["velocity_seed"]) <= 0:
        raise ValueError("velocity_seed must be positive")

    k_kj_mol_nm2 = float(parameters.get("spring_k_kj_mol_nm2", 50.208))
    speed_nm_ns = float(parameters.get("speed_nm_ns", 0.05))
    target_nm = float(parameters.get("target_nm", 14.0))
    force_stride_ps = float(parameters.get("force_stride_ps", 1.0))
    coordinate_stride_ps = float(parameters.get("coordinate_stride_ps", 10.0))
    checkpoint_interval_ps = float(parameters.get("checkpoint_interval_ps", 500.0))
    if min(k_kj_mol_nm2, speed_nm_ns, target_nm, force_stride_ps, coordinate_stride_ps, checkpoint_interval_ps) <= 0:
        raise ValueError("SMD parameters must be positive")

    system = openmm.XmlSerializer.deserialize(system_xml.read_text(encoding="utf-8"))
    nonbonded_forces = [
        force for force in system.getForces()
        if isinstance(force, openmm.NonbondedForce)
    ]
    if not nonbonded_forces:
        raise ValueError("OpenMM system XML contains no NonbondedForce")
    for force in nonbonded_forces:
        if force.getNonbondedMethod() != openmm.NonbondedForce.PME:
            raise ValueError("SMD system must use PME electrostatics")
        if not force.getUseSwitchingFunction():
            raise ValueError("SMD system must enable the CHARMM van der Waals switching function")
        if not math.isclose(
            force.getSwitchingDistance().value_in_unit(unit.nanometer), 1.0, abs_tol=1e-6
        ):
            raise ValueError("SMD van der Waals switching must start at 1.0 nm")
        if not math.isclose(
            force.getCutoffDistance().value_in_unit(unit.nanometer), 1.2, abs_tol=1e-6
        ):
            raise ValueError("SMD nonbonded cutoff must be 1.2 nm")
    for force in system.getForces():
        if "MonteCarloBarostat" in type(force).__name__:
            raise ValueError("SMD system must use a fixed water box without a barostat")
    pdb = app.PDBFile(str(positions_path))
    atoms = list(pdb.topology.atoms())
    if len(atoms) != system.getNumParticles():
        raise ValueError(
            f"PDB has {len(atoms)} atoms but OpenMM system has {system.getNumParticles()} particles"
        )

    chain_id = str(inputs.get("vwf_chain_id", "A"))
    n_indices, n_masses = select_anchor(
        pdb.topology, system, chain_id, str(inputs.get("n_anchor_residue_id", "1238")), "GLN"
    )
    c_indices, c_masses = select_anchor(
        pdb.topology, system, chain_id, str(inputs.get("c_anchor_residue_id", "1493")), "ASN"
    )

    n_weights = n_masses
    c_weights = c_masses
    pulling_force = openmm.CustomCentroidBondForce(2, "0.5*k*(z2-z1-target)^2")
    pulling_force.addGlobalParameter("k", k_kj_mol_nm2)
    pulling_force.addGlobalParameter("target", 0.0)
    n_group = pulling_force.addGroup(n_indices, n_weights)
    c_group = pulling_force.addGroup(c_indices, c_weights)
    pulling_force.addBond([n_group, c_group], [])
    pulling_force.setForceGroup(FORCE_GROUP)
    pulling_force.setUsesPeriodicBoundaryConditions(False)
    system.addForce(pulling_force)

    default_vectors = system.getDefaultPeriodicBoxVectors()
    box_x_nm = float(default_vectors[0][0].value_in_unit(unit.nanometer))
    box_y_nm = float(default_vectors[1][1].value_in_unit(unit.nanometer))
    box_z_nm = float(default_vectors[2][2].value_in_unit(unit.nanometer))
    if box_x_nm < 12.0 or box_y_nm < 12.0 or box_z_nm < 27.0:
        raise ValueError(
            f"reviewed SMD water box must be at least 12 x 12 x 27 nm. "
            f"Found {box_x_nm:.3f} x {box_y_nm:.3f} x {box_z_nm:.3f} nm"
        )
    if box_z_nm <= target_nm:
        raise ValueError(f"periodic box z length {box_z_nm:.3f} nm must exceed target {target_nm:.3f} nm")
    if box_z_nm <= 0:
        raise ValueError("OpenMM system has no usable periodic box vectors")

    output_dir.mkdir(parents=True, exist_ok=True)
    status_path = output_dir / "run_status.json"
    lock_path = output_dir / ".run.lock"
    spec_hash = sha256_file(spec_path)
    previous_status: dict[str, Any] = {}
    if status_path.exists():
        previous_status = json.loads(status_path.read_text(encoding="utf-8"))
        if previous_status.get("run_spec_sha256") != spec_hash:
            raise RuntimeError(f"{output_dir} contains output from a different run spec")
        if previous_status.get("status") == "completed":
            print(f"Already completed: {run['run_id']}")
            return 0
    if resume and not (output_dir / "smd.chk").is_file():
        raise FileNotFoundError("--resume requested but smd.chk is missing")
    if not resume and (
        any((output_dir / name).exists() for name in ("smd.chk", "forces.csv"))
        or any(output_dir.glob("coords_segment_*.dcd"))
    ):
        raise RuntimeError("existing SMD outputs found. Use --resume or select a new output directory")
    try:
        lock_fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except FileExistsError as exc:
        raise RuntimeError(f"run is already locked: {lock_path}") from exc
    os.write(lock_fd, f"pid={os.getpid()} started={timestamp()}\n".encode())
    os.close(lock_fd)

    log_path = output_dir / "run.log"
    checkpoint_path = output_dir / "smd.chk"
    state_path = output_dir / "smd_state.xml"
    forces_path = output_dir / "forces.csv"
    integrator = openmm.LangevinMiddleIntegrator(
        310.15 * unit.kelvin, 1.0 / unit.picosecond, 2.0 * unit.femtoseconds
    )
    integrator.setRandomNumberSeed(int(run["velocity_seed"]))
    platform_name = str(openmm_config.get("platform", "CUDA"))
    properties = {str(key): str(value) for key, value in openmm_config.get("properties", {"Precision": "mixed"}).items()}
    platform = openmm.Platform.getPlatformByName(platform_name)
    simulation = app.Simulation(pdb.topology, system, integrator, platform, properties)
    initial_positions = pdb.getPositions(asNumpy=True)
    simulation.context.setPositions(initial_positions)

    try:
        if resume:
            saved_initial_z = float(previous_status["initial_z_nm"])
            simulation.loadCheckpoint(str(checkpoint_path))
            z0_nm = saved_initial_z
        else:
            coordinates_nm = np.asarray(initial_positions.value_in_unit(unit.nanometer), dtype=float)
            n_center = mass_center_nm(coordinates_nm, n_indices, n_masses)
            c_center = mass_center_nm(coordinates_nm, c_indices, c_masses)
            z0_nm = float(c_center[2] - n_center[2])
            if z0_nm <= 0:
                raise ValueError(
                    f"signed Q1238-to-N1493 z separation is {z0_nm:.3f} nm. Orient the reviewed structure along +Z first"
                )
            if target_nm <= z0_nm:
                raise ValueError(f"target {target_nm:.3f} nm must exceed initial separation {z0_nm:.3f} nm")
            if box_z_nm / 2.0 < target_nm:
                print(
                    f"Target crosses half the z box ({box_z_nm / 2.0:.3f} nm). "
                    "The pulling force is nonperiodic and coordinates are written unwrapped.",
                    flush=True,
                )
            simulation.context.setParameter("target", z0_nm)
            simulation.context.setVelocitiesToTemperature(310.15 * unit.kelvin, int(run["velocity_seed"]))
            simulation.minimizeEnergy()
            minimized = simulation.context.getState(getPositions=True).getPositions(asNumpy=True)
            minimized_nm = np.asarray(minimized.value_in_unit(unit.nanometer), dtype=float)
            n_center = mass_center_nm(minimized_nm, n_indices, n_masses)
            c_center = mass_center_nm(minimized_nm, c_indices, c_masses)
            z0_nm = float(c_center[2] - n_center[2])
            simulation.context.setParameter("target", z0_nm)

        dt_ps = 0.002
        rate_nm_ps = speed_nm_ns / 1000.0
        total_duration_ps = (target_nm - z0_nm) / rate_nm_ps
        total_steps = math.ceil(total_duration_ps / dt_ps)
        force_steps = round(force_stride_ps / dt_ps)
        coordinate_steps = round(coordinate_stride_ps / dt_ps)
        checkpoint_steps = round(checkpoint_interval_ps / dt_ps)
        if force_steps <= 0 or coordinate_steps <= 0 or checkpoint_steps <= 0:
            raise ValueError("output strides must be at least one integration step")
        if checkpoint_steps % force_steps != 0:
            raise ValueError("checkpoint_interval_ps must be a multiple of force_stride_ps")
        if not math.isclose(force_steps * dt_ps, force_stride_ps, abs_tol=1e-9):
            raise ValueError("force_stride_ps must be a multiple of the 2 fs time step")
        if not math.isclose(coordinate_steps * dt_ps, coordinate_stride_ps, abs_tol=1e-9):
            raise ValueError("coordinate_stride_ps must be a multiple of the 2 fs time step")

        resume_state = simulation.context.getState()
        elapsed_ps = float(resume_state.getTime().value_in_unit(unit.picoseconds))
        if resume:
            trim_output_to_time(forces_path, elapsed_ps, 0, ",")
            trim_output_to_time(output_dir / "thermo.tsv", elapsed_ps, 1, "\t")
        target_at_start = min(target_nm, z0_nm + rate_nm_ps * elapsed_ps)
        simulation.context.setParameter("target", target_at_start)

        append = resume and forces_path.is_file()
        force_handle = forces_path.open("a" if append else "w", encoding="utf-8", newline="")
        force_writer = csv.writer(force_handle)
        if not append:
            force_writer.writerow(("time_ps", "z_nm", "target_nm", "force_z_kj_mol_nm", "force_z_pn"))
            force_handle.flush()
            if not resume:
                initial_state = simulation.context.getState(getPositions=True, getForces=True, groups=1 << FORCE_GROUP)
                initial_positions_nm = np.asarray(
                    initial_state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=float
                )
                n_center = mass_center_nm(initial_positions_nm, n_indices, n_masses)
                c_center = mass_center_nm(initial_positions_nm, c_indices, c_masses)
                initial_force = np.asarray(
                    initial_state.getForces(asNumpy=True).value_in_unit(
                        unit.kilojoule_per_mole / unit.nanometer
                    ),
                    dtype=float,
                )
                time_ps = float(initial_state.getTime().value_in_unit(unit.picoseconds))
                write_force_row(
                    force_writer, force_handle, time_ps,
                    float(c_center[2] - n_center[2]), z0_nm,
                    float(initial_force[c_indices, 2].sum()),
                )
        segment_index = simulation.currentStep // checkpoint_steps
        if resume:
            for partial in sorted(output_dir.glob("coords_segment_*.dcd")):
                try:
                    existing_index = int(partial.stem.rsplit("_", 1)[1])
                except ValueError:
                    continue
                if existing_index >= segment_index:
                    archived = partial.with_name(
                        f"{partial.name}.partial-{timestamp().replace(':', '')}"
                    )
                    partial.rename(archived)
        reporter = coordinate_reporter(app, output_dir, segment_index, coordinate_steps)
        simulation.reporters.append(reporter)
        thermo = app.StateDataReporter(
            str(output_dir / "thermo.tsv"), force_steps, step=True, time=True,
            potentialEnergy=True, kineticEnergy=True, temperature=True,
            separator="\t", append=resume and (output_dir / "thermo.tsv").is_file(),
        )
        simulation.reporters.append(thermo)

        status = {
            "status": "running", "stage": "smd", "updated_at": timestamp(),
            "run_spec_sha256": spec_hash, "run": run, "initial_z_nm": z0_nm,
            "target_nm": target_nm, "speed_nm_ns": speed_nm_ns,
            "spring_k_kj_mol_nm2": k_kj_mol_nm2, "box_z_nm": box_z_nm,
            "platform": platform_name, "openmm_version": openmm.__version__,
            "resume": resume, "checkpoint_time_ps": elapsed_ps,
            "checkpoint_step": simulation.currentStep,
            "checkpoint_next_segment": segment_index,
        }
        atomic_json(status_path, status)
        with log_path.open("a", encoding="utf-8") as log:
            log.write(f"[{timestamp()}] start {run['run_id']} initial={z0_nm:.6f} nm target={target_nm:.6f} nm\n")
            log.flush()

        last_checkpoint_step = simulation.currentStep
        steps_remaining = max(0, total_steps - simulation.currentStep)
        while steps_remaining > 0:
            chunk = min(force_steps, steps_remaining)
            current_time = float(simulation.context.getState().getTime().value_in_unit(unit.picoseconds))
            requested_target = min(target_nm, z0_nm + rate_nm_ps * current_time)
            simulation.context.setParameter("target", requested_target)
            simulation.step(chunk)
            state = simulation.context.getState(getPositions=True)
            time_ps = float(state.getTime().value_in_unit(unit.picoseconds))
            current_target = min(target_nm, z0_nm + rate_nm_ps * time_ps)
            simulation.context.setParameter("target", current_target)
            coordinates_nm = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=float)
            n_center = mass_center_nm(coordinates_nm, n_indices, n_masses)
            c_center = mass_center_nm(coordinates_nm, c_indices, c_masses)
            z_nm = float(c_center[2] - n_center[2])
            force_state = simulation.context.getState(getForces=True, groups=1 << FORCE_GROUP)
            forces = np.asarray(
                force_state.getForces(asNumpy=True).value_in_unit(
                    unit.kilojoule_per_mole / unit.nanometer
                ),
                dtype=float,
            )
            force_z = float(forces[c_indices, 2].sum())
            write_force_row(force_writer, force_handle, time_ps, z_nm, current_target, force_z)
            steps_remaining -= chunk

            if simulation.currentStep - last_checkpoint_step >= checkpoint_steps:
                simulation.saveCheckpoint(str(checkpoint_path))
                simulation.saveState(str(state_path))
                last_checkpoint_step = simulation.currentStep
                status.update({
                    "updated_at": timestamp(), "time_ps": time_ps, "z_nm": z_nm,
                    "target_current_nm": current_target, "checkpoint_time_ps": time_ps,
                    "checkpoint_step": simulation.currentStep,
                    "checkpoint_next_segment": simulation.currentStep // checkpoint_steps,
                })
                atomic_json(status_path, status)
                if steps_remaining > 0:
                    simulation.reporters.remove(reporter)
                    reporter.close()
                    segment_index += 1
                    reporter = coordinate_reporter(app, output_dir, segment_index, coordinate_steps)
                    simulation.reporters.append(reporter)

        simulation.context.setParameter("target", target_nm)
        final_state = simulation.context.getState(getPositions=True, getForces=True, groups=1 << FORCE_GROUP)
        final_time_ps = float(final_state.getTime().value_in_unit(unit.picoseconds))
        final_positions = final_state.getPositions(asNumpy=True)
        coordinates_nm = np.asarray(final_positions.value_in_unit(unit.nanometer), dtype=float)
        n_center = mass_center_nm(coordinates_nm, n_indices, n_masses)
        c_center = mass_center_nm(coordinates_nm, c_indices, c_masses)
        final_z_nm = float(c_center[2] - n_center[2])
        final_forces = np.asarray(final_state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer), dtype=float)
        final_force_z = float(final_forces[c_indices, 2].sum())
        write_force_row(force_writer, force_handle, final_time_ps, final_z_nm, target_nm, final_force_z)
        force_handle.close()
        simulation.reporters.remove(reporter)
        reporter.close()
        with (output_dir / "final.pdb").open("w", encoding="utf-8") as handle:
            app.PDBFile.writeFile(pdb.topology, final_positions, handle, keepIds=True)
        simulation.saveCheckpoint(str(checkpoint_path))
        simulation.saveState(str(state_path))
        force_rows = list(csv.DictReader(forces_path.open(encoding="utf-8", newline="")))
        coordinate_files = sorted(path.name for path in output_dir.glob("coords_segment_*.dcd"))
        peak_pn = max((float(row["force_z_pn"]) for row in force_rows), default=0.0)
        work_kj_mol = sum(
            0.5
            * (float(previous["force_z_kj_mol_nm"]) + float(current["force_z_kj_mol_nm"]))
            * (float(current["target_nm"]) - float(previous["target_nm"]))
            for previous, current in zip(force_rows, force_rows[1:])
        )
        summary = {
            **status,
            "status": "completed", "updated_at": timestamp(), "final_time_ps": final_time_ps,
            "final_z_nm": final_z_nm, "final_force_z_kj_mol_nm": final_force_z,
            "peak_force_z_pn": peak_pn, "pulling_work_kj_mol": work_kj_mol,
            "requested_duration_ns": total_duration_ps / 1000.0,
            "force_records": len(force_rows), "coordinate_stride_ps": coordinate_stride_ps,
            "force_stride_ps": force_stride_ps, "coordinate_files": coordinate_files,
        }
        atomic_json(output_dir / "summary.json", summary)
        atomic_json(status_path, summary)
        return 0
    except Exception as exc:
        failed_status = locals().get("status", {})
        failed_status.update({
            "status": "failed", "stage": "smd", "updated_at": timestamp(),
            "run_spec_sha256": spec_hash, "run": run,
            "error_type": type(exc).__name__, "error": str(exc),
        })
        atomic_json(status_path, failed_status)
        with log_path.open("a", encoding="utf-8") as log:
            log.write(f"[{timestamp()}] FAILURE {type(exc).__name__}: {exc}\n")
        raise
    finally:
        try:
            lock_path.unlink()
        except FileNotFoundError:
            pass


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-spec", type=Path, required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--failure-hold-seconds", type=int)
    args = parser.parse_args()
    if args.failure_hold_seconds is not None and args.failure_hold_seconds < 0:
        parser.error("--failure-hold-seconds must be nonnegative")
    try:
        return run_replicate(args.run_spec, args.resume)
    except Exception as exc:
        print(f"Type 2B SMD failed: {exc}", file=sys.stderr, flush=True)
        try:
            spec = json.loads(args.run_spec.read_text(encoding="utf-8"))
            output_dir = (args.run_spec.resolve().parent / spec["output_dir"]).resolve()
            status_path = output_dir / "run_status.json"
            status = json.loads(status_path.read_text(encoding="utf-8")) if status_path.is_file() else {}
            if status.get("status") != "failed":
                output_dir.mkdir(parents=True, exist_ok=True)
                status = {
                    "status": "failed", "stage": "preflight", "updated_at": timestamp(),
                    "run": spec.get("run", {}), "error_type": type(exc).__name__,
                    "error": str(exc),
                }
                atomic_json(status_path, status)
            hold = int(
                spec.get("failure_hold_seconds", 7200)
                if args.failure_hold_seconds is None else args.failure_hold_seconds
            )
            if hold > 0:
                print(f"SMD failed. Preserving this task for {hold} seconds for debugging.", flush=True)
                time.sleep(hold)
        except (OSError, ValueError, KeyError, TypeError):
            pass
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
