from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


md_runner = load_module(
    "run_type2b_aim_md", ROOT / "scripts/pipeline/run_type2b_aim_md.py"
)
md_spec_factory = load_module(
    "make_type2b_aim_md_run_specs",
    ROOT / "scripts/pipeline/make_type2b_aim_md_run_specs.py",
)
smd_spec_factory = load_module(
    "make_type2b_aim_smd_run_specs",
    ROOT / "scripts/pipeline/make_type2b_aim_smd_run_specs.py",
)


def mdp_text(integrator: str = "md", steps: int = 250000, dt: str = "0.002") -> str:
    return "\n".join((
        f"integrator = {integrator}", f"nsteps = {steps}", f"dt = {dt}",
        "ref_t = 310.15 310.15", "tau_t = 1 1", "tcoupl = v-rescale",
        "pcoupl = C-rescale", "ref_p = 1", "tau_p = 5",
        "compressibility = 4.5e-5", "coulombtype = PME", "rcoulomb = 1.2",
        "rvdw = 1.2", "vdw-modifier = Force-switch", "rvdw-switch = 1.0",
        "constraints = h-bonds", "lincs-order = 4", "lincs-iter = 1", "",
    ))


class Type2BRunnerTests(unittest.TestCase):
    def test_md_spec_factory_writes_48_distinct_replicates(self):
        config = ROOT / "protocols/type2b_aim_md_20261214/study.json"
        study = json.loads(config.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            systems = {}
            for variant in study["variants"]:
                systems[variant] = {}
                for system_id in ("A", "B"):
                    system_dir = base / "systems" / variant / system_id
                    system_dir.mkdir(parents=True)
                    for filename in ("compact.gro", "extended.gro", "topol.top", "index.ndx"):
                        (system_dir / filename).write_text("input\n", encoding="utf-8")
                    (system_dir / "mdp").mkdir()
                    systems[variant][system_id] = {
                        "directory": str(system_dir.relative_to(base)),
                        "topology": "topol.top",
                        "index": "index.ndx",
                        "starting_coordinates": {
                            "compact": "compact.gro", "extended": "extended.gro"
                        },
                    }
            manifest = base / "systems.json"
            manifest.write_text(json.dumps({"systems": systems}), encoding="utf-8")
            output = base / "runs"
            count = md_spec_factory.write_run_specs(config, manifest, output, "gmx")
            spec_path = output / "specs/WT_A_compact_rep01.json"
            spec = json.loads(spec_path.read_text(encoding="utf-8"))
            source_dir = (spec_path.parent / spec["inputs"]["directory"]).resolve()
            coordinate_path = (source_dir / spec["inputs"]["coordinates"]).resolve()
            self.assertTrue(coordinate_path.is_file())
        self.assertEqual(count, 48)
        self.assertEqual(spec["run"]["velocity_seed"], 202601)

    def test_md_spec_factory_uses_each_charmm_gui_export_in_a_partial_batch(self):
        config = ROOT / "protocols/type2b_aim_md_20261214/study.json"
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            conformers = {
                "compact": {"directory": "compact-export", "coordinates": "compact.gro",
                            "topology": "compact.top", "index": "compact.ndx"},
                "extended": {"directory": "extended-export", "coordinates": "extended.gro",
                             "topology": "extended.top", "index": "extended.ndx"},
            }
            manifest = base / "systems.json"
            manifest.write_text(json.dumps({"systems": {"V1314A": {"A": {"conformers": conformers}}}}))
            out = base / "batch"
            with self.assertRaisesRegex(ValueError, "systems manifest variants"):
                md_spec_factory.write_run_specs(config, manifest, out, "gmx")
            self.assertFalse(out.exists())
            self.assertEqual(md_spec_factory.write_run_specs(config, manifest, out, "gmx", allow_partial=True), 3)
            for path in (out / "specs").glob("*.json"):
                spec = json.loads(path.read_text())
                name = spec["run"]["conformer"]
                inputs = spec["inputs"]
                self.assertEqual((path.parent / inputs["directory"]).resolve(), base / f"{name}-export")
                self.assertEqual(inputs["coordinates"], f"{name}.gro")
                self.assertEqual(inputs["topology"], f"{name}.top")
                self.assertEqual(inputs["index"], f"{name}.ndx")
            del conformers["extended"]
            manifest.write_text(json.dumps({"systems": {"V1314A": {"A": {"conformers": conformers}}}}))
            compact_only = base / "compact-only"
            self.assertEqual(md_spec_factory.write_run_specs(config, manifest, compact_only, "gmx", allow_partial=True), 2)
            self.assertEqual({p.stem for p in (compact_only / "specs").glob("*.json")}, {
                "V1314A_A_compact_rep01", "V1314A_A_compact_rep02",
            })

    def test_smd_spec_factory_writes_30_pilot_replicates(self):
        config = ROOT / "protocols/type2b_aim_md_20261214/study.json"
        study = json.loads(config.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            systems = {}
            for variant in study["aim_smd"]["pilot_variants"]:
                systems[variant] = {"A": {"conformers": {}}}
                for conformer in ("compact", "extended"):
                    source = base / variant / conformer
                    source.mkdir(parents=True)
                    (source / "system.xml").write_text("system\n", encoding="utf-8")
                    (source / "start.pdb").write_text("coordinates\n", encoding="utf-8")
                    systems[variant]["A"]["conformers"][conformer] = {
                        "directory": str(source.relative_to(base)),
                        "system_xml": "system.xml",
                        "positions_pdb": "start.pdb",
                    }
            manifest = base / "systems.json"
            manifest.write_text(json.dumps({"systems": systems}), encoding="utf-8")
            output = base / "runs"
            count = smd_spec_factory.make_specs(config, manifest, output, "CPU")
            spec_path = output / "specs/WT_A_compact_rep01.json"
            spec = json.loads(spec_path.read_text(encoding="utf-8"))
            system_path = (spec_path.parent / spec["inputs"]["system_xml"]).resolve()
            self.assertTrue(system_path.is_file())
        self.assertEqual(count, 30)
        self.assertEqual(spec["smd"]["target_nm"], 14)

    def test_mdp_contract_accepts_study_npt_stage(self):
        with tempfile.TemporaryDirectory() as directory:
            mdp = Path(directory) / "npt1.mdp"
            mdp.write_text(mdp_text(), encoding="utf-8")
            values = md_runner.validate_mdp(mdp, "npt1", 200.0)
        self.assertEqual(values["pcoupl"], "C-rescale")

    def test_mdp_contract_rejects_wrong_production_duration(self):
        with tempfile.TemporaryDirectory() as directory:
            mdp = Path(directory) / "prod.mdp"
            mdp.write_text(mdp_text(steps=99999999), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "nsteps"):
                md_runner.validate_mdp(mdp, "prod", 200.0)

    def test_mdp_contract_rejects_incomplete_temperature_groups(self):
        with tempfile.TemporaryDirectory() as directory:
            mdp = Path(directory) / "npt1.mdp"
            mdp.write_text(mdp_text().replace("ref_t = 310.15 310.15", "ref_t = 310 310"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "310.15"):
                md_runner.validate_mdp(mdp, "npt1", 200.0)

    def test_position_restraint_parser_checks_active_constants(self):
        with tempfile.TemporaryDirectory() as directory:
            topology = Path(directory) / "topol.top"
            topology.write_text(
                "[ position_restraints ]\n1 1 500 500 500\n2 1 100 100 100\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "500"):
                md_runner.validate_restraints(topology, 500.0, "npt1")


if __name__ == "__main__":
    unittest.main()
