#!/usr/bin/env python3
"""Validate the public Type 2B study inputs and write predictor and mapping files."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO, __version__ as biopython_version
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


DEFAULT_CONFIG = (
    Path(__file__).resolve().parents[2] / "protocols/type2b_aim_md_20261214/study.json"
)
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
MAPPING_FIELDS = (
    "pdb_id", "pdb_chain", "accession", "reference_position", "reference_aa",
    "region", "fasta_position", "template_aa", "label_asym_id", "label_seq_id",
    "pdb_seq_num", "coordinate_auth_seq_num", "insertion_code", "coordinate_status",
)
INTERFACE_FIELDS = (
    "vwf_precursor_position", "vwf_region", "vwf_pdb_residue",
    "gp1ba_precursor_position", "gp1ba_pdb_residue", "min_distance_nm",
)


def cif_rows(cif, category, *fields):
    return zip(*(cif[f"{category}.{field}"] for field in fields), strict=True)


def read_reference(path, accession, length):
    record = SeqIO.read(path, "fasta")
    sequence = str(record.seq).upper()
    if accession not in record.id.split("|") or len(sequence) != length:
        raise ValueError(f"{path}: expected {accession} with {length} residues")
    if set(sequence) - set(AMINO_ACIDS):
        raise ValueError(f"{path}: unrecognized amino acids")
    return sequence


def check_reference_sites(sequence, sites):
    for site in sites:
        aa, position = site[0], int(site[1:])
        if not 1 <= position <= len(sequence) or sequence[position - 1] != aa:
            raise ValueError(f"P04275 does not match expected reference residue {site}")


def build_variants(reference, start, stop, variants):
    wt = reference[start - 1:stop]
    sequences = {"WT": wt}
    for variant in variants:
        if variant == "WT":
            continue
        match = re.fullmatch(rf"([{AMINO_ACIDS}])(\d+)([{AMINO_ACIDS}])", variant)
        if not match:
            raise ValueError(f"Invalid substitution {variant}")
        native, position_text, mutant = match.groups()
        position = int(position_text)
        if not start <= position <= stop or native == mutant:
            raise ValueError(f"{variant}: expected a single substitution in {start}–{stop}")
        check_reference_sites(reference, [f"{native}{position}"])
        index = position - start
        sequences[variant] = wt[:index] + mutant + wt[index + 1:]
    return sequences


def map_template_chain(cif, pdb_id, chain, spec, reference, regions):
    accession = spec["accession"]
    start, stop = spec["reference_range"]
    sequences = cif_rows(cif, "_entity_poly", "pdbx_strand_id", "pdbx_seq_one_letter_code_can")
    (deposited,) = ("".join(seq.split()) for strands, seq in sequences if chain in strands.split(","))
    alignments = cif_rows(cif, "_struct_ref_seq", "pdbx_strand_id", "db_align_beg", "db_align_end")
    if (chain, str(start), str(stop)) not in alignments:
        raise ValueError(f"{pdb_id}/{chain}: unexpected deposited mapping")

    expected = reference[start - 1:stop]
    if len(deposited) != len(expected):
        raise ValueError(f"{pdb_id}/{chain}: deposited length differs from the reference span")
    differences = [
        f"{native}{position}{template}"
        for position, (native, template) in enumerate(zip(expected, deposited, strict=True), start)
        if native != template
    ]
    if differences != spec["substitutions_relative_to_reference"]:
        raise ValueError(f"{pdb_id}/{chain}: unexpected differences from {accession}: {differences}")

    scheme = {
        int(label_seq): (label_asym, pdb_num, auth_num, ins_code)
        for label_asym, label_seq, pdb_num, auth_num, author_chain, ins_code in cif_rows(
            cif, "_pdbx_poly_seq_scheme", "asym_id", "seq_id", "pdb_seq_num",
            "auth_seq_num", "pdb_strand_id", "pdb_ins_code",
        )
        if author_chain == chain
    }
    if set(scheme) != set(range(1, len(deposited) + 1)):
        raise ValueError(f"{pdb_id}/{chain}: unexpected polymer numbering")

    observed = {
        (asym, label_seq)
        for asym, label_seq, atom, model in cif_rows(
            cif, "_atom_site", "label_asym_id", "label_seq_id", "label_atom_id", "pdbx_PDB_model_num",
        )
        if atom == "CA" and model == "1"
    }

    if accession == "P04275":
        first = regions["NAIM"][0]
        positions = range(first, regions["CAIM"][1] + 1)
    else:
        first = start
        positions = range(start, stop + 1)

    mapping = []
    for position in positions:
        label_seq = position - start + 1
        row = {
            "pdb_id": pdb_id, "pdb_chain": chain, "accession": accession,
            "reference_position": position, "reference_aa": reference[position - 1],
            "region": next(
                (name for name, (lo, hi) in regions.items() if lo <= position <= hi),
                "GP1BA",
            ),
            "fasta_position": position - first + 1,
            "coordinate_status": "outside_template_construct",
        }
        if label_seq in scheme:
            label_asym, pdb_num, auth_num, ins_code = scheme[label_seq]
            row.update(
                template_aa=deposited[label_seq - 1], label_asym_id=label_asym,
                label_seq_id=label_seq, pdb_seq_num=pdb_num,
                coordinate_auth_seq_num="" if auth_num in {".", "?"} else auth_num,
                insertion_code="" if ins_code in {".", "?"} else ins_code,
                coordinate_status=(
                    "observed_ca" if (label_asym, str(label_seq)) in observed else "no_observed_ca"
                ),
            )
        mapping.append(row)
    return deposited, mapping


def interface_contacts(path, vwf_map, gp1ba_map, cutoff_nm):
    model = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        "1SQ0", path
    )[0]
    vwf = {row["label_seq_id"]: row for row in vwf_map if "label_seq_id" in row}
    gp1ba = {row["label_seq_id"]: row for row in gp1ba_map}
    vwf_chain = model[vwf[min(vwf)]["label_asym_id"]]
    receptor_chain = model[gp1ba[1]["label_asym_id"]]
    receptor_atoms = [
        atom for atom in receptor_chain.get_atoms()
        if atom.element not in {"H", "D"} and atom.parent.id[1] in gp1ba
    ]
    neighbors = NeighborSearch(receptor_atoms)
    minimum_distances = {}
    for atom in vwf_chain.get_atoms():
        vwf_residue = atom.parent.id[1]
        if atom.element in {"H", "D"} or vwf_residue not in vwf:
            continue
        for other in neighbors.search(atom.coord, cutoff_nm * 10):
            pair = (vwf_residue, other.parent.id[1])
            distance = float(atom - other) / 10
            minimum_distances[pair] = min(distance, minimum_distances.get(pair, distance))
    if not minimum_distances:
        raise ValueError("1SQ0: no interface pairs within the configured cutoff")
    return [
        {
            "vwf_precursor_position": vwf[a]["reference_position"],
            "vwf_region": vwf[a]["region"],
            "vwf_pdb_residue": vwf[a]["pdb_seq_num"],
            "gp1ba_precursor_position": gp1ba[b]["reference_position"],
            "gp1ba_pdb_residue": gp1ba[b]["pdb_seq_num"],
            "min_distance_nm": f"{distance:.6f}",
        }
        for (a, b), distance in sorted(minimum_distances.items())
    ]


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_prediction_inputs(out_dir, variants, receptor, seed):
    for system in ("A", "B"):
        (out_dir / "af2" / system).mkdir(parents=True)
        (out_dir / "af3" / system).mkdir(parents=True)
        for variant, vwf in variants.items():
            name = f"{variant}_{system}"
            chain_sequences = {"A": vwf}
            if system == "B":
                chain_sequences["B"] = receptor
            af2_fasta = f">{name}\n{':'.join(chain_sequences.values())}\n"
            (out_dir / "af2" / system / f"{variant}.fasta").write_text(af2_fasta, encoding="utf-8")
            af3_input = {
                "name": name,
                "modelSeeds": [seed],
                "sequences": [
                    {"protein": {"id": chain, "sequence": sequence}}
                    for chain, sequence in chain_sequences.items()
                ],
                "dialect": "alphafold3",
                "version": 1,
            }
            (out_dir / "af3" / system / f"{variant}.json").write_text(
                json.dumps(af3_input, indent=2) + "\n", encoding="utf-8"
            )


def prepare(config_path, raw_dir, out_dir):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    input_specs = config["reference_sequences"] | config["experimental_templates"]
    inputs = {name: raw_dir / spec["file"] for name, spec in input_specs.items()}
    provenance = {
        name: {"file": path.name, "url": input_specs[name]["url"],
               "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        for name, path in inputs.items()
    }
    references = {
        name: read_reference(inputs[name], name, spec["length"])
        for name, spec in config["reference_sequences"].items()
    }
    construct = config["vwf_construct"]
    regions = construct["regions"]
    check_reference_sites(
        references["P04275"],
        construct["smd_terminal_residues"]
        + construct["natural_disulfide"]
        + construct["glycosylation_sites"],
    )
    variants = build_variants(
        references["P04275"], regions["NAIM"][0], regions["CAIM"][1], config["variants"],
    )

    mappings = {}
    templates = {}
    for pdb_id, template in config["experimental_templates"].items():
        cif = MMCIF2Dict(inputs[pdb_id])
        if cif["_entry.id"] != [pdb_id]:
            raise ValueError(f"{inputs[pdb_id]}: expected mmCIF entry {pdb_id}")
        for chain, spec in template["chains"].items():
            templates[pdb_id, chain], mappings[pdb_id, chain] = map_template_chain(
                cif, pdb_id, chain, spec, references[spec["accession"]], regions,
            )

    contacts = interface_contacts(
        inputs["1SQ0"], mappings["1SQ0", "A"], mappings["1SQ0", "B"],
        config["analysis"]["interface_reference_cutoff_nm"],
    )
    if out_dir.exists():
        raise FileExistsError(f"{out_dir} already exists. Use a new output directory.")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".type2b-aim-", dir=out_dir.parent) as tmp_dir:
        staged = Path(tmp_dir) / "prepared"
        staged.mkdir()
        write_tsv(
            staged / "residue_mapping.tsv", MAPPING_FIELDS,
            (row for chain_rows in mappings.values() for row in chain_rows),
        )
        write_tsv(staged / "interface_1sq0.tsv", INTERFACE_FIELDS, contacts)
        write_prediction_inputs(
            staged, variants, templates["1SQ0", "B"], config["prediction"]["random_seed"],
        )
        manifest = {
            "study_id": config["study_id"],
            "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
            "biopython_version": biopython_version,
            "reference_files": provenance,
            "variant_count": len(variants),
            "vwf_length": len(variants["WT"]),
            "gp1ba_construct_length": len(templates["1SQ0", "B"]),
            "interface_residue_pairs": len(contacts),
        }
        (staged / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        staged.rename(out_dir)
    print(f"{out_dir}: {len(variants)} sequences for A and B, {len(contacts)} template interface pairs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    try:
        prepare(args.config, args.raw_dir, args.out_dir)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"Reference preparation failed: {exc}\n")


if __name__ == "__main__":
    main()
