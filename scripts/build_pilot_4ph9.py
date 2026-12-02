#!/usr/bin/env python3
"""Build the documented, NOT RUN Boltz-2 pilot from pinned 4PH9 sources.

No network, model installation, inference, coordinate optimisation or alignment.
Run with the existing reference-data environment (BioPython and RDKit).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
DESTINATION = Path("data/pilots/4ph9-boltz2/v0.4a")
SOURCE = Path("data/4ph9/0.2a/source")
EXPECTED_SOURCES = {
    "4PH9.cif": "07ed04f5f0fb7248131c2158deb53afdbc091d7ed9db9ba696b858b35be48d34",
    "Q05769.fasta": "a561aa47fb9fd0d6f25b4e76bdf0f8ffd39e52088e4ac8bdea63cfa50a4170db",
    "IBP.cif": "dcf9fa8c27bbbd901c92ae4f1208d3f4a19d72bf6cf14591daf39e5dc42abdef",
    "HEM.cif": "80f4134bdc5b18dff8c31477ad8aabad7553a84fa4a5a1960677c733939d1429",
}
BOLTZ_COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
PILOT_ID = "cox-pilot-4ph9-boltz2-0.4a"
SMILES = "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1"


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def json_bytes(value: object) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n").encode()


def rows(cif: dict, prefix: str) -> list[dict]:
    keys = [key for key in cif if key.startswith(prefix)]
    return [dict(zip((key[len(prefix):] for key in keys), values))
            for values in zip(*(cif[key] for key in keys), strict=True)]


def build_payloads(root: Path = ROOT) -> dict[str, bytes]:
    sources = []
    for name, expected in EXPECTED_SOURCES.items():
        path = root / SOURCE / name
        content = path.read_bytes()
        if sha256(content) != expected:
            raise ValueError(f"Pinned source hash mismatch: {path}")
        sources.append({"path": str(SOURCE / name), "sha256": expected, "bytes": len(content)})

    cif = MMCIF2Dict(str(root / SOURCE / "4PH9.cif"))
    ibp = MMCIF2Dict(str(root / SOURCE / "IBP.cif"))
    hem = MMCIF2Dict(str(root / SOURCE / "HEM.cif"))
    seqs = rows(cif, "_entity_poly.")
    entity = next(row for row in seqs if row["entity_id"] == "1")
    sequence = "".join(entity["pdbx_seq_one_letter_code_can"].split())
    canonical = "".join(line.strip() for line in (root / SOURCE / "Q05769.fasta").read_text().splitlines() if not line.startswith(">"))
    if len(sequence) != 551 or sequence[:2] != "HH" or sequence[2:] != canonical[19:568]:
        raise ValueError("4PH9 construct is not HH + Q05769 positions 20–568")
    tag_rows = [r for r in rows(cif, "_struct_ref_seq_dif.") if r["pdbx_pdb_strand_id"] == "A"]
    if {(r["seq_num"], r["details"], r["mon_id"]) for r in tag_rows} != {("1", "expression tag", "HIS"), ("2", "expression tag", "HIS")}:
        raise ValueError("Original expression-tag annotations differ")

    mol = Chem.MolFromSmiles(SMILES)
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    if len(centres) != 1 or centres[0][1] != "S" or Chem.GetFormalCharge(mol) != -1 or mol.GetNumHeavyAtoms() != 15:
        raise ValueError("Pilot ligand must be explicit S-ibuprofen carboxylate")
    ccd_smiles = next(r["descriptor"] for r in rows(ibp, "_pdbx_chem_comp_descriptor.")
                      if r["type"] == "SMILES_CANONICAL" and r["program"] == "OpenEye OEToolkits")
    neutral = Chem.RWMol(mol)
    for atom in neutral.GetAtoms():
        if atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == -1:
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)
    Chem.SanitizeMol(neutral)
    if Chem.MolToSmiles(neutral) != Chem.MolToSmiles(Chem.MolFromSmiles(ccd_smiles)):
        raise ValueError("Ligand identity/stereochemistry disagrees with CCD IBP")
    if hem["_chem_comp.id"] != ["HEM"] or hem["_chem_comp.pdbx_formal_charge"] != ["?"]:
        raise ValueError("Unexpected HEM identity/charge source")

    atoms = rows(cif, "_atom_site.")
    ca = {int(r["label_seq_id"]): r for r in atoms if r["label_asym_id"] == "A" and r["label_atom_id"] == "CA" and r["label_alt_id"] in (".", "A")}
    if sorted(ca) != list(range(1, 552)):
        raise ValueError("Reference must contain one Cα per construct position")
    mapping = []
    for r in rows(cif, "_pdbx_poly_seq_scheme."):
        if r["asym_id"] != "A":
            continue
        position = int(r["seq_id"])
        a = ca[position]
        mapping.append({
            "input_chain": "A", "input_position": position,
            "amino_acid": sequence[position - 1], "residue_name": r["mon_id"],
            "reference_label_asym_id": "A", "reference_label_seq_id": position,
            "reference_auth_asym_id": a["auth_asym_id"], "reference_auth_seq_id": a["auth_seq_id"],
            "reference_poly_scheme_auth_seq_num": r["auth_seq_num"],
            "reference_ca_atom_site_id": a["id"],
            "mouse_uniprot_position": None if position <= 2 else position + 17,
            "is_expression_tag": position <= 2,
        })

    def point(a):
        return {"atom_site_id": a["id"], "atom_name": a["label_atom_id"],
                "element": a["type_symbol"], "xyz_angstrom": [float(a[k]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")]}

    ligand_atoms = [a for a in atoms if a["label_asym_id"] == "F" and a["label_comp_id"] == "IBP"]
    heme_atoms = [a for a in atoms if a["label_asym_id"] == "G" and a["label_comp_id"] == "HEM"]
    if len(ligand_atoms) != 15 or len(heme_atoms) != 43:
        raise ValueError("Unexpected reference ligand/cofactor selection")
    comparison = {
        "status": "planned_not_performed", "purpose": "retrospective teaching/plausibility comparison, not an independent benchmark",
        "reference_dataset": "cox-reference-4ph9-0.2a", "reference_frame": "4ph9:deposited",
        "fit": {
            "method": "proper rigid least-squares Kabsch rotation; determinant +1; no scaling or reflection",
            "selection": "one Cα per natural residue; exclude the two expression-tag residues",
            "input_chain": "A", "input_positions": list(range(3, 552)), "atom_count": 549,
            "reference_points": [dict(input_position=i, **point(ca[i])) for i in range(3, 552)],
            "ligand_in_fit": False,
            "transform_application": "Apply the SAME protein-derived rotation/translation to every predicted atom, including ibuprofen and heme. Never fit the ligand separately for the reported pose RMSD.",
        },
        "ligand_reference": {"label_asym_id": "F", "auth_asym_id": "A", "auth_seq_id": "601", "ccd": "IBP", "heavy_atom_count": 15, "points": [point(a) for a in ligand_atoms]},
        "ligand_mapping_policy": "Establish atom correspondence from the processed/output chemical graph; respect S chirality and enumerate chemically equivalent atom mappings. Do not equate original CCD O1/O2 labels with generated SMILES atom names.",
        "missing_atom_policy": "Stop comparison if any specified fit or ligand heavy atom is missing or ambiguous; never silently change the selection.",
        "metrics": {"protein_ca_rmsd_angstrom": None, "ligand_pose_rmsd_angstrom": None, "prediction_confidence": None},
    }
    input_document = {"version": 1, "sequences": [
        {"protein": {"id": "A", "sequence": sequence}},
        {"ligand": {"id": "L", "smiles": SMILES}},
        {"ligand": {"id": "H", "ccd": "HEM"}},
    ]}
    cli = ["boltz", "predict", "input.yaml", "--out_dir", "run", "--model", "boltz2", "--accelerator", "gpu", "--devices", "1", "--seed", "20261202", "--recycling_steps", "3", "--sampling_steps", "200", "--diffusion_samples", "1", "--max_parallel_samples", "1", "--output_format", "mmcif", "--num_workers", "0", "--preprocessing-threads", "1", "--use_msa_server", "--msa_server_url", "https://api.colabfold.com", "--msa_pairing_strategy", "greedy", "--write_full_pae", "--write_full_pde", "--cache", "cache"]
    plan = {
        "status": "not_run", "pilot_id": PILOT_ID,
        "software": {"repository": "https://github.com/jwohlwend/boltz", "commit": BOLTZ_COMMIT, "package_version": "2.2.1", "python_constraint": ">=3.10,<3.13", "environment": "separate GPU environment; do not modify the reference-data environment"},
        "command_argv": cli, "command_working_directory": "directory containing input.yaml",
        "output_precondition": "Use a fresh run directory. Existing preprocessed data or predictions must not be silently reused as a new calculation.",
        "input_format": "JSON representation of valid YAML; official Boltz yaml.safe_load accepts this subset",
        "parameters": {"seed": 20261202, "recycling_steps": 3, "sampling_steps": 200, "diffusion_samples": 1, "max_parallel_samples": 1, "use_potentials": False, "templates": False, "target_pocket_or_contact_constraints": False, "affinity": False},
        "msa": {"strategy": "generate with the documented MSA server for the first run; retain and SHA-256 hash actual raw and processed MSA files; frozen MSA required for a controlled rerun", "single_sequence_mode": False, "server": "https://api.colabfold.com", "retrieved_msa_files": [], "status": "not_acquired", "rerun_change": "Add msa: <archived local A3M path> to the protein input, omit --use_msa_server, and archive this derived input and command separately."},
        "checkpoint": {"expected_model": "boltz2_conf.ckpt", "actual_sha256": None, "status": "not_acquired"},
        "processed_chemistry": {"actual_molecule_cache_sha256": None, "status": "not_acquired", "requirement": "Retain the actual Boltz molecule/CCD cache and processed ligand representation; hash a sorted inventory of relative paths and SHA-256 file hashes for a cache directory. The requested HEM code alone does not establish cache chemistry identity."},
        "output_expectations": ["original unaligned model_0.cif", "confidence JSON", "pLDDT NPZ", "full PAE NPZ", "full PDE NPZ", "raw and processed MSAs", "processed inputs/molecule data", "stdout/stderr and full command", "runtime/package/GPU inventory", "checkpoint and cache hashes"],
        "evaluation": "comparison.json is evaluation-only and is never passed to boltz predict; no reference coordinates or pocket labels occur in input.yaml",
    }
    record = {
        "schema": "cox-boltz-run-record", "schema_version": 1, "pilot_id": PILOT_ID, "status": "not_run",
        "started_at": None, "finished_at": None, "exit_code": None,
        "actual_runtime": {"python": None, "boltz_version": None, "boltz_commit": None, "torch": None, "cuda": None, "rdkit": None, "gpu": None, "package_inventory_file": None},
        "actual_command_argv": None, "input_yaml_sha256": None, "checkpoint_sha256": None, "molecule_cache_sha256": None,
        "msa_files": [], "original_output_files": [], "log_files": [],
        "alignment_transform": None, "scientific_validation": "not_started",
        "instruction": "Copy this template when a real run begins. Fill from the actual execution and hash archived bytes. This template is not proof of a calculation and V0.4a does not accept or publish prediction results.",
    }
    files = {
        "input.yaml": json_bytes(input_document),
        "protein.fasta": (">COX_LAB_4PH9_A_construct|Mus_musculus|HH+Q05769:20-568|551aa\n" + "\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + "\n").encode(),
        "residue-map.json": json_bytes({"pilot_id": PILOT_ID, "residues": mapping}),
        "comparison.json": json_bytes(comparison),
        "run-plan.json": json_bytes(plan),
        "run-record.template.json": json_bytes(record),
    }
    manifest = {
        "schema": "cox-boltz-pilot-input", "schema_version": "0.4a", "pilot_id": PILOT_ID,
        "status": "not_run", "contains_prediction": False,
        "species": {"scientific_name": "Mus musculus", "uniprot": "Q05769"},
        "system": {"protein_chains": 1, "residues": 551, "expression_tag_residues": 2, "natural_residues": 549, "reference": "4PH9/A", "ligand": {"name": "S-ibuprofen carboxylate", "smiles": SMILES, "cip": "S", "formal_charge": -1, "heavy_atoms": 15, "protonation_status": "explicit modelling assumption, not experimentally inferred from 4PH9"}, "cofactor": {"ccd": "HEM", "requested_count": 1, "source_ccd_formal_charge": None, "iron_oxidation_state": None}},
        "omitted_components": ["partner protein subunit", "second ibuprofen", "second heme", "waters", "glycans", "other crystallographic components"],
        "source_files": sources,
        "generated_files": [{"path": name, "bytes": len(content), "sha256": sha256(content)} for name, content in sorted(files.items())],
        "method_limits": ["Monomer simplification cannot describe dimer communication/allostery.", "No predicted pose, confidence, affinity or inhibition value exists yet.", "A small protein RMSD does not establish a correct ligand pose.", "4PH9 existed before Boltz-2 was released and may have been represented in training; exact training membership is unknown. This is a retrospective teaching/plausibility example, not an independent benchmark.", "Pinned code and seed do not guarantee bitwise-identical GPU outputs across environments."],
        "upstream_sources": [{"url": f"https://github.com/jwohlwend/boltz/blob/{BOLTZ_COMMIT}/{path}", "role": role} for path, role in [("docs/prediction.md", "input/output schema and MSA options"), ("src/boltz/main.py", "actual CLI/model/seed defaults"), ("pyproject.toml", "package and Python/dependency constraints")]],
    }
    files["pilot-manifest.json"] = json_bytes(manifest)
    return files


def build(root: Path = ROOT, output: Path | None = None, check: bool = False) -> dict:
    output = output or root / DESTINATION
    payloads = build_payloads(root)  # all checks happen before writes
    mismatches = [name for name, data in payloads.items() if not (output / name).is_file() or (output / name).read_bytes() != data]
    if check:
        if mismatches:
            raise ValueError("Generated pilot differs: " + ", ".join(mismatches))
    else:
        output.mkdir(parents=True, exist_ok=True)
        for name, data in payloads.items():
            (output / name).write_bytes(data)
    return {"status": "not_run", "input_files": len(payloads), "byte_identical": check, "output": str(output)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare all generated bytes without writing")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(output=args.output, check=args.check), indent=2))


if __name__ == "__main__":
    main()
