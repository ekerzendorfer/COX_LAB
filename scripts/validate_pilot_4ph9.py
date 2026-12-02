#!/usr/bin/env python3
"""Validate pilot inputs against original sources; never accepts a computed result.

This independent check does not import the builder. --runtime only inspects the
installed environment; it does not install, download, call an MSA service or run
inference. A valid input package is not evidence that a prediction was executed.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import shutil
import sys

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
PACKAGE = Path("data/pilots/4ph9-boltz2/v0.4a")
SOURCE = Path("data/4ph9/0.2a/source")
PINNED = {
    "4PH9.cif": "07ed04f5f0fb7248131c2158deb53afdbc091d7ed9db9ba696b858b35be48d34",
    "Q05769.fasta": "a561aa47fb9fd0d6f25b4e76bdf0f8ffd39e52088e4ac8bdea63cfa50a4170db",
    "IBP.cif": "dcf9fa8c27bbbd901c92ae4f1208d3f4a19d72bf6cf14591daf39e5dc42abdef",
    "HEM.cif": "80f4134bdc5b18dff8c31477ad8aabad7553a84fa4a5a1960677c733939d1429",
}
FILES = {"input.yaml", "protein.fasta", "residue-map.json", "comparison.json", "run-plan.json", "run-record.template.json"}
COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def source_ligand_cip(cif: dict, ccd: dict) -> list[str]:
    """Independent 3D chirality assignment using original mmCIF + CCD bonds."""
    indices = [i for i, element in enumerate(ccd["_chem_comp_atom.type_symbol"]) if element != "H"]
    mol = Chem.RWMol()
    lookup = {}
    for i in indices:
        atom = Chem.Atom(ccd["_chem_comp_atom.type_symbol"][i])
        charge = ccd["_chem_comp_atom.charge"][i]
        require(charge not in ("?", "."), "IBP CCD atom charge unavailable")
        atom.SetFormalCharge(int(charge))
        lookup[ccd["_chem_comp_atom.atom_id"][i]] = mol.AddAtom(atom)
    bond_types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}
    for a, b, order in zip(ccd["_chem_comp_bond.atom_id_1"], ccd["_chem_comp_bond.atom_id_2"], ccd["_chem_comp_bond.value_order"], strict=True):
        if a in lookup and b in lookup:
            mol.AddBond(lookup[a], lookup[b], bond_types[order])
    Chem.SanitizeMol(mol)
    conformer = Chem.Conformer(len(lookup))
    conformer.Set3D(True)
    seen = set()
    for i, chain in enumerate(cif["_atom_site.label_asym_id"]):
        if chain == "F":
            name = cif["_atom_site.label_atom_id"][i]
            require(name in lookup and name not in seen, "IBP atom identity ambiguous")
            conformer.SetAtomPosition(lookup[name], tuple(float(cif[key][i]) for key in ("_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z")))
            seen.add(name)
    require(len(seen) == 15, "Original IBP heavy atom set incomplete")
    mol.AddConformer(conformer)
    Chem.AssignAtomChiralTagsFromStructure(mol, confId=0, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return [cip for _, cip in Chem.FindMolChiralCenters(mol, includeUnassigned=True)]


def runtime_inspection() -> dict:
    packages = {}
    for name in ("boltz", "torch", "rdkit", "numpy", "biopython"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    boltz_commit = None
    if packages["boltz"]:
        distribution = importlib.metadata.distribution("boltz")
        raw = distribution.read_text("direct_url.json")
        if raw:
            boltz_commit = json.loads(raw).get("vcs_info", {}).get("commit_id")
    cuda_available = False
    if importlib.util.find_spec("torch") is not None:
        import torch
        cuda_available = bool(torch.cuda.is_available())
    return {
        "checked": True, "python": sys.version.split()[0], "packages": packages,
        "boltz_commit": boltz_commit, "nvidia_smi_available": shutil.which("nvidia-smi") is not None,
        "cuda_available": cuda_available,
        "environment_ready": packages["boltz"] == "2.2.1" and boltz_commit == COMMIT and cuda_available and (3, 10) <= sys.version_info[:2] < (3, 13),
    }


def validate(root: Path = ROOT, package: Path | None = None, inspect_runtime: bool = False) -> dict:
    package = package or root / PACKAGE
    for name, expected in PINNED.items():
        require(digest(root / SOURCE / name) == expected, "Original source hash mismatch: " + name)
    manifest = load(package / "pilot-manifest.json")
    require(manifest.get("schema") == "cox-boltz-pilot-input" and manifest.get("schema_version") == "0.4a", "Unsupported pilot manifest")
    require(manifest.get("status") == "not_run" and manifest.get("contains_prediction") is False, "Pilot must remain not_run; this validator cannot accept results")
    entries = manifest.get("generated_files", [])
    require(len(entries) == len(FILES) and {e["path"] for e in entries} == FILES, "Unexpected or duplicated generated-file entry")
    for e in entries:
        p = package / e["path"]
        require(p.stat().st_size == e["bytes"] and digest(p) == e["sha256"], "Generated-file hash mismatch: " + e["path"])
    require({e["path"]: e["sha256"] for e in manifest["source_files"]} == {str(SOURCE / name): value for name, value in PINNED.items()}, "Manifest source identities differ from pinned originals")

    cif = MMCIF2Dict(str(root / SOURCE / "4PH9.cif"))
    ccd = MMCIF2Dict(str(root / SOURCE / "IBP.cif"))
    hem = MMCIF2Dict(str(root / SOURCE / "HEM.cif"))
    input_doc = load(package / "input.yaml")  # JSON is a strict, unambiguous YAML subset
    require(set(input_doc) == {"version", "sequences"} and type(input_doc["version"]) is int and input_doc["version"] == 1, "No properties, templates or constraints permitted")
    seqs = input_doc["sequences"]
    require(len(seqs) == 3 and set(seqs[0]) == {"protein"} and set(seqs[1]) == {"ligand"} and set(seqs[2]) == {"ligand"}, "Expected exactly one protein, one drug and one heme")
    protein, drug, cofactor = seqs[0]["protein"], seqs[1]["ligand"], seqs[2]["ligand"]
    require(set(protein) == {"id", "sequence"} and protein["id"] == "A", "Initial MSA-server input must contain only protein id and sequence")
    require(set(drug) == {"id", "smiles"} and drug["id"] == "L", "Unexpected drug input")
    require(cofactor == {"id": "H", "ccd": "HEM"}, "Exactly one CCD HEM cofactor is required")
    entity_index = cif["_entity_poly.entity_id"].index("1")
    original_sequence = "".join(cif["_entity_poly.pdbx_seq_one_letter_code_can"][entity_index].split())
    mouse = str(SeqIO.read(root / SOURCE / "Q05769.fasta", "fasta").seq)
    fasta = str(SeqIO.read(package / "protein.fasta", "fasta").seq)
    require(protein["sequence"] == original_sequence == fasta, "Input/FASTA does not match the original experimental construct")
    require(len(original_sequence) == 551 and original_sequence[:2] == "HH" and original_sequence[2:] == mouse[19:568], "Construct is not two His tag residues plus Q05769 positions 20–568")
    require(source_ligand_cip(cif, ccd) == ["S"], "Original ligand geometry is not the expected S reference")
    molecule = Chem.MolFromSmiles(drug["smiles"])
    require(molecule is not None, "Invalid ligand SMILES")
    require([cip for _, cip in Chem.FindMolChiralCenters(molecule, includeUnassigned=True)] == ["S"], "Pilot ligand stereochemistry must be explicit S")
    require(Chem.GetFormalCharge(molecule) == -1 and molecule.GetNumHeavyAtoms() == 15, "Expected the declared carboxylate charge and 15 heavy atoms")
    require(manifest["species"] == {"scientific_name": "Mus musculus", "uniprot": "Q05769"}, "Species must match the mouse source")
    system = manifest["system"]
    require(system["protein_chains"] == 1 and system["residues"] == 551 and system["expression_tag_residues"] == 2 and system["natural_residues"] == 549 and system["reference"] == "4PH9/A", "System counts must match the original construct")
    require(system["ligand"]["smiles"] == drug["smiles"] and system["ligand"]["cip"] == "S" and system["ligand"]["formal_charge"] == -1 and system["ligand"]["heavy_atoms"] == 15, "Ligand summary must match verified input chemistry")
    neutral = Chem.RWMol(molecule)
    for atom in neutral.GetAtoms():
        if atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == -1:
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)
    Chem.SanitizeMol(neutral)
    descriptors = list(zip(ccd["_pdbx_chem_comp_descriptor.type"], ccd["_pdbx_chem_comp_descriptor.program"], ccd["_pdbx_chem_comp_descriptor.descriptor"], strict=True))
    original_smiles = next(s for t, p, s in descriptors if t == "SMILES_CANONICAL" and p == "OpenEye OEToolkits")
    require(Chem.MolToSmiles(neutral) == Chem.MolToSmiles(Chem.MolFromSmiles(original_smiles)), "Ligand graph differs from original CCD IBP beyond declared protonation")
    require(hem["_chem_comp.id"] == ["HEM"] and hem["_chem_comp.pdbx_formal_charge"] == ["?"], "Unexpected HEM identity/charge source")
    require(system["cofactor"]["ccd"] == "HEM" and system["cofactor"]["requested_count"] == 1, "Cofactor summary differs from the HEM input")
    require(system["cofactor"]["iron_oxidation_state"] is None and system["cofactor"]["source_ccd_formal_charge"] is None, "Do not infer heme/iron charge from an unknown source field")

    atom_count = len(cif["_atom_site.id"])
    ca = {}
    for i in range(atom_count):
        if cif["_atom_site.label_asym_id"][i] == "A" and cif["_atom_site.label_atom_id"][i] == "CA" and cif["_atom_site.label_alt_id"][i] in (".", "A"):
            pos = int(cif["_atom_site.label_seq_id"][i])
            require(pos not in ca, "Ambiguous reference Cα selection")
            ca[pos] = i
    mapping = load(package / "residue-map.json")["residues"]
    require(len(mapping) == 551 and [r["input_position"] for r in mapping] == list(range(1, 552)), "Residue map must cover all 551 input positions once")
    poly_scheme = {int(pos): auth for asym, pos, auth in zip(cif["_pdbx_poly_seq_scheme.asym_id"], cif["_pdbx_poly_seq_scheme.seq_id"], cif["_pdbx_poly_seq_scheme.auth_seq_num"], strict=True) if asym == "A"}
    for r in mapping:
        pos = r["input_position"]
        i = ca[pos]
        require(r["input_chain"] == "A" and r["amino_acid"] == original_sequence[pos - 1] and r["residue_name"] == cif["_atom_site.label_comp_id"][i], "Residue map identity differs from original atoms")
        require(r["reference_auth_seq_id"] == cif["_atom_site.auth_seq_id"][i] and r["reference_ca_atom_site_id"] == cif["_atom_site.id"][i] and r["reference_label_seq_id"] == pos, "Residue/atom numbering differs from original mmCIF")
        require(r["reference_label_asym_id"] == "A" and r["reference_auth_asym_id"] == cif["_atom_site.auth_asym_id"][i] and r["reference_poly_scheme_auth_seq_num"] == poly_scheme[pos], "Residue chain/polymer-scheme mapping differs from original mmCIF")
        require(r["is_expression_tag"] == (pos <= 2) and r["mouse_uniprot_position"] == (None if pos <= 2 else pos + 17), "Wrong natural/tag residue mapping")
    comparison = load(package / "comparison.json")
    fit = comparison["fit"]
    require(comparison["status"] == "planned_not_performed" and all(value is None for value in comparison["metrics"].values()), "No comparison metric is available before a real run")
    require(fit["input_chain"] == "A" and fit["input_positions"] == list(range(3, 552)) and fit["atom_count"] == 549 and fit["ligand_in_fit"] is False, "Fit selection must be the same 549 protein Cα atoms, never ligand atoms")
    points = fit["reference_points"]
    require(len(points) == 549, "Incomplete fit reference")
    for pos, point in zip(range(3, 552), points, strict=True):
        i = ca[pos]
        expected_xyz = [float(cif[key][i]) for key in ("_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z")]
        require(point["input_position"] == pos and point["atom_site_id"] == cif["_atom_site.id"][i] and point["atom_name"] == "CA" and point["element"] == "C" and point["xyz_angstrom"] == expected_xyz, "Fit points must be unchanged original protein atoms")
    ligand_indices = [i for i in range(atom_count) if cif["_atom_site.label_asym_id"][i] == "F"]
    ligand_points = comparison["ligand_reference"]["points"]
    require(len(ligand_indices) == len(ligand_points) == 15, "Wrong ligand reference size")
    for i, point in zip(ligand_indices, ligand_points, strict=True):
        require(point["atom_site_id"] == cif["_atom_site.id"][i] and point["atom_name"] == cif["_atom_site.label_atom_id"][i] and point["xyz_angstrom"] == [float(cif[key][i]) for key in ("_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z")], "Ligand reference coordinates or identities changed")

    plan = load(package / "run-plan.json")
    require(plan["status"] == "not_run" and plan["software"]["commit"] == COMMIT and plan["software"]["package_version"] == "2.2.1", "Wrong run status or software pin")
    expected_argv = ["boltz", "predict", "input.yaml", "--out_dir", "run", "--model", "boltz2", "--accelerator", "gpu", "--devices", "1", "--seed", "20261202", "--recycling_steps", "3", "--sampling_steps", "200", "--diffusion_samples", "1", "--max_parallel_samples", "1", "--output_format", "mmcif", "--num_workers", "0", "--preprocessing-threads", "1", "--use_msa_server", "--msa_server_url", "https://api.colabfold.com", "--msa_pairing_strategy", "greedy", "--write_full_pae", "--write_full_pde", "--cache", "cache"]
    require(plan["command_argv"] == expected_argv, "Run command differs from the predeclared pilot")
    require(plan["parameters"] == {"seed": 20261202, "recycling_steps": 3, "sampling_steps": 200, "diffusion_samples": 1, "max_parallel_samples": 1, "use_potentials": False, "templates": False, "target_pocket_or_contact_constraints": False, "affinity": False}, "Run parameter summary differs from the planned command")
    require(plan["msa"]["status"] == "not_acquired" and plan["msa"]["single_sequence_mode"] is False and plan["msa"]["retrieved_msa_files"] == [], "Do not assert an acquired MSA before execution")
    require(plan["checkpoint"]["actual_sha256"] is None and plan["checkpoint"]["status"] == "not_acquired", "Checkpoint identity is still pending")
    require(plan["processed_chemistry"]["actual_molecule_cache_sha256"] is None and plan["processed_chemistry"]["status"] == "not_acquired", "Actual Boltz molecule-cache chemistry is still pending")
    record = load(package / "run-record.template.json")
    require(record["status"] == "not_run" and record["started_at"] is None and record["finished_at"] is None and record["exit_code"] is None and record["original_output_files"] == [] and record["alignment_transform"] is None, "Run template cannot be passed off as executed data")
    require(all(v is None for v in record["actual_runtime"].values()) and record["actual_command_argv"] is None and record["input_yaml_sha256"] is None and record["checkpoint_sha256"] is None and record["molecule_cache_sha256"] is None and record["msa_files"] == [] and record["log_files"] == [] and record["scientific_validation"] == "not_started", "Run template must not invent execution metadata")
    runtime = runtime_inspection() if inspect_runtime else {"checked": False, "environment_ready": None}
    blockers = ["Actual MSA has not been generated, archived and hashed.", "Actual checkpoint and molecule-cache identities have not been archived and hashed.", "No Boltz parser/inference preflight has run in the intended GPU environment."]
    if runtime["checked"] and not runtime["environment_ready"]:
        blockers.append("This environment lacks the pinned Boltz/CUDA runtime required for the planned calculation.")
    return {"pilot_id": manifest["pilot_id"], "input_ready": True, "runnable": False, "result_ready": False, "status": "not_run", "checked": ["pinned original source bytes", "551-aa original construct and natural mouse sequence", "original ligand 3D S configuration", "explicit S carboxylate graph/charge", "549 original protein-only fit points", "no reference coordinates/templates/constraints in inference input", "fixed command and honest missing-run state"], "runtime": runtime, "blockers": blockers}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path)
    parser.add_argument("--runtime", action="store_true", help="Inspect installed packages and CUDA availability only")
    parser.add_argument("--require-runnable", action="store_true", help="Exit 2 while execution prerequisites are outstanding")
    args = parser.parse_args()
    try:
        result = validate(package=args.package, inspect_runtime=args.runtime)
    except (ValueError, KeyError, OSError, TypeError) as error:
        print(json.dumps({"input_ready": False, "runnable": False, "result_ready": False, "error": str(error)}, ensure_ascii=False, indent=2))
        raise SystemExit(1) from error
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.require_runnable and not result["runnable"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
