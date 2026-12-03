#!/usr/bin/env python3
"""Reproduce the fixed 2026-12-03 mouse COX-2 / celecoxib comparison.

No returned pickle is opened. Original coordinates are neither optimized nor
ligand-fitted. Protein sequence correspondence determines one proper rigid
transformation per experimental chain. Chain A is the declared main reference;
all four deposited copies are reported, without selecting the best one.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase

from check_matrix_pose import check_pose
from validate_matrix_run import validate
from review_pilot_20261202 import (
    sha, cif_atoms, xyz, load_safe_arrays, one_sdf, stereo_from_xyz,
    mappings_with_resonance, pose_rmsd, contacts_and_clashes,
)
from review_pilot_20261203 import plane_metrics


RUN_ID = "20261203T091200Z-4c7eb3dd"
PREDICTION_SHA256 = "dee529a6c622916a5894c183fc879e761ab0690a38762ce566c8ba8f15bab2ce"
REFERENCE_SHA256 = "6e47073d8cc0fd0478265f4136d6310c1ed560ecc11d2117129c58ec6c5a7b30"
ARCHIVE_SHA256 = "078bdc9652dc3268f8082c329cbe3cc1ae5bb713e3c22e95435d6285efca78a4"


def reference_data(path):
    raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != REFERENCE_SHA256:
        raise ValueError("Fixed 3LN1 reference bytes differ")
    data = MMCIF2Dict(io.StringIO(raw.decode("utf-8")))
    keys = [key for key in data if key.startswith("_atom_site.")]
    atoms = [{key.split(".", 1)[1]: data[key][i] for key in keys}
             for i in range(len(data[keys[0]]))]
    if any(a["pdbx_PDB_model_num"] != "1" or a["label_alt_id"] != "." for a in atoms):
        raise ValueError("Unexpected models/alternate locations in fixed reference")
    return data, atoms


def ccd_heavy_graph(path):
    data = MMCIF2Dict(str(path))
    builder, names = Chem.RWMol(), {}
    for name, element, charge in zip(data["_chem_comp_atom.atom_id"],
                                     data["_chem_comp_atom.type_symbol"],
                                     data["_chem_comp_atom.charge"], strict=True):
        if element == "H":
            continue
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        names[name] = builder.AddAtom(atom)
    orders = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
              "TRIP": Chem.BondType.TRIPLE}
    for first, second, order in zip(data["_chem_comp_bond.atom_id_1"],
                                    data["_chem_comp_bond.atom_id_2"],
                                    data["_chem_comp_bond.value_order"], strict=True):
        if first in names and second in names:
            builder.AddBond(names[first], names[second], orders[order])
    graph = builder.GetMol()
    Chem.SanitizeMol(graph)
    if (graph.GetNumAtoms(), graph.GetNumBonds(), Chem.GetFormalCharge(graph)) != (26, 28, 0):
        raise ValueError("Unexpected CEL CCD heavy-atom graph")
    return graph, list(names)


def fit_protein(predicted, reference, positions):
    pred = {int(a["label_seq_id"]): a for a in predicted if a["label_atom_id"] == "CA"}
    ref = {int(a["label_seq_id"]): a for a in reference if a["label_atom_id"] == "CA"}
    correspondence = []
    for pos in positions:
        p, r = pred[pos], ref[pos]
        if p["label_comp_id"] != r["label_comp_id"] or int(r["auth_seq_id"]) != pos + 17:
            raise ValueError("Sequence-based C-alpha correspondence differs")
        correspondence.append({"input_position": pos, "reference_label_seq_id": pos,
                               "uniprot_position": pos + 17, "residue_name": p["label_comp_id"],
                               "prediction_atom_site_id": p["id"],
                               "reference_atom_site_id": r["id"],
                               "reference_auth_seq_id": r["auth_seq_id"]})
    x = np.array([xyz(pred[pos]) for pos in positions])
    y = np.array([xyz(ref[pos]) for pos in positions])
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    if abs(np.linalg.det(rotation) - 1) > 1e-10:
        raise ValueError("Improper protein transformation")
    return rotation, translation, {
        "atom_count": len(positions), "correspondence": correspondence,
        "rmsd_angstrom": pose_rmsd(x @ rotation + translation, y),
        "rotation": rotation.tolist(), "translation_angstrom": translation.tolist(),
        "rotation_determinant": float(np.linalg.det(rotation)),
        "formula": "aligned_xyz = original_xyz @ rotation + translation",
        "same_transform_applied_to_all_prediction_atoms": True,
        "ligand_refit": False, "outlier_rejection": False,
    }


def review(run_dir, repository, reference_cif, output_dir):
    if output_dir.resolve().is_relative_to(run_dir.resolve()):
        raise ValueError("Review output must remain outside original run directory")
    manifest = json.loads((run_dir / "run-manifest.json").read_text())
    if manifest.get("run_id") != RUN_ID or manifest.get("system") != "cox2-celecoxib":
        raise ValueError("Wrong run for fixed-case reproducer")
    technical = validate(run_dir, "cox2-celecoxib")
    geometry = check_pose(run_dir, "cox2-celecoxib")
    if not technical["technical_success"] or not geometry["basic_pose_checks_passed"]:
        raise ValueError("Technical or basic geometry checks failed")
    prediction_dir = run_dir / "run/boltz_results_input/predictions/input"
    prediction_cif = prediction_dir / "input_model_0.cif"
    if sha(prediction_cif) != PREDICTION_SHA256:
        raise ValueError("Original prediction bytes differ")
    predicted = cif_atoms(prediction_cif)
    ref_data, reference = reference_data(reference_cif)
    protein = [a for a in predicted if a["label_asym_id"] == "A"]
    ligand_by_name = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "L"}
    ligand_names = geometry["mapping"]["atom_names_in_graph_order"]
    ligand_atoms = [ligand_by_name[name] for name in ligand_names]
    ligand_xyz = np.array([xyz(a) for a in ligand_atoms])
    input_graph = one_sdf(run_dir / "chemistry/parsed-LIG1.sdf")
    graph = stereo_from_xyz(input_graph, ligand_xyz)
    ccd_path = repository / "data/matrix/v0.5a/source/CEL.cif"
    reference_graph, reference_names = ccd_heavy_graph(ccd_path)
    mappings, resonance_count = mappings_with_resonance(reference_graph, graph, True)
    if len(mappings) != 48 or Chem.FindMolChiralCenters(graph, includeUnassigned=True):
        raise ValueError("Expected achiral CEL graph with 48 chemically valid symmetries")

    # Exact natural-sequence match establishes correspondence before looking at
    # coordinates. The two HH expression-tag residues have no natural match.
    input_sequence = "".join((run_dir / "input-package/protein.fasta").read_text().splitlines()[1:])
    natural_sequence = "".join((repository / "data/4ph9/0.2a/source/Q05769.fasta").read_text().splitlines()[1:])
    ref_sequence = ref_data["_entity_poly.pdbx_seq_one_letter_code_can"][0].replace("\n", "")
    if input_sequence != "HH" + natural_sequence[19:568] or ref_sequence != natural_sequence[17:604]:
        raise ValueError("Natural sequence/construct correspondence changed")
    if ref_sequence[2:551] != input_sequence[2:] or len(input_sequence) != 551:
        raise ValueError("Common natural segment is not the fixed identical 549 residues")
    positions = list(range(3, 552))
    old_map = {r["input_position"]: r for r in json.loads(
        (repository / "data/pilots/4ph9-boltz2/v0.4a/residue-map.json").read_text())["residues"]}
    pred_residue_map = {p: {"reference_auth_seq_id": str(p + 17) if p >= 3 else None}
                        for p in range(1, 552)}
    pred_contacts = contacts_and_clashes(ligand_atoms, protein, pred_residue_map)
    ph = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "H"}
    pred_his = next(a for a in protein if a["label_seq_id"] == "357" and a["label_atom_id"] == "NE2")
    results = {}
    aligned_a = None
    for chain in "ABCD":
        rp = [a for a in reference if a["label_asym_id"] == chain]
        rl = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "CEL" and a["auth_asym_id"] == chain}
        rh = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "HEM" and a["auth_asym_id"] == chain}
        if set(rl) != set(reference_names) or set(rh) != set(ph) or len(ph) != 43:
            raise ValueError("Reference ligand/heme atom correspondence incomplete")
        rotation, translation, fit = fit_protein(protein, rp, positions)
        moved = ligand_xyz @ rotation + translation
        target = np.array([xyz(rl[name]) for name in reference_names])
        scored = sorted((pose_rmsd(moved[list(m)], target), m) for m in mappings)
        rmsd, best_mapping = scored[0]
        atom_mapping = [{"reference_atom_name": name, "reference_atom_site_id": rl[name]["id"],
                         "prediction_atom_name": ligand_names[j], "prediction_atom_site_id": ligand_atoms[j]["id"],
                         "reference_xyz_angstrom": target[i].tolist(),
                         "prediction_aligned_xyz_angstrom": moved[j].tolist(),
                         "deviation_angstrom": float(np.linalg.norm(moved[j] - target[i]))}
                        for i, (name, j) in enumerate(zip(reference_names, best_mapping))]
        r_contacts = contacts_and_clashes(list(rl.values()), rp)
        r_contacts["scope"] = f"Reference CEL versus protein chain {chain}; original heavy atoms only"
        ref_his = next(a for a in rp if a["label_seq_id"] == "357" and a["label_atom_id"] == "NE2")
        heme_names = sorted(ph)
        heme = {
            "heavy_atom_count": 43,
            "named_atom_rmsd_angstrom": pose_rmsd(np.array([xyz(ph[n]) for n in heme_names]) @ rotation + translation,
                                                   np.array([xyz(rh[n]) for n in heme_names])),
            "ligand_or_heme_refit": False,
            "Fe_His_NE2_angstrom": {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(pred_his))),
                                     "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(ref_his)))},
            "histidine_numbering": {"input_position": 357, "uniprot_Q05769_position": 374,
                                     "reference_auth_seq_id": ref_his["auth_seq_id"],
                                     "historical_number": 388, "4PH9_atom_site_auth_seq_id": "389"},
            "Fe_porphyrin_N_distances_angstrom": {n: {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(ph[n]))),
                                                           "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(rh[n])))}
                                                     for n in ("NA", "NB", "NC", "ND")},
            "N4_plane": {"prediction": plane_metrics([xyz(ph[n]) for n in ("NA", "NB", "NC", "ND")], xyz(ph["FE"])),
                          "reference": plane_metrics([xyz(rh[n]) for n in ("NA", "NB", "NC", "ND")], xyz(rh["FE"]))},
        }
        # Report all reference N/O/S contacts <= 3.5 A, including their unchanged
        # counterpart in the prediction; no threshold tuning to predicted fit.
        contacts = []
        for i, name in enumerate(reference_names):
            la = rl[name]
            if la["type_symbol"] not in {"N", "O", "S"}:
                continue
            for ra in rp:
                if ra["type_symbol"] not in {"N", "O", "S"}:
                    continue
                dist = float(np.linalg.norm(xyz(la) - xyz(ra)))
                if dist > 3.5:
                    continue
                pos = int(ra["label_seq_id"])
                match = next(a for a in protein if a["label_seq_id"] == str(pos) and a["label_atom_id"] == ra["label_atom_id"])
                prediction_ligand = ligand_atoms[best_mapping[i]]
                contacts.append({"reference_ligand_atom": name,
                                 "prediction_ligand_atom": prediction_ligand["label_atom_id"],
                                 "protein_residue": ra["label_comp_id"],
                                 "protein_atom": ra["label_atom_id"],
                                 "input_position": pos, "reference_auth_seq_id": ra["auth_seq_id"],
                                 "historical_number": old_map[pos]["reference_poly_scheme_auth_seq_num"],
                                 "reference_distance_angstrom": dist,
                                 "prediction_distance_angstrom": float(np.linalg.norm(xyz(prediction_ligand) - xyz(match)))})
        results[chain] = {
            "reference_protein_label_chain": chain,
            "reference_ligand_label_chain": next(iter(rl.values()))["label_asym_id"],
            "reference_ligand_auth_seq_id": next(iter(rl.values()))["auth_seq_id"],
            "protein_alignment": fit,
            "ligand_pose": {"rmsd_angstrom": rmsd, "heavy_atom_count": 26,
                            "centroid_displacement_angstrom": float(np.linalg.norm(moved.mean(0) - target.mean(0))),
                            "graph_symmetry_mapping_count": len(mappings), "resonance_graph_count": resonance_count,
                            "uses_chirality_aware_graph_match": True, "stereocentres_expected": 0,
                            "atom_mapping": atom_mapping, "ligand_refit": False},
            "heme": heme, "reference_contacts": r_contacts,
            "corresponding_polar_contacts": sorted(contacts, key=lambda x: x["reference_distance_angstrom"]),
        }
        if chain == "A":
            aligned_a = [{"atom_site_id": atom["id"], "label_chain": atom["label_asym_id"],
                          "label_seq_id": atom["label_seq_id"], "atom_name": atom["label_atom_id"],
                          "component": atom["label_comp_id"], "element": atom["type_symbol"],
                          "xyz_angstrom": (xyz(atom) @ rotation + translation).tolist()} for atom in predicted]

    plddt = load_safe_arrays(prediction_dir / "plddt_input_model_0.npz", ("plddt",))["plddt"]
    pae = load_safe_arrays(prediction_dir / "pae_input_model_0.npz", ("pae",))["pae"]
    if plddt.shape != (620,) or pae.shape != (620, 620):
        raise ValueError("Unexpected confidence array dimensions")
    pocket_auth = {x["protein_atom"]["auth_seq_id"] for x in results["A"]["reference_contacts"]["residue_minimum_distances_within_5_angstrom"]}
    pocket_indices = [p - 1 for p in positions if str(p + 17) in pocket_auth]
    drug_indices = list(range(551, 577))
    confidence = {"ligand_mean_plddt": float(plddt[551:577].mean()),
                  "ligand_min_plddt": float(plddt[551:577].min()),
                  "protein_mean_plddt": float(plddt[:551].mean()),
                  "heme_mean_plddt": float(plddt[577:].mean()),
                  "reference_pocket_to_ligand_pae_mean_angstrom": float(pae[np.ix_(pocket_indices, drug_indices)].mean()),
                  "ligand_to_reference_pocket_pae_mean_angstrom": float(pae[np.ix_(drug_indices, pocket_indices)].mean()),
                  "reference_pocket_definition": "3LN1-A protein residues with a heavy atom within 5 A of reference CEL; no selection by predicted quality",
                  "interpretation": "Internal model uncertainty quantities, not measured errors, affinity or inhibition."}
    report = {
        "schema": "cox-matrix-scientific-review", "schema_version": "0.5a",
        "run_id": RUN_ID, "system": "cox2-celecoxib", "status": "reviewed_for_educational_comparison",
        "technical_success": True, "educational_comparison_ready": True,
        "app_import_ready": True, "author_acceptance": "pending", "independent_benchmark": False,
        "app_import_scope": "Labelled celecoxib pose comparison to 3LN1-A only; retain heme coordination caveat. Frontend integration/author acceptance separate. No inhibition/selectivity or affinity validation.",
        "return_archive_sha256": ARCHIVE_SHA256,
        "sources": {"prediction_mmcif_sha256": sha(prediction_cif),
                    "reference_mmcif_uncompressed_sha256": REFERENCE_SHA256,
                    "reference_url": "https://files.rcsb.org/download/3LN1.cif",
                    "reference_metadata_url": "https://www.rcsb.org/structure/3LN1",
                    "reference_retrieved_date": "2026-12-03", "reference_resolution_angstrom": 2.4,
                    "input_smiles": json.loads((run_dir / "input-package/ligand.json").read_text())["smiles"],
                    "ccd_CEL_sha256": sha(ccd_path), "original_manifest_sha256": sha(run_dir / "run-manifest.json")},
        "software": {"numpy": np.__version__, "rdkit": rdBase.rdkitVersion},
        "safe_loading": {"allow_pickle": False, "pickle_files_loaded": [],
                         "coordinate_mutation": False, "ligand_optimization": False},
        "correspondence_policy": {
            "main_reference_chain": "A", "main_reference_selection": "Alphabetically first deposited protein/CEL copy, not minimum RMSD",
            "sensitivity_chains": ["B", "C", "D"],
            "common_sequence": "Q05769 positions 20–568; identical 549 natural residues",
            "prediction_construct": "HH expression tag + Q05769 positions 20–568",
            "reference_deposited_construct": "Q05769 positions 18–604",
            "reference_observed_segment": "Q05769 positions 18–569 in each of A–D",
            "fit_positions": "prediction 3–551 matched to 3LN1 label_seq_id 3–551; expression tags excluded",
            "reference_sequence_exactly_matches_frozen_uniprot": True,
            "same_species": True, "species": "Mus musculus", "all_fit_pairs_have_identical_residue_names": True,
            "no_quality_selected_subset_or_ligand_fit": True},
        "reference_comparisons": results, "predicted_ligand_contacts": pred_contacts,
        "local_confidence": confidence,
        "limitations": [
            "One prediction and retrospective reference; possible training exposure not established.",
            "Monomer with one ligand and HEM; experiment is dimeric and has waters/glycans not supplied to prediction.",
            "Neutral celecoxib is the explicit model form; no pH-dependent binding simulation was performed.",
            "Heme Fe–His coordination is not experiment-faithful; use experimental reference for coordination teaching.",
            "Distances alone do not prove hydrogen bonds, energies, binding strength, inhibition or selectivity.",
            "Experimental structure resolution and different deposited ligand conformations limit numerical interpretation.",
        ],
        "decision_de": "Für den gekennzeichneten Celecoxib-Posevergleich geeignet. Kein weiterer COX-2/Celecoxib-Lauf für dieses Lernziel erforderlich. Die beiden COX-1-Kombinationen bleiben ausständig.",
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, payload in (("scientific-review.json", report), ("technical-validation-rechecked.json", technical),
                              ("pose-check-rechecked.json", geometry), ("aligned-prediction-coordinates.json", aligned_a)):
        (output_dir / filename).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    writer = Chem.SDWriter(str(output_dir / "predicted-ligand-original-geometry.sdf"))
    graph.SetProp("_Name", f"{RUN_ID} original predicted CEL coordinates, not optimized")
    for i, name in enumerate(ligand_names):
        graph.GetAtomWithIdx(i).SetProp("original_atom_name", name)
    writer.write(graph)
    writer.close()
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory", required=True, type=Path)
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--reference-cif", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    report = review(args.run_directory, args.repository, args.reference_cif, args.output_dir)
    print(json.dumps({"status": report["status"], "main_reference": "3LN1 A",
                      "protein_ca_rmsd_angstrom": report["reference_comparisons"]["A"]["protein_alignment"]["rmsd_angstrom"],
                      "ligand_pose_rmsd_angstrom": report["reference_comparisons"]["A"]["ligand_pose"]["rmsd_angstrom"],
                      "all_four_ligand_pose_rmsds_angstrom": {c: v["ligand_pose"]["rmsd_angstrom"] for c, v in report["reference_comparisons"].items()},
                      "output_dir": str(args.output_dir)}, indent=2))


if __name__ == "__main__":
    main()
