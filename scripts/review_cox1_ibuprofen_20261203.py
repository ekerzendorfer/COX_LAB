#!/usr/bin/env python3
"""Reproduce the fixed mouse COX-1 / S-ibuprofen return against ovine 1EQG.

Sequence correspondence, including species substitutions, is established before
coordinates are fitted. Chain A is the declared main reference; B is a sensitivity
comparison. No returned pickle is opened, no ligand is fitted or repaired, and
the experimental acid graph is normalized only in a comparison copy.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import Bio
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem, rdBase

from check_matrix_pose import check_pose
from validate_matrix_run import validate
from review_pilot_20261202 import (
    sha, cif_atoms, xyz, load_safe_arrays, one_sdf, stereo_from_xyz,
    chiral_records, carboxylate_comparison_copy, mappings_with_resonance,
    pose_rmsd, contacts_and_clashes,
)
from review_pilot_20261203 import plane_metrics


RUN_ID = "20261203T105057Z-73451450"
PREDICTION_SHA256 = "e023c65fb3005d5eb18cca45cd024b01ec5da8bab93163568409d4c20fc6b7d9"
REFERENCE_SHA256 = "e2f6b5f129c2640af1fd20fb431a6b2b90387bb8df3b7dc90709fe84f85186e6"
ARCHIVE_SHA256 = "f10cfe6ab3a3bedc3bdd59245cfb0271c5732b36d96689a85c426146d1b48857"


def reference_data(path):
    raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != REFERENCE_SHA256:
        raise ValueError("Fixed 1EQG reference bytes differ")
    data = MMCIF2Dict(io.StringIO(raw.decode("utf-8")))
    keys = [key for key in data if key.startswith("_atom_site.")]
    atoms = [{key.split(".", 1)[1]: data[key][i] for key in keys}
             for i in range(len(data[keys[0]]))]
    if any(a["pdbx_PDB_model_num"] != "1" or a["label_alt_id"] != "." for a in atoms):
        raise ValueError("Unexpected models/alternate locations in fixed reference")
    return data, atoms


def sequence_correspondence(input_sequence, reference_sequence):
    # Free terminal gaps account for different constructs; internal gaps retain
    # an explicit penalty. This gives one optimal correspondence, determined
    # solely from the amino-acid sequences, before looking at coordinates.
    aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-0.5)
    aligner.end_insertion_score = aligner.end_deletion_score = 0
    alignments = aligner.align(input_sequence, reference_sequence)
    if len(alignments) != 1:
        raise ValueError("Homologous sequence correspondence is not unique")
    alignment = alignments[0]
    pairs = [(int(p) + 1, int(r) + 1) for p, r in zip(*alignment.indices)
             if p >= 0 and r >= 0]
    if pairs != [(p, p + 14) for p in range(1, 549)]:
        raise ValueError("Fixed mouse/ovine COX-1 correspondence changed")
    substitutions = [{"input_position": p, "mouse_P22437_position": p + 36,
                      "mouse_residue": input_sequence[p - 1], "reference_label_seq_id": r,
                      "reference_auth_seq_id": r + 20, "ovine_P05979_position": r + 19,
                      "ovine_residue": reference_sequence[r - 1]}
                     for p, r in pairs if input_sequence[p - 1] != reference_sequence[r - 1]]
    if len(substitutions) != 58:
        raise ValueError("Fixed number of species substitutions changed")
    return pairs, {
        "algorithm": "Biopython PairwiseAligner; BLOSUM62; global with free terminal gaps",
        "internal_gap_open_score": -10, "internal_gap_extend_score": -0.5,
        "terminal_gap_score": 0, "optimal_alignment_count": 1,
        "alignment_score": float(alignment.score), "matched_positions": 548,
        "identical_residues": 490, "identity_fraction": 490 / 548,
        "substitution_count": 58, "substitutions": substitutions,
        "reference_mapping_formula": "input p -> 1EQG label p+14 -> auth/historical p+34 -> ovine P05979 p+33",
        "prediction_mapping_formula": "input p -> mouse P22437 p+36",
        "selection_uses_coordinates_or_prediction_quality": False,
    }


def fit_protein(predicted, reference, pairs, input_sequence, reference_sequence):
    pred = {int(a["label_seq_id"]): a for a in predicted if a["label_atom_id"] == "CA"}
    ref = {int(a["label_seq_id"]): a for a in reference if a["label_atom_id"] == "CA"}
    correspondence = []
    for p, r in pairs:
        pa, ra = pred[p], ref[r]
        if (seq1(pa["label_comp_id"]) != input_sequence[p - 1]
                or seq1(ra["label_comp_id"]) != reference_sequence[r - 1]
                or int(ra["auth_seq_id"]) != r + 20):
            raise ValueError("C-alpha correspondence differs from the sequence mapping")
        correspondence.append({"input_position": p, "mouse_P22437_position": p + 36,
                               "prediction_atom_site_id": pa["id"], "prediction_residue": pa["label_comp_id"],
                               "reference_label_seq_id": r, "reference_auth_seq_id": ra["auth_seq_id"],
                               "ovine_P05979_position": r + 19, "reference_atom_site_id": ra["id"],
                               "reference_residue": ra["label_comp_id"],
                               "identical_residue": pa["label_comp_id"] == ra["label_comp_id"]})
    x = np.array([xyz(pred[p]) for p, _ in pairs])
    y = np.array([xyz(ref[r]) for _, r in pairs])
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    if abs(np.linalg.det(rotation) - 1) > 1e-10:
        raise ValueError("Improper protein transformation")
    return rotation, translation, {
        "atom_count": len(pairs), "correspondence": correspondence,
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
    if manifest.get("run_id") != RUN_ID or manifest.get("system") != "cox1-ibuprofen":
        raise ValueError("Wrong run for fixed-case reproducer")
    technical = validate(run_dir, "cox1-ibuprofen")
    geometry = check_pose(run_dir, "cox1-ibuprofen")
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
    stereo = chiral_records(graph, ligand_names)
    if (stereo != chiral_records(stereo_from_xyz(input_graph, ligand_xyz, alternate=True), ligand_names)
            or [item["cip"] for item in stereo] != ["S"]):
        raise ValueError("Expected unambiguous S-ibuprofen from original coordinates")
    reference_graph_path = repository / "data/4ph9/0.2a/ibuprofen-A601.sdf"
    reference_graph = one_sdf(reference_graph_path)
    reference_names = [a.GetProp("ccd_atom_id") for a in reference_graph.GetAtoms()]

    input_sequence = "".join((run_dir / "input-package/protein.fasta").read_text().splitlines()[1:])
    natural_sequence = "".join((repository / "data/matrix/v0.5a/source/P22437.fasta").read_text().splitlines()[1:])
    ref_sequence = ref_data["_entity_poly.pdbx_seq_one_letter_code_can"][0].replace("\n", "")
    if input_sequence != natural_sequence[36:584] or len(ref_sequence) != 580:
        raise ValueError("Natural sequence/construct correspondence changed")
    pairs, sequence_mapping = sequence_correspondence(input_sequence, ref_sequence)
    pred_residue_map = {p: {"reference_auth_seq_id": str(r + 20)} for p, r in pairs}
    pred_contacts = contacts_and_clashes(ligand_atoms, protein, pred_residue_map)
    ph = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "H"}
    pred_his = next(a for a in protein if a["label_seq_id"] == "354" and a["label_atom_id"] == "NE2")
    results, aligned_a = {}, None
    for chain in "AB":
        rp = [a for a in reference if a["label_asym_id"] == chain]
        rl = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "IBP" and a["auth_asym_id"] == chain}
        rh = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "HEM" and a["auth_asym_id"] == chain}
        if set(rl) != set(reference_names) or set(rh) != set(ph) or len(ph) != 43:
            raise ValueError("Reference ligand/heme atom correspondence incomplete")
        target = np.array([xyz(rl[name]) for name in reference_names])
        ref_graph = stereo_from_xyz(reference_graph, target)
        if [item["cip"] for item in chiral_records(ref_graph, reference_names)] != ["S"]:
            raise ValueError("Reference original coordinates do not encode S-ibuprofen")
        normalized_reference, charge_changes = carboxylate_comparison_copy(ref_graph)
        mappings, resonance_count = mappings_with_resonance(normalized_reference, graph, True)
        if len(mappings) != 8:
            raise ValueError("Expected eight chirality/resonance-aware heavy-atom mappings")
        rotation, translation, fit = fit_protein(protein, rp, pairs, input_sequence, ref_sequence)
        moved = ligand_xyz @ rotation + translation
        scored = sorted((pose_rmsd(moved[list(m)], target), m) for m in mappings)
        rmsd, best_mapping = scored[0]
        atom_mapping = [{"reference_atom_name": name, "reference_atom_site_id": rl[name]["id"],
                         "prediction_atom_name": ligand_names[j], "prediction_atom_site_id": ligand_atoms[j]["id"],
                         "reference_xyz_angstrom": target[i].tolist(),
                         "prediction_aligned_xyz_angstrom": moved[j].tolist(),
                         "deviation_angstrom": float(np.linalg.norm(moved[j] - target[i]))}
                        for i, (name, j) in enumerate(zip(reference_names, best_mapping))]
        r_contacts = contacts_and_clashes(list(rl.values()), rp)
        r_contacts["scope"] = f"1EQG IBP versus ovine protein chain {chain}; original heavy atoms only"
        ref_his = next(a for a in rp if a["auth_seq_id"] == "388" and a["label_atom_id"] == "NE2")
        heme_names = sorted(ph)
        heme = {
            "heavy_atom_count": 43,
            "named_atom_rmsd_angstrom": pose_rmsd(np.array([xyz(ph[n]) for n in heme_names]) @ rotation + translation,
                                                   np.array([xyz(rh[n]) for n in heme_names])),
            "ligand_or_heme_refit": False,
            "Fe_His_NE2_angstrom": {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(pred_his))),
                                     "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(ref_his)))},
            "histidine_numbering": {"input_position": 354, "mouse_P22437_position": 390,
                                     "reference_label_seq_id": 368, "reference_auth_seq_id": "388",
                                     "ovine_P05979_position": 387, "historical_number": 388},
            "Fe_porphyrin_N_distances_angstrom": {n: {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(ph[n]))),
                                                           "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(rh[n])))}
                                                     for n in ("NA", "NB", "NC", "ND")},
            "N4_plane": {"prediction": plane_metrics([xyz(ph[n]) for n in ("NA", "NB", "NC", "ND")], xyz(ph["FE"])),
                          "reference": plane_metrics([xyz(rh[n]) for n in ("NA", "NB", "NC", "ND")], xyz(rh["FE"]))},
        }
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
                pos = int(ra["label_seq_id"]) - 14
                matches = [a for a in protein if a["label_seq_id"] == str(pos)
                           and a["label_comp_id"] == ra["label_comp_id"] and a["label_atom_id"] == ra["label_atom_id"]]
                prediction_ligand = ligand_atoms[best_mapping[i]]
                contacts.append({"reference_ligand_atom": name, "prediction_ligand_atom": prediction_ligand["label_atom_id"],
                                 "protein_residue": ra["label_comp_id"], "protein_atom": ra["label_atom_id"],
                                 "input_position": pos, "mouse_P22437_position": pos + 36,
                                 "reference_auth_seq_id": ra["auth_seq_id"], "historical_number": int(ra["auth_seq_id"]),
                                 "reference_distance_angstrom": dist,
                                 "prediction_distance_angstrom": (float(np.linalg.norm(xyz(prediction_ligand) - xyz(matches[0])))
                                                                   if len(matches) == 1 else None),
                                 "same_residue_atom_correspondence": len(matches) == 1})
        results[chain] = {
            "reference_protein_label_chain": chain,
            "reference_ligand_label_chain": next(iter(rl.values()))["label_asym_id"],
            "reference_ligand_auth_seq_id": next(iter(rl.values()))["auth_seq_id"],
            "protein_alignment": fit,
            "ligand_pose": {"rmsd_angstrom": rmsd, "heavy_atom_count": 15,
                            "centroid_displacement_angstrom": float(np.linalg.norm(moved.mean(0) - target.mean(0))),
                            "graph_symmetry_mapping_count": len(mappings), "resonance_graph_count": resonance_count,
                            "uses_chirality_aware_graph_match": True, "prediction_cip": "S", "reference_cip": "S",
                            "reference_graph_normalization": {"comparison_copy_only": True,
                                "carboxylic_acid_to_carboxylate_atom_indices": charge_changes,
                                "source_or_coordinate_change": False, "establishes_experimental_protonation": False},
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
    if plddt.shape != (606,) or pae.shape != (606, 606):
        raise ValueError("Unexpected confidence array dimensions")
    pocket_auth = {x["protein_atom"]["auth_seq_id"] for x in results["A"]["reference_contacts"]["residue_minimum_distances_within_5_angstrom"]}
    pocket_indices = [p - 1 for p, r in pairs if str(r + 20) in pocket_auth]
    drug_indices = list(range(548, 563))
    confidence = {"ligand_mean_plddt": float(plddt[548:563].mean()),
                  "ligand_min_plddt": float(plddt[548:563].min()),
                  "protein_mean_plddt": float(plddt[:548].mean()), "heme_mean_plddt": float(plddt[563:].mean()),
                  "reference_pocket_to_ligand_pae_mean_angstrom": float(pae[np.ix_(pocket_indices, drug_indices)].mean()),
                  "ligand_to_reference_pocket_pae_mean_angstrom": float(pae[np.ix_(drug_indices, pocket_indices)].mean()),
                  "reference_pocket_definition": "1EQG-A protein residues with a heavy atom within 5 A of reference IBP; homologous mapping, no selection by predicted quality",
                  "interpretation": "Internal model uncertainty quantities, not measured errors, affinity or inhibition."}
    report = {
        "schema": "cox-matrix-scientific-review", "schema_version": "0.5a", "run_id": RUN_ID,
        "system": "cox1-ibuprofen", "status": "reviewed_for_educational_comparison",
        "technical_success": True, "educational_comparison_ready": True,
        "app_import_ready": True, "author_acceptance": "pending", "independent_benchmark": False,
        "app_import_scope": "Labelled S-ibuprofen pose comparison of mouse COX-1 to ovine homolog 1EQG-A. Species and heme caveats required. No cross-isoform accuracy ranking, inhibition/selectivity or affinity validation. Frontend integration separate.",
        "return_archive_sha256": ARCHIVE_SHA256,
        "sources": {"prediction_mmcif_sha256": sha(prediction_cif),
                    "reference_mmcif_uncompressed_sha256": REFERENCE_SHA256,
                    "reference_url": "https://files.rcsb.org/download/1EQG.cif",
                    "reference_metadata_url": "https://www.rcsb.org/structure/1EQG",
                    "reference_retrieved_date": "2026-12-03", "reference_resolution_angstrom": 2.61,
                    "input_smiles": json.loads((run_dir / "input-package/ligand.json").read_text())["smiles"],
                    "reference_graph_path": str(reference_graph_path.relative_to(repository)),
                    "reference_graph_sha256": sha(reference_graph_path),
                    "original_manifest_sha256": sha(run_dir / "run-manifest.json")},
        "software": {"numpy": np.__version__, "rdkit": rdBase.rdkitVersion, "biopython": Bio.__version__},
        "safe_loading": {"allow_pickle": False, "pickle_files_loaded": [],
                         "coordinate_mutation": False, "ligand_optimization": False},
        "correspondence_policy": {
            "main_reference_chain": "A", "main_reference_selection": "Alphabetically first deposited protein/IBP copy, not minimum RMSD",
            "sensitivity_chains": ["B"], "same_species": False,
            "prediction_species": "Mus musculus", "reference_species": "Ovis aries",
            "prediction_construct": "P22437 positions 37–584, 548 natural residues, no expression tag",
            "reference_deposited_construct": "P05979 positions 20–599, 580 residues",
            "reference_observed_segment": "1EQG label_seq_id 13–563; auth 33–583; P05979 32–582",
            "fit_positions": "All input positions 1–548 to 1EQG label_seq_id 15–562; 548 homologous CA pairs, including 58 substitutions",
            "sequence_mapping": sequence_mapping, "all_fit_pairs_have_identical_residue_names": False,
            "no_quality_selected_subset_or_ligand_fit": True},
        "stereochemistry": {"prediction": stereo, "expected": "S", "independent_assignment_paths_agree": True},
        "reference_comparisons": results, "predicted_ligand_contacts": pred_contacts,
        "local_confidence": confidence,
        "limitations": [
            "Prediction is mouse COX-1; 1EQG is ovine COX-1. RMSD includes species/construct and experimental-model differences, not pure AI error.",
            "Do not rank this RMSD against mouse COX-2/4PH9 RMSD or infer selectivity from either.",
            "Mouse P22437 Gln515 (input 479) aligns to ovine auth/historical His513. Usual COX-1 His513 / COX-2 Arg513 labels cannot be transferred blindly to the mouse matrix.",
            "One prediction and retrospective reference; possible training exposure not established.",
            "Monomer with one ligand and HEM; experiment is dimeric and has waters/glycans/detergent not supplied to prediction.",
            "S-ibuprofen carboxylate is the explicit input. Normalizing the reference acid graph only enables heavy-atom correspondence; no experimental protonation or pH simulation is established.",
            "Heme Fe–His coordination differs from experiment; use experimental reference for coordination teaching.",
            "Distances alone do not prove hydrogen bonds, energies, binding strength, inhibition or selectivity.",
        ],
        "decision_de": "Für den gekennzeichneten S-Ibuprofen-Posevergleich mit Schaf-COX-1 geeignet. Kein weiterer COX-1/Ibuprofen-Lauf für dieses Lernziel erforderlich. Nur COX-1/Celecoxib bleibt in der vorbereiteten Matrix ausständig.",
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, payload in (("scientific-review.json", report), ("technical-validation-rechecked.json", technical),
                              ("pose-check-rechecked.json", geometry), ("aligned-prediction-coordinates.json", aligned_a)):
        (output_dir / filename).write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    writer = Chem.SDWriter(str(output_dir / "predicted-ligand-original-geometry.sdf"))
    graph.SetProp("_Name", f"{RUN_ID} original predicted S-ibuprofen coordinates, not optimized")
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
    print(json.dumps({"status": report["status"], "main_reference": "ovine 1EQG A", "same_species": False,
                      "protein_ca_rmsd_angstrom": report["reference_comparisons"]["A"]["protein_alignment"]["rmsd_angstrom"],
                      "ligand_pose_rmsd_angstrom": report["reference_comparisons"]["A"]["ligand_pose"]["rmsd_angstrom"],
                      "both_ligand_pose_rmsds_angstrom": {c: v["ligand_pose"]["rmsd_angstrom"] for c, v in report["reference_comparisons"].items()},
                      "output_dir": str(args.output_dir)}, indent=2))


if __name__ == "__main__":
    main()
