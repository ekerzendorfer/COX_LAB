#!/usr/bin/env python3
"""Reproduce the fixed second COX pilot review without editing source data.

Uses the same explicitly named numerical helpers as the first review.
No returned pickle is loaded; no coordinates are repaired, reflected or
ligand-fitted. Output stays outside the original run directory.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
from rdkit import Chem, rdBase
from review_pilot_20261202 import (
    sha, cif_atoms, xyz, load_safe_arrays, one_sdf, stereo_from_xyz,
    chiral_records, pose_rmsd, carboxylate_comparison_copy,
    mappings_with_resonance, contacts_and_clashes,
)
from validate_pilot_run import validate
from check_pilot_pose import check_pose


def plane_metrics(points, probe):
    points = np.asarray(points, dtype=float)
    centered = points - points.mean(0)
    _, _, axes = np.linalg.svd(centered, full_matrices=False)
    normal = axes[-1]
    distances = centered @ normal
    return {"atom_count": len(points),
            "rms_distance_to_best_plane_angstrom": float(np.sqrt(np.mean(distances ** 2))),
            "max_distance_to_best_plane_angstrom": float(np.max(np.abs(distances))),
            "Fe_distance_to_plane_angstrom": float(abs((probe - points.mean(0)) @ normal))}


def review(run_dir, repository, output_dir):
    if output_dir.resolve().is_relative_to(run_dir.resolve()):
        raise ValueError("Review output must remain outside the original run directory")
    technical = validate(run_dir, "guided-v04c")
    pose = check_pose(run_dir)
    if not technical["technical_success"] or not pose["basic_pose_checks_passed"]:
        raise ValueError("Technical or coordinate checks failed")
    manifest = json.loads((run_dir / "run-manifest.json").read_text())
    if manifest.get("run_id") != "20261203T080559Z-02e182a1":
        raise ValueError("This fixed-case reproducer is for pilot 20261203T080559Z-02e182a1 only")
    pred_dir = run_dir / "run" / "boltz_results_input" / "predictions" / "input"
    prediction_path = pred_dir / "input_model_0.cif"
    if sha(prediction_path) != "038258822b909fd3fa97f4f6f59a0b3a8b7ff24433ddbffa183be65b1d69036f":
        raise ValueError("The original fixed-case prediction has changed")
    comparison_path = run_dir / "baseline-input-package" / "comparison.json"
    residue_map_path = run_dir / "baseline-input-package" / "residue-map.json"
    sdf_path = run_dir / "chemistry" / "parsed-LIG1.sdf"
    processed_path = run_dir / "run" / "boltz_results_input" / "processed" / "structures" / "input.npz"
    reference_dir = repository / "data" / "4ph9" / "0.2a"
    reference_cif = reference_dir / "source" / "4PH9.cif"
    reference_sdf = reference_dir / "ibuprofen-A601.sdf"
    comparison = json.loads(comparison_path.read_text())
    map_rows = json.loads(residue_map_path.read_text())["residues"]
    residue_map = {r["input_position"]: r for r in map_rows}
    predicted, reference = cif_atoms(prediction_path), cif_atoms(reference_cif)
    reference_by_id = {a["id"]: a for a in reference}
    protein = [a for a in predicted if a["label_asym_id"] == "A"]
    ref_protein = [a for a in reference if a["label_asym_id"] == "A"]
    pred_ca = {int(a["label_seq_id"]): a for a in protein if a["label_atom_id"] == "CA"}
    if len(pred_ca) != 551 or len(protein) != 4472:
        raise ValueError("Unexpected pilot protein inventory")
    points = comparison["fit"]["reference_points"]
    if len(points) != 549 or [p["input_position"] for p in points] != comparison["fit"]["input_positions"]:
        raise ValueError("Predetermined fit selection changed")
    for point in points:
        pos = point["input_position"]
        if residue_map[pos]["is_expression_tag"] or residue_map[pos]["reference_ca_atom_site_id"] != point["atom_site_id"]:
            raise ValueError("Fit and residue-map correspondence differ")
        ref_atom = reference_by_id[point["atom_site_id"]]
        if ref_atom["label_atom_id"] != "CA" or not np.array_equal(xyz(ref_atom), point["xyz_angstrom"]):
            raise ValueError("Reference comparison points differ from original mmCIF")
        if pred_ca[pos]["label_comp_id"] != residue_map[pos]["residue_name"]:
            raise ValueError("Predicted residue identity differs from fixed correspondence")
    x = np.array([xyz(pred_ca[p["input_position"]]) for p in points])
    y = np.array([p["xyz_angstrom"] for p in points])
    u, singular, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    proper = np.eye(3)
    proper[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ proper @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    if abs(np.linalg.det(rotation) - 1.0) > 1e-10:
        raise ValueError("Improper protein alignment transform")
    transform = lambda coordinates: np.asarray(coordinates) @ rotation + translation
    ca_deviations = np.linalg.norm(transform(x) - y, axis=1)

    processed = load_safe_arrays(processed_path, ("atoms", "bonds", "residues", "chains"))
    chains = {str(c["name"]): c for c in processed["chains"]}
    if set(chains) != {"A", "L", "H"}:
        raise ValueError("Unexpected processed chain names")
    lig_chain = chains["L"]
    offset, count = int(lig_chain["atom_idx"]), int(lig_chain["atom_num"])
    processed_lig = processed["atoms"][offset:offset + count]
    names = [str(a["name"]) for a in processed_lig]
    pred_lig_by_name = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "L"}
    if len(names) != 15 or len(pred_lig_by_name) != 15 or set(names) != set(pred_lig_by_name):
        raise ValueError("Ligand names/count ambiguous")
    ligand = [pred_lig_by_name[name] for name in names]
    graph = one_sdf(sdf_path)
    if graph.GetNumAtoms() != 15 or graph.GetNumBonds() != 15:
        raise ValueError("Unexpected parser SDF graph")
    for i, atom in enumerate(graph.GetAtoms()):
        if atom.GetSymbol().upper() != ligand[i]["type_symbol"].upper():
            raise ValueError("SDF/processed/mmCIF element ordering differs")
    sdf_edges = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): 4 if b.GetIsAromatic() else int(b.GetBondTypeAsDouble()) for b in graph.GetBonds()}
    npz_edges = {}
    for bond in processed["bonds"]:
        if int(bond["chain_1"]) == int(lig_chain["asym_id"]) and int(bond["chain_2"]) == int(lig_chain["asym_id"]):
            pair = tuple(sorted((int(bond["atom_1"]) - offset, int(bond["atom_2"]) - offset)))
            npz_edges[pair] = int(bond["type"])
    if sdf_edges != npz_edges:
        raise ValueError("SDF graph not identical to typed processed ligand graph")
    ligand_xyz = np.array([xyz(a) for a in ligand])
    input_xyz = np.array(graph.GetConformer().GetPositions())
    pred_mol = stereo_from_xyz(graph, ligand_xyz)
    pred_alt = stereo_from_xyz(graph, ligand_xyz, alternate=True)
    input_mol = stereo_from_xyz(graph, input_xyz)
    stereo_pred = chiral_records(pred_mol, names)
    if stereo_pred != chiral_records(pred_alt, names):
        raise ValueError("Independent stereo-assignment paths disagree")
    # Actual priority-ordered heavy substituents for this ibuprofen graph:
    # carboxyl carbon C20 > aryl carbon C26 > methyl carbon C31; H is implicit.
    center, priority = names.index("C32"), [names.index(n) for n in ("C20", "C26", "C31")]
    triple = lambda coords: float(np.linalg.det([coords[i] - coords[center] for i in priority]))
    ref_mol = one_sdf(reference_sdf)
    ref_names = [a.GetProp("ccd_atom_id") for a in ref_mol.GetAtoms()]
    ref_points = {p["atom_name"]: p for p in comparison["ligand_reference"]["points"]}
    ref_lig_xyz = np.array([ref_points[name]["xyz_angstrom"] for name in ref_names])
    if not np.array_equal(ref_lig_xyz, np.asarray(ref_mol.GetConformer().GetPositions())):
        raise ValueError("Reference SDF coordinates differ from predetermined ligand comparison")
    ref_mol = stereo_from_xyz(ref_mol, ref_lig_xyz)
    normalized_ref, charge_changed = carboxylate_comparison_copy(ref_mol)
    strict_maps, resonance_count = mappings_with_resonance(normalized_ref, pred_mol, True)
    diagnostic_maps, _ = mappings_with_resonance(normalized_ref, pred_mol, False)
    if not diagnostic_maps:
        raise ValueError("No complete chemical graph correspondence even without stereo")
    moved_ligand = transform(ligand_xyz)
    diagnostics = sorted((pose_rmsd(moved_ligand[list(m)], ref_lig_xyz), m) for m in diagnostic_maps)
    strict_rmsds = [pose_rmsd(moved_ligand[list(m)], ref_lig_xyz) for m in strict_maps]
    if not strict_maps or stereo_pred != [{"index_zero_based": 8, "atom_name": "C32", "cip": "S"}]:
        raise ValueError("Fixed second run must preserve S and admit a chirality-aware correspondence")
    strict_sorted = sorted((pose_rmsd(moved_ligand[list(m)], ref_lig_xyz), m) for m in strict_maps)
    best_rmsd, best_mapping = strict_sorted[0]
    atom_mapping = [{"reference_atom_name": ref_names[i], "reference_atom_site_id": ref_points[ref_names[i]]["atom_site_id"],
                    "prediction_atom_name": names[j], "prediction_atom_site_id": ligand[j]["id"],
                    "reference_xyz_angstrom": ref_lig_xyz[i].tolist(),
                    "prediction_aligned_xyz_angstrom": moved_ligand[j].tolist(),
                    "deviation_angstrom": float(np.linalg.norm(moved_ligand[j] - ref_lig_xyz[i]))}
                   for i, j in enumerate(best_mapping)]

    # Common protein frame for heme; no heme refit and no chemistry/charge rescue.
    pred_heme = [a for a in predicted if a["label_asym_id"] == "H"]
    ref_heme = [a for a in reference if a["label_asym_id"] == "G"]
    ph = {a["label_atom_id"]: a for a in pred_heme}
    rh = {a["label_atom_id"]: a for a in ref_heme}
    if set(ph) != set(rh) or len(ph) != 43:
        raise ValueError("Heme CCD atom-name correspondence incomplete")
    hnames = sorted(ph)
    hp = transform([xyz(ph[n]) for n in hnames])
    hr = np.array([xyz(rh[n]) for n in hnames])
    pred_his = next(a for a in protein if residue_map[int(a["label_seq_id"])]["reference_auth_seq_id"] == "389" and a["label_atom_id"] == "NE2")
    ref_his = next(a for a in ref_protein if a["auth_seq_id"] == "389" and a["label_atom_id"] == "NE2")
    heme_geometry = {"named_heavy_atom_rmsd_angstrom": pose_rmsd(hp, hr), "atom_count": 43,
                     "ligand_or_heme_refit": False,
                     "Fe_position_deviation_angstrom": float(np.linalg.norm(transform(xyz(ph["FE"])) - xyz(rh["FE"]))),
                     "Fe_His_auth_A389_NE2_angstrom": {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(pred_his))),
                                                "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(ref_his)))},
                     "Fe_porphyrin_N_distances_angstrom": {n: {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(ph[n]))),
                                                                 "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(rh[n])))} for n in ("NA", "NB", "NC", "ND")},
                     "interpretation": "Geometry of the supplied HEM model only; no oxidation-state or protonation inference."}

    predicted_contacts = contacts_and_clashes(ligand, protein, residue_map)
    ref_ligand = [reference_by_id[ref_points[n]["atom_site_id"]] for n in ref_names]
    reference_contacts = contacts_and_clashes(ref_ligand, ref_protein)
    predicted_heme_contacts = contacts_and_clashes(pred_heme, protein, residue_map, [(ph["FE"]["id"], pred_his["id"])])
    reference_heme_contacts = contacts_and_clashes(ref_heme, ref_protein, excluded_coordination=[(rh["FE"]["id"], ref_his["id"])])
    key_contacts = []
    reference_mapping_path = reference_dir / "residue-mapping.json"
    hotspots = {h["historical_id"]:h for h in json.loads(reference_mapping_path.read_text())["hotspots"] if h["label_asym_id"] == "A"}
    for historical_id, residue_name, atom_names in (("Arg120", "ARG", ("NE", "NH1", "NH2")), ("Tyr355", "TYR", ("OH",))):
        auth_seq = hotspots[historical_id]["auth_seq_id"]
        p_targets = [a for a in protein if residue_map[int(a["label_seq_id"])]["reference_auth_seq_id"] == auth_seq and a["label_atom_id"] in atom_names]
        r_targets = [a for a in ref_protein if a["auth_seq_id"] == auth_seq and a["label_atom_id"] in atom_names]
        for atom_name in atom_names:
            pa = next(a for a in p_targets if a["label_atom_id"] == atom_name)
            ra = next(a for a in r_targets if a["label_atom_id"] == atom_name)
            for prediction_oxygen in ("O18", "O19"):
                pp = pred_lig_by_name[prediction_oxygen]
                key_contacts.append({"target": f"{historical_id}, {residue_name} auth A{auth_seq} {atom_name}",
                                     "prediction_ligand_atom": prediction_oxygen,
                                     "prediction_distance_angstrom": float(np.linalg.norm(xyz(pp) - xyz(pa)))})
            for reference_oxygen in ("O1", "O2"):
                rr = reference_by_id[ref_points[reference_oxygen]["atom_site_id"]]
                key_contacts.append({"target": f"{historical_id}, {residue_name} auth A{auth_seq} {atom_name}",
                                     "reference_ligand_atom": reference_oxygen,
                                     "reference_distance_angstrom": float(np.linalg.norm(xyz(rr) - xyz(ra)))})

    confidence = json.loads((pred_dir / "confidence_input_model_0.json").read_text())
    plddt = load_safe_arrays(pred_dir / "plddt_input_model_0.npz", ("plddt",))["plddt"]
    pae = load_safe_arrays(pred_dir / "pae_input_model_0.npz", ("pae",))["pae"]
    pde = load_safe_arrays(pred_dir / "pde_input_model_0.npz", ("pde",))["pde"]
    if plddt.shape != (609,) or pae.shape != (609, 609) or pde.shape != (609, 609):
        raise ValueError("Unexpected confidence array dimensions")
    segments = {"A_protein": (0, 551), "L_ibuprofen": (551, 566), "H_heme": (566, 609)}
    local_confidence = {name: {"n_tokens": hi-lo, "mean_plddt": float(plddt[lo:hi].mean()),
                               "min_plddt": float(plddt[lo:hi].min()), "max_plddt": float(plddt[lo:hi].max())}
                        for name, (lo, hi) in segments.items()}
    pocket_auth = {v["protein_atom"]["auth_seq_id"] for v in reference_contacts["residue_minimum_distances_within_5_angstrom"]}
    pocket_positions = sorted(r["input_position"] for r in map_rows if r["reference_auth_seq_id"] in pocket_auth)
    pocket_tokens = [p-1 for p in pocket_positions]
    ligand_tokens = list(range(551,566))
    local_confidence["reference_pocket_to_ligand_pae_mean_angstrom"] = float(pae[np.ix_(pocket_tokens, ligand_tokens)].mean())
    local_confidence["ligand_to_reference_pocket_pae_mean_angstrom"] = float(pae[np.ix_(ligand_tokens, pocket_tokens)].mean())
    local_confidence["pocket_definition"] = "Reference protein chain A residues with any heavy atom within 5 A of reference ligand; no selection by prediction quality"
    protein_by_residue = {}
    for atom in protein:
        protein_by_residue.setdefault(atom["label_seq_id"], {})[atom["label_atom_id"]] = xyz(atom)
    triples = [float(np.linalg.det([a[n] - a["CA"] for n in ("N","C","CB")])) for a in protein_by_residue.values() if all(n in a for n in ("N","CA","C","CB"))]
    source_files = {"prediction_mmcif": prediction_path, "comparison": comparison_path, "residue_map": residue_map_path,
                    "processed_typed_arrays": processed_path, "parser_ligand_graph": sdf_path,
                    "reference_mmcif": reference_cif, "reference_ligand_sdf": reference_sdf, "reference_numbering": reference_mapping_path,
                    "confidence_json": pred_dir / "confidence_input_model_0.json"}
    result = {
        "schema_version": "cox-pilot-scientific-review-v1", "status": "reviewed_for_educational_comparison",
        "app_import_ready": True, "educational_comparison_ready": True, "independent_benchmark": False,
        "app_import_scope": "Labelled S-ibuprofen pose comparison only; heme coordination caveat must remain available. Not a pharmacological validation or a perfect full-complex model.",
        "author_acceptance": "pending",
        "review_scope": "Approved as this labelled retrospective educational comparison; viewer integration and author acceptance remain separate.",
        "sources": {name: {"root": "original-return" if path.is_relative_to(run_dir) else "repository",
                            "path": str(path.relative_to(run_dir) if path.is_relative_to(run_dir) else path.relative_to(repository)),
                            "sha256": sha(path)} for name, path in source_files.items()},
        "software": {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__},
        "safe_loading": {"pickle_files_loaded": [], "allow_pickle": False,
                         "processed_npz_keys_used": ["atoms","bonds","residues","chains"],
                         "confidence_npz_keys_used": ["plddt","pae","pde"]},
        "protein_alignment": {"selection_source": "comparison.json fit", "atom_count": len(points),
                              "input_position_range": [3,551], "expression_tags_in_fit": False,
                              "protein_ca_rmsd_angstrom": pose_rmsd(transform(x), y),
                              "max_ca_deviation_angstrom": float(ca_deviations.max()),
                              "median_ca_deviation_angstrom": float(np.median(ca_deviations)),
                              "reference_pocket_ca_rmsd_under_same_fit_angstrom": pose_rmsd(transform([xyz(pred_ca[p]) for p in pocket_positions]),
                                                                                          [xyz(reference_by_id[residue_map[p]["reference_ca_atom_site_id"]]) for p in pocket_positions]),
                              "reference_pocket_positions": pocket_positions,
                              "row_vector_transform": "aligned_xyz = original_xyz @ rotation + translation",
                              "rotation": rotation.tolist(), "translation_angstrom": translation.tolist(),
                              "determinant": float(np.linalg.det(rotation)), "scaling_or_reflection": False,
                              "ligand_in_fit_or_separately_fitted": False},
        "ligand_chemistry": {"source_graph": "parser SDF verified against typed NPZ bonds and atom order",
                             "heavy_atoms": 15, "bonds": 15, "formal_charge": Chem.GetFormalCharge(pred_mol),
                             "npz_atom_names_in_sdf_order": names, "sdf_npz_ordered_graph_equal": True,
                             "input_sdf_stereo_reassigned_from_its_conformer": chiral_records(input_mol,names),
                             "prediction_stereo_reassigned_from_original_mmcif": stereo_pred,
                             "second_algorithm_stereo": chiral_records(pred_alt,names),
                             "reference_stereo_reassigned_from_original_xyz": chiral_records(ref_mol,ref_names),
                             "input_sdf_smiles": Chem.MolToSmiles(input_mol, isomericSmiles=True),
                             "prediction_geometry_smiles": Chem.MolToSmiles(pred_mol, isomericSmiles=True),
                             "priority_order_for_heavy_triple": ["carboxyl_C20","aryl_C26","methyl_C31"],
                             "center_name": "C32", "input_triple_product_angstrom3": triple(input_xyz),
                             "prediction_triple_product_angstrom3": triple(ligand_xyz),
                             "near_planar_center": abs(triple(ligand_xyz)) < 0.2,
                             "coordinate_modification_for_stereo": False, "inherited_stereo_tags_removed": True,
                             "whole_protein_handedness_check": {"N_CA_C_CB_positive": sum(v>0 for v in triples), "negative": sum(v<0 for v in triples)}},
        "ligand_comparison": {"reference_frame": "4ph9:deposited", "heavy_atom_count": 15,
                              "centroid_displacement_angstrom": float(np.linalg.norm(moved_ligand.mean(0)-ref_lig_xyz.mean(0))),
                              "reference_dictionary_normalization": "COOH to COO- for graph comparison only; does not determine crystal protonation",
                              "comparison_only_changed_reference_oxygen": [ref_names[i] for i in charge_changed],
                              "carboxylate_resonance_forms_enumerated": resonance_count,
                              "chirality_respecting_mapping_count": len(strict_maps),
                              "chirality_respecting_pose_rmsd_angstrom": min(strict_rmsds) if strict_rmsds else None,
                              "chirality_respecting_status": "not_admissible_prediction_R_reference_S" if not strict_maps else "mapped",
                              "chirality_respecting_atom_mapping": atom_mapping,
                              "diagnostic_stereo_unrestricted_mapping_count": len(diagnostic_maps),
                              "diagnostic_stereo_unrestricted_min_rmsd_angstrom": best_rmsd,
                              "diagnostic_stereo_unrestricted_rmsd_range_angstrom": [diagnostics[0][0],diagnostics[-1][0]],
                              "diagnostic_atom_mapping": atom_mapping,
                              "all_diagnostic_mappings": [{"rmsd_angstrom": value,"reference_to_prediction_indices": list(mapping)} for value,mapping in diagnostics],
                              "interpretation": "The S-conserving value uses all 15 heavy atoms, full graph mapping and carboxylate resonance equivalence after protein-only alignment. There is no ligand fit."},
        "heme": heme_geometry,
        "contacts": {"prediction_ibuprofen_protein": predicted_contacts, "reference_ibuprofen_protein": reference_contacts,
                     "prediction_heme_protein": predicted_heme_contacts, "reference_heme_protein": reference_heme_contacts,
                     "carboxyl_oxygen_contacts": key_contacts},
        "confidence": {"reported_json": confidence, "processed_chain_index_to_name": {str(int(c["asym_id"])):str(c["name"]) for c in processed["chains"]},
                       "local": local_confidence,
                       "interpretation": "Structural confidence is not a measured affinity, stereochemical guarantee, or empirical probability that this binding pose is correct."},
        "limitations": ["One returned sample and one retrospectively known structure; no general model-quality inference.",
                        "Training exposure of the known reference structure is unresolved; this is not an independent benchmark.",
                        "Monomer with heme; no second protomer, crystallographic waters or glycans were predicted.",
                        "Input and original predicted coordinates agree on S chirality; no coordinates are repaired.",
                        "Heme Fe-His coordination differs materially from the experiment and is not approved as an accurate catalytic-geometry example.",
                        "Reference dictionary COOH and input COO- are compared with explicit heavy-atom/resonance normalization; this does not establish protonation.",
                        "No energies, affinity, inhibition or COX isoform selectivity are inferred.",
                        "Educational review is complete for this case; app integration and author acceptance remain separate."]}
    ring_names = ["CH" + c for c in "ABCD"] + [n + c for c in "ABCD" for n in ("N", "C1", "C2", "C3", "C4")]
    nitrogen_names = ["N" + c for c in "ABCD"]
    result["heme"]["planarity"] = {
        "ring_atom_names": ring_names,
        "prediction_ring24": plane_metrics([xyz(ph[n]) for n in ring_names], xyz(ph["FE"])),
        "reference_ring24": plane_metrics([xyz(rh[n]) for n in ring_names], xyz(rh["FE"])),
        "prediction_N4": plane_metrics([xyz(ph[n]) for n in nitrogen_names], xyz(ph["FE"])),
        "reference_N4": plane_metrics([xyz(rh[n]) for n in nitrogen_names], xyz(rh["FE"])),
        "interpretation": "Ring puckering is comparable; Fe is farther out of the N4 plane and farther from His than in the reference. This is a material limitation of the heme coordination, not a fully validated catalytic geometry.",
    }
    baseline_review_path = repository / "docs/pilots/20261202T211155Z-d6261d9c/scientific-review.json"
    if sha(baseline_review_path) != "a9b5119945327d90b9a9abfe2056da07d9b1d8f9eeaa98f221ecf5e3d6f6c79f":
        raise ValueError("Fixed first-run review changed")
    baseline = json.loads(baseline_review_path.read_text())
    result["comparison_with_first_run"] = {
        "source": str(baseline_review_path.relative_to(repository)), "sha256": sha(baseline_review_path),
        "protein_ca_rmsd_angstrom": baseline["protein_alignment"]["protein_ca_rmsd_angstrom"],
        "centroid_displacement_angstrom": baseline["ligand_comparison"]["centroid_displacement_angstrom"],
        "stereo_ignored_diagnostic_rmsd_angstrom": baseline["ligand_comparison"]["diagnostic_stereo_unrestricted_min_rmsd_angstrom"],
        "chirality_respecting_pose_rmsd_angstrom": None,
        "heme_named_heavy_atom_rmsd_angstrom": baseline["heme"]["named_heavy_atom_rmsd_angstrom"],
        "Fe_His_auth_A389_NE2_angstrom": baseline["heme"]["Fe_His_auth_A389_NE2_angstrom"]["prediction"],
        "interpretation": "The major improvement is S chirality. Not every geometric/confidence quantity improves. Baseline 0.806 A is not a valid S-pose RMSD and cannot support a percentage improvement claim.",
    }
    result["technical_validation"] = {"technical_success": technical["technical_success"], "issues": technical["issues"]}
    result["pose_check"] = {"basic_pose_checks_passed": pose["basic_pose_checks_passed"], "issues": pose["issues"], "geometry": pose["geometry"]}
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "technical-validation-rechecked.json").write_text(json.dumps(technical, indent=2, ensure_ascii=False)+"\n")
    (output_dir / "pose-check-rechecked.json").write_text(json.dumps(pose, indent=2, ensure_ascii=False)+"\n")
    (output_dir / "scientific-review.json").write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
    aligned_atoms = [{"prediction_atom_site_id":a["id"],"chain":a["label_asym_id"],"residue":a["label_seq_id"],"atom_name":a["label_atom_id"],
                      "element":a["type_symbol"],"original_xyz_angstrom":xyz(a).tolist(),"aligned_xyz_angstrom":transform(xyz(a)).tolist()} for a in predicted]
    (output_dir / "aligned-prediction-coordinates.json").write_text(json.dumps({"reference_frame":"4ph9:deposited","transform_source":"scientific-review.json protein_alignment",
                                                                                "geometry_repaired":False,"atoms":aligned_atoms},indent=2)+"\n")
    # This file uses the predicted coordinates and parser graph; input conformer is discarded.
    pred_mol.SetProp("_Name", "LIG1 actual predicted geometry; S confirmed; educational comparison")
    pred_mol.SetProp("ATOM_NAMES_JSON", json.dumps(names))
    pred_mol.SetProp("COORDINATE_SOURCE", "original prediction input_model_0.cif, chain L; no optimization")
    sdf_export = output_dir / "predicted-ligand-original-geometry.sdf"
    writer=Chem.SDWriter(str(sdf_export));writer.SetForceV3000(True);writer.write(pred_mol);writer.close()
    exported = one_sdf(sdf_export)
    sdf_delta = float(np.max(np.abs(np.asarray(exported.GetConformer().GetPositions()) - ligand_xyz)))
    if sdf_delta > 1e-8:
        raise ValueError("Analysis SDF export changed source coordinate precision")
    result["actual_geometry_sdf_export"] = {"file":sdf_export.name,"format":"V3000","max_coordinate_delta_angstrom":sdf_delta,"sha256":sha(sdf_export)}
    (output_dir / "scientific-review.json").write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory", type=Path, required=True)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    result = review(args.run_directory.resolve(), args.repository.resolve(), args.output_dir.resolve())
    print(json.dumps({"protein_ca_rmsd_angstrom": result["protein_alignment"]["protein_ca_rmsd_angstrom"],
                      "ligand_stereo": result["ligand_chemistry"]["prediction_stereo_reassigned_from_original_mmcif"],
                      "chirality_respecting_rmsd": result["ligand_comparison"]["chirality_respecting_pose_rmsd_angstrom"],
                      "centroid_displacement": result["ligand_comparison"]["centroid_displacement_angstrom"],
                      "heme": result["heme"], "local_confidence":result["confidence"]["local"],
                      "educational_comparison_ready": result["educational_comparison_ready"]}, indent=2))


if __name__ == "__main__":
    main()
