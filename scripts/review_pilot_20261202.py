#!/usr/bin/env python3
"""Reproduce the scientific review of the fixed 20261202 COX pilot.

No pickle is read. NPZ access is restricted to named, typed arrays and uses
allow_pickle=False. No structure is optimized, reflected, or ligand-fitted.
Only analysis files in --output-dir are written. This is not app approval.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cif_atoms(path):
    cif = MMCIF2Dict(str(path))
    keys = [k for k in cif if k.startswith("_atom_site.")]
    return [{k.split(".", 1)[1]: cif[k][i] for k in keys} for i in range(len(cif[keys[0]]))]


def xyz(atom):
    return np.array([float(atom["Cartn_" + axis]) for axis in "xyz"], dtype=float)


def load_safe_arrays(path, names):
    result = {}
    with np.load(path, allow_pickle=False) as archive:
        for name in names:
            value = archive[name]
            if value.dtype.hasobject:
                raise ValueError(f"Object array refused: {path.name}:{name}")
            result[name] = value.copy()
    return result


def one_sdf(path):
    supplier = Chem.SDMolSupplier(str(path), sanitize=True, removeHs=False, strictParsing=True)
    if len(supplier) != 1 or supplier[0] is None:
        raise ValueError(f"Exactly one valid SDF record required: {path.name}")
    mol = supplier[0]
    if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        raise ValueError("The review requires an explicit heavy-atom graph without coordinate hydrogens")
    return mol


def stereo_from_xyz(graph, coordinates, alternate=False):
    mol = Chem.Mol(graph)
    Chem.RemoveStereochemistry(mol)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(coordinates):
        conf.SetAtomPosition(i, [float(v) for v in point])
    mol.AddConformer(conf, assignId=True)
    if alternate:
        Chem.AssignAtomChiralTagsFromStructure(mol, confId=0, replaceExistingTags=True)
    else:
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    if not np.array_equal(np.asarray(mol.GetConformer().GetPositions()), np.asarray(coordinates)):
        raise ValueError("Coordinate mutation during stereo assignment")
    return mol


def chiral_records(mol, names):
    result = []
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            result.append({"index_zero_based": atom.GetIdx(), "atom_name": names[atom.GetIdx()],
                           "cip": atom.GetProp("_CIPCode")})
    return result


def pose_rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def carboxylate_comparison_copy(reference):
    """Normalize dictionary COOH to COO− only for heavy-atom correspondence.

    This does not assign experimental protonation or modify any source file.
    """
    mol = Chem.Mol(reference)
    changed = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == 0 and atom.GetTotalNumHs() == 1:
            atom.SetFormalCharge(-1)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
            changed.append(atom.GetIdx())
    if len(changed) != 1:
        raise ValueError("Expected exactly one dictionary carboxylic-acid oxygen")
    Chem.SanitizeMol(mol)
    return stereo_from_xyz(mol, np.asarray(reference.GetConformer().GetPositions())), changed


def mappings_with_resonance(reference, prediction, use_chirality):
    mappings = set()
    supplier = Chem.ResonanceMolSupplier(reference)
    for resonance in supplier:
        # ResonanceMolSupplier exposes Kekule bonds; normalize aromatic typing
        # before matching to the sanitized predicted graph.
        Chem.SanitizeMol(resonance)
        for mapping in prediction.GetSubstructMatches(resonance, uniquify=False,
                                                      useChirality=use_chirality, maxMatches=10000):
            if len(mapping) == reference.GetNumAtoms() and len(set(mapping)) == len(mapping):
                mappings.add(tuple(mapping))
    return sorted(mappings), len(supplier)


def row_description(atom, mapping_by_position=None):
    output = {"atom_site_id": atom["id"], "chain": atom["label_asym_id"],
              "component": atom["label_comp_id"], "atom_name": atom["label_atom_id"],
              "auth_seq_id": atom["auth_seq_id"], "element": atom["type_symbol"]}
    if mapping_by_position is not None and atom["label_asym_id"] == "A":
        pos = int(atom["label_seq_id"])
        output["input_position"] = pos
        output["reference_auth_seq_id"] = mapping_by_position[pos]["reference_auth_seq_id"]
    return output


def contacts_and_clashes(ligand, protein, mapping_by_position=None, excluded_coordination=()):
    """Distance/VDW diagnostics, not hydrogen-bond or energetic assignments."""
    lx, px = np.array([xyz(a) for a in ligand]), np.array([xyz(a) for a in protein])
    distances = np.linalg.norm(lx[:, None, :] - px[None, :, :], axis=2)
    table = Chem.GetPeriodicTable()
    lr = np.array([table.GetRvdw(a["type_symbol"].capitalize()) for a in ligand])
    pr = np.array([table.GetRvdw(a["type_symbol"].capitalize()) for a in protein])
    overlaps = lr[:, None] + pr[None, :] - distances
    excluded = set(excluded_coordination)
    candidates, coordination = [], []
    for i, j in zip(*np.where((overlaps > 0.4) | (distances < 2.0))):
        a, b = ligand[i], protein[j]
        item = {"ligand_atom": row_description(a), "protein_atom": row_description(b, mapping_by_position),
                "distance_angstrom": float(distances[i, j]), "vdw_overlap_angstrom": float(overlaps[i, j])}
        if (a["id"], b["id"]) in excluded:
            item["classification"] = "expected_Fe_His_coordination_excluded_from_clash_counts"
            coordination.append(item)
            continue
        polar = a["type_symbol"].upper() in {"N", "O", "S"} and b["type_symbol"].upper() in {"N", "O", "S"}
        metal = "FE" in {a["type_symbol"].upper(), b["type_symbol"].upper()}
        item["classification"] = ("metal_radius_overlap_not_a_valid_covalent_clash_call" if metal else
                                   "short_polar_contact_not_automatically_a_clash" if polar else "candidate_nonpolar_overlap")
        candidates.append(item)
    candidates.sort(key=lambda c: c["distance_angstrom"])
    residues = {}
    for j, atom in enumerate(protein):
        residue_key = (atom["label_asym_id"], atom["label_seq_id"], atom["auth_seq_id"])
        i = int(np.argmin(distances[:, j]))
        if residue_key not in residues or distances[i, j] < residues[residue_key]["distance_angstrom"]:
            residues[residue_key] = {"protein_atom": row_description(atom, mapping_by_position),
                                     "ligand_atom": row_description(ligand[i]),
                                     "distance_angstrom": float(distances[i, j])}
    minima = sorted(residues.values(), key=lambda c: c["distance_angstrom"])
    return {"scope": "heavy atoms of this ligand versus protein chain A only; no added hydrogens",
            "minimum_distance_angstrom": float(distances.min()),
            "heavy_atom_pair_counts": {str(cutoff): int(np.sum(distances <= cutoff)) for cutoff in (3.0, 3.5, 4.0, 5.0)},
            "residue_minimum_distances_within_5_angstrom": [v for v in minima if v["distance_angstrom"] <= 5.0],
            "vdw_overlap_threshold_angstrom": 0.4,
            "candidate_overlap_count": len(candidates),
            "unexcluded_heavy_pairs_below_2_angstrom": sum(c["distance_angstrom"] < 2.0 for c in candidates),
            "overlap_candidates": candidates, "excluded_expected_metal_coordination": coordination,
            "interpretation": "VDW radii and 0.4 A overlap are broad flags; short polar contacts can be favorable. These are not validated clash scores or hydrogen-bond/energy calculations."}


def review(run_dir, repository, output_dir):
    if output_dir.resolve().is_relative_to(run_dir.resolve()):
        raise ValueError("Review output must remain outside the original run directory")
    manifest = json.loads((run_dir / "run-manifest.json").read_text())
    if manifest.get("run_id") != "20261202T211155Z-d6261d9c":
        raise ValueError("This fixed-case reproducer is for pilot 20261202T211155Z-d6261d9c only")
    pred_dir = run_dir / "run" / "boltz_results_input" / "predictions" / "input"
    prediction_path = pred_dir / "input_model_0.cif"
    if sha(prediction_path) != "859a4a6485100165a1b5374e43e8df47a1686f43ba8a9e429c4988cc9463d43c":
        raise ValueError("The original fixed-case prediction has changed")
    comparison_path = run_dir / "input-package" / "comparison.json"
    residue_map_path = run_dir / "input-package" / "residue-map.json"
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
    best_rmsd, best_mapping = diagnostics[0]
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
        "schema_version": "cox-pilot-scientific-review-v1", "status": "reviewed_with_material_stereo_mismatch",
        "app_import_ready": False, "scientific_approval": False, "independent_benchmark": False,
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
                              "diagnostic_stereo_unrestricted_mapping_count": len(diagnostic_maps),
                              "diagnostic_stereo_unrestricted_min_rmsd_angstrom": best_rmsd,
                              "diagnostic_stereo_unrestricted_rmsd_range_angstrom": [diagnostics[0][0],diagnostics[-1][0]],
                              "diagnostic_atom_mapping": atom_mapping,
                              "all_diagnostic_mappings": [{"rmsd_angstrom": value,"reference_to_prediction_indices": list(mapping)} for value,mapping in diagnostics],
                              "interpretation": "The stereo-unrestricted value diagnoses spatial placement only. It is not a successful S-ibuprofen pose RMSD and cannot satisfy the predefined chemistry-aware criterion."},
        "heme": heme_geometry,
        "contacts": {"prediction_ibuprofen_protein": predicted_contacts, "reference_ibuprofen_protein": reference_contacts,
                     "prediction_heme_protein": predicted_heme_contacts, "reference_heme_protein": reference_heme_contacts,
                     "carboxyl_oxygen_contacts": key_contacts},
        "confidence": {"reported_json": confidence, "processed_chain_index_to_name": {str(int(c["asym_id"])):str(c["name"]) for c in processed["chains"]},
                       "local": local_confidence,
                       "interpretation": "Structural confidence is not a measured affinity, stereochemical guarantee, or empirical probability that this binding pose is correct."},
        "limitations": ["One returned sample and one retrospectively known structure; no general model-quality inference.",
                        "Monomer with heme; no second protomer, crystallographic waters or glycans were predicted.",
                        "Original S-input chemical graph and actual predicted R-coordinate geometry disagree; no coordinates are repaired.",
                        "Reference dictionary COOH and input COO- are compared with explicit heavy-atom/resonance normalization; this does not establish protonation.",
                        "No energies, affinity, inhibition or COX isoform selectivity are inferred.",
                        "A technical validator passing does not provide scientific or app-import approval."]}
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "scientific-review.json").write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
    aligned_atoms = [{"prediction_atom_site_id":a["id"],"chain":a["label_asym_id"],"residue":a["label_seq_id"],"atom_name":a["label_atom_id"],
                      "element":a["type_symbol"],"original_xyz_angstrom":xyz(a).tolist(),"aligned_xyz_angstrom":transform(xyz(a)).tolist()} for a in predicted]
    (output_dir / "aligned-prediction-coordinates.json").write_text(json.dumps({"reference_frame":"4ph9:deposited","transform_source":"scientific-review.json protein_alignment",
                                                                                "geometry_repaired":False,"atoms":aligned_atoms},indent=2)+"\n")
    # This file uses the predicted coordinates and parser graph; input conformer is discarded.
    pred_mol.SetProp("_Name", "LIG1 actual predicted geometry; R detected; NOT approved S-ibuprofen")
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
    report = f"""# Erster COX-Boltz-2-Pilot: wissenschaftliche Rücklaufprüfung

## Hauptbefund

Die vorhergesagte Proteinstruktur und die räumliche Ligandenlage liegen nahe an der experimentellen Referenz 4PH9. **Die tatsächliche Ibuprofen-Geometrie besitzt jedoch R-Konfiguration, obwohl S-Ibuprofenat eingegeben wurde.** Der Lauf erhält deshalb keine wissenschaftliche oder App-Import-Freigabe. Die gute räumliche Überlagerung hebt den Stereofehler nicht auf.

## Vorgegebener Vergleich und Ergebnisse

Der Vergleich verwendet unverändert die 549 Cα-Paare aus `input-package/comparison.json` (Inputpositionen 3–551; die beiden Expressionstag-Reste bleiben außerhalb des Fits). Ein starrer Kabsch-Fit mit Determinante +1 liefert die einzige Transformation. Dieselbe Rotation/Translation wird auf alle vorhergesagten Atome angewandt. Es gibt keinen gesonderten Liganden- oder Hämfit, keine Skalierung und keine Spiegelung.

| Größe | Ergebnis |
|---|---:|
| Protein-Cα-RMSD, vorgegebene 549 Paare | {result['protein_alignment']['protein_ca_rmsd_angstrom']:.6f} Å |
| Cα-RMSD der 18 Referenztaschenreste unter demselben Fit | {result['protein_alignment']['reference_pocket_ca_rmsd_under_same_fit_angstrom']:.6f} Å |
| Ligand-Schwerpunktabweichung | {result['ligand_comparison']['centroid_displacement_angstrom']:.6f} Å |
| Zulässige Stereochemie respektierende Ligandenabbildungen | {len(strict_maps)} |
| Regulärer Liganden-Pose-RMSD | **Nicht zulässig / null** |
| Rein geometrischer Diagnose-RMSD bei ausdrücklich ignorierter R/S-Differenz | {best_rmsd:.6f} Å |
| Häm-RMSD, 43 anhand CCD-Namen zugeordnete Schweratome | {heme_geometry['named_heavy_atom_rmsd_angstrom']:.6f} Å |
| Fe-Positionsabweichung | {heme_geometry['Fe_position_deviation_angstrom']:.6f} Å |

Der geometrische Diagnosewert wählt das Minimum aus {len(diagnostic_maps)} chemischen Symmetrie-/Carboxylatresonanz-Abbildungen ohne Ligandennachfit. **Er ist kein erfolgreicher S-Ibuprofen-Pose-RMSD.** Für die reine Schweratomkorrespondenz wurde die neutrale Referenz-Wörterbuchform ausdrücklich zu einer Carboxylatform normalisiert; die experimentelle Protonierung wird dadurch nicht bestimmt.

## Stereochemischer Beleg

Der Graph aus `chemistry/parsed-LIG1.sdf` stimmt bei allen 15 Atomen und 15 Bindungen einschließlich Aromatik exakt mit den gezielt geladenen typisierten NPZ-Daten überein. Die SDF-Atomfolge wird über diese NPZ-Namen an die vorhergesagten mmCIF-Atome gebunden. Der SDF-Eingabekonformer wurde vollständig verworfen; sämtliche Stereotags wurden vor Einsetzen der originalen Vorhersagekoordinaten entfernt.

`AssignStereochemistryFrom3D` und der getrennte RDKit-Pfad `AssignAtomChiralTagsFromStructure`, jeweils mit nachfolgender CIP-Zuweisung, ergeben **R an L:C32**. Die Input-SDF-Geometrie ergibt S. Das vorzeichenbehaftete Produkt der CIP-priorisierten Schweratomvektoren C20–C32, C26–C32 und C31–C32 beträgt im Input {triple(input_xyz):.6f} Å³ und in der Vorhersage {triple(ligand_xyz):.6f} Å³. Das Zentrum ist damit nicht annähernd planar. Die 514 auswertbaren Protein-N–CA–C–CB-Tetraeder besitzen übereinstimmende Händigkeit; eine Spiegelung des ganzen Komplexes erklärt den Ligandenbefund nicht.

## Häm und Kontakte

Fe–His389-NE2 (hier ausdrücklich **auth A389**, Inputposition 357) liegt bei {heme_geometry['Fe_His_auth_A389_NE2_angstrom']['prediction']:.3f} Å gegenüber {heme_geometry['Fe_His_auth_A389_NE2_angstrom']['reference']:.3f} Å in der Referenz. Die vier Fe–Porphyrin-N-Abstände liegen in der Vorhersage zwischen 2,009 und 2,040 Å. Diese Koordinationsgeometrie wird nicht als gewöhnlicher sterischer Konflikt gewertet. Eine Fe-Oxidationsstufe wird nicht abgeleitet.

Der kürzeste Ibuprofen–Protein-Schweratomabstand beträgt {predicted_contacts['minimum_distance_angstrom']:.3f} Å. In dieser groben Prüfung gibt es für den Liganden keine Überschneidungsflags über 0,4 Å und keine intermolekularen Schweratompaare unter 2,0 Å. Das ist keine umfassende Geometrievalidierung. Die Referenz selbst hat einen kurzen polaren O–O-Kontakt von {reference_contacts['minimum_distance_angstrom']:.3f} Å; ein kleiner Abstand ist nicht automatisch ein Fehler.

Die Carboxylgruppe liegt weiterhin bei den historischen Kontaktresten Arg120 und Tyr355. Die geprüfte Zuordnung verwendet **auth A121 / Input89** für Arg120 und **auth A356 / Input324** für Tyr355. Beispielabstände: O18–Arg-NE 2,767 Å, O19–Arg-NH2 2,913 Å und O19–Tyr-OH 2,751 Å. Ohne Wasserstoff- und Protonierungsanalyse werden daraus keine bewiesenen Wasserstoffbrücken oder Bindungsenergien gemacht.

## Konfidenz und Aussagegrenzen

Mittleres pLDDT: Protein {local_confidence['A_protein']['mean_plddt']:.4f}, Ibuprofen {local_confidence['L_ibuprofen']['mean_plddt']:.4f}, Häm {local_confidence['H_heme']['mean_plddt']:.4f}. Das aggregierte ipTM beträgt {confidence['iptm']:.4f}. Diese Werte sind Modellkonfidenzen; der hohe Gesamtwert garantiert die Stereochemie nicht. Die paarweisen Interfacewerte sind richtungsabhängig und im JSON unverändert abgelegt.

Dieser einzelne, retrospektive Vergleich erlaubt keine allgemeine Aussage über die Qualität von Boltz-2 oder über Affinität, Hemmung und COX-Selektivität. Es wurde ein Monomer mit Häm modelliert; zweite Proteinkette, Kristallwasser und Glykane sind nicht enthalten. Es wurde keine weitere GPU-Rechnung ausgelöst und keine Vorhersagegeometrie korrigiert.

## Nachvollziehbarkeit

- `scientific-review.json`: vollständige Werte, Atomkorrespondenzen, Transformation, Kontakte, Annahmen und SHA-256 der verwendeten Quellen.
- `aligned-prediction-coordinates.json`: abgeleitete Koordinaten im Referenzrahmen; der ursprüngliche Vorhersagebestand bleibt unverändert.
- `predicted-ligand-original-geometry.sdf`: tatsächliche Vorhersagegeometrie mit verifiziertem Parsergraph, neu erkannter R-Konfiguration und unveränderter Koordinatenpräzision.
- `scripts/review_pilot_20261202.py`: reproduzierbarer Aufruf mit `--run-directory`, `--repository` und `--output-dir`; keine Pickles, ausschließlich gezielte NPZ-Arrays mit `allow_pickle=False`.

Die experimentelle Referenz und ihre Quellen sind im vorhandenen 4PH9-Datensatz dokumentiert: https://www.rcsb.org/structure/4PH9 und DOI 10.2210/pdb4PH9/pdb. Diese Analyse verwendet den archivierten lokalen Quellstand; es wurden keine neuen Referenzdaten nachgeladen.
"""
    (output_dir / "scientific-review.md").write_text(report)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory",type=Path,required=True)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    args=parser.parse_args()
    result=review(args.run_directory.resolve(),args.repository.resolve(),args.output_dir.resolve())
    print(json.dumps({"protein_ca_rmsd_angstrom":result["protein_alignment"]["protein_ca_rmsd_angstrom"],
                      "ligand_stereo":result["ligand_chemistry"]["prediction_stereo_reassigned_from_original_mmcif"],
                      "chirality_respecting_rmsd":result["ligand_comparison"]["chirality_respecting_pose_rmsd_angstrom"],
                      "diagnostic_stereo_unrestricted_rmsd":result["ligand_comparison"]["diagnostic_stereo_unrestricted_min_rmsd_angstrom"],
                      "heme":result["heme"],"app_import_ready":False},indent=2))


if __name__=="__main__":
    main()
