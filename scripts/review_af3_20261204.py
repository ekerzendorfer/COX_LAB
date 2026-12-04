#!/usr/bin/env python3
"""Reproduce the fixed AlphaFold Server COX-2/IBP/HEM classroom review.

Consumes the unmodified user return ZIP; never executes its contents. All five
returned models are evaluated. The server's model_0 is selected before seeing
reference agreement, and every atom receives only its protein-fit transform.
No minimisation, ligand fit, reflection or new prediction is performed.
"""
from __future__ import annotations

import argparse
from collections import Counter
import copy
import hashlib
import json
from pathlib import Path, PurePosixPath
import tempfile
import zipfile

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase

from review_pilot_20261202 import (
    sha, cif_atoms, xyz, one_sdf, stereo_from_xyz, chiral_records,
    pose_rmsd, carboxylate_comparison_copy, mappings_with_resonance,
    contacts_and_clashes,
)
from build_comparison_data import light_atom, null, make_contacts


ROOT = Path(__file__).resolve().parents[1]
PREFIX = "fold_cox_2_hem_ibuprofen"
ARCHIVE_SHA256 = "8312beffad280ad4109076271cc0b2bcc2917a0ec6892d42bae620abcc4262e7"
DOCS = Path("docs/af3/20261204-cox2-ibuprofen")
DATA = Path("data/af3/v0.5d")
NORMALIZATION_NOTE = (
    "For a common heavy-atom spatial comparison, temporary copies of BOTH IBP "
    "graphs are converted from dictionary COOH to COO− solely to enumerate "
    "equivalent oxygen correspondences. All source atoms, bonds, charges and "
    "coordinates remain unchanged. This is not a claim that the AF3 input was "
    "anionic or that protonation has been experimentally established. The "
    "strict neutral-acid graph result is reported separately."
)


def write_json(path, value, compact=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                              indent=None if compact else 2,
                              separators=(",", ":") if compact else None) + "\n", encoding="utf-8")


def records(cif, category):
    keys = [k for k in cif if k.startswith(category + ".")]
    return [{k.split(".", 1)[1]: cif[k][i] for k in keys}
            for i in range(len(cif[keys[0]]))] if keys else []


def fit_protein(atoms, comparison, residue_map, reference_by_id):
    ca = {int(a["label_seq_id"]): a for a in atoms
          if a["label_asym_id"] == "A" and a["label_atom_id"] == "CA"}
    points = comparison["fit"]["reference_points"]
    if len(ca) != 551 or len(points) != 549:
        raise ValueError("Fixed 551-residue protein / 549-CA fit changed")
    for point in points:
        pos = point["input_position"]
        row = residue_map[pos]
        if (row["is_expression_tag"]
                or row["reference_ca_atom_site_id"] != point["atom_site_id"]
                or ca[pos]["label_comp_id"] != row["residue_name"]
                or not np.array_equal(xyz(reference_by_id[point["atom_site_id"]]), point["xyz_angstrom"])):
            raise ValueError("Protein correspondence or fixed reference coordinates differ")
    x = np.array([xyz(ca[p["input_position"]]) for p in points])
    y = np.array([p["xyz_angstrom"] for p in points])
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    proper = np.eye(3)
    proper[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ proper @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    if abs(np.linalg.det(rotation) - 1) > 1e-10:
        raise ValueError("Improper protein transformation")
    moved = x @ rotation + translation
    return {
        "atom_count": 549, "input_position_range": [3, 551],
        "selection_source": "data/pilots/4ph9-boltz2/v0.4a/comparison.json fit",
        "protein_ca_rmsd_angstrom": pose_rmsd(moved, y),
        "max_ca_deviation_angstrom": float(np.linalg.norm(moved - y, axis=1).max()),
        "rotation": rotation.tolist(), "translation_angstrom": translation.tolist(),
        "row_vector_transform": "aligned_xyz = original_xyz @ rotation + translation",
        "determinant": float(np.linalg.det(rotation)),
        "expression_tags_in_fit": False, "ligand_in_fit_or_separately_fitted": False,
        "scaling_or_reflection": False,
    }


def bond_geometry(mol, names, ref_mol):
    xyzs = np.asarray(mol.GetConformer().GetPositions())
    refs = np.asarray(ref_mol.GetConformer().GetPositions())
    rows = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        rows.append({"atoms": [names[i], names[j]], "order": b.GetBondTypeAsDouble(),
                     "aromatic": b.GetIsAromatic(),
                     "prediction_angstrom": float(np.linalg.norm(xyzs[i] - xyzs[j])),
                     "reference_angstrom": float(np.linalg.norm(refs[i] - refs[j]))})
    ring = [i for i, a in enumerate(mol.GetAtoms()) if a.GetIsAromatic()]
    centered = xyzs[ring] - xyzs[ring].mean(0)
    _, _, axes = np.linalg.svd(centered, full_matrices=False)
    planarity = float(np.sqrt(np.mean((centered @ axes[-1]) ** 2)))
    severe = [r for r in rows if r["prediction_angstrom"] < 0.9 or r["prediction_angstrom"] > 1.8]
    return {"heavy_bonds": rows, "aromatic_ring_plane_rms_angstrom": planarity,
            "broad_bond_length_flags": severe,
            "scope": "Broad C/C or C/O heavy-bond diagnostics; not a force-field or crystallographic restraint validation."}


def review_model(index, original, repository, context):
    path = original / f"{PREFIX}_model_{index}.cif"
    cif = MMCIF2Dict(str(path))
    atoms = cif_atoms(path)
    proteins = [a for a in atoms if a["label_asym_id"] == "A"]
    ligands = [a for a in atoms if a["label_asym_id"] == "B"]
    hemes = [a for a in atoms if a["label_asym_id"] == "C"]
    if len(atoms) != 4531 or len(proteins) != 4473 or len(ligands) != 15 or len(hemes) != 43:
        raise ValueError("Unexpected fixed AF3 chain inventory")
    terminal_oxygen = [a for a in proteins if a["label_atom_id"] == "OXT"]
    if len(terminal_oxygen) != 1 or terminal_oxygen[0]["label_seq_id"] != "551":
        raise ValueError("Expected one retained terminal OXT at input position 551")
    if any(a["label_comp_id"] != "IBP" for a in ligands) or any(a["label_comp_id"] != "HEM" for a in hemes):
        raise ValueError("Ligand identity differs")
    if any(a["type_symbol"] == "H" for a in atoms):
        raise ValueError("Unexpected coordinate hydrogens")
    components = {c["id"]: c for c in records(cif, "_chem_comp")}
    if components["IBP"]["formula"] != "C13 H18 O2":
        raise ValueError("Output IBP formula changed")
    declared = Chem.MolFromSmiles(components["IBP"]["pdbx_smiles"])
    graph = context["graph"]
    if Chem.MolToSmiles(declared, isomericSmiles=True) != Chem.MolToSmiles(graph, isomericSmiles=True):
        raise ValueError("AF3 declared IBP chemical graph differs from archived CCD/SDF")
    names = context["names"]
    lig_by_name = {a["label_atom_id"]: a for a in ligands}
    if set(lig_by_name) != set(names):
        raise ValueError("AF3 CCD IBP names differ from CCD graph")
    ligand_xyz = np.array([xyz(lig_by_name[n]) for n in names])
    predicted_graph = stereo_from_xyz(graph, ligand_xyz)
    stereo = chiral_records(predicted_graph, names)
    alternate = chiral_records(stereo_from_xyz(graph, ligand_xyz, alternate=True), names)
    if stereo != alternate or stereo != [{"index_zero_based": 5, "atom_name": "C6", "cip": "S"}]:
        raise ValueError("S configuration not independently confirmed")
    alignment = fit_protein(atoms, context["comparison"], context["residue_map"], context["reference_by_id"])
    rotation, translation = np.array(alignment["rotation"]), np.array(alignment["translation_angstrom"])
    transform = lambda coordinates: np.asarray(coordinates) @ rotation + translation
    aligned_ligand = transform(ligand_xyz)
    strict_maps, strict_resonance_count = mappings_with_resonance(context["reference_graph"], predicted_graph, True)
    strict = sorted((pose_rmsd(aligned_ligand[list(m)], context["reference_xyz"]), m) for m in strict_maps)
    normalized_prediction, prediction_changed = carboxylate_comparison_copy(predicted_graph)
    normalized_reference, reference_changed = carboxylate_comparison_copy(context["reference_graph"])
    normalized_maps, normalized_resonance_count = mappings_with_resonance(normalized_reference, normalized_prediction, True)
    normal = sorted((pose_rmsd(aligned_ligand[list(m)], context["reference_xyz"]), m) for m in normalized_maps)
    if not strict or not normal:
        raise ValueError("No complete stereochemistry-aware ligand correspondence")

    def mapping_rows(mapping):
        return [{"reference_atom_name": names[i],
                 "reference_atom_site_id": context["ref_points"][names[i]]["atom_site_id"],
                 "prediction_atom_name": names[j], "prediction_atom_site_id": lig_by_name[names[j]]["id"],
                 "reference_xyz_angstrom": context["reference_xyz"][i].tolist(),
                 "prediction_aligned_xyz_angstrom": aligned_ligand[j].tolist(),
                 "deviation_angstrom": float(np.linalg.norm(aligned_ligand[j] - context["reference_xyz"][i]))}
                for i, j in enumerate(mapping)]

    normal_mapping = mapping_rows(normal[0][1])
    oxygen_name = next(r["prediction_atom_name"] for r in normal_mapping if r["reference_atom_name"] == "O2")
    ref_protein = context["ref_protein"]
    rowmap = context["residue_map"]
    hotspots = context["hotspots"]
    contacts = []
    for historical_id, atom_name in (("Arg120", "NH2"), ("Tyr355", "OH")):
        auth_id = hotspots[historical_id]["auth_seq_id"]
        pa = next(a for a in proteins if rowmap[int(a["label_seq_id"])]["reference_auth_seq_id"] == auth_id and a["label_atom_id"] == atom_name)
        ra = next(a for a in ref_protein if a["auth_seq_id"] == auth_id and a["label_atom_id"] == atom_name)
        reference_oxygen = context["reference_by_id"][context["ref_points"]["O2"]["atom_site_id"]]
        contacts.append({"historical_id": historical_id, "protein_atom_name": atom_name,
                         "protein_input_position": int(pa["label_seq_id"]), "reference_auth_seq_id": auth_id,
                         "prediction_ligand_atom": oxygen_name, "reference_ligand_atom": "O2",
                         "prediction_distance_angstrom": float(np.linalg.norm(xyz(pa) - xyz(lig_by_name[oxygen_name]))),
                         "reference_distance_angstrom": float(np.linalg.norm(xyz(ra) - xyz(reference_oxygen))),
                         "all_prediction_oxygen_distances_angstrom": {n: float(np.linalg.norm(xyz(pa) - xyz(lig_by_name[n]))) for n in ("O1", "O2")},
                         "correspondence_basis": "whole-ligand S-aware heavy-atom geometry mapping with explicit COOH→COO− graph-copy normalization; never choose a shortest contact separately"})
    ph = {a["label_atom_id"]: a for a in hemes}
    rh = context["ref_heme"]
    if set(ph) != set(rh):
        raise ValueError("HEM atom names differ")
    his = next(a for a in proteins if rowmap[int(a["label_seq_id"])]["reference_auth_seq_id"] == "389" and a["label_atom_id"] == "NE2")
    ref_his = next(a for a in ref_protein if a["auth_seq_id"] == "389" and a["label_atom_id"] == "NE2")
    heme_names = sorted(ph)
    heme = {
        "named_heavy_atom_rmsd_angstrom": pose_rmsd(transform([xyz(ph[n]) for n in heme_names]), np.array([xyz(rh[n]) for n in heme_names])),
        "atom_count": 43, "ligand_or_heme_refit": False,
        "Fe_position_deviation_angstrom": float(np.linalg.norm(transform(xyz(ph["FE"])) - xyz(rh["FE"]))),
        "Fe_His_auth_A389_NE2_angstrom": {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(his))),
                                           "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(ref_his)))},
        "Fe_porphyrin_N_distances_angstrom": {n: {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(ph[n]))),
                                                    "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(rh[n])))} for n in ("NA", "NB", "NC", "ND")},
    }
    contact_checks = contacts_and_clashes(ligands, proteins, rowmap)
    heme_checks = contacts_and_clashes(hemes, proteins, rowmap, [(ph["FE"]["id"], his["id"])])
    summary = json.loads((original / f"{PREFIX}_summary_confidences_{index}.json").read_text())
    full = json.loads((original / f"{PREFIX}_full_data_{index}.json").read_text())
    if full["atom_chain_ids"] != [a["label_asym_id"] for a in atoms]:
        raise ValueError("Full confidence atom order differs from mmCIF")
    atom_plddt = np.array(full["atom_plddts"], dtype=float)
    cif_plddt = np.array([float(a["B_iso_or_equiv"]) for a in atoms])
    ligand_mask = np.array(full["atom_chain_ids"]) != "A"
    if not np.allclose(atom_plddt[ligand_mask], cif_plddt[ligand_mask], atol=0.0051, rtol=0):
        raise ValueError("Ligand confidence differs from mmCIF pLDDT")
    # This return contains small backbone-only confidence differences between
    # full_data and mmCIF. Preserve and disclose both sources, never silently
    # make them equal. Reported atom means below use full_data.
    confidence_source_difference = {
        "maximum_absolute_difference_plddt_points": float(np.max(np.abs(atom_plddt - cif_plddt))),
        "mean_absolute_difference_plddt_points": float(np.mean(np.abs(atom_plddt - cif_plddt))),
        "ligand_and_heme_match_within_output_precision": True,
        "local_mean_source": "full_data atom_plddts; displayed per-atom b_factor retained verbatim from mmCIF",
    }
    pae = np.array(full["pae"], dtype=float)
    if pae.shape != (609, 609):
        raise ValueError("Unexpected PAE dimensions")
    local = {}
    for chain, label in (("A", "protein"), ("B", "ibuprofen"), ("C", "heme")):
        values = atom_plddt[np.array(full["atom_chain_ids"]) == chain]
        local[label] = {"heavy_atom_count": int(len(values)), "mean_atom_plddt": float(values.mean()),
                        "minimum_atom_plddt": float(values.min()), "maximum_atom_plddt": float(values.max())}
    pocket_auth = {v["protein_atom"]["auth_seq_id"] for v in context["reference_contacts"]["residue_minimum_distances_within_5_angstrom"]}
    pocket_positions = sorted(r["input_position"] for r in rowmap.values() if r["reference_auth_seq_id"] in pocket_auth)
    pocket_tokens = [i for i, (c, p) in enumerate(zip(full["token_chain_ids"], full["token_res_ids"], strict=True)) if c == "A" and p in pocket_positions]
    ligand_tokens = [i for i, c in enumerate(full["token_chain_ids"]) if c == "B"]
    local["reference_pocket_to_ligand_pae_mean_angstrom"] = float(pae[np.ix_(pocket_tokens, ligand_tokens)].mean())
    local["ligand_to_reference_pocket_pae_mean_angstrom"] = float(pae[np.ix_(ligand_tokens, pocket_tokens)].mean())
    local["reference_pocket_input_positions"] = pocket_positions
    local["pocket_definition"] = "Reference-chain A residues with a heavy atom within 5 Å of reference IBP, fixed before examining prediction quality."
    return {
        "model_index": index, "filename": path.name, "sha256": sha(path),
        "server_model_name": cif.get("_ma_model_list.model_name", [None])[0],
        "model_build": cif.get("_software.version", [None])[0],
        "inventory": {"atoms": 4531, "protein_atoms": 4473, "protein_residues": 551,
                      "ibuprofen_atoms": 15, "heme_atoms": 43,
                      "additional_atom_relative_to_boltz": "Protein terminal OXT; retained without coordinate modification"},
        "protein_alignment": alignment,
        "ligand_chemistry": {"component": "IBP", "source_graph": "Archived IBP CCD/SDF; same isomeric graph as output _chem_comp.pdbx_smiles",
                             "declared_smiles": components["IBP"]["pdbx_smiles"], "declared_formal_charge": Chem.GetFormalCharge(declared),
                             "declared_formula": components["IBP"]["formula"], "heavy_atoms": 15,
                             "coordinate_hydrogens_present": False,
                             "prediction_stereo_from_original_xyz": stereo, "second_algorithm_stereo": alternate,
                             "graph_atom_names": names, "original_graph_changed": False,
                             "geometry": bond_geometry(predicted_graph, names, context["reference_graph"])},
        "ligand_comparison": {
            "common_heavy_atom_geometry_rmsd_angstrom": normal[0][0],
            "strict_neutral_acid_graph_pose_rmsd_angstrom": strict[0][0],
            "strict_neutral_mappings_count": len(strict_maps),
            "strict_reference_resonance_forms": strict_resonance_count,
            "normalized_mappings_count": len(normalized_maps),
            "normalized_reference_resonance_forms": normalized_resonance_count,
            "normalization_note": NORMALIZATION_NOTE,
            "normalization_changed_reference_graph_indices": reference_changed,
            "normalization_changed_prediction_graph_indices": prediction_changed,
            "chirality_respecting_atom_mapping": normal_mapping,
            "strict_neutral_atom_mapping": mapping_rows(strict[0][1]),
            "contact_oxygen_corresponding_to_reference_O2": oxygen_name,
            "centroid_displacement_angstrom": float(np.linalg.norm(aligned_ligand.mean(0) - context["reference_xyz"].mean(0))),
            "ligand_refit": False,
        },
        "contacts": contacts, "heme": heme,
        "ligand_protein_checks": contact_checks, "heme_protein_checks": heme_checks,
        "confidence": {"summary": summary, "local": local, "source_difference": confidence_source_difference,
                       "cross_model_score_comparison": "Internal AF3 confidence/ranking is not a universal Boltz-versus-AF3 accuracy score."},
    }, atoms


def dataset(repository, raw_atoms, model, context):
    prefix = "af3:1:"
    rotation = np.array(model["protein_alignment"]["rotation"])
    translation = np.array(model["protein_alignment"]["translation_angstrom"])
    atoms = []
    for raw in raw_atoms:
        atoms.append({"id": prefix + raw["id"], "source_atom_id": raw["id"],
                      "model": raw["pdbx_PDB_model_num"], "group": raw["group_PDB"],
                      "label_atom_id": raw["label_atom_id"], "label_comp_id": raw["label_comp_id"],
                      "label_asym_id": raw["label_asym_id"], "label_seq_id": null(raw["label_seq_id"]),
                      "auth_asym_id": raw["auth_asym_id"], "auth_seq_id": raw["auth_seq_id"],
                      "element": raw["type_symbol"], "alt_id": null(raw["label_alt_id"]),
                      "insertion_code": null(raw["pdbx_PDB_ins_code"]), "occupancy": float(raw["occupancy"]),
                      "b_factor": float(raw["B_iso_or_equiv"]),
                      "xyz": (xyz(raw) @ rotation + translation).tolist()})
    by_name = {(a["label_asym_id"], a["label_atom_id"]): a for a in atoms if a["group"] == "HETATM"}
    topology = json.loads((repository / "data/4ph9/0.2a/ligand-topology.json").read_text())
    instances = []
    for component, chain in (("IBP", "B"), ("HEM", "C")):
        original = next(i for i in topology["instances"] if i["component_id"] == component and i["auth_asym_id"] == "A")
        selected = [by_name[(chain, a["label_atom_id"])] for a in original["atoms"]]
        bonds = []
        for bond in original["bonds"]:
            a, b = [by_name[(chain, name)] for name in bond["atom_names"]]
            bonds.append({**{k: copy.deepcopy(bond[k]) for k in ("atom_names", "numeric_order", "aromatic", "metal_coordination", "kind")},
                          "a": a["id"], "b": b["id"]})
        instances.append({"instance_id": f"af3:1:{chain}:{component}:1", "component_id": component,
                          "source_component_id": component, "model": "1", "label_asym_id": chain,
                          "auth_asym_id": chain, "auth_seq_id": "1", "atoms": [light_atom(a) for a in selected],
                          "bonds": bonds,
                          "graph_note": "Archived CCD display graph; IBP remains neutral COOH. Metal-coordination edges are separately marked."})
    hotspots = []
    rowmap = context["residue_map"]
    for hotspot in context["hotspots"].values():
        row = next(r for r in rowmap.values() if str(r["reference_label_seq_id"]) == hotspot["label_seq_id"])
        selected = [a for a in atoms if a["label_asym_id"] == "A" and a["label_seq_id"] == str(row["input_position"])]
        if not selected or any(a["label_comp_id"] != hotspot["residue_name"] for a in selected):
            raise ValueError("AF3 hotspot mapping inconsistent")
        hotspots.append({"historical_id": hotspot["historical_id"], "residue_name": hotspot["residue_name"],
                         "label_asym_id": "A", "label_seq_id": str(row["input_position"]),
                         "auth_seq_id": selected[0]["auth_seq_id"], "reference_auth_seq_id": row["reference_auth_seq_id"],
                         "reference_label_seq_id": str(row["reference_label_seq_id"]),
                         "mapping_unambiguous": hotspot["mapping_unambiguous"], "atom_ids": [a["id"] for a in selected]})
    result = {
        "id": "af3", "label": "AlphaFold 3 · Servermodell 0", "kind": "ai_prediction",
        "review_status": "reviewed_retrospective_educational_geometry_comparison",
        "pose_rmsd_angstrom": model["ligand_comparison"]["common_heavy_atom_geometry_rmsd_angstrom"],
        "strict_neutral_pose_rmsd_angstrom": model["ligand_comparison"]["strict_neutral_acid_graph_pose_rmsd_angstrom"],
        "geometry_metric_note": NORMALIZATION_NOTE,
        "source": {"model": "AlphaFold 3", "service": "AlphaFold Server", "species": "Mus musculus",
                   "monomer": True, "model_index": 0, "server_model_name": model["server_model_name"],
                   "seed": 1588235009, "model_build": model["model_build"],
                   "mmcif": {"path": str(DOCS / "source" / model["filename"]), "sha256": model["sha256"]},
                   "selection": "First returned file (model_0), selected independently of reference agreement; all five results retained. Rounded scores and generic CIF model names do not establish an unrounded rank.",
                   "use_structure_templates": True, "template_pdb_ids": ["1DDX", "3KRK", "6OFY", "4RRX"]},
        "chemistry": {"component": "IBP", "formal_charge": 0, "protonation": "neutral COOH in declared input/output dictionary graph",
                      "observed_chirality": "S", "coordinate_or_charge_repair": False},
        "chirality": {"expected": "S", "observed": "S", "matches_expected": True,
                      "center_atom_id": by_name[("B", "C6")]["id"],
                      "priority_heavy_atom_ids": [by_name[("B", n)]["id"] for n in ("C1", "C8", "C7")],
                      "implicit_lowest_priority": "H"},
        "structure": {"atoms": atoms, "coordinate_units": "angstrom", "frame": "4ph9:deposited"},
        "topology": {"instances": instances}, "mapping": {"hotspots": hotspots},
        "alignment": model["protein_alignment"],
        "metrics": {"protein_ca_rmsd_angstrom": model["protein_alignment"]["protein_ca_rmsd_angstrom"],
                    "ligand_centroid_displacement_angstrom": model["ligand_comparison"]["centroid_displacement_angstrom"],
                    "ligand_atom_plddt_mean": model["confidence"]["local"]["ibuprofen"]["mean_atom_plddt"],
                    "Fe_His_auth_A389_NE2_angstrom": model["heme"]["Fe_His_auth_A389_NE2_angstrom"]["prediction"]},
        "limitations": [
            "Fallstudie mit Strukturvorlagen und möglicher Trainingskenntnis; kein unabhängiger Leistungstest.",
            "AF3: neutrales S-Ibuprofen (COOH); Boltz: S-Ibuprofen-Carboxylat (COO−). Die Eingaben sind chemisch nicht vollständig gleichgesetzt.",
            "0,29 Å beschreibt einen ausdrücklich vereinheitlichten Vergleich schwerer Atome mit äquivalenter Sauerstoffzuordnung; bei striktem neutralem Säuregraphen ergibt sich 0,85 Å.",
            "Modell 0 ist die erste ausgegebene Datei. Keine Auswahl nach dem kleinsten Abstand zur bekannten Referenz; gerundete Scores erlauben keine unabhängige Rekonstruktion einer Rangfolge.",
        ],
        "terms": {"url": "https://alphafoldserver.com/output-terms",
                  "file": str(DOCS / "source/terms_of_use.md"),
                  "notice": "This information is subject to AlphaFold Server Output Terms of Use found at alphafoldserver.com/output-terms.",
                  "modifications": "One documented proper protein-fit rotation and translation applied to every atom for display; no other coordinate or chemical modification. No new binding prediction is performed by this viewer."},
    }
    # make_contacts consumes the existing compact format. Construct only a
    # temporary packing wrapper; the published AF3 dataset uses plain atoms.
    from build_comparison_data import pack_atoms
    temporary = copy.deepcopy(result)
    temporary["structure"] = pack_atoms(atoms, prefix, [])
    result["contacts"] = make_contacts(temporary, model["ligand_comparison"]["contact_oxygen_corresponding_to_reference_O2"],
                                     "S-aware whole-ligand geometry mapping with explicit acid-to-carboxylate comparison-copy normalization")
    return result


def build(archive, repository, output_dir, data_dir):
    if sha(archive) != ARCHIVE_SHA256:
        raise ValueError("This fixed review requires the original specified return ZIP")
    reference_dir = repository / "data/4ph9/0.2a"
    input_dir = repository / "data/pilots/4ph9-boltz2/v0.4a"
    comparison = json.loads((input_dir / "comparison.json").read_text())
    rowmap = {r["input_position"]: r for r in json.loads((input_dir / "residue-map.json").read_text())["residues"]}
    reference = cif_atoms(reference_dir / "source/4PH9.cif")
    graph = one_sdf(reference_dir / "ibuprofen-A601.sdf")
    names = [a.GetProp("ccd_atom_id") for a in graph.GetAtoms()]
    reference_xyz = np.asarray(graph.GetConformer().GetPositions())
    reference_graph = stereo_from_xyz(graph, reference_xyz)
    ref_points = {p["atom_name"]: p for p in comparison["ligand_reference"]["points"]}
    if not np.array_equal(reference_xyz, [ref_points[n]["xyz_angstrom"] for n in names]):
        raise ValueError("Reference ligand SDF differs from predetermined comparison")
    ref_by_id = {a["id"]: a for a in reference}
    ref_protein = [a for a in reference if a["label_asym_id"] == "A"]
    ref_ligand = [ref_by_id[ref_points[n]["atom_site_id"]] for n in names]
    context = {"comparison": comparison, "residue_map": rowmap, "graph": graph, "names": names,
               "reference_graph": reference_graph, "reference_xyz": reference_xyz,
               "ref_points": ref_points, "reference_by_id": ref_by_id, "ref_protein": ref_protein,
               "ref_heme": {a["label_atom_id"]: a for a in reference if a["label_asym_id"] == "G"},
               "hotspots": {h["historical_id"]: h for h in json.loads((reference_dir / "residue-mapping.json").read_text())["hotspots"] if h["label_asym_id"] == "A"},
               "reference_contacts": contacts_and_clashes(ref_ligand, ref_protein)}
    output_dir.mkdir(parents=True, exist_ok=True)
    source_dir = output_dir / "source"
    source_dir.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="cox-af3-review-") as temp:
        original = Path(temp)
        inventory = []
        with zipfile.ZipFile(archive) as z:
            if len(z.infolist()) != 24 or sum(i.file_size for i in z.infolist()) > 100_000_000:
                raise ValueError("Unexpected fixed archive inventory")
            for entry in z.infolist():
                relative = PurePosixPath(entry.filename)
                if relative.is_absolute() or ".." in relative.parts or entry.is_dir():
                    raise ValueError("Unsafe or unexpected ZIP member")
                contents = z.read(entry)
                target = original / entry.filename
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(contents)
                keep = (entry.filename == "terms_of_use.md" or entry.filename.endswith("_job_request.json")
                        or "_model_" in entry.filename or "_summary_confidences_" in entry.filename)
                if keep:
                    (source_dir / relative.name).write_bytes(contents)
                inventory.append({"archive_path": entry.filename, "bytes": len(contents),
                                  "sha256": hashlib.sha256(contents).hexdigest(),
                                  "retained_in_repository": keep})
        request = json.loads((original / f"{PREFIX}_job_request.json").read_text())
        baseline = json.loads((input_dir / "input.yaml").read_text())
        expected = baseline["sequences"][0]["protein"]["sequence"]
        if len(request) != 1 or request[0]["sequences"][0]["proteinChain"]["sequence"] != expected:
            raise ValueError("Request protein differs from successful Boltz baseline")
        job = request[0]
        if job["modelSeeds"] != ["1588235009"] or len(job["sequences"]) != 3:
            raise ValueError("Unexpected fixed job identity")
        if any(next(iter(e.values()))["count"] != 1 for e in job["sequences"]):
            raise ValueError("Unexpected chain stoichiometry")
        if [job["sequences"][i]["ligand"]["ligand"] for i in (1, 2)] != ["IBP", "CCD_HEM"]:
            raise ValueError("Unexpected ligand selection")
        models, raw_models = [], []
        for i in range(5):
            model, raw = review_model(i, original, repository, context)
            models.append(model)
            raw_models.append(raw)
        if any(m["server_model_name"] != "Top ranked model" for m in models):
            raise ValueError("Fixed archive's generic model naming changed")
        template_map = json.loads((original / f"templates/{PREFIX}_template_hits_chains_a_query_to_hit.json").read_text())
        templates = []
        for row in template_map:
            p = original / "templates" / row["name"]
            cif = MMCIF2Dict(str(p))
            components = set(cif["_atom_site.label_comp_id"])
            templates.append({"filename": row["name"], "pdb_id": cif["_entry.id"][0].upper(), "sha256": sha(p),
                              "mapped_positions": len(row["queryIndices"]),
                              "query_indices_unique": len(set(row["queryIndices"])) == len(row["queryIndices"]),
                              "contains_IBP_atoms": "IBP" in components, "contains_HEM_atoms": "HEM" in components,
                              "atom_count": len(cif["_atom_site.id"])})
        msa_rows = []
        for path in sorted((original / "msas").iterdir()):
            text = path.read_text()
            msa_rows.append({"filename": path.name, "sha256": sha(path),
                             "sequence_header_count": sum(line.startswith(">") for line in text.splitlines())})
        reference_sources = [{"path": str(p.relative_to(repository)), "sha256": sha(p)} for p in (
            input_dir / "comparison.json", input_dir / "residue-map.json", input_dir / "input.yaml",
            reference_dir / "source/4PH9.cif", reference_dir / "source/IBP.cif",
            reference_dir / "source/HEM.cif", reference_dir / "ibuprofen-A601.sdf",
            reference_dir / "ligand-topology.json", reference_dir / "residue-mapping.json",
            repository / "docs/pilots/20261203T080559Z-02e182a1/scientific-review.json")]
        result = {
            "schema_version": "cox-af3-scientific-review-v1", "review_date": "2026-12-04",
            "status": "reviewed_for_optional_retrospective_educational_geometry_comparison",
            "educational_comparison_ready": True, "independent_benchmark": False,
            "author_acceptance": "pending",
            "archive": {"filename": archive.name, "bytes": archive.stat().st_size, "sha256": sha(archive)},
            "software": {"numpy": np.__version__, "rdkit": rdBase.rdkitVersion},
            "job": job, "protein_sequence_matches_boltz_exactly": True,
            "sample_selection": {"model_index": 0, "rule": "Use first returned file model_0, irrespective of reference agreement.",
                                 "selection_by_experimental_rmsd": False,
                                 "visible_ranking_scores": [m["confidence"]["summary"]["ranking_score"] for m in models],
                                 "rounded_scores_are_tied": True,
                                 "cif_model_name_is_generic_for_all_five": True,
                                 "unrounded_ranking_reconstructible_from_return": False},
            "templates": {"requested": job["sequences"][0]["proteinChain"]["useStructureTemplate"],
                          "returned_hits": templates, "4PH9_in_returned_hit_ids": False,
                          "interpretation": "The four archived template hits are protein structures and differ from 4PH9. This does not exclude prior training exposure; the default template-enabled workflow differs from the Boltz run."},
            "msas": msa_rows, "source_files": inventory, "reference_sources": reference_sources,
            "normalization_note": NORMALIZATION_NOTE,
            "reference_ligand_checks": context["reference_contacts"],
            "models": models,
            "limitations": [
                "A known COX system, with possible training exposure; not a blinded prospective benchmark.",
                "AF3 declares neutral IBP; Boltz was given a charged carboxylate. Their protonation assumptions differ.",
                "AF3 uses automatically returned structure templates and different MSAs; this is a practical workflow comparison, not a controlled comparison of model weights alone.",
                "Five samples from one seed are not five independent experimental confirmations.",
                "Distances and heavy-atom RMSD assess geometry, not binding affinity, inhibition, selectivity or clinical effects.",
            ],
        }
        write_json(output_dir / "scientific-review.json", result)
        display = dataset(repository, raw_models[0], models[0], context)
        package = {
            "schema_version": "cox-af3-comparison-v1", "dataset_version": "0.5d",
            "frame": {"id": "4ph9:deposited", "coordinate_units": "angstrom", "fit_atom_count": 549,
                      "ligand_refit": False, "coordinate_repair": False, "reflection": False},
            "dataset": display,
            "all_models": [{"index": m["model_index"],
                            "chirality": "S",
                            "common_heavy_atom_geometry_rmsd_angstrom": m["ligand_comparison"]["common_heavy_atom_geometry_rmsd_angstrom"],
                            "strict_neutral_acid_graph_pose_rmsd_angstrom": m["ligand_comparison"]["strict_neutral_acid_graph_pose_rmsd_angstrom"],
                            "protein_ca_rmsd_angstrom": m["protein_alignment"]["protein_ca_rmsd_angstrom"],
                            "Arg120_NH2_O_distance_angstrom": m["contacts"][0]["prediction_distance_angstrom"],
                            "Tyr355_OH_O_distance_angstrom": m["contacts"][1]["prediction_distance_angstrom"],
                            "Fe_His_NE2_distance_angstrom": m["heme"]["Fe_His_auth_A389_NE2_angstrom"]["prediction"],
                            "ranking_score": m["confidence"]["summary"]["ranking_score"]} for m in models],
            "source_review": {"path": str(DOCS / "scientific-review.json"), "sha256": sha(output_dir / "scientific-review.json")},
            "source_archive_sha256": ARCHIVE_SHA256,
        }
        write_json(data_dir / "af3.json", package, compact=True)
        provenance = {"review_script": {"path": "scripts/review_af3_20261204.py", "sha256": sha(Path(__file__))},
                      "archive_sha256": ARCHIVE_SHA256,
                      "review_sha256": sha(output_dir / "scientific-review.json"),
                      "display_data_sha256": sha(data_dir / "af3.json"),
                      "unaltered_source_models": 5, "source_hash_inventory": "scientific-review.json source_files",
                      "modifications": display["terms"]["modifications"]}
        write_json(output_dir / "review-provenance.json", provenance)
        write_report(output_dir / "COX_AF3_Nachpruefung_20261204.md", result)
        return result, package


def write_report(path, report):
    model = report["models"][0]
    rows = []
    for m in report["models"]:
        c, h = m["ligand_comparison"], m["heme"]
        rows.append(f"| {m['model_index']} | S | {c['common_heavy_atom_geometry_rmsd_angstrom']:.3f} | {c['strict_neutral_acid_graph_pose_rmsd_angstrom']:.3f} | {m['protein_alignment']['protein_ca_rmsd_angstrom']:.3f} | {m['contacts'][0]['prediction_distance_angstrom']:.3f} | {m['contacts'][1]['prediction_distance_angstrom']:.3f} | {h['Fe_His_auth_A389_NE2_angstrom']['prediction']:.3f} |")
    text = """# COX-LAB: Prüfung des AlphaFold-Server-Laufs vom 4.12.2026

## Ergebnis und Auswahl

Der zurückgegebene Lauf ist für eine **optionale, gekennzeichnete geometrische Fallstudie** verwendbar. Alle fünf Modelle behalten die S-Konfiguration von Ibuprofen. Angezeigt wird **Modell 0**, also die erste ausgelieferte Modelldatei. Diese Auswahl ist unabhängig von der Nähe zur bekannten experimentellen Struktur. Alle fünf ausgegebenen `ranking_score`-Werte sind auf 0,96 gerundet, und alle fünf mmCIF-Dateien tragen denselben generischen Namen „Top ranked model“. Eine ungerundete interne Rangfolge lässt sich aus diesen Angaben nicht unabhängig rekonstruieren.

Die Eingabe enthält exakt dieselbe 551-AS-COX-2-Kette der Maus wie der Boltz-Lauf, einmal IBP und einmal HEM. Der Serverauftrag hat Dialekt `alphafoldserver`, Version 3, und Seed `1588235009`. Damit ist die frühere Einschränkung auf eine kleine Ligandenauswahlliste für diese tatsächlich ausgeführte Serverversion widerlegt.

## Gemeinsamer räumlicher Vergleich

Wie bei den Boltz-Läufen werden die vorab festgelegten 549 Cα-Atome des Proteins an 4PH9-A angepasst. Die beiden Expressionsreste bleiben aus der Anpassung ausgeschlossen. Genau dieselbe eigentliche Drehung und Verschiebung wird auf **alle** 4531 ausgegebenen Atome angewendet. Das zusätzliche Proteinatom gegenüber Boltz ist das terminale OXT. Es wird beibehalten. Es gibt keine Spiegelung, Skalierung, Ligandenanpassung oder nachträgliche Geometrieoptimierung.

### Warum zwei RMSD-Werte?

Die AF3-Eingabe und der ausgegebene chemische Wörterbucheintrag beschreiben **neutrales S-Ibuprofen, –COOH**. Boltz wurde dagegen **S-Ibuprofen-Carboxylat, –COO⁻** vorgegeben. Im Röntgenmodell sind die Wasserstoffatome und damit die Protonierung der Carboxylgruppe nicht unmittelbar bestimmt.

Für den gemeinsamen Vergleich der räumlichen Lage schwerer Atome werden ausschließlich **temporäre Graphkopien** beider Strukturen zu Carboxylat normalisiert. So können die beiden Sauerstoffpositionen unter Beibehaltung der S-Konfiguration äquivalent zugeordnet werden. Diese Zuordnung ergibt für Modell 0 **0,291 Å**. Sie ist eine bewusst vereinheitlichte Geometriekennzahl; die ursprüngliche AF3-Moleküldefinition bleibt neutral, und keine Koordinate wird verändert.

Bei strikter Beibehaltung des neutralen COOH-Graphen sind Carbonyl- und Hydroxylsauerstoff verschieden. Dann ergibt sich für Modell 0 **0,850 Å**. Beide Werte werden veröffentlicht, damit die günstigere Geometriekennzahl nicht als Beleg für vollständig identische chemische Eingaben missverstanden wird.

Die Sauerstoffzuordnung wird für den gesamten Liganden einmal festgelegt. Bei Modell 0 entspricht Referenz-O2 dem AF3-Atom O1. Dieselbe Zuordnung wird für beide Kontaktabstände verwendet; es wird nicht für jeden Kontakt der kürzeste Abstand herausgesucht.

## Alle fünf Ergebnisse

Alle Zahlen in Å. „Geometrie“ verwendet die ausdrücklich beschriebene Sauerstoffnormalisierung; „COOH“ hält den neutralen Säuregraphen strikt fest.

| Modell | Chiralität | Ligand: Geometrie | Ligand: COOH | Protein-Cα | Arg120 NH2–O | Tyr355 OH–O | Häm-Fe–His NE2 |
|---|---|---:|---:|---:|---:|---:|---:|
""" + "\n".join(rows) + """

Zum Vergleich: Das experimentelle Strukturmodell hat für die ausgewählten Kontakte **3,007 Å** (Arg120), **2,424 Å** (Tyr355) und **2,119 Å** (Häm–Histidin). Der geprüfte zweite Boltz-Lauf hat eine Ligandenlageabweichung von **0,715 Å** sowie die Kontakte **2,700 Å**, **2,644 Å** und **2,869 Å**. Diese Zahlen sind geometrische Beobachtungen und keine Bindungsenergien.

## Vorlagen und unterschiedliche Ausgangsbedingungen

`useStructureTemplate` war im AF3-Auftrag aktiviert. Der Rücklauf enthält vier Proteinvorlagen: **1DDX, 3KRK, 6OFY und 4RRX**. Keine der vier ausgegebenen Vorlagen heißt 4PH9; in den exportierten Vorlagendateien sind keine IBP- oder HEM-Atome enthalten. Daraus folgt nicht, dass die KI den Zielkomplex nicht aus Trainingsdaten kennen kann. Die Vorlagen- und MSA-Pipeline unterscheidet sich zudem vom Boltz-Lauf.

Der Versuch ist deshalb ein Vergleich zweier praktischer Arbeitsabläufe an einem bekannten Beispiel. Er ist **kein blinder Benchmark, kein allgemeiner Ranglistenbeweis und kein Nachweis, dass experimentelle Strukturbestimmung ersetzt werden kann**. Die fünf Modelle sind Varianten eines Auftrags mit einem Seed, keine fünf unabhängigen experimentellen Bestätigungen.

## Geometrie und Vertrauenswerte

Die Originalkoordinaten wurden mit zwei RDKit-Zuordnungswegen auf S-Konfiguration geprüft. Alle fünf Modelle zeigen keine grob auffälligen C/C- oder C/O-Bindungslängen nach der dokumentierten breiten Prüfschwelle, keine nichtpolaren IBP–Protein-Überlappungskandidaten über 0,4 Å und keine unexkludierten IBP/HEM–Protein-Paare unter 2 Å. Der Bericht enthält die einzelnen schweren Bindungslängen, die Ebenheit des aromatischen Rings und sämtliche markierten Abstände. Kurze polare Kontakte werden nicht automatisch als Kollisionen interpretiert; die erwartete Häm–Histidin-Koordination wird aus den allgemeinen Überlappungszählungen herausgenommen.

Die lokalen AF3-pLDDT- und PAE-Werte werden separat dokumentiert. Für Modell 0 beträgt der Mittelwert des atomweisen Ibuprofen-pLDDT **90,80**, die mittlere PAE von den vorab bestimmten Taschenresten zum Liganden **1,504 Å**. Die Protein-Rückgratatome zeigen zwischen `full_data` und mmCIF kleine pLDDT-Unterschiede bis **0,10 Punkte**; Liganden- und Hämwerte stimmen innerhalb der Ausgabepräzision überein. Beide Quellen bleiben unverändert, die Mittelwerte stammen aus `full_data`. Solche Vertrauenswerte dürfen nicht als gemeinsamer Boltz/AF3-Punktestand verwendet werden. Die App soll die räumliche Übereinstimmung, die chemische Eingabe und die Grenzen der Aussage zeigen.

## Reproduktion und Quellen

Die Datei `scientific-review.json` enthält die vollständigen Zahlen und Atomzuordnungen. `review-provenance.json` verknüpft Skript, Review und Darstellungsdaten mit SHA-256. Die fünf unveränderten mmCIF-Dateien, die fünf Zusammenfassungen, die Auftragseingabe und die mitgelieferten Bedingungen liegen in `source/`. Große MSA-/PAE-Dateien verbleiben im Original-ZIP; ihre vollständigen Hashes stehen im Inventar.

```bash
.venv/bin/python scripts/review_af3_20261204.py --archive /absoluter/pfad/fold_cox_2_hem_ibuprofen.zip
```

Originalarchiv SHA-256: `""" + report["archive"]["sha256"] + """`.

Proteinreferenz: [RCSB 4PH9](https://www.rcsb.org/structure/4PH9). Ligandendefinition: [RCSB IBP](https://www.rcsb.org/ligand/IBP). Methodenpublikation: [Abramson et al., Nature 2024](https://www.nature.com/articles/s41586-024-07487-w).

## Nutzungsbedingungen und Änderungen

**This information is subject to AlphaFold Server Output Terms of Use found at [alphafoldserver.com/output-terms](https://alphafoldserver.com/output-terms).** Die im Rücklauf enthaltene Fassung bleibt unverändert unter `source/terms_of_use.md` erhalten. Die AF3-Daten unterliegen eigenen Bedingungen; sie sind nicht durch eine allgemeine Softwarelizenz der App ersetzt.

Für die Anzeige wurde ausschließlich die dokumentierte eigentliche Drehung/Verschiebung des gesamten Komplexes angewendet. Der Viewer zeigt vorberechnete Ergebnisse; er verwendet AF3-Ausgaben nicht als Eingabe für eine neue automatische Bindungsvorhersage.

Die Freigabe zur optionalen geometrischen Einbindung ist eine technische und fachliche Prüfung. Die Sichtprüfung und endgültige Abnahme durch den Autor bleiben gesondert offen.
"""
    path.write_text(text, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--repository", type=Path, default=ROOT)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--data-dir", type=Path)
    args = parser.parse_args()
    repository = args.repository.resolve()
    output = args.output_dir or repository / DOCS
    data = args.data_dir or repository / DATA
    result, package = build(args.archive.resolve(), repository, output, data)
    print(json.dumps({"status": result["status"], "displayed_model": 0,
                      "models": package["all_models"], "report": str(output / "scientific-review.json"),
                      "data": str(data / "af3.json")}, indent=2))


if __name__ == "__main__":
    main()
