#!/usr/bin/env python3
"""Reproduce the fixed 2026-12-03 mouse COX-1 / celecoxib homolog comparison.

No returned pickle is opened. Original coordinates are neither optimized nor
ligand-fitted. Protein sequence correspondence determines one proper rigid
transformation per experimental chain. Chain A is the declared main reference;
both deposited copies are reported, without selecting the best one.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from collections import defaultdict
import stat
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import Bio
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase

from check_matrix_pose import check_pose
from validate_matrix_run import validate
from review_pilot_20261202 import (
    sha, cif_atoms, xyz, load_safe_arrays, one_sdf, stereo_from_xyz,
    mappings_with_resonance, pose_rmsd, contacts_and_clashes,
)
from review_pilot_20261203 import plane_metrics


RUN_ID = "20261203T154242Z-18c5c05e"
PREDICTION_SHA256 = "5b5b794fe47fbd65406a1e38c23b3819cbb01129ba8df81d5ac1d3949e87ec7a"
REFERENCE_SHA256 = "fb60c52555b5dbca2ab5dc3b1bd07111e6d0045c1b307001769b400eccc47337"
ARCHIVE_SHA256 = "a8191b3525eac60594d6cfbfa99b5e3d62a334701b9d7eac902735ef293a5d15"
VALIDATION_SHA256 = "5b405b8efa4b7a0978a8aab48ac634651a333f2c26940f877020e1566e20990b"


def reference_data(path):
    raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != REFERENCE_SHA256:
        raise ValueError("Fixed 3KK6 reference bytes differ")
    data = MMCIF2Dict(io.StringIO(raw.decode("utf-8")))
    keys = [key for key in data if key.startswith("_atom_site.")]
    atoms = [{key.split(".", 1)[1]: data[key][i] for key in keys}
             for i in range(len(data[keys[0]]))]
    if any(a["pdbx_PDB_model_num"] != "1" for a in atoms):
        raise ValueError("Unexpected models in fixed reference")
    # 3KK6 contains added H atoms, zero-occupancy atoms and alternate protein
    # conformers. Choose one entire residue conformer from reference evidence
    # alone: greatest mean positive heavy-atom occupancy, then lexical alt ID.
    # This never consults predicted coordinates or minimizes a pose RMSD.
    heavy = [a for a in atoms if a["type_symbol"] not in {"H", "D"}
             and float(a["occupancy"]) > 0]
    residues = defaultdict(list)
    for atom in heavy:
        residues[(atom["label_asym_id"], atom["auth_seq_id"], atom["label_comp_id"])].append(atom)
    selected, audit = [], []
    for key, group in residues.items():
        alternatives = sorted({a["label_alt_id"] for a in group} - {".", "?"})
        occupancies = {alt: float(np.mean([float(a["occupancy"]) for a in group
                                           if a["label_alt_id"] == alt])) for alt in alternatives}
        choice = sorted(alternatives, key=lambda a: (-occupancies[a], a))[0] if alternatives else None
        if choice is not None:
            audit.append({"label_chain": key[0], "auth_seq_id": key[1], "residue": key[2],
                          "chosen_alt_id": choice, "mean_positive_heavy_atom_occupancy": occupancies})
        chosen = [a for a in group if a["label_alt_id"] in {".", "?", choice}]
        if len({a["label_atom_id"] for a in chosen}) != len(chosen):
            raise ValueError("Reference alternate selection gives duplicate atom identities")
        selected.extend(chosen)
    data["_review.altloc_selection"] = audit
    data["_review.excluded_hydrogen_count"] = sum(a["type_symbol"] in {"H", "D"} for a in atoms)
    data["_review.excluded_zero_occupancy_heavy_count"] = sum(
        a["type_symbol"] not in {"H", "D"} and float(a["occupancy"]) <= 0 for a in atoms)
    return data, selected


def verify_original_archive(archive, run_dir):
    if sha(archive) != ARCHIVE_SHA256:
        raise ValueError("Wrong original return archive")
    with zipfile.ZipFile(archive) as source:
        members = source.infolist()
        if len(members) != 56 or sum(m.file_size for m in members) != 18810482:
            raise ValueError("Original archive inventory differs")
        names = set()
        for member in members:
            path = Path(member.filename)
            if path.is_absolute() or ".." in path.parts or stat.S_ISLNK(member.external_attr >> 16):
                raise ValueError("Unsafe archive path/type")
            if member.filename in names or member.is_dir():
                raise ValueError("Duplicate/unexpected archive member")
            names.add(member.filename)
            if (run_dir / path).read_bytes() != source.read(member):
                raise ValueError(f"Original source differs from archive: {member.filename}")
        if names != {str(p.relative_to(run_dir)) for p in run_dir.rglob("*") if p.is_file()}:
            raise ValueError("Unexpected file in original source directory")
    return {"sha256": ARCHIVE_SHA256, "files_verified_byte_equal": 56,
            "uncompressed_bytes": 18810482, "archive_bytes": archive.stat().st_size}


def reference_validation(path):
    if sha(path) != VALIDATION_SHA256:
        raise ValueError("Fixed wwPDB validation XML bytes differ")
    root = ET.fromstring(gzip.decompress(path.read_bytes()))
    entry = root.find("Entry")
    if entry is None or entry.attrib["pdbid"] != "3KK6":
        raise ValueError("Wrong wwPDB validation entry")
    ligands = {}
    for residue in root.findall("ModelledSubgroup"):
        if residue.attrib.get("resname") != "CEL":
            continue
        ligands[residue.attrib["chain"]] = {
            "residue": residue.attrib["resnum"],
            "mean_occupancy": float(residue.attrib["avgoccu"]),
            "ligand_clashes_outlier_flag": residue.attrib.get("ligand_clashes_outlier") == "yes",
            "Mogul_bond_length_RMSZ": float(residue.attrib["mogul_bonds_rmsz"]),
            "Mogul_angle_RMSZ": float(residue.attrib["mogul_angles_rmsz"]),
            "bond_length_outlier_count": len(residue.findall("mog-bond-outlier")),
            "angle_outlier_count": len(residue.findall("mog-angle-outlier")),
            "clashes": [dict(item.attrib) for item in residue.findall("clash")],
            "bond_length_outliers": [dict(item.attrib) for item in residue.findall("mog-bond-outlier")],
        }
    if set(ligands) != {"A", "B"}:
        raise ValueError("Missing CEL validation records")
    return {"creation_date": entry.attrib["XMLcreationDate"], "compressed_sha256": VALIDATION_SHA256,
            "xml_url": "https://files.rcsb.org/pub/pdb/validation_reports/kk/3kk6/3kk6_validation.xml.gz",
            "report_url": "https://files.rcsb.org/validation/view/3kk6_full_validation.pdf",
            "ligands": ligands,
            "interpretation": "Experimental model geometry has documented outliers. These do not imply absence of binding; exact short contacts and bond lengths must not be presented as ideal targets."}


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
    if pairs != [(p, p + 3) for p in range(1, 549)]:
        raise ValueError("Fixed mouse/ovine COX-1 correspondence changed")
    substitutions = [{"input_position": p, "mouse_P22437_position": p + 36,
                      "mouse_residue": input_sequence[p - 1], "reference_label_seq_id": r,
                      "reference_auth_seq_id": r + 31, "ovine_P05979_position": r + 31,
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
        "reference_mapping_formula": "input p -> 3KK6 label p+3 -> auth/historical and current ovine P05979 p+34",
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
                or int(ra["auth_seq_id"]) != r + 31):
            raise ValueError("C-alpha correspondence differs from the sequence mapping")
        correspondence.append({"input_position": p, "mouse_P22437_position": p + 36,
                               "prediction_atom_site_id": pa["id"], "prediction_residue": pa["label_comp_id"],
                               "reference_label_seq_id": r, "reference_auth_seq_id": ra["auth_seq_id"],
                               "ovine_P05979_position": r + 31, "reference_atom_site_id": ra["id"],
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


def review(run_dir, repository, reference_cif, output_dir, return_archive):
    if output_dir.resolve().is_relative_to(run_dir.resolve()):
        raise ValueError("Review output must remain outside original run directory")
    manifest = json.loads((run_dir / "run-manifest.json").read_text())
    if manifest.get("run_id") != RUN_ID or manifest.get("system") != "cox1-celecoxib":
        raise ValueError("Wrong run for fixed-case reproducer")
    archive_validation = verify_original_archive(return_archive, run_dir)
    technical = validate(run_dir, "cox1-celecoxib")
    geometry = check_pose(run_dir, "cox1-celecoxib")
    if not technical["technical_success"] or not geometry["basic_pose_checks_passed"]:
        raise ValueError("Technical or basic geometry checks failed")
    prediction_dir = run_dir / "run/boltz_results_input/predictions/input"
    prediction_cif = prediction_dir / "input_model_0.cif"
    if sha(prediction_cif) != PREDICTION_SHA256:
        raise ValueError("Original prediction bytes differ")
    predicted = cif_atoms(prediction_cif)
    ref_data, reference = reference_data(reference_cif)
    ref_validation = reference_validation(repository / f"docs/matrix-runs/{RUN_ID}/source/3KK6-validation.xml.gz")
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

    # Sequence and construct mapping are fixed before any coordinate comparison.
    input_sequence = "".join((run_dir / "input-package/protein.fasta").read_text().splitlines()[1:])
    natural_sequence = "".join((repository / "data/matrix/v0.5a/source/P22437.fasta").read_text().splitlines()[1:])
    ref_sequence = ref_data["_entity_poly.pdbx_seq_one_letter_code_can"][0].replace("\n", "")
    ovine_path = repository / f"docs/matrix-runs/{RUN_ID}/source/P05979.fasta"
    if sha(ovine_path) != "915ce52baedb6b27eb6333d3d907372f940f841b9cee2754983d20fc79b246c2":
        raise ValueError("Fixed current ovine UniProt sequence bytes differ")
    ovine_sequence = "".join(ovine_path.read_text().splitlines()[1:])
    if input_sequence != natural_sequence[36:584] or len(ref_sequence) != 553:
        raise ValueError("Natural sequence/construct correspondence changed")
    ovine_differences = [{"reference_label_seq_id": i + 1, "reference_auth_seq_id": i + 32,
                          "current_ovine_P05979_position": i + 32,
                          "deposited_residue": a, "current_uniprot_residue": b}
                         for i, (a, b) in enumerate(zip(ref_sequence, ovine_sequence[31:584], strict=True)) if a != b]
    if [(d["reference_auth_seq_id"], d["deposited_residue"], d["current_uniprot_residue"])
            for d in ovine_differences] != [(164, "G", "D"), (193, "G", "S")]:
        raise ValueError("Fixed deposited/current ovine sequence differences changed")
    pairs, sequence_mapping = sequence_correspondence(input_sequence, ref_sequence)
    positions = [p for p, r in pairs]
    pred_residue_map = {p: {"reference_auth_seq_id": str(r + 31)} for p, r in pairs}
    pred_contacts = contacts_and_clashes(ligand_atoms, protein, pred_residue_map)
    ph = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "H"}
    pred_his = next(a for a in protein if a["label_seq_id"] == "354" and a["label_atom_id"] == "NE2")
    results = {}
    aligned_a = None
    for chain in "AB":
        rp = [a for a in reference if a["label_asym_id"] == chain]
        rl = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "CEL" and a["auth_asym_id"] == chain}
        rh = {a["label_atom_id"]: a for a in reference if a["label_comp_id"] == "HEM" and a["auth_asym_id"] == chain}
        if set(rl) != set(reference_names) or set(rh) != set(ph) or len(ph) != 43:
            raise ValueError("Reference ligand/heme atom correspondence incomplete")
        rotation, translation, fit = fit_protein(protein, rp, pairs, input_sequence, ref_sequence)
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
            "Fe_His_ND1_angstrom": {
                "prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(next(a for a in protein if a["label_seq_id"] == "354" and a["label_atom_id"] == "ND1")))),
                "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(next(a for a in rp if a["auth_seq_id"] == "388" and a["label_atom_id"] == "ND1"))))},
            "histidine_numbering": {"input_position": 354, "mouse_P22437_position": 390,
                                     "reference_auth_seq_id": ref_his["auth_seq_id"],
                                     "historical_number": 388, "current_ovine_P05979_position": 388},
            "Fe_porphyrin_N_distances_angstrom": {n: {"prediction": float(np.linalg.norm(xyz(ph["FE"]) - xyz(ph[n]))),
                                                           "reference": float(np.linalg.norm(xyz(rh["FE"]) - xyz(rh[n])))}
                                                     for n in ("NA", "NB", "NC", "ND")},
            "N4_plane": {"prediction": plane_metrics([xyz(ph[n]) for n in ("NA", "NB", "NC", "ND")], xyz(ph["FE"])),
                          "reference": plane_metrics([xyz(rh[n]) for n in ("NA", "NB", "NC", "ND")], xyz(rh["FE"]))},
            "interpretation": "3KK6 itself has long Fe–His388 ring-N distances. Neither a smaller distance nor agreement with this reference validates metal coordination; no ideal Fe–His bond length is taught from this comparison.",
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
                pos = int(ra["label_seq_id"]) - 3
                matches = [a for a in protein if a["label_seq_id"] == str(pos) and a["label_atom_id"] == ra["label_atom_id"] and a["label_comp_id"] == ra["label_comp_id"]]
                prediction_ligand = ligand_atoms[best_mapping[i]]
                contacts.append({"reference_ligand_atom": name,
                                 "prediction_ligand_atom": prediction_ligand["label_atom_id"],
                                 "protein_residue": ra["label_comp_id"],
                                 "protein_atom": ra["label_atom_id"],
                                 "input_position": pos, "reference_auth_seq_id": ra["auth_seq_id"],
                                 "historical_number": int(ra["auth_seq_id"]), "mouse_P22437_position": pos + 36,
                                 "same_residue_atom_correspondence": len(matches) == 1,
                                 "reference_distance_angstrom": dist,
                                 "prediction_distance_angstrom": (float(np.linalg.norm(xyz(prediction_ligand) - xyz(matches[0]))) if len(matches) == 1 else None)})
        results[chain] = {
            "reference_protein_label_chain": chain,
            "reference_ligand_label_chain": next(iter(rl.values()))["label_asym_id"],
            "reference_ligand_auth_seq_id": next(iter(rl.values()))["auth_seq_id"],
            "reference_ligand_occupancies": sorted({float(a["occupancy"]) for a in rl.values()}),
            "reference_ligand_mean_B_angstrom2": float(np.mean([float(a["B_iso_or_equiv"]) for a in rl.values()])),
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
    if plddt.shape != (617,) or pae.shape != (617, 617):
        raise ValueError("Unexpected confidence array dimensions")
    pocket_auth = {x["protein_atom"]["auth_seq_id"] for x in results["A"]["reference_contacts"]["residue_minimum_distances_within_5_angstrom"]}
    pocket_indices = [p - 1 for p in positions if str(p + 34) in pocket_auth]
    drug_indices = list(range(548, 574))
    confidence = {"ligand_mean_plddt": float(plddt[548:574].mean()),
                  "ligand_min_plddt": float(plddt[548:574].min()),
                  "protein_mean_plddt": float(plddt[:548].mean()),
                  "heme_mean_plddt": float(plddt[574:].mean()),
                  "reference_pocket_to_ligand_pae_mean_angstrom": float(pae[np.ix_(pocket_indices, drug_indices)].mean()),
                  "ligand_to_reference_pocket_pae_mean_angstrom": float(pae[np.ix_(drug_indices, pocket_indices)].mean()),
                  "reference_pocket_definition": "3KK6-A protein residues with a heavy atom within 5 A of reference CEL; no selection by predicted quality",
                  "interpretation": "Internal model uncertainty quantities, not measured errors, affinity or inhibition."}
    report = {
        "schema": "cox-matrix-scientific-review", "schema_version": "0.5a",
        "run_id": RUN_ID, "system": "cox1-celecoxib", "status": "reviewed_for_educational_comparison",
        "technical_success": True, "educational_comparison_ready": True,
        "app_import_ready": True, "author_acceptance": "pending", "independent_benchmark": False,
        "app_import_scope": "Labelled mouse COX-1/celecoxib pose comparison to ovine homolog 3KK6-A. Species, construct, reference occupancy and heme coordination caveats apply. Frontend integration/author acceptance separate. No cross-isoform accuracy ranking, inhibition/selectivity or affinity validation.",
        "return_archive_sha256": ARCHIVE_SHA256,
        "original_archive_validation": archive_validation,
        "sources": {"prediction_mmcif_sha256": sha(prediction_cif),
                    "reference_mmcif_uncompressed_sha256": REFERENCE_SHA256,
                    "reference_url": "https://files.rcsb.org/download/3KK6.cif",
                    "reference_metadata_url": "https://www.rcsb.org/structure/3KK6",
                    "reference_retrieved_date": "2026-12-03", "reference_resolution_angstrom": 2.75,
                    "input_smiles": json.loads((run_dir / "input-package/ligand.json").read_text())["smiles"],
                    "ccd_CEL_sha256": sha(ccd_path), "original_manifest_sha256": sha(run_dir / "run-manifest.json"),
                    "ovine_uniprot_fasta_sha256": sha(ovine_path),
                    "ovine_uniprot_url": "https://rest.uniprot.org/uniprotkb/P05979.fasta"},
        "software": {"numpy": np.__version__, "rdkit": rdBase.rdkitVersion, "biopython": Bio.__version__},
        "safe_loading": {"allow_pickle": False, "pickle_files_loaded": [],
                         "coordinate_mutation": False, "ligand_optimization": False},
        "correspondence_policy": {
            "main_reference_chain": "A", "main_reference_selection": "Alphabetically first deposited protein/CEL copy, not minimum RMSD",
            "sensitivity_chains": ["B"],
            "prediction_species": "Mus musculus", "reference_species": "Ovis aries",
            "prediction_construct": "P22437 positions 37–584, 548 natural residues, no expression tag",
            "reference_deposited_and_observed_segment": "3KK6 label 1–553; auth 32–584 in both A/B; aligns to current P05979 32–584 with two sequence differences",
            "fit_positions": "All input positions 1–548 to 3KK6 label_seq_id 4–551; 548 homologous CA pairs, including 58 substitutions",
            "sequence_mapping": sequence_mapping,
            "reference_sequence_exactly_matches_current_uniprot": False,
            "deposited_vs_current_ovine_uniprot_differences": ovine_differences,
            "reference_historical_database_conflict": "3KK6 struct_ref_seq_dif records deposited Leu92 versus then-referenced Met92; current archived P05979 also has Leu92. This differs from the two current G164/D164 and G193/S193 discrepancies.",
            "same_species": False, "all_fit_pairs_have_identical_residue_names": False,
            "reference_atom_selection": {"rule": "Positive-occupancy heavy atoms; whole-residue alternate with highest mean positive heavy-atom occupancy, ties alphabetically; no prediction coordinates consulted",
                                         "alternates": ref_data["_review.altloc_selection"],
                                         "excluded_hydrogens": ref_data["_review.excluded_hydrogen_count"],
                                         "excluded_zero_occupancy_heavy_atoms": ref_data["_review.excluded_zero_occupancy_heavy_count"]},
            "no_quality_selected_subset_or_ligand_fit": True},
        "reference_comparisons": results, "predicted_ligand_contacts": pred_contacts,
        "experimental_reference_quality": ref_validation,
        "specific_local_cautions": [
            "Prediction CEL O16 to Leu352 backbone O is 2.4755 A. Both are acceptor oxygens: this is a close-contact warning, not a favourable hydrogen bond.",
            "Prediction CEL O15 to Ile523 CD1 is 2.6538 A, a VDW-overlap warning. The limited gross screen passing does not certify local geometry as ideal.",
            "Reference CEL-A has wwPDB clashes and bond/angle outliers; its 2.2313 A N3–Leu352 O and 2.3306 A N3–Gln192 OE1 contacts are not ideal teaching targets.",
            "3KK6 Fe–His388 NE2 is 3.8804 A in A and 3.7708 A in B; prediction 2.8543 A. Metal coordination is not validated by this pose comparison.",
        ],
        "local_confidence": confidence,
        "limitations": [
            "Mouse prediction versus ovine 3KK6 reference: RMSD includes species/construct and experimental-model differences, not pure AI error. Do not rank it against mouse COX-2/CEL RMSD.",
            "Mouse P22437 Gln515 (input 479) aligns to ovine 3KK6 His513; do not transfer the usual COX-1 His513 label blindly to the mouse model.",
            "3KK6 CEL-A has occupancy 1.0; CEL-B 0.5. Protein alternate conformers and zero-occupancy atoms are explicitly handled. Experimental resolution is 2.75 A, not an atomwise error bar.",
            "One prediction and retrospective reference; possible training exposure not established.",
            "Monomer with one ligand and HEM; experiment is dimeric and has waters/glycans/detergent not supplied to prediction.",
            "Neutral celecoxib is the explicit model form; no pH-dependent binding simulation was performed.",
            "Heme Fe–His coordination is not validated, and this experimental reference itself does not provide an ideal Fe–His geometry.",
            "Distances alone do not prove hydrogen bonds, energies, binding strength, inhibition or selectivity.",
            "Experimental structure resolution and different deposited ligand conformations limit numerical interpretation.",
        ],
        "decision_de": "Für den gekennzeichneten Celecoxib-Posevergleich mit Schaf-COX-1 geeignet. Kein weiterer COX-1/Celecoxib-Lauf für dieses Lernziel erforderlich. Daraus folgen keine Aussage zur Hemmwirkung oder Selektivität und keine Rangliste gegenüber COX-2.",
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, payload in (("scientific-review.json", report), ("technical-validation-rechecked.json", technical),
                              ("pose-check-rechecked.json", geometry), ("aligned-prediction-coordinates.json", aligned_a)):
        (output_dir / filename).write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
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
    parser.add_argument("--return-archive", required=True, type=Path)
    args = parser.parse_args()
    report = review(args.run_directory, args.repository, args.reference_cif, args.output_dir, args.return_archive)
    print(json.dumps({"status": report["status"], "main_reference": "3KK6 A",
                      "protein_ca_rmsd_angstrom": report["reference_comparisons"]["A"]["protein_alignment"]["rmsd_angstrom"],
                      "ligand_pose_rmsd_angstrom": report["reference_comparisons"]["A"]["ligand_pose"]["rmsd_angstrom"],
                      "both_ligand_pose_rmsds_angstrom": {c: v["ligand_pose"]["rmsd_angstrom"] for c, v in report["reference_comparisons"].items()},
                      "output_dir": str(args.output_dir)}, indent=2))


if __name__ == "__main__":
    main()
