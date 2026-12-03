#!/usr/bin/env python3
"""Build the fixed, offline V0.5b four-case teaching package.

No inference, coordinate repair, ligand fitting, or new scientific approval is
performed here. The original, bounded scientific reviews remain authoritative.
All source coordinates receive one proper rigid transform into 4PH9-A's frame.
"""
from __future__ import annotations

import argparse
import copy
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

from build_comparison_data import (
    ROOT, REFERENCE, PILOT_INPUT, sha, read_json, require_hash, source_record,
    null, pack_atoms, expand_atoms, light_atom,
)
from review_pilot_20261202 import (
    cif_atoms, xyz, one_sdf, stereo_from_xyz, chiral_records, load_safe_arrays,
)
from review_matrix_20261203 import reference_data as read_3ln1, ccd_heavy_graph
from review_cox1_ibuprofen_20261203 import reference_data as read_1eqg
from review_cox1_celecoxib_20261203 import reference_data as read_3kk6


OUT = Path("data/matrix-comparison/v0.5b")
BASE_SHA = "07ed04f5f0fb7248131c2158deb53afdbc091d7ed9db9ba696b858b35be48d34"
OVINE_FASTA = Path("docs/matrix-runs/20261203T154242Z-18c5c05e/source/P05979.fasta")
FROZEN_SUPPORT = {
    "data/4ph9/0.2a/ligand-topology.json": "7c1b2209df6189cbc3467fa0c4bd364041e070c341338c7efcc5dcc4b66ad203",
    "data/4ph9/0.2a/source/IBP.cif": "dcf9fa8c27bbbd901c92ae4f1208d3f4a19d72bf6cf14591daf39e5dc42abdef",
    "data/4ph9/0.2a/source/HEM.cif": "80f4134bdc5b18dff8c31477ad8aabad7553a84fa4a5a1960677c733939d1429",
    "data/4ph9/0.2a/ibuprofen-A601.sdf": "b8e4dc0e7927e5d81df11ea88892005a865d51435e9a5c431c22bb8d81d1e737",
    "data/matrix/v0.5a/proteins/cox2.fasta": "a781d5ce3a4bae2b25d3be857d91cee3daf98bd1f69d59ec6d0eb64ef46c1055",
    "data/matrix/v0.5a/proteins/cox1-residue-map.json": "77dd20c81d3f6352abb0d11a7ca2f151e43232b4a998ab6797dc2919bb506d67",
    OVINE_FASTA.as_posix(): "915ce52baedb6b27eb6333d3d907372f940f841b9cee2754983d20fc79b246c2",
}
CASE_SPECS = (
    dict(id="cox2-ibuprofen", enzyme="cox2", ligand="ibuprofen", component="IBP",
         pdb="4PH9", run="20261203T080559Z-02e182a1", group="pilots",
         review_sha="fa5074a5fee63c89050ee5c30e3e03daf70b7a4467af2dd4615b608808ced630",
         document="COX_Pilot_Nachpruefung_V0.4c.md", fit_count=549,
         contacts=(("arg120", "Arg120", 89, "NH2", "O2"),
                   ("tyr355", "Tyr355", 324, "OH", "O2"))),
    dict(id="cox2-celecoxib", enzyme="cox2", ligand="celecoxib", component="CEL",
         pdb="3LN1", run="20261203T091200Z-4c7eb3dd", group="matrix-runs",
         review_sha="06d5328afded86e49ba94985d451dec5dfbfcb21cff04191ae769ed315faf67d",
         document="COX2_Celecoxib_Nachpruefung_V0.5a.md", fit_count=549,
         contacts=(("ser353", "Ser353", 322, "O", "N3"),
                   ("his90", "His90", 58, "NE2", "O2"))),
    dict(id="cox1-ibuprofen", enzyme="cox1", ligand="ibuprofen", component="IBP",
         pdb="1EQG", run="20261203T105057Z-73451450", group="matrix-runs",
         review_sha="fe6e696df47ee09b7dad1d0c95eb7b844b33e1e9dcbeda190bb8acd16bdc1481",
         document="COX1_Ibuprofen_Nachpruefung_V0.5a.md", fit_count=548,
         contacts=(("arg120", "Arg120", 89, "NH2", "O1"),
                   ("tyr355", "Tyr355", 324, "OH", "O1"))),
    dict(id="cox1-celecoxib", enzyme="cox1", ligand="celecoxib", component="CEL",
         pdb="3KK6", run="20261203T154242Z-18c5c05e", group="matrix-runs",
         review_sha="aada057b5061eccf5e0bce94140ee752b69c31eb428dd74efd789db820300b89",
         document="COX1_Celecoxib_Nachpruefung_V0.5a.md", fit_count=548,
         contacts=(("leu352", "Leu352", 321, "O", "N3"),
                   ("gln192", "Gln192", 161, "OE1", "N3"))),
)
EXPECTED_INVENTORIES = {
    "4PH9": (4472, 15, 43), "3LN1": (4474, 26, 43),
    "1EQG": (4477, 15, 43), "3KK6": (4371, 26, 43),
}
FORMULA = "display_xyz = original_xyz @ rotation + translation_angstrom"


def ca_by_position(atoms):
    result = {int(a["label_seq_id"]): a for a in atoms
              if a["label_asym_id"] == "A" and a["label_atom_id"] == "CA"}
    if len(result) != sum(a["label_asym_id"] == "A" and a["label_atom_id"] == "CA" for a in atoms):
        raise ValueError("C-alpha identifiers are not unique")
    return result


def proper_fit(first, second):
    x, y = np.asarray(first), np.asarray(second)
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    return rotation, translation


def proper_transform(rotation, translation):
    rotation, translation = np.asarray(rotation), np.asarray(translation)
    if (rotation.shape != (3, 3) or translation.shape != (3,)
            or not np.isfinite(rotation).all() or not np.isfinite(translation).all()
            or not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-12, rtol=0)
            or abs(np.linalg.det(rotation) - 1) > 1e-12):
        raise ValueError("Display transform is not a proper rigid transform")


def select_complex(raw, component, prediction=False):
    if prediction:
        selected = [a for a in raw if a["label_asym_id"] in ("A", "L", "H")]
        if len(selected) != len(raw):
            raise ValueError("Unexpected extra prediction chains")
    else:
        selected = [a for a in raw if a["auth_asym_id"] == "A"
                    and a["type_symbol"] not in ("H", "D")
                    and float(a["occupancy"]) > 0
                    and ((a["group_PDB"] == "ATOM" and a["label_asym_id"] == "A")
                         or a["label_comp_id"] in (component, "HEM"))]
    identities = [(a["label_asym_id"], a["label_seq_id"], a["label_atom_id"]) for a in selected]
    if len(identities) != len(set(identities)):
        raise ValueError("Selected source atoms are not unique")
    if any(a["pdbx_PDB_model_num"] != "1" or a["type_symbol"] in ("H", "D") for a in selected):
        raise ValueError("Only the reviewed model-1 heavy atoms are expected")
    return selected


def normalize_atoms(raw, prefix, rotation, translation):
    proper_transform(rotation, translation)
    return [{
        "id": prefix + a["id"], "source_atom_id": a["id"],
        "model": a["pdbx_PDB_model_num"], "group": a["group_PDB"],
        "label_atom_id": a["label_atom_id"], "label_comp_id": a["label_comp_id"],
        "label_asym_id": a["label_asym_id"], "label_seq_id": null(a["label_seq_id"]),
        "auth_asym_id": a["auth_asym_id"], "auth_seq_id": a["auth_seq_id"],
        "element": a["type_symbol"], "alt_id": null(a["label_alt_id"]),
        "insertion_code": null(a["pdbx_PDB_ins_code"]), "occupancy": float(a["occupancy"]),
        "b_factor": float(a["B_iso_or_equiv"]),
        "xyz": (xyz(a) @ rotation + translation).tolist(),
    } for a in raw]


def consensus_sequence_pairs(base_sequence, reference_sequence):
    """Use only sequence evidence, retaining pairs common to all best alignments."""
    aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-0.5)
    aligner.end_insertion_score = aligner.end_deletion_score = 0
    alignments = aligner.align(base_sequence, reference_sequence)
    if not 1 <= len(alignments) <= 16:
        raise ValueError("Unexpected sequence-alignment ambiguity in fixed references")
    pair_sets = [{(int(i) + 3, int(j) + 1) for i, j in zip(*a.indices, strict=True) if i >= 0 and j >= 0}
                 for a in alignments]
    common = set.intersection(*pair_sets)
    return sorted(common), {
        "method": "BLOSUM62; global alignment; internal gap open -10, extension -0.5; free terminal gaps",
        "base_sequence": "Q05769 20–568; 549 natural residues; HH expression tag excluded",
        "equal_best_alignment_count": len(alignments), "sequence_score": float(alignments.score),
        "ambiguity_policy": "Intersection of the residue pairs in every equally optimal sequence alignment; no coordinate-based tie-break",
        "excluded_ambiguous_pairs": [list(p) for p in sorted(set.union(*pair_sets) - common)],
    }


def current_ovine_mapping(repository, spec, data):
    """Distinguish deposited database coordinates from the saved current sequence."""
    reference = "".join(data["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
    sequence = "".join(l.strip() for l in (repository / OVINE_FASTA).read_text().splitlines() if not l.startswith(">"))
    aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-0.5)
    aligner.end_insertion_score = aligner.end_deletion_score = 0
    alignments = aligner.align(reference, sequence)
    if len(alignments) != 1:
        raise ValueError("Current ovine UniProt mapping is ambiguous")
    pairs = [(int(i) + 1, int(j) + 1) for i, j in zip(*alignments[0].indices, strict=True) if i >= 0 and j >= 0]
    offset = 20 if spec["pdb"] == "1EQG" else 31
    if pairs != [(i, i + offset) for i in range(1, len(reference) + 1)]:
        raise ValueError("Current ovine UniProt sequence mapping changed")
    mismatches = [{"reference_label_seq_id": i, "current_uniprot_position": j,
                   "reference_amino_acid": reference[i - 1], "uniprot_amino_acid": sequence[j - 1]}
                  for i, j in pairs if reference[i - 1] != sequence[j - 1]]
    if [(m["current_uniprot_position"], m["reference_amino_acid"], m["uniprot_amino_acid"]) for m in mismatches] != [(164, "G", "D"), (193, "G", "S")]:
        raise ValueError("Declared ovine source-sequence differences changed")
    return {"accession": "P05979", "sequence_source": source_record(repository / OVINE_FASTA, repository),
            "method": "Unique full-sequence alignment to the saved current UniProt FASTA; BLOSUM62, gap -10/-0.5, free terminal gaps",
            "optimal_alignment_count": 1, "current_uniprot_position_equals_label_plus": offset,
            "mapped_reference_residues": len(pairs), "source_sequence_differences": mismatches,
            "deposited_database_label_offset": int(data["_struct_ref_seq.db_align_beg"][0]) - 1,
            "note_de": ("1EQG enthält eine ältere Datenbanknummerierung, die um eins von der gespeicherten aktuellen P05979-Sequenz abweicht. Die Matrix zeigt die aktuelle, sequenzgeprüfte Position; Atome und alte Fachprüfung bleiben unverändert."
                        if spec["pdb"] == "1EQG" else "Die hinterlegte und die gespeicherte aktuelle P05979-Nummerierung stimmen überein.")}


def display_fit(spec, data, raw, base_raw, base_sequence):
    base_ca, ref_ca = ca_by_position(base_raw), ca_by_position(raw)
    if spec["pdb"] == "4PH9":
        pairs = [(p, p) for p in range(3, 552)]
        sequence = {"method": "Identity of the unchanged frame reference", "equal_best_alignment_count": 1,
                    "excluded_ambiguous_pairs": [], "expression_tags_in_fit": False}
        rotation, translation = np.eye(3), np.zeros(3)
    else:
        entity_index = data["_entity_poly.entity_id"].index("1")
        reference_sequence = "".join(data["_entity_poly.pdbx_seq_one_letter_code_can"][entity_index].split())
        pairs, sequence = consensus_sequence_pairs(base_sequence, reference_sequence)
        pairs = [(b, r) for b, r in pairs if b in base_ca and r in ref_ca]
        rotation, translation = proper_fit([xyz(ref_ca[r]) for b, r in pairs], [xyz(base_ca[b]) for b, r in pairs])
    expected = 549 if spec["enzyme"] == "cox2" else 547
    if len(pairs) != expected or dict(pairs)[492] not in ref_ca:
        raise ValueError("Fixed common-frame C-alpha correspondence changed")
    proper_transform(rotation, translation)
    correspondence = [{
        "frame_label_seq_id": b, "reference_label_seq_id": r,
        "frame_atom_site_id": base_ca[b]["id"], "reference_atom_site_id": ref_ca[r]["id"],
        "frame_residue": base_ca[b]["label_comp_id"], "reference_residue": ref_ca[r]["label_comp_id"],
    } for b, r in pairs]
    residual = np.array([xyz(ref_ca[r]) for b, r in pairs]) @ rotation + translation - np.array([xyz(base_ca[b]) for b, r in pairs])
    return {
        "id": spec["pdb"].lower() + "-A-to-4ph9-A", "atom_count": len(pairs),
        "rotation": rotation.tolist(), "translation_angstrom": translation.tolist(),
        "rotation_determinant": float(np.linalg.det(rotation)),
        "protein_ca_display_rmsd_angstrom": float(np.sqrt(np.mean(np.sum(residual ** 2, axis=1)))),
        "purpose": "Display registration only; does not replace the original within-case review fit or pose RMSD",
        "formula": FORMULA, "ligand_refit": False, "coordinate_repair": False,
        "reflection": False, "outlier_rejection": False,
        "sequence_alignment": sequence, "correspondence": correspondence,
    }


def reference_templates(repository):
    topology = read_json(repository / REFERENCE / "ligand-topology.json")
    templates = {i["component_id"]: i for i in topology["instances"] if i["auth_asym_id"] == "A"}
    ccd_path = repository / "data/matrix/v0.5a/source/CEL.cif"
    require_hash(ccd_path, "b67374467472632f8e6e0e34381caf2ea82745f25c80388f8640e55a538423f8")
    data = MMCIF2Dict(str(ccd_path))
    atoms = [{"label_atom_id": n, "element": e, "ccd_formal_charge": int(c)}
             for n, e, c in zip(data["_chem_comp_atom.atom_id"], data["_chem_comp_atom.type_symbol"],
                                data["_chem_comp_atom.charge"], strict=True) if e not in ("H", "D")]
    heavy_names = {a["label_atom_id"] for a in atoms}
    bonds = [{"atom_names": [a, b], "numeric_order": {"SING": 1, "DOUB": 2, "TRIP": 3}[o],
              "aromatic": ar == "Y", "metal_coordination": False, "kind": "ccd_bond"}
             for a, b, o, ar in zip(data["_chem_comp_bond.atom_id_1"], data["_chem_comp_bond.atom_id_2"],
                                    data["_chem_comp_bond.value_order"], data["_chem_comp_bond.pdbx_aromatic_flag"], strict=True)
             if a in heavy_names and b in heavy_names]
    templates["CEL"] = {"atoms": atoms, "bonds": bonds}
    return templates


def make_instance(dataset_id, atoms, component, template=None, graph=None, names=None):
    if template is not None:
        names = [a["label_atom_id"] for a in template["atoms"]]
    by_name = {a["label_atom_id"]: a for a in atoms}
    if set(by_name) != set(names) or len(by_name) != len(atoms):
        raise ValueError("A source component does not match its exact graph atom names")
    ordered = [by_name[n] for n in names]
    if template is not None:
        for expected, atom in zip(template["atoms"], ordered, strict=True):
            if expected["element"].upper() != atom["element"].upper():
                raise ValueError("CCD/source atom element mismatch")
        edges = [copy.deepcopy(b) for b in template["bonds"]]
        charges = [a.get("ccd_formal_charge") for a in template["atoms"]]
    else:
        if graph.GetNumAtoms() != len(names):
            raise ValueError("Parser graph/source atom count mismatch")
        for index, atom in enumerate(ordered):
            if graph.GetAtomWithIdx(index).GetSymbol().upper() != atom["element"].upper():
                raise ValueError("Parser/source atom element mismatch")
        edges = [{"atom_names": [names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]],
                  "numeric_order": b.GetBondTypeAsDouble(), "aromatic": b.GetIsAromatic(),
                  "metal_coordination": False, "kind": "verified_parser_graph_bond"} for b in graph.GetBonds()]
        charges = [a.GetFormalCharge() for a in graph.GetAtoms()]
    bonds = [{k: copy.deepcopy(b[k]) for k in ("atom_names", "numeric_order", "aromatic", "metal_coordination", "kind")}
             | {"a": by_name[b["atom_names"][0]]["id"], "b": by_name[b["atom_names"][1]]["id"]} for b in edges]
    first = ordered[0]
    return {
        "instance_id": f"{dataset_id}:1:{first['label_asym_id']}:{first['label_comp_id']}:{first['auth_seq_id']}",
        "component_id": component, "source_component_id": first["label_comp_id"],
        "model": "1", "label_asym_id": first["label_asym_id"],
        "auth_asym_id": first["auth_asym_id"], "auth_seq_id": first["auth_seq_id"],
        "atoms": [light_atom(a) | {"graph_formal_charge": c} for a, c in zip(ordered, charges, strict=True)],
        "bonds": bonds,
        "graph_note": ("Unveränderter Parsergraph; Ladungen sind Modellvorgaben." if graph is not None
                       else "CCD-Anzeigegraph; daraus folgt kein experimentell bestimmter Protonierungs- oder Oxidationszustand."),
    }


def check_processed_graphs(path, template, ligand_names, ligand_graph):
    processed = load_safe_arrays(path, ("atoms", "bonds", "chains"))
    chain = next(c for c in processed["chains"] if str(c["name"]) == "H")
    edges = {tuple(sorted((str(processed["atoms"][int(b["atom_1"])]["name"]),
                           str(processed["atoms"][int(b["atom_2"])]["name"]))))
             for b in processed["bonds"] if b["chain_1"] == chain["asym_id"] and b["chain_2"] == chain["asym_id"]}
    if edges != {tuple(sorted(b["atom_names"])) for b in template["bonds"]}:
        raise ValueError("Original HEM graph does not match the reviewed CCD display graph")
    ligand_chain = next(c for c in processed["chains"] if str(c["name"]) == "L")
    start, count = int(ligand_chain["atom_idx"]), int(ligand_chain["atom_num"])
    if list(processed["atoms"]["name"][start:start + count]) != ligand_names:
        raise ValueError("Ligand graph order does not match the original typed atom identities")
    ligand_edges = {tuple(sorted((str(processed["atoms"][int(b["atom_1"])]["name"]),
                                 str(processed["atoms"][int(b["atom_2"])]["name"]))))
                   for b in processed["bonds"] if b["chain_1"] == ligand_chain["asym_id"] and b["chain_2"] == ligand_chain["asym_id"]}
    expected = {tuple(sorted((ligand_names[b.GetBeginAtomIdx()], ligand_names[b.GetEndAtomIdx()]))) for b in ligand_graph.GetBonds()}
    if ligand_edges != expected:
        raise ValueError("Original typed ligand edges do not match the parser graph")


def uniprot_position(spec, role, position, base_rows):
    if role == "prediction":
        return (position + 36, "P22437") if spec["enzyme"] == "cox1" else (base_rows[position]["mouse_uniprot_position"], "Q05769")
    if spec["pdb"] == "4PH9":
        return base_rows[position]["mouse_uniprot_position"], "Q05769"
    if spec["pdb"] == "3LN1":
        return position + 17, "Q05769"
    return position + (20 if spec["pdb"] == "1EQG" else 31), "P05979"


def hotspot(spec, role, atoms, position, identifier, historical, base_rows):
    selected = [a for a in atoms if a["label_asym_id"] == "A" and a["label_seq_id"] == str(position)]
    if not selected or len({a["label_comp_id"] for a in selected}) != 1:
        raise ValueError("Teaching residue is absent or ambiguous")
    first = selected[0]
    upos, accession = uniprot_position(spec, role, position, base_rows)
    if identifier == "site523":
        expected = "ILE" if spec["enzyme"] == "cox1" else "VAL"
        if first["label_comp_id"] != expected:
            raise ValueError("The corresponding ILE/VAL position does not match the original sequence")
    label = {"ILE": "Isoleucin", "VAL": "Valin", "ARG": "Arginin", "TYR": "Tyrosin",
             "SER": "Serin", "HIS": "Histidin", "LEU": "Leucin", "GLN": "Glutamin"}[first["label_comp_id"]]
    number = int("".join(c for c in historical if c.isdigit()))
    return {
        "id": identifier, "historical_id": historical, "historical_position": number,
        "display_label": label, "comparison_label": f"{label} · Vergleichsposition {number}", "residue_name": first["label_comp_id"],
        "label_asym_id": "A", "label_seq_id": str(position), "auth_seq_id": first["auth_seq_id"],
        "uniprot_position": upos, "uniprot_accession": accession,
        "mapping_unambiguous": True, "atom_ids": [a["id"] for a in selected],
        "numbering_note": "Vergleichsposition, Atomdatei-Nummer und UniProt-Position sind getrennte Nummerierungen.",
    }


def reviewed_inputs(repository, spec):
    directory = repository / "docs" / spec["group"] / spec["run"]
    path = directory / "scientific-review.json"
    require_hash(path, spec["review_sha"])
    report = read_json(path)
    if report["app_import_ready"] is not True:
        raise ValueError("Only previously reviewed, bounded educational comparisons may be included")
    prediction = directory / "source/input_model_0.cif"
    if spec["pdb"] == "4PH9":
        source = report["sources"]
        expected = source["prediction_mmcif"]["sha256"]
        for name, key in (("parsed-LIG1.sdf", "parser_ligand_graph"), ("processed-structure.npz", "processed_typed_arrays")):
            require_hash(directory / "source" / name, source[key]["sha256"])
        require_hash(repository / PILOT_INPUT / "residue-map.json", source["residue_map"]["sha256"])
        require_hash(repository / PILOT_INPUT / "comparison.json", source["comparison"]["sha256"])
    else:
        expected = report["sources"]["prediction_mmcif_sha256"]
        manifest_path = directory / "source/run-manifest.json"
        require_hash(manifest_path, report["sources"]["original_manifest_sha256"])
        manifest = read_json(manifest_path)
        for name, suffix in (("parsed-LIG1.sdf", "chemistry/parsed-LIG1.sdf"),
                             ("processed-structure.npz", "processed/structures/input.npz")):
            matching = [f for f in manifest["files"] if f["path"].endswith(suffix)]
            if len(matching) != 1:
                raise ValueError("Original manifest lacks a unique graph/typed-array identity")
            require_hash(directory / "source" / name, matching[0]["sha256"])
    require_hash(prediction, expected)
    return directory, path, report, prediction


def within_case_evidence(repository, spec, report, base_rows):
    if spec["pdb"] != "4PH9":
        reviewed = report["reference_comparisons"]["A"]
        fit = reviewed["protein_alignment"]
        return fit, fit["correspondence"], reviewed["ligand_pose"]["atom_mapping"], reviewed["ligand_pose"]["rmsd_angstrom"], reviewed["heme"]
    fit = report["protein_alignment"]
    points = read_json(repository / PILOT_INPUT / "comparison.json")["fit"]["reference_points"]
    correspondence = [{"input_position": p["input_position"],
                       "reference_label_seq_id": base_rows[p["input_position"]]["reference_label_seq_id"],
                       "reference_atom_site_id": p["atom_site_id"]} for p in points]
    return fit, correspondence, report["ligand_comparison"]["chirality_respecting_atom_mapping"], report["ligand_comparison"]["chirality_respecting_pose_rmsd_angstrom"], report["heme"]


def chirality_record(component, role, instance, graph):
    names = [a["label_atom_id"] for a in instance["atoms"]]
    records = chiral_records(stereo_from_xyz(graph, np.array([a["xyz"] for a in instance["atoms"]])), names)
    expected = "S" if component == "IBP" else "achiral"
    if (component == "IBP" and (len(records) != 1 or records[0]["cip"] != "S")) or (component == "CEL" and records):
        raise ValueError("Displayed original stereochemistry differs from the reviewed S/achiral input")
    by_name = {a["label_atom_id"]: a for a in instance["atoms"]}
    center = records[0]["atom_name"] if records else None
    priorities = (("C20", "C26", "C31") if role == "prediction" else ("C1", "C8", "C7")) if records else ()
    return {"expected": expected, "observed": expected, "matches_expected": True,
            "center_atom_id": by_name[center]["id"] if center else None,
            "priority_heavy_atom_ids": [by_name[n]["id"] for n in priorities],
            "implicit_lowest_priority": "H" if records else None,
            "evidence": "Assigned from the original three-dimensional coordinates with the original ligand graph; proper rigid transforms preserve chirality"}


def limitations(spec, role, heme):
    result = ["Ein Strukturvergleich zeigt eine mögliche Lage, keine Hemmstärke, Selektivität oder klinische Wirksamkeit."]
    if role == "prediction":
        result += ["Ein Modelllauf mit einem Monomer und vorgegebenem Protonierungszustand; mögliche Trainingskenntnis verhindert einen unabhängigen Leistungstest."]
    else:
        result += ["Das experimentelle Strukturmodell ist eine Referenz mit eigenen Unsicherheiten; Protonierung und H-Atome sind damit nicht vollständig bestimmt."]
    if spec["enzyme"] == "cox1":
        result += ["Das KI-Modell stammt von der Maus, die experimentelle Referenz vom Schaf. Spezies und Konstrukte unterscheiden sich; keine Genauigkeitsrangliste zwischen Enzymen.",
                   "An Vergleichsposition 513 besitzt Maus-COX-1 Gln515; die Schafreferenz His513. Der Unterschied wird nicht als identische Aminosäure beschriftet."]
    distances = heme.get("Fe_His_NE2_angstrom", heme.get("Fe_His_auth_A389_NE2_angstrom"))
    result += [f"Häm–Histidin-Abstand: KI {distances['prediction']:.2f} Å, Referenz {distances['reference']:.2f} Å. Die Metallkoordination ist damit nicht vollständig bestätigt.".replace(".", ",", 2)]
    if spec["pdb"] == "3KK6":
        result += ["3KK6-A enthält ungewöhnlich kurze CEL-N3-Kontakte zu Leu352-O und Gln192-OE1; der wwPDB-Bericht markiert sie als Atomüberlappungen. Kurzer Abstand bedeutet hier keine stärkere Bindung.",
                   "Auch im KI-Modell bleiben ein kurzer O···O-Kontakt (O16–Leucin-O, 2,48 Å) und eine Überlappung nahe Isoleucin an Vergleichsposition 523 (O15–CD1, 2,65 Å).",
                   "Die lange Häm–Histidin-Distanz der Referenz 3KK6 ist selbst kein Idealmaß. Alternativlagen wurden nach Belegung des ganzen Restes ausgewählt; Nullbelegung und H-Atome sind ausgeschlossen."]
    return result


def build(repository=ROOT):
    repository = Path(repository).resolve()
    require_hash(repository / REFERENCE / "source/4PH9.cif", BASE_SHA)
    for path, digest in FROZEN_SUPPORT.items():
        require_hash(repository / path, digest)
    base_data = MMCIF2Dict(str(repository / REFERENCE / "source/4PH9.cif"))
    base_raw = select_complex([a for a in cif_atoms(repository / REFERENCE / "source/4PH9.cif")
                               if a["label_alt_id"] in (".", "?", "A")], "IBP")
    base_rows = {r["input_position"]: r for r in read_json(repository / PILOT_INPUT / "residue-map.json")["residues"]}
    base_sequence = "".join(l.strip() for l in (repository / "data/matrix/v0.5a/proteins/cox2.fasta").read_text().splitlines() if not l.startswith(">"))[2:]
    if len(base_sequence) != 549:
        raise ValueError("Natural common-frame sequence changed")
    templates = reference_templates(repository)
    ibp_graph = one_sdf(repository / REFERENCE / "ibuprofen-A601.sdf")
    cel_graph, cel_names = ccd_heavy_graph(repository / "data/matrix/v0.5a/source/CEL.cif")
    if cel_names != [a["label_atom_id"] for a in templates["CEL"]["atoms"]]:
        raise ValueError("CEL CCD graph order differs")
    cases, datasets, frame_fits, sources = [], [], {}, set(FROZEN_SUPPORT)
    for path in (REFERENCE / "source/4PH9.cif", REFERENCE / "ligand-topology.json", REFERENCE / "ibuprofen-A601.sdf",
                 REFERENCE / "source/IBP.cif", REFERENCE / "source/HEM.cif", PILOT_INPUT / "residue-map.json",
                 PILOT_INPUT / "comparison.json", Path("data/matrix/v0.5a/proteins/cox2.fasta"),
                 Path("data/matrix/v0.5a/proteins/cox1-residue-map.json"), Path("data/matrix/v0.5a/source/CEL.cif")):
        sources.add(path.as_posix())
    for spec in CASE_SPECS:
        directory, review_path, report, prediction_path = reviewed_inputs(repository, spec)
        if spec["pdb"] == "4PH9":
            reference_path = repository / REFERENCE / "source/4PH9.cif"
            data, reference_raw = base_data, base_raw
        else:
            reference_path = directory / "source" / (spec["pdb"] + ".cif.gz")
            data, raw = {"3LN1": read_3ln1, "1EQG": read_1eqg, "3KK6": read_3kk6}[spec["pdb"]](reference_path)
            reference_raw = select_complex(raw, spec["component"])
        prediction_raw = select_complex(cif_atoms(prediction_path), spec["component"], prediction=True)
        fit, correspondence, atom_map, pose_rmsd, heme = within_case_evidence(repository, spec, report, base_rows)
        if len(correspondence) != spec["fit_count"] or fit["atom_count"] != spec["fit_count"]:
            raise ValueError("Original within-case fit inventory changed")
        # Independently recompute from the published correspondence, then retain
        # the reviewed transform verbatim for composition (never a new refit).
        pca, rca = ca_by_position(prediction_raw), ca_by_position(reference_raw)
        xx = np.array([xyz(pca[r["input_position"]]) for r in correspondence])
        yy = np.array([xyz(rca[int(r["reference_label_seq_id"])]) for r in correspondence])
        check_r, check_t = proper_fit(xx, yy)
        own_r, own_t = np.array(fit["rotation"]), np.array(fit["translation_angstrom"])
        if not np.allclose(check_r, own_r, atol=1e-12, rtol=0) or not np.allclose(check_t, own_t, atol=1e-12, rtol=0):
            raise ValueError("Original review protein transform cannot be reproduced")
        display = display_fit(spec, data, reference_raw, base_raw, base_sequence)
        frame_fits[spec["pdb"]] = display
        disp_r, disp_t = np.array(display["rotation"]), np.array(display["translation_angstrom"])
        base_to_ref = {r["frame_label_seq_id"]: r["reference_label_seq_id"] for r in display["correspondence"]}
        ref_to_input = {int(r["reference_label_seq_id"]): r["input_position"] for r in correspondence}
        source_species = "Mus musculus" if spec["enzyme"] == "cox2" else "Ovis aries"
        ovine_mapping = current_ovine_mapping(repository, spec, data) if spec["enzyme"] == "cox1" else None
        review_record = source_record(review_path, repository)
        document = (directory / spec["document"]).relative_to(repository).as_posix()
        case = {
            "id": spec["id"], "enzyme": spec["enzyme"], "ligand": spec["ligand"],
            "label": f"COX-{spec['enzyme'][-1]} · {'S-Ibuprofen' if spec['component'] == 'IBP' else 'Celecoxib'}",
            "ligand_component_id": spec["component"], "prediction_id": spec["id"] + "-prediction",
            "experiment_id": spec["id"] + "-experiment", "pdb_id": spec["pdb"],
            "experimental_species": source_species, "prediction_species": "Mus musculus",
            "pose_rmsd_angstrom": pose_rmsd, "scientific_review": review_record,
            "review_document": document, "review_status": "reviewed_for_educational_comparison",
            "within_case_protein_fit_count": fit["atom_count"], "display_reference_fit_id": display["id"],
            "ligand_atom_mapping": copy.deepcopy(atom_map),
            "interpretation": "Die Abweichung beschreibt ausschließlich die Lage innerhalb dieses Falls; kein Vergleich der Hemmstärke zwischen Fällen.",
        }
        if ovine_mapping is not None:
            case["reference_uniprot_mapping"] = ovine_mapping
        cases.append(case)
        graph_path, processed_path = directory / "source/parsed-LIG1.sdf", directory / "source/processed-structure.npz"
        graph = one_sdf(graph_path)
        if spec["pdb"] == "4PH9":
            names = report["ligand_chemistry"]["npz_atom_names_in_sdf_order"]
        else:
            names = read_json(directory / "pose-check-rechecked.json")["mapping"]["atom_names_in_graph_order"]
        if Chem.GetFormalCharge(graph) != (-1 if spec["component"] == "IBP" else 0):
            raise ValueError("Original input charge assumption changed")
        check_processed_graphs(processed_path, templates["HEM"], names, graph)
        for path in (review_path, reference_path, prediction_path, graph_path, processed_path, directory / "source/run-manifest.json"):
            sources.add(path.relative_to(repository).as_posix())
        if spec["pdb"] != "4PH9":
            sources.add((directory / "pose-check-rechecked.json").relative_to(repository).as_posix())
        if spec["pdb"] == "3KK6":
            sources.add((directory / "source/3KK6-validation.xml.gz").relative_to(repository).as_posix())
        case_datasets = []
        for role, raw, path in (("experiment", reference_raw, reference_path), ("prediction", prediction_raw, prediction_path)):
            identifier = spec["id"] + "-" + role
            prefix = identifier + ":1:"
            rotation = own_r @ disp_r if role == "prediction" else disp_r
            translation = own_t @ disp_r + disp_t if role == "prediction" else disp_t
            atoms = normalize_atoms(raw, prefix, rotation, translation)
            drug = [a for a in atoms if a["label_comp_id"] == ("LIG1" if role == "prediction" else spec["component"])]
            hem = [a for a in atoms if a["label_comp_id"] == "HEM"]
            protein = [a for a in atoms if a["label_asym_id"] == "A" and a["group"] == "ATOM"]
            inventory = {"protein_heavy_atoms": len(protein), "ligand_heavy_atoms": len(drug),
                         "heme_heavy_atoms": len(hem), "total_atoms": len(atoms)}
            if role == "experiment" and (len(protein), len(drug), len(hem)) != EXPECTED_INVENTORIES[spec["pdb"]]:
                raise ValueError("Full reviewed experimental inventory changed")
            if len(atoms) != len(protein) + len(drug) + len(hem) or len(hem) != 43:
                raise ValueError("Complex has extra or missing atoms")
            drug_instance = make_instance(identifier, drug, spec["component"],
                template=templates[spec["component"]] if role == "experiment" else None,
                graph=graph if role == "prediction" else None, names=names if role == "prediction" else None)
            heme_instance = make_instance(identifier, hem, "HEM", template=templates["HEM"])
            positions = {base: (ref_to_input[ref] if role == "prediction" else ref) for base, ref in base_to_ref.items()
                         if role != "prediction" or ref in ref_to_input}
            hotspots = [hotspot(spec, role, atoms, positions[492], "site523", "Ile523" if spec["enzyme"] == "cox1" else "Val523", base_rows)]
            # Keep the second species-sensitive teaching position accurately named.
            h513 = "Arg513" if spec["enzyme"] == "cox2" else ("Gln513" if role == "prediction" else "His513")
            hotspots.append(hotspot(spec, role, atoms, positions[482], "site513", h513, base_rows))
            contacts = []
            by_id = {a["id"]: a for a in atoms}
            drug_by_name = {a["label_atom_id"]: a for a in drug}
            for cid, historical, base_position, protein_name, reference_ligand_name in spec["contacts"]:
                h = hotspot(spec, role, atoms, positions[base_position], cid, historical, base_rows)
                hotspots.append(h)
                pa = next(by_id[i] for i in h["atom_ids"] if by_id[i]["label_atom_id"] == protein_name)
                mapping = next(m for m in atom_map if m["reference_atom_name"] == reference_ligand_name)
                ligand_name = mapping["prediction_atom_name"] if role == "prediction" else reference_ligand_name
                la = drug_by_name[ligand_name]
                distance = float(np.linalg.norm(np.array(pa["xyz"]) - la["xyz"]))
                if spec["pdb"] != "4PH9":
                    reviewed = [c for c in report["reference_comparisons"]["A"]["corresponding_polar_contacts"]
                                if int(c["historical_number"]) == h["historical_position"] and c["protein_atom"] == protein_name
                                and c["reference_ligand_atom"] == reference_ligand_name]
                    if len(reviewed) != 1 or abs(distance - reviewed[0][role.replace("experiment", "reference") + "_distance_angstrom"]) > 1e-10:
                        raise ValueError("Fixed source-owned contact differs from the scientific review")
                contact = {
                    "id": cid, "title": f"{historical} · {protein_name}–{ligand_name}",
                    "historical_id": historical, "hotspot_id": cid,
                    "protein_atom_id": pa["id"], "ligand_atom_id": la["id"],
                    "protein_atom_name": protein_name, "ligand_atom_name": ligand_name,
                    "reference_ligand_atom_name": reference_ligand_name,
                    "distance_angstrom": distance,
                    "correspondence_basis": "Festes Atompaar aus der Fachprüfung; identische graphbasierte Ligandenzuordnung beim Quellenwechsel; keine Wahl des kürzesten Kontakts.",
                    "interpretation": "Geometrischer Abstand zweier Atome desselben Datensatzes; keine Bindungsenergie und kein alleiniger Nachweis einer Wasserstoffbrücke.",
                }
                if spec["pdb"] == "3KK6" and role == "experiment":
                    contact["caution"] = "Ungewöhnlich kurzer Kontakt; im wwPDB-Bericht als Atomüberlappung markiert. Nicht als besonders starke Wasserstoffbrücke deuten."
                if spec["pdb"] == "3KK6" and role == "prediction":
                    contact["caution"] = "Im Umfeld bleiben ein kurzer O···O-Kontakt und eine Überlappung nahe Ile523; diese Abstandslinie allein validiert die Pose nicht."
                contacts.append(contact)
            source = {"species": "Mus musculus" if role == "prediction" else source_species,
                      "mmcif": source_record(path, repository), "scientific_review": review_record,
                      "review_document": document}
            if role == "prediction":
                source |= {"run_id": spec["run"], "model": "Boltz-2", "monomer": True,
                           "parser_ligand_graph": source_record(graph_path, repository),
                           "processed_typed_arrays": source_record(processed_path, repository)}
            else:
                source |= {"pdb_id": spec["pdb"], "auth_chain": "A", "url": "https://www.rcsb.org/structure/" + spec["pdb"],
                           "mmcif_uncompressed_sha256": BASE_SHA if spec["pdb"] == "4PH9" else report["sources"]["reference_mmcif_uncompressed_sha256"]}
                source["selection"] = {"protein_label_chain": "A", "author_chain_for_ligand_and_heme": "A", "model": "1", "heavy_atoms_only": True,
                                       "whole_residue_altloc_policy": ("Highest mean positive heavy-atom occupancy, then lexical alt ID" if spec["pdb"] == "3KK6"
                                                                       else "Original 4PH9 reviewed policy: nonalternate atoms or alt A; no new occupancy selection" if spec["pdb"] == "4PH9"
                                                                       else "Original reviewed source has no alternate conformers"),
                                       "zero_occupancy_excluded": True,
                                       "alternate_residues": data.get("_review.altloc_selection", [])}
                if ovine_mapping is not None:
                    source["uniprot_mapping"] = ovine_mapping
            alignment = {"rotation": rotation.tolist(), "translation_angstrom": translation.tolist(),
                         "rotation_determinant": float(np.linalg.det(rotation)), "formula": FORMULA,
                         "same_transform_applied_to_all_atoms": True,
                         "reference_display_fit_id": display["id"], "reference_display_fit_atom_count": display["atom_count"],
                         "ligand_refit": False, "coordinate_repair": False, "reflection": False, "outlier_rejection": False}
            if role == "prediction":
                alignment["within_case_reviewed_fit"] = {"rotation": fit["rotation"], "translation_angstrom": fit["translation_angstrom"],
                    "atom_count": fit["atom_count"], "protein_ca_rmsd_angstrom": fit.get("rmsd_angstrom", fit.get("protein_ca_rmsd_angstrom")),
                    "source": review_record, "composition": "R_total = R_review @ R_display; t_total = t_review @ R_display + t_display"}
            packaged_correspondence = copy.deepcopy(correspondence if role == "prediction" else display["correspondence"])
            if spec["pdb"] == "1EQG" and role == "prediction":
                for row in packaged_correspondence:
                    row["legacy_review_ovine_P05979_position"] = row.pop("ovine_P05979_position")
                    row["current_ovine_P05979_position"] = int(row["reference_label_seq_id"]) + 20
            dataset = {
                "id": identifier, "case_id": spec["id"], "role": role, "ligand_component_id": spec["component"],
                "label": (f"Experiment · {spec['pdb']}" if role == "experiment" else "KI-Vorhersage · Boltz-2"),
                "review_status": "experimental_reference" if role == "experiment" else "reviewed_for_educational_comparison",
                "pose_rmsd_angstrom": pose_rmsd if role == "prediction" else None,
                "source": source, "inventory": inventory, "structure": pack_atoms(atoms, prefix, packaged_correspondence),
                "topology": {"instances": [drug_instance, heme_instance]}, "mapping": {"hotspots": hotspots},
                "contacts": contacts, "chirality": chirality_record(spec["component"], role, drug_instance,
                    graph if role == "prediction" else (ibp_graph if spec["component"] == "IBP" else cel_graph)),
                "ligand_chemistry": {"graph_formal_charge": Chem.GetFormalCharge(graph) if role == "prediction" else 0,
                                     "charge_basis": "input_assumption" if role == "prediction" else "CCD_dictionary_representation_not_observed_protonation",
                                     "experimental_protonation_assigned": False},
                "alignment": alignment, "limitations": limitations(spec, role, heme),
                "heme_review": copy.deepcopy(heme),
            }
            if spec["pdb"] == "3KK6":
                dataset["local_cautions_from_review"] = copy.deepcopy(report["specific_local_cautions"])
            datasets.append(dataset)
            case_datasets.append(dataset)
        ref_atoms = {a["source_atom_id"]: a for a in expand_atoms(case_datasets[0]["structure"])}
        pred_atoms = {a["source_atom_id"]: a for a in expand_atoms(case_datasets[1]["structure"])}
        differences = np.array([np.array(pred_atoms[m["prediction_atom_site_id"]]["xyz"]) - ref_atoms[m["reference_atom_site_id"]]["xyz"] for m in atom_map])
        observed_rmsd = float(np.sqrt(np.mean(np.sum(differences ** 2, axis=1))))
        if abs(observed_rmsd - pose_rmsd) > 1e-10:
            raise ValueError("Display registration changed the published within-case pose RMSD")
    return {
        "schema_version": "cox-matrix-v05b", "dataset_version": "0.5b",
        "frame": {"id": "4ph9:deposited", "reference_auth_chain": "A", "coordinate_units": "angstrom",
                  "ligand_refit": False, "coordinate_repair": False, "reflection": False,
                  "formula": FORMULA, "reference_fits": frame_fits,
                  "interpretation": "Gemeinsame Ansicht durch sequenzbasierte Cα-Überlagerung; die ursprünglichen Fachprüfungen und Paarabweichungen bleiben unverändert."},
        "cases": cases, "datasets": datasets,
        "sources": [source_record(repository / p, repository) for p in sorted(sources)],
        "interpretation": "Vier vorbereitete retrospektive Lernvergleiche; keine unabhängige Validierung und kein Selektivitäts- oder Wirksamkeitsranking.",
        "excluded_example": {"run_id": "20261202T211155Z-d6261d9c", "reason": "R-Geometrie des ersten S-Ibuprofen-Versuchs; bleibt ausschließlich im gesonderten Fehlerbeispiel V0.4d."},
    }


def serialized(package):
    return (json.dumps(package, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    repository = args.repository.resolve()
    output = args.output or repository / OUT
    output.mkdir(parents=True, exist_ok=True)
    package = build(repository)
    payload = serialized(package)
    (output / "matrix.json").write_bytes(payload)
    manifest = {
        "schema": "cox-matrix-package-manifest", "schema_version": "0.5b",
        "matrix": {"path": "matrix.json", "sha256": hashlib.sha256(payload).hexdigest(), "bytes": len(payload)},
        "builder": source_record(repository / "scripts/build_matrix_comparison_data.py", repository),
        "sources": package["sources"],
        "case_count": len(package["cases"]), "dataset_count": len(package["datasets"]),
        "reproduction": ".venv/bin/python scripts/build_matrix_comparison_data.py",
        "scientific_scope": "Repackaging and rigid display registration of already reviewed original structures; no new model calculation or expanded scientific approval.",
    }
    (output / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"matrix": manifest["matrix"], "inventories": {d["id"]: d["inventory"] for d in package["datasets"]}}, indent=2))


if __name__ == "__main__":
    main()
