#!/usr/bin/env python3
"""Build the fixed V0.4d classroom comparison from reviewed original data.

Every prediction atom receives the same proper protein-fit transform. No atom
is repaired, reflected, ligand-fitted or rounded. This is a fixed teaching
dataset builder, not a generic importer or a new scientific approval gate.
Run with the repository RDKit/Biopython/numpy environment.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem

from review_pilot_20261202 import (
    cif_atoms, xyz, one_sdf, stereo_from_xyz, chiral_records, load_safe_arrays,
)


ROOT = Path(__file__).resolve().parents[1]
OUT = Path("data/comparison/v0.4d")
REFERENCE = Path("data/4ph9/0.2a")
PILOT_INPUT = Path("data/pilots/4ph9-boltz2/v0.4a")
RUNS = {
    "run1": {
        "run_id": "20261202T211155Z-d6261d9c",
        "prediction": OUT / "source/run1-input_model_0.cif",
        "prediction_sha256": "859a4a6485100165a1b5374e43e8df47a1686f43ba8a9e429c4988cc9463d43c",
        "review_sha256": "a9b5119945327d90b9a9abfe2056da07d9b1d8f9eeaa98f221ecf5e3d6f6c79f",
        "chirality": "R",
    },
    "run2": {
        "run_id": "20261203T080559Z-02e182a1",
        "prediction": Path("docs/pilots/20261203T080559Z-02e182a1/source/input_model_0.cif"),
        "prediction_sha256": "038258822b909fd3fa97f4f6f59a0b3a8b7ff24433ddbffa183be65b1d69036f",
        "review_sha256": "fa5074a5fee63c89050ee5c30e3e03daf70b7a4467af2dd4615b608808ced630",
        "chirality": "S",
    },
}
SHARED_SOURCE = Path("docs/pilots/20261203T080559Z-02e182a1/source")
ATOM_COLUMNS = [
    "source_atom_id", "label_atom_id", "label_comp_id", "label_asym_id",
    "label_seq_id", "auth_asym_id", "auth_seq_id", "element", "group",
    "alt_id", "occupancy", "b_factor", "xyz",
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require_hash(path, expected):
    actual = sha(path)
    if actual != expected:
        raise ValueError(f"Fixed reviewed input has changed: {path} ({actual})")


def source_record(path, repository):
    return {"path": path.relative_to(repository).as_posix(), "sha256": sha(path)}


def null(value):
    return None if value in (".", "?") else value


def pack_atoms(atoms, prefix, correspondence):
    """Columnar storage saves repeated keys, never numerical precision."""
    if any(atom["id"] != prefix + atom["source_atom_id"] for atom in atoms):
        raise ValueError("An atom ID does not match its genuine source ID")
    if any(atom["model"] != "1" or atom["insertion_code"] is not None for atom in atoms):
        raise ValueError("Unexpected model/insertion code in this fixed dataset")
    return {
        "atom_id_prefix": prefix,
        "atom_defaults": {"model": "1", "insertion_code": None},
        "atom_columns": ATOM_COLUMNS,
        "atom_rows": [[atom[column] for column in ATOM_COLUMNS] for atom in atoms],
        "residue_correspondence": correspondence,
    }


def expand_atoms(structure):
    """Equivalent to the small browser loader; used by scientific-data tests."""
    result = []
    for row in structure["atom_rows"]:
        if len(row) != len(structure["atom_columns"]):
            raise ValueError("Invalid packed atom row")
        atom = {**structure["atom_defaults"], **dict(zip(structure["atom_columns"], row, strict=True))}
        atom["id"] = structure["atom_id_prefix"] + atom["source_atom_id"]
        result.append(atom)
    return result


def light_atom(atom):
    return {key: copy.deepcopy(atom[key]) for key in (
        "id", "source_atom_id", "label_atom_id", "element", "xyz",
    )}


def slim_instance(instance):
    return {
        key: copy.deepcopy(instance[key]) for key in (
            "instance_id", "component_id", "model", "label_asym_id",
            "auth_asym_id", "auth_seq_id",
        )
    } | {
        "source_component_id": instance["component_id"],
        "atoms": [light_atom(atom) for atom in instance["atoms"]],
        "bonds": [{key: copy.deepcopy(bond[key]) for key in (
            "a", "b", "atom_names", "numeric_order", "aromatic",
            "metal_coordination", "kind",
        )} for bond in instance["bonds"]],
    }


def reference_dataset(repository, reference_structure, reference_topology, reference_mapping):
    atoms = [copy.deepcopy(atom) for atom in reference_structure["atoms"]
             if atom["model"] == "1" and atom["alt_id"] in (None, "A")
             and atom["auth_asym_id"] == "A"
             and ((atom["group"] == "ATOM" and atom["label_asym_id"] == "A")
                  or atom["label_comp_id"] in ("IBP", "HEM"))]
    hotspots = [copy.deepcopy(h) for h in reference_mapping["hotspots"] if h["label_asym_id"] == "A"]
    instances = [slim_instance(i) for i in reference_topology["instances"] if i["auth_asym_id"] == "A"]
    ligand = next(i for i in instances if i["component_id"] == "IBP")
    by_name = {a["label_atom_id"]: a for a in ligand["atoms"]}
    dataset = {
        "id": "experiment", "label": "Experiment · 4PH9", "kind": "experimental_structure",
        "review_status": "experimental_reference", "pose_rmsd_angstrom": None,
        "source": {
            "pdb_id": "4PH9", "auth_chain": "A", "url": "https://www.rcsb.org/structure/4PH9",
            "mmcif": source_record(repository / REFERENCE / "source/4PH9.cif", repository),
            "interpretation": "Experimentelles Strukturmodell; ausgewählte Untereinheit A. Keine ideale oder fehlerfreie Wahrheit.",
        },
        "chirality": {
            "expected": "S", "observed": "S", "matches_expected": True,
            "center_atom_id": by_name["C6"]["id"],
            "priority_heavy_atom_ids": [by_name[n]["id"] for n in ("C1", "C8", "C7")],
            "implicit_lowest_priority": "H",
        },
        "structure": pack_atoms(atoms, "4ph9:1:", []),
        "topology": {"instances": instances},
        "mapping": {"hotspots": hotspots},
        "metrics": {"protein_ca_rmsd_angstrom": None, "ligand_plddt": None,
                    "Fe_His_auth_A389_NE2_angstrom": 2.118608977985989},
        "limitations": ["Die H-Atome und der Protonierungszustand sind aus dieser Röntgenstruktur allein nicht bestimmt."],
    }
    dataset["contacts"] = make_contacts(dataset, "O2", "fixed reference O2")
    return dataset


def make_contacts(dataset, oxygen_name, basis):
    atoms = expand_atoms(dataset["structure"])
    by_id = {a["id"]: a for a in atoms}
    ligand = next(i for i in dataset["topology"]["instances"] if i["component_id"] == "IBP")
    ligand_atom = next(a for a in ligand["atoms"] if a["label_atom_id"] == oxygen_name)
    contacts = []
    for contact_id, historical_id, protein_name, title in (
        ("arg120", "Arg120", "NH2", "Arg120 · N–O"),
        ("tyr355", "Tyr355", "OH", "Tyr355 · O–O"),
    ):
        hotspot = next(h for h in dataset["mapping"]["hotspots"] if h["historical_id"] == historical_id)
        found = [by_id[i] for i in hotspot["atom_ids"] if by_id[i]["label_atom_id"] == protein_name]
        if len(found) != 1:
            raise ValueError(f"Contact atom not unique: {dataset['id']} {historical_id}")
        protein = found[0]
        contacts.append({
            "id": contact_id, "title": title, "historical_id": historical_id,
            "protein_atom_id": protein["id"], "ligand_atom_id": ligand_atom["id"],
            "protein_atom_name": protein_name, "ligand_atom_name": oxygen_name,
            "protein_source_auth_chain": protein["auth_asym_id"],
            "protein_source_auth_seq_id": protein["auth_seq_id"],
            "reference_ligand_atom_name": "O2", "correspondence_basis": basis,
            "distance_angstrom": float(np.linalg.norm(np.asarray(protein["xyz"]) - ligand_atom["xyz"])),
            "interpretation": "Abstand zwischen zwei Atomen desselben Datensatzes; keine Bindungsenergie oder nachgewiesene Wasserstoffbrücke.",
        })
    return contacts


def prediction_dataset(repository, dataset_id, reference_structure, reference_topology, reference_mapping):
    spec = RUNS[dataset_id]
    report_path = repository / "docs/pilots" / spec["run_id"] / "scientific-review.json"
    prediction_path = repository / spec["prediction"]
    require_hash(report_path, spec["review_sha256"])
    require_hash(prediction_path, spec["prediction_sha256"])
    report = read_json(report_path)
    require_hash(repository / PILOT_INPUT / "comparison.json", report["sources"]["comparison"]["sha256"])
    require_hash(repository / PILOT_INPUT / "residue-map.json", report["sources"]["residue_map"]["sha256"])
    comparison = read_json(repository / PILOT_INPUT / "comparison.json")
    residue_rows = read_json(repository / PILOT_INPUT / "residue-map.json")["residues"]
    residue_map = {r["input_position"]: r for r in residue_rows}
    predicted = cif_atoms(prediction_path)
    by_source_id = {a["id"]: a for a in predicted}
    ca = {int(a["label_seq_id"]): a for a in predicted
          if a["label_asym_id"] == "A" and a["label_atom_id"] == "CA"}
    points = comparison["fit"]["reference_points"]
    if len(predicted) != 4530 or len(ca) != 551 or len(points) != 549:
        raise ValueError("The fixed monomer/fit inventory changed")
    ref_by_id = {a["source_atom_id"]: a for a in reference_structure["atoms"]}
    for point in points:
        row = residue_map[point["input_position"]]
        ref_atom = ref_by_id[point["atom_site_id"]]
        if (row["is_expression_tag"] or row["reference_ca_atom_site_id"] != point["atom_site_id"]
                or not np.array_equal(ref_atom["xyz"], point["xyz_angstrom"])
                or ca[point["input_position"]]["label_comp_id"] != row["residue_name"]):
            raise ValueError("Fixed protein correspondence is inconsistent")
    x = np.array([xyz(ca[p["input_position"]]) for p in points])
    y = np.array([p["xyz_angstrom"] for p in points])
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    proper = np.eye(3)
    proper[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ proper @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    align = report["protein_alignment"]
    if (not np.allclose(rotation, align["rotation"], atol=1e-12, rtol=0)
            or not np.allclose(translation, align["translation_angstrom"], atol=1e-12, rtol=0)
            or abs(np.linalg.det(rotation) - 1) > 1e-12):
        raise ValueError("Recomputed proper transform differs from reviewed transform")
    # Use the stored reviewed values verbatim, not a numerically new BLAS fit.
    rotation = np.array(align["rotation"], dtype=float)
    translation = np.array(align["translation_angstrom"], dtype=float)
    prefix = f"{dataset_id}:1:"
    atoms = []
    for raw in predicted:
        atom = {
            "id": prefix + raw["id"], "source_atom_id": raw["id"],
            "model": raw["pdbx_PDB_model_num"], "group": raw["group_PDB"],
            "label_atom_id": raw["label_atom_id"], "label_comp_id": raw["label_comp_id"],
            "label_asym_id": raw["label_asym_id"], "label_seq_id": null(raw["label_seq_id"]),
            "auth_asym_id": raw["auth_asym_id"], "auth_seq_id": raw["auth_seq_id"],
            "element": raw["type_symbol"], "alt_id": null(raw["label_alt_id"]),
            "insertion_code": null(raw["pdbx_PDB_ins_code"]), "occupancy": float(raw["occupancy"]),
            "b_factor": float(raw["B_iso_or_equiv"]),
            "xyz": (xyz(raw) @ rotation + translation).tolist(),
        }
        atoms.append(atom)
    by_id = {a["id"]: a for a in atoms}
    by_chain_name = {(a["label_asym_id"], a["label_atom_id"]): a for a in atoms if a["group"] == "HETATM"}
    shared = repository / SHARED_SOURCE
    require_hash(shared / "parsed-LIG1.sdf", report["sources"]["parser_ligand_graph"]["sha256"])
    require_hash(shared / "processed-structure.npz", report["sources"]["processed_typed_arrays"]["sha256"])
    graph = one_sdf(shared / "parsed-LIG1.sdf")
    names = report["ligand_chemistry"]["npz_atom_names_in_sdf_order"]
    original_by_name = {a["label_atom_id"]: a for a in predicted if a["label_asym_id"] == "L"}
    original_ligand_xyz = np.array([xyz(original_by_name[n]) for n in names])
    observed = chiral_records(stereo_from_xyz(graph, original_ligand_xyz), names)
    expected_stereo = [{"index_zero_based": 8, "atom_name": "C32", "cip": spec["chirality"]}]
    if observed != expected_stereo:
        raise ValueError("Original-coordinate stereochemistry differs from the fixed review")
    ligand_atoms = [by_chain_name[("L", n)] for n in names]
    ligand_bonds = []
    for bond in graph.GetBonds():
        a, b = [ligand_atoms[index] for index in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())]
        ligand_bonds.append({
            "a": a["id"], "b": b["id"], "atom_names": [a["label_atom_id"], b["label_atom_id"]],
            "numeric_order": bond.GetBondTypeAsDouble(), "aromatic": bond.GetIsAromatic(),
            "metal_coordination": False, "kind": "verified_parser_graph_bond",
        })
    ligand_instance = {
        "instance_id": f"{dataset_id}:1:L:LIG1:1", "component_id": "IBP", "source_component_id": "LIG1",
        "semantic_component_note": "IBP bezeichnet den Lerngegenstand; originale Modellkomponente bleibt LIG1.",
        "model": "1", "label_asym_id": "L", "auth_asym_id": "L", "auth_seq_id": "1",
        "atoms": [light_atom(a) for a in ligand_atoms], "bonds": ligand_bonds,
    }
    reference_heme = next(i for i in reference_topology["instances"] if i["component_id"] == "HEM" and i["auth_asym_id"] == "A")
    heme_atoms = [by_chain_name[("H", a["label_atom_id"])] for a in reference_heme["atoms"]]
    processed = load_safe_arrays(shared / "processed-structure.npz", ("atoms", "bonds", "chains"))
    heme_chain = next(c for c in processed["chains"] if str(c["name"]) == "H")
    source_heme_edges = {
        tuple(sorted((str(processed["atoms"][int(b["atom_1"])]["name"]), str(processed["atoms"][int(b["atom_2"])]["name"]))))
        for b in processed["bonds"] if b["chain_1"] == heme_chain["asym_id"] and b["chain_2"] == heme_chain["asym_id"]
    }
    if source_heme_edges != {tuple(sorted(b["atom_names"])) for b in reference_heme["bonds"]}:
        raise ValueError("HEM heavy-atom graph differs from its reviewed CCD display graph")
    heme_bonds = []
    for bond in reference_heme["bonds"]:
        a, b = [by_chain_name[("H", name)] for name in bond["atom_names"]]
        heme_bonds.append({
            "a": a["id"], "b": b["id"], "atom_names": bond["atom_names"],
            "numeric_order": bond["numeric_order"], "aromatic": bond["aromatic"],
            "metal_coordination": bond["metal_coordination"], "kind": bond["kind"],
        })
    heme_instance = {
        "instance_id": f"{dataset_id}:1:H:HEM:1", "component_id": "HEM", "source_component_id": "HEM",
        "model": "1", "label_asym_id": "H", "auth_asym_id": "H", "auth_seq_id": "1",
        "atoms": [light_atom(a) for a in heme_atoms], "bonds": heme_bonds,
        "graph_note": "CCD-Anzeigegraph mit nachgeprüften Modellkanten; Metallkoordination wird getrennt gekennzeichnet.",
    }
    hotspots = []
    historical_by_position = {}
    for original_hotspot in reference_mapping["hotspots"]:
        if original_hotspot["label_asym_id"] != "A":
            continue
        row = next(r for r in residue_rows if str(r["reference_label_seq_id"]) == original_hotspot["label_seq_id"])
        pos = row["input_position"]
        matching = [a for a in atoms if a["label_asym_id"] == "A" and a["label_seq_id"] == str(pos)]
        if not matching or any(a["label_comp_id"] != original_hotspot["residue_name"] for a in matching):
            raise ValueError("A historical hotspot has changed identity")
        historical_by_position.setdefault(pos, []).append(original_hotspot["historical_id"])
        hotspots.append({
            "historical_id": original_hotspot["historical_id"], "residue_name": row["residue_name"],
            "label_asym_id": "A", "label_seq_id": str(pos), "auth_seq_id": matching[0]["auth_seq_id"],
            "reference_auth_seq_id": row["reference_auth_seq_id"],
            "reference_label_seq_id": str(row["reference_label_seq_id"]),
            "mapping_unambiguous": original_hotspot["mapping_unambiguous"],
            "atom_ids": [a["id"] for a in matching],
        })
    correspondence = [{
        "input_position": r["input_position"], "source_auth_seq_id": str(r["input_position"]),
        "reference_auth_seq_id": r["reference_auth_seq_id"],
        "reference_label_seq_id": str(r["reference_label_seq_id"]),
        "residue_name": r["residue_name"], "is_expression_tag": r["is_expression_tag"],
        "historical_ids": historical_by_position.get(r["input_position"], []),
    } for r in residue_rows]
    is_first = dataset_id == "run1"
    rmsd = report["ligand_comparison"]["chirality_respecting_pose_rmsd_angstrom"]
    if is_first and (rmsd is not None or report["app_import_ready"] is not False):
        raise ValueError("The first run must remain a chemically invalid S-pose example")
    if not is_first and (rmsd is None or report["app_import_ready"] is not True):
        raise ValueError("The second run must carry its bounded reviewed approval")
    dataset = {
        "id": dataset_id, "label": "Lauf 1 · Fehlerbeispiel" if is_first else "Lauf 2 · mit Zusatzbedingungen",
        "kind": "ai_prediction", "review_status": "error_example_only" if is_first else "reviewed_S_pose_comparison",
        "scientific_approval_as_S_pose": not is_first,
        "pose_rmsd_angstrom": rmsd,
        "source": {
            "run_id": spec["run_id"], "mmcif": source_record(prediction_path, repository),
            "scientific_review": source_record(report_path, repository),
            "species": "Mus musculus", "model": "Boltz-2", "monomer": True,
            "use_potentials": not is_first, "seed": 20261202,
        },
        "chirality": {
            "expected": "S", "observed": spec["chirality"], "matches_expected": not is_first,
            "center_atom_id": by_chain_name[("L", "C32")]["id"],
            "priority_heavy_atom_ids": [by_chain_name[("L", n)]["id"] for n in ("C20", "C26", "C31")],
            "implicit_lowest_priority": "H",
            "interpretation": "Geometrie der ausgegebenen Koordinaten; keine Aussage über eine chemische S→R-Reaktion.",
        },
        "structure": pack_atoms(atoms, prefix, correspondence),
        "topology": {"instances": [ligand_instance, heme_instance]},
        "mapping": {"hotspots": hotspots},
        "alignment": copy.deepcopy(align),
        "metrics": {
            "protein_ca_rmsd_angstrom": align["protein_ca_rmsd_angstrom"],
            "ligand_centroid_displacement_angstrom": report["ligand_comparison"]["centroid_displacement_angstrom"],
            "ligand_plddt": report["confidence"]["local"]["L_ibuprofen"]["mean_plddt"],
            "Fe_His_auth_A389_NE2_angstrom": report["heme"]["Fe_His_auth_A389_NE2_angstrom"]["prediction"],
        },
        "limitations": [
            "Retrospektiver Lernvergleich; mögliche Trainingskenntnis und vorbereitete Proteinsequenz erlauben keinen unabhängigen Leistungstest.",
            "Ein Monomer, vorgegebener Protonierungszustand und ein einzelner Modelllauf; keine Vorhersage von Wirksamkeit oder Nebenwirkungen.",
            ("R-Geometrie trotz S-Vorgabe: nur als Fehlerbeispiel zeigen. Ein regulärer S-Pose-RMSD ist nicht definiert." if is_first
             else "S-Geometrie und Lage sind für diesen Lernvergleich verwendbar. Die Häm–Histidin-Koordination weicht weiterhin ab (2,87 statt 2,12 Å)."),
        ],
    }
    mapping_key = "diagnostic_atom_mapping" if is_first else "chirality_respecting_atom_mapping"
    map_rows = report["ligand_comparison"][mapping_key]
    oxygen_row = next(m for m in map_rows if m["reference_atom_name"] == "O2")
    if oxygen_row["prediction_atom_site_id"] not in by_source_id:
        raise ValueError("Reviewed oxygen correspondence does not identify a source atom")
    for item in map_rows:
        atom = by_id[prefix + item["prediction_atom_site_id"]]
        if not np.allclose(atom["xyz"], item["prediction_aligned_xyz_angstrom"], atol=1e-12, rtol=0):
            raise ValueError("A transformed ligand atom differs from the reviewed comparison")
    dataset["contacts"] = make_contacts(dataset, oxygen_row["prediction_atom_name"],
        "reviewed diagnostic graph mapping to reference O2; chirality mismatch remains" if is_first
        else "reviewed chirality/resonance-aware graph mapping to reference O2")
    return dataset


def build(repository=ROOT):
    reference_path = repository / REFERENCE
    require_hash(reference_path / "source/4PH9.cif", "07ed04f5f0fb7248131c2158deb53afdbc091d7ed9db9ba696b858b35be48d34")
    reference_structure = read_json(reference_path / "structure.json")
    reference_topology = read_json(reference_path / "ligand-topology.json")
    reference_mapping = read_json(reference_path / "residue-mapping.json")
    datasets = [reference_dataset(repository, reference_structure, reference_topology, reference_mapping)]
    datasets += [prediction_dataset(repository, key, reference_structure, reference_topology, reference_mapping) for key in RUNS]
    # Use the reviewed reference value, also independently checked by tests.
    report = read_json(repository / "docs/pilots" / RUNS["run2"]["run_id"] / "scientific-review.json")
    datasets[0]["metrics"]["Fe_His_auth_A389_NE2_angstrom"] = report["heme"]["Fe_His_auth_A389_NE2_angstrom"]["reference"]
    return {
        "schema_version": "cox-comparison-v04d", "dataset_version": "0.4d",
        "frame": {
            "id": "4ph9:deposited", "coordinate_units": "angstrom", "reference_auth_chain": "A",
            "fit_atom_count": 549, "selection": "fixed corresponding protein C-alpha atoms; input positions3–551",
            "transform": "one proper rotation and translation per prediction, applied to all its atoms",
            "ligand_refit": False, "coordinate_repair": False, "reflection": False,
        },
        "sources": [source_record(repository / path, repository) for path in (
            REFERENCE / "structure.json", REFERENCE / "ligand-topology.json", REFERENCE / "residue-mapping.json",
            PILOT_INPUT / "comparison.json", PILOT_INPUT / "residue-map.json",
            SHARED_SOURCE / "parsed-LIG1.sdf", SHARED_SOURCE / "processed-structure.npz",
        )],
        "interpretation": "Lauf1 ist ausschließlich ein gekennzeichnetes Fehlerbeispiel. Vergleichszahlen beschreiben Geometrie, keine Wirksamkeit.",
        "contact_policy": "In allen Datensätzen Arg120-NH2 und Tyr355-OH zum fest zugeordneten ReferenzsauerstoffO2; stets zwei Atome desselben Datensatzes. Keine nachträgliche Auswahl des kürzesten Kontakts.",
        "datasets": datasets,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.repository / OUT / "comparison.json"
    data = build(args.repository.resolve())
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"file": str(output), "bytes": output.stat().st_size, "sha256": sha(output),
                      "datasets": [{"id": d["id"], "atoms": len(d["structure"]["atom_rows"]),
                                    "chirality": d["chirality"]["observed"], "pose_rmsd_angstrom": d["pose_rmsd_angstrom"]}
                                   for d in data["datasets"]]}, indent=2))


if __name__ == "__main__":
    main()
