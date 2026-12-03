#!/usr/bin/env python3
"""Bounded post-inference geometry screens for the three frozen COX inputs.

This checks original prediction coordinates, never returned pickles. It does
not align, optimize, repair or publish a model. Technical return validation
and experimental comparison remain separate. Exit 0: limited screen passed;
2: geometric flag; 1: unreadable or inconsistent evidence.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

import matrix_profiles as matrix
import check_pilot_pose as pilot
from check_pilot_pose import (
    BOND_CODES, BOND_TYPES, PREDICTION, STRUCTURE, digest, model_rows,
    require, source_file, typed_structure,
)


CELECOXIB_SMILES = "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1"
# Deliberately broad heavy-atom screening ranges, not equilibrium lengths.
# Celecoxib contains C/N/O/F/S; the pilot's C/O-only bounds are not reused.
CEL_BOND_BOUNDS = {
    "C-C": (1.10, 1.90), "C-N": (1.10, 1.85), "C-F": (1.10, 1.70),
    "N-N": (1.05, 1.75), "N-S": (1.30, 2.05),
    "O-S": (1.15, 1.90), "C-S": (1.40, 2.15),
}
CEL_LIMITS = {
    "bond_ranges_angstrom_by_element_pair": CEL_BOND_BOUNDS,
    "ligand_nonbonded_min_angstrom": 1.2,
    "ligand_protein_gross_overlap_below_angstrom": 1.5,
    "aromatic_ring_planarity": "reported descriptively; not a calibrated pass/fail score",
}


def initial_report(system):
    return {
        "schema": "cox-matrix-pose-check", "schema_version": "0.5a", "system": system,
        "profile": matrix.PROFILE, "status": "error", "basic_pose_checks_passed": False,
        "scientific_review": "pending", "result_ready": False, "app_import_ready": False,
        "versions": {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__},
        "checks": [], "issues": [], "source_sha256": {},
        "original_coordinates_unchanged": False,
        "scope": "Originalkoordinaten der festgelegten COX-Kombination: Molekülidentität und begrenzte grobe Geometrieprüfung. Keine Referenzüberlagerung, Häm-Validierung, Bindungsenergie, Hemmung oder fachliche Freigabe.",
    }


def ring_planarity(graph, coordinates, names):
    result = []
    for ring in graph.GetRingInfo().AtomRings():
        if not all(graph.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        points = coordinates[list(ring)]
        centered = points - points.mean(0)
        _, _, axes = np.linalg.svd(centered, full_matrices=False)
        deviations = centered @ axes[-1]
        result.append({"atoms": [names[i] for i in ring],
                       "rms_distance_to_best_plane_angstrom": float(np.sqrt(np.mean(deviations ** 2))),
                       "max_distance_to_best_plane_angstrom": float(np.max(np.abs(deviations)))})
    return result


def check_celecoxib(run_directory, spec, report):
    sources = {name: source_file(run_directory, name)
               for name in ("input.yaml", "parser-check.json", str(STRUCTURE), str(PREDICTION))}
    parser = json.loads(sources["parser-check.json"].read_text(encoding="utf-8"))
    component = parser["ligand_component"]
    generated = parser["generated_components"][component]
    sdf_relative = generated["path"]
    sources[sdf_relative] = source_file(run_directory, sdf_relative)
    report["source_sha256"] = {name: digest(path) for name, path in sources.items()}
    require(report["source_sha256"][sdf_relative] == generated["sha256"],
            "Der archivierte Celecoxib-Eingabegraph weicht vom Parserbeleg ab.")
    declared = Chem.MolFromSmiles(spec["manifest"]["ligand"]["smiles"])
    expected = Chem.MolFromSmiles(CELECOXIB_SMILES)
    require(declared is not None and Chem.MolToSmiles(declared) == Chem.MolToSmiles(expected),
            "Diese Prüfroutine erwartet ausdrücklich neutrales Celecoxib.")
    molecules = list(Chem.SDMolSupplier(str(sources[sdf_relative]), sanitize=True, removeHs=False))
    require(len(molecules) == 1 and molecules[0] is not None, "Kein eindeutiges lesbares Celecoxib-SDF.")
    source = molecules[0]
    require(source.GetNumAtoms() == source.GetNumHeavyAtoms() == 26 and source.GetNumBonds() == 28
            and Chem.GetFormalCharge(source) == 0
            and Chem.MolToSmiles(source) == Chem.MolToSmiles(expected)
            and not Chem.FindMolChiralCenters(source, includeUnassigned=True),
            "Der Eingabegraph stimmt nicht mit neutralem, achiralem Celecoxib überein.")

    arrays = typed_structure(sources[str(STRUCTURE)])
    rows = model_rows(sources[str(PREDICTION)])
    matches = [chain for chain in arrays["chains"] if str(chain["name"]) == "L"]
    require(len(matches) == 1, "Ligandenkette L ist in der verarbeiteten Eingabe nicht eindeutig.")
    chain = matches[0]
    offset, count, res_index = (int(chain[k]) for k in ("atom_idx", "atom_num", "res_idx"))
    require(count == 26 and int(chain["res_num"]) == 1
            and 0 <= offset <= len(arrays["atoms"]) - count and 0 <= res_index < len(arrays["residues"]),
            "Ungültiger Celecoxib-Bereich in der verarbeiteten Eingabe.")
    residue = arrays["residues"][res_index]
    require(str(residue["name"]) == component and int(residue["atom_idx"]) == offset
            and int(residue["atom_num"]) == count, "Ligandenrest und Kettenbereich widersprechen sich.")
    names = [str(atom["name"]) for atom in arrays["atoms"][offset:offset + count]]
    drug_rows = [row for row in rows if row["label_asym_id"] == "L"]
    by_name = {row["label_atom_id"]: row for row in drug_rows}
    require(len(set(names)) == len(drug_rows) == len(by_name) == 26 and set(names) == set(by_name)
            and {r["label_comp_id"] for r in drug_rows} == {component}
            and len({r["label_seq_id"] for r in drug_rows}) == 1,
            "Vorhersageatome und Celecoxib-Eingabe lassen sich nicht eindeutig zuordnen.")
    for i, name in enumerate(names):
        require(source.GetAtomWithIdx(i).GetSymbol().upper() == by_name[name]["type_symbol"].upper(),
                "Elementzuordnung widerspricht dem Eingabegraphen: " + name)
    predicted_xyz = np.array([by_name[name]["xyz"] for name in names])
    asym_id = int(chain["asym_id"])
    edges, pairs = set(), set()
    for bond in arrays["bonds"]:
        if asym_id not in (int(bond["chain_1"]), int(bond["chain_2"])):
            continue
        require(int(bond["chain_1"]) == int(bond["chain_2"]) == asym_id
                and int(bond["res_1"]) == int(bond["res_2"]) == res_index,
                "Unerwartete kovalente Bindung außerhalb des Liganden.")
        first, second = sorted((int(bond["atom_1"]) - offset, int(bond["atom_2"]) - offset))
        kind = int(bond["type"])
        require(0 <= first < second < count and kind in BOND_TYPES and (first, second) not in pairs,
                "Mehrdeutige oder ungültige Celecoxib-Bindung.")
        pairs.add((first, second))
        edges.add((first, second, kind))
    expected_edges = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                       BOND_CODES[b.GetBondType()]) for b in source.GetBonds()}
    require(edges == expected_edges and len(edges) == 28,
            "Bindungen oder Atomreihenfolge widersprechen dem archivierten Celecoxib-SDF.")
    report["mapping"] = {"chain": "L", "component": component, "atom_names_in_graph_order": names,
                         "formal_charge": 0, "heavy_atoms": 26, "bonds": 28}
    report["expected_ligand_cip"] = []
    report["observed_ligand_cip"] = []
    report["stereochemistry"] = {"tetrahedral_stereocentres_expected": 0,
                                 "interpretation": "Celecoxib ist im festgelegten Molekülgraphen achiral; eine S/R-Prüfung wie bei Ibuprofen ist hier nicht anwendbar."}
    report["checks"].append("26 Ligandenatome, Elemente, neutrale Ladung und 28 Bindungen eindeutig der Celecoxib-Eingabe zugeordnet.")

    with np.errstate(over="raise", invalid="raise"):
        distances = np.linalg.norm(predicted_xyz[:, None, :] - predicted_xyz[None, :, :], axis=2)
    require(np.isfinite(distances).all(), "Die Ligandenabstände sind numerisch nicht auswertbar.")
    bond_lengths = []
    for a, b in sorted(pairs):
        key = "-".join(sorted([source.GetAtomWithIdx(a).GetSymbol(), source.GetAtomWithIdx(b).GetSymbol()]))
        require(key in CEL_BOND_BOUNDS, "Nicht unterstütztes Bindungspaar im Celecoxib-Graphen: " + key)
        lo, hi = CEL_BOND_BOUNDS[key]
        bond_lengths.append({"atoms": [names[a], names[b]], "element_pair": key,
                             "distance_angstrom": float(distances[a, b]),
                             "screening_range_angstrom": [lo, hi]})
    bad_bonds = [item for item in bond_lengths if not item["screening_range_angstrom"][0]
                 <= item["distance_angstrom"] <= item["screening_range_angstrom"][1]]
    short_nonbonded = [{"atoms": [names[a], names[b]], "distance_angstrom": float(distances[a, b])}
                      for a in range(count) for b in range(a + 1, count)
                      if (a, b) not in pairs and distances[a, b] < CEL_LIMITS["ligand_nonbonded_min_angstrom"]]
    protein = [row for row in rows if row["label_asym_id"] == "A" and row["type_symbol"].upper() not in {"H", "D"}]
    require(protein, "Keine Protein-Schweratome für die grobe Kollisionsprüfung vorhanden.")
    protein_xyz = np.array([row["xyz"] for row in protein])
    with np.errstate(over="raise", invalid="raise"):
        contacts = np.linalg.norm(predicted_xyz[:, None, :] - protein_xyz[None, :, :], axis=2)
    require(np.isfinite(contacts).all(), "Die Proteinabstände sind numerisch nicht auswertbar.")
    overlaps = np.argwhere(contacts < CEL_LIMITS["ligand_protein_gross_overlap_below_angstrom"])
    report["screening_thresholds"] = CEL_LIMITS
    report["geometry"] = {
        "ligand_bond_lengths_angstrom": bond_lengths, "flagged_bonds": bad_bonds,
        "flagged_ligand_nonbonded_pairs": short_nonbonded,
        "aromatic_ring_planarity": ring_planarity(source, predicted_xyz, names),
        "ligand_protein_min_heavy_atom_distance_angstrom": float(contacts.min()),
        "ligand_protein_gross_overlap_count": int(len(overlaps)),
        "ligand_protein_gross_overlap_examples": [
            {"ligand_atom": names[int(a)], "protein_atom": protein[int(b)]["label_atom_id"],
             "protein_label_seq_id": protein[int(b)]["label_seq_id"], "distance_angstrom": float(contacts[a, b])}
            for a, b in overlaps[:10]],
        "limits_note": "Breite elementspezifische Warnschwellen für grobe Celecoxib-Fehler. Ringplanarität ist beschreibend. Kein vollständiger Winkel-, Torsions-, Wasserstoff-, Häm-, Energie- oder Clash-Score.",
    }
    if bad_bonds:
        report["issues"].append("Mindestens eine Celecoxib-Bindung überschreitet die breite elementspezifische Längen-Warnschwelle.")
    if short_nonbonded:
        report["issues"].append("Nicht gebundene Celecoxib-Atome liegen auffällig eng beieinander.")
    if len(overlaps):
        report["issues"].append("Mindestens ein Celecoxib-Atom liegt auffällig eng an einem Protein-Schweratom.")
    report["checks"].append("Elementspezifische grobe Bindungslängenfehler und schwere Überschneidungen geprüft; Aromaten-Planarität dokumentiert.")
    require(report["source_sha256"] == {name: digest(path) for name, path in sources.items()},
            "Ein Eingabebeleg wurde während der Prüfung verändert.")
    report["original_coordinates_unchanged"] = True
    report["basic_pose_checks_passed"] = not report["issues"]
    report["status"] = "passed" if report["basic_pose_checks_passed"] else "blocked"
    report["summary_de"] = ("Der Celecoxib-Graph stimmt mit der Eingabe überein; die begrenzte Geometrieprüfung fand keine groben Fehler. Der Vergleich mit dem Experiment und die fachliche Freigabe stehen noch aus."
                            if report["basic_pose_checks_passed"] else
                            "Die Celecoxib-Koordinaten zeigen einen groben Geometriehinweis. Bitte zur Nachprüfung zurückgeben; keine automatische fachliche Freigabe.")
    return report


def check_pose(run_directory, system):
    run_directory = Path(run_directory).resolve()
    report = initial_report(system)
    try:
        spec = matrix.verify(system)
        input_path = source_file(run_directory, "input.yaml")
        input_sha = digest(input_path)
        require(input_sha == spec["manifest"]["input_sha256"]
                and json.loads(input_path.read_text(encoding="utf-8")) == spec["input"],
                "Die Lauf-Eingabe stimmt nicht mit der festgelegten COX-Kombination überein.")
        report["input_sha256"] = input_sha
        report["input_manifest_sha256"] = spec["manifest_sha256"]
        if system == "cox1-ibuprofen":
            result = pilot.check_pose(run_directory)
            result.update(schema="cox-matrix-pose-check", schema_version="0.5a", system=system,
                          profile=matrix.PROFILE, input_sha256=input_sha,
                          input_manifest_sha256=spec["manifest_sha256"])
            result["checks"].insert(0, "Exakte Eingabeidentität der ausgewählten COX-Kombination geprüft.")
            require(digest(input_path) == input_sha, "Die Eingabe wurde während der Prüfung verändert.")
            return result
        require(system in ("cox2-celecoxib", "cox1-celecoxib"), "Unbekannter Celecoxib-Auftrag.")
        report["checks"].append("Exakte Eingabeidentität der ausgewählten COX-Kombination geprüft.")
        return check_celecoxib(run_directory, spec, report)
    except Exception as exc:
        report["status"] = "error"
        report["basic_pose_checks_passed"] = False
        report["issues"].append(f"{type(exc).__name__}: {exc}")
        report["summary_de"] = "Die Pose konnte aus den vorhandenen Belegen nicht zuverlässig geprüft werden. Keine fachliche Freigabe."
        return report


def exit_code(report):
    return 0 if report["status"] == "passed" else 2 if report["status"] == "blocked" else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--system", choices=matrix.SYSTEMS, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.output.is_symlink():
        parser.error("The report output must not be a symlink.")
    if output.exists():
        try:
            existing = json.loads(output.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            parser.error("The report must not overwrite an existing source file.")
        if not isinstance(existing, dict) or existing.get("schema") != "cox-matrix-pose-check":
            parser.error("The report must not overwrite an existing source file.")
    report = check_pose(args.run_directory, args.system)
    output.parent.mkdir(parents=True, exist_ok=True)
    rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    raise SystemExit(exit_code(report))


if __name__ == "__main__":
    main()
