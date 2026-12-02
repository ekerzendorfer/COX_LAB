#!/usr/bin/env python3
"""Screen original COX pilot coordinates for ligand identity and gross errors.

This is a small post-inference screen for the declared S-ibuprofen carboxylate
pilot, not a docking benchmark or a scientific release. It neither fits nor
repairs coordinates and never opens a returned pickle. The full technical
return validator must run separately. Exit: 0 passed, 2 blocked, 1 unreadable
or inconsistent evidence. Both passing and blocked poses still need review.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import zipfile

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler


RESULT = Path("run/boltz_results_input")
PREDICTION = RESULT / "predictions/input/input_model_0.cif"
STRUCTURE = RESULT / "processed/structures/input.npz"
EXPECTED_SMILES = "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1"
BOND_TYPES = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE,
              3: Chem.BondType.TRIPLE, 4: Chem.BondType.AROMATIC}
BOND_CODES = {value: key for key, value in BOND_TYPES.items()}
LIMITS = {"ligand_bond_min_angstrom": 0.9,
          "ligand_bond_max_angstrom": 2.1,
          "ligand_nonbonded_min_angstrom": 1.2,
          "ligand_protein_gross_overlap_below_angstrom": 1.5,
          "near_planar_normalized_determinant_below": 0.05}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source_file(root, relative):
    relative = str(relative)
    parts = PurePosixPath(relative)
    require(parts.parts and not parts.is_absolute() and ".." not in parts.parts
            and "\\" not in relative, "Unzulässiger Pfad in den Eingabebelegen.")
    path = root.joinpath(*parts.parts)
    require(path.resolve().is_relative_to(root)
            and not any(p.is_symlink() for p in (path, *path.parents) if p != root.parent),
            "Ein Eingabebeleg liegt außerhalb des Laufordners oder ist verlinkt.")
    require(path.is_file() and 0 < path.stat().st_size <= 256 * 1024 ** 2,
            "Ein Eingabebeleg fehlt, ist leer oder überschreitet die Prüfgröße: " + relative)
    return path


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def typed_structure(path):
    keys = ("atoms", "bonds", "residues", "chains")
    with zipfile.ZipFile(path) as archive:
        require(sum(x.file_size for x in archive.infolist()) <= 256 * 1024 ** 2,
                "NPZ überschreitet die entpackte Prüfgröße.")
    with np.load(path, allow_pickle=False) as archive:
        require(len(archive.files) == len(set(archive.files)) and set(keys) <= set(archive.files),
                "NPZ enthält doppelte Namen oder unvollständige Pflichtfelder.")
        # Optional object arrays (including pocket=None) are never accessed.
        arrays = {key: archive[key] for key in keys}
    required_fields = {
        "atoms": {"name"},
        "bonds": {"chain_1", "chain_2", "res_1", "res_2", "atom_1", "atom_2", "type"},
        "residues": {"name", "atom_idx", "atom_num"},
        "chains": {"name", "asym_id", "atom_idx", "atom_num", "res_idx", "res_num"},
    }
    for key, array in arrays.items():
        require(array.ndim == 1 and not array.dtype.hasobject
                and required_fields[key] <= set(array.dtype.names or ()),
                "Unvollständiges oder unzulässiges typisiertes NPZ-Feld: " + key)
    return arrays


def model_rows(path):
    cif = MMCIF2Dict(str(path))
    keys = ("label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id",
            "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z")
    columns = {key: cif["_atom_site." + key] for key in keys}
    require(len({len(x) for x in columns.values()}) == 1 and 15 < len(columns[keys[0]]) < 10000,
            "Die Atomtabelle ist unvollständig oder für diesen Pilot nicht passend.")
    count = len(columns[keys[0]])
    for field in ("label_alt_id", "pdbx_PDB_model_num"):
        if "_atom_site." + field in cif:
            values = cif["_atom_site." + field]
            allowed = {".", "?"} if field == "label_alt_id" else {"1"}
            require(len(values) == count and set(values) <= allowed,
                    "Mehrdeutige alternative Atomlagen oder mehrere Modelle.")
    rows = [dict(zip(keys, row, strict=True)) for row in zip(*(columns[k] for k in keys), strict=True)]
    seen = set()
    for row in rows:
        identity = (row["label_asym_id"], row["label_seq_id"], row["label_atom_id"])
        require(identity not in seen, "Doppelte Atomidentität in der Vorhersage.")
        seen.add(identity)
        row["xyz"] = np.array([float(row[k]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")])
        require(np.isfinite(row["xyz"]).all(), "Die Vorhersage enthält nicht endliche Koordinaten.")
    return rows


def stereo_from_xyz(graph, xyz, *, alternate=False):
    mol = Chem.Mol(graph)
    Chem.RemoveStereochemistry(mol)
    mol.RemoveAllConformers()
    for atom in mol.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for prop in ("molParity", "_CIPCode", "_CIPRank", "_ChiralityPossible", "_NonExplicit3DChirality"):
            if atom.HasProp(prop):
                atom.ClearProp(prop)
    conformer = Chem.Conformer(mol.GetNumAtoms())
    conformer.Set3D(True)
    for i, point in enumerate(xyz):
        conformer.SetAtomPosition(i, [float(v) for v in point])
    mol.AddConformer(conformer, assignId=True)
    if alternate:
        Chem.AssignAtomChiralTagsFromStructure(mol, confId=0, replaceExistingTags=True)
    else:
        Chem.AssignStereochemistryFrom3D(mol, confId=0, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    return {atom.GetIdx(): atom.GetProp("_CIPCode")
            for atom in mol.GetAtoms() if atom.HasProp("_CIPCode")}


def ibuprofen_centre(graph):
    """Find the unique centre and the three heavy neighbours by connectivity."""
    candidates = []
    for atom in graph.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 1 or atom.GetDegree() != 3:
            continue
        neighbours = list(atom.GetNeighbors())
        carboxyl = [n for n in neighbours if sum(x.GetAtomicNum() == 8 for x in n.GetNeighbors()) == 2]
        aryl = [n for n in neighbours if n.GetIsAromatic()]
        methyl = [n for n in neighbours if n.GetAtomicNum() == 6 and n.GetDegree() == 1 and n.GetTotalNumHs() == 3]
        if len(carboxyl) == len(aryl) == len(methyl) == 1:
            candidates.append((atom.GetIdx(), [carboxyl[0].GetIdx(), aryl[0].GetIdx(), methyl[0].GetIdx()]))
    require(len(candidates) == 1, "Das vorgegebene Ibuprofen-Stereozentrum ist nicht eindeutig.")
    return candidates[0]


def signed_geometry(xyz, centre, neighbours):
    vectors = xyz[neighbours] - xyz[centre]
    with np.errstate(over="raise", invalid="raise"):
        determinant = float(np.linalg.det(vectors))
        scale = float(np.prod(np.linalg.norm(vectors, axis=1)))
    require(np.isfinite(determinant) and np.isfinite(scale),
            "Die Stereozentrum-Geometrie ist numerisch nicht auswertbar.")
    return {"signed_heavy_vector_determinant_angstrom3": determinant,
            "normalized_determinant": determinant / scale if scale else 0.0}


def check_pose(run_directory):
    run_directory = Path(run_directory).resolve()
    report = {
        "schema": "cox-pilot-pose-check", "schema_version": "0.4c",
        "status": "error", "basic_pose_checks_passed": False,
        "expected_ligand_cip": ["S"], "observed_ligand_cip": [],
        "scientific_review": "pending", "result_ready": False, "app_import_ready": False,
        "scope": "Originalkoordinaten des S-Ibuprofen-Carboxylat-Piloten: Molekülzuordnung, Händigkeit und grobe Geometriefehler. Keine Referenzüberlagerung, Bindungsenergie oder fachliche Freigabe.",
        "versions": {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__},
        "checks": [], "issues": [], "source_sha256": {}, "screening_thresholds": LIMITS,
    }
    try:
        sources = {name: source_file(run_directory, name)
                   for name in ("input.yaml", "parser-check.json", str(STRUCTURE), str(PREDICTION))}
        inp = json.loads(sources["input.yaml"].read_text(encoding="utf-8"))
        parser_evidence = json.loads(sources["parser-check.json"].read_text(encoding="utf-8"))
        choices = [item["ligand"] for item in inp["sequences"]
                   if "ligand" in item and item["ligand"].get("id") == "L"]
        require(len(choices) == 1, "Die Eingabe enthält keinen eindeutigen Liganden L.")
        declared = Chem.MolFromSmiles(choices[0]["smiles"])
        expected = Chem.MolFromSmiles(EXPECTED_SMILES)
        require(declared is not None and Chem.MolToSmiles(declared) == Chem.MolToSmiles(expected),
                "Diese Prüfroutine erwartet ausdrücklich S-Ibuprofen-Carboxylat.")
        component = parser_evidence["ligand_component"]
        sdf_relative = parser_evidence["generated_components"][component]["path"]
        sources[sdf_relative] = source_file(run_directory, sdf_relative)
        report["source_sha256"] = {name: digest(path) for name, path in sources.items()}
        require(report["source_sha256"][sdf_relative] == parser_evidence["generated_components"][component]["sha256"],
                "Der archivierte Eingabeligand weicht vom Parserbeleg ab.")
        molecules = list(Chem.SDMolSupplier(str(sources[sdf_relative]), sanitize=True, removeHs=False))
        require(len(molecules) == 1 and molecules[0] is not None, "Kein eindeutiges lesbares Eingabe-SDF.")
        source = molecules[0]
        require(source.GetNumAtoms() == source.GetNumHeavyAtoms() == 15
                and source.GetNumConformers() == 1 and Chem.GetFormalCharge(source) == -1
                and Chem.MolToSmiles(source) == Chem.MolToSmiles(declared),
                "Der Eingabeligand stimmt chemisch nicht mit der Vorgabe überein.")
        input_xyz = np.array(source.GetConformer().GetPositions())
        require(np.isfinite(input_xyz).all(), "Nicht endliche Eingabe-Konformerkoordinaten.")

        arrays = typed_structure(sources[str(STRUCTURE)])
        rows = model_rows(sources[str(PREDICTION)])
        matches = [chain for chain in arrays["chains"] if str(chain["name"]) == "L"]
        require(len(matches) == 1, "Ligandenkette L ist in der verarbeiteten Eingabe nicht eindeutig.")
        chain = matches[0]
        offset, count, res_index = (int(chain[k]) for k in ("atom_idx", "atom_num", "res_idx"))
        require(count == 15 and int(chain["res_num"]) == 1 and 0 <= offset <= len(arrays["atoms"]) - count
                and 0 <= res_index < len(arrays["residues"]), "Ungültiger Ligandenbereich in der verarbeiteten Eingabe.")
        residue = arrays["residues"][res_index]
        require(str(residue["name"]) == component and int(residue["atom_idx"]) == offset
                and int(residue["atom_num"]) == count, "Ligandenrest und Kettenbereich widersprechen sich.")
        names = [str(atom["name"]) for atom in arrays["atoms"][offset:offset + count]]
        drug_rows = [row for row in rows if row["label_asym_id"] == "L"]
        by_name = {row["label_atom_id"]: row for row in drug_rows}
        require(len(set(names)) == len(drug_rows) == len(by_name) == 15
                and set(names) == set(by_name) and {r["label_comp_id"] for r in drug_rows} == {component}
                and len({r["label_seq_id"] for r in drug_rows}) == 1,
                "Vorhersageatome und verarbeiteter Eingabeligand lassen sich nicht eindeutig zuordnen.")
        for index, name in enumerate(names):
            require(source.GetAtomWithIdx(index).GetSymbol().upper() == by_name[name]["type_symbol"].upper(),
                    "Elementzuordnung widerspricht dem Eingabegraphen: " + name)
        predicted_xyz = np.array([by_name[name]["xyz"] for name in names])
        asym_id = int(chain["asym_id"])
        edges = set()
        pairs = set()
        for bond in arrays["bonds"]:
            if asym_id not in (int(bond["chain_1"]), int(bond["chain_2"])):
                continue
            require(int(bond["chain_1"]) == int(bond["chain_2"]) == asym_id
                    and int(bond["res_1"]) == int(bond["res_2"]) == res_index,
                    "Unerwartete kovalente Bindung außerhalb des Liganden.")
            first, second = sorted((int(bond["atom_1"]) - offset, int(bond["atom_2"]) - offset))
            kind = int(bond["type"])
            require(0 <= first < second < count and kind in BOND_TYPES and (first, second) not in pairs,
                    "Mehrdeutige oder ungültige Bindung im verarbeiteten Liganden.")
            pairs.add((first, second))
            edges.add((first, second, kind))
        expected_edges = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                           BOND_CODES[b.GetBondType()]) for b in source.GetBonds()}
        require(edges == expected_edges and len(edges) == 15,
                "Bindungen oder Atomreihenfolge widersprechen dem archivierten Eingabe-SDF.")

        # Rebuild a fresh graph. No input stereotag, parity, CIP property or
        # conformer is copied into the molecule whose coordinates are tested.
        builder = Chem.RWMol()
        for index, name in enumerate(names):
            atom = Chem.Atom(by_name[name]["type_symbol"].capitalize())
            old = source.GetAtomWithIdx(index)
            atom.SetFormalCharge(old.GetFormalCharge())
            atom.SetNumExplicitHs(old.GetNumExplicitHs())
            atom.SetNoImplicit(old.GetNoImplicit())
            builder.AddAtom(atom)
        for first, second, kind in sorted(edges):
            builder.AddBond(first, second, BOND_TYPES[kind])
            if kind == 4:
                builder.GetAtomWithIdx(first).SetIsAromatic(True)
                builder.GetAtomWithIdx(second).SetIsAromatic(True)
        graph = builder.GetMol()
        Chem.SanitizeMol(graph)
        require(Chem.MolToSmiles(graph, isomericSmiles=False) == Chem.MolToSmiles(source, isomericSmiles=False),
                "Der neu aufgebaute Molekülgraph stimmt nicht mit der Vorgabe überein.")
        centre, neighbours = ibuprofen_centre(graph)
        input_cip = stereo_from_xyz(graph, input_xyz)
        require(input_cip == {centre: "S"}, "Der archivierte Eingabe-Konformer besitzt nicht die vorgegebene S-Geometrie.")
        first_cip = stereo_from_xyz(graph, predicted_xyz)
        second_cip = stereo_from_xyz(graph, predicted_xyz, alternate=True)
        report["checks"].append("15 Ligandenatome, Elemente, Ladung und Bindungsgraph eindeutig der S-Eingabe zugeordnet.")
        report["mapping"] = {"chain": "L", "component": component, "atom_names_in_graph_order": names,
                             "stereocentre_atom": names[centre], "formal_charge": -1, "heavy_atoms": 15, "bonds": 15}
        report["observed_ligand_cip"] = [first_cip.get(centre, "unassigned")]
        input_geometry = signed_geometry(input_xyz, centre, neighbours)
        predicted_geometry = signed_geometry(predicted_xyz, centre, neighbours)
        report["stereochemistry"] = {
            "expected": "S", "observed": first_cip.get(centre, "unassigned"),
            "alternate_3d_assignment": second_cip.get(centre, "unassigned"),
            "assignment_methods_agree": first_cip == second_cip,
            "heavy_neighbours_in_priority_order": [names[i] for i in neighbours],
            "input_geometry": input_geometry, "predicted_geometry": predicted_geometry,
        }
        if first_cip != {centre: "S"} or second_cip != first_cip:
            report["issues"].append("Die Originalkoordinaten erhalten die vorgegebene S-Konfiguration nicht eindeutig: erkannt wurde "
                                    + first_cip.get(centre, "nicht zuweisbar") + ".")
        if abs(predicted_geometry["normalized_determinant"]) < LIMITS["near_planar_normalized_determinant_below"]:
            report["issues"].append("Die Geometrie am Stereozentrum ist nahezu planar oder zusammengefallen.")
        elif input_geometry["signed_heavy_vector_determinant_angstrom3"] * predicted_geometry["signed_heavy_vector_determinant_angstrom3"] <= 0:
            report["issues"].append("Die orientierte Geometrie am Stereozentrum hat gegenüber der S-Eingabe die Händigkeit gewechselt.")
        report["checks"].append("Händigkeit aus unveränderten Vorhersagekoordinaten neu bestimmt und geometrisch gegengeprüft.")

        with np.errstate(over="raise", invalid="raise"):
            distances = np.linalg.norm(predicted_xyz[:, None, :] - predicted_xyz[None, :, :], axis=2)
        require(np.isfinite(distances).all(), "Die Ligandenabstände sind numerisch nicht auswertbar.")
        bond_lengths = [{"atoms": [names[a], names[b]], "distance_angstrom": float(distances[a, b])}
                        for a, b in sorted(pairs)]
        bad_bonds = [item for item in bond_lengths if not LIMITS["ligand_bond_min_angstrom"] <= item["distance_angstrom"] <= LIMITS["ligand_bond_max_angstrom"]]
        nonbonded = [(a, b) for a in range(count) for b in range(a + 1, count) if (a, b) not in pairs]
        short_nonbonded = [{"atoms": [names[a], names[b]], "distance_angstrom": float(distances[a, b])}
                          for a, b in nonbonded if distances[a, b] < LIMITS["ligand_nonbonded_min_angstrom"]]
        protein = [row for row in rows if row["label_asym_id"] == "A" and row["type_symbol"].upper() not in {"H", "D"}]
        require(protein, "Keine Protein-Schweratome für die grobe Kollisionsprüfung vorhanden.")
        protein_xyz = np.array([row["xyz"] for row in protein])
        with np.errstate(over="raise", invalid="raise"):
            contacts = np.linalg.norm(predicted_xyz[:, None, :] - protein_xyz[None, :, :], axis=2)
        require(np.isfinite(contacts).all(), "Die Proteinabstände sind numerisch nicht auswertbar.")
        overlaps = np.argwhere(contacts < LIMITS["ligand_protein_gross_overlap_below_angstrom"])
        report["geometry"] = {
            "ligand_bond_lengths_angstrom": bond_lengths, "flagged_bonds": bad_bonds,
            "flagged_ligand_nonbonded_pairs": short_nonbonded,
            "ligand_protein_min_heavy_atom_distance_angstrom": float(contacts.min()),
            "ligand_protein_gross_overlap_count": int(len(overlaps)),
            "ligand_protein_gross_overlap_examples": [
                {"ligand_atom": names[int(a)], "protein_atom": protein[int(b)]["label_atom_id"],
                 "protein_label_seq_id": protein[int(b)]["label_seq_id"], "distance_angstrom": float(contacts[a, b])}
                for a, b in overlaps[:10]],
            "limits_note": "Breite Warnschwellen für grobe Fehler dieses C/O-Liganden; kein vollständiger Geometrie-, Wasserstoff-, Häm-, Energie- oder Clash-Score.",
        }
        if bad_bonds:
            report["issues"].append("Mindestens eine Ligandenbindung überschreitet die breite Längen-Warnschwelle.")
        if short_nonbonded:
            report["issues"].append("Nicht gebundene Ligandenatome liegen auffällig eng beieinander.")
        if len(overlaps):
            report["issues"].append("Mindestens ein Ligandenatom liegt auffällig eng an einem Protein-Schweratom.")
        report["checks"].append("Grobe Liganden-Geometriefehler und schwere Überschneidungen mit Protein-Schweratomen geprüft.")
        require(report["source_sha256"] == {name: digest(path) for name, path in sources.items()},
                "Ein Eingabebeleg wurde während der Prüfung verändert.")
        report["original_coordinates_unchanged"] = True
        report["basic_pose_checks_passed"] = not report["issues"]
        report["status"] = "passed" if report["basic_pose_checks_passed"] else "blocked"
        if report["basic_pose_checks_passed"]:
            report["summary_de"] = "Die S-Konfiguration ist erhalten; die begrenzte Geometrieprüfung fand keine groben Fehler. Der Vergleich mit dem Experiment und die fachliche Freigabe stehen noch aus."
        elif first_cip != {centre: "S"}:
            report["summary_de"] = ("Die vorgegebene S-Konfiguration ist in der berechneten Geometrie nicht erhalten; erkannt wurde "
                                    + first_cip.get(centre, "keine eindeutige Händigkeit")
                                    + ". Die Pose wird zur Nachprüfung zurückgegeben und nicht als richtiges S-Ibuprofen-Modell freigegeben.")
        else:
            report["summary_de"] = "Die S-Konfiguration wurde erkannt, aber die begrenzte Geometrieprüfung ergab einen Prüfhinweis. Bitte die Pose zur Nachprüfung zurückgeben; keine automatische fachliche Freigabe."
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
        if not isinstance(existing, dict) or existing.get("schema") != "cox-pilot-pose-check":
            parser.error("The report must not overwrite an existing source file.")
    report = check_pose(args.run_directory)
    rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    raise SystemExit(exit_code(report))


if __name__ == "__main__":
    main()
