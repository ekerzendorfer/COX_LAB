"""Build traceable IBP/HEM topology for the deposited 4PH9 coordinates.

Inputs are immutable local mmCIF/CCD snapshots. Only atom names identify CCD
atoms. CCD ideal/model coordinates are never imported. IBP stereochemistry is
assigned from deposited heavy-atom coordinates after removing all stereo tags.
HEM metadata are preserved without forcing a valence/oxidation-state model.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path

import Bio
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = REPO_ROOT / "data" / "4ph9" / "0.2a"
EXPECTED_INSTANCES = (
    ("F", "IBP", "A", "601", 15),
    ("T", "IBP", "B", "601", 15),
    ("G", "HEM", "A", "602", 43),
    ("U", "HEM", "B", "602", 43),
)
MISSING = {"?", ".", ""}
NUMERIC_ORDER = {"SING": 1, "DOUB": 2, "TRIP": 3, "AROM": 1.5, "QUAD": 4}
RDKIT_ORDER = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
               "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(cif, category):
    prefix = category + "."
    keys = [key for key in cif if key.startswith(prefix)]
    if not keys:
        return []
    lengths = {len(cif[key]) for key in keys}
    if len(lengths) != 1:
        raise ValueError(f"Inconsistent mmCIF category lengths: {category}")
    return [{key[len(prefix):]: cif[key][i] for key in keys} for i in range(next(iter(lengths)))]


def optional_int(raw):
    return None if raw is None or raw in MISSING else int(raw)


def optional_float(raw):
    return None if raw is None or raw in MISSING else float(raw)


def optional_bool(raw):
    return None if raw is None or raw in MISSING else raw.upper() == "Y"


def atom_id(row):
    return f"4ph9:{row['pdbx_PDB_model_num']}:{row['id']}"


def distance(a, b):
    return math.dist(a, b)


def compare_embedded(embedded, fresh, component_id):
    """Compare common metadata and distinguish formatting from semantic change."""
    comparisons = {}
    for category, key_fields in (("_chem_comp_atom", ("atom_id",)),
                                 ("_chem_comp_bond", ("atom_id_1", "atom_id_2"))):
        old = [r for r in rows(embedded, category) if r["comp_id"] == component_id]
        new = [r for r in rows(fresh, category) if r["comp_id"] == component_id]

        def identity(record):
            values = tuple(record[k] for k in key_fields)
            return tuple(sorted(values)) if len(values) == 2 else values

        old_by_id, new_by_id = ({identity(r): r for r in collection} for collection in (old, new))
        if len(old_by_id) != len(old) or len(new_by_id) != len(new):
            raise ValueError(f"Duplicate CCD identities in {component_id} {category}")
        old_fields = set().union(*(set(r) for r in old)) if old else set()
        new_fields = set().union(*(set(r) for r in new)) if new else set()
        common = sorted((old_fields & new_fields) - {"comp_id", *key_fields})
        semantic, formatting, indexing = [], [], []
        case_insensitive = {"value_order", "type_symbol", "pdbx_aromatic_flag", "pdbx_stereo_config"}
        for identity_key in sorted(old_by_id.keys() & new_by_id.keys()):
            for field in common:
                left, right = old_by_id[identity_key][field], new_by_id[identity_key][field]
                if left == right:
                    continue
                difference = {"atom_names": list(identity_key), "field": field,
                              "embedded": left, "fresh_ccd": right}
                if field == "pdbx_ordinal":
                    indexing.append(difference)
                elif field in case_insensitive and left.upper() == right.upper():
                    formatting.append(difference)
                else:
                    semantic.append(difference)
        coordinate_fields = sorted(k for k in new_fields if "Cartn" in k)
        comparisons[category.removeprefix("_chem_comp_")] = {
            "embedded_row_count": len(old), "fresh_ccd_row_count": len(new),
            "embedded_only_atom_keys": [list(k) for k in sorted(old_by_id.keys() - new_by_id.keys())],
            "fresh_ccd_only_atom_keys": [list(k) for k in sorted(new_by_id.keys() - old_by_id.keys())],
            "compared_fields": common, "semantic_differences": semantic,
            "formatting_differences": formatting,
            "index_differences": indexing,
            "fields_absent_from_embedded": sorted((new_fields - old_fields) - set(coordinate_fields)),
            "fields_absent_from_fresh_ccd": sorted(old_fields - new_fields),
            "ignored_ccd_coordinate_fields": coordinate_fields,
            "common_metadata_agree": not semantic and old_by_id.keys() == new_by_id.keys(),
        }
    comparisons["interpretation"] = (
        "Case-only enum differences are formatting; pdbx_ordinal differences are row indexing, not chemistry. "
        "Fields missing from the embedded table are not "
        "confirmed by that table. CCD coordinates are excluded; fresh CCD charges are dictionary metadata."
    )
    return comparisons


def read_component(component_id, source_dir, embedded):
    path = source_dir / f"{component_id}.cif"
    cif = MMCIF2Dict(str(path))
    metadata = rows(cif, "_chem_comp")
    if len(metadata) != 1 or metadata[0]["id"] != component_id:
        raise ValueError(f"Wrong CCD identity in {path.name}")
    raw_atoms, raw_bonds = rows(cif, "_chem_comp_atom"), rows(cif, "_chem_comp_bond")
    atoms = [{"atom_id": a["atom_id"], "alt_atom_id": a.get("alt_atom_id"),
              "element": a["type_symbol"], "formal_charge": optional_int(a.get("charge")),
              "formal_charge_raw": a.get("charge"), "aromatic": optional_bool(a.get("pdbx_aromatic_flag")),
              "aromatic_raw": a.get("pdbx_aromatic_flag"), "stereo_config": a.get("pdbx_stereo_config"),
              "leaving_atom": optional_bool(a.get("pdbx_leaving_atom_flag")),
              "source_ordinal": a.get("pdbx_ordinal")}
             for a in raw_atoms]
    bonds = [{"atom_names": [b["atom_id_1"], b["atom_id_2"]],
              "order": b["value_order"].upper(), "numeric_order": NUMERIC_ORDER.get(b["value_order"].upper()),
              "aromatic": optional_bool(b.get("pdbx_aromatic_flag")),
              "aromatic_raw": b.get("pdbx_aromatic_flag"), "stereo_config": b.get("pdbx_stereo_config"),
              "metal_coordination": optional_bool(b.get("pdbx_metal_coordination_flag")),
              "metal_coordination_raw": b.get("pdbx_metal_coordination_flag"),
              "metal_pi": optional_bool(b.get("pdbx_metal_pi_flag")),
              "source_ordinal": b.get("pdbx_ordinal")}
             for b in raw_bonds]
    by_name = {a["atom_id"]: a for a in atoms}
    if len(by_name) != len(atoms):
        raise ValueError(f"Duplicate atom_id in {component_id} CCD")
    if any(name not in by_name for bond in bonds for name in bond["atom_names"]):
        raise ValueError(f"Unknown CCD bond endpoint in {component_id}")
    unknown_charge = [a["atom_id"] for a in atoms if a["formal_charge"] is None]
    component = {
        "component_id": component_id, "name": metadata[0]["name"], "formula": metadata[0].get("formula"),
        "ccd_formal_charge": optional_int(metadata[0].get("pdbx_formal_charge")),
        "ccd_formal_charge_raw": metadata[0].get("pdbx_formal_charge"),
        "ccd_ambiguous": optional_bool(metadata[0].get("pdbx_ambiguous_flag")),
        "ccd_modified_date": metadata[0].get("pdbx_modified_date"),
        "source_file": f"source/{component_id}.cif", "source_url": f"https://files.rcsb.org/ligands/download/{component_id}.cif",
        "source_sha256": sha256(path), "atoms": atoms, "bonds": bonds,
        "heavy_atom_count": sum(a["element"].upper() not in {"H", "D"} for a in atoms),
        "unknown_atom_charge_names": unknown_charge,
        "embedded_comparison": compare_embedded(embedded, cif, component_id),
        "charge_interpretation": (
            "Dictionary charge metadata only. Unspecified charge stays null with its raw CIF marker. "
            "No experimental protonation state, total charge or iron oxidation state is inferred."
        ),
    }
    return component


def build_ibp_molecule(instance):
    """Use CCD topology and original xyz; import no CCD stereochemical tags."""
    builder = Chem.RWMol()
    index = {}
    for record in instance["atoms"]:
        if record["ccd_formal_charge"] is None:
            raise ValueError("IBP stereo check requires specified dictionary charges")
        atom = Chem.Atom(record["element"])
        atom.SetFormalCharge(record["ccd_formal_charge"])
        atom.SetIsAromatic(record["ccd_aromatic"] is True)
        atom.SetProp("source_atom_id", record["id"])
        atom.SetProp("ccd_atom_id", record["label_atom_id"])
        index[record["id"]] = builder.AddAtom(atom)
    for bond in instance["bonds"]:
        if bond["order"] not in RDKIT_ORDER:
            raise ValueError(f"Unsupported IBP bond order: {bond['order']}")
        kind = Chem.BondType.AROMATIC if bond["aromatic"] else RDKIT_ORDER[bond["order"]]
        builder.AddBond(index[bond["a"]], index[bond["b"]], kind)
    mol = builder.GetMol()
    Chem.SanitizeMol(mol)
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Unexpected radical in reconstructed IBP dictionary form")
    Chem.RemoveStereochemistry(mol)
    if any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms()):
        raise ValueError("Stereo tags were not cleared")
    conf = Chem.Conformer(len(instance["atoms"]))
    conf.Set3D(True)
    for i, record in enumerate(instance["atoms"]):
        conf.SetAtomPosition(i, record["xyz"])
    mol.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    return mol


def stereo_from_molecule(mol, instance):
    xyz = np.asarray(mol.GetConformer().GetPositions())
    source_xyz = np.asarray([a["xyz"] for a in instance["atoms"]])
    delta = float(np.max(np.abs(xyz - source_xyz)))
    if delta != 0:
        raise ValueError("Source coordinates were changed by the stereo pipeline")
    centers, warnings = [], []
    for atom in mol.GetAtoms():
        if not atom.HasProp("_CIPCode"):
            continue
        i = atom.GetIdx()
        neighbors = [n.GetIdx() for n in atom.GetNeighbors()]
        triple = (float(np.linalg.det([xyz[j] - xyz[i] for j in neighbors]))
                  if len(neighbors) == 3 else None)
        record = instance["atoms"][i]
        centers.append({"atom_id": record["id"], "atom_name": record["label_atom_id"],
                        "cip": atom.GetProp("_CIPCode"),
                        "heavy_neighbor_atom_ids": [instance["atoms"][j]["id"] for j in neighbors],
                        "heavy_vector_triple_product_angstrom3": triple})
        if triple is not None and abs(triple) < 0.2:
            warnings.append({"code": "near_planar_stereocenter", "atom_id": record["id"],
                             "message": "3D stereocenter is close to planar under a broad diagnostic threshold."})
    passes = len(centers) == 1 and centers[0]["atom_name"] == "C6" and centers[0]["cip"] == "S"
    if not passes:
        warnings.append({"code": "unexpected_ibp_stereochemistry", "message": "Original 3D geometry does not give the expected C6 S assignment."})
    return {"status": "assigned_from_original_3d", "method": "RDKit AssignStereochemistryFrom3D; rdCIPLabeler.AssignCIPLabels",
            "ccd_stereo_tags_used_as_evidence": False, "existing_stereo_tags_removed": True,
            "hydrogen_coordinates_generated": False, "expected_cip": "S", "expected_atom_name": "C6",
            "chiral_centers": centers, "passes": passes, "max_coordinate_change_angstrom": delta,
            "isomeric_smiles_for_ccd_dictionary_form": Chem.MolToSmiles(mol, isomericSmiles=True),
            "warnings": warnings}


def geometry_report(instance):
    """Broad diagnostics only; do not modify experimental geometry."""
    by_id = {a["id"]: a for a in instance["atoms"]}
    warnings = []
    table = Chem.GetPeriodicTable()
    for bond in instance["bonds"]:
        if bond["metal_coordination"]:
            continue
        a, b = by_id[bond["a"]], by_id[bond["b"]]
        radius_sum = sum(table.GetRcovalent(e.capitalize()) for e in (a["element"], b["element"]))
        ratio = bond["length_angstrom"] / radius_sum
        if not 0.65 <= ratio <= 1.35:
            warnings.append({"code": "covalent_distance_outlier", "atom_ids": [bond["a"], bond["b"]],
                             "length_angstrom": bond["length_angstrom"], "distance_to_covalent_radius_sum": ratio,
                             "message": "Distance is outside a broad heuristic range; source geometry remains unchanged."})
    return {"coordinate_source": "4PH9.cif _atom_site.Cartn_x/y/z", "coordinates_modified": False,
            "ideal_coordinates_used": False, "bond_length_min_angstrom": min(b["length_angstrom"] for b in instance["bonds"]),
            "bond_length_max_angstrom": max(b["length_angstrom"] for b in instance["bonds"]),
            "diagnostic_rule": "Non-metal CCD bond distance / summed covalent radii outside [0.65,1.35]. This is not complete geometry validation.",
            "warnings": warnings}


def external_connections(cif, all_atoms, instance):
    selected_ids = {a["id"] for a in instance["atoms"]}

    def endpoint(connection, number):
        prefix = f"ptnr{number}_"
        candidates = [r for r in all_atoms if
                      r["pdbx_PDB_model_num"] == instance["model"] and
                      r["label_asym_id"] == connection[prefix + "label_asym_id"] and
                      r["label_comp_id"] == connection[prefix + "label_comp_id"] and
                      r["label_atom_id"] == connection[prefix + "label_atom_id"] and
                      r["auth_asym_id"] == connection[prefix + "auth_asym_id"] and
                      r["auth_seq_id"] == connection[prefix + "auth_seq_id"]]
        alt = connection.get(f"pdbx_ptnr{number}_label_alt_id", "?")
        if alt not in MISSING:
            candidates = [r for r in candidates if r["label_alt_id"] == alt]
        if len(candidates) != 1:
            raise ValueError(f"Ambiguous connection endpoint {connection['id']} partner {number}")
        return candidates[0]

    result = []
    for connection in rows(cif, "_struct_conn"):
        if instance["label_asym_id"] not in (connection["ptnr1_label_asym_id"], connection["ptnr2_label_asym_id"]):
            continue
        left, right = endpoint(connection, 1), endpoint(connection, 2)
        if not ({atom_id(left), atom_id(right)} & selected_ids):
            continue
        symmetry = [connection["ptnr1_symmetry"], connection["ptnr2_symmetry"]]
        length = None
        if symmetry == ["1_555", "1_555"]:
            length = distance([float(left[f"Cartn_{axis}"]) for axis in "xyz"],
                              [float(right[f"Cartn_{axis}"]) for axis in "xyz"])
        result.append({"source_connection_id": connection["id"], "type": connection["conn_type_id"],
                       "a": atom_id(left), "b": atom_id(right), "symmetry": symmetry,
                       "source_reported_distance_angstrom": optional_float(connection.get("pdbx_dist_value")),
                       "length_angstrom": length, "value_order_raw": connection.get("pdbx_value_order"),
                       "source_category": "_struct_conn", "source_record": connection})
    return result


def export_sdf(mol, instance, output_dir):
    """One deterministic dictionary-form SDF with original heavy atom positions."""
    path = output_dir / "ibuprofen-A601.sdf"
    exported = Chem.Mol(mol)
    exported.SetProp("_Name", "4PH9 IBP auth A601 label F: original coordinates, CCD dictionary chemistry")
    exported.SetProp("COORDINATE_SOURCE", "source/4PH9.cif _atom_site; no new or optimized coordinates")
    exported.SetProp("CHEMISTRY_SOURCE", "source/IBP.cif; neutral dictionary form, not an experimental protonation assignment")
    exported.SetProp("ATOM_MAP_JSON", json.dumps([{"sdf_index": i + 1, "atom_id": a["id"], "label_atom_id": a["label_atom_id"]}
                                                  for i, a in enumerate(instance["atoms"])], separators=(",", ":")))
    Chem.CreateAtomStringPropertyList(exported, "source_atom_id")
    Chem.CreateAtomStringPropertyList(exported, "ccd_atom_id")
    writer = Chem.SDWriter(str(path))
    writer.SetKekulize(True)
    writer.write(exported)
    writer.close()
    lines = path.read_text().splitlines()
    lines[1] = "     RDKit          3D"  # Explicitly no wall-clock timestamp.
    path.write_text("\n".join(lines) + "\n")
    supplier = Chem.SDMolSupplier(str(path), sanitize=True, removeHs=False, strictParsing=True)
    if len(supplier) != 1 or supplier[0] is None:
        raise ValueError("SDF roundtrip failed")
    restored = supplier[0]
    if restored.GetNumAtoms() != len(instance["atoms"]):
        raise ValueError("SDF roundtrip changed atom count")
    for i, atom in enumerate(restored.GetAtoms()):
        if atom.GetProp("source_atom_id") != instance["atoms"][i]["id"] or atom.GetProp("ccd_atom_id") != instance["atoms"][i]["label_atom_id"]:
            raise ValueError("SDF roundtrip changed atom-name/source-ID mapping")
    delta = float(np.max(np.abs(np.asarray(restored.GetConformer().GetPositions()) -
                               np.asarray([a["xyz"] for a in instance["atoms"]]))))
    if delta > 1e-8:
        raise ValueError("SDF roundtrip changed deposited coordinates")
    expected_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    Chem.RemoveStereochemistry(restored)
    Chem.AssignStereochemistryFrom3D(restored, replaceExistingTags=True)
    Chem.AssignStereochemistry(restored, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(restored)
    actual_smiles = Chem.MolToSmiles(restored, isomericSmiles=True)
    if actual_smiles != expected_smiles:
        raise ValueError("SDF roundtrip changed chemistry or independently determined stereo")
    return {"file": path.name, "sha256": sha256(path), "atom_count": restored.GetNumAtoms(),
            "roundtrip_passes": True, "roundtrip_atom_ids_and_names_match": True,
            "roundtrip_max_coordinate_change_angstrom": delta,
            "roundtrip_isomeric_smiles": actual_smiles,
            "interpretation": "Heavy-atom coordinate export in the neutral CCD dictionary representation; protonation in the crystal remains unassigned."}


def build_topology(source_dir: Path, output_dir: Path) -> dict:
    source_dir, output_dir = Path(source_dir), Path(output_dir)
    required = ("4PH9.cif", "IBP.cif", "HEM.cif", "chemistry-source-manifest.json")
    for name in required:
        if not (source_dir / name).is_file():
            raise FileNotFoundError(f"Missing required source snapshot: {name}")
    source_manifest = json.loads((source_dir / "chemistry-source-manifest.json").read_text())
    for record in source_manifest["sources"]:
        if sha256(source_dir / record["file"]) != record["sha256"]:
            raise ValueError(f"CCD snapshot hash differs from source manifest: {record['file']}")
    if {r["component_id"] for r in source_manifest["sources"]} != {"IBP", "HEM"}:
        raise ValueError("Chemistry source manifest must describe IBP and HEM")
    cif = MMCIF2Dict(str(source_dir / "4PH9.cif"))
    if cif["_entry.id"] != ["4PH9"]:
        raise ValueError("Expected deposited structure 4PH9")
    all_atoms = rows(cif, "_atom_site")
    if len({atom_id(r) for r in all_atoms}) != len(all_atoms):
        raise ValueError("Duplicate source atom identity")
    components = {name: read_component(name, source_dir, cif) for name in ("IBP", "HEM")}
    result = {
        "schema_version": "cox-ligand-topology-0.2a", "structure_id": "4ph9",
        "source_frame_id": "4ph9:deposited",
        "coordinate_frame": "deposited_mmCIF_cartesian", "coordinate_units": "angstrom",
        "source_hashes": {name: sha256(source_dir / name) for name in required},
        "source_manifest": "source/chemistry-source-manifest.json",
        "algorithm": {"id": "ccd_atom_name_mapping_and_independent_3d_stereo_v1",
                      "rdkit": rdBase.rdkitVersion, "biopython": Bio.__version__,
                      "ccd_coordinate_fields_used": [], "coordinates_generated_or_optimized": False,
                      "heme_valence_sanitization": "not_attempted; preserve CCD metal-coordination metadata"},
        "components": components, "instances": [],
        "interpretation": [
            "Atom names map deposited atoms to CCD chemistry; every xyz is copied from 4PH9 _atom_site.",
            "CCD charge and hydrogen metadata describe a dictionary representation, not observed protonation.",
            "Unknown CCD charges remain null; no Fe oxidation state or total HEM charge is assigned.",
            "IBP stereochemistry is independently inferred from original 3D coordinates after clearing stereo tags.",
            "Geometry diagnostics do not replace crystallographic validation; no geometry is repaired.",
        ],
    }
    observed_labels = {r["label_asym_id"] for r in all_atoms if r["label_comp_id"] in components}
    if observed_labels != {x[0] for x in EXPECTED_INSTANCES}:
        raise ValueError("Unexpected IBP/HEM instances in source structure")
    output_dir.mkdir(parents=True, exist_ok=True)
    for label_asym_id, component_id, auth_asym_id, auth_seq_id, expected_count in EXPECTED_INSTANCES:
        selected = [r for r in all_atoms if r["label_asym_id"] == label_asym_id]
        if len(selected) != expected_count or any(r["label_comp_id"] != component_id or r["auth_asym_id"] != auth_asym_id or
                                                r["auth_seq_id"] != auth_seq_id or r["pdbx_PDB_model_num"] != "1" for r in selected):
            raise ValueError(f"Unexpected identity/count in ligand instance {label_asym_id}")
        component = components[component_id]
        ccd_atoms = {a["atom_id"]: a for a in component["atoms"]}
        expected_names = {name for name, a in ccd_atoms.items() if a["element"].upper() not in {"H", "D"}}
        actual_names = [r["label_atom_id"] for r in selected]
        if len(set(actual_names)) != len(actual_names) or set(actual_names) != expected_names:
            raise ValueError(f"Incomplete or ambiguous CCD atom-name mapping in {label_asym_id}")
        instance = {"instance_id": f"4ph9:1:{label_asym_id}:{component_id}:{auth_seq_id}",
                    "component_id": component_id, "model": "1", "label_asym_id": label_asym_id,
                    "auth_asym_id": auth_asym_id, "auth_seq_id": auth_seq_id, "atoms": [], "bonds": []}
        for record in selected:
            ccd = ccd_atoms[record["label_atom_id"]]
            if record["type_symbol"].upper() != ccd["element"].upper():
                raise ValueError(f"Element mismatch at {atom_id(record)}")
            instance["atoms"].append({
                "id": atom_id(record), "source_atom_id": record["id"], "label_atom_id": record["label_atom_id"],
                "auth_atom_id": record["auth_atom_id"], "element": record["type_symbol"],
                "xyz": [float(record[f"Cartn_{axis}"]) for axis in "xyz"],
                "source_coordinate_text": [record[f"Cartn_{axis}"] for axis in "xyz"],
                "label_alt_id": record["label_alt_id"], "occupancy": float(record["occupancy"]),
                "b_iso_or_equiv": float(record["B_iso_or_equiv"]),
                "source_formal_charge": optional_int(record.get("pdbx_formal_charge")),
                "source_formal_charge_raw": record.get("pdbx_formal_charge"),
                "ccd_formal_charge": ccd["formal_charge"], "ccd_formal_charge_raw": ccd["formal_charge_raw"],
                "ccd_aromatic": ccd["aromatic"], "ccd_stereo_config": ccd["stereo_config"],
                "ccd_atom_source_ordinal": ccd["source_ordinal"],
            })
        atom_by_name = {a["label_atom_id"]: a for a in instance["atoms"]}
        for ccd_bond in component["bonds"]:
            a_name, b_name = ccd_bond["atom_names"]
            if a_name not in atom_by_name or b_name not in atom_by_name:
                continue  # Only deposited atoms; do not create dictionary hydrogens.
            a, b = atom_by_name[a_name], atom_by_name[b_name]
            instance["bonds"].append({**ccd_bond, "a": a["id"], "b": b["id"],
                                      "length_angstrom": distance(a["xyz"], b["xyz"]),
                                      "kind": "metal_coordination" if ccd_bond["metal_coordination"] else "ccd_bond",
                                      "source_category": "_chem_comp_bond", "source_file": component["source_file"]})
        instance["mapping"] = {"method": "exact CCD atom_id to _atom_site.label_atom_id with element check",
                               "complete_heavy_atom_names": True, "expected_heavy_atom_count": expected_count,
                               "observed_heavy_atom_count": len(selected), "missing_heavy_atom_names": [],
                               "ccd_atoms_not_observed": [a["atom_id"] for a in component["atoms"] if a["atom_id"] not in atom_by_name],
                               "max_coordinate_change_angstrom": 0.0}
        instance["geometry"] = geometry_report(instance)
        instance["external_connections"] = external_connections(cif, all_atoms, instance)
        if component_id == "IBP":
            mol = build_ibp_molecule(instance)
            instance["stereo"] = stereo_from_molecule(mol, instance)
            instance["geometry"]["warnings"].extend(instance["stereo"]["warnings"])
            if label_asym_id == "F":
                instance["sdf_export"] = export_sdf(mol, instance, output_dir)
        else:
            instance["stereo"] = {"status": "not_applicable", "chiral_centers": [],
                                   "note": "No HEM valence sanitization or oxidation-state inference is applied."}
        result["instances"].append(instance)
    output = output_dir / "ligand-topology.json"
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_OUTPUT / "source")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    result = build_topology(args.source_dir, args.output_dir)
    for instance in result["instances"]:
        print(instance["instance_id"], f"atoms={len(instance['atoms'])}", f"bonds={len(instance['bonds'])}",
              f"stereo={instance['stereo'].get('passes', 'not_applicable')}",
              f"geometry_warnings={len(instance['geometry']['warnings'])}")
    if any(i["component_id"] == "IBP" and not i["stereo"]["passes"] for i in result["instances"]):
        raise SystemExit("IBP stereochemistry check failed; inspect ligand-topology.json warnings")


if __name__ == "__main__":
    main()
