#!/usr/bin/env python3
"""Rebuild the reviewed V0.2a reference from immutable local sources.

The complete build is staged before any destination file is replaced. --check
compares staged outputs with committed outputs and never changes the dataset.
No network, geometry optimization, docking, or prediction is performed.
"""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[1]
DATASET = ROOT / "data" / "4ph9" / "0.2a"
VERSION = "0.2a"
REQUIRED_SOURCES = {"4PH9.cif", "P35354.fasta", "Q05769.fasta", "IBP.cif", "HEM.cif", "4ph9_validation.xml.gz"}
SOURCE_MANIFESTS = ("source-manifest.json", "chemistry-source-manifest.json")
GENERATED = ("structure.json", "residue-mapping.json", "ligand-topology.json", "ibuprofen-A601.sdf", "validation.json", "manifest.json")
BUILDERS = ("scripts/cox_data/build_structure.py", "scripts/cox_data/chemistry.py", "scripts/build_reference_4ph9.py")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verify_sources(source_dir: Path) -> list[dict]:
    records = {}
    for filename in SOURCE_MANIFESTS:
        data = json.loads((source_dir / filename).read_text(encoding="utf-8"))
        for row in data["sources"]:
            name = row["file"]
            if name not in REQUIRED_SOURCES or Path(name).name != name:
                raise ValueError(f"Unexpected source filename: {name}")
            if name in records:
                raise ValueError(f"Duplicate source declaration: {name}")
            path = source_dir / name
            if path.stat().st_size != row["bytes"] or sha(path) != row["sha256"]:
                raise ValueError(f"Source integrity check failed: {name}")
            records[name] = {"file": "source/" + name, "url": row["url"], "bytes": row["bytes"],
                             "sha256": row["sha256"],
                             "retrieved_at": row.get("retrieved_at", row.get("retrieved_utc", row.get("retrievedUtc")))}
    if set(records) != REQUIRED_SOURCES:
        raise ValueError("The reviewed source catalogue is incomplete")
    return [records[name] for name in sorted(records)]


def category(cif: dict, prefix: str) -> list[dict]:
    cols = {k[len(prefix) + 1:]: v for k, v in cif.items() if k.startswith(prefix + ".")}
    cols = {k: v if isinstance(v, list) else [v] for k, v in cols.items()}
    if not cols or len({len(v) for v in cols.values()}) != 1:
        raise ValueError(f"Missing or malformed source category {prefix}")
    return [dict(zip(cols, row)) for row in zip(*cols.values())]


def read_local_validation(source_dir: Path, structure: dict, topology: dict) -> dict:
    doc = ET.fromstring(gzip.decompress((source_dir / "4ph9_validation.xml.gz").read_bytes()))
    entry = doc.find("Entry")
    if entry is None or entry.get("pdbid") != "4PH9":
        raise ValueError("Wrong validation report identity")
    if entry.get("PDB-revision-date") != structure["metadata"]["entry_revision_date"]:
        raise ValueError("Validation report and coordinate entry revision differ")
    report = {"source": "source/4ph9_validation.xml.gz", "report_created_as_deposited": entry.get("XMLcreationDate"),
              "entry_revision_date": entry.get("PDB-revision-date"),
              "entry_revision_number": entry.get("PDB-revision-number"),
              "scope": "Deposited local validation parameters, not independent density-map evaluation or refinement",
              "instances": []}
    for instance in topology["instances"]:
        matches = [node for node in doc.iter("ModelledSubgroup")
                   if node.get("resname") == instance["component_id"]
                   and node.get("chain") == instance["auth_asym_id"]
                   and node.get("said") == instance["label_asym_id"]
                   and node.get("resnum") == instance["auth_seq_id"]
                   and node.get("model") == instance["model"]]
        if len(matches) != 1:
            raise ValueError(f"Validation instance is not unique: {instance['instance_id']}")
        node = matches[0]
        annotations = [{"type": c.tag, "attributes": dict(c.attrib)} for c in node]
        counts = Counter(c["type"] for c in annotations)
        atoms = instance["atoms"]
        n_atoms = int(node.get("NatomsEDS"))
        if n_atoms != len(atoms):
            raise ValueError("Validation atom count does not match selected coordinates")
        report["instances"].append({
            "instance_id": instance["instance_id"], "component_id": instance["component_id"],
            "auth_asym_id": instance["auth_asym_id"], "auth_seq_id": instance["auth_seq_id"],
            "label_asym_id": instance["label_asym_id"],
            "RSCC": float(node.get("rscc")), "RSR": float(node.get("rsr")),
            "atoms_in_density_validation": n_atoms, "average_occupancy": float(node.get("avgoccu")),
            "coordinate_occupancies": sorted({a["occupancy"] for a in atoms}),
            "geometry_annotation_counts": dict(sorted(counts.items())),
            "geometry_annotations": annotations,
            "interpretation": "Reported source findings are preserved; they are not silently repaired or converted to affinity scores",
        })
    return report


def validate_cross_file_data(source_dir: Path, output_dir: Path) -> tuple[dict, dict, dict, dict]:
    structure = json.loads((output_dir / "structure.json").read_text())
    mapping = json.loads((output_dir / "residue-mapping.json").read_text())
    topology = json.loads((output_dir / "ligand-topology.json").read_text())
    cif = MMCIF2Dict(str(source_dir / "4PH9.cif"))
    original = category(cif, "_atom_site")
    atoms = structure["atoms"]
    if len(atoms) != len(original) or len(atoms) != 10527:
        raise ValueError("Incomplete coordinate inventory")
    by_id = {a["id"]: a for a in atoms}
    if len(by_id) != len(atoms):
        raise ValueError("Duplicate normalized atom IDs")
    max_delta = 0.0
    for actual, source in zip(atoms, original):
        expected_id = f"4ph9:{source['pdbx_PDB_model_num']}:{source['id']}"
        expected_xyz = [float(source["Cartn_" + axis]) for axis in "xyz"]
        max_delta = max(max_delta, *(abs(a - b) for a, b in zip(actual["xyz"], expected_xyz)))
        if actual["id"] != expected_id or actual["xyz"] != expected_xyz or actual["element"] != source["type_symbol"]:
            raise ValueError(f"Coordinate/identity changed at source atom {source['id']}")
        if actual["occupancy"] != float(source["occupancy"]) or actual["b_factor"] != float(source["B_iso_or_equiv"]):
            raise ValueError(f"Experimental atomic properties changed at {source['id']}")
    if structure["source_frame"]["transform_applied"] is not None or not structure["assembly"]["identity_in_source_frame"]:
        raise ValueError("Unexpected transform in the V0.2a reference")
    if topology["structure_id"] != structure["structure_id"] or topology["source_frame_id"] != structure["source_frame"]["id"]:
        raise ValueError("Cross-file structure/frame identity mismatch")
    if {i["label_asym_id"] for i in topology["instances"]} != {"F", "T", "G", "U"}:
        raise ValueError("Incorrect selected ligand/cofactor inventory")
    for instance in topology["instances"]:
        for atom in instance["atoms"]:
            source_atom = by_id.get(atom["id"])
            if source_atom is None or any(atom[k] != source_atom[k] for k in ("source_atom_id", "element", "label_atom_id", "xyz", "occupancy")):
                raise ValueError("Ligand atom identity or pose differs from structure.json")
        expected = 15 if instance["component_id"] == "IBP" else 43
        if len(instance["atoms"]) != expected or not instance["mapping"]["complete_heavy_atom_names"]:
            raise ValueError("Incomplete ligand chemistry")
        if instance["component_id"] == "IBP" and not instance["stereo"]["passes"]:
            raise ValueError("The selected IBP instance is not confirmed S")
        valid_ids = {a["id"] for a in instance["atoms"]}
        if any(b["a"] not in valid_ids or b["b"] not in valid_ids for b in instance["bonds"]):
            raise ValueError("A ligand bond references another instance")
    if len(mapping["hotspots"]) != 14 or not all(h["mapping_unambiguous"] for h in mapping["hotspots"]):
        raise ValueError("Hotspot correspondence is incomplete or ambiguous")
    if any(aid not in by_id for h in mapping["hotspots"] for aid in h["atom_ids"]):
        raise ValueError("Hotspot refers to an absent atom")
    local = read_local_validation(source_dir, structure, topology)
    checks = [
        {"id": "source_identity", "status": "passed", "source_files": len(REQUIRED_SOURCES)},
        {"id": "original_coordinates", "status": "passed", "atom_count": len(atoms), "max_coordinate_delta_angstrom": max_delta},
        {"id": "assembly_and_reference_frame", "status": "passed", "assembly": "1", "transform_applied": False},
        {"id": "ligand_atom_mapping", "status": "passed", "instances": 4, "observed_heavy_atoms": 116},
        {"id": "ibuprofen_stereochemistry", "status": "passed", "instances": 2, "configuration": "S"},
        {"id": "residue_numbering", "status": "passed", "hotspots": 14, "protein_residues": len(mapping["residues"])},
        {"id": "source_validation_alignment", "status": "passed", "scope": "four selected ligand/cofactor instances and entry revision"},
    ]
    report = {"schema_version": "0.2a", "dataset_id": "cox-reference-4ph9-0.2a", "status": "data_checks_passed_with_documented_source_findings",
              "checks": checks, "source_validation": local,
              "limitations": ["No independent crystallographic refinement or density-map evaluation", "No affinity, inhibition or selectivity is calculated", "Browser integration and author acceptance are separate milestones"],
              "source_geometry_findings_preserved": True}
    return structure, mapping, topology, report


def build(source_dir: Path, staged_dir: Path) -> None:
    sources = verify_sources(source_dir)
    for script in BUILDERS[:2]:
        completed = subprocess.run([sys.executable, str(ROOT / script), "--source-dir", str(source_dir), "--output-dir", str(staged_dir)],
                                   text=True, capture_output=True)
        if completed.returncode:
            raise RuntimeError(f"{script} failed:\n{completed.stdout}\n{completed.stderr}")
    structure, mapping, topology, validation = validate_cross_file_data(source_dir, staged_dir)
    write_json(staged_dir / "validation.json", validation)
    manifest = {
        "schema_version": "0.2a", "dataset_id": "cox-reference-4ph9-0.2a", "dataset_version": VERSION,
        "title_de": "Maus-COX-2 mit S-Ibuprofen – experimentelle Referenz 4PH9",
        "method": "experimental_xray_structure", "pdb_id": "4PH9",
        "entry_version": structure["metadata"]["entry_version"], "entry_revision_date": structure["metadata"]["entry_revision_date"],
        "species": {"scientific_name": "Mus musculus", "common_name_de": "Maus", "taxonomy_id": "10090", "uniprot": "Q05769"},
        "human_reference": {"uniprot": "P35354", "role": "homologous residue numbering only; not the experimental species"},
        "source_frame_id": structure["source_frame"]["id"], "coordinate_units": "angstrom", "transform_applied": None,
        "assembly_id": "1", "protein_label_asym_ids": ["A", "B"],
        "primary_instance_id": "4ph9:1:F:IBP:601", "partner_instance_id": "4ph9:1:T:IBP:601",
        "heme_instance_ids": ["4ph9:1:G:HEM:602", "4ph9:1:U:HEM:602"],
        "atom_count": len(structure["atoms"]), "protein_residue_count": len(mapping["residues"]),
        "status": {"data_checks": "passed_with_documented_source_findings", "viewer_integration": "not_yet_implemented", "author_acceptance": "pending", "article_figure": "pending"},
        "metrics": {"resolution_angstrom": structure["metadata"]["resolution_angstrom"], "prediction_confidence": None, "affinity_prediction": None, "experimental_inhibition": None},
        "source_files": sources,
        "source_manifests": [{"file": "source/" + f, "sha256": sha(source_dir / f)} for f in SOURCE_MANIFESTS],
        "generated_files": [{"file": f, "bytes": (staged_dir / f).stat().st_size, "sha256": sha(staged_dir / f)} for f in GENERATED if f != "manifest.json"],
        "generator": {"scripts": [{"file": f, "sha256": sha(ROOT / f)} for f in BUILDERS],
                      "python_series": "3.12", "dependencies": {p: importlib.metadata.version(p) for p in ("biopython", "numpy", "rdkit")}},
        "citations": [
            {"id": "pdb_4ph9", "url": "https://www.rcsb.org/structure/4PH9", "doi": "10.2210/pdb4PH9/pdb"},
            {"id": "orlando2015", "doi": "10.1016/j.jsb.2014.11.005", "url": "https://doi.org/10.1016/j.jsb.2014.11.005"},
            {"id": "wwpdb_validation", "url": "https://files.rcsb.org/validation/view/4ph9_full_validation.pdf"},
        ],
        "interpretation": {
            "allowed": ["Inspect the deposited binding pose and geometric atom distances", "Compare explicit residue correspondences", "Use as a labelled experimental reference for a future prediction"],
            "not_established": ["Human COX-2 structure", "Binding strength or inhibition from geometry alone", "Experimental protonation from CCD dictionary charge", "Fe oxidation state from unavailable charge fields", "A corrected or validated user interface"],
            "b_factor": "Experimental atomic displacement parameter in angstrom squared, not pLDDT",
            "sdf": "IBP A601 uses unchanged original xyz with neutral CCD dictionary chemistry; protonation is not experimentally inferred",
        },
    }
    write_json(staged_dir / "manifest.json", manifest)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=DATASET / "source")
    parser.add_argument("--output-dir", type=Path, default=DATASET)
    parser.add_argument("--check", action="store_true", help="Build separately and compare bytes; never alter the reviewed output")
    args = parser.parse_args()
    source_dir, output_dir = args.source_dir.resolve(), args.output_dir.resolve()
    with tempfile.TemporaryDirectory(prefix="cox-4ph9-build-") as tmp:
        staged = Path(tmp)
        build(source_dir, staged)
        if args.check:
            differences = [f for f in GENERATED if not (output_dir / f).is_file() or (output_dir / f).read_bytes() != (staged / f).read_bytes()]
            if differences:
                raise SystemExit("Reviewed outputs differ from reproducible build: " + ", ".join(differences))
            print("PASS: all six generated files reproduce byte-for-byte; sources and cross-file identity checked.")
        else:
            output_dir.mkdir(parents=True, exist_ok=True)
            # The manifest is the final publication marker; individual writes
            # are atomic. Stage all scientific checks before replacing any file.
            for f in GENERATED:
                with tempfile.NamedTemporaryFile(dir=output_dir, prefix=".new-", delete=False) as target:
                    temp = Path(target.name)
                    target.write((staged / f).read_bytes())
                os.replace(temp, output_dir / f)
            print(f"Built V{VERSION}: {len(GENERATED)} files; 10527 unchanged atom records, 14 hotspot mappings, 4 ligand/cofactor instances.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError, KeyError) as exc:
        raise SystemExit(f"4PH9 build failed: {exc}") from exc
