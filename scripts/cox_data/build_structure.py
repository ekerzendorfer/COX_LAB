#!/usr/bin/env python3
"""Build the unchanged 4PH9 coordinate dataset and complete residue mapping.

Offline inputs: 4PH9.cif, Q05769.fasta, P35354.fasta and source-manifest.json.
All original atom rows, coordinates, alternative locations and occupancies are
retained. Alignment candidates are evidence, not probabilities. Artificial
expression tags keep their raw alignment candidates but get no canonical
UniProt position. Only named human hotspot targets are curated; PDB residue
numbers are always obtained from the deposited data and sequence alignments.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import Bio
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1


SCHEMA_VERSION = "0.2a"
STRUCTURE_ID = "4ph9"
REFERENCE_IDS = {"mouse": "Q05769", "human": "P35354"}
ALIGNMENT_PARAMETERS = {
    "mode": "global", "match_score": 2.0, "mismatch_score": -1.0,
    "open_gap_score": -5.0, "extend_gap_score": -0.2,
    "epsilon": 1e-6, "wildcard": None,
}
HOTSPOT_TARGETS = [
    {"historical_id": "Arg120", "human_position": 106, "expected_residue": "R"},
    {"historical_id": "Tyr355", "human_position": 341, "expected_residue": "Y"},
    {"historical_id": "Tyr385", "human_position": 371, "expected_residue": "Y"},
    {"historical_id": "Ile/Val434", "human_position": 420, "expected_residue": "V"},
    {"historical_id": "His/Arg513", "human_position": 499, "expected_residue": "R"},
    {"historical_id": "Ile/Val523", "human_position": 509, "expected_residue": "V"},
    {"historical_id": "Ser530", "human_position": 516, "expected_residue": "S"},
]
NULL_MARKERS = {"", ".", "?"}
MAX_OPTIMAL_ALIGNMENTS = 10000


def nullable(value: str | None) -> str | None:
    if value is None or value.strip() in NULL_MARKERS:
        return None
    return value.strip()


def number(value: str | None) -> float | None:
    value = nullable(value)
    if value is None:
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Non-finite numeric field: {value}")
    return result


def required(value: str | None, description: str) -> str:
    result = nullable(value)
    if result is None:
        raise ValueError(f"Missing required field: {description}")
    return result


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def category(data: dict, name: str) -> list[dict[str, str]]:
    fields = {key[len(name) + 1:]: value for key, value in data.items()
              if key.startswith(name + ".")}
    if not fields:
        return []
    fields = {key: [value] if isinstance(value, str) else value for key, value in fields.items()}
    if len({len(value) for value in fields.values()}) != 1:
        raise ValueError(f"Unequal column lengths in {name}")
    return [dict(zip(fields, values)) for values in zip(*fields.values())]


def clean_record(row: dict[str, str]) -> dict[str, str | None]:
    return {key: nullable(value) for key, value in row.items()}


def unique(values, description: str):
    choices = set(values)
    if len(choices) != 1:
        raise ValueError(f"Expected one {description}; found {sorted(choices, key=str)}")
    return next(iter(choices))


def source_records(source_dir: Path) -> list[dict]:
    manifest_path = source_dir / "source-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_rows = manifest.get("sources", []) if isinstance(manifest, dict) else manifest
    manifest_by_name = {row["file"]: row for row in manifest_rows}
    records = []
    for filename in ["4PH9.cif", "P35354.fasta", "Q05769.fasta"]:
        path = source_dir / filename
        original = manifest_by_name.get(filename)
        if original is None:
            raise ValueError(f"No retrieval manifest record for {filename}")
        digest = sha256(path)
        if digest != original["sha256"]:
            raise ValueError(f"SHA256 differs from source-manifest.json for {filename}")
        records.append({"file": filename, "bytes": path.stat().st_size,
                        "sha256": digest, "url": original["url"]})
    return records


def read_reference(path: Path, accession: str) -> dict:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or not lines[0].startswith(f">sp|{accession}|"):
        raise ValueError(f"Unexpected canonical FASTA header in {path.name}")
    if any(line.startswith(">") for line in lines[1:]):
        raise ValueError(f"Expected exactly one canonical sequence in {path.name}")
    sequence = "".join("".join(lines[1:]).split())
    if not sequence or not re.fullmatch("[A-Z]+", sequence):
        raise ValueError(f"Invalid protein FASTA sequence in {path.name}")
    species = re.search(r" OS=(.*?) OX=", lines[0])
    taxonomy = re.search(r" OX=(\d+)", lines[0])
    version = re.search(r" SV=(\d+)", lines[0])
    return {"accession": accession, "header": lines[0], "sequence": sequence,
            "length": len(sequence), "sha256": sha256(path),
            "species": species.group(1) if species else None,
            "taxonomy_id": taxonomy.group(1) if taxonomy else None,
            "sequence_version": version.group(1) if version else None}


def build_atoms(data: dict) -> list[dict]:
    atoms = []
    for source in category(data, "_atom_site"):
        site_id = required(source.get("id"), "_atom_site.id")
        model = required(source.get("pdbx_PDB_model_num"), "_atom_site.pdbx_PDB_model_num")
        xyz = [number(source.get("Cartn_" + axis)) for axis in "xyz"]
        if any(value is None for value in xyz):
            raise ValueError(f"Atom {site_id} has missing original Cartesian coordinates")
        atom = {
            "id": f"{STRUCTURE_ID}:{model}:{site_id}", "source_atom_id": site_id,
            "model": model, "element": nullable(source.get("type_symbol")),
            "group": nullable(source.get("group_PDB")),
            "label_atom_id": nullable(source.get("label_atom_id")),
            "auth_atom_id": nullable(source.get("auth_atom_id")),
            "label_comp_id": nullable(source.get("label_comp_id")),
            "auth_comp_id": nullable(source.get("auth_comp_id")),
            "label_asym_id": nullable(source.get("label_asym_id")),
            "auth_asym_id": nullable(source.get("auth_asym_id")),
            "label_seq_id": nullable(source.get("label_seq_id")),
            "auth_seq_id": nullable(source.get("auth_seq_id")),
            "insertion_code": nullable(source.get("pdbx_PDB_ins_code")),
            "alt_id": nullable(source.get("label_alt_id")),
            "xyz": xyz, "occupancy": number(source.get("occupancy")),
            "b_factor": number(source.get("B_iso_or_equiv")),
        }
        atoms.append(atom)
    if len({a["id"] for a in atoms}) != len(atoms):
        raise ValueError("Duplicate source atom identifiers within a model")
    if len(atoms) != 10527:
        raise ValueError("The reviewed 4PH9 V0.2a source must contain 10527 original atom rows")
    return atoms


def build_assembly(data: dict, atoms: list[dict]) -> dict:
    definition = unique([json.dumps(row, sort_keys=True) for row in category(data, "_pdbx_struct_assembly")
                         if row["id"] == "1"], "assembly-1 definition")
    generators = [{"operator_expression": row["oper_expression"],
                   "label_asym_ids": row["asym_id_list"].split(",")}
                  for row in category(data, "_pdbx_struct_assembly_gen") if row["assembly_id"] == "1"]
    if not generators or any(g["operator_expression"] != "1" for g in generators):
        raise ValueError("Reviewed assembly 1 must use only deposited identity operation 1")
    operations = []
    for row in category(data, "_pdbx_struct_oper_list"):
        if row["id"] != "1":
            continue
        matrix = [[number(row[f"matrix[{i}][{j}]"]) for j in range(1, 4)] for i in range(1, 4)]
        vector = [number(row[f"vector[{i}]"]) for i in range(1, 4)]
        identity = matrix == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] and vector == [0.0, 0.0, 0.0]
        operations.append({"id": row["id"], "type": row["type"], "name": nullable(row.get("name")),
                           "symmetry_operation": row.get("symmetry_operation"),
                           "matrix": matrix, "vector": vector, "is_identity": identity})
    if len(operations) != 1 or not operations[0]["is_identity"]:
        raise ValueError("Assembly operation 1 is not the expected identity")
    asym_ids = list(dict.fromkeys(asym for gen in generators for asym in gen["label_asym_ids"]))
    if len(asym_ids) != 34 or set(asym_ids) != {a["label_asym_id"] for a in atoms}:
        raise ValueError("Assembly 1 must cover all 34 deposited asym identifiers")
    return {"id": "1", "definition": clean_record(json.loads(definition)),
            "generators": generators, "operations": operations, "label_asym_ids": asym_ids,
            "identity_in_source_frame": True, "coordinate_operations_applied": False}


def ligand_selection(atoms: list[dict], component: str, auth_chain: str) -> dict:
    selected = [a for a in atoms if a["label_comp_id"] == component and a["auth_asym_id"] == auth_chain]
    if not selected:
        raise ValueError(f"Missing {component} in author chain {auth_chain}")
    return {"component_id": component,
            "label_asym_id": unique((a["label_asym_id"] for a in selected), "ligand label chain"),
            "auth_asym_id": auth_chain,
            "auth_seq_id": unique((a["auth_seq_id"] for a in selected), "ligand author residue"),
            "model": unique((a["model"] for a in selected), "ligand model"),
            "atom_ids": [a["id"] for a in selected]}


def align_all(sequence: str, reference: dict) -> dict:
    aligner = PairwiseAligner(**ALIGNMENT_PARAMETERS)
    results = aligner.align(sequence, reference["sequence"])
    count = len(results)
    if count > MAX_OPTIMAL_ALIGNMENTS:
        raise ValueError(f"{count} optimal alignments exceed the explicit enumeration limit; review required")
    coordinates, maps = [], []
    for index in range(count):
        alignment = results[index]
        coordinates.append(alignment.coordinates.tolist())
        maps.append({int(structure_index): int(reference_index) + 1
                     for structure_index, reference_index in zip(*alignment.indices)
                     if structure_index >= 0 and reference_index >= 0})
    resolved_gap_scores = {f"{action}_{place}_{kind}_score": getattr(aligner, f"{action}_{place}_{kind}_score")
                           for action in ("open", "extend")
                           for place in ("internal", "left", "right")
                           for kind in ("insertion", "deletion")}
    return {"best_score": round(float(results.score), 8), "optimal_alignment_count": count,
            "algorithm": aligner.algorithm, "resolved_gap_scores": resolved_gap_scores,
            "alignment_coordinates_zero_based": coordinates, "maps": maps}


def mapping_for_residue(index: int, amino_acid: str, reference: dict,
                        alignment: dict, expression_tag: bool) -> dict:
    counts = Counter(mp.get(index) for mp in alignment["maps"])
    positions = sorted(counts, key=lambda pos: (pos is None, pos if pos is not None else 0))
    candidates = [{"position": pos, "residue": reference["sequence"][pos - 1] if pos is not None else None,
                   "alignment_count": counts[pos]} for pos in positions]
    consensus = positions[0] if len(positions) == 1 and positions[0] is not None else None
    if expression_tag:
        status, consensus = "expression_tag", None
    elif len(positions) > 1:
        status = "ambiguous"
    elif consensus is None:
        status = "unmapped"
    else:
        status = "unique"
    residue = reference["sequence"][consensus - 1] if consensus is not None else None
    return {"status": status, "position": consensus, "residue": residue,
            "identical": amino_acid == residue if residue is not None else None,
            "candidates": candidates, "all_optimal_alignments_checked": True}


def build_mapping(data: dict, atoms: list[dict], references: dict, sources: list[dict]) -> tuple[dict, list]:
    entities = {row["entity_id"]: row for row in category(data, "_entity_poly")}
    scheme = category(data, "_pdbx_poly_seq_scheme")
    annotations = category(data, "_struct_ref_seq_dif")
    atoms_by_residue = defaultdict(list)
    for atom in atoms:
        if atom["label_seq_id"] is not None:
            atoms_by_residue[(atom["label_asym_id"], atom["label_seq_id"])].append(atom)
    chains, residues, chain_alignments, hotspots = [], [], [], []
    alignment_cache = {}
    for chain in sorted({row["asym_id"] for row in scheme}):
        rows = sorted([r for r in scheme if r["asym_id"] == chain], key=lambda row: int(row["seq_id"]))
        entity_id = unique((row["entity_id"] for row in rows), "entity in a polymer chain")
        entity = entities[entity_id]
        if not entity["type"].startswith("polypeptide"):
            continue
        sequence = "".join(seq1(row["mon_id"]) for row in rows)
        if sequence != "".join(entity["pdbx_seq_one_letter_code_can"].split()):
            raise ValueError(f"Polymer scheme and deposited sequence disagree for chain {chain}")
        auth_chain = unique((row["pdb_strand_id"] for row in rows), "author protein chain")
        chain_atoms = [a for a in atoms if a["label_asym_id"] == chain]
        if unique((a["auth_asym_id"] for a in chain_atoms), "coordinate author chain") != auth_chain:
            raise ValueError(f"Protein chain identifiers disagree for {chain}")
        chains.append({"label_asym_id": chain, "auth_asym_id": auth_chain, "entity_id": entity_id,
                       "sequence": sequence, "sequence_length": len(sequence),
                       "coordinate_residue_count": len({a["label_seq_id"] for a in chain_atoms})})
        alignments = {}
        for key, reference in references.items():
            cache_key = (sequence, reference["sequence"])
            if cache_key not in alignment_cache:
                alignment_cache[cache_key] = align_all(sequence, reference)
            alignments[key] = alignment_cache[cache_key]
            chain_alignments.append({"label_asym_id": chain, "reference_key": key,
                                     "accession": reference["accession"],
                                     **{k: v for k, v in alignments[key].items() if k != "maps"},
                                     "all_optimal_alignments_enumerated": True})
        chain_residues = []
        for index, row in enumerate(rows):
            source_annotations = [a for a in annotations if a["pdbx_pdb_strand_id"] == auth_chain
                                  and a["seq_num"] == row["seq_id"]]
            is_tag = any("expression tag" in a.get("details", "").lower() for a in source_annotations)
            coordinate_atoms = atoms_by_residue[(chain, row["seq_id"])]
            author_numbers = {a["auth_seq_id"] for a in coordinate_atoms}
            insertion_codes = {a["insertion_code"] for a in coordinate_atoms}
            record = {
                "id": f"{STRUCTURE_ID}:{chain}:{row['seq_id']}",
                "label_asym_id": chain, "auth_asym_id": auth_chain,
                "label_seq_id": row["seq_id"],
                "auth_seq_id": unique(author_numbers, "coordinate author residue number") if author_numbers else None,
                "poly_scheme_auth_seq_num": nullable(row.get("auth_seq_num")),
                "poly_scheme_pdb_seq_num": nullable(row.get("pdb_seq_num")),
                "insertion_code": unique(insertion_codes, "coordinate insertion code") if insertion_codes else nullable(row.get("pdb_ins_code")),
                "residue_name": row["mon_id"], "residue_one_letter": sequence[index],
                "coordinate_atom_ids": [a["id"] for a in coordinate_atoms],
                "is_expression_tag": is_tag,
                "construct_annotations": [clean_record(a) for a in source_annotations],
                "mapping": {key: mapping_for_residue(index, sequence[index], ref, alignments[key], is_tag)
                            for key, ref in references.items()},
            }
            residues.append(record)
            chain_residues.append(record)
        for target in HOTSPOT_TARGETS:
            human_position = target["human_position"]
            if references["human"]["sequence"][human_position - 1] != target["expected_residue"]:
                raise ValueError(f"Human hotspot identity changed: {target['historical_id']}")
            source_indices = []
            for mp in alignments["human"]["maps"]:
                source_indices.append(unique((index for index, pos in mp.items() if pos == human_position),
                                             f"mapped hotspot {target['historical_id']}"))
            index = unique(source_indices, f"hotspot {target['historical_id']} across optimal alignments")
            record = chain_residues[index]
            if record["residue_one_letter"] != target["expected_residue"] or any(
                    item["status"] != "unique" for item in record["mapping"].values()):
                raise ValueError(f"Hotspot identity or canonical mapping is unresolved: {target['historical_id']}")
            hotspots.append({"historical_id": target["historical_id"], "label_asym_id": chain,
                             "label_seq_id": record["label_seq_id"], "auth_seq_id": record["auth_seq_id"],
                             "poly_scheme_auth_seq_num": record["poly_scheme_auth_seq_num"],
                             "residue_name": record["residue_name"],
                             "mouse_position": record["mapping"]["mouse"]["position"],
                             "human_position": human_position, "mapping_unambiguous": True,
                             "all_optimal_alignments_checked": True,
                             "alignment_counts": {key: al["optimal_alignment_count"] for key, al in alignments.items()},
                             "atom_ids": record["coordinate_atom_ids"]})
    if {c["label_asym_id"] for c in chains} != {"A", "B"} or any(c["sequence_length"] != 551 for c in chains):
        raise ValueError("Expected two deposited 551-residue protein constructs A and B")
    mapping = {
        "schema_version": SCHEMA_VERSION, "structure_id": STRUCTURE_ID, "sources": sources,
        "references": references,
        "alignment_method": {
            "implementation": "Bio.Align.PairwiseAligner", "biopython_version": Bio.__version__,
            "parameters": ALIGNMENT_PARAMETERS,
            "substitution_matrix": None,
            "end_gap_policy": "Same opening and extension scores as internal gaps on both sequences",
            "coordinate_row_0": "deposited_polymer_sequence", "coordinate_row_1": "canonical_reference_sequence",
            "alignment_coordinate_indexing": "zero_based", "reference_position_indexing": "one_based",
            "all_optimal_alignments_enumerated": True, "maximum_enumerated_alignments": MAX_OPTIMAL_ALIGNMENTS,
            "expression_tag_policy": "No canonical position is assigned; all raw alignment candidates remain visible",
            "candidate_counts_are_probabilities": False,
        },
        "historical_hotspot_targets": HOTSPOT_TARGETS,
        "numbering_policy": "Historical names identify homologous sites, not PDB selection numbers; no fixed PDB offsets are used",
        "deposited_reference_alignments": [clean_record(row) for row in category(data, "_struct_ref_seq")],
        "chain_alignments": chain_alignments, "residues": residues, "hotspots": hotspots,
    }
    return mapping, chains


def build(source_dir: Path, output_dir: Path) -> dict:
    sources = source_records(source_dir)
    data = MMCIF2Dict(str(source_dir / "4PH9.cif"))
    pdb_id = unique(data["_entry.id"], "PDB identifier")
    if pdb_id.upper() != "4PH9":
        raise ValueError("This builder is scoped to the reviewed 4PH9 reference")
    references = {key: read_reference(source_dir / f"{uid}.fasta", uid) for key, uid in REFERENCE_IDS.items()}
    atoms = build_atoms(data)
    mapping, chains = build_mapping(data, atoms, references, sources)
    source_organism = unique((row["pdbx_gene_src_scientific_name"] for row in category(data, "_entity_src_gen")
                              if row["entity_id"] == "1"), "protein source organism")
    taxonomy_id = unique((row["pdbx_gene_src_ncbi_taxonomy_id"] for row in category(data, "_entity_src_gen")
                         if row["entity_id"] == "1"), "protein taxonomy identifier")
    accession = unique((row["pdbx_db_accession"] for row in category(data, "_struct_ref")
                        if row["entity_id"] == "1" and row["db_name"] == "UNP"), "native UniProt accession")
    if source_organism != "Mus musculus" or accession != "Q05769":
        raise ValueError("Unexpected source species/accession for reviewed 4PH9")
    revisions = category(data, "_pdbx_audit_revision_history")
    latest = max(revisions, key=lambda row: int(row["ordinal"]))
    selections = {}
    for role, chain in [("primary", "A"), ("partner", "B")]:
        selections[role] = {"protein_label_asym_id": chain, "protein_auth_asym_id": chain,
                            "ibp": ligand_selection(atoms, "IBP", chain),
                            "heme": ligand_selection(atoms, "HEM", chain)}
    structure = {
        "schema_version": SCHEMA_VERSION, "structure_id": STRUCTURE_ID, "sources": sources,
        "source_frame": {"id": "4ph9:deposited", "coordinate_units": "angstrom",
                         "representation": "deposited_asymmetric_unit", "transform_applied": None},
        "metadata": {
            "pdb_id": pdb_id, "title": unique(data["_struct.title"], "structure title"),
            "method": unique(data["_exptl.method"], "experimental method"),
            "resolution_angstrom": number(unique(data["_refine.ls_d_res_high"], "reported resolution")),
            "species": {"scientific_name": source_organism, "taxonomy_id": taxonomy_id},
            "uniprot_accession": accession,
            "entry_version": f"{latest['major_revision']}.{latest['minor_revision']}",
            "entry_revision_date": latest["revision_date"],
            "atom_count": len(atoms), "protein_chains": chains,
            "construct_annotations": [clean_record(row) for row in category(data, "_struct_ref_seq_dif")],
            "b_factor": {"source_field": "_atom_site.B_iso_or_equiv",
                         "kind": "experimental_atomic_displacement_parameter",
                         "units": "angstrom_squared", "is_prediction_confidence": False},
        },
        "assembly": build_assembly(data, atoms), "selections": selections,
        "altloc_policy": {"accepted_alt_ids": [None, "A"], "applied_to_raw_atoms": False,
                          "preserve_all_original_atoms": True,
                          "description": "Default downstream selection may use blank plus A; the raw atom list keeps every alternative"},
        "null_policy": {"source_markers_mapped_to_null": [".", "?", "blank_or_whitespace"],
                        "source_atom_id_and_model": "required_non_null_strings"},
        "atoms": atoms,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, value in [("structure.json", structure), ("residue-mapping.json", mapping)]:
        text = json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n"
        (output_dir / filename).write_text(text, encoding="utf-8")
    return {"structure_id": STRUCTURE_ID, "atoms": len(atoms), "protein_residues": len(mapping["residues"]),
            "hotspots": len(mapping["hotspots"]),
            "output_files": ["structure.json", "residue-mapping.json"]}


def main() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    default_output = repo_root / "data" / "4ph9" / SCHEMA_VERSION
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=default_output / "source")
    parser.add_argument("--output-dir", type=Path, default=default_output)
    args = parser.parse_args()
    source_dir, output_dir = args.source_dir.resolve(), args.output_dir.resolve()
    if output_dir == source_dir or source_dir in output_dir.parents:
        parser.error("Output directory must not be the source directory or one of its descendants")
    print(json.dumps(build(source_dir, output_dir), sort_keys=True))


if __name__ == "__main__":
    main()
