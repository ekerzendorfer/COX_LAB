#!/usr/bin/env python3
"""Rebuild the three COX matrix inputs from frozen public sources, offline.

No target coordinates, GPU calculation, model output or reference template is
used. The MSA files are supplied separately and are never changed here.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import Bio
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "data/matrix/v0.5a"
BASE_INPUT = ROOT / "data/pilots/4ph9-boltz2/v0.4c-guided/input.yaml"
SOURCES = {
    "data/matrix/v0.5a/source/P22437.json": (
        "c5e5814fd79c47a2baf05b54976e8bbf7fd4d96f59c84447532f247bd513a9dc",
        "https://rest.uniprot.org/uniprotkb/P22437.json"),
    "data/matrix/v0.5a/source/P22437.fasta": (
        "7072257a3f277280ce9c8dc9c8d7d8d6cb0f55ade0a7f0e589abf34b9469944a",
        "https://rest.uniprot.org/uniprotkb/P22437.fasta"),
    "data/matrix/v0.5a/source/CEL.cif": (
        "b67374467472632f8e6e0e34381caf2ea82745f25c80388f8640e55a538423f8",
        "https://files.rcsb.org/ligands/download/CEL.cif"),
    "data/4ph9/0.2a/source/Q05769.fasta": (
        "a561aa47fb9fd0d6f25b4e76bdf0f8ffd39e52088e4ac8bdea63cfa50a4170db",
        "https://rest.uniprot.org/uniprotkb/Q05769.fasta"),
    "data/pilots/4ph9-boltz2/v0.4c-guided/input.yaml": (
        "844ef50df40a35182c29bb3b7ffe991a16c363e86a9b6b6431f4aa8a401cd669",
        None),
}
CEL_SMILES = "Cc1ccc(cc1)c2cc(nn2c3ccc(cc3)S(=O)(=O)N)C(F)(F)F"
IBU_SMILES = "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_fasta(path):
    lines = path.read_text().splitlines()
    require(lines[0].startswith(">") and not any(x.startswith(">") for x in lines[1:]),
            "Expected exactly one FASTA record")
    sequence = "".join(lines[1:])
    require(set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"), "Unexpected amino acid")
    return sequence


def serialized(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n").encode()


def ligand_info(name, smiles):
    molecule = Chem.MolFromSmiles(smiles)
    require(molecule is not None, "Invalid ligand SMILES")
    Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)
    return {
        "id": "L", "name": name, "smiles": smiles,
        "canonical_smiles": Chem.MolToSmiles(molecule),
        "formula": rdMolDescriptors.CalcMolFormula(molecule),
        "formal_charge": Chem.GetFormalCharge(molecule),
        "heavy_atoms": molecule.GetNumHeavyAtoms(), "bonds": molecule.GetNumBonds(),
        "expected_cip": [label for _, label in Chem.FindMolChiralCenters(molecule, includeUnassigned=True)],
    }


def validate_celecoxib():
    """Independently compare the supplied SMILES with CCD heavy-atom graph."""
    ccd = MMCIF2Dict(str(DEST / "source/CEL.cif"))
    indices = {}
    graph = Chem.RWMol()
    for name, element, charge in zip(ccd["_chem_comp_atom.atom_id"],
                                    ccd["_chem_comp_atom.type_symbol"],
                                    ccd["_chem_comp_atom.charge"], strict=True):
        if element == "H":
            continue
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        indices[name] = graph.AddAtom(atom)
    orders = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
              "TRIP": Chem.BondType.TRIPLE}
    for first, second, order in zip(ccd["_chem_comp_bond.atom_id_1"],
                                    ccd["_chem_comp_bond.atom_id_2"],
                                    ccd["_chem_comp_bond.value_order"], strict=True):
        if first in indices and second in indices:
            graph.AddBond(indices[first], indices[second], orders[order])
    molecule = graph.GetMol()
    Chem.SanitizeMol(molecule)
    require(Chem.MolToSmiles(molecule) == Chem.MolToSmiles(Chem.MolFromSmiles(CEL_SMILES)),
            "Celecoxib SMILES differs from archived CCD graph")
    descriptor_rows = zip(ccd["_pdbx_chem_comp_descriptor.type"],
                          ccd["_pdbx_chem_comp_descriptor.program"],
                          ccd["_pdbx_chem_comp_descriptor.descriptor"], strict=True)
    require(any(kind == "SMILES_CANONICAL" and program == "OpenEye OEToolkits" and text == CEL_SMILES
                for kind, program, text in descriptor_rows), "Frozen CCD SMILES missing")
    info = ligand_info("Celecoxib", CEL_SMILES)
    require((info["heavy_atoms"], info["bonds"], info["formal_charge"], info["formula"], info["expected_cip"])
            == (26, 28, 0, "C17H14F3N3O2S", []), "Unexpected celecoxib chemistry")
    info.update({
        "ccd": "CEL",
        "identity_validation": "Input SMILES matches the independent archived CCD heavy-atom graph; 3D coordinates were not read or used.",
        "protonation": {
            "model_form": "neutral sulfonamide",
            "context_ph": 7.4,
            "sulfonamide_pka": 11.1,
            "rationale": "Neutral form is the dominant bulk-solution acid/base form around physiological pH; this is a modelling choice, not a measured pocket pKa.",
            "source_url": "https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/211759s000lbl.pdf",
            "source_section": "11. DESCRIPTION",
        },
    })
    return info


def build():
    outputs = {}
    source_files = []
    for relative, (expected, url) in SOURCES.items():
        data = (ROOT / relative).read_bytes()
        require(sha(data) == expected, "Frozen public source changed: " + relative)
        source_files.append({"path": relative, "bytes": len(data), "sha256": expected, "url": url})
    record = json.loads((DEST / "source/P22437.json").read_text())
    require(record["primaryAccession"] == "P22437" and record["entryType"] == "UniProtKB reviewed (Swiss-Prot)"
            and record["organism"]["taxonId"] == 10090, "Unexpected COX-1 accession/status/species")
    full1 = read_fasta(DEST / "source/P22437.fasta")
    full2 = read_fasta(ROOT / "data/4ph9/0.2a/source/Q05769.fasta")
    require(record["sequence"]["value"] == full1 and len(full1) == 602 and len(full2) == 604,
            "Canonical sequences differ from declared source")
    baseline = json.loads(BASE_INPUT.read_text())
    cox2 = baseline["sequences"][0]["protein"]["sequence"]
    require(cox2 == "HH" + full2[19:568] and len(cox2) == 551, "Existing COX-2 construct changed")
    require(baseline["sequences"][1]["ligand"]["smiles"] == IBU_SMILES,
            "Existing ibuprofen identity changed")

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    alignments = aligner.align(full2, full1)
    require(len(alignments) == 4, "Optimal alignment ambiguity changed; review construction")
    maps = [{x + 1: y + 1 for left, right in zip(a.aligned[0], a.aligned[1], strict=True)
             for x, y in zip(range(*left), range(*right), strict=True)} for a in alignments]
    require(all((m[20], m[568]) == (37, 584) for m in maps), "Homologous construct boundaries changed")
    ambiguity = [x for x in range(20, 569) if len({m.get(x) for m in maps}) > 1]
    require(ambiguity == [89, 90], "Unexpected ambiguity inside the shared domain")
    cox1 = full1[36:584]
    require(len(cox1) == 548, "Unexpected COX-1 construct length")

    protein1 = {"id": "A", "isoform": "COX-1", "uniprot": "P22437", "species": "Mus musculus",
                "residues": len(cox1), "sequence_sha256": sha(cox1.encode()),
                "natural_start": 37, "natural_end": 584, "expression_tag_residues": 0}
    protein2 = {"id": "A", "isoform": "COX-2", "uniprot": "Q05769", "species": "Mus musculus",
                "residues": len(cox2), "sequence_sha256": sha(cox2.encode()),
                "natural_start": 20, "natural_end": 568, "expression_tag_residues": 2}
    mapping = []
    for i, residue in enumerate(cox1, 1):
        pos = i + 36
        homologues = sorted({x for m in maps for x in range(20, 569) if m.get(x) == pos})
        mapping.append({"input_chain": "A", "input_position": i, "amino_acid": residue,
                        "mouse_cox1_uniprot_position": pos,
                        "mouse_cox2_uniprot_candidates": homologues,
                        "unique_homology": len(homologues) == 1,
                        "is_expression_tag": False})
    alignment = {
        "schema": "cox-matrix-protein-construction", "schema_version": "0.5a",
        "source_files": source_files,
        "alignment": {"tool": "Bio.Align.PairwiseAligner", "biopython": Bio.__version__,
                      "mode": "global", "matrix": "BLOSUM62", "open_gap_score": -10,
                      "extend_gap_score": -0.5, "score": alignments.score,
                      "optimal_alignments": len(alignments),
                      "all_optima_agree_on_construct_boundaries": True,
                      "ambiguous_cox2_uniprot_positions_in_core": ambiguity,
                      "ambiguity_explanation": "COX-2 N89/N90 flank one gap against COX-1 N106; both possible mappings are retained. The construct sequence and boundaries are unaffected.",
                      "cox2_aligned": str(alignments[0][0]), "cox1_aligned": str(alignments[0][1])},
        "proteins": [protein1, protein2],
        "construction_note": "COX-1 is the natural contiguous segment homologous to the established COX-2 natural input20–568. COX-2 retains its original HH tag for comparability with the pilot. This is a declared monomer teaching construct, not an experimentally validated new COX-1 construct.",
    }
    outputs["proteins/construct-provenance.json"] = serialized(alignment)
    outputs["proteins/cox1-residue-map.json"] = serialized({"protein": protein1, "residues": mapping})
    outputs["proteins/cox1.fasta"] = (">mouse_COX1_P22437_37_584\n" + cox1 + "\n").encode()
    outputs["proteins/cox2.fasta"] = (">mouse_COX2_Q05769_20_568_with_original_HH_tag\n" + cox2 + "\n").encode()

    celecoxib = validate_celecoxib()
    ibuprofen = ligand_info("S-Ibuprofen-Carboxylat", IBU_SMILES)
    require((ibuprofen["heavy_atoms"], ibuprofen["bonds"], ibuprofen["formal_charge"], ibuprofen["expected_cip"])
            == (15, 15, -1, ["S"]), "Unexpected S-ibuprofen identity")
    ibuprofen["protonation"] = {"model_form": "carboxylate, formal charge -1",
                               "context_ph": 7.4,
                               "rationale": "Identical explicit protonation assumption to the original and guided COX-2 pilot, not inferred from X-ray hydrogen positions."}
    outputs["ligands/chemistry-provenance.json"] = serialized({
        "schema": "cox-matrix-ligand-inputs", "schema_version": "0.5a", "rdkit": rdBase.rdkitVersion,
        "ligands": [ibuprofen, celecoxib],
        "no_target_pose": "Only molecular graph/SMILES is used. No experimental pose or ligand coordinates enter any prediction input.",
    })
    cases = [("cox2-celecoxib", protein2, cox2, celecoxib, "3LN1", "Mus musculus"),
             ("cox1-ibuprofen", protein1, cox1, ibuprofen, "1EQG", "Ovis aries"),
             ("cox1-celecoxib", protein1, cox1, celecoxib, "3KK6", "Ovis aries")]
    for system, protein, sequence, ligand, reference, organism in cases:
        inp = {"version": 1, "sequences": [
            {"protein": {"id": "A", "sequence": sequence, "msa": "msa/input_0.csv"}},
            {"ligand": {"id": "L", "smiles": ligand["smiles"]}},
            {"ligand": {"id": "H", "ccd": "HEM"}}]}
        files = {"input.yaml": serialized(inp),
                 "protein.fasta": (">" + system + "_protein_A\n" + sequence + "\n").encode(),
                 "ligand.json": serialized(ligand)}
        is_cox2 = protein["isoform"] == "COX-2"
        msa_root = ("data/pilots/4ph9-boltz2/v0.4c-guided" if is_cox2
                    else "data/matrix/v0.5a/msa/cox1")
        manifest = {
            "schema": "cox-matrix-input", "schema_version": "0.5a", "system_id": system,
            "contains_prediction": False, "input_sha256": sha(files["input.yaml"]),
            "protein": protein, "ligand": ligand,
            "cofactor": {"id": "H", "ccd": "HEM", "heavy_atoms": 43,
                         "iron_oxidation_state": None,
                         "note": "Same unmodified HEM CCD assumption as the established pilot; no specified protein–iron covalent bond."},
            "msa": {"repository_path": msa_root + ("/msa/input_0.csv.gz" if is_cox2 else "/input_0.csv.gz"),
                    "provenance_path": msa_root + ("/baseline-msa.json" if is_cox2 else "/msa-provenance.json"),
                    "input_path": "msa/input_0.csv", "sequence_sha256": protein["sequence_sha256"],
                    "policy": "One frozen MSA per protein sequence; reused for both ligands. Never substitute the other isoform's MSA."},
            "reference_candidate": {"pdb": reference, "species": organism,
                                    "role": "Later comparison only; not a prediction input or template.",
                                    "same_species": is_cox2,
                                    "geometry_review": "pending"},
            "files": [{"path": path, "bytes": len(data), "sha256": sha(data)} for path, data in files.items()],
            "source_files": source_files,
            "shared_protein_provenance": "data/matrix/v0.5a/proteins/construct-provenance.json",
            "shared_ligand_provenance": "data/matrix/v0.5a/ligands/chemistry-provenance.json",
            "method_limits": ["One monomer with one ligand and one HEM; no dimer allostery or inhibition model.",
                              "Protonation is an explicit modelling assumption; the input does not impose a pH simulation.",
                              "Historical structures may have contributed to model training; this is an educational retrospective comparison.",
                              "COX-1 comparison structures are ovine homologues of the predicted mouse protein, not identical constructs."],
        }
        outputs.update({system + "/" + name: data for name, data in files.items()})
        outputs[system + "/manifest.json"] = serialized(manifest)
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare generated bytes without writing")
    args = parser.parse_args()
    outputs = build()
    mismatches = []
    for relative, data in outputs.items():
        path = DEST / relative
        if args.check:
            if not path.is_file() or path.read_bytes() != data:
                mismatches.append(relative)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    require(not mismatches, "Generated input files differ: " + ", ".join(mismatches))
    print(json.dumps({"status": "verified" if args.check else "built", "files": len(outputs),
                      "systems": ["cox2-celecoxib", "cox1-ibuprofen", "cox1-celecoxib"]}))


if __name__ == "__main__":
    main()
