#!/usr/bin/env python3
"""Validate returned matrix-run evidence without scientific or app approval.

No returned pickle is opened. Exit 0: technical evidence complete; 2: missing
or unfinished run; 1: inconsistent evidence. Inspect ZIP paths separately
before passing an extracted directory to this program.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path, PurePosixPath
import re
import zipfile

import matrix_profiles as matrix
import pilot_profiles as pilot
import validate_pilot_run as core

require = core.require
require_file = core.require_file
read = core.read
sha256 = core.sha256
npz_arrays = core.npz_arrays


def inspect_model(path, sequence, ligand_atoms, processed):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from Bio.Data.PDBData import protein_letters_3to1
    cif = MMCIF2Dict(str(path))
    fields = ("label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id",
              "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z")
    columns = {key: cif["_atom_site." + key] for key in fields}
    sizes = {len(x) for x in columns.values()}
    require(len(sizes) == 1 and next(iter(sizes)) > len(sequence) + ligand_atoms + 43,
            "Incomplete model atom table")
    require(set(columns["label_asym_id"]) == {"A", "L", "H"}, "Unexpected model chains")
    for key, allowed in (("label_alt_id", {".", "?"}), ("pdbx_PDB_model_num", {"1"})):
        if "_atom_site." + key in cif:
            require(len(cif["_atom_site." + key]) == next(iter(sizes))
                    and set(cif["_atom_site." + key]) <= allowed,
                    "Ambiguous alternate locations or multiple models")
    residues, drug, heme, model_atoms = {}, [], [], set()
    for values in zip(*(columns[k] for k in fields), strict=True):
        asym, atom, name, position, element, *coords = values
        key = (asym, position if asym == "A" else "1", atom)
        require(key not in model_atoms, "Duplicate output atom identity")
        model_atoms.add(key)
        require(all(math.isfinite(float(x)) for x in coords), "Non-finite model coordinates")
        if asym == "A" and atom == "CA":
            require(position not in residues, "Duplicate protein C-alpha position")
            residues[position] = protein_letters_3to1[name]
        elif asym == "L" and element.upper() not in {"H", "D"}:
            drug.append((atom, name, element))
        elif asym == "H" and element.upper() not in {"H", "D"}:
            heme.append((atom, name, element))
    positions = range(1, len(sequence) + 1)
    require(set(residues) == {str(i) for i in positions}, "Planned protein C-alpha inventory differs")
    require("".join(residues[str(i)] for i in positions) == sequence, "Predicted protein sequence differs")
    require(len(drug) == len({x[0] for x in drug}) == ligand_atoms
            and {x[1] for x in drug} == {"LIG1"}, "Drug atom inventory differs")
    require(len(heme) == len({x[0] for x in heme}) == 43 and {x[1] for x in heme} == {"HEM"}
            and sum(x[2].upper() == "FE" for x in heme) == 1, "HEM atom inventory differs")
    expected_atoms = set()
    require(len(processed["chains"]) == 3 and {str(c["name"]) for c in processed["chains"]} == {"A", "L", "H"},
            "Processed chain inventory differs")
    for chain in processed["chains"]:
        name, start, count = str(chain["name"]), int(chain["res_idx"]), int(chain["res_num"])
        require(0 <= start and count == (len(sequence) if name == "A" else 1)
                and start + count <= len(processed["residues"]), "Invalid processed residue range")
        for position, residue in enumerate(processed["residues"][start:start + count], start=1):
            offset, atoms = int(residue["atom_idx"]), int(residue["atom_num"])
            require(0 <= offset and atoms > 0 and offset + atoms <= len(processed["atoms"]),
                    "Invalid processed atom range")
            for atom in processed["atoms"][offset:offset + atoms]:
                key = (name, str(position) if name == "A" else "1", str(atom["name"]))
                require(key not in expected_atoms, "Duplicate processed atom identity")
                expected_atoms.add(key)
    require(model_atoms == expected_atoms, "Output atoms differ from the actual processed input")
    return {"protein_ca_atoms": len(sequence), "drug_heavy_atoms": ligand_atoms, "heme_heavy_atoms": 43}


def validate(run_directory, system):
    """Recompute technical checks; stored success/review flags are not accepted."""
    run = Path(run_directory).resolve()
    report = {"schema": "cox-matrix-return-validation", "schema_version": "0.5a",
              "system": system, "profile": matrix.PROFILE, "status": "not_run",
              "technical_success": False, "scientific_review": "pending",
              "result_ready": False, "app_import_ready": False, "checks": [], "issues": [],
              "remaining_review": [
                  "Review the original ligand geometry, stereochemistry where applicable, contacts and HEM.",
                  "Choose homologous protein correspondences and apply one proper fit to all atoms.",
                  "Compare with the identified experiment using chemically valid atom correspondence.",
                  "Respect species/construct differences, monomer/protonation assumptions and possible training exposure."]}
    try:
        spec = matrix.verify(system)
        expected = spec["manifest"]
        input_hash = expected["input_sha256"]
        sequence = spec["input"]["sequences"][0]["protein"]["sequence"]
        ligand = expected["ligand"]
        record = read(require_file(run, "run-manifest.json"))
        require(record.get("schema") == "cox-matrix-run" and record.get("schema_version") == "0.5a"
                and record.get("profile") == matrix.PROFILE and record.get("system") == system,
                "Run belongs to another schema, profile or molecule combination")
        require(record.get("result_ready") is False and record.get("app_import_ready") is False
                and record.get("scientific_review") == "pending", "Run cannot assert scientific or app acceptance")
        require(record.get("input_manifest_sha256") == spec["manifest_sha256"], "Input manifest identity differs")
        if record.get("phase") != "finished" or type(record.get("exit_code")) is not int or record["exit_code"] != 0:
            raise core.IncompleteRun(f"Run is not successfully finished: phase={record.get('phase')}, exit={record.get('exit_code')}")
        require(all(isinstance(record.get(k), str) and record[k] for k in ("started_at", "finished_at")),
                "Actual run timestamps are missing")
        require(re.fullmatch(r"[0-9a-f]{40}", record.get("cox_source_commit", "")) is not None
                and record["cox_source_commit"] != "0" * 40, "Immutable COX source commit missing")
        require(record.get("boltz_commit") == core.COMMIT and record.get("weights_revision") == core.WEIGHTS_REVISION,
                "Boltz or weight revision differs")
        entries = record.get("files", [])
        require(entries and len({e["path"] for e in entries}) == len(entries), "Evidence inventory is missing or duplicated")
        for entry in entries:
            path = require_file(run, entry["path"])
            require(path.stat().st_size == entry["bytes"] and sha256(path) == entry["sha256"],
                    "Evidence hash mismatch: " + entry["path"])
        actual = {p.relative_to(run).as_posix() for p in run.rglob("*") if p.is_file()} - {"run-manifest.json", "validation.json"}
        require(actual == {e["path"] for e in entries}, "Missing or additional inventoried files")
        require(sha256(require_file(run, "input.yaml")) == input_hash == record.get("input_sha256"),
                "Input does not match the selected frozen combination")
        for original in spec["package"].rglob("*"):
            if original.is_file():
                relative = original.relative_to(spec["package"]).as_posix()
                require(sha256(require_file(run, "input-package/" + relative)) == sha256(original),
                        "Frozen package changed: " + relative)
        require(sha256(require_file(run, "input-package/frozen-msa-provenance.json"))
                == sha256(spec["msa_provenance_path"]), "Frozen MSA provenance differs")
        archived_package = {p.relative_to(run / "input-package").as_posix()
                            for p in (run / "input-package").rglob("*") if p.is_file()}
        expected_package = {p.relative_to(spec["package"]).as_posix()
                            for p in spec["package"].rglob("*") if p.is_file()} | {"frozen-msa-provenance.json"}
        require(archived_package == expected_package, "Unexpected archived input-package contents")
        argv = record["command_argv"]
        plan = matrix.planned_command()
        require(isinstance(argv, list) and all(isinstance(a, str) for a in argv)
                and len(argv) == len(plan) + 2 and argv[-2] == "--checkpoint", "Invocation flags differ")
        normalized = list(argv[:-2])
        normalized[0] = "boltz"
        cache = normalized[normalized.index("--cache") + 1]
        require(PurePosixPath(cache).is_absolute() and PurePosixPath(argv[0]).is_absolute()
                and PurePosixPath(argv[-1]) == PurePosixPath(cache) / "boltz2_conf.ckpt", "Unrecognized checkpoint/cache path")
        normalized[normalized.index("--cache") + 1] = "cache"
        require(normalized == plan, "Seed, sampling, MSA or guidance settings differ")
        assets = record["assets"]
        require(len(assets) == 3 and {a["name"] for a in assets} == set(core.ASSETS), "Model asset identities incomplete")
        for asset in assets:
            name = asset["name"]
            require((asset["bytes"], asset["sha256"]) == core.ASSETS[name] and asset["included_in_return"] is False
                    and asset["url"] == f"https://huggingface.co/boltz-community/boltz-2/resolve/{core.WEIGHTS_REVISION}/{name}",
                    "Asset identity or source differs")
        runtime = read(require_file(run, "runtime.json"))
        require(runtime["boltz_version"] == "2.2.1" and runtime["boltz_commit"] == core.COMMIT
                and runtime["source_hashes"] == pilot.expected_sources(core.SOURCES, pilot.GUIDED), "Runtime code differs")
        require(runtime["cuda_available"] is True and runtime.get("bf16_supported") is True
                and runtime["devices"] and runtime["torch_version"] and runtime["cuda_version"], "Compatible GPU evidence missing")
        require(runtime["boltz_direct_url"].get("vcs_info", {}).get("commit_id") == core.COMMIT and runtime["packages"],
                "Installation provenance missing")
        for name in ("input-check.log", "parser.log", "runtime.log", "packages.txt", "boltz.log"):
            require_file(run, "logs/" + name)
        log = (run / "logs/boltz.log").read_text(encoding="utf-8", errors="replace")
        require("Number of failed examples: 0" in log and not re.search(r"Number of failed examples:\s*[1-9]", log),
                "Boltz did not report zero failed predictions")
        report["checks"].append("Frozen combination, full file inventory, invocation, software/weights and compatible GPU evidence verified")

        import numpy as np
        from rdkit import Chem
        parser = read(require_file(run, "parser-check.json"))
        require(parser["status"] == "parsed_not_predicted" and parser["system"] == system
                and parser["input_sha256"] == input_hash and parser["input_manifest_sha256"] == spec["manifest_sha256"]
                and parser["protein_residues"] == len(sequence) and parser["chains"] == ["A", "H", "L"],
                "Input parser evidence belongs to another system")
        require(parser["ligand_component"] == "LIG1" and parser["heme"]["iron_oxidation_state"] is None,
                "Unexpected ligand component or invented iron oxidation state")
        cache_inventory = read(require_file(run, "molecules-inventory.json"))
        require(cache_inventory["archive_sha256"] == core.ASSETS["mols.tar"][1], "Molecule cache has wrong archive identity")
        cache_files = cache_inventory["files"]
        require(cache_files and len(cache_files) == len({x["path"] for x in cache_files}), "Ambiguous chemistry cache inventory")
        cache_hashes = {x["path"]: (x["bytes"], x["sha256"]) for x in cache_files}
        copied = parser["cache_components_copied"]
        require(len(copied) == len(set(copied)), "Duplicated archived chemistry components")
        for name in copied:
            path = require_file(run, "chemistry/molecules/" + name + ".pkl")
            require((path.stat().st_size, sha256(path)) == cache_hashes[name + ".pkl"], "Archived chemistry hash differs")
        members = parser["original_tar_members_verified"]
        require(len(members) == len(copied) and {x["path"] for x in members} == {x + ".pkl" for x in copied}
                and all((x["bytes"], x["sha256"]) == cache_hashes[x["path"]] for x in members), "Original tar-member verification differs")
        for generated in parser["generated_components"].values():
            require(sha256(require_file(run, generated["path"])) == generated["sha256"], "Generated input chemistry changed")
        drug_path = require_file(run, parser["generated_components"]["LIG1"]["path"])
        drugs = list(Chem.SDMolSupplier(str(drug_path), removeHs=True))
        require(len(drugs) == 1 and drugs[0] is not None, "Missing or ambiguous parsed ligand")
        drug = drugs[0]
        expected_smiles = Chem.MolToSmiles(Chem.MolFromSmiles(ligand["smiles"]))
        expected_cip = ligand["expected_cip"]
        require(drug.GetNumHeavyAtoms() == ligand["heavy_atoms"] and Chem.GetFormalCharge(drug) == ligand["formal_charge"]
                and Chem.MolToSmiles(drug) == expected_smiles
                and sorted(c for _, c in Chem.FindMolChiralCenters(drug, includeUnassigned=True)) == sorted(expected_cip),
                "Parsed ligand graph, charge, size or stereochemistry differs")
        require(parser["drug"] == {"canonical_smiles": expected_smiles, "formal_charge": ligand["formal_charge"],
                                   "heavy_atoms": ligand["heavy_atoms"], "cip": expected_cip}, "Parser drug summary differs")
        hemes = list(Chem.SDMolSupplier(str(require_file(run, "chemistry/parsed-HEM.sdf")), removeHs=True))
        require(len(hemes) == 1 and hemes[0] is not None and hemes[0].GetNumHeavyAtoms() == 43
                and sum(a.GetAtomicNum() == 26 for a in hemes[0].GetAtoms()) == 1, "Parsed HEM chemistry incomplete")
        processed = npz_arrays(require_file(run, core.RESULT / "processed/structures/input.npz"), ("atoms", "residues", "chains"))
        components = set(str(x) for x in processed["residues"]["name"])
        require(components == set(parser["processed_component_names"])
                and components <= set(copied) | set(parser["generated_components"]), "Processed chemistry is not archived")
        require_file(run, core.RESULT / "processed/mols/input.pkl")  # hashed, never executed
        require_file(run, core.RESULT / "processed/constraints/input.npz")
        processed_manifest = read(require_file(run, core.RESULT / "processed/manifest.json"))
        require(len(processed_manifest["records"]) == 1 and processed_manifest["records"][0]["id"] == "input", "Unexpected processed target count")
        require_file(run, core.RESULT / "processed/records/input.json")
        report["checks"].append("Actual parser chemistry matches the declared ligand and protein; returned pickles were not executed")

        csv_path = require_file(run, "msa/input_0.csv")
        frozen_msa = spec["msa"]
        require(csv_path.stat().st_size == frozen_msa["csv"]["bytes"]
                and sha256(csv_path) == frozen_msa["csv"]["sha256"] == parser["msa_csv_sha256"], "Wrong frozen isoform MSA")
        with csv_path.open(encoding="utf-8") as stream:
            rows = csv.DictReader(stream)
            first = next(rows)
            require(re.sub(r"[a-z.\-]", "", first["sequence"]) == sequence and next(rows, None) is not None,
                    "MSA query or sequence multiplicity differs")
        keys = ("sequences", "residues", "deletions")
        input_msa = npz_arrays(require_file(run, "input-msa.npz"), keys, exact_keys=True)
        output_msa = npz_arrays(require_file(run, core.RESULT / "processed/msa/input_0.npz"), keys, exact_keys=True)
        input_signatures = {name: pilot.array_signature(value) for name, value in input_msa.items()}
        output_signatures = {name: pilot.array_signature(value) for name, value in output_msa.items()}
        require(input_signatures == parser["processed_msa_arrays"] == output_signatures,
                "Processed MSA differs from the pre-inference parser evidence")
        if "processed_arrays" in frozen_msa:
            require(output_signatures == frozen_msa["processed_arrays"], "Processed MSA differs from the frozen baseline")
        require(len(output_msa["sequences"]) >= 2 and len(output_msa["residues"]) >= len(sequence), "Processed MSA incomplete")
        report["msa_comparison"] = {"isoform": expected["protein"]["isoform"],
                                    "csv_sha256": frozen_msa["csv"]["sha256"], "processed_arrays_match": True,
                                    "processed_arrays": output_signatures}
        report["checks"].append("Frozen isoform CSV and typed pre-/post-inference MSA arrays agree")

        summary = read(require_file(run, core.PREDICTIONS / "confidence_input_model_0.json"))
        require(all(k in summary and core.finite_number(summary[k]) for k in core.CONFIDENCE_KEYS), "Confidence summary invalid")
        indices = {"0", "1", "2"}
        require(set(summary.get("chains_ptm", {})) == indices and all(core.finite_number(x) for x in summary["chains_ptm"].values()),
                "Per-chain confidence incomplete")
        require(set(summary.get("pair_chains_iptm", {})) == indices
                and all(set(row) == indices and all(core.finite_number(x) for x in row.values())
                        for row in summary["pair_chains_iptm"].values()), "Pair-chain confidence incomplete")
        arrays = {}
        for key in ("plddt", "pae", "pde"):
            arrays[key] = npz_arrays(require_file(run, core.PREDICTIONS / f"{key}_input_model_0.npz"), (key,), exact_keys=True)[key]
            require(np.issubdtype(arrays[key].dtype, np.number) and np.isfinite(arrays[key]).all()
                    and (arrays[key] >= 0).all(), "Invalid confidence numerical values")
        tokens = len(sequence) + ligand["heavy_atoms"] + 43
        require(arrays["plddt"].shape == (tokens,) and arrays["pae"].shape == arrays["pde"].shape == (tokens, tokens),
                "Confidence token count differs from the declared protein/drug/HEM system")
        report["model_inventory"] = inspect_model(require_file(run, core.PREDICTIONS / "input_model_0.cif"),
                                                  sequence, ligand["heavy_atoms"], processed)
        report["confidence_token_count"] = tokens
        report["checks"].append("Original output atom identities, sequence and all confidence arrays are complete")
        report.update(status="technical_complete_scientific_review_pending", technical_success=True)
    except core.IncompleteRun as exc:
        report.update(status="run_incomplete", issues=[str(exc)])
    except (core.EvidenceError, KeyError, ValueError, OSError, TypeError, IndexError, StopIteration, zipfile.BadZipFile) as exc:
        report.update(status="evidence_invalid", issues=[f"{type(exc).__name__}: {exc}"])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--system", choices=matrix.SYSTEMS, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = validate(args.run_directory, args.system)
    rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    print(rendered, end="")
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    raise SystemExit(0 if report["technical_success"] else 1 if report["status"] == "evidence_invalid" else 2)


if __name__ == "__main__":
    main()
