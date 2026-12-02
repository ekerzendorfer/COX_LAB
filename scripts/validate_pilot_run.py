#!/usr/bin/env python3
"""Validate returned V0.4b evidence without granting scientific acceptance.

No returned pickle is executed. Exit 0 means technically complete, still
scientifically pending; 2 means an unfinished/missing run, 1 invalid evidence.
Only directories are accepted: inspect ZIP paths before extracting a return.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path, PurePosixPath
import re
import sys
import zipfile


ROOT = Path(__file__).resolve().parents[1]
_profile_spec = importlib.util.spec_from_file_location("cox_pilot_profiles", Path(__file__).with_name("pilot_profiles.py"))
profiles = importlib.util.module_from_spec(_profile_spec)
_profile_spec.loader.exec_module(profiles)
PACKAGE = ROOT / "data/pilots/4ph9-boltz2/v0.4a"
COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
WEIGHTS_REVISION = "6fdef46d763fee7fbb83ca5501ccceff43b85607"
INPUT_HASH = "3d6ea566747b74b121fb3cb8fbf6d32e982023f85215d8c89b2a80db2cc0ceaa"
ASSETS = {
    "boltz2_conf.ckpt": (2286561469, "090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1"),
    "boltz2_aff.ckpt": (2062139170, "dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e"),
    "mols.tar": (1855662080, "39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7"),
}
SOURCES = {
    "main.py": "b5ded4dac1552af2e079c335d56e64ea580b4d5ca0202a9542385ce3e318c3b3",
    "data/parse/schema.py": "c0dae4c89c4c4a22175a433b5a0c68860329d2a292c76224328bdde19b73b743",
    "data/write/writer.py": "65b7fd13f6fdd0d06c0f241a9b717529cf1bbe5e2d5fb70e1aa068400ac2f815",
    "data/write/mmcif.py": "ebf4c5773903bb4f5dbe8121ece2def65855c7f5947157586cca74d26ec3337c",
}
RESULT = Path("run/boltz_results_input")
PREDICTIONS = RESULT / "predictions/input"
CONFIDENCE_KEYS = ("confidence_score", "ptm", "iptm", "ligand_iptm", "protein_iptm", "complex_plddt", "complex_iplddt", "complex_pde", "complex_ipde")


class EvidenceError(ValueError):
    pass


class IncompleteRun(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise EvidenceError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def safe_path(root, relative):
    p = PurePosixPath(relative)
    require(not p.is_absolute() and p.parts and ".." not in p.parts and "\\" not in relative, "Unsafe evidence path")
    path = root.joinpath(*p.parts)
    require(path.resolve().is_relative_to(root.resolve()) and not any(x.is_symlink() for x in [path, *path.parents] if x != root.parent), "Evidence path escapes its run directory or uses a symlink")
    return path


def require_file(root, relative):
    path = safe_path(root, str(relative))
    if not path.is_file() or path.stat().st_size == 0:
        raise IncompleteRun(f"Required original evidence is missing or empty: {relative}")
    return path


def npz_arrays(path, required_keys, *, exact_keys=False):
    """Load only explicitly required arrays, never optional object payloads.

    Pinned Boltz StructureV2.dump writes its optional pocket=None as an object
    array. NpzFile is lazy: listing its keys is safe, but reading every key
    needlessly attempts to deserialize that unused field. Required arrays are
    still loaded with allow_pickle=False, including structured-array fields.
    """
    import numpy as np
    required_keys = tuple(required_keys)
    require(required_keys and len(set(required_keys)) == len(required_keys), "NPZ selection must name distinct required arrays")
    with zipfile.ZipFile(path) as archive:
        require(sum(x.file_size for x in archive.infolist()) <= 256 * 1024 ** 2, "NPZ expands beyond the validation limit")
    with np.load(path, allow_pickle=False) as archive:
        require(len(archive.files) == len(set(archive.files)), "NPZ contains duplicated array names")
        require(set(required_keys) <= set(archive.files), "Missing required NPZ arrays: " + ", ".join(sorted(set(required_keys) - set(archive.files))))
        if exact_keys:
            require(set(archive.files) == set(required_keys), "Unexpected NPZ array keys")
        return {key: archive[key] for key in required_keys}


def finite_number(x):
    return type(x) in (float, int) and math.isfinite(x)


def inspect_model(path, expected_sequence, processed):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from Bio.Data.PDBData import protein_letters_3to1
    cif = MMCIF2Dict(str(path))
    required = ["label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id", "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"]
    columns = {key: cif["_atom_site." + key] for key in required}
    lengths = {len(x) for x in columns.values()}
    require(len(lengths) == 1 and next(iter(lengths)) > 609, "Incomplete model atom table")
    require(set(columns["label_asym_id"]) == {"A", "L", "H"}, "Model does not contain exactly planned chains A/L/H")
    residues = {}
    drug = []
    heme = []
    model_atoms = set()
    for row in zip(*(columns[k] for k in required), strict=True):
        asym, atom, name, position, element, *coords = row
        atom_key = (asym, position if asym == "A" else "1", atom)
        require(atom_key not in model_atoms, "Duplicate model atom identity")
        model_atoms.add(atom_key)
        require(all(math.isfinite(float(x)) for x in coords), "Model contains non-finite atom coordinates")
        if asym == "A" and atom == "CA":
            require(position not in residues, "Duplicate protein C-alpha position")
            residues[position] = protein_letters_3to1[name]
        elif asym == "L" and element not in ("H", "D"):
            drug.append((atom, name, element))
        elif asym == "H" and element not in ("H", "D"):
            heme.append((atom, name, element))
    require(set(residues) == {str(i) for i in range(1, 552)}, "All 551 planned C-alpha atoms must be present")
    require("".join(residues[str(i)] for i in range(1, 552)) == expected_sequence, "Predicted model protein identity differs from input")
    require(len(drug) == len({x[0] for x in drug}) == 15 and len({x[1] for x in drug}) == 1, "Drug heavy atoms are missing, duplicated or ambiguous")
    require(len(heme) == len({x[0] for x in heme}) == 43 and {x[1] for x in heme} == {"HEM"}, "HEM atom set is incomplete")
    require(sum(x[2].upper() == "FE" for x in heme) == 1, "HEM iron atom is missing or ambiguous")
    expected_atoms = set()
    for chain in processed["chains"]:
        name = str(chain["name"])
        for position, residue in enumerate(processed["residues"][int(chain["res_idx"]):int(chain["res_idx"]) + int(chain["res_num"])], start=1):
            for atom in processed["atoms"][int(residue["atom_idx"]):int(residue["atom_idx"]) + int(residue["atom_num"])]:
                expected_atoms.add((name, str(position) if name == "A" else "1", str(atom["name"])))
    require(model_atoms == expected_atoms, "Output atom set differs from actual processed input; required atoms are missing or extra")
    return {"protein_ca_atoms": len(residues), "drug_heavy_atoms": len(drug), "heme_heavy_atoms": len(heme)}


def validate(run_dir, profile=profiles.BASELINE):
    """Recompute gates. Never trust a stored 'technical_success' or review flag."""
    report = {"schema": "cox-pilot-return-validation", "schema_version": "0.4b", "status": "not_run",
              "technical_success": False, "scientific_review": "pending", "result_ready": False, "app_import_ready": False,
              "checks": [], "issues": [], "remaining_review": [
                  "Validate predicted ligand stereochemistry, geometry, clashes and heme representation.",
                  "Align the predefined 549 protein C-alpha atoms, then apply the same transform to all atoms.",
                  "Map ligand atoms with chirality/resonance-aware symmetry; calculate pose RMSD and inspect local confidence.",
                  "Review monomer/protonation assumptions and possible training exposure before educational publication."]}
    try:
        spec = profiles.verify(profile)
        package = spec["package"]
        input_hash = spec["input_sha256"]
        if profile == profiles.GUIDED:
            report.update(schema_version="0.4c", profile=profile)
        manifest_path = run_dir / "run-manifest.json"
        if not manifest_path.is_file():
            raise IncompleteRun("No run manifest is present; no calculation is evidenced.")
        manifest = read(manifest_path)
        require(manifest.get("schema") == "cox-boltz-run" and manifest.get("schema_version") == spec["schema_version"], "Unknown run schema for the selected profile")
        require(manifest.get("profile", profiles.BASELINE) == profile, "Run profile differs from the explicitly selected profile")
        require(manifest.get("result_ready") is False and manifest.get("scientific_review") == "pending", "This workflow cannot assert scientific acceptance")
        if profile == profiles.GUIDED:
            require(manifest.get("app_import_ready") is False, "Guided run cannot assert app import approval")
            guided = read(package / "profile.json")
            require(manifest.get("profile_sha256") == profiles.GUIDED_PROFILE_SHA256 and
                    manifest.get("baseline_run_id") == guided["baseline_run_id"] and
                    manifest.get("baseline_input_sha256") == guided["baseline_input_sha256"], "Guided profile/baseline provenance differs")
            require(manifest.get("effective_parameters") == read(package / "run-plan.json")["parameters"],
                    "Effective guided model parameters differ from the frozen profile")
        if manifest.get("phase") != "finished" or type(manifest.get("exit_code")) is not int or manifest["exit_code"] != 0:
            raise IncompleteRun(f"Run is not successfully finished: phase={manifest.get('phase')}, exit={manifest.get('exit_code')}")
        for key in ("started_at", "finished_at"):
            require(isinstance(manifest.get(key), str) and manifest[key], f"Missing actual {key}")
        require(re.fullmatch(r"[0-9a-f]{40}", manifest.get("cox_source_commit", "")) is not None, "Missing COX source commit")
        require(manifest.get("boltz_commit") == COMMIT and manifest.get("weights_revision") == WEIGHTS_REVISION, "Code or weight repository pin differs")
        entries = manifest.get("files", [])
        require(entries and len({e["path"] for e in entries}) == len(entries), "Missing or duplicated evidence inventory")
        for entry in entries:
            path = safe_path(run_dir, entry["path"])
            if not path.is_file():
                raise IncompleteRun("Inventoried original evidence is missing: " + entry["path"])
            require(path.stat().st_size == entry["bytes"] and sha256(path) == entry["sha256"], "Evidence hash mismatch: " + entry["path"])
        actual_paths = {p.relative_to(run_dir).as_posix() for p in run_dir.rglob("*") if p.is_file()} - {"run-manifest.json", "validation.json"}
        require({e["path"] for e in entries} == actual_paths, "Evidence files are missing from the inventory or an extra file was introduced")
        require(sha256(require_file(run_dir, "input.yaml")) == input_hash == manifest.get("input_sha256"),
                "Actual input is not the unchanged V0.4a input" if profile == profiles.BASELINE else "Actual input differs from the frozen guided input")
        for original in package.rglob("*"):
            if original.is_file():
                relative = original.relative_to(package).as_posix()
                require(sha256(require_file(run_dir, "input-package/" + relative)) == sha256(original), "Frozen input package changed: " + relative)
        if profile == profiles.GUIDED:
            for original in PACKAGE.rglob("*"):
                if original.is_file():
                    relative = original.relative_to(PACKAGE).as_posix()
                    require(sha256(require_file(run_dir, "baseline-input-package/" + relative)) == sha256(original), "Baseline input provenance changed: " + relative)
        inp = read(run_dir / "input.yaml")
        sequence = inp["sequences"][0]["protein"]["sequence"]
        argv = manifest["command_argv"]
        base = read(package / "run-plan.json")["command_argv"]
        require(len(argv) == len(base) + 2 and argv[-2] == "--checkpoint", "Actual invocation differs from planned flags")
        normalized = list(argv[:-2])
        normalized[0] = "boltz"
        cache = normalized[normalized.index("--cache") + 1]
        require(PurePosixPath(argv[-1]) == PurePosixPath(cache) / "boltz2_conf.ckpt", "Explicit checkpoint is not the recorded cache model")
        normalized[normalized.index("--cache") + 1] = "cache"
        require(normalized == base, "Seed, sampling, MSA or other model parameters changed")
        assets = manifest["assets"]
        require(len(assets) == 3 and {a["name"] for a in assets} == set(ASSETS), "Incomplete asset identity list")
        for asset in assets:
            name = asset["name"]
            require((asset["bytes"], asset["sha256"]) == ASSETS[name] and asset["included_in_return"] is False, "Model/cache identity or return scope differs")
            require(asset["url"] == f"https://huggingface.co/boltz-community/boltz-2/resolve/{WEIGHTS_REVISION}/{name}", "Mutable or unrecognized asset source")
        runtime = read(require_file(run_dir, "runtime.json"))
        require(runtime["boltz_version"] == "2.2.1" and runtime["boltz_commit"] == COMMIT and runtime["source_hashes"] == profiles.expected_sources(SOURCES, profile), "Actual runtime code identity differs")
        require(runtime["cuda_available"] is True and runtime.get("bf16_supported") is True and runtime["devices"] and runtime["torch_version"] and runtime["cuda_version"], "Actual compatible GPU/runtime evidence is missing")
        require(runtime["boltz_direct_url"].get("vcs_info", {}).get("commit_id") == COMMIT and runtime["packages"], "Installation/package provenance missing")
        for name in ("input-check.log", "parser.log", "runtime.log", "packages.txt", "boltz.log"):
            require_file(run_dir, "logs/" + name)
        log = (run_dir / "logs/boltz.log").read_text(encoding="utf-8", errors="replace")
        require("Number of failed examples: 0" in log, "Boltz writer did not report zero failed examples")
        require(not re.search(r"Number of failed examples:\s*[1-9]", log), "Boltz reported failed prediction examples despite process exit")
        report["checks"].append("Unchanged input, fixed command, code/asset identities, GPU inventory and complete file hashes")

        import numpy as np
        from rdkit import Chem
        parser = read(require_file(run_dir, "parser-check.json"))
        require(parser["status"] == "parsed_not_predicted" and parser["input_sha256"] == input_hash and parser["chains"] == ["A", "H", "L"], "Missing real input-parser evidence")
        require(parser["heme"]["iron_oxidation_state"] is None, "Input parser must not invent an iron oxidation state")
        cache_inventory = read(require_file(run_dir, "molecules-inventory.json"))
        require(cache_inventory["archive_sha256"] == ASSETS["mols.tar"][1], "Molecule inventory is not tied to the pinned original archive")
        cache_files = cache_inventory["files"]
        require(cache_files and len(cache_files) == len({x["path"] for x in cache_files}), "Molecule cache inventory missing/ambiguous")
        cache_hashes = {x["path"]: (x["bytes"], x["sha256"]) for x in cache_files}
        for name in parser["cache_components_copied"]:
            path = require_file(run_dir, "chemistry/molecules/" + name + ".pkl")
            require((path.stat().st_size, sha256(path)) == cache_hashes[name + ".pkl"], "Archived input chemistry differs from cache inventory")
        tar_members = parser["original_tar_members_verified"]
        require({x["path"] for x in tar_members} == {x + ".pkl" for x in parser["cache_components_copied"]}, "Input molecules lack original tar-member verification")
        require(all((x["bytes"], x["sha256"]) == cache_hashes[x["path"]] for x in tar_members), "Input molecule tar hashes disagree with actual cache inventory")
        for generated in parser["generated_components"].values():
            require(sha256(require_file(run_dir, generated["path"])) == generated["sha256"], "Generated input chemistry changed")
        ligand_name = parser["ligand_component"]
        ligand_path = parser["generated_components"][ligand_name]["path"]
        drug = next(iter(Chem.SDMolSupplier(str(run_dir / ligand_path), removeHs=True)))
        require(drug is not None and drug.GetNumHeavyAtoms() == 15 and Chem.GetFormalCharge(drug) == -1, "Parsed drug chemistry is incomplete")
        require([c for _, c in Chem.FindMolChiralCenters(drug, includeUnassigned=True)] == ["S"], "Parsed drug stereochemistry differs")
        require(Chem.MolToSmiles(drug) == Chem.MolToSmiles(Chem.MolFromSmiles(inp["sequences"][1]["ligand"]["smiles"])), "Parsed drug graph differs from input")
        heme = next(iter(Chem.SDMolSupplier(str(require_file(run_dir, "chemistry/parsed-HEM.sdf")), removeHs=True)))
        require(heme is not None and heme.GetNumHeavyAtoms() == 43 and sum(a.GetAtomicNum() == 26 for a in heme.GetAtoms()) == 1, "Parsed HEM chemistry is incomplete")
        processed = npz_arrays(require_file(run_dir, RESULT / "processed/structures/input.npz"), ("atoms", "residues", "chains"))
        components = set(str(x) for x in processed["residues"]["name"])
        require(components == set(parser["processed_component_names"]), "Actual processed components differ from parser evidence")
        require(components <= set(parser["cache_components_copied"]) | set(parser["generated_components"]), "A processed chemistry is not archived")
        require_file(run_dir, RESULT / "processed/mols/input.pkl")  # hashed, never unpickled
        require_file(run_dir, RESULT / "processed/constraints/input.npz")
        processed_manifest = read(require_file(run_dir, RESULT / "processed/manifest.json"))
        require(len(processed_manifest["records"]) == 1 and processed_manifest["records"][0]["id"] == "input", "Unexpected processed target count")
        require_file(run_dir, RESULT / "processed/records/input.json")
        report["checks"].append("Actual parser/input chemistry and all processed component names are covered; returned pickles were not executed")

        msa_root = run_dir / RESULT / "msa"
        csv_path = require_file(run_dir, RESULT / "msa/input_0.csv" if profile == profiles.BASELINE else "msa/input_0.csv")
        with csv_path.open(encoding="utf-8") as stream:
            msa_rows = list(csv.DictReader(stream))
        require(len(msa_rows) >= 2, "Only a query sequence was returned; usable MSA evidence is still pending")
        aligned_query = re.sub(r"[a-z.\-]", "", msa_rows[0]["sequence"])
        require(aligned_query == sequence, "MSA query does not match the unchanged input protein")
        if profile == profiles.BASELINE:
            require(any(p.stat().st_size > 0 for p in msa_root.rglob("*.a3m")), "Original server A3M files are missing")
            require(any(p.stat().st_size > 0 for p in msa_root.rglob("out.tar.gz")), "Original server response archive is missing")
            msa = npz_arrays(require_file(run_dir, RESULT / "processed/msa/input_0.npz"), ("sequences", "residues"))
        else:
            frozen_msa = read(package / "baseline-msa.json")
            require(csv_path.stat().st_size == frozen_msa["csv"]["bytes"] and sha256(csv_path) == frozen_msa["csv"]["sha256"], "Guided input MSA differs from the archived first-run CSV")
            msa = npz_arrays(require_file(run_dir, RESULT / "processed/msa/input_0.npz"), ("sequences", "residues", "deletions"), exact_keys=True)
            actual_signatures = {name: profiles.array_signature(array) for name, array in msa.items()}
            require(actual_signatures == frozen_msa["processed_arrays"], "Processed guided MSA arrays differ from the actual first run")
            report["msa_comparison"] = {"source_run_id": frozen_msa["source_run_id"], "csv_sha256": frozen_msa["csv"]["sha256"],
                                        "processed_arrays_match": True, "processed_arrays": actual_signatures}
        require("sequences" in msa and len(msa["sequences"]) >= 2 and "residues" in msa and len(msa["residues"]) >= len(sequence), "Processed MSA arrays are incomplete")
        report["checks"].append("Raw server response/A3M, query-matched CSV and processed multi-sequence MSA retained" if profile == profiles.BASELINE else
                                "Archived first-run CSV retained; typed processed sequences/residues/deletions exactly match the baseline")

        summary = read(require_file(run_dir, PREDICTIONS / "confidence_input_model_0.json"))
        require(all(k in summary and finite_number(summary[k]) for k in CONFIDENCE_KEYS), "Confidence summary is missing or non-finite")
        chain_indices = {"0", "1", "2"}
        require(set(summary.get("chains_ptm", {})) == chain_indices and all(finite_number(x) for x in summary["chains_ptm"].values()), "Per-chain confidence must cover all three chains")
        require(set(summary.get("pair_chains_iptm", {})) == chain_indices and all(set(row) == chain_indices and all(finite_number(x) for x in row.values()) for row in summary["pair_chains_iptm"].values()), "Pair-chain confidence must cover all three chains")
        arrays = {}
        for key in ("plddt", "pae", "pde"):
            data = npz_arrays(require_file(run_dir, PREDICTIONS / f"{key}_input_model_0.npz"), (key,), exact_keys=True)
            require(set(data) == {key}, f"Unexpected {key} array keys")
            a = data[key]
            require(np.issubdtype(a.dtype, np.number) and np.isfinite(a).all() and (a >= 0).all(), f"Invalid {key} numerical values")
            arrays[key] = a
        n = len(arrays["plddt"])
        require(arrays["plddt"].ndim == 1 and n == 609 and arrays["pae"].shape == arrays["pde"].shape == (609, 609), "Confidence arrays must cover 551 protein plus 15 drug plus 43 HEM tokens")
        model = inspect_model(require_file(run_dir, PREDICTIONS / "input_model_0.cif"), sequence, processed)
        report["model_inventory"] = model
        report["confidence_token_count"] = n
        report["checks"].append("Original model atom identities/coordinates and confidence arrays are structurally complete")
        report.update(status="technical_complete_scientific_review_pending", technical_success=True)
    except IncompleteRun as exc:
        report.update(status="run_incomplete", issues=[str(exc)])
    except (EvidenceError, KeyError, ValueError, OSError, TypeError, IndexError, StopIteration, zipfile.BadZipFile) as exc:
        report.update(status="evidence_invalid", issues=[f"{type(exc).__name__}: {exc}"])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--profile", choices=profiles.PROFILES, default=profiles.BASELINE)
    args = parser.parse_args()
    result = validate(args.run_directory.resolve(), args.profile)
    rendered = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    print(rendered, end="")
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    raise SystemExit(0 if result["technical_success"] else 1 if result["status"] == "evidence_invalid" else 2)


if __name__ == "__main__":
    main()
