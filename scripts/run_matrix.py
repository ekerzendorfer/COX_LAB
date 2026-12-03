#!/usr/bin/env python3
"""Run one explicitly selected COX teaching combination on a Colab GPU.

Reuses the successful pilot's environment, assets and guided calculation.
Each invocation creates one fresh result. No MSA service, reference template,
affinity calculation or automatic retry is invoked by these notebooks.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import uuid

import matrix_profiles as matrix
import run_pilot_4ph9 as pilot

ROOT = Path(__file__).resolve().parents[1]


def preflight(workdir, system):
    spec = matrix.verify(system)
    report = pilot.preflight(workdir, pilot.profiles.GUIDED)
    report.update(profile=matrix.PROFILE, system=system,
                  protein_residues=spec["manifest"]["protein"]["residues"],
                  ligand=spec["manifest"]["ligand"]["name"],
                  msa="frozen_local_csv", automatic_retries=0)
    return report


def setup(workdir, system):
    report = preflight(workdir, system)
    print(json.dumps(report, indent=2, ensure_ascii=False), flush=True)
    if not report["setup_ready"]:
        return 2
    # Exact installation/weights/code checks already exercised by both pilots.
    code = pilot.setup(workdir, pilot.profiles.GUIDED)
    if code == 0:
        pilot.dump(workdir / ("setup-" + system + ".json"), {
            "schema": "cox-matrix-setup", "profile": matrix.PROFILE, "system": system,
            "input_manifest_sha256": matrix.MANIFEST_SHA256[system],
            "prepared_at": pilot.now(), "status": "prepared_not_run"})
    return code


def parser_check(cache, output, system):
    """Use the real pinned Boltz parser before prediction, not a surrogate."""
    import random
    import numpy as np
    import torch
    from rdkit import Chem
    from boltz.data import const
    from boltz.data.mol import load_canonicals, load_molecules
    from boltz.data.parse.yaml import parse_yaml
    from boltz.data.parse.csv import parse_csv

    spec = matrix.verify(system)
    declared = spec["manifest"]
    seed = pilot.load(pilot.profiles.GUIDED_PACKAGE / "run-plan.json")["parameters"]["seed"]
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    run_dir = output.parent
    matrix.require(pilot.sha256(run_dir / "input.yaml") == declared["input_sha256"], "Laufeingabe wurde verändert.")
    canonical = set(const.canonical_tokens) | {"HEM"}
    verified = pilot.verify_molecule_members(cache / "mols.tar", cache / "mols", canonical)
    target = parse_yaml(run_dir / "input.yaml", load_canonicals(cache / "mols"), cache / "mols", boltz2=True)
    chains = {str(c["name"]): c for c in target.structure.chains}
    sequence = spec["input"]["sequences"][0]["protein"]["sequence"]
    matrix.require(set(chains) == {"A", "L", "H"}
                   and int(chains["A"]["res_num"]) == len(sequence)
                   and target.sequences[int(chains["A"]["entity_id"])] == sequence,
                   "Der Parser erhält die geplante Proteinsequenz nicht.")
    ligand_name = str(target.structure.residues[int(chains["L"]["res_idx"])]["name"])
    drug = Chem.RemoveHs(target.extra_mols[ligand_name])
    expected = Chem.MolFromSmiles(declared["ligand"]["smiles"])
    cip = sorted(c for _, c in Chem.FindMolChiralCenters(drug, includeUnassigned=True))
    matrix.require(expected is not None and Chem.MolToSmiles(drug) == Chem.MolToSmiles(expected)
                   and drug.GetNumHeavyAtoms() == declared["ligand"]["heavy_atoms"]
                   and Chem.GetFormalCharge(drug) == declared["ligand"]["formal_charge"]
                   and cip == declared["ligand"]["expected_cip"],
                   "Der Parser hat Identität, Ladung oder Stereochemie des Wirkstoffs verändert.")
    heme = load_molecules(cache / "mols", ["HEM"])["HEM"]
    matrix.require(heme.GetNumHeavyAtoms() == 43 and sum(a.GetAtomicNum() == 26 for a in heme.GetAtoms()) == 1,
                   "Die festgelegte Häm-Komponente stimmt nicht.")
    chemistry = run_dir / "chemistry"
    molecules = chemistry / "molecules"
    molecules.mkdir(parents=True, exist_ok=False)
    for name in sorted(canonical):
        shutil.copyfile(cache / "mols" / f"{name}.pkl", molecules / f"{name}.pkl")
    generated = {}
    for name, molecule in target.extra_mols.items():
        sdf = chemistry / f"parsed-{name}.sdf"
        with Chem.SDWriter(str(sdf)) as writer:
            writer.write(Chem.RemoveHs(molecule))
        generated[name] = {"path": sdf.relative_to(run_dir).as_posix(), "sha256": pilot.sha256(sdf)}
    with Chem.SDWriter(str(chemistry / "parsed-HEM.sdf")) as writer:
        writer.write(Chem.RemoveHs(heme))
    components = sorted(set(str(r["name"]) for r in target.structure.residues))
    matrix.require(set(components) <= canonical | set(generated), "Nicht archivierte Eingabechemie.")
    # Pinned CLI default is 8192 processed sequences. Compare actual tensors
    # after inference with this independently prepared pre-inference evidence.
    msa = parse_csv(run_dir / "msa/input_0.csv", max_seqs=8192)
    msa.dump(run_dir / "input-msa.npz")
    with np.load(run_dir / "input-msa.npz", allow_pickle=False) as archive:
        signatures = {name: pilot.profiles.array_signature(archive[name])
                      for name in ("sequences", "residues", "deletions")}
    pilot.dump(output, {
        "status": "parsed_not_predicted", "system": system,
        "input_sha256": declared["input_sha256"], "input_manifest_sha256": spec["manifest_sha256"],
        "protein_residues": len(sequence), "chains": sorted(chains), "ligand_component": ligand_name,
        "drug": {"canonical_smiles": Chem.MolToSmiles(drug), "cip": cip,
                 "formal_charge": Chem.GetFormalCharge(drug), "heavy_atoms": drug.GetNumHeavyAtoms()},
        "heme": {"heavy_atoms": 43, "cache_formal_charge": Chem.GetFormalCharge(heme), "iron_oxidation_state": None},
        "processed_component_names": components, "cache_components_copied": sorted(canonical),
        "original_tar_members_verified": verified, "generated_components": generated,
        "chemistry_files": pilot.inventory(chemistry), "processed_msa_arrays": signatures,
        "msa_csv_sha256": pilot.sha256(run_dir / "msa/input_0.csv"),
        "note": "Parser conformers are input evidence, never predictions or reference poses."})


def finalize_evidence(run_dir, record, python, system):
    manifest_path = run_dir / "run-manifest.json"
    validation_path = run_dir / "validation.json"

    def validate(preserved=None):
        files = {f["path"]: f for f in pilot.inventory(run_dir)
                 if f["path"] not in {"run-manifest.json", "validation.json"}}
        if preserved is not None:
            # Never rehash an altered prediction as if it were the original.
            files.update({f["path"]: f for f in preserved})
        record["files"] = [files[name] for name in sorted(files)]
        pilot.dump(manifest_path, record)
        result = subprocess.run([str(x) for x in [python, ROOT / "scripts/validate_matrix_run.py", run_dir,
                                "--system", system, "--output", validation_path]],
                                env=pilot.clean_environment(), check=False)
        record["technical_success"] = bool(result.returncode == 0 and validation_path.is_file()
                                           and pilot.load(validation_path).get("technical_success") is True)
        return result.returncode

    code = validate()
    originals = list(record["files"])
    pose_path = run_dir / "pose-check.json"
    pose_code = None
    if record["technical_success"]:
        try:
            pose_code = pilot.logged_command([python, ROOT / "scripts/check_matrix_pose.py", run_dir,
                                              "--system", system, "--output", pose_path], run_dir / "logs/pose-check.log")
            pose = pilot.load(pose_path)
            matrix.require(pose.get("status") in {"passed", "blocked", "error"}
                           and pose_code == {"passed": 0, "blocked": 2, "error": 1}[pose["status"]]
                           and (pose.get("basic_pose_checks_passed") is True) == (pose["status"] == "passed"),
                           "Prüfstatus und Exitcode der Molekülprüfung widersprechen sich.")
        except (Exception, KeyboardInterrupt) as exc:
            pose = {"schema": "cox-matrix-pose-check", "schema_version": "0.5a", "system": system,
                    "status": "error", "basic_pose_checks_passed": False,
                    "issues": [f"{type(exc).__name__}: {exc}"], "scientific_review": "pending",
                    "result_ready": False, "app_import_ready": False,
                    "summary_de": "Technische Rückgabe vorhanden; die Molekülprüfung konnte nicht abgeschlossen werden."}
            pose_code = 1
            pilot.dump(pose_path, pose)
    else:
        pose = {"schema": "cox-matrix-pose-check", "schema_version": "0.5a", "system": system,
                "status": "skipped", "basic_pose_checks_passed": False, "scientific_review": "pending",
                "result_ready": False, "app_import_ready": False,
                "issues": ["Technical evidence incomplete or invalid"],
                "summary_de": "Die Molekülprüfung benötigt eine technisch vollständige Rückgabe."}
        pilot.dump(pose_path, pose)
    record.update(pose_check_status=pose["status"], basic_pose_checks_passed=pose.get("basic_pose_checks_passed") is True,
                  pose_checker_exit_code=pose_code)
    code = validate(originals)
    pilot.dump(manifest_path, record)
    return {"validator_exit_code": code, "pose_check": str(pose_path), "pose_checker_exit_code": pose_code,
            "pose_check_status": pose["status"], "basic_pose_checks_passed": record["basic_pose_checks_passed"]}


def run(workdir, source_commit, system):
    receipt = workdir / ("last-run-" + system + ".json")
    receipt.unlink(missing_ok=True)
    report = preflight(workdir, system)
    if not report["setup_ready"]:
        print(json.dumps(report, indent=2, ensure_ascii=False), flush=True)
        return 2
    matrix.require(re.fullmatch(r"[0-9a-f]{40}", source_commit or "") is not None
                   and source_commit != "0" * 40, "Ein veröffentlichter fester COX-Quellstand ist erforderlich.")
    setup_path = workdir / ("setup-" + system + ".json")
    matrix.require(setup_path.is_file(), "Bitte zuerst Schritt 4 für diese Kombination ausführen.")
    setup_record = pilot.load(setup_path)
    matrix.require(setup_record.get("system") == system and setup_record.get("profile") == matrix.PROFILE
                   and setup_record.get("input_manifest_sha256") == matrix.MANIFEST_SHA256[system],
                   "Die Vorbereitung gehört nicht zu diesem Eingabepaket.")
    cache = workdir / "cache"
    for name in pilot.ASSETS:
        pilot.download_asset(name, cache / name)
    pilot.extract_molecules(cache / "mols.tar", cache)
    python = workdir / "environment/bin/python"
    identifier = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:8]
    run_dir = workdir / "runs" / (system + "-" + identifier)
    run_dir.mkdir(parents=True, exist_ok=False)
    spec = matrix.stage_inputs(run_dir, system)
    shutil.copyfile(cache / "molecules-inventory.json", run_dir / "molecules-inventory.json")
    argv = matrix.command_argv(workdir / "environment/bin/boltz", cache)
    record = {
        "schema": "cox-matrix-run", "schema_version": "0.5a", "profile": matrix.PROFILE,
        "system": system, "run_id": identifier, "phase": "preparing", "started_at": pilot.now(),
        "finished_at": None, "exit_code": None, "cox_source_commit": source_commit,
        "boltz_commit": pilot.BOLTZ_COMMIT, "weights_revision": pilot.WEIGHTS_REVISION,
        "input_sha256": spec["manifest"]["input_sha256"], "input_manifest_sha256": spec["manifest_sha256"],
        "command_argv": argv, "working_directory": str(run_dir), "scientific_review": "pending",
        "technical_success": False, "result_ready": False, "app_import_ready": False,
        "effective_parameters": pilot.load(pilot.profiles.GUIDED_PACKAGE / "run-plan.json")["parameters"],
        "assets": [{"name": n, "url": pilot.asset_url(n), **v, "included_in_return": False}
                   for n, v in pilot.ASSETS.items()], "files": []}
    pilot.dump(run_dir / "run-manifest.json", record)
    try:
        pilot.checked_command([python, __file__, "_input", "--system", system], run_dir / "logs/input-check.log")
        pilot.checked_command([python, ROOT / "scripts/run_pilot_4ph9.py", "_runtime", "--profile", pilot.profiles.GUIDED,
                               "--output", run_dir / "runtime.json"], run_dir / "logs/runtime.log")
        pilot.checked_command([python, "-m", "pip", "freeze", "--all"], run_dir / "logs/packages.txt")
        pilot.checked_command([python, __file__, "_parser", "--system", system, "--cache", cache,
                               "--output", run_dir / "parser-check.json"], run_dir / "logs/parser.log", cwd=run_dir)
        record["phase"] = "running"
        pilot.dump(run_dir / "run-manifest.json", record)
        record["exit_code"] = pilot.logged_command(argv, run_dir / "logs/boltz.log", cwd=run_dir)
        record["phase"] = "finished" if record["exit_code"] == 0 else "failed"
    except (Exception, KeyboardInterrupt) as exc:
        record.update(phase="failed", error=f"{type(exc).__name__}: {exc}")
        print(record["error"], file=sys.stderr, flush=True)
    finally:
        record["finished_at"] = pilot.now()
        checks = finalize_evidence(run_dir, record, python, system)
        archive = pilot.make_bundle(run_dir, workdir / "returns" / f"COX_Matrix_{system}_{identifier}.zip")
        result = {"profile": matrix.PROFILE, "system": system, "run_directory": str(run_dir),
                  "manifest": str(run_dir / "run-manifest.json"), "validation": str(run_dir / "validation.json"),
                  "technical_success": record["technical_success"], "scientific_review": "pending",
                  "result_ready": False, "app_import_ready": False, "archive": archive, **checks}
        pilot.dump(receipt, result)
        print(json.dumps(result, indent=2, ensure_ascii=False), flush=True)
    return 0 if record["technical_success"] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["preflight", "setup", "run", "_parser", "_input"])
    parser.add_argument("--system", choices=matrix.SYSTEMS, required=True)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--source-commit")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "_input":
            spec = matrix.verify(args.system)
            print(json.dumps({"system": args.system, "status": "frozen_input_verified",
                              "input_sha256": spec["manifest"]["input_sha256"]}, indent=2))
            code = 0
        elif args.action == "_parser":
            if args.cache is None or args.output is None:
                parser.error("_parser requires --cache and --output")
            parser_check(args.cache.resolve(), args.output.resolve(), args.system)
            code = 0
        else:
            if args.workdir is None:
                parser.error("this action requires --workdir")
            workdir = args.workdir.resolve()
            if args.action == "preflight":
                report = preflight(workdir, args.system)
                print(json.dumps(report, indent=2, ensure_ascii=False))
                code = 0 if report["setup_ready"] else 2
            elif args.action == "setup":
                code = setup(workdir, args.system)
            else:
                code = run(workdir, args.source_commit, args.system)
    except (Exception, KeyboardInterrupt) as exc:
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        code = 1
    raise SystemExit(code)


if __name__ == "__main__":
    main()
