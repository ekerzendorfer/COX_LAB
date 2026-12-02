#!/usr/bin/env python3
"""Run the frozen COX pilot in an isolated Linux GPU environment.

Host commands use the standard library. Only explicit setup/run actions install
or calculate. The return archive excludes model weights and the full CCD cache.
No account, paid resource or external storage is provisioned by this program.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.request
import uuid
import venv
import zipfile


ROOT = Path(__file__).resolve().parents[1]
_profile_spec = importlib.util.spec_from_file_location("cox_pilot_profiles", Path(__file__).with_name("pilot_profiles.py"))
profiles = importlib.util.module_from_spec(_profile_spec)
_profile_spec.loader.exec_module(profiles)
PACKAGE = ROOT / "data/pilots/4ph9-boltz2/v0.4a"
BOLTZ_COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
WEIGHTS_REVISION = "6fdef46d763fee7fbb83ca5501ccceff43b85607"
INPUT_SHA256 = "3d6ea566747b74b121fb3cb8fbf6d32e982023f85215d8c89b2a80db2cc0ceaa"
GIB = 1024 ** 3
MAX_BUNDLE_BYTES = 200 * 1024 ** 2
ASSETS = {
    "boltz2_conf.ckpt": {"bytes": 2286561469, "sha256": "090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1"},
    "boltz2_aff.ckpt": {"bytes": 2062139170, "sha256": "dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e"},
    "mols.tar": {"bytes": 1855662080, "sha256": "39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7"},
}
SOURCE_HASHES = {
    "main.py": "b5ded4dac1552af2e079c335d56e64ea580b4d5ca0202a9542385ce3e318c3b3",
    "data/parse/schema.py": "c0dae4c89c4c4a22175a433b5a0c68860329d2a292c76224328bdde19b73b743",
    "data/write/writer.py": "65b7fd13f6fdd0d06c0f241a9b717529cf1bbe5e2d5fb70e1aa068400ac2f815",
    "data/write/mmcif.py": "ebf4c5773903bb4f5dbe8121ece2def65855c7f5947157586cca74d26ec3337c",
}


def now():
    return datetime.now(timezone.utc).isoformat()


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def inventory(directory):
    records = []
    for path in sorted(directory.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Symlink is not an archived original file: {path}")
        if path.is_file():
            records.append({"path": path.relative_to(directory).as_posix(), "bytes": path.stat().st_size, "sha256": sha256(path)})
    return records


def asset_url(name):
    return f"https://huggingface.co/boltz-community/boltz-2/resolve/{WEIGHTS_REVISION}/{name}"


def preflight(workdir, profile=profiles.BASELINE):
    # Check the small frozen profile before installing or downloading anything.
    profiles.verify(profile)
    existing = workdir
    while not existing.exists():
        existing = existing.parent
    gpu = shutil.which("nvidia-smi")
    gpu_result = None
    if gpu:
        result = subprocess.run([gpu, "--query-gpu=index,name,memory.total,driver_version", "--format=csv,noheader"], capture_output=True, text=True, timeout=20)
        gpu_result = {"exit_code": result.returncode, "devices": result.stdout.strip().splitlines()}
    reasons = []
    if not (3, 10) <= sys.version_info[:2] < (3, 13):
        reasons.append("Boltz 2.2.1 requires Python 3.10–3.12. Select a compatible runtime; the notebook does not replace the host Python.")
    if sys.platform != "linux":
        reasons.append("This runner targets a Linux CUDA environment, including a Colab GPU runtime.")
    if not gpu_result or gpu_result["exit_code"] or not gpu_result["devices"]:
        reasons.append("No usable NVIDIA GPU found. In Colab select Runtime > Change runtime type > GPU, then rerun the preflight. Availability is not guaranteed.")
    free = shutil.disk_usage(existing).free
    if free < 25 * GIB:
        reasons.append("Less than 25 GiB free disk space. This is the preparation reserve for weights, extracted molecules and a separate environment, not a guarantee of inference memory needs.")
    return {"checked_at": now(), "profile": profile, "python": sys.version.split()[0], "gpu": gpu_result, "free_disk_bytes": free,
            "setup_ready": not reasons, "status": "not_run", "model_download_bytes": sum(x["bytes"] for x in ASSETS.values()),
            "return_archive_limit_bytes": MAX_BUNDLE_BYTES, "blockers": reasons}


def clean_environment():
    env = os.environ.copy()
    # Do not silently use credentials from a surrounding notebook environment.
    for key in ("MSA_API_KEY_VALUE", "MSA_API_KEY_HEADER", "MSA_SERVER_USERNAME", "MSA_SERVER_PASSWORD", "BOLTZ_MSA_USERNAME", "BOLTZ_MSA_PASSWORD"):
        env.pop(key, None)
    env["PYTHONUNBUFFERED"] = "1"
    env["WANDB_MODE"] = "disabled"
    return env


def logged_command(argv, log, cwd=None):
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as output:
        output.write("ARGV " + json.dumps([str(x) for x in argv]) + "\n")
        output.flush()
        process = subprocess.Popen([str(x) for x in argv], cwd=cwd, env=clean_environment(),
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", bufsize=1)
        try:
            for line in process.stdout:
                output.write(line)
                output.flush()
                print(line, end="", flush=True)
            return process.wait()
        except BaseException:
            process.terminate()
            try:
                process.wait(timeout=15)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            raise


def checked_command(argv, log, cwd=None):
    code = logged_command(argv, log, cwd)
    if code:
        raise RuntimeError(f"Command failed with exit {code}; preserved log: {log}")


def download_asset(name, destination, specification=None, url=None):
    expected = specification or ASSETS[name]
    if destination.exists():
        if destination.is_symlink() or destination.stat().st_size != expected["bytes"] or sha256(destination) != expected["sha256"]:
            raise ValueError(f"Existing asset has the wrong identity: {destination}. It is not overwritten.")
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(destination.name + ".part")
    if partial.is_symlink():
        raise ValueError("Download staging path must not be a symlink")
    received = 0
    digest = hashlib.sha256()
    try:
        with urllib.request.urlopen(url or asset_url(name), timeout=120) as response, partial.open("wb") as stream:
            for block in iter(lambda: response.read(1024 * 1024), b""):
                received += len(block)
                if received > expected["bytes"]:
                    raise ValueError(f"Remote file exceeds its pinned size: {name}")
                stream.write(block)
                digest.update(block)
        if received != expected["bytes"] or digest.hexdigest() != expected["sha256"]:
            raise ValueError(f"Downloaded asset does not match the pinned LFS identity: {name}")
        partial.replace(destination)
    finally:
        if partial.exists():
            partial.unlink()


def extract_molecules(archive, cache):
    """Only regular mols/* files; no links, absolute paths or parent escapes."""
    final = cache / "mols"
    marker = cache / "molecules-inventory.json"
    if final.exists():
        if not marker.is_file() or load(marker).get("archive_sha256") != sha256(archive) or load(marker).get("files") != inventory(final):
            raise ValueError("Existing extracted cache lacks a matching complete inventory; use a fresh work directory.")
        return
    staging = cache / "molecules-extract"
    if staging.exists():
        raise ValueError("Partial extraction exists; use a fresh work directory or inspect the partial cache first.")
    with tarfile.open(archive, "r") as tar:
        members = tar.getmembers()
        for member in members:
            p = PurePosixPath(member.name)
            if p.is_absolute() or ".." in p.parts or not p.parts or p.parts[0] != "mols" or not (member.isdir() or member.isfile()):
                raise ValueError(f"Unexpected molecule archive member: {member.name}")
        if sum(m.size for m in members) > 5 * GIB:
            raise ValueError("Unexpected extracted molecule size")
        staging.mkdir()
        for member in members:
            target = staging / member.name
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, target.open("xb") as out:
                    shutil.copyfileobj(src, out)
    (staging / "mols").replace(final)
    staging.rmdir()
    dump(marker, {"archive_sha256": sha256(archive), "files": inventory(final)})


def verify_molecule_members(archive, mol_dir, names):
    """Bind every loaded canonical/cofactor to original verified tar bytes."""
    checked = []
    with tarfile.open(archive, "r") as tar:
        members = {PurePosixPath(m.name).as_posix(): m for m in tar.getmembers()}
        for name in sorted(names):
            member = members[f"mols/{name}.pkl"]
            if not member.isfile():
                raise ValueError(f"Not a regular molecule archive member: {name}")
            digest = hashlib.sha256()
            with tar.extractfile(member) as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(block)
            path = mol_dir / f"{name}.pkl"
            if path.is_symlink() or path.stat().st_size != member.size or sha256(path) != digest.hexdigest():
                raise ValueError(f"Actual input molecule differs from the original pinned tar: {name}")
            checked.append({"path": f"{name}.pkl", "bytes": member.size, "sha256": digest.hexdigest()})
    return checked


def inspect_runtime(output, profile=profiles.BASELINE):
    import torch
    import boltz
    dist = importlib.metadata.distribution("boltz")
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    code_dir = Path(next(iter(boltz.__path__)))
    expected_sources = profiles.expected_sources(SOURCE_HASHES, profile)
    source_hashes = {name: sha256(code_dir / name) for name in expected_sources}
    data = {"python": sys.version.split()[0], "boltz_version": dist.version,
            "boltz_commit": direct.get("vcs_info", {}).get("commit_id"), "boltz_direct_url": direct,
            "source_hashes": source_hashes, "torch_version": torch.__version__, "cuda_version": torch.version.cuda,
            "cuda_available": torch.cuda.is_available(), "devices": [],
            "packages": {d.metadata["Name"]: d.version for d in importlib.metadata.distributions() if d.metadata["Name"]}}
    if data["cuda_available"]:
        data["bf16_supported"] = bool(torch.cuda.is_bf16_supported())
        data["devices"] = [{"name": torch.cuda.get_device_name(i), "total_memory": torch.cuda.get_device_properties(i).total_memory,
                            "capability": list(torch.cuda.get_device_capability(i))} for i in range(torch.cuda.device_count())]
    dump(output, data)
    if data["boltz_commit"] != BOLTZ_COMMIT or data["boltz_version"] != "2.2.1" or source_hashes != expected_sources or not data["cuda_available"] or not data.get("bf16_supported", False):
        raise ValueError("Installed code or CUDA/BF16 runtime does not support the pinned calculation; see runtime.json. No precision change is made.")


def setup(workdir, profile=profiles.BASELINE):
    report = preflight(workdir, profile)
    print(json.dumps(report, indent=2, ensure_ascii=False), flush=True)
    if not report["setup_ready"]:
        return 2
    workdir.mkdir(parents=True, exist_ok=True)
    environment = workdir / "environment"
    python = environment / "bin/python"
    if not environment.exists():
        venv.EnvBuilder(with_pip=True, system_site_packages=False).create(environment)
        checked_command([python, "-m", "pip", "install", "--no-cache-dir", "--disable-pip-version-check",
                         f"boltz[cuda] @ git+https://github.com/jwohlwend/boltz@{BOLTZ_COMMIT}"], workdir / "setup-logs/install.log")
    elif not python.is_file():
        raise ValueError("Existing environment is incomplete; choose a fresh work directory.")
    checked_command([python, "-m", "pip", "check"], workdir / "setup-logs/pip-check.log")
    checked_command([python, __file__, "_runtime", "--profile", profile, "--output", workdir / "runtime.json"], workdir / "setup-logs/runtime.log")
    checked_command([python, ROOT / "scripts/validate_pilot_4ph9.py"], workdir / "setup-logs/input-validation.log")
    cache = workdir / "cache"
    for name in ASSETS:
        print(f"Checking/downloading {name}: {ASSETS[name]['bytes'] / 1e9:.2f} GB", flush=True)
        download_asset(name, cache / name)
    extract_molecules(cache / "mols.tar", cache)
    dump(workdir / "setup.json", {"status": "prepared_not_run", "profile": profile, "prepared_at": now(), "boltz_commit": BOLTZ_COMMIT,
                                  "weights_revision": WEIGHTS_REVISION, "assets": [{"name": n, "url": asset_url(n), **v} for n, v in ASSETS.items()]})
    print("Preparation complete. No structure prediction has run. Execute the run cell next.")
    return 0


def parser_check(cache, output, profile=profiles.BASELINE):
    """Real pinned parser + real pinned molecules, only in the prepared venv."""
    import random
    import numpy as np
    import torch
    from rdkit import Chem
    from boltz.data import const
    from boltz.data.mol import load_canonicals, load_molecules
    from boltz.data.parse.yaml import parse_yaml
    seed = load(profiles.verify(profile)["package"] / "run-plan.json")["parameters"]["seed"]
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    run_dir = output.parent
    canonical = set(const.canonical_tokens) | {"HEM"}
    verified_members = verify_molecule_members(cache / "mols.tar", cache / "mols", canonical)
    target = parse_yaml(run_dir / "input.yaml", load_canonicals(cache / "mols"), cache / "mols", boltz2=True)
    inp = load(run_dir / "input.yaml")
    chain = {str(c["name"]): c for c in target.structure.chains}
    if set(chain) != {"A", "L", "H"} or int(chain["A"]["res_num"]) != 551 or target.sequences[int(chain["A"]["entity_id"])] != inp["sequences"][0]["protein"]["sequence"]:
        raise ValueError("Real parser did not preserve the planned protein system")
    ligand_name = str(target.structure.residues[int(chain["L"]["res_idx"])]["name"])
    drug = target.extra_mols[ligand_name]
    if drug.GetNumHeavyAtoms() != 15 or Chem.GetFormalCharge(drug) != -1 or [c for _, c in Chem.FindMolChiralCenters(drug, includeUnassigned=True)] != ["S"]:
        raise ValueError("Real parser altered planned drug identity, charge or S configuration")
    if Chem.MolToSmiles(Chem.RemoveHs(drug)) != Chem.MolToSmiles(Chem.MolFromSmiles(inp["sequences"][1]["ligand"]["smiles"])):
        raise ValueError("Real parser altered the drug molecular graph")
    heme = load_molecules(cache / "mols", ["HEM"])["HEM"]
    if heme.GetNumHeavyAtoms() != 43 or sum(a.GetAtomicNum() == 26 for a in heme.GetAtoms()) != 1:
        raise ValueError("Unexpected HEM chemistry in the pinned molecule cache")
    chemistry = run_dir / "chemistry"
    chemistry.mkdir()
    molecules = chemistry / "molecules"
    molecules.mkdir()
    for name in sorted(canonical):
        shutil.copyfile(cache / "mols" / f"{name}.pkl", molecules / f"{name}.pkl")
    generated = {}
    for name, molecule in target.extra_mols.items():
        sdf = chemistry / f"parsed-{name}.sdf"
        with Chem.SDWriter(str(sdf)) as writer:
            writer.write(Chem.RemoveHs(molecule))
        generated[name] = {"path": sdf.relative_to(run_dir).as_posix(), "sha256": sha256(sdf)}
    with Chem.SDWriter(str(chemistry / "parsed-HEM.sdf")) as writer:
        writer.write(Chem.RemoveHs(heme))
    component_names = sorted(set(str(r["name"]) for r in target.structure.residues))
    if not set(component_names) <= canonical | set(generated):
        raise ValueError("A processed input chemistry is not covered by the archive")
    dump(output, {"status": "parsed_not_predicted", "input_sha256": sha256(run_dir / "input.yaml"),
                  "protein_residues": 551, "chains": sorted(chain), "ligand_component": ligand_name,
                  "drug": {"cip": "S", "formal_charge": -1, "heavy_atoms": 15},
                  "heme": {"heavy_atoms": 43, "cache_formal_charge": Chem.GetFormalCharge(heme), "iron_oxidation_state": None},
                  "processed_component_names": component_names, "cache_components_copied": sorted(canonical),
                  "original_tar_members_verified": verified_members,
                  "generated_components": generated, "chemistry_files": inventory(chemistry),
                  "note": "These conformers and SDFs are parser/input evidence, not predicted structures."})


def command_argv(executable, cache, profile=profiles.BASELINE):
    spec = profiles.verify(profile)
    plan = load(spec["package"] / "run-plan.json")
    if sha256(spec["package"] / "input.yaml") != spec["input_sha256"] or plan["software"]["commit"] != BOLTZ_COMMIT:
        raise ValueError("Frozen pilot input or run plan changed")
    argv = list(plan["command_argv"])
    argv[0] = str(executable)
    argv[argv.index("--cache") + 1] = str(cache.resolve())
    argv += ["--checkpoint", str((cache / "boltz2_conf.ckpt").resolve())]
    return argv


def make_bundle(run_dir, destination, limit=MAX_BUNDLE_BYTES):
    files = inventory(run_dir)
    if any(Path(f["path"]).suffix == ".ckpt" or f["path"].startswith(("cache/", "environment/")) for f in files):
        raise ValueError("Weights or a full environment/cache must not enter the return archive")
    total = sum(f["bytes"] for f in files)
    if total > limit:
        return {"created": False, "reason": "Return data exceed the explicit size limit; no large ZIP was created.", "bytes_before_compression": total, "limit_bytes": limit}
    destination.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(destination, "x", compression=zipfile.ZIP_DEFLATED) as archive:
        for record in files:
            archive.write(run_dir / record["path"], record["path"])
    if destination.stat().st_size > limit:
        destination.unlink()
        return {"created": False, "reason": "Compressed ZIP exceeded the size limit.", "limit_bytes": limit}
    return {"created": True, "path": str(destination), "bytes": destination.stat().st_size, "sha256": sha256(destination), "contains_model_weights": False}


def finalize_evidence(run_dir, record, python, profile=profiles.BASELINE):
    """Keep chemistry screening separate and hash its outputs before archiving."""
    manifest = run_dir / "run-manifest.json"
    validation_path = run_dir / "validation.json"

    def validate_current_inventory(preserved_files=None):
        files = {f["path"]: f for f in inventory(run_dir) if f["path"] not in {"run-manifest.json", "validation.json"}}
        # A checker may add its report/log, but must never redefine the identity
        # of inference evidence which passed the first technical validation.
        if preserved_files is not None:
            files.update({f["path"]: f for f in preserved_files})
        record["files"] = [files[name] for name in sorted(files)]
        dump(manifest, record)
        command = [python, ROOT / "scripts/validate_pilot_run.py", run_dir,
                   "--profile", profile, "--output", validation_path]
        completed = subprocess.run([str(x) for x in command], env=clean_environment(), check=False)
        record["technical_success"] = bool(completed.returncode == 0 and validation_path.is_file()
                                           and load(validation_path).get("technical_success") is True)
        return completed.returncode

    validator_exit_code = validate_current_inventory()
    details = {"validator_exit_code": validator_exit_code}
    if profile == profiles.GUIDED:
        original_files = list(record["files"])
        pose_path = run_dir / "pose-check.json"
        pose_exit_code = None
        if record["technical_success"]:
            try:
                pose_exit_code = logged_command(
                    [python, ROOT / "scripts/check_pilot_pose.py", run_dir, "--output", pose_path],
                    run_dir / "logs/pose-check.log")
                if not pose_path.is_file():
                    raise ValueError("Pose checker produced no JSON report")
                pose = load(pose_path)
                if pose.get("status") not in {"passed", "blocked", "error"}:
                    raise ValueError("Pose checker returned an unrecognized status")
                expected_exit = {"passed": 0, "blocked": 2, "error": 1}[pose["status"]]
                if pose_exit_code != expected_exit or (pose.get("basic_pose_checks_passed") is True) != (pose["status"] == "passed"):
                    raise ValueError("Pose checker status and exit code disagree")
            except (Exception, KeyboardInterrupt) as exc:
                pose = {"schema": "cox-pilot-pose-check", "schema_version": "0.4c", "status": "error", "basic_pose_checks_passed": False,
                        "issues": [f"{type(exc).__name__}: {exc}"], "scientific_review": "pending",
                        "result_ready": False, "app_import_ready": False,
                        "summary_de": "Die technische Rückgabe liegt vor; die chemische Kurzprüfung konnte nicht abgeschlossen werden."}
                pose_exit_code = 1
                dump(pose_path, pose)
        else:
            pose = {"schema": "cox-pilot-pose-check", "schema_version": "0.4c", "status": "skipped", "basic_pose_checks_passed": False,
                    "issues": ["Technical evidence is incomplete or invalid; coordinate screening was not run."],
                    "scientific_review": "pending", "result_ready": False, "app_import_ready": False,
                    "summary_de": "Die chemische Kurzprüfung wartet auf eine technisch vollständige Rückgabe."}
            dump(pose_path, pose)
        record.update(pose_check_status=pose["status"], basic_pose_checks_passed=pose.get("basic_pose_checks_passed") is True,
                      pose_checker_exit_code=pose_exit_code)
        # The report/log now exist. Bind both into the complete inventory and
        # validate again; validation.json and the manifest never hash themselves.
        validator_exit_code = validate_current_inventory(original_files)
        details.update(validator_exit_code=validator_exit_code, pose_check=str(pose_path),
                       pose_check_status=pose["status"], basic_pose_checks_passed=record["basic_pose_checks_passed"],
                       pose_checker_exit_code=pose_exit_code)
    dump(manifest, record)
    return details


def run(workdir, source_commit, profile=profiles.BASELINE):
    # Invalidate only the convenience pointer, never a previous run/archive.
    # An early failure must not make the notebook offer an older run as new.
    (workdir / "last-run.json").unlink(missing_ok=True)
    report = preflight(workdir, profile)
    if not report["setup_ready"]:
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 2
    if not re.fullmatch(r"[0-9a-f]{40}", source_commit or ""):
        raise ValueError("Pass the published 40-character COX source commit with --source-commit")
    if not (workdir / "setup.json").is_file():
        raise ValueError("Run setup first; no prepared environment/cache found")
    cache = workdir / "cache"
    # Recheck immutable assets before unpickling molecules or loading weights.
    for name in ASSETS:
        download_asset(name, cache / name)
    extract_molecules(cache / "mols.tar", cache)
    python = workdir / "environment/bin/python"
    identifier = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:8]
    run_dir = workdir / "runs" / identifier
    run_dir.mkdir(parents=True, exist_ok=False)
    spec = profiles.stage_inputs(run_dir, profile)
    shutil.copyfile(cache / "molecules-inventory.json", run_dir / "molecules-inventory.json")
    argv = command_argv(workdir / "environment/bin/boltz", cache, profile)
    record = {"schema": "cox-boltz-run", "schema_version": spec["schema_version"], "profile": profile, "run_id": identifier,
              "phase": "preparing", "started_at": now(), "finished_at": None, "exit_code": None,
              "cox_source_commit": source_commit, "boltz_commit": BOLTZ_COMMIT, "weights_revision": WEIGHTS_REVISION,
              "input_sha256": spec["input_sha256"], "command_argv": argv, "working_directory": str(run_dir),
              "scientific_review": "pending", "result_ready": False, "app_import_ready": False, "technical_success": False,
              "assets": [{"name": n, "url": asset_url(n), **v, "included_in_return": False} for n, v in ASSETS.items()],
              "asset_retention": "Original assets remain in the execution workdir/cache. The return contains identity/inventory and all input-used molecule files, not a permanent full model archive.",
              "files": []}
    if profile == profiles.GUIDED:
        guided = load(spec["package"] / "profile.json")
        record.update(baseline_run_id=guided["baseline_run_id"], baseline_input_sha256=guided["baseline_input_sha256"],
                      profile_sha256=profiles.GUIDED_PROFILE_SHA256,
                      effective_parameters=load(spec["package"] / "run-plan.json")["parameters"])
    manifest = run_dir / "run-manifest.json"
    dump(manifest, record)
    error = None
    try:
        checked_command([python, ROOT / "scripts/validate_pilot_4ph9.py"], run_dir / "logs/input-check.log")
        checked_command([python, __file__, "_runtime", "--profile", profile, "--output", run_dir / "runtime.json"], run_dir / "logs/runtime.log")
        checked_command([python, "-m", "pip", "freeze", "--all"], run_dir / "logs/packages.txt")
        checked_command([python, __file__, "_parser", "--profile", profile, "--cache", cache, "--output", run_dir / "parser-check.json"], run_dir / "logs/parser.log", cwd=run_dir)
        record["phase"] = "running"
        dump(manifest, record)
        record["exit_code"] = logged_command(argv, run_dir / "logs/boltz.log", cwd=run_dir)
        record["phase"] = "finished" if record["exit_code"] == 0 else "failed"
    except (Exception, KeyboardInterrupt) as exc:
        error = f"{type(exc).__name__}: {exc}"
        record["phase"] = "failed"
        record["error"] = error
        print(error, file=sys.stderr)
    finally:
        record["finished_at"] = now()
        validation_path = run_dir / "validation.json"
        final_checks = finalize_evidence(run_dir, record, python, profile)
        archive = make_bundle(run_dir, workdir / "returns" / f"COX_Pilot_{identifier}.zip")
        result = {"profile": profile, "run_directory": str(run_dir), "manifest": str(manifest), "validation": str(validation_path),
                  "technical_success": record["technical_success"], "scientific_review": "pending", "result_ready": False,
                  "app_import_ready": False, "archive": archive, **final_checks}
        dump(workdir / "last-run.json", result)
        print(json.dumps(result, indent=2, ensure_ascii=False), flush=True)
    return 0 if record["technical_success"] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["preflight", "setup", "run", "_runtime", "_parser"])
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--source-commit")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--profile", choices=profiles.PROFILES, default=profiles.BASELINE)
    args = parser.parse_args()
    try:
        if args.action == "_runtime":
            inspect_runtime(args.output, args.profile)
            code = 0
        elif args.action == "_parser":
            parser_check(args.cache, args.output, args.profile)
            code = 0
        else:
            if args.workdir is None:
                parser.error("--workdir is required")
            workdir = args.workdir.expanduser().resolve()
            if workdir == ROOT or ROOT in workdir.parents:
                raise ValueError("Use a separate work directory outside the COX repository")
            if args.action == "preflight":
                report = preflight(workdir, args.profile)
                print(json.dumps(report, indent=2, ensure_ascii=False))
                code = 0 if report["setup_ready"] else 2
            elif args.action == "setup":
                code = setup(workdir, args.profile)
            else:
                code = run(workdir, args.source_commit, args.profile)
    except Exception as exc:
        print(f"Stopped: {type(exc).__name__}: {exc}", file=sys.stderr)
        code = 1
    raise SystemExit(code)


if __name__ == "__main__":
    main()
