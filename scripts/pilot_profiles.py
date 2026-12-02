"""Two explicit, frozen pilot profiles; no prediction or network operations."""
from __future__ import annotations

import copy
import gzip
import hashlib
import json
from pathlib import Path
import shutil


ROOT = Path(__file__).resolve().parents[1]
BASELINE = "baseline-v04a"
GUIDED = "guided-v04c"
PROFILES = (BASELINE, GUIDED)
BASE_PACKAGE = ROOT / "data/pilots/4ph9-boltz2/v0.4a"
GUIDED_PACKAGE = ROOT / "data/pilots/4ph9-boltz2/v0.4c-guided"
BASE_INPUT_SHA256 = "3d6ea566747b74b121fb3cb8fbf6d32e982023f85215d8c89b2a80db2cc0ceaa"
GUIDED_INPUT_SHA256 = "844ef50df40a35182c29bb3b7ffe991a16c363e86a9b6b6431f4aa8a401cd669"
GUIDED_PROFILE_SHA256 = "5d7eb3852a01e9d375c7dd2a3082dc1cd4c8ce779b6c01c5aeb1692ba0fc0aa5"
GUIDED_EXTRA_SOURCES = {
    "model/modules/diffusionv2.py": "e68643da577decddaef25e97313fa0d014d5653752d0a97282ec1a78665d697a",
    "model/potentials/potentials.py": "1e4a79f1454e5a71ca5a3eb82fca5451a7dc2bed8a45df9f0a814f62a6219f38",
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def specification(profile=BASELINE):
    if profile not in PROFILES:
        raise ValueError(f"Unknown pilot profile: {profile}")
    return {
        "profile": profile,
        "package": BASE_PACKAGE if profile == BASELINE else GUIDED_PACKAGE,
        "schema_version": "0.4b" if profile == BASELINE else "0.4c",
        "input_sha256": BASE_INPUT_SHA256 if profile == BASELINE else GUIDED_INPUT_SHA256,
    }


def verify(profile=BASELINE):
    """Verify the guided package against a fixed identity and unchanged chemistry."""
    spec = specification(profile)
    package = spec["package"]
    if sha256(package / "input.yaml") != spec["input_sha256"]:
        raise ValueError("Frozen pilot input changed")
    if profile == BASELINE:
        return spec
    if sha256(package / "profile.json") != GUIDED_PROFILE_SHA256:
        raise ValueError("Frozen guided profile changed")
    manifest = read(package / "profile.json")
    listed = set()
    for entry in manifest["files"]:
        relative = entry["path"]
        path = package / relative
        if (relative in listed or path.is_symlink() or
                not path.resolve().is_relative_to(package.resolve()) or
                path.stat().st_size != entry["bytes"] or sha256(path) != entry["sha256"]):
            raise ValueError("Frozen guided package changed: " + relative)
        listed.add(relative)
    actual = {p.relative_to(package).as_posix() for p in package.rglob("*") if p.is_file()}
    if actual != listed | {"profile.json"}:
        raise ValueError("Frozen guided package has missing or extra files")
    if sha256(BASE_PACKAGE / "input.yaml") != BASE_INPUT_SHA256:
        raise ValueError("Baseline chemistry input changed")
    expected = copy.deepcopy(read(BASE_PACKAGE / "input.yaml"))
    expected["sequences"][0]["protein"]["msa"] = "msa/input_0.csv"
    if read(package / "input.yaml") != expected:
        raise ValueError("Guided input must only add the archived MSA path")
    return spec


def expected_sources(baseline_sources, profile=BASELINE):
    specification(profile)
    return {**baseline_sources, **(GUIDED_EXTRA_SOURCES if profile == GUIDED else {})}


def stage_inputs(run_dir, profile=BASELINE):
    """Copy frozen inputs to a fresh run; never copy previous predictions."""
    spec = verify(profile)
    shutil.copyfile(spec["package"] / "input.yaml", run_dir / "input.yaml")
    shutil.copytree(spec["package"], run_dir / "input-package")
    if profile == GUIDED:
        shutil.copytree(BASE_PACKAGE, run_dir / "baseline-input-package")
        expected = read(spec["package"] / "baseline-msa.json")["csv"]
        target = run_dir / expected["path"]
        target.parent.mkdir(parents=True, exist_ok=True)
        total = 0
        try:
            with gzip.open(spec["package"] / "msa/input_0.csv.gz", "rb") as source, target.open("xb") as output:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    total += len(block)
                    if total > expected["bytes"]:
                        raise ValueError("Frozen MSA expands beyond its original size")
                    output.write(block)
            if total != expected["bytes"] or sha256(target) != expected["sha256"]:
                raise ValueError("Frozen MSA does not match the first pilot")
        except Exception:
            target.unlink(missing_ok=True)
            raise
    return spec


def array_signature(array):
    """Typed array identity, independent of NPZ compression/container metadata."""
    if array.dtype.hasobject:
        raise ValueError("Object arrays are not valid processed MSA evidence")
    return {
        "shape": list(array.shape),
        "dtype": json.loads(json.dumps(array.dtype.descr)),
        "sha256_c_order_bytes": hashlib.sha256(array.tobytes(order="C")).hexdigest(),
    }
