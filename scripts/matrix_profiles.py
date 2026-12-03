"""Frozen inputs for the three additional COX teaching combinations.

No model execution or network access occurs in this module. Each isoform has
one fixed alignment, shared by its two drug inputs.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import shutil

import pilot_profiles as pilot

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "data/matrix/v0.5a"
PROFILE = "matrix-guided-v05a"
SYSTEMS = ("cox2-celecoxib", "cox1-ibuprofen", "cox1-celecoxib")
# Filled only after source, chemistry and the shared MSA have been checked.
MANIFEST_SHA256 = {
    "cox2-celecoxib": "81d3115dbb779faa3fdb37cdeb11010b05dce9476cbf1eb1c554d7e9bd4f0be1",
    "cox1-ibuprofen": "556543ae4c03e0e6ea4c51ad34fd265dc805ec5a2116374974f1b3e8745198e9",
    "cox1-celecoxib": "cd6c80bd2b3cb92cdf2fc026807c5f00f6ebbe1dd0d4a6a061b42f005d215c1d",
}
MSA_IDENTITIES = {
    "COX-2": {
        "compressed_sha256": "5c9127f27473fe50101482eae5b733471a28a6eb77231ea931eaf462d00c3f8c",
        "provenance_sha256": "b728d4508e73cc9c89e3aad28ae44bdaa446bb7343a9316a9cfa18fdd287441f",
        "csv_sha256": "9b03b4632ca295637efd15c85b6b78e7e91dddf792c4be7a689f64111be22a40",
    },
    "COX-1": {
        "compressed_sha256": "da71fc045e7c2179b6c5535c4a86d843bef59f7331e6b9cc1e3b0e844379021b",
        "provenance_sha256": "20eb9ce43897ee416960af217101346fd3581567d95d28c33a78beb4c5fbf841",
        "csv_sha256": "05f9fcb30a090ee44e14c537d47040d1d6b4c2bbc2808e9a758af428b73cc486",
    },
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def sha256(path):
    return pilot.sha256(Path(path))


def repo_path(relative):
    path = PurePosixPath(relative)
    require(path.parts and not path.is_absolute() and ".." not in path.parts
            and "\\" not in str(relative), "Ungültiger Paketpfad.")
    result = ROOT.joinpath(*path.parts)
    require(result.resolve().is_relative_to(ROOT) and not result.is_symlink(),
            "Paketpfad liegt außerhalb des Quellstands.")
    return result


def verify(system):
    require(system in SYSTEMS, "Unbekannte COX-Kombination: " + str(system))
    package = PACKAGE / system
    manifest_path = package / "manifest.json"
    require(system in MANIFEST_SHA256 and sha256(manifest_path) == MANIFEST_SHA256[system],
            "Das festgelegte COX-Eingabepaket fehlt oder wurde verändert.")
    manifest = read(manifest_path)
    require(manifest["schema"] == "cox-matrix-input" and manifest["schema_version"] == "0.5a"
            and manifest["system_id"] == system, "Unpassendes Eingabemanifest.")
    listed = set()
    for item in manifest["files"]:
        relative = PurePosixPath(item["path"])
        require(not relative.is_absolute() and ".." not in relative.parts and "\\" not in str(relative),
                "Ungültiger Dateiname im Paket.")
        path = package / relative
        require(item["path"] not in listed and path.is_file() and not path.is_symlink()
                and path.resolve().is_relative_to(package.resolve())
                and path.stat().st_size == item["bytes"] and sha256(path) == item["sha256"],
                "Geänderte Eingabedatei: " + item["path"])
        listed.add(item["path"])
    actual = {p.relative_to(package).as_posix() for p in package.rglob("*") if p.is_file()}
    require(actual == listed | {"manifest.json"}, "Fehlende oder zusätzliche Paketdateien.")
    inp = read(package / "input.yaml")
    require(set(inp) == {"version", "sequences"} and inp["version"] == 1 and len(inp["sequences"]) == 3,
            "Nur die drei festgelegten Moleküle sind zulässig; keine Zielkoordinaten oder Zusatzvorgaben.")
    protein, drug, heme = inp["sequences"]
    sequence = protein["protein"]["sequence"]
    require(set(protein) == {"protein"} and set(protein["protein"]) == {"id", "sequence", "msa"}
            and protein["protein"]["id"] == "A" and protein["protein"]["msa"] == "msa/input_0.csv",
            "Protein oder MSA-Pfad verändert.")
    require(len(sequence) == manifest["protein"]["residues"]
            and hashlib.sha256(sequence.encode()).hexdigest() == manifest["protein"]["sequence_sha256"],
            "Die Proteinsequenz weicht vom festgelegten Konstrukt ab.")
    require(drug == {"ligand": {"id": "L", "smiles": manifest["ligand"]["smiles"]}}
            and heme == {"ligand": {"id": "H", "ccd": "HEM"}}, "Wirkstoff oder Häm wurde verändert.")
    require(sha256(package / "input.yaml") == manifest["input_sha256"], "Input-Prüfsumme stimmt nicht.")
    for source in manifest["source_files"]:
        path = repo_path(source["path"])
        require(path.is_file() and path.stat().st_size == source["bytes"] and sha256(path) == source["sha256"],
                "Eine dokumentierte Molekülquelle wurde verändert: " + source["path"])
    require(manifest["msa"]["sequence_sha256"] == manifest["protein"]["sequence_sha256"],
            "Die MSA-Zuordnung verweist auf eine andere Proteinsequenz.")
    identity = MSA_IDENTITIES.get(manifest["protein"]["isoform"])
    require(identity is not None, "Das gemeinsame Isoform-MSA wurde noch nicht festgelegt.")
    compressed = repo_path(manifest["msa"]["repository_path"])
    provenance = repo_path(manifest["msa"]["provenance_path"])
    require(sha256(compressed) == identity["compressed_sha256"]
            and sha256(provenance) == identity["provenance_sha256"], "Das festgelegte Isoform-MSA wurde verändert.")
    metadata = read(provenance)
    require(metadata["csv"]["sha256"] == identity["csv_sha256"], "MSA-Provenienz stimmt nicht.")
    # Also verify the already published guided parameters; these are reused.
    pilot.verify(pilot.GUIDED)
    return {"system": system, "package": package, "manifest": manifest,
            "manifest_sha256": MANIFEST_SHA256[system], "input": inp,
            "msa_path": compressed, "msa_provenance_path": provenance, "msa": metadata}


def stage_inputs(run_dir, system):
    spec = verify(system)
    shutil.copytree(spec["package"], run_dir / "input-package")
    shutil.copyfile(spec["package"] / "input.yaml", run_dir / "input.yaml")
    shutil.copyfile(spec["msa_provenance_path"], run_dir / "input-package/frozen-msa-provenance.json")
    target = run_dir / "msa/input_0.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    expected = spec["msa"]["csv"]
    total = 0
    try:
        with gzip.open(spec["msa_path"], "rb") as source, target.open("xb") as output:
            for block in iter(lambda: source.read(1024 * 1024), b""):
                total += len(block)
                require(total <= expected["bytes"] <= 128 * 1024 ** 2, "MSA überschreitet die festgelegte Größe.")
                output.write(block)
        require(total == expected["bytes"] and sha256(target) == expected["sha256"], "Entpacktes MSA stimmt nicht.")
        with target.open(encoding="utf-8") as stream:
            rows = csv.DictReader(stream)
            first = next(rows)
            require(re.sub(r"[a-z.\-]", "", first["sequence"]) == spec["input"]["sequences"][0]["protein"]["sequence"],
                    "MSA gehört nicht zur ausgewählten Proteinsequenz.")
            require(next(rows, None) is not None, "Nur eine Sequenz ist kein Mehrsequenzalignment.")
    except Exception:
        target.unlink(missing_ok=True)
        raise
    return spec


def planned_command():
    return read(pilot.GUIDED_PACKAGE / "run-plan.json")["command_argv"]


def command_argv(executable, cache):
    argv = list(planned_command())
    argv[0] = str(executable)
    argv[argv.index("--cache") + 1] = str(Path(cache).resolve())
    argv += ["--checkpoint", str((Path(cache) / "boltz2_conf.ckpt").resolve())]
    return argv
