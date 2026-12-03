#!/usr/bin/env python3
"""Reproduce the frozen COX-1 CSV from its archived ColabFold MSA response.

Offline and standard-library only. This never submits a job, extracts an
archive onto disk, opens a pickle, or starts structure prediction.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import tarfile


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "data/matrix/v0.5a/msa/cox1"
FASTA = ROOT / "data/matrix/v0.5a/proteins/cox1.fasta"
QUERY_SHA256 = "a1c8bba0399751bbbf52bfbab80e9d0f2e59f32f0dcb0d1dcafffde7cabbfd52"
JOB = "9b83a57149e0612e9eeabb2b6230ef5ec5aa005bd7758a5d67185b68997bb174"
FILES = ("uniref.a3m", "bfd.mgnify30.metaeuk30.smag30.a3m")
MAX_SEQUENCES = 16384
UPSTREAM_COMMIT = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def derive():
    query = "".join(FASTA.read_text().splitlines()[1:])
    require(len(query) == 548 and sha(query.encode()) == QUERY_SHA256,
            "The frozen COX-1 query has changed")
    request_path = DEST / "source/request.json"
    request = json.loads(request_path.read_text())
    require(request["query_sequence"] == query and request["query_sequence_sha256"] == QUERY_SHA256
            and request["response"]["id"] == JOB and request["mode"] == "env"
            and request["server"] == "https://api.colabfold.com"
            and request["final_status"] == "COMPLETE", "Unexpected MSA request evidence")
    archive_path = DEST / "source/out.tar.gz"
    archive = archive_path.read_bytes()
    require(0 < len(archive) <= 30 * 1024**2
            and len(archive) == request["source_archive_bytes"]
            and sha(archive) == request["source_archive_sha256"], "MSA source archive changed")
    contents = {}
    members = []
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
        seen, total = set(), 0
        for member in tar.getmembers():
            name = member.name
            path = PurePosixPath(name)
            require(not path.is_absolute() and ".." not in path.parts and "\\" not in name
                    and name not in seen and (member.isfile() or member.isdir()),
                    "Unsafe or duplicate archive entry")
            seen.add(name)
            total += member.size
            require(0 <= member.size <= 64 * 1024**2 and total <= 128 * 1024**2,
                    "MSA archive exceeds expanded size limit")
            if name in FILES:
                require(member.isfile(), "Required A3M entry is not a regular file")
                stream = tar.extractfile(member)
                require(stream is not None, "Missing A3M content")
                data = stream.read(member.size + 1)
                require(len(data) == member.size, "Truncated A3M file")
                contents[name] = data.decode("ascii")
                members.append({"path": name, "bytes": len(data), "sha256": sha(data)})
    require(set(contents) == set(FILES), "Required unpaired A3M sources are missing")

    # Same grouping/order/null handling as the pinned run_mmseqs2 helper.
    groups = {}
    for name in FILES:
        update_group, group = True, None
        for line in io.StringIO(contents[name]):
            if "\x00" in line:
                line = line.replace("\x00", "")
                update_group = True
            if line.startswith(">") and update_group:
                group = int(line[1:].rstrip())
                update_group = False
                groups.setdefault(group, [])
            require(group is not None, "A3M group header missing")
            groups[group].append(line)
    require(set(groups) == {101}, "Expected one submitted query group")
    lines = "".join(groups[101]).strip().splitlines()
    require(len(lines) % 2 == 0 and all(line.startswith(">") for line in lines[::2]),
            "Pinned alternating-line A3M format not satisfied")
    all_sequences = lines[1::2]
    require(len(all_sequences) > 1 and all_sequences[0] == query,
            "MSA query missing or no homologous rows returned")
    # main.compute_msa: one protein has no paired sequences; preserve source
    # order and duplicates, cap at const.max_msa_seqs, assign all keys -1.
    sequences = all_sequences[:MAX_SEQUENCES]
    for sequence in sequences:
        require(re.fullmatch(r"[A-Za-z-]+", sequence) is not None,
                "Unexpected symbols in an A3M sequence")
        require(len(re.sub(r"[a-z]", "", sequence)) == len(query),
                "A3M aligned width does not match the query")
    csv = ("\n".join(["key,sequence"] + ["-1," + seq for seq in sequences])).encode()
    compressed_stream = io.BytesIO()
    with gzip.GzipFile(fileobj=compressed_stream, filename="", mode="wb", mtime=0, compresslevel=9) as output:
        output.write(csv)
    compressed = compressed_stream.getvalue()
    require(gzip.decompress(compressed) == csv, "Gzip round trip failed")
    provenance = {
        "schema": "cox-frozen-matrix-msa", "schema_version": "0.5a",
        "query_sha256": QUERY_SHA256, "query_sequence_sha256": QUERY_SHA256,
        "query_length": len(query), "protein": "Mus musculus COX-1, P22437 residues37–584",
        "server": request["server"], "ticket": JOB, "mode": "env",
        "downloaded_utc": request["downloaded_utc"], "network_status": "COMPLETE",
        "contains_prediction": False,
        "source_archive": {"path": "source/out.tar.gz", "bytes": len(archive), "sha256": sha(archive)},
        "source_request": {"path": "source/request.json", "bytes": request_path.stat().st_size,
                           "sha256": sha(request_path.read_bytes())},
        "a3m_files_in_order": members,
        "conversion": {
            "algorithm": "Pinned Boltz run_mmseqs2 querygroup101, then main.compute_msa single-protein CSV conversion",
            "boltz_commit": UPSTREAM_COMMIT,
            "source_urls": [f"https://github.com/jwohlwend/boltz/blob/{UPSTREAM_COMMIT}/src/boltz/data/msa/mmseqs2.py",
                            f"https://github.com/jwohlwend/boltz/blob/{UPSTREAM_COMMIT}/src/boltz/main.py",
                            f"https://github.com/jwohlwend/boltz/blob/{UPSTREAM_COMMIT}/src/boltz/data/const.py"],
            "unpaired_rows_available": len(all_sequences), "unpaired_rows_used": len(sequences),
            "paired_rows": 0, "max_msa_seqs": MAX_SEQUENCES, "all_keys": -1,
            "deduplicated": False, "aligned_width": len(query),
            "lowercase_insertions_preserved": True,
            "csv_line_endings": "LF, no final newline, matching upstream",
        },
        "csv": {"path": "msa/input_0.csv", "bytes": len(csv), "sha256": sha(csv)},
        "compressed_csv": {"path": "input_0.csv.gz", "bytes": len(compressed), "sha256": sha(compressed),
                           "encoding": "gzip, empty filename, mtime=0, compresslevel=9"},
        "scope": "One frozen MSA reused for both COX-1 ligands. No structural coordinates, ligand pose or template is used.",
    }
    return {"input_0.csv.gz": compressed,
            "msa-provenance.json": (json.dumps(provenance, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare output bytes without writing")
    args = parser.parse_args()
    outputs = derive()
    for relative, data in outputs.items():
        path = DEST / relative
        if args.check:
            require(path.is_file() and path.read_bytes() == data, "Frozen output differs: " + relative)
        else:
            path.write_bytes(data)
    manifest = json.loads(outputs["msa-provenance.json"])
    print(json.dumps({"status": "verified" if args.check else "frozen",
                      "rows": manifest["conversion"]["unpaired_rows_used"],
                      "query_length": manifest["query_length"], "csv": manifest["csv"],
                      "compressed_csv": manifest["compressed_csv"]}))


if __name__ == "__main__":
    main()
