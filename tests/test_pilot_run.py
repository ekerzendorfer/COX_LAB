"""Offline workflow tests. Synthetic fixtures are NOT Boltz calculations.

No GPU, installation, model download, MSA service, or inference is used here.
The deliberately synthetic positive fixture must still never become a
scientifically accepted model or an importable application dataset.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import shutil
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from Bio.Data.PDBData import protein_letters_1to3
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


runner = module("run_pilot_4ph9")
validator = module("validate_pilot_run")


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def refresh(run):
    manifest = runner.load(run / "run-manifest.json")
    manifest["files"] = [x for x in runner.inventory(run) if x["path"] not in {"run-manifest.json", "validation.json"}]
    runner.dump(run / "run-manifest.json", manifest)


def synthetic_fixture(run):
    """Complete file-format fixture, purposefully not a real predicted structure."""
    run.mkdir()
    shutil.copyfile(runner.PACKAGE / "input.yaml", run / "input.yaml")
    shutil.copytree(runner.PACKAGE, run / "input-package")
    inp = runner.load(run / "input.yaml")
    sequence = inp["sequences"][0]["protein"]["sequence"]
    names = {protein_letters_1to3[x] for x in sequence} | {"HEM"}
    chemistry = run / "chemistry"
    for name in sorted(names):
        write(chemistry / "molecules" / f"{name}.pkl", f"TEST ONLY: not a real pickle; {name}\n")
    mols = runner.inventory(chemistry / "molecules")
    runner.dump(run / "molecules-inventory.json", {"archive_sha256": runner.ASSETS["mols.tar"]["sha256"], "files": mols})
    drug = Chem.MolFromSmiles(inp["sequences"][1]["ligand"]["smiles"])
    ccd = MMCIF2Dict(str(ROOT / "data/4ph9/0.2a/source/HEM.cif"))
    descriptors = list(zip(ccd["_pdbx_chem_comp_descriptor.type"], ccd["_pdbx_chem_comp_descriptor.program"], ccd["_pdbx_chem_comp_descriptor.descriptor"]))
    heme = Chem.MolFromSmiles(next(v for t, p, v in descriptors if t == "SMILES_CANONICAL" and p == "OpenEye OEToolkits"))
    for name, mol in (("LIG1", drug), ("HEM", heme)):
        with Chem.SDWriter(str(chemistry / f"parsed-{name}.sdf")) as writer:
            writer.write(mol)
    parsed = {"status": "parsed_not_predicted", "input_sha256": runner.INPUT_SHA256, "chains": ["A", "H", "L"],
              "heme": {"iron_oxidation_state": None}, "cache_components_copied": sorted(names),
              "original_tar_members_verified": mols, "ligand_component": "LIG1",
              "generated_components": {"LIG1": {"path": "chemistry/parsed-LIG1.sdf", "sha256": runner.sha256(chemistry / "parsed-LIG1.sdf")}},
              "processed_component_names": sorted(names | {"LIG1"})}
    runner.dump(run / "parser-check.json", parsed)
    runner.dump(run / "runtime.json", {"boltz_version": "2.2.1", "boltz_commit": runner.BOLTZ_COMMIT,
                "source_hashes": runner.SOURCE_HASHES, "cuda_available": True, "bf16_supported": True,
                "devices": [{"name": "TEST ONLY synthetic GPU"}], "torch_version": "TEST ONLY", "cuda_version": "TEST ONLY",
                "boltz_direct_url": {"vcs_info": {"commit_id": runner.BOLTZ_COMMIT}}, "packages": {"test-only": "0"}})
    for log in ("input-check.log", "parser.log", "runtime.log", "packages.txt"):
        write(run / "logs" / log, "TEST ONLY: synthetic evidence fixture, no executable was run.\n")
    write(run / "logs/boltz.log", "TEST ONLY: synthetic evidence fixture\nNumber of failed examples: 0\n")
    data = run / validator.RESULT
    predict = run / validator.PREDICTIONS
    predict.mkdir(parents=True)
    atoms, residues, chains, cif = [], [], [], []
    aid = 0

    def residue(chain, pos, name, elements):
        nonlocal aid
        start = len(atoms)
        for aname, element in elements:
            atoms.append((aname,))
            aid += 1
            cif.append(f"{aid} {chain} {aname} {name} {pos if chain == 'A' else '.'} {element} {float(aid)} 0.0 0.0")
        residues.append((name, start, len(elements)))

    for i, aa in enumerate(sequence, 1):
        residue("A", i, protein_letters_1to3[aa], [("CA", "C"), ("N", "N")])
    chains.append(("A", 0, 551))
    residue("L", 1, "LIG1", [(f"X{i}", a.GetSymbol()) for i, a in enumerate(drug.GetAtoms())])
    chains.append(("L", 551, 1))
    residue("H", 1, "HEM", [(f"Y{i}", a.GetSymbol()) for i, a in enumerate(heme.GetAtoms())])
    chains.append(("H", 552, 1))
    structure = data / "processed/structures/input.npz"
    structure.parent.mkdir(parents=True)
    np.savez_compressed(structure, atoms=np.array(atoms, dtype=[("name", "U4")]),
                        residues=np.array(residues, dtype=[("name", "U5"), ("atom_idx", "i4"), ("atom_num", "i4")]),
                        chains=np.array(chains, dtype=[("name", "U5"), ("res_idx", "i4"), ("res_num", "i4")]))
    headers = "\n".join("_atom_site." + x for x in ["id", "label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id", "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"])
    write(predict / "input_model_0.cif", "data_TEST_ONLY\n#\nloop_\n" + headers + "\n" + "\n".join(cif) + "\n#\n")
    runner.dump(predict / "confidence_input_model_0.json", {**{k: 0.5 for k in validator.CONFIDENCE_KEYS}, "chains_ptm": {str(i): 0.5 for i in range(3)}, "pair_chains_iptm": {str(i): {str(j): 0.5 for j in range(3)} for i in range(3)}})
    np.savez_compressed(predict / "plddt_input_model_0.npz", plddt=np.ones(609))
    for name in ("pae", "pde"):
        np.savez_compressed(predict / f"{name}_input_model_0.npz", **{name: np.zeros((609, 609))})
    runner.dump(data / "processed/manifest.json", {"records": [{"id": "input"}]})
    runner.dump(data / "processed/records/input.json", {"id": "input"})
    write(data / "processed/mols/input.pkl", "TEST ONLY: never unpickle this fixture\n")
    constraints = data / "processed/constraints/input.npz"
    constraints.parent.mkdir(parents=True)
    np.savez_compressed(constraints, test_only=np.zeros(1))
    write(data / "msa/input_0.csv", f"key,sequence\n-1,{sequence}\n-1,{sequence}\n")
    write(data / "msa/input_unpaired_tmp/uniref.a3m", f">TEST_ONLY\n{sequence}\n")
    write(data / "msa/input_unpaired_tmp/out.tar.gz", "TEST ONLY placeholder, not a server response\n")
    msa = data / "processed/msa/input_0.npz"
    msa.parent.mkdir(parents=True)
    np.savez_compressed(msa, sequences=np.zeros(2), residues=np.zeros(1102))
    manifest = {"schema": "cox-boltz-run", "schema_version": "0.4b", "phase": "finished", "exit_code": 0,
                "started_at": "TEST ONLY", "finished_at": "TEST ONLY", "cox_source_commit": "a" * 40,
                "boltz_commit": runner.BOLTZ_COMMIT, "weights_revision": runner.WEIGHTS_REVISION,
                "input_sha256": runner.INPUT_SHA256, "command_argv": runner.command_argv("/TEST_ONLY/bin/boltz", Path("/TEST_ONLY/cache")),
                "scientific_review": "pending", "result_ready": False, "technical_success": False,
                "assets": [{"name": n, "url": runner.asset_url(n), **v, "included_in_return": False} for n, v in runner.ASSETS.items()]}
    runner.dump(run / "run-manifest.json", manifest)
    refresh(run)


class TestPilotRunWorkflow(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_preflight_stops_without_gpu_before_any_setup(self):
        with patch.object(runner.shutil, "which", return_value=None):
            self.assertFalse(runner.preflight(self.root / "work")["setup_ready"])
            self.assertEqual(runner.setup(self.root / "work"), 2)
        self.assertFalse((self.root / "work").exists())

    def test_invocation_preserves_all_planned_flags(self):
        plan = runner.load(runner.PACKAGE / "run-plan.json")["command_argv"]
        argv = runner.command_argv(Path("/gpu/bin/boltz"), self.root / "cache")
        argv[0] = "boltz"
        argv[argv.index("--cache") + 1] = "cache"
        self.assertEqual(argv[:-2], plan)
        self.assertEqual(argv[-2:], ["--checkpoint", str(self.root / "cache/boltz2_conf.ckpt")])

    def test_all_upstream_msa_credentials_are_removed(self):
        keys = ("BOLTZ_MSA_USERNAME", "BOLTZ_MSA_PASSWORD", "MSA_API_KEY_VALUE", "MSA_API_KEY_HEADER")
        with patch.dict(runner.os.environ, {k: "TEST SECRET" for k in keys}):
            env = runner.clean_environment()
        self.assertTrue(all(k not in env for k in keys))

    def test_download_is_checked_and_existing_wrong_bytes_not_overwritten(self):
        content = b"TEST ONLY asset"
        spec = {"bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()}
        with patch.object(runner.urllib.request, "urlopen", return_value=io.BytesIO(content)):
            runner.download_asset("fake", self.root / "asset", specification=spec, url="https://example.invalid/test")
        (self.root / "asset").write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "wrong identity"):
            runner.download_asset("fake", self.root / "asset", specification=spec)
        self.assertEqual((self.root / "asset").read_bytes(), b"corrupt")

    def test_bad_download_never_becomes_a_cached_asset(self):
        with patch.object(runner.urllib.request, "urlopen", return_value=io.BytesIO(b"bad")):
            with self.assertRaises(ValueError):
                runner.download_asset("fake", self.root / "asset", specification={"bytes": 3, "sha256": "0" * 64}, url="https://example.invalid/test")
        self.assertFalse((self.root / "asset").exists())
        self.assertFalse((self.root / "asset.part").exists())

    def test_tar_escape_and_symlink_are_rejected(self):
        for name, link in (("../escape", False), ("mols/HEM.pkl", True)):
            with self.subTest(name=name):
                archive = self.root / "bad.tar"
                with tarfile.open(archive, "w") as tar:
                    member = tarfile.TarInfo(name)
                    member.size = 0
                    if link:
                        member.type = tarfile.SYMTYPE
                        member.linkname = "/outside"
                    tar.addfile(member)
                with self.assertRaisesRegex(ValueError, "Unexpected molecule archive member"):
                    runner.extract_molecules(archive, self.root / "cache")
        self.assertFalse((self.root / "escape").exists())

    def test_used_molecules_are_verified_against_tar_not_only_marker(self):
        archive = self.root / "mols.tar"
        with tarfile.open(archive, "w") as tar:
            info = tarfile.TarInfo("mols/HEM.pkl")
            data = b"TEST ONLY original molecule bytes"
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
        cache = self.root / "cache"
        cache.mkdir()
        runner.extract_molecules(archive, cache)
        runner.verify_molecule_members(archive, cache / "mols", {"HEM"})
        (cache / "mols/HEM.pkl").write_bytes(b"different molecule")
        runner.dump(cache / "molecules-inventory.json", {"archive_sha256": runner.sha256(archive), "files": runner.inventory(cache / "mols")})
        with self.assertRaisesRegex(ValueError, "original pinned tar"):
            runner.verify_molecule_members(archive, cache / "mols", {"HEM"})

    def test_bundle_limits_and_weights_exclusion(self):
        run = self.root / "run"
        write(run / "small.txt", "x" * 100)
        report = runner.make_bundle(run, self.root / "too-big.zip", limit=10)
        self.assertFalse(report["created"])
        self.assertFalse((self.root / "too-big.zip").exists())
        write(run / "model.ckpt", "TEST ONLY")
        with self.assertRaisesRegex(ValueError, "Weights"):
            runner.make_bundle(run, self.root / "forbidden.zip")

    def test_exit_zero_alone_is_not_technical_or_scientific_success(self):
        run = self.root / "run"
        runner.dump(run / "run-manifest.json", {"schema": "cox-boltz-run", "schema_version": "0.4b", "phase": "finished", "exit_code": 0, "result_ready": False, "scientific_review": "pending"})
        result = validator.validate(run)
        self.assertFalse(result["technical_success"])
        self.assertFalse(result["result_ready"])

    def test_missing_run_is_open_without_false_results(self):
        result = validator.validate(self.root)
        self.assertEqual(result["status"], "run_incomplete")
        self.assertFalse(result["result_ready"])

    def test_new_failed_attempt_does_not_offer_an_old_return(self):
        runner.dump(self.root / "last-run.json", {"archive": {"created": True, "path": "old.zip"}})
        with patch.object(runner, "preflight", return_value={"setup_ready": False, "status": "not_run"}):
            self.assertEqual(runner.run(self.root, "a" * 40), 2)
        self.assertFalse((self.root / "last-run.json").exists())

    def test_synthetic_complete_format_still_requires_scientific_review(self):
        run = self.root / "run"
        synthetic_fixture(run)
        result = validator.validate(run)
        self.assertTrue(result["technical_success"], result)
        self.assertFalse(result["result_ready"])
        self.assertFalse(result["app_import_ready"])
        self.assertEqual(result["scientific_review"], "pending")

    def test_optional_structure_pocket_none_is_never_deserialized(self):
        """Pinned StructureV2.dump includes pocket=None as a scalar object NPY."""
        run = self.root / "run"
        synthetic_fixture(run)
        path = run / validator.RESULT / "processed/structures/input.npz"
        with np.load(path, allow_pickle=False) as archive:
            required = {key: archive[key] for key in ("atoms", "residues", "chains")}
        # Reproduce the upstream optional member, without using the real run.
        np.savez_compressed(path, **required, pocket=np.array(None, dtype=object))
        refresh(run)
        accessed = []
        original_getitem = np.lib.npyio.NpzFile.__getitem__

        def tracked_getitem(archive, key):
            accessed.append(key)
            return original_getitem(archive, key)

        with patch.object(np.lib.npyio.NpzFile, "__getitem__", new=tracked_getitem):
            result = validator.validate(run)
        self.assertTrue(result["technical_success"], result)
        self.assertFalse(result["result_ready"])
        self.assertFalse(result["app_import_ready"])
        self.assertNotIn("pocket", accessed)
        self.assertTrue({"atoms", "residues", "chains"} <= set(accessed))

    def test_npz_selection_keeps_pickle_disabled(self):
        path = self.root / "structure.npz"
        np.savez_compressed(path, atoms=np.zeros(2), residues=np.zeros(1),
                            chains=np.zeros(1), pocket=np.array(None, dtype=object))
        original_load = np.load
        with patch.object(np, "load", wraps=original_load) as checked_load:
            arrays = validator.npz_arrays(path, ("atoms", "residues", "chains"))
        checked_load.assert_called_once_with(path, allow_pickle=False)
        self.assertEqual(set(arrays), {"atoms", "residues", "chains"})

    def test_object_arrays_in_every_required_npz_field_are_rejected(self):
        selections = [("atoms", "residues", "chains"), ("sequences", "residues"),
                      ("plddt",), ("pae",), ("pde",)]
        for keys in selections:
            for bad_key in keys:
                with self.subTest(required=keys, object_field=bad_key):
                    arrays = {key: np.zeros(2) for key in keys}
                    arrays[bad_key] = np.array(None, dtype=object)
                    path = self.root / "required-object.npz"
                    np.savez_compressed(path, **arrays)
                    with self.assertRaisesRegex(ValueError, "Object arrays cannot be loaded"):
                        validator.npz_arrays(path, keys, exact_keys=len(keys) == 1)
        # Objects hidden inside a structured required array are forbidden too.
        path = self.root / "structured-object.npz"
        atoms = np.array([("CA", None)], dtype=[("name", "U4"), ("payload", object)])
        np.savez_compressed(path, atoms=atoms)
        with self.assertRaisesRegex(ValueError, "Object arrays cannot be loaded"):
            validator.npz_arrays(path, ("atoms",))

    def test_missing_required_npz_array_is_not_silently_skipped(self):
        run = self.root / "run"
        synthetic_fixture(run)
        path = run / validator.RESULT / "processed/structures/input.npz"
        with np.load(path, allow_pickle=False) as archive:
            retained = {key: archive[key] for key in ("atoms", "residues")}
        np.savez_compressed(path, **retained, pocket=np.array(None, dtype=object))
        refresh(run)
        result = validator.validate(run)
        self.assertFalse(result["technical_success"])
        self.assertFalse(result["result_ready"])
        self.assertIn("Missing required NPZ arrays: chains", result["issues"][0])

    def test_confidence_npz_extra_keys_remain_forbidden(self):
        run = self.root / "run"
        synthetic_fixture(run)
        path = run / validator.PREDICTIONS / "plddt_input_model_0.npz"
        np.savez_compressed(path, plddt=np.ones(609), unexpected=np.array(None, dtype=object))
        refresh(run)
        result = validator.validate(run)
        self.assertFalse(result["technical_success"])
        self.assertIn("Unexpected NPZ array keys", result["issues"][0])

    def test_changed_input_rejected_even_after_manifest_hash_refresh(self):
        run = self.root / "run"
        synthetic_fixture(run)
        data = runner.load(run / "input.yaml")
        data["sequences"][1]["ligand"]["smiles"] = data["sequences"][1]["ligand"]["smiles"].replace("@", "@@")
        runner.dump(run / "input.yaml", data)
        refresh(run)
        result = validator.validate(run)
        self.assertFalse(result["technical_success"])
        self.assertIn("unchanged V0.4a", result["issues"][0])

    def test_missing_msa_and_missing_required_atom_keep_result_open(self):
        for mode in ("msa", "atom"):
            with self.subTest(mode=mode):
                run = self.root / mode
                synthetic_fixture(run)
                if mode == "msa":
                    (run / validator.RESULT / "processed/msa/input_0.npz").unlink()
                else:
                    model = run / validator.PREDICTIONS / "input_model_0.cif"
                    lines = model.read_text().splitlines()
                    model.write_text("\n".join(x for x in lines if not x.startswith("2 A N ")) + "\n")
                refresh(run)
                result = validator.validate(run)
                self.assertFalse(result["technical_success"], result)
                self.assertFalse(result["result_ready"])

    def test_fabricated_scientific_approval_is_rejected(self):
        run = self.root / "run"
        synthetic_fixture(run)
        manifest = runner.load(run / "run-manifest.json")
        manifest.update(result_ready=True, scientific_review="approved")
        runner.dump(run / "run-manifest.json", manifest)
        result = validator.validate(run)
        self.assertEqual(result["status"], "evidence_invalid")
        self.assertFalse(result["result_ready"])

    def test_missing_ligand_confidence_tokens_is_not_complete(self):
        run = self.root / "run"
        synthetic_fixture(run)
        predict = run / validator.PREDICTIONS
        np.savez_compressed(predict / "plddt_input_model_0.npz", plddt=np.ones(551))
        for key in ("pae", "pde"):
            np.savez_compressed(predict / f"{key}_input_model_0.npz", **{key: np.zeros((551, 551))})
        refresh(run)
        result = validator.validate(run)
        self.assertFalse(result["technical_success"])
        self.assertIn("43 HEM tokens", result["issues"][0])

    def test_notebook_has_valid_python_and_no_claimed_execution(self):
        notebook = runner.load(ROOT / "notebooks/COX_LAB_Boltz2_Pilot_V0.4b.ipynb")
        self.assertEqual(notebook["nbformat"], 4)
        for cell in notebook["cells"]:
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]))
                self.assertIsNone(cell["execution_count"])
                self.assertEqual(cell["outputs"], [])
        source = "".join("".join(c["source"]) for c in notebook["cells"])
        self.assertIn("COX_COMMIT", source)
        self.assertNotIn("/archive/main", source)
        self.assertIn("200 * 1024**2", source)


if __name__ == "__main__":
    unittest.main()
