"""Synthetic format/corruption tests only; these fixtures are not predictions."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from Bio.Data.PDBData import protein_letters_1to3
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import matrix_profiles as matrix
import pilot_profiles as pilot
import validate_matrix_run as validator
import validate_pilot_run as core


def dump(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(content, ensure_ascii=False, indent=2) + "\n")


def text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)


def inventory(directory):
    return [{"path":p.relative_to(directory).as_posix(), "bytes":p.stat().st_size, "sha256":core.sha256(p)}
            for p in sorted(directory.rglob("*")) if p.is_file()]


def refresh(run):
    record = core.read(run / "run-manifest.json")
    record["files"] = [x for x in inventory(run) if x["path"] not in {"run-manifest.json", "validation.json"}]
    dump(run / "run-manifest.json", record)


def synthetic_fixture(parent, system):
    """Use actual declared chemistry/counts but deliberately fake model/GPU data."""
    run = parent / "run"
    run.mkdir()
    package = matrix.PACKAGE / system
    spec_manifest = core.read(package / "manifest.json")
    inp = core.read(package / "input.yaml")
    sequence = inp["sequences"][0]["protein"]["sequence"]
    count = len(sequence)
    ligand = spec_manifest["ligand"]
    shutil.copytree(package, run / "input-package")
    shutil.copyfile(package / "input.yaml", run / "input.yaml")

    drug = Chem.MolFromSmiles(ligand["smiles"])
    ccd = MMCIF2Dict(str(ROOT / "data/4ph9/0.2a/source/HEM.cif"))
    desc = zip(ccd["_pdbx_chem_comp_descriptor.type"], ccd["_pdbx_chem_comp_descriptor.program"], ccd["_pdbx_chem_comp_descriptor.descriptor"])
    heme = Chem.MolFromSmiles(next(v for t,p,v in desc if t == "SMILES_CANONICAL" and p == "OpenEye OEToolkits"))
    names = {protein_letters_1to3[aa] for aa in sequence} | {"HEM"}
    for name in names:
        text(run / f"chemistry/molecules/{name}.pkl", f"TEST ONLY not a pickle: {name}\n")
    molecules = inventory(run / "chemistry/molecules")
    dump(run / "molecules-inventory.json", {"archive_sha256":core.ASSETS["mols.tar"][1], "files":molecules})
    for component, molecule in (("LIG1",drug),("HEM",heme)):
        with Chem.SDWriter(str(run / f"chemistry/parsed-{component}.sdf")) as writer:
            writer.write(molecule)

    csv_path = run / "msa/input_0.csv"
    text(csv_path, f"key,sequence\n-1,{sequence}\n-1,{sequence}\n")
    msa_arrays = {"sequences":np.array([(0,),(1,)],dtype=[("seq_idx","i2")]),
                  "residues":np.zeros(count*2,dtype=[("res_type","i1")]),
                  "deletions":np.zeros(0,dtype=[("res_idx","i2"),("deletion","i2")])}
    signatures = {k:pilot.array_signature(v) for k,v in msa_arrays.items()}
    np.savez_compressed(run / "input-msa.npz", **msa_arrays)
    processed_msa = run / core.RESULT / "processed/msa/input_0.npz"
    processed_msa.parent.mkdir(parents=True)
    np.savez_compressed(processed_msa, **msa_arrays)
    msa_metadata = {"schema":"TEST_ONLY_SYNTHETIC_MSA", "csv":{
        "bytes":csv_path.stat().st_size, "sha256":core.sha256(csv_path)}, "processed_arrays":signatures}
    provenance = parent / "TEST_ONLY_msa-provenance.json"
    dump(provenance, msa_metadata)
    shutil.copyfile(provenance, run / "input-package/frozen-msa-provenance.json")

    parser = {"status":"parsed_not_predicted", "system":system, "input_sha256":spec_manifest["input_sha256"],
              "input_manifest_sha256":core.sha256(package / "manifest.json"), "protein_residues":count,
              "chains":["A","H","L"], "ligand_component":"LIG1",
              "drug":{"canonical_smiles":Chem.MolToSmiles(drug),"heavy_atoms":ligand["heavy_atoms"],
                      "formal_charge":ligand["formal_charge"],"cip":ligand["expected_cip"]},
              "heme":{"iron_oxidation_state":None},
              "cache_components_copied":sorted(names), "original_tar_members_verified":molecules,
              "generated_components":{"LIG1":{"path":"chemistry/parsed-LIG1.sdf", "sha256":core.sha256(run / "chemistry/parsed-LIG1.sdf")}},
              "processed_component_names":sorted(names | {"LIG1"}), "processed_msa_arrays":signatures,
              "msa_csv_sha256":core.sha256(csv_path)}
    dump(run / "parser-check.json", parser)
    dump(run / "runtime.json", {"boltz_version":"2.2.1", "boltz_commit":core.COMMIT,
         "source_hashes":pilot.expected_sources(core.SOURCES,pilot.GUIDED), "cuda_available":True,
         "bf16_supported":True, "devices":[{"name":"TEST ONLY synthetic GPU"}],
         "torch_version":"TEST ONLY", "cuda_version":"TEST ONLY",
         "boltz_direct_url":{"vcs_info":{"commit_id":core.COMMIT}}, "packages":{"test-only":"0"}})
    for name in ("input-check.log","parser.log","runtime.log","packages.txt"):
        text(run / "logs" / name, "TEST ONLY synthetic format fixture; nothing executed.\n")
    text(run / "logs/boltz.log", "TEST ONLY synthetic format fixture\nNumber of failed examples: 0\n")

    atoms, residues, chains, lines = [], [], [], []
    def residue(chain, position, component, elements):
        offset = len(atoms)
        for name,element in elements:
            atoms.append((name,))
            index = len(atoms)
            lines.append(f"{index} {chain} {name} {component} {position if chain == 'A' else '.'} {element} {float(index)} 0.0 0.0")
        residues.append((component,offset,len(elements)))
    for i,aa in enumerate(sequence,1):
        residue("A",i,protein_letters_1to3[aa],[("CA","C"),("N","N")])
    chains.append(("A",0,count))
    residue("L",1,"LIG1",[(f"X{i}",a.GetSymbol()) for i,a in enumerate(drug.GetAtoms())])
    chains.append(("L",count,1))
    residue("H",1,"HEM",[(f"Y{i}",a.GetSymbol()) for i,a in enumerate(heme.GetAtoms())])
    chains.append(("H",count+1,1))
    structure = run / core.RESULT / "processed/structures/input.npz"
    structure.parent.mkdir(parents=True)
    np.savez_compressed(structure,atoms=np.array(atoms,dtype=[("name","U4")]),
        residues=np.array(residues,dtype=[("name","U5"),("atom_idx","i4"),("atom_num","i4")]),
        chains=np.array(chains,dtype=[("name","U5"),("res_idx","i4"),("res_num","i4")]),
        pocket=np.array(None,dtype=object))
    headers = "\n".join("_atom_site."+k for k in ("id","label_asym_id","label_atom_id","label_comp_id","label_seq_id","type_symbol","Cartn_x","Cartn_y","Cartn_z"))
    text(run / core.PREDICTIONS / "input_model_0.cif", "data_TEST_ONLY\n#\nloop_\n"+headers+"\n"+"\n".join(lines)+"\n#\n")
    dump(run / core.PREDICTIONS / "confidence_input_model_0.json", {
        **{k:0.5 for k in core.CONFIDENCE_KEYS}, "chains_ptm":{str(i):0.5 for i in range(3)},
        "pair_chains_iptm":{str(i):{str(j):0.5 for j in range(3)} for i in range(3)}})
    tokens = count + ligand["heavy_atoms"] + 43
    np.savez_compressed(run / core.PREDICTIONS / "plddt_input_model_0.npz",plddt=np.ones(tokens))
    for key in ("pae","pde"):
        np.savez_compressed(run / core.PREDICTIONS / f"{key}_input_model_0.npz",**{key:np.zeros((tokens,tokens))})
    dump(run / core.RESULT / "processed/manifest.json", {"records":[{"id":"input"}]})
    dump(run / core.RESULT / "processed/records/input.json", {"id":"input"})
    text(run / core.RESULT / "processed/mols/input.pkl", "TEST ONLY never unpickle\n")
    constraint = run / core.RESULT / "processed/constraints/input.npz"
    constraint.parent.mkdir(parents=True)
    np.savez_compressed(constraint,test_only=np.zeros(1))

    record = {"schema":"cox-matrix-run", "schema_version":"0.5a", "profile":matrix.PROFILE,
        "system":system, "phase":"finished", "exit_code":0, "started_at":"TEST ONLY", "finished_at":"TEST ONLY",
        "cox_source_commit":"a"*40, "boltz_commit":core.COMMIT, "weights_revision":core.WEIGHTS_REVISION,
        "input_sha256":spec_manifest["input_sha256"], "input_manifest_sha256":core.sha256(package / "manifest.json"),
        "command_argv":matrix.command_argv("/TEST_ONLY/bin/boltz", Path("/TEST_ONLY/cache")),
        "scientific_review":"pending", "result_ready":False, "app_import_ready":False,
        "assets":[{"name":name,"bytes":values[0],"sha256":values[1],"included_in_return":False,
                   "url":f"https://huggingface.co/boltz-community/boltz-2/resolve/{core.WEIGHTS_REVISION}/{name}"}
                  for name,values in core.ASSETS.items()]}
    dump(run / "run-manifest.json",record)
    refresh(run)
    return run, {"system":system,"package":package,"manifest":spec_manifest,
                 "manifest_sha256":core.sha256(package / "manifest.json"),"input":inp,
                 "msa":msa_metadata,"msa_provenance_path":provenance}


class MatrixValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.parent = Path(self.temp.name)

    def check(self, run, system, spec):
        with patch.object(matrix,"verify",return_value=spec):
            return validator.validate(run,system)

    def test_dynamic_three_system_formats_pass_without_scientific_approval_or_pickle_execution(self):
        for system in matrix.SYSTEMS:
            with self.subTest(system=system):
                parent = self.parent / system
                parent.mkdir()
                run,spec = synthetic_fixture(parent,system)
                with patch("pickle.load",side_effect=AssertionError("Do not execute pickle")), \
                     patch("pickle.loads",side_effect=AssertionError("Do not execute pickle")):
                    result = self.check(run,system,spec)
                self.assertTrue(result["technical_success"],result["issues"])
                self.assertEqual(result["confidence_token_count"],spec["manifest"]["protein"]["residues"]+spec["manifest"]["ligand"]["heavy_atoms"]+43)
                self.assertEqual(result["scientific_review"],"pending")
                self.assertFalse(result["result_ready"])
                self.assertFalse(result["app_import_ready"])

    def test_wrong_system_and_changed_input_are_rejected_after_inventory_refresh(self):
        run,spec = synthetic_fixture(self.parent,"cox1-ibuprofen")
        record = core.read(run / "run-manifest.json")
        record["system"] = "cox2-celecoxib"
        dump(run / "run-manifest.json",record)
        self.assertIn("combination",self.check(run,"cox1-ibuprofen",spec)["issues"][0])
        record["system"] = "cox1-ibuprofen"
        dump(run / "run-manifest.json",record)
        inp = core.read(run / "input.yaml")
        inp["sequences"][1]["ligand"]["smiles"] = "CCO"
        dump(run / "input.yaml",inp)
        refresh(run)
        self.assertIn("frozen combination",self.check(run,"cox1-ibuprofen",spec)["issues"][0])

    def test_wrong_isoform_msa_is_rejected_even_with_updated_file_inventory(self):
        run,spec = synthetic_fixture(self.parent,"cox1-celecoxib")
        other = core.read(matrix.PACKAGE / "cox2-celecoxib/input.yaml")["sequences"][0]["protein"]["sequence"]
        text(run / "msa/input_0.csv",f"key,sequence\n-1,{other}\n-1,{other}\n")
        refresh(run)
        result = self.check(run,"cox1-celecoxib",spec)
        self.assertFalse(result["technical_success"])
        self.assertIn("isoform MSA",result["issues"][0])

    def test_processed_msa_mutation_and_required_object_array_are_rejected(self):
        run,spec = synthetic_fixture(self.parent,"cox2-celecoxib")
        path = run / core.RESULT / "processed/msa/input_0.npz"
        arrays = core.npz_arrays(path,("sequences","residues","deletions"))
        arrays["residues"][0]["res_type"] = 1
        np.savez_compressed(path,**arrays)
        refresh(run)
        self.assertIn("pre-inference parser evidence",self.check(run,"cox2-celecoxib",spec)["issues"][0])
        arrays["residues"] = np.array([None],dtype=object)
        np.savez_compressed(path,**arrays)
        refresh(run)
        result = self.check(run,"cox2-celecoxib",spec)
        self.assertEqual(result["status"],"evidence_invalid")
        self.assertIn("allow_pickle=False",result["issues"][0])

    def test_changed_ligand_summary_is_rejected_independently_of_manifest_inventory(self):
        run,spec = synthetic_fixture(self.parent,"cox1-ibuprofen")
        parser = core.read(run / "parser-check.json")
        parser["drug"]["cip"] = ["R"]
        dump(run / "parser-check.json",parser)
        refresh(run)
        self.assertIn("Parser drug summary",self.check(run,"cox1-ibuprofen",spec)["issues"][0])

    def test_wrong_confidence_count_is_rejected(self):
        run,spec = synthetic_fixture(self.parent,"cox1-celecoxib")
        np.savez_compressed(run / core.PREDICTIONS / "plddt_input_model_0.npz",plddt=np.ones(609))
        refresh(run)
        self.assertIn("token count",self.check(run,"cox1-celecoxib",spec)["issues"][0])

    def test_changed_coordinates_without_inventory_update_and_extra_atom_are_rejected(self):
        run,spec = synthetic_fixture(self.parent,"cox1-celecoxib")
        path = run / core.PREDICTIONS / "input_model_0.cif"
        path.write_text(path.read_text().replace("1 A CA", "1 A XX",1))
        self.assertIn("hash mismatch",self.check(run,"cox1-celecoxib",spec)["issues"][0])
        refresh(run)
        self.assertIn("C-alpha inventory",self.check(run,"cox1-celecoxib",spec)["issues"][0])

    def test_guidance_flag_and_invented_scientific_acceptance_are_rejected(self):
        run,spec = synthetic_fixture(self.parent,"cox2-celecoxib")
        record = core.read(run / "run-manifest.json")
        record["app_import_ready"] = True
        dump(run / "run-manifest.json",record)
        self.assertIn("scientific or app acceptance",self.check(run,"cox2-celecoxib",spec)["issues"][0])
        record["app_import_ready"] = False
        record["command_argv"].remove("--use_potentials")
        dump(run / "run-manifest.json",record)
        self.assertIn("Invocation",self.check(run,"cox2-celecoxib",spec)["issues"][0])

    def test_missing_original_is_incomplete_and_traversal_is_invalid(self):
        run,spec = synthetic_fixture(self.parent,"cox1-ibuprofen")
        record = core.read(run / "run-manifest.json")
        record["files"][0]["path"] = "../outside"
        dump(run / "run-manifest.json",record)
        self.assertEqual(self.check(run,"cox1-ibuprofen",spec)["status"],"evidence_invalid")
        refresh(run)
        (run / core.PREDICTIONS / "input_model_0.cif").unlink()
        self.assertEqual(self.check(run,"cox1-ibuprofen",spec)["status"],"run_incomplete")


if __name__ == "__main__":
    unittest.main()
