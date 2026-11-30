"""Independent, offline data acceptance for the curated 4PH9 package.

The deposited mmCIF, UniProt FASTAs and CCD files are the oracles.  These tests
do not import the builders and do not establish browser or viewer acceptance.
Run from the repository root: python -m unittest discover -s tests -v
"""

from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Geometry import Point3D


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "4ph9" / "0.2a"
SOURCE = DATA / "source"
MISSING = {".", "?", "", " "}
GENERATED_FILES = ("structure.json", "residue-mapping.json", "ligand-topology.json",
                   "ibuprofen-A601.sdf", "validation.json", "manifest.json")


def nullable(value):
    return None if value in MISSING else value


def cif_rows(cif, category):
    """Read a category without any of the production conversion code."""
    prefix = category + "."
    columns = {key[len(prefix):]: value for key, value in cif.items()
               if key.startswith(prefix)}
    if not columns:
        raise AssertionError(f"Source category is absent: {category}")
    lengths = {len(column) for column in columns.values()}
    if len(lengths) != 1:
        raise AssertionError(f"Source category has inconsistent columns: {category}")
    return [dict(zip(columns, values)) for values in zip(*columns.values())]


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def fasta_sequence(accession):
    lines = (SOURCE / f"{accession}.fasta").read_text(encoding="utf-8").splitlines()
    if len([line for line in lines if line.startswith(">")]) != 1:
        raise AssertionError(f"Expected one sequence in {accession}.fasta")
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def source_atom_id(atom):
    return f"4ph9:{atom['pdbx_PDB_model_num']}:{atom['id']}"


def source_xyz(atom):
    return [float(atom[f"Cartn_{axis}"]) for axis in "xyz"]


class OriginalData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cif = MMCIF2Dict(str(SOURCE / "4PH9.cif"))
        cls.original_atoms = cif_rows(cls.cif, "_atom_site")
        cls.original_by_id = {source_atom_id(atom): atom for atom in cls.original_atoms}


class TestStructurePreservation(OriginalData):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.structure = read_json("structure.json")

    def test_all_original_atoms_and_fields_survive(self):
        """Catches dropped altlocs, PDB column corruption and regenerated poses."""
        actual = self.structure["atoms"]
        self.assertEqual(len(self.original_atoms), 10527)
        self.assertEqual(len(actual), 10527)
        self.assertEqual(len({atom["id"] for atom in actual}), 10527)
        self.assertEqual([atom["id"] for atom in actual],
                         [source_atom_id(atom) for atom in self.original_atoms])
        fields = {
            "source_atom_id": "id", "model": "pdbx_PDB_model_num",
            "element": "type_symbol", "group": "group_PDB",
            "label_atom_id": "label_atom_id", "auth_atom_id": "auth_atom_id",
            "label_comp_id": "label_comp_id", "auth_comp_id": "auth_comp_id",
            "label_asym_id": "label_asym_id", "auth_asym_id": "auth_asym_id",
            "label_seq_id": "label_seq_id", "auth_seq_id": "auth_seq_id",
            "insertion_code": "pdbx_PDB_ins_code", "alt_id": "label_alt_id",
        }
        for atom in actual:
            original = self.original_by_id[atom["id"]]
            with self.subTest(atom=atom["id"]):
                for field, source_field in fields.items():
                    self.assertEqual(atom[field], nullable(original[source_field]), field)
                self.assertEqual(atom["xyz"], source_xyz(original))
                self.assertTrue(all(math.isfinite(value) for value in atom["xyz"]))
                self.assertEqual(atom["occupancy"], float(original["occupancy"]))
                self.assertEqual(atom["b_factor"], float(original["B_iso_or_equiv"]))

    def test_altlocs_and_partial_occupancies_are_retained(self):
        atoms = self.structure["atoms"]
        self.assertEqual(Counter(atom["alt_id"] for atom in atoms),
                         Counter({None: 10385, "A": 71, "B": 71}))
        self.assertEqual(Counter(atom["occupancy"] for atom in atoms),
                         Counter(float(atom["occupancy"]) for atom in self.original_atoms))
        self.assertFalse(self.structure["altloc_policy"]["applied_to_raw_atoms"])
        self.assertTrue(self.structure["altloc_policy"]["preserve_all_original_atoms"])

    def test_experimental_frame_and_b_factors_are_not_prediction_confidence(self):
        metadata = self.structure["metadata"]
        self.assertEqual(self.structure["structure_id"], "4ph9")
        self.assertEqual(metadata["method"], self.cif["_exptl.method"][0])
        self.assertEqual(metadata["resolution_angstrom"],
                         float(self.cif["_refine.ls_d_res_high"][0]))
        self.assertEqual(metadata["species"]["scientific_name"], "Mus musculus")
        self.assertEqual(str(metadata["species"]["taxonomy_id"]), "10090")
        self.assertEqual(metadata["uniprot_accession"], "Q05769")
        self.assertEqual(metadata["atom_count"], 10527)
        self.assertEqual(metadata["b_factor"], {
            "source_field": "_atom_site.B_iso_or_equiv",
            "kind": "experimental_atomic_displacement_parameter",
            "units": "angstrom_squared", "is_prediction_confidence": False,
        })
        self.assertIsNone(self.structure["source_frame"]["transform_applied"])
        self.assertEqual(self.structure["source_frame"]["coordinate_units"], "angstrom")
        self.assertEqual(self.structure["source_frame"]["representation"],
                         "deposited_asymmetric_unit")

    def test_biological_dimer_and_exact_ligand_instances(self):
        protein_chains = self.structure["metadata"]["protein_chains"]
        self.assertEqual({chain["label_asym_id"] for chain in protein_chains}, {"A", "B"})
        source_sequences = {
            row["entity_id"]: "".join(row["pdbx_seq_one_letter_code_can"].split())
            for row in cif_rows(self.cif, "_entity_poly")
        }
        for chain in protein_chains:
            self.assertEqual(chain["sequence"], source_sequences[chain["entity_id"]])
            self.assertEqual(chain["sequence_length"], len(chain["sequence"]))
        expected = {
            "primary": ("A", "F", "G"),
            "partner": ("B", "T", "U"),
        }
        for selection_name, (protein, ibp, heme) in expected.items():
            selection = self.structure["selections"][selection_name]
            self.assertEqual(selection["protein_label_asym_id"], protein)
            for key, label, component, number, count in [
                ("ibp", ibp, "IBP", "601", 15),
                ("heme", heme, "HEM", "602", 43),
            ]:
                instance = selection[key]
                self.assertEqual(instance["label_asym_id"], label)
                self.assertEqual(instance["auth_asym_id"], protein)
                self.assertEqual(instance["component_id"], component)
                self.assertEqual(instance["auth_seq_id"], number)
                self.assertEqual(instance["model"], "1")
                original_ids = {source_atom_id(atom) for atom in self.original_atoms
                                if atom["label_asym_id"] == label}
                self.assertEqual(len(instance["atom_ids"]), count)
                self.assertEqual(set(instance["atom_ids"]), original_ids)
        assembly = self.structure["assembly"]
        self.assertEqual(assembly["id"], "1")
        self.assertTrue(assembly["identity_in_source_frame"])
        for operation in assembly["operations"]:
            self.assertEqual(operation["matrix"], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
            self.assertEqual(operation["vector"], [0, 0, 0])
        included = {chain for generator in assembly["generators"]
                    for chain in generator["label_asym_ids"]}
        self.assertTrue({"A", "B", "F", "G", "T", "U"}.issubset(included))


class TestResidueNumbering(OriginalData):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.mapping = read_json("residue-mapping.json")
        cls.sequences = {"mouse": fasta_sequence("Q05769"),
                         "human": fasta_sequence("P35354")}

    def test_residues_preserve_source_numbering_and_atom_membership(self):
        source_scheme = {(row["asym_id"], row["seq_id"]): row
                         for row in cif_rows(self.cif, "_pdbx_poly_seq_scheme")}
        residues = self.mapping["residues"]
        self.assertEqual(len(residues), len(source_scheme))
        self.assertEqual({(r["label_asym_id"], r["label_seq_id"]) for r in residues},
                         set(source_scheme))
        atoms_by_residue = {}
        for atom in self.original_atoms:
            key = (atom["label_asym_id"], atom["label_seq_id"])
            atoms_by_residue.setdefault(key, []).append(atom)
        for residue in residues:
            key = (residue["label_asym_id"], residue["label_seq_id"])
            row = source_scheme[key]
            atoms = atoms_by_residue.get(key, [])
            with self.subTest(residue=residue["id"]):
                self.assertEqual(residue["id"], f"4ph9:{key[0]}:{key[1]}")
                self.assertEqual(residue["residue_name"], row["mon_id"])
                self.assertEqual(residue["poly_scheme_auth_seq_num"],
                                 nullable(row["auth_seq_num"]))
                self.assertEqual(residue["poly_scheme_pdb_seq_num"],
                                 nullable(row["pdb_seq_num"]))
                self.assertEqual(set(residue["coordinate_atom_ids"]),
                                 {source_atom_id(atom) for atom in atoms})
                if atoms:
                    self.assertEqual({atom["auth_seq_id"] for atom in atoms},
                                     {residue["auth_seq_id"]})

    def test_hotspots_match_observed_residue_names_and_reference_sequences(self):
        # Independently curated source/literature correspondence, not a blanket offset.
        expected = {
            "Arg120": ("ARG", "121", 106),
            "Tyr355": ("TYR", "356", 341),
            "Tyr385": ("TYR", "386", 371),
            "Ile/Val434": ("VAL", "435", 420),
            "His/Arg513": ("ARG", "514", 499),
            "Ile/Val523": ("VAL", "524", 509),
            "Ser530": ("SER", "531", 516),
        }
        one_letter = {"ARG": "R", "TYR": "Y", "VAL": "V", "SER": "S"}
        hotspots = self.mapping["hotspots"]
        self.assertEqual(len(hotspots), 14)
        self.assertEqual({(h["label_asym_id"], h["historical_id"]) for h in hotspots},
                         {(chain, name) for chain in ("A", "B") for name in expected})
        for hotspot in hotspots:
            residue_name, auth_number, reference_position = expected[hotspot["historical_id"]]
            with self.subTest(chain=hotspot["label_asym_id"], hotspot=hotspot["historical_id"]):
                self.assertEqual(hotspot["residue_name"], residue_name)
                self.assertEqual(hotspot["auth_seq_id"], auth_number)
                self.assertTrue(hotspot["mapping_unambiguous"])
                for reference in ("mouse", "human"):
                    position = hotspot[f"{reference}_position"]
                    self.assertEqual(position, reference_position)
                    self.assertEqual(self.sequences[reference][position - 1], one_letter[residue_name])
                observed = [self.original_by_id[atom_id] for atom_id in hotspot["atom_ids"]]
                self.assertTrue(observed)
                self.assertEqual({atom["label_comp_id"] for atom in observed}, {residue_name})
                self.assertEqual({atom["auth_seq_id"] for atom in observed}, {auth_number})
                self.assertEqual({atom["label_asym_id"] for atom in observed},
                                 {hotspot["label_asym_id"]})
                if hotspot["historical_id"] == "Arg120":
                    self.assertEqual(hotspot["poly_scheme_auth_seq_num"], "120")
                    self.assertNotEqual(hotspot["auth_seq_id"], hotspot["poly_scheme_auth_seq_num"])

    def test_native_mouse_mapping_follows_an_exact_source_sequence_match(self):
        """An exact substring provides an oracle independent of the alignment code."""
        construct = "".join(self.cif["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
        self.assertTrue(construct.startswith("HH"))
        native = construct[2:]
        mouse = self.sequences["mouse"]
        self.assertEqual(mouse.count(native), 1)
        native_start_zero_based = mouse.index(native)
        for reference, sequence in self.sequences.items():
            self.assertEqual(self.mapping["references"][reference]["sequence"], sequence)
        for residue in self.mapping["residues"]:
            label_index = int(residue["label_seq_id"])
            if label_index <= 2:
                self.assertTrue(residue["is_expression_tag"])
                for reference in ("mouse", "human"):
                    entry = residue["mapping"][reference]
                    self.assertEqual(entry["status"], "expression_tag")
                    self.assertIsNone(entry["position"])
                    self.assertGreater(len(entry["candidates"]), 1)
                continue
            expected_position = native_start_zero_based + label_index - 2
            entry = residue["mapping"]["mouse"]
            self.assertEqual(entry["position"], expected_position, residue["id"])
            self.assertEqual(entry["residue"], mouse[expected_position - 1])
            self.assertEqual(residue["residue_one_letter"], mouse[expected_position - 1])
            self.assertTrue(entry["identical"])
            human = residue["mapping"]["human"]
            self.assertEqual(human["residue"], self.sequences["human"][human["position"] - 1])


class TestLigandTopology(OriginalData):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.topology = read_json("ligand-topology.json")
        cls.ccd = {component: MMCIF2Dict(str(SOURCE / f"{component}.cif"))
                   for component in ("IBP", "HEM")}
        cls.ccd_atoms = {
            component: {atom["atom_id"]: atom for atom in cif_rows(cif, "_chem_comp_atom")
                        if atom["type_symbol"].upper() not in ("H", "D")}
            for component, cif in cls.ccd.items()
        }

    def test_all_four_instances_keep_deposited_atom_identity_and_coordinates(self):
        expected = {"F": ("IBP", "A", "601", 15), "T": ("IBP", "B", "601", 15),
                    "G": ("HEM", "A", "602", 43), "U": ("HEM", "B", "602", 43)}
        instances = self.topology["instances"]
        self.assertEqual(len(instances), 4)
        self.assertEqual({instance["label_asym_id"] for instance in instances}, set(expected))
        for instance in instances:
            label = instance["label_asym_id"]
            component, chain, number, count = expected[label]
            ccd_atoms = self.ccd_atoms[component]
            self.assertEqual(instance["instance_id"], f"4ph9:1:{label}:{component}:{number}")
            self.assertEqual(instance["component_id"], component)
            self.assertEqual(instance["auth_asym_id"], chain)
            self.assertEqual(instance["auth_seq_id"], number)
            self.assertEqual(instance["model"], "1")
            self.assertEqual(len(instance["atoms"]), count)
            self.assertEqual(len({atom["id"] for atom in instance["atoms"]}), count)
            self.assertEqual({atom["label_atom_id"] for atom in instance["atoms"]}, set(ccd_atoms))
            original_ids = {source_atom_id(atom) for atom in self.original_atoms
                            if atom["label_asym_id"] == label}
            self.assertEqual({atom["id"] for atom in instance["atoms"]}, original_ids)
            for atom in instance["atoms"]:
                original = self.original_by_id[atom["id"]]
                reference = ccd_atoms[atom["label_atom_id"]]
                with self.subTest(instance=label, atom=atom["id"]):
                    self.assertEqual(atom["source_atom_id"], original["id"])
                    self.assertEqual(atom["label_atom_id"], original["label_atom_id"])
                    self.assertEqual(atom["element"].upper(), reference["type_symbol"].upper())
                    self.assertEqual(atom["element"], original["type_symbol"])
                    self.assertEqual(atom["xyz"], source_xyz(original))
                    charge = None if reference["charge"] in MISSING else int(reference["charge"])
                    self.assertEqual(atom["ccd_formal_charge"], charge)
                    self.assertEqual(atom["ccd_formal_charge_raw"], reference["charge"])
                    original_charge = original["pdbx_formal_charge"]
                    expected_charge = None if original_charge in MISSING else int(original_charge)
                    self.assertEqual(atom["source_formal_charge"], expected_charge)
                    self.assertEqual(atom["ccd_aromatic"], reference["pdbx_aromatic_flag"] == "Y")

    def test_bonds_are_the_ccd_graph_mapped_to_existing_atoms(self):
        order_values = {"SING": 1, "DOUB": 2, "TRIP": 3, "AROM": 1.5}
        for instance in self.topology["instances"]:
            component = instance["component_id"]
            heavy_names = set(self.ccd_atoms[component])
            ccd_bonds = {
                frozenset((bond["atom_id_1"], bond["atom_id_2"])): bond
                for bond in cif_rows(self.ccd[component], "_chem_comp_bond")
                if {bond["atom_id_1"], bond["atom_id_2"]}.issubset(heavy_names)
            }
            atoms = {atom["id"]: atom for atom in instance["atoms"]}
            self.assertEqual(len(instance["bonds"]), len(ccd_bonds))
            actual_pairs = set()
            for bond in instance["bonds"]:
                self.assertIn(bond["a"], atoms)
                self.assertIn(bond["b"], atoms)
                first, second = atoms[bond["a"]], atoms[bond["b"]]
                pair = frozenset((first["label_atom_id"], second["label_atom_id"]))
                self.assertNotIn(pair, actual_pairs, "Duplicate chemical bond")
                actual_pairs.add(pair)
                self.assertEqual(set(bond["atom_names"]), set(pair))
                reference = ccd_bonds[pair]
                self.assertEqual(bond["order"], reference["value_order"])
                self.assertEqual(bond["numeric_order"], order_values[reference["value_order"]])
                self.assertEqual(bond["aromatic"], reference["pdbx_aromatic_flag"] == "Y")
                metal_flag = reference.get("pdbx_metal_coordination_flag")
                expected_metal = None if metal_flag is None or metal_flag in MISSING else metal_flag == "Y"
                self.assertEqual(bond["metal_coordination"], expected_metal)
                distance = math.dist(source_xyz(self.original_by_id[first["id"]]),
                                     source_xyz(self.original_by_id[second["id"]]))
                self.assertAlmostEqual(bond["length_angstrom"], distance, places=6)
            self.assertEqual(actual_pairs, set(ccd_bonds))

    def test_ibuprofen_is_s_in_the_actual_deposited_geometry(self):
        """Assign CIP from source coordinates and CCD bonds, with no ideal conformer."""
        ccd_atoms = self.ccd_atoms["IBP"]
        bonds = cif_rows(self.ccd["IBP"], "_chem_comp_bond")
        order_types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
                       "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}
        source_chiral_names = {name for name, atom in ccd_atoms.items()
                               if atom["pdbx_stereo_config"] == "S"}
        self.assertEqual(source_chiral_names, {"C6"})
        for instance in self.topology["instances"]:
            if instance["component_id"] != "IBP":
                continue
            molecule = Chem.RWMol()
            indices = {}
            for name, atom in ccd_atoms.items():
                rd_atom = Chem.Atom(atom["type_symbol"])
                rd_atom.SetFormalCharge(int(atom["charge"]))
                indices[name] = molecule.AddAtom(rd_atom)
            for bond in bonds:
                a, b = bond["atom_id_1"], bond["atom_id_2"]
                if a in indices and b in indices:
                    molecule.AddBond(indices[a], indices[b], order_types[bond["value_order"]])
            molecule = molecule.GetMol()
            Chem.SanitizeMol(molecule)
            source_by_name = {atom["label_atom_id"]: self.original_by_id[atom["id"]]
                              for atom in instance["atoms"]}
            conformer = Chem.Conformer(len(indices))
            for name, index in indices.items():
                conformer.SetAtomPosition(index, Point3D(*source_xyz(source_by_name[name])))
            molecule.AddConformer(conformer)
            Chem.RemoveStereochemistry(molecule)
            Chem.AssignAtomChiralTagsFromStructure(molecule, replaceExistingTags=True)
            Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)
            centers = {name: molecule.GetAtomWithIdx(index).GetProp("_CIPCode")
                       for name, index in indices.items()
                       if molecule.GetAtomWithIdx(index).HasProp("_CIPCode")}
            self.assertEqual(centers, {"C6": "S"}, instance["label_asym_id"])
            reported = instance["stereo"]
            self.assertEqual(reported["expected_cip"], "S")
            self.assertTrue(reported["passes"])
            self.assertEqual(reported["max_coordinate_change_angstrom"], 0.0)
            self.assertEqual({center["atom_name"]: center["cip"]
                              for center in reported["chiral_centers"]}, centers)
            for center in reported["chiral_centers"]:
                original = self.original_by_id[center["atom_id"]]
                self.assertEqual(original["label_atom_id"], center["atom_name"])
                self.assertEqual(original["label_asym_id"], instance["label_asym_id"])

    def test_sdf_export_retains_ids_coordinates_and_chemistry(self):
        instance = next(item for item in self.topology["instances"]
                        if item["label_asym_id"] == "F")
        path = DATA / instance["sdf_export"]["file"]
        molecules = list(Chem.SDMolSupplier(str(path), removeHs=False))
        self.assertEqual(len(molecules), 1)
        molecule = molecules[0]
        self.assertIsNotNone(molecule)
        self.assertEqual(molecule.GetNumAtoms(), 15)
        conformer = molecule.GetConformer()
        self.assertTrue(conformer.Is3D())
        mapping = json.loads(molecule.GetProp("ATOM_MAP_JSON"))
        self.assertEqual(len(mapping), 15)
        self.assertEqual({entry["atom_id"] for entry in mapping},
                         {atom["id"] for atom in instance["atoms"]})
        self.assertEqual({entry["sdf_index"] for entry in mapping}, set(range(1, 16)))
        names = {}
        for entry in mapping:
            index = entry["sdf_index"] - 1
            atom = molecule.GetAtomWithIdx(index)
            original = self.original_by_id[entry["atom_id"]]
            self.assertEqual(atom.GetProp("source_atom_id"), entry["atom_id"])
            self.assertEqual(atom.GetProp("ccd_atom_id"), original["label_atom_id"])
            self.assertEqual(entry["label_atom_id"], original["label_atom_id"])
            self.assertEqual(atom.GetSymbol().upper(), original["type_symbol"].upper())
            self.assertEqual(list(conformer.GetAtomPosition(index)), source_xyz(original))
            names[index] = original["label_atom_id"]
        ccd_bonds = {
            frozenset((bond["atom_id_1"], bond["atom_id_2"])): bond
            for bond in cif_rows(self.ccd["IBP"], "_chem_comp_bond")
            if {bond["atom_id_1"], bond["atom_id_2"]}.issubset(self.ccd_atoms["IBP"])
        }
        self.assertEqual(molecule.GetNumBonds(), len(ccd_bonds))
        self.assertEqual({frozenset((names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]))
                          for b in molecule.GetBonds()}, set(ccd_bonds))
        for bond in molecule.GetBonds():
            pair = frozenset((names[bond.GetBeginAtomIdx()], names[bond.GetEndAtomIdx()]))
            source = ccd_bonds[pair]
            self.assertEqual(bond.GetIsAromatic(), source["pdbx_aromatic_flag"] == "Y")
            if not bond.GetIsAromatic():
                self.assertEqual(bond.GetBondTypeAsDouble(), {"SING": 1, "DOUB": 2}[source["value_order"]])
        Chem.RemoveStereochemistry(molecule)
        Chem.AssignAtomChiralTagsFromStructure(molecule, replaceExistingTags=True)
        Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)
        centers = {names[atom.GetIdx()]: atom.GetProp("_CIPCode")
                   for atom in molecule.GetAtoms() if atom.HasProp("_CIPCode")}
        self.assertEqual(centers, {"C6": "S"})


class TestNoInventedPredictionScores(unittest.TestCase):
    def test_experimental_package_has_no_numeric_prediction_scores(self):
        forbidden_scores = {"plddt", "ptm", "iptm", "affinity_pred_value",
                            "affinity_probability_binary", "affinity_probability",
                            "affinity_log10_ic50", "docking_score", "binding_probability",
                            "affinity_prediction", "prediction_confidence", "experimental_inhibition"}

        def visit(value, location):
            if isinstance(value, dict):
                for key, item in value.items():
                    path = f"{location}.{key}"
                    if key.lower() in forbidden_scores:
                        self.assertIsNone(item, f"Experimental reference has an invented score: {path}")
                    visit(item, path)
            elif isinstance(value, list):
                for index, item in enumerate(value):
                    visit(item, f"{location}[{index}]")

        for filename in ("structure.json", "residue-mapping.json", "ligand-topology.json", "manifest.json"):
            visit(read_json(filename), filename)


class TestSourceProvenance(unittest.TestCase):
    def test_source_manifests_cover_and_authenticate_the_original_inputs(self):
        records = []
        for filename in ("source-manifest.json", "chemistry-source-manifest.json"):
            records.extend(json.loads((SOURCE / filename).read_text(encoding="utf-8"))["sources"])
        expected = {"4PH9.cif", "P35354.fasta", "Q05769.fasta", "IBP.cif", "HEM.cif",
                    "4ph9_validation.xml.gz"}
        self.assertEqual({record["file"] for record in records}, expected)
        self.assertEqual(len(records), len(expected), "A source has duplicate provenance entries")
        for record in records:
            with self.subTest(source=record["file"]):
                original = (SOURCE / record["file"]).read_bytes()
                self.assertEqual(record["bytes"], len(original))
                self.assertEqual(record["sha256"], hashlib.sha256(original).hexdigest())
                self.assertTrue(record["url"].startswith("https://"))
                self.assertTrue(record.get("retrieved_at") or record.get("retrieved_utc"))

    def test_package_manifest_authenticates_sources_outputs_and_builders(self):
        manifest = read_json("manifest.json")
        self.assertEqual(manifest["method"], "experimental_xray_structure")
        self.assertEqual(manifest["species"]["uniprot"], "Q05769")
        self.assertEqual(manifest["status"]["viewer_integration"], "not_yet_implemented")
        self.assertEqual(manifest["status"]["author_acceptance"], "pending")
        self.assertEqual({record["file"] for record in manifest["generated_files"]},
                         set(GENERATED_FILES) - {"manifest.json"})
        self.assertEqual(len(manifest["generated_files"]), 5)
        source_catalogue = []
        for filename in ("source-manifest.json", "chemistry-source-manifest.json"):
            source_catalogue.extend(json.loads((SOURCE / filename).read_text())["sources"])
        declared_sources = {record["file"]: record for record in manifest["source_files"]}
        self.assertEqual(set(declared_sources), {"source/" + record["file"] for record in source_catalogue})
        self.assertEqual(len(manifest["source_files"]), len(source_catalogue))
        for source in source_catalogue:
            record = declared_sources["source/" + source["file"]]
            for field in ("bytes", "sha256", "url"):
                self.assertEqual(record[field], source[field])
        for group in ("generated_files", "source_files", "source_manifests"):
            for record in manifest[group]:
                contents = (DATA / record["file"]).read_bytes()
                self.assertEqual(record["sha256"], hashlib.sha256(contents).hexdigest(), record["file"])
                if "bytes" in record:
                    self.assertEqual(record["bytes"], len(contents), record["file"])
        self.assertEqual({record["file"] for record in manifest["source_manifests"]},
                         {"source/source-manifest.json", "source/chemistry-source-manifest.json"})
        self.assertEqual({record["file"] for record in manifest["generator"]["scripts"]},
                         {"scripts/build_reference_4ph9.py", "scripts/cox_data/build_structure.py",
                          "scripts/cox_data/chemistry.py"})
        for record in manifest["generator"]["scripts"]:
            self.assertEqual(record["sha256"], hashlib.sha256((ROOT / record["file"]).read_bytes()).hexdigest())

    def test_deposited_validation_findings_are_preserved(self):
        original = ET.fromstring(gzip.decompress((SOURCE / "4ph9_validation.xml.gz").read_bytes()))
        entry = original.find("Entry")
        self.assertIsNotNone(entry)
        report = read_json("validation.json")
        source_validation = report["source_validation"]
        self.assertTrue(report["source_geometry_findings_preserved"])
        self.assertEqual(source_validation["entry_revision_date"], entry.get("PDB-revision-date"))
        self.assertEqual(source_validation["entry_revision_number"], entry.get("PDB-revision-number"))
        instances = source_validation["instances"]
        self.assertEqual({instance["label_asym_id"] for instance in instances}, {"F", "T", "G", "U"})
        self.assertEqual(len(instances), 4)
        for instance in instances:
            matches = [node for node in original.iter("ModelledSubgroup")
                       if (node.get("said"), node.get("chain"), node.get("resnum"), node.get("resname"), node.get("model"))
                       == (instance["label_asym_id"], instance["auth_asym_id"], instance["auth_seq_id"], instance["component_id"], "1")]
            self.assertEqual(len(matches), 1)
            node = matches[0]
            self.assertEqual(instance["RSCC"], float(node.get("rscc")))
            self.assertEqual(instance["RSR"], float(node.get("rsr")))
            self.assertEqual(instance["average_occupancy"], float(node.get("avgoccu")))
            self.assertEqual(instance["atoms_in_density_validation"], int(node.get("NatomsEDS")))
            annotations = [{"type": child.tag, "attributes": dict(child.attrib)} for child in node]
            self.assertTrue(annotations, "The source findings must not be silently dropped")
            self.assertEqual(instance["geometry_annotations"], annotations)
            self.assertEqual(instance["geometry_annotation_counts"], dict(Counter(child.tag for child in node)))


class TestReproducibleBuild(unittest.TestCase):
    def test_fresh_build_is_byte_identical_without_touching_reviewed_outputs(self):
        reviewed = {name: (DATA / name).read_bytes() for name in GENERATED_FILES}
        with tempfile.TemporaryDirectory(prefix="cox-reference-rebuild-") as directory:
            rebuilt = Path(directory) / "output"
            result = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "build_reference_4ph9.py"),
                 "--source-dir", str(SOURCE), "--output-dir", str(rebuilt)],
                cwd=ROOT, text=True, capture_output=True, timeout=60,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for name, expected in reviewed.items():
                self.assertTrue((rebuilt / name).read_bytes() == expected, f"Fresh build differs: {name}")
                self.assertTrue((DATA / name).read_bytes() == expected, f"Reviewed output was altered: {name}")

    def test_changed_source_byte_fails_before_existing_outputs_are_replaced(self):
        reviewed = {name: (DATA / name).read_bytes() for name in GENERATED_FILES}
        with tempfile.TemporaryDirectory(prefix="cox-reference-corruption-") as directory:
            source = Path(directory) / "source"
            destination = Path(directory) / "output"
            shutil.copytree(SOURCE, source)
            destination.mkdir()
            for name, contents in reviewed.items():
                (destination / name).write_bytes(contents)
            path = source / "4PH9.cif"
            corrupted = bytearray(path.read_bytes())
            position = corrupted.index(b"4PH9")
            corrupted[position] = ord("3")  # Same size; checksum, not merely size, must catch this.
            path.write_bytes(corrupted)
            result = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "build_reference_4ph9.py"),
                 "--source-dir", str(source), "--output-dir", str(destination)],
                cwd=ROOT, text=True, capture_output=True, timeout=60,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Source integrity check failed: 4PH9.cif", result.stdout + result.stderr)
            for name, expected in reviewed.items():
                self.assertTrue((destination / name).read_bytes() == expected,
                                f"Rejected input replaced an existing output: {name}")
                self.assertTrue((DATA / name).read_bytes() == expected,
                                f"Rejected input changed reviewed data: {name}")


if __name__ == "__main__":
    unittest.main()
