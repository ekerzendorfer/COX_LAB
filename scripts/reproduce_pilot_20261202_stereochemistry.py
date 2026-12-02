"""Independent read-only chirality check of the untouched pilot return.

No returned pickle is opened. Original XYZ are used without fitting, rotation,
reflection, minimization, or coordinate repair. Only a separate JSON is written.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shlex

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

parser = argparse.ArgumentParser(description="Reproduce the independent stereochemical finding for the original 20261202 pilot. This is a fixed-case audit, not a general model validator.")
parser.add_argument("--run-directory", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
ORIGINAL = args.run_directory.resolve()
if args.output.resolve().is_relative_to(ORIGINAL):
    parser.error("The review output must remain outside the original run directory.")
if json.loads((ORIGINAL / "run-manifest.json").read_text()).get("run_id") != "20261202T211155Z-d6261d9c":
    parser.error("This reproducer requires the original 20261202T211155Z-d6261d9c pilot.")
RESULT = ORIGINAL / 'run/boltz_results_input'
SDF = ORIGINAL / 'chemistry/parsed-LIG1.sdf'
CIF = RESULT / 'predictions/input/input_model_0.cif'
STRUCTURE = RESULT / 'processed/structures/input.npz'
CONSTRAINTS = RESULT / 'processed/constraints/input.npz'
SOURCES = [SDF, CIF, STRUCTURE, CONSTRAINTS]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

original_hashes = {str(p.relative_to(ORIGINAL)): sha(p) for p in SOURCES}

# Parse the actual atom-site loop, not chain-name or coordinate assumptions.
lines = CIF.read_text().splitlines()
start = next(i for i, line in enumerate(lines) if line.startswith('_atom_site.'))
header = []
i = start
while lines[i].startswith('_atom_site.'):
    header.append(lines[i].split('.', 1)[1])
    i += 1
rows = []
while i < len(lines) and not lines[i].startswith('#'):
    fields = shlex.split(lines[i])
    assert len(fields) == len(header), 'Unexpected atom-loop layout'
    rows.append(dict(zip(header, fields)))
    i += 1
assert len(rows) == 4530
drug_rows = [r for r in rows if r['label_asym_id'] == 'L']
assert len(drug_rows) == 15
assert {r['label_comp_id'] for r in drug_rows} == {'LIG1'}
assert {r['label_alt_id'] for r in drug_rows} <= {'.', '?'}
by_name = {r['label_atom_id']: r for r in drug_rows}
assert len(by_name) == 15

with np.load(STRUCTURE, allow_pickle=False) as archive:
    # Select typed arrays only; do not load optional pocket object payload.
    atoms = archive['atoms']
    chains = archive['chains']
    bonds = archive['bonds']
    residues = archive['residues']
chain = [c for c in chains if str(c['name']) == 'L']
assert len(chain) == 1
chain = chain[0]
assert int(chain['asym_id']) == 1 and int(chain['atom_num']) == 15
offset = int(chain['atom_idx'])
names = [str(a['name']) for a in atoms[offset:offset + 15]]
assert len(set(names)) == 15 and set(names) == set(by_name)
predicted_xyz = np.array([[float(by_name[n][key]) for key in ['Cartn_x', 'Cartn_y', 'Cartn_z']] for n in names])
assert np.isfinite(predicted_xyz).all()

supplier = Chem.SDMolSupplier(str(SDF), sanitize=True, removeHs=False)
input_molecules = list(supplier)
assert len(input_molecules) == 1 and input_molecules[0] is not None
source = input_molecules[0]
assert source.GetNumAtoms() == source.GetNumHeavyAtoms() == 15
assert source.GetNumConformers() == 1
assert Chem.GetFormalCharge(source) == -1
input_xyz = np.array(source.GetConformer().GetPositions())
for idx, atom in enumerate(source.GetAtoms()):
    assert atom.GetSymbol().upper() == by_name[names[idx]]['type_symbol'].upper()

types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE, 4: Chem.BondType.AROMATIC}
reverse_types = {v: k for k, v in types.items()}
npz_edges = set()
for bond in bonds:
    if int(bond['chain_1']) == int(bond['chain_2']) == 1:
        a = int(bond['atom_1']) - offset
        b = int(bond['atom_2']) - offset
        assert 0 <= a < 15 and 0 <= b < 15
        npz_edges.add((min(a, b), max(a, b), int(bond['type'])))
sdf_edges = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), reverse_types[b.GetBondType()]) for b in source.GetBonds()}
assert npz_edges == sdf_edges and len(npz_edges) == 15

# Build a second graph directly from typed NPZ bonds and CIF elements. Only
# formal charge / explicit-H metadata come from the validated matching SDF.
# No source stereotag, parity, CIP property, or conformer can survive this path.
builder = Chem.RWMol()
for idx, name in enumerate(names):
    atom = Chem.Atom(by_name[name]['type_symbol'].capitalize())
    old = source.GetAtomWithIdx(idx)
    atom.SetFormalCharge(old.GetFormalCharge())
    atom.SetNumExplicitHs(old.GetNumExplicitHs())
    atom.SetNoImplicit(old.GetNoImplicit())
    builder.AddAtom(atom)
for a, b, bond_type in sorted(npz_edges):
    builder.AddBond(a, b, types[bond_type])
    if bond_type == 4:
        builder.GetAtomWithIdx(a).SetIsAromatic(True)
        builder.GetAtomWithIdx(b).SetIsAromatic(True)
fresh_graph = builder.GetMol()
Chem.SanitizeMol(fresh_graph)
assert all(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for a in fresh_graph.GetAtoms())
assert Chem.MolToSmiles(fresh_graph, isomericSmiles=False) == Chem.MolToSmiles(source, isomericSmiles=False)

def from_xyz(graph, xyz, method):
    mol = Chem.Mol(graph)
    Chem.RemoveStereochemistry(mol)
    mol.RemoveAllConformers()
    for atom in mol.GetAtoms():
        for key in ['molParity', '_CIPCode', '_CIPRank', '_ChiralityPossible', '_NonExplicit3DChirality']:
            if atom.HasProp(key):
                atom.ClearProp(key)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for idx, point in enumerate(xyz):
        conf.SetAtomPosition(idx, [float(v) for v in point])
    mol.AddConformer(conf, assignId=True)
    if method == 'stereochemistry_from_3d':
        Chem.AssignStereochemistryFrom3D(mol, confId=0, replaceExistingTags=True)
    elif method == 'atom_tags_from_structure':
        Chem.AssignAtomChiralTagsFromStructure(mol, confId=0, replaceExistingTags=True)
    else:
        raise ValueError(method)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    found = [{'index': a.GetIdx(), 'atom_name': names[a.GetIdx()], 'cip': a.GetProp('_CIPCode'), 'total_hydrogens': a.GetTotalNumHs()} for a in mol.GetAtoms() if a.HasProp('_CIPCode')]
    return {'centres': found, 'canonical_isomeric_smiles': Chem.MolToSmiles(mol)}

routes = {}
for graph_name, graph in [('source_graph_cleared', source), ('fresh_npz_graph', fresh_graph)]:
    for coordinate_name, xyz in [('input_sdf_xyz', input_xyz), ('original_predicted_cif_xyz', predicted_xyz)]:
        for method in ['stereochemistry_from_3d', 'atom_tags_from_structure']:
            routes[f'{graph_name}/{coordinate_name}/{method}'] = from_xyz(graph, xyz, method)

# Locate the centre and each substituent by connectivity, not a supplied index.
candidates = []
for atom in fresh_graph.GetAtoms():
    if atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 1 or atom.GetDegree() != 3:
        continue
    ns = list(atom.GetNeighbors())
    carboxyl = [n for n in ns if sum(x.GetAtomicNum() == 8 for x in n.GetNeighbors()) == 2]
    aryl = [n for n in ns if n.GetIsAromatic()]
    methyl = [n for n in ns if n.GetAtomicNum() == 6 and n.GetDegree() == 1 and n.GetTotalNumHs() == 3]
    if len(carboxyl) == len(aryl) == len(methyl) == 1:
        candidates.append((atom.GetIdx(), carboxyl[0].GetIdx(), aryl[0].GetIdx(), methyl[0].GetIdx()))
assert len(candidates) == 1
centre, carboxyl, aryl, methyl = candidates[0]
priorities = [carboxyl, aryl, methyl]
volumes = {}
for label, xyz in [('input_sdf_xyz', input_xyz), ('original_predicted_cif_xyz', predicted_xyz)]:
    matrix = np.array([xyz[idx] - xyz[centre] for idx in priorities])
    determinant = float(np.linalg.det(matrix))
    volumes[label] = {'signed_heavy_vector_determinant_A3': determinant,
                      'absolute_tetrahedron_volume_A3': abs(determinant) / 6,
                      'centre_heavy_bond_lengths_A': np.linalg.norm(matrix, axis=1).tolist()}
assert volumes['input_sdf_xyz']['signed_heavy_vector_determinant_A3'] * volumes['original_predicted_cif_xyz']['signed_heavy_vector_determinant_A3'] < 0

with np.load(CONSTRAINTS, allow_pickle=False) as archive:
    constraints = archive['chiral_atom_constraints']
constraint_evidence = [{'global_atom_indices': [int(i) for i in c['atom_idxs']],
                       'ligand_local_indices': [int(i) - offset for i in c['atom_idxs']],
                       'atom_names': [str(atoms[int(i)]['name']) for i in c['atom_idxs']],
                       'is_reference': bool(c['is_reference']), 'is_r': bool(c['is_r'])}
                      for c in constraints]
assert len(constraint_evidence) == 1
assert constraint_evidence[0]['ligand_local_indices'] == [carboxyl, aryl, methyl, centre]

for route, value in routes.items():
    assert len(value['centres']) == 1 and value['centres'][0]['index'] == centre
    expected = 'S' if '/input_sdf_xyz/' in route else 'R'
    assert value['centres'][0]['cip'] == expected
assert original_hashes == {str(p.relative_to(ORIGINAL)): sha(p) for p in SOURCES}

report = {
    'scope': 'Independent read-only stereochemical review; no alignment, coordinate changes, optimization, or returned pickle execution',
    'original_source_sha256': original_hashes,
    'versions': {'rdkit': rdBase.rdkitVersion, 'numpy': np.__version__},
    'mapping_checks': {'same_15_heavy_atoms': True, 'same_atom_elements': True,
                       'exact_npz_sdf_bond_graph_identity': True,
                       'original_cif_chain': 'L', 'original_cif_component': 'LIG1',
                       'npz_global_atom_offset': offset, 'npz_atom_names': names},
    'stereocentre': {'local_index': centre, 'atom_name': names[centre],
                    'heavy_substituents_in_CIP_priority_order': [{'role': role, 'local_index': idx, 'atom_name': names[idx]} for role, idx in zip(['carboxylate carbon', 'aryl carbon', 'methyl carbon'], priorities)],
                    'fourth_substituent': 'one implicit hydrogen'},
    'independent_assignment_routes': routes,
    'signed_geometry_comparison': volumes,
    'processed_chiral_constraint': constraint_evidence,
    'conclusion': 'Input SDF XYZ and assigned input chemistry are S; unchanged predicted CIF XYZ encode R at the same unique centre. This is a genuine stereochemical inversion in the saved prediction, not an atom-order, hydrogen-removal, alignment, or stale-stereotag artefact.',
    'scientific_release': 'blocked_for_declared_S_ibuprofen_reference_comparison',
    'originals_unchanged': True,
}
output = args.output.resolve()
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
print(json.dumps(report, indent=2, ensure_ascii=False))
