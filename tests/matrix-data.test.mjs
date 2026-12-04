/** Source/identity invariants for the eight reviewed matrix datasets. */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  decodeMatrix, checkedMatrixState, CASE_IDS, DEFAULT_MATRIX_STATE, MATRIX_VERSION,
  caseFor, datasetFor, selectedDataset, ligandInstance, matrixContact, matrixCaption, matrixMarkdown,
} from '../web/matrix-data.mjs';

const root = new URL('../', import.meta.url);
const packed = JSON.parse(readFileSync(new URL('data/matrix-comparison/v0.5b/matrix.json', root), 'utf8'));
const data = decodeMatrix(packed);
const state = (caseId, source = 'prediction', overrides = {}) => ({ ...DEFAULT_MATRIX_STATE, caseId, source, ...overrides });
const changed = (mutate) => { const copy = structuredClone(packed); mutate(copy); return copy; };

test('four cases own eight complete variable source inventories in one declared proper frame', () => {
  assert.equal(MATRIX_VERSION, '0.5c');
  assert.deepEqual(data.cases.map((entry) => entry.id).sort(), [...CASE_IDS].sort());
  assert.equal(data.frame.id, '4ph9:deposited');
  assert.equal(data.frame.ligand_refit, false);
  const expected = {
    'cox2-ibuprofen-experiment': [4472, 15, 4530], 'cox2-ibuprofen-prediction': [4472, 15, 4530],
    'cox2-celecoxib-experiment': [4474, 26, 4543], 'cox2-celecoxib-prediction': [4472, 26, 4541],
    'cox1-ibuprofen-experiment': [4477, 15, 4535], 'cox1-ibuprofen-prediction': [4461, 15, 4519],
    'cox1-celecoxib-experiment': [4371, 26, 4440], 'cox1-celecoxib-prediction': [4461, 26, 4530],
  };
  for (const dataset of data.datasets) {
    const [protein, drug, total] = expected[dataset.id];
    assert.equal(dataset.structure.atoms.length, total);
    assert.equal(dataset.inventory.protein_heavy_atoms, protein);
    assert.equal(dataset.inventory.ligand_heavy_atoms, drug);
    assert.equal(dataset.inventory.heme_heavy_atoms, 43);
    assert.equal(ligandInstance(dataset).atoms.length, drug);
    assert.equal(ligandInstance(dataset, 'HEM').atoms.length, 43);
    assert.equal(selectedDataset(data, state(dataset.case_id, dataset.role)), dataset);
    assert.equal(dataset.alignment.reflection, false);
    assert.equal(dataset.alignment.ligand_refit, false);
    assert.equal(dataset.alignment.coordinate_repair, false);
    assert.ok(Math.abs(dataset.alignment.rotation_determinant - 1) < 1e-8);
    if (dataset.role === 'experiment') {
      assert.equal(dataset.pose_rmsd_angstrom, null);
      assert.equal(dataset.review_status, 'experimental_reference');
      assert.equal(dataset.source.auth_chain, 'A');
    } else assert.equal(dataset.pose_rmsd_angstrom, caseFor(data, dataset.case_id).pose_rmsd_angstrom);
  }
});

test('decoding creates independent exact atom coordinates, graphs and source-scoped IDs', () => {
  const allIds = new Set();
  for (let i = 0; i < data.datasets.length; i++) {
    const dataset = data.datasets[i], table = packed.datasets[i].structure;
    for (let j = 0; j < dataset.structure.atoms.length; j++) {
      const atom = dataset.structure.atoms[j];
      assert.deepEqual(atom.xyz, table.atom_rows[j].at(-1));
      assert.notStrictEqual(atom.xyz, table.atom_rows[j].at(-1));
      assert.notStrictEqual(atom.xyz, dataset.structure.atom_rows[j].at(-1));
      assert.ok(atom.id.startsWith(dataset.id + ':'));
      assert.ok(!allIds.has(atom.id));
      allIds.add(atom.id);
      assert.strictEqual(dataset.byId.get(atom.id), atom);
    }
    for (const instance of dataset.topology.instances) {
      assert.notStrictEqual(instance, packed.datasets[i].topology.instances.find((row) => row.component_id === instance.component_id));
      for (const atom of instance.atoms) assert.deepEqual(atom.xyz, dataset.byId.get(atom.id).xyz);
    }
  }
  assert.equal(allIds.size, Object.values(data.datasets).reduce((sum, ds) => sum + ds.inventory.total_atoms, 0));
});

test('contact correspondence and site523 use source-owned actual atoms and separately mapped numbering', () => {
  for (const caseId of CASE_IDS) {
    const entry = caseFor(data, caseId);
    const reference = datasetFor(data, entry.experiment_id), prediction = datasetFor(data, entry.prediction_id);
    assert.deepEqual(prediction.contacts.map((row) => row.id), reference.contacts.map((row) => row.id));
    for (const dataset of [reference, prediction]) {
      for (const row of dataset.contacts) {
        const contact = matrixContact(dataset, row.id);
        assert.ok(contact.atomA.id.startsWith(dataset.id + ':'));
        assert.ok(contact.atomB.id.startsWith(dataset.id + ':'));
        assert.equal(contact.atomA.group, 'ATOM');
        assert.equal(contact.atomB.group, 'HETATM');
        assert.ok(Math.abs(contact.distance - row.distance_angstrom) < 1e-12);
        assert.ok(dataset.mapping.hotspots.find((hotspot) => hotspot.id === contact.hotspot_id).atom_ids.includes(contact.atomA.id));
      }
      const site = dataset.mapping.hotspots.find((row) => row.id === 'site523');
      assert.equal(site.residue_name, caseId.startsWith('cox1') ? 'ILE' : 'VAL');
      assert.ok(site.atom_ids.every((id) => dataset.byId.get(id).label_comp_id === site.residue_name));
      assert.ok(Number.isInteger(site.uniprot_position));
      assert.ok(site.uniprot_accession.length > 3);
      assert.equal(dataset.chirality.observed, caseId.endsWith('ibuprofen') ? 'S' : 'achiral');
    }
  }
  assert.equal(datasetFor(data, 'cox1-celecoxib-prediction').source.species, 'Mus musculus');
  assert.equal(datasetFor(data, 'cox1-celecoxib-experiment').source.species, 'Ovis aries');
});

test('invalid role, species, reference, input chirality, transforms and experimental scores are rejected', () => {
  const mutations = [
    (x) => { x.schema_version = 'cox-comparison-v04d'; },
    (x) => { x.datasets[1].source.species = 'Homo sapiens'; },
    (x) => { x.cases[2].pdb_id = '4PH9'; },
    (x) => { x.datasets[0].role = 'prediction'; },
    (x) => { x.datasets[0].pose_rmsd_angstrom = .7; },
    (x) => { x.datasets[0].confidence_score = .9; },
    (x) => { x.datasets[1].pose_rmsd_angstrom += .01; },
    (x) => { x.datasets[1].alignment.rotation[0] = x.datasets[1].alignment.rotation[0].map((v) => -v); },
    (x) => { x.datasets[1].alignment.rotation[0][0] += .01; },
    (x) => { x.datasets[1].alignment.ligand_refit = true; },
    (x) => { x.datasets[1].alignment.coordinate_repair = true; },
    (x) => { x.datasets[1].alignment.rotation_determinant = -1; },
    (x) => { x.datasets[1].chirality.observed = 'R'; },
    (x) => { x.datasets[1].chirality.center_atom_id = x.datasets[1].contacts[0].protein_atom_id; },
    (x) => { x.datasets[3].chirality.center_atom_id = x.datasets[3].topology.instances[0].atoms[0].id; },
  ];
  for (const mutate of mutations) assert.throws(() => decodeMatrix(changed(mutate)));
});

test('cross-source contact/graph identity, damaged geometry, missing molecules and false site mappings are rejected', () => {
  const mutations = [
    (x) => { x.datasets[1].contacts[0].protein_atom_id = x.datasets[0].contacts[0].protein_atom_id; },
    (x) => { x.datasets[1].contacts[0].distance_angstrom += .1; },
    (x) => { x.datasets[1].contacts[1].id = x.datasets[1].contacts[0].id; },
    (x) => { x.datasets[1].topology.instances[0].bonds[0].a = x.datasets[0].topology.instances[0].atoms[0].id; },
    (x) => { x.datasets[1].topology.instances[0].atoms[0].xyz[0] += .000001; },
    (x) => { x.datasets[1].structure.atom_rows[0].at(-1)[0] = Number.NaN; },
    (x) => { x.datasets[1].inventory.total_atoms--; },
    (x) => { x.datasets[1].topology.instances.pop(); },
    (x) => { x.datasets[1].mapping.hotspots.find((row) => row.id === 'site523').residue_name = 'ILE'; },
    (x) => { x.datasets[1].mapping.hotspots.find((row) => row.id === 'site523').atom_ids = x.datasets[0].mapping.hotspots[0].atom_ids; },
  ];
  for (const mutate of mutations) assert.throws(() => decodeMatrix(changed(mutate)));
});

test('state validation accepts only explicit four-case controls and rejects arbitrary source IDs', () => {
  for (const caseId of CASE_IDS) for (const source of ['prediction', 'experiment']) assert.deepEqual(checkedMatrixState(state(caseId, source)), state(caseId, source));
  assert.throws(() => checkedMatrixState({ ...DEFAULT_MATRIX_STATE, datasetId: 'run1' }));
  assert.throws(() => checkedMatrixState({ ...DEFAULT_MATRIX_STATE, source: 'run2' }));
  assert.throws(() => checkedMatrixState({ ...DEFAULT_MATRIX_STATE, contactId: '../contact' }));
  assert.throws(() => checkedMatrixState({ ...DEFAULT_MATRIX_STATE, focus: 'scores' }));
  assert.throws(() => matrixContact(data.datasets[0], 'his90'));
  assert.throws(() => caseFor(data, 'cox2-aspirin'));
});

test('exports name the active combination/species/source and distinguish pose geometry from inhibition', () => {
  for (const dataset of data.datasets) {
    const selection = state(dataset.case_id, dataset.role, { contactId: dataset.contacts[0].id });
    const caption = matrixCaption(data, selection), entry = caseFor(data, dataset.case_id);
    assert.ok(caption.includes(entry.label));
    assert.ok(caption.includes(dataset.source.run_id || dataset.source.pdb_id));
    assert.ok(caption.includes(dataset.source.mmcif.sha256));
    assert.ok(caption.includes(entry.scientific_review.sha256));
    assert.ok(caption.includes(dataset.contacts[0].protein_atom_name));
    assert.ok(caption.includes(dataset.contacts[0].ligand_atom_name));
    assert.match(caption, /belegen keine Bindungsstärke, Enzymhemmung oder Selektivität/);
    if (dataset.role === 'prediction') assert.match(caption, /Dünne goldene Stäbe: experimenteller Wirkstoff derselben Kombination/);
    else assert.doesNotMatch(caption, /Dünne goldene/);
    if (dataset.case_id.startsWith('cox1')) assert.match(caption, /Schaf/);
    const markdown = matrixMarkdown(data, selection, 'Meine Hypothese bleibt zu prüfen.');
    assert.match(markdown, /Meine Hypothese bleibt zu prüfen/);
    assert.match(markdown, /bilden keine Rangliste/);
    assert.match(markdown, /weder einen berechneten Eintrittsweg noch molekulare Zeit/);
    for (const caseId of CASE_IDS) assert.ok(markdown.includes(caseFor(data, caseId).label));
  }
  assert.match(matrixMarkdown(data, DEFAULT_MATRIX_STATE), /Noch keine eigene Notiz/);
  assert.throws(() => matrixMarkdown(data, DEFAULT_MATRIX_STATE, 'a'.repeat(10001)));
});
