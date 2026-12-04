/** Real pinned parser/GLModel, recording scene. This does not assert WebGL pixels. */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import vm from 'node:vm';
import { decodeMethods, decodeAf3, methodDataset, methodContact, methodLigand,
  checkedMethodsState, DEFAULT_METHODS_STATE, AF3_SHA256, COMPARISON_SHA256 } from '../web/methods-data.mjs';
import { createMethodsViewer } from '../web/methods-viewer.mjs';

const root = new URL('../', import.meta.url);
const read = (file) => readFileSync(new URL(file, root), 'utf8');
const comparisonText = read('data/comparison/v0.4d/comparison.json'), af3Text = read('data/af3/v0.5d/af3.json');
const packed = JSON.parse(af3Text), comparison = JSON.parse(comparisonText);
const data = decodeMethods(comparison, packed);
const state = (datasetId, overrides = {}) => ({ ...DEFAULT_METHODS_STATE, datasetId, ...overrides });
const point = (atom) => ({ x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2] });

test('separate AF3 decoder preserves neutral chemistry, distinct source ids and all delivered samples', () => {
  assert.equal(createHash('sha256').update(af3Text).digest('hex'), AF3_SHA256);
  assert.equal(createHash('sha256').update(comparisonText).digest('hex'), COMPARISON_SHA256);
  assert.deepEqual(data.datasets.map((dataset) => dataset.id), ['experiment', 'run2', 'af3']);
  const af3 = methodDataset(data, 'af3');
  assert.equal(af3.structure.atoms.length, 4531);
  assert.equal(af3.structure.atoms.filter((atom) => atom.label_atom_id === 'OXT').length, 1);
  assert.equal(af3.chemistry.formal_charge, 0);
  assert.equal(af3.pose_rmsd_angstrom, 0.29074080913799644);
  assert.equal(af3.strict_neutral_pose_rmsd_angstrom, 0.8503517216549503);
  assert.deepEqual(data.af3.all_models.map((model) => model.index), [0, 1, 2, 3, 4]);
  assert.equal(af3.source.model_index, 0);
  assert.ok(data.af3.all_models.some((model) => model.common_heavy_atom_geometry_rmsd_angstrom < af3.pose_rmsd_angstrom), 'the displayed result is not cherry-picked by closest reference match');
  const referenceGraph = methodLigand(methodDataset(data, 'experiment')).bonds.map((bond) => [bond.atom_names, bond.numeric_order]);
  assert.deepEqual(methodLigand(af3).bonds.map((bond) => [bond.atom_names, bond.numeric_order]), referenceGraph);
  assert.equal(JSON.stringify(packed), JSON.stringify(JSON.parse(af3Text)), 'decode never normalizes source chemistry in place');
});

test('AF3 decoding rejects altered identity, charge, oxygen mapping, measurements and sample selection', () => {
  for (const change of [
    (copy) => { copy.dataset.id = 'run2'; },
    (copy) => { copy.dataset.source.model_index = 3; },
    (copy) => { copy.dataset.chemistry.formal_charge = -1; },
    (copy) => { copy.dataset.contacts[0].ligand_atom_name = 'O2'; },
    (copy) => { copy.dataset.contacts[0].distance_angstrom += .01; },
    (copy) => { copy.dataset.structure.atoms[0].xyz[0] = NaN; },
    (copy) => { copy.all_models.reverse(); },
    (copy) => { copy.dataset.strict_neutral_pose_rmsd_angstrom = copy.dataset.pose_rmsd_angstrom; },
  ]) {
    const copy = structuredClone(packed); change(copy); assert.throws(() => decodeAf3(copy));
  }
  assert.throws(() => checkedMethodsState(state('run1')));
});

const sandbox = { console, TextDecoder, TextEncoder, setTimeout, clearTimeout, URL, Blob,
  document: {}, navigator: { userAgent: 'node-methods-adapter-test' } };
sandbox.window = sandbox; sandbox.self = sandbox;
vm.runInNewContext(read('vendor/3dmol-3.0.0.min.js'), sandbox, { filename: '3dmol-3.0.0.min.js' });
const realMol = sandbox['3Dmol'];

function harness() {
  const canvas = { addEventListener() {}, removeEventListener() {}, remove() {} };
  const element = { querySelectorAll: () => [canvas], querySelector: () => canvas };
  const scene = {
    models: [], shapes: [], labels: [], view: [0, 0, 0, 1, 0, 0, 0, 1],
    addModel() { const model = new realMol.GLModel(this.models.length); this.models.push(model); return model; },
    removeModel(model) { this.models = this.models.filter((item) => item !== model); },
    removeAllModels() { this.models = []; },
    selectedAtoms(selection) { return this.models.flatMap((model) => Array.from(model.selectedAtoms(selection))); },
    setClickable(selection, enabled, callback) { this.click = callback; },
    removeAllLabels() { this.labels = []; }, removeAllShapes() { this.shapes = []; },
    addLabel(text, options) { this.labels.push({ text, options }); },
    addLine(spec) { this.shapes.push({ kind: 'line', ...spec }); },
    addCylinder(spec) { this.shapes.push({ kind: 'cylinder', ...spec }); },
    getView() { return [...this.view]; }, setView(value) { this.view = [...value]; },
    zoomTo(selection) {
      const atoms = this.selectedAtoms(selection); assert.ok(atoms.length);
      const center = ['x', 'y', 'z'].map((axis) => atoms.reduce((sum, atom) => sum + atom[axis], 0) / atoms.length);
      this.view = center.map((v) => -v).concat([100, 0, 0, 0, 1]);
    },
    rotate(degrees, axis) {
      const q = new realMol.Quaternion(...this.view.slice(4)), angle = degrees * Math.PI / 360;
      q.multiply(new realMol.Quaternion(axis === 'x' ? Math.sin(angle) : 0, axis === 'y' ? Math.sin(angle) : 0, 0, Math.cos(angle)));
      this.view = this.view.slice(0, 4).concat([q.x, q.y, q.z, q.w]);
    },
    zoom(factor) { this.view[3] = 150 - (150 - this.view[3]) / factor; },
    setSlab() {}, render() {}, resize() {}, destroy() {},
  };
  const previous = globalThis.$3Dmol;
  globalThis.$3Dmol = { Parsers: realMol.Parsers, createViewerGrid: () => [[scene]] };
  let adapter;
  try { adapter = createMethodsViewer(element); } finally { globalThis.$3Dmol = previous; }
  adapter.setData(data);
  return { adapter, scene };
}

test('three-source viewer keeps original exact XYZ, source-owned distances and the same camera when switching', () => {
  const { adapter, scene } = harness();
  const sourceBefore = JSON.stringify(data);
  adapter.renderState(state('af3'));
  adapter.rotate('right'); adapter.zoom(1.13);
  const camera = scene.getView();
  for (const datasetId of ['experiment', 'run2', 'af3']) {
    const dataset = methodDataset(data, datasetId);
    for (const contactId of ['arg120', 'tyr355']) {
      const diagnostic = adapter.renderState(state(datasetId, { contactId }));
      const contact = methodContact(dataset, contactId);
      assert.deepEqual(scene.getView(), camera);
      assert.equal(diagnostic.maxCoordinateDeltaAngstrom, 0);
      assert.equal(diagnostic.atomCount, dataset.structure.atoms.length + (datasetId === 'experiment' ? 0 : 15));
      assert.deepEqual(diagnostic.activeMeasurement, { datasetId, atomAId: contact.atomA.id, atomBId: contact.atomB.id, distanceAngstrom: contact.distance });
      const line = scene.shapes.find((shape) => shape.kind === 'cylinder');
      assert.deepEqual(line.start, point(contact.atomA)); assert.deepEqual(line.end, point(contact.atomB));
      for (const atom of scene.selectedAtoms({})) {
        const raw = methodDataset(data, atom.properties.coxDatasetId).byId.get(atom.properties.coxAtomId);
        assert.deepEqual([atom.x, atom.y, atom.z], raw.xyz);
      }
    }
  }
  assert.equal(JSON.stringify(data), sourceBefore);
  adapter.destroy();
});

test('molecule focus has no contact line or protein sticks; overview shows the retained HEM', () => {
  const { adapter, scene } = harness();
  adapter.renderState(state('af3', { focus: 'molecule', overlay: false }));
  assert.equal(adapter.getDiagnostics().activeMeasurement, null);
  assert.equal(scene.shapes.length, 0);
  assert.ok(scene.labels.some((label) => label.text === 'C* · S'));
  const protein = scene.selectedAtoms({}).filter((atom) => atom.properties.coxKind === 'protein');
  assert.ok(protein.every((atom) => Object.keys(atom.style).length === 0));
  adapter.renderState(state('af3', { focus: 'overview', overlay: false }));
  assert.ok(scene.labels.some((label) => label.text === 'Häm'));
  const heme = scene.selectedAtoms({}).filter((atom) => atom.properties.coxKind === 'HEM');
  assert.equal(heme.length, 43);
  assert.ok(heme.every((atom) => atom.style.stick && atom.style.sphere));
  adapter.destroy();
});
