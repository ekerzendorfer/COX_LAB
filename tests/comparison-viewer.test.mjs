/**
 * Uses the actual pinned 3Dmol parser and GLModel. The scene/camera stub only
 * records adapter contracts; these checks do not prove visible WebGL rendering,
 * clipping, label legibility, pointer interaction or correct PNG pixels.
 */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import vm from 'node:vm';
import { createComparisonViewer, comparisonProteinSpecs } from '../web/comparison-viewer.mjs';
import { decodeComparison, datasetFor, comparisonContact, DEFAULT_COMPARISON_STATE } from '../web/comparison-data.mjs';
import { decodeComparisonWithAf3 } from '../web/comparison-with-af3.mjs';

const root = new URL('../', import.meta.url);
const read = (file) => readFileSync(new URL(file, root), 'utf8');
const packed = JSON.parse(read('data/comparison/v0.4d/comparison.json'));
const data = decodeComparison(packed);
const dataWithAf3 = decodeComparisonWithAf3(packed, JSON.parse(read('data/af3/v0.5d/af3.json')));
const state = (datasetId, overrides = {}) => ({ ...DEFAULT_COMPARISON_STATE, datasetId, ...overrides });
const point = (atom) => ({ x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2] });

function deepFreeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.freeze(value);
    if (value instanceof Map) for (const item of value.values()) deepFreeze(item);
    else for (const item of Object.values(value)) deepFreeze(item);
  }
  return value;
}
deepFreeze(data);
deepFreeze(packed);
deepFreeze(dataWithAf3);

const vendorSource = read('vendor/3dmol-3.0.0.min.js');
const vendorManifest = JSON.parse(read('vendor/3dmol-manifest.json'));
const sandbox = {
  console, TextDecoder, TextEncoder, setTimeout, clearTimeout, URL, Blob,
  document: {}, navigator: { userAgent: 'node-comparison-adapter-test' },
};
sandbox.window = sandbox;
sandbox.self = sandbox;
vm.runInNewContext(vendorSource, sandbox, { filename: '3dmol-3.0.0.min.js' });
const realMol = sandbox['3Dmol'];

function harness() {
  const canvases = [], clicks = [], errors = [], cameraSelections = [];
  const element = {
    offsetWidth: 800, offsetHeight: 600,
    querySelectorAll: (selector) => { assert.equal(selector, 'canvas'); return [...canvases]; },
    querySelector: (selector) => { assert.equal(selector, 'canvas'); return canvases[0] || null; },
  };
  const scene = {
    models: [], shapes: [], labels: [], renderCalls: 0, renderedViews: [], destroyCalls: 0,
    view: [0, 0, 0, 1, 0, 0, 0, 1],
    addModel() { const model = new realMol.GLModel(this.models.length); this.models.push(model); return model; },
    removeModel(model) { this.models = this.models.filter((item) => item !== model); },
    removeAllModels() { this.models = []; },
    selectedAtoms(selection) { return this.models.flatMap((model) => Array.from(model.selectedAtoms(selection))); },
    setClickable(selection, enabled, callback) { assert.equal(enabled, true); this.click = callback; },
    removeAllLabels() { this.labels = []; }, removeAllShapes() { this.shapes = []; },
    addLabel(text, options) { this.labels.push({ text, options }); },
    addLine(spec) { this.shapes.push({ kind: 'line', ...spec }); },
    addCylinder(spec) { this.shapes.push({ kind: 'cylinder', ...spec }); },
    getView() { return [...this.view]; },
    setView(value) { assert.equal(value.length, 8); this.view = [...value]; },
    zoomTo(selection) {
      const atoms = this.selectedAtoms(selection);
      assert.ok(atoms.length > 0, 'Camera selection resolves to loaded atoms');
      cameraSelections.push(atoms.map((atom) => atom.properties.coxAtomId));
      const center = ['x', 'y', 'z'].map((axis) => atoms.reduce((sum, atom) => sum + atom[axis], 0) / atoms.length);
      const radius = Math.max(5, ...atoms.map((a) => Math.hypot(a.x - center[0], a.y - center[1], a.z - center[2])));
      this.view = center.map((v) => -v).concat([150 - radius / Math.tan(Math.PI / 18), 0, 0, 0, 1]);
    },
    rotate(degrees, axis) {
      const q = new realMol.Quaternion(...this.view.slice(4));
      const angle = degrees * Math.PI / 360;
      q.multiply(new realMol.Quaternion(axis === 'x' ? Math.sin(angle) : 0,
        axis === 'y' ? Math.sin(angle) : 0, 0, Math.cos(angle)));
      this.view = this.view.slice(0, 4).concat([q.x, q.y, q.z, q.w]);
    },
    zoom(factor) { this.view[3] = 150 - (150 - this.view[3]) / factor; },
    // Recording scene only: pinned camera's orthographic projection convention,
    // real pinned quaternion math, arbitrary nonzero document offset. No pixels.
    modelToScreen(points) {
      const project = (point) => {
        const v = new realMol.Vector3(point.x + this.view[0], point.y + this.view[1], point.z + this.view[2]);
        v.applyQuaternion(new realMol.Quaternion(...this.view.slice(4)));
        const scale = element.offsetWidth / (2 * (150 - this.view[3]) * Math.tan(Math.PI / 9));
        return { x: 123 + element.offsetWidth / 2 + v.x * scale,
          y: 456 + element.offsetHeight / 2 - v.y * scale };
      };
      return Array.isArray(points) ? points.map(project) : project(points);
    },
    setSlab(near, far) { this.slab = [near, far]; },
    render() { this.renderCalls += 1; this.renderedViews.push(this.getView()); return this; },
    resize() { return this; },
    destroy() { this.destroyCalls += 1; },
  };
  const previous = globalThis.$3Dmol;
  globalThis.$3Dmol = {
    Parsers: realMol.Parsers, buildInfo: realMol.buildInfo,
    createViewerGrid(target, configuration) {
      assert.strictEqual(target, element);
      assert.deepEqual(configuration, { rows: 1, cols: 1, control_all: false });
      const listeners = new Map();
      canvases.push({
        style: { pointerEvents: '' },
        addEventListener: (name, handler) => listeners.set(name, handler),
        removeEventListener: (name, handler) => { if (listeners.get(name) === handler) listeners.delete(name); },
        listeners,
      });
      return [[scene]];
    },
  };
  let adapter;
  try {
    adapter = createComparisonViewer(element, {
      onAtomSelected: (atom, datasetId) => clicks.push({ atom, datasetId }),
      onError: (error) => errors.push(error),
    });
  } finally {
    globalThis.$3Dmol = previous;
  }
  return { adapter, scene, clicks, errors, cameraSelections, element, canvas: canvases[0] };
}

test('AF3 uses all 4531 source atoms and the same camera; active contacts never borrow reference atoms', () => {
  const { adapter, scene } = harness();
  adapter.setData(dataWithAf3);
  const af3 = datasetFor(dataWithAf3, 'af3'), before = JSON.stringify(dataWithAf3);
  for (const focus of ['pocket', 'molecule', 'overview']) {
    adapter.renderState(state('experiment', {focus}));
    adapter.rotate('left'); adapter.zoom(1.05);
    const previous = scene.getView();
    for (const contactId of ['arg120', 'tyr355']) {
      const diagnostic = adapter.renderState(state('af3', {focus,contactId,overlay:true}));
      assert.deepEqual(scene.getView(), previous);
      assert.equal(diagnostic.atomCount, 4546);
      assert.deepEqual(diagnostic.loadedSources, ['af3', 'experiment']);
      assert.equal(diagnostic.maxCoordinateDeltaAngstrom, 0);
      const activeAtoms = scene.selectedAtoms({}).filter((atom) => !atom.properties.coxOverlay);
      assert.equal(activeAtoms.length, 4531);
      assert.equal(activeAtoms.filter((atom) => atom.atom === 'OXT').length, 1);
      for (const atom of activeAtoms) assert.deepEqual([atom.x,atom.y,atom.z],af3.byId.get(atom.properties.coxAtomId).xyz);
      if (focus === 'pocket') {
        const contact = comparisonContact(af3,contactId);
        const line = scene.shapes.find((shape) => shape.kind === 'cylinder');
        assert.deepEqual(line.start,point(contact.atomA));
        assert.deepEqual(line.end,point(contact.atomB));
        assert.equal(diagnostic.activeMeasurement.datasetId,'af3');
        assert.equal(contact.atomB.label_atom_id,'O1');
      } else assert.equal(diagnostic.activeMeasurement,null);
    }
  }
  assert.throws(()=>adapter.beginApproach(),/nur für Experiment und KI-Lauf 2/);
  assert.equal(JSON.stringify(dataWithAf3),before);
  adapter.destroy();
});

test('adding a static AF3 source leaves both accepted illustration cameras unchanged and cancels playback on AF3 selection', () => {
  const legacy=harness(), extended=harness();
  legacy.adapter.setData(data); extended.adapter.setData(dataWithAf3);
  for(const datasetId of ['experiment','run2']) {
    for(const cameraMode of ['context','closeup']) {
      legacy.adapter.renderState(state(datasetId)); extended.adapter.renderState(state(datasetId));
      const oldCamera=legacy.adapter.frameApproach(cameraMode).camera;
      const newCamera=extended.adapter.frameApproach(cameraMode).camera;
      assert.deepEqual(newCamera,oldCamera);
    }
  }
  extended.adapter.beginApproach(); extended.adapter.setApproachProgress(.4);
  extended.adapter.renderState(state('af3',{contactId:'arg120'}));
  assert.equal(extended.adapter.getDiagnostics().approachActive,false);
  assert.equal(extended.canvas.style.pointerEvents,'');
  assert.equal(extended.adapter.getDiagnostics().activeMeasurement.datasetId,'af3');
  assert.equal(extended.scene.models.length,4);
  assert.throws(()=>extended.adapter.frameApproach('closeup'),/statischen Endlage/);
  legacy.adapter.destroy(); extended.adapter.destroy();
});

test('real protein parser supplies bonds while every full-precision comparison coordinate is restored', () => {
  assert.equal(realMol.buildInfo.version, '3.0.0');
  assert.equal(createHash('sha256').update(vendorSource).digest('hex'),
    vendorManifest.files.find((file) => file.file === '3dmol-3.0.0.min.js').sha256);
  for (const dataset of data.datasets) {
    const raw = dataset.structure.atoms.filter((atom) => atom.group === 'ATOM');
    const before = JSON.stringify(raw);
    const specs = comparisonProteinSpecs(raw, realMol.Parsers.pdb, dataset.id);
    assert.equal(specs.length, 4472);
    let restoredPrecision = 0;
    for (let index = 0; index < specs.length; index += 1) {
      const spec = specs[index], source = raw[index];
      assert.deepEqual([spec.x, spec.y, spec.z], source.xyz);
      assert.equal(spec.properties.coxAtomId, source.id);
      assert.equal(spec.properties.coxDatasetId, dataset.id);
      assert.equal(spec.properties.coxAuthResidue, source.auth_seq_id);
      assert.equal(spec.atom, source.label_atom_id);
      assert.equal(spec.resi, Number(source.auth_seq_id));
      assert.ok(spec.bonds.every((at) => Number.isInteger(at) && at >= 0 && at < specs.length));
      assert.equal(spec.bondOrder.length, spec.bonds.length);
      if (source.xyz.some((number) => number !== Number(number.toFixed(3)))) restoredPrecision += 1;
    }
    if (dataset.id !== 'experiment') assert.equal(restoredPrecision, 4472);
    assert.equal(JSON.stringify(raw), before);
  }
});

test('scene contains only the active full model plus an optional 15-atom experimental overlay', () => {
  const { adapter, scene, clicks } = harness();
  const before = JSON.stringify(data);
  adapter.setData(data);
  for (const datasetId of ['experiment', 'run1', 'run2']) {
    for (const overlay of [false, true]) {
      const diagnostics = adapter.renderState(state(datasetId, { overlay }));
      const hasOverlay = overlay && datasetId !== 'experiment';
      assert.equal(diagnostics.atomCount, hasOverlay ? 4545 : 4530);
      assert.deepEqual(diagnostics.loadedSources, hasOverlay ? [datasetId, 'experiment'] : [datasetId]);
      assert.equal(diagnostics.maxCoordinateDeltaAngstrom, 0);
      assert.equal(diagnostics.additionalLigandFit, false);
      assert.equal(scene.models.length, hasOverlay ? 4 : 3);
      const displayed = scene.selectedAtoms({});
      const overlayAtoms = displayed.filter((atom) => atom.properties.coxOverlay);
      assert.equal(overlayAtoms.length, hasOverlay ? 15 : 0);
      for (const atom of displayed) {
        const source = datasetFor(data, atom.properties.coxDatasetId).byId.get(atom.properties.coxAtomId);
        assert.ok(source);
        assert.deepEqual([atom.x, atom.y, atom.z], source.xyz);
        if (atom.properties.coxOverlay) {
          assert.equal(atom.properties.coxDatasetId, 'experiment');
          assert.equal(atom.properties.coxKind, 'IBP');
        } else assert.equal(atom.properties.coxDatasetId, datasetId);
      }
      const chosen = overlayAtoms[0] || displayed[0];
      scene.click(chosen);
      assert.equal(clicks.at(-1).datasetId, chosen.properties.coxDatasetId);
      assert.strictEqual(clicks.at(-1).atom, datasetFor(data, chosen.properties.coxDatasetId).byId.get(chosen.properties.coxAtomId));
    }
  }
  assert.equal(JSON.stringify(data), before, 'GLModel and styling did not mutate the source datasets');
  adapter.destroy();
});

test('camera survives model, overlay and label switches and resets to identical reference-based defaults', () => {
  const { adapter, scene, cameraSelections } = harness();
  adapter.setData(data);
  assert.equal(cameraSelections.length, 3);
  assert.ok(cameraSelections.flat().every((id) => id.startsWith('4ph9:1:')),
    'Default framing comes from the same experimental model only');
  adapter.renderState(state('experiment'));
  adapter.rotate('left');
  adapter.zoom(1.25);
  const camera = scene.getView();
  for (const settings of [
    state('run1'), state('run2'), state('run2', { overlay: false }),
    state('run2', { overlay: true, showLabels: false }),
    state('experiment', { showLabels: false, dimProtein: false }),
  ]) {
    adapter.renderState(settings);
    assert.deepEqual(scene.getView(), camera);
    assert.equal(cameraSelections.length, 3, 'Switching a model does not refocus or refit it');
  }
  for (const focus of ['pocket', 'molecule', 'overview']) {
    adapter.renderState(state('experiment', { focus }), { resetCamera: true });
    const referenceCamera = scene.getView();
    for (const datasetId of ['run1', 'run2', 'experiment']) {
      adapter.renderState(state(datasetId, { focus }));
      adapter.rotate('right');
      adapter.zoom(0.9);
      assert.notDeepEqual(scene.getView(), referenceCamera);
      adapter.resetView();
      assert.deepEqual(scene.getView(), referenceCamera);
    }
  }
  assert.equal(cameraSelections.length, 3);
  adapter.destroy();
});

test('measurement cylinder always joins atoms of the active source even with reference overlay visible', () => {
  const { adapter, scene } = harness();
  adapter.setData(data);
  for (const datasetId of ['experiment', 'run1', 'run2']) {
    const dataset = datasetFor(data, datasetId);
    for (const contactId of ['arg120', 'tyr355']) {
      const diagnostic = adapter.renderState(state(datasetId, { overlay: true, contactId }));
      const contact = comparisonContact(dataset, contactId);
      assert.deepEqual(diagnostic.activeMeasurement, {
        datasetId, atomAId: contact.atomA.id, atomBId: contact.atomB.id, distanceAngstrom: contact.distance,
      });
      const cylinders = scene.shapes.filter((shape) => shape.kind === 'cylinder');
      assert.equal(cylinders.length, 1);
      assert.deepEqual(cylinders[0].start, point(contact.atomA));
      assert.deepEqual(cylinders[0].end, point(contact.atomB));
      assert.equal(cylinders[0].dashed, true);
      if (datasetId !== 'experiment') {
        assert.ok(diagnostic.activeMeasurement.atomAId.startsWith(datasetId + ':1:'));
        assert.ok(diagnostic.activeMeasurement.atomBId.startsWith(datasetId + ':1:'));
        const referenceContact = comparisonContact(datasetFor(data, 'experiment'), contactId);
        assert.notDeepEqual(cylinders[0].end, point(referenceContact.atomB));
      }
    }
  }
  adapter.destroy();
});

test('molecule-only focus removes active measurements and context while retaining the real chiral center', () => {
  const { adapter, scene } = harness();
  adapter.setData(data);
  for (const datasetId of ['run1', 'run2']) {
    adapter.renderState(state(datasetId, { contactId: 'arg120' }));
    assert.ok(adapter.getDiagnostics().activeMeasurement);
    const diagnostic = adapter.renderState(state(datasetId, { focus: 'molecule', contactId: 'arg120', overlay: false }));
    assert.equal(diagnostic.activeMeasurement, null);
    assert.equal(scene.shapes.length, 0);
    assert.equal(scene.labels.some((label) => label.text.includes('Å')), false);
    assert.ok(scene.labels.some((label) => label.text === 'C* · ' + (datasetId === 'run1' ? 'R' : 'S')));
    const contextAtoms = scene.selectedAtoms({}).filter((atom) => ['protein', 'HEM'].includes(atom.properties.coxKind));
    assert.equal(contextAtoms.length, 4515);
    assert.ok(contextAtoms.every((atom) => Object.keys(atom.style).length === 0));
  }
  adapter.destroy();
});

test('schematic playback changes only a separate rigid display copy and cancellation restores source and camera', () => {
  const { adapter, scene, clicks, canvas } = harness();
  const sourceBefore = JSON.stringify(data);
  adapter.setData(data);
  for (const datasetId of ['experiment', 'run2']) {
    const initial = state(datasetId, { contactId: 'arg120', overlay: true });
    adapter.renderState(initial);
    adapter.rotate('left'); adapter.zoom(1.13);
    const staticCamera = scene.getView();
    const sourceAtoms = scene.selectedAtoms({});
    const sourceCoordinates = sourceAtoms.map((atom) => [atom.x, atom.y, atom.z]);
    const staticCount = scene.models.length;
    const started = adapter.beginApproach();
    assert.equal(started.approachActive, true);
    assert.equal(started.approachProgress, 0);
    assert.equal(started.approachDisplayAtomCount, 15);
    assert.equal(started.approachPath.openedPocket, true);
    assert.equal(started.approachPath.molecularDynamics, false);
    assert.equal(started.activeMeasurement, null);
    assert.equal(scene.shapes.length, 0);
    assert.equal(scene.models.length, staticCount + 1, 'Framing helper was removed; only the display copy was added');
    assert.equal(canvas.style.pointerEvents, 'none');
    const fixedCamera = scene.getView();
    const ghost = scene.models.at(-1);
    const raw = datasetFor(data, datasetId);
    const ghostBefore = ghost.selectedAtoms({});
    assert.ok(ghostBefore.every((atom) => atom.properties.coxDisplayOnly && atom.properties.coxApproach));
    assert.ok(ghostBefore.some((atom) => atom.x !== raw.byId.get(atom.properties.coxAtomId).xyz[0]
      || atom.y !== raw.byId.get(atom.properties.coxAtomId).xyz[1]));
    assert.throws(() => adapter.rotate('right'), /Kamera/);
    assert.throws(() => adapter.zoom(2), /Kamera/);
    assert.throws(() => adapter.exportPng({ title: 'test', lines: [] }), /Endlage/);
    const beforeClick = clicks.length;
    scene.click(sourceAtoms[0]);
    assert.equal(clicks.length, beforeClick, 'No false static atom interpretation during motion or pause');
    for (const t of [.2, .5, .8, 1]) {
      const diagnostic = adapter.setApproachProgress(t);
      assert.equal(diagnostic.approachProgress, t);
      assert.deepEqual(scene.getView(), fixedCamera);
      assert.deepEqual(sourceAtoms.map((atom) => [atom.x, atom.y, atom.z]), sourceCoordinates);
      assert.equal(diagnostic.activeMeasurement, null);
    }
    for (const atom of ghost.selectedAtoms({})) {
      assert.deepEqual([atom.x, atom.y, atom.z], raw.byId.get(atom.properties.coxAtomId).xyz);
    }
    const finished = adapter.endApproach();
    assert.equal(finished.approachActive, false);
    assert.equal(finished.approachDisplayAtomCount, 0);
    assert.equal(finished.maxCoordinateDeltaAngstrom, 0);
    assert.ok(finished.activeMeasurement);
    assert.deepEqual(scene.getView(), staticCamera);
    assert.equal(scene.models.length, staticCount);
    assert.equal(canvas.style.pointerEvents, '');
    assert.deepEqual(sourceAtoms.map((atom) => [atom.x, atom.y, atom.z]), sourceCoordinates);
  }
  assert.equal(JSON.stringify(data), sourceBefore);
  adapter.destroy();
});

test('completed animation keeps its final camera, both anchors and the selected exact contact through static handover', () => {
  const { adapter, scene, canvas } = harness();
  adapter.setData(data);
  const sourceBefore = JSON.stringify(data);
  for (const datasetId of ['experiment', 'run2']) {
    const dataset = datasetFor(data, datasetId);
    const anchorIds = new Set(dataset.mapping.hotspots
      .filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))
      .flatMap((row) => row.atom_ids));
    for (const contactId of ['arg120', 'tyr355']) {
      const selected = state(datasetId, { contactId, overlay: true, dimProtein: false });
      adapter.renderState(selected, { resetCamera: true });
      const pocketCamera = scene.getView();
      adapter.beginApproach();
      adapter.setApproachProgress(.5);
      assert.equal(adapter.getDiagnostics().activeMeasurement, null);
      assert.equal(scene.shapes.length, 0);
      assert.equal(scene.labels.some((label) => label.text.includes('Å')), false);
      const protein = scene.models[0];
      const anchors = protein.selectedAtoms({}).filter((atom) => anchorIds.has(atom.properties.coxAtomId));
      assert.equal(anchors.length, anchorIds.size);
      assert.ok(anchors.every((atom) => atom.style.stick && atom.style.sphere), 'Both anchors stay visible during motion');
      const anchorCoordinates = anchors.map((atom) => [atom.x, atom.y, atom.z]);
      adapter.setApproachProgress(1);
      const finalCamera = scene.getView();
      assert.notDeepEqual(finalCamera, pocketCamera, 'Test distinguishes the approach and old pocket cameras');
      const movingEndpoint = scene.models.at(-1).selectedAtoms({}).map((atom) => ({
        id: atom.properties.coxAtomId, xyz: [atom.x, atom.y, atom.z],
      }));
      const renderCount = scene.renderedViews.length;
      const finished = adapter.endApproach({ preserveCamera: true });
      adapter.renderState(selected);
      assert.equal(finished.approachActive, false);
      assert.equal(canvas.style.pointerEvents, '');
      assert.deepEqual(scene.getView(), finalCamera);
      assert.ok(scene.renderedViews.slice(renderCount).every((view) =>
        JSON.stringify(view) === JSON.stringify(finalCamera)), 'No transient render restores the old camera');
      assert.deepEqual(anchors.map((atom) => [atom.x, atom.y, atom.z]), anchorCoordinates);
      assert.ok(anchors.every((atom) => atom.style.stick && atom.style.sphere), 'Selecting a contact does not hide the other anchor');
      for (const movingAtom of movingEndpoint) {
        const source = dataset.byId.get(movingAtom.id);
        assert.deepEqual(movingAtom.xyz, source.xyz);
        const restored = scene.selectedAtoms({}).find((atom) =>
          !atom.properties.coxOverlay && atom.properties.coxAtomId === source.id);
        assert.deepEqual([restored.x, restored.y, restored.z], movingAtom.xyz, 'Original replaces display copy in exactly the same position');
      }
      const contact = comparisonContact(dataset, contactId);
      assert.deepEqual(finished.activeMeasurement, {
        datasetId, atomAId: contact.atomA.id, atomBId: contact.atomB.id, distanceAngstrom: contact.distance,
      });
      const line = scene.shapes.find((shape) => shape.kind === 'cylinder');
      assert.deepEqual(line.start, point(contact.atomA));
      assert.deepEqual(line.end, point(contact.atomB));
      assert.ok(scene.labels.some((label) => label.text.includes('Å')));
      assert.ok(scene.labels.some((label) => label.text.startsWith('Arg120')));
      assert.ok(scene.labels.some((label) => label.text.startsWith('Tyr355')));
    }
  }
  assert.equal(JSON.stringify(data), sourceBefore);
  adapter.destroy();
});

test('animation respects protein dimming with matching endpoint opacity and keeps the illustrative corridor open', () => {
  const { adapter, scene } = harness();
  adapter.setData(data);
  for (const datasetId of ['experiment', 'run2']) {
    const dataset = datasetFor(data, datasetId);
    for (const dimProtein of [false, true]) {
      adapter.renderState(state(datasetId, { dimProtein }));
      const started = adapter.beginApproach();
      const omitted = new Set(started.approachPath.omittedResidueIds);
      assert.ok(omitted.size > 0);
      const protein = scene.models[0].selectedAtoms({});
      const context = protein.filter((atom) => !omitted.has(dataset.byId.get(atom.properties.coxAtomId).label_seq_id));
      const corridor = protein.filter((atom) => omitted.has(dataset.byId.get(atom.properties.coxAtomId).label_seq_id));
      assert.ok(context.length > 4000, 'Whole-protein context remains present outside the opened corridor');
      assert.ok(context.every((atom) => atom.style.cartoon?.opacity === (dimProtein ? .06 : .55)));
      assert.ok(corridor.every((atom) => Object.keys(atom.style).length === 0));
      const ghost = scene.models.at(-1).selectedAtoms({});
      assert.ok(ghost.every((atom) => atom.style.stick && atom.style.sphere
        && atom.style.stick.opacity === undefined && atom.style.sphere.opacity === undefined), 'Moving ligand remains opaque');
      adapter.setApproachProgress(1);
      adapter.endApproach({ preserveCamera: true });
      assert.ok(context.every((atom) => atom.style.cartoon?.opacity === (dimProtein ? .06 : .55)),
        'Protein context does not flash to a different opacity at the endpoint');
    }
  }
  adapter.destroy();
});

test('source switch, reset and destroy cancel playback without retaining a translated source or input lock', () => {
  const { adapter, scene, canvas } = harness();
  adapter.setData(data);
  adapter.renderState(state('run1'));
  assert.throws(() => adapter.beginApproach(), /nur für Experiment und KI-Lauf 2/);
  assert.equal(adapter.getDiagnostics().approachActive, false);
  adapter.renderState(state('run2'));
  adapter.beginApproach(); adapter.setApproachProgress(.47);
  adapter.renderState(state('experiment'));
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.equal(scene.models.length, 3);
  assert.equal(canvas.style.pointerEvents, '');
  adapter.beginApproach(); adapter.setApproachProgress(.6);
  adapter.resetView();
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.equal(adapter.getDiagnostics().maxCoordinateDeltaAngstrom, 0);
  adapter.beginApproach();
  adapter.destroy();
  assert.equal(canvas.style.pointerEvents, '');
  assert.equal(adapter.getDiagnostics().approachActive, false);
});

test('optional close-up fits the unchanged complete path, keeps endpoint camera and leaves the context preset intact', () => {
  const { adapter, scene, element } = harness();
  const before = JSON.stringify(data);
  adapter.setData(data);
  adapter.renderState(state('experiment', { contactId: 'arg120' }));
  const context = adapter.beginApproach().camera;
  const contextOffset = adapter.getDiagnostics().approachPath.offsetAngstrom;
  adapter.endApproach();
  assert.throws(() => adapter.beginApproach({ cameraMode: 'invalid' }), /Animationsansicht/);
  assert.equal(adapter.getDiagnostics().approachActive, false);
  for (const [width, height] of [[800, 600], [340, 390], [1200, 420]]) {
    element.offsetWidth = width; element.offsetHeight = height;
    const nearCameras = [];
    for (const datasetId of ['experiment', 'run2']) {
      adapter.renderState(state(datasetId, { contactId: 'tyr355', dimProtein: false }));
      const preview = adapter.frameApproach('closeup');
      assert.equal(preview.approachActive, false, 'choosing a camera does not start movement');
      const started = adapter.beginApproach({ cameraMode: 'closeup' });
      nearCameras.push(started.camera);
      assert.deepEqual(started.camera, preview.camera);
      assert.deepEqual(started.camera.slice(0, 3), context.slice(0, 3));
      assert.deepEqual(started.camera.slice(4), context.slice(4), 'near view keeps the same direction');
      assert.deepEqual(started.approachPath.offsetAngstrom, contextOffset);
      assert.equal(started.approachCameraMode, 'closeup');
      if (width === 800) assert.ok(started.camera[3] > context[3], 'desktop near view is visibly larger');
      assert.throws(() => adapter.frameApproach('context'), /statischen Endlage/);
      for (const progress of [0, .37, .82, 1]) {
        adapter.setApproachProgress(progress);
        const moving = scene.selectedAtoms({ predicate: (a) => a.properties.coxApproach });
        for (const p of scene.modelToScreen(moving)) {
          assert.ok(p.x > 123 && p.x < 123 + width && p.y > 456 && p.y < 456 + height,
            'every moving atom remains inside the projected viewport');
        }
        const dataset = datasetFor(data, datasetId);
        const anchors = dataset.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))
          .flatMap((row) => row.atom_ids.map((id) => point(dataset.byId.get(id))));
        for (const p of scene.modelToScreen(anchors)) assert.ok(p.x > 123 && p.x < 123 + width && p.y > 456 && p.y < 456 + height);
        assert.deepEqual(adapter.getDiagnostics().camera, started.camera);
      }
      const finished = adapter.endApproach({ preserveCamera: true });
      assert.deepEqual(finished.camera, started.camera);
      assert.equal(finished.activeMeasurement.distanceAngstrom, comparisonContact(datasetFor(data, datasetId), 'tyr355').distance);
      assert.equal(finished.maxCoordinateDeltaAngstrom, 0);
      assert.deepEqual(adapter.beginApproach().camera, context, 'default preset is unchanged after any near view');
      adapter.endApproach();
    }
    assert.deepEqual(nearCameras[0], nearCameras[1], 'both sources share the same close-up frame');
  }
  assert.equal(JSON.stringify(data), before);
  adapter.destroy();
});

test('close-up resize preserves progress and cancellation restores the pre-animation camera', () => {
  const { adapter, scene, element, canvas } = harness();
  adapter.setData(data);
  adapter.renderState(state('run2'));
  adapter.rotate('down');
  const previous = adapter.getDiagnostics().camera;
  const original = adapter.beginApproach({ cameraMode: 'closeup' }).camera;
  adapter.setApproachProgress(.46);
  const ghost = scene.models.at(-1);
  const xyz = Array.from(ghost.selectedAtoms({})).map((a) => [a.x, a.y, a.z]);
  element.offsetWidth = 340; element.offsetHeight = 390;
  adapter.resize();
  assert.notDeepEqual(adapter.getDiagnostics().camera, original);
  assert.equal(adapter.getDiagnostics().approachProgress, .46);
  assert.deepEqual(Array.from(ghost.selectedAtoms({})).map((a) => [a.x, a.y, a.z]), xyz);
  assert.deepEqual(adapter.endApproach().camera, previous);
  assert.equal(canvas.style.pointerEvents, '');
  adapter.beginApproach({ cameraMode: 'closeup' });
  adapter.renderState(state('run1'));
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.throws(() => adapter.frameApproach('closeup'), /statischen Endlage/);
  assert.equal(adapter.getDiagnostics().maxCoordinateDeltaAngstrom, 0);
  adapter.destroy();
});
