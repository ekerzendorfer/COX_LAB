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
import { createMatrixViewer, matrixProteinSpecs } from '../web/matrix-viewer.mjs';
import { decodeMatrix, datasetFor, caseFor, matrixContact, ligandInstance, DEFAULT_MATRIX_STATE, CASE_IDS, SITE_COLOR } from '../web/matrix-data.mjs';

const root = new URL('../', import.meta.url);
const read = (file) => readFileSync(new URL(file, root), 'utf8');
const packed = JSON.parse(read('data/matrix-comparison/v0.5b/matrix.json'));
const data = decodeMatrix(packed);
const state = (caseId, source = 'prediction', overrides = {}) => ({ ...DEFAULT_MATRIX_STATE, caseId, source, ...overrides });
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

const vendorSource = read('vendor/3dmol-3.0.0.min.js');
const vendorManifest = JSON.parse(read('vendor/3dmol-manifest.json'));
const sandbox = {
  console, TextDecoder, TextEncoder, setTimeout, clearTimeout, URL, Blob,
  document: {}, navigator: { userAgent: 'node-matrix-adapter-test' },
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
    adapter = createMatrixViewer(element, {
      onAtomSelected: (atom, datasetId) => clicks.push({ atom, datasetId }),
      onError: (error) => errors.push(error),
    });
  } finally {
    globalThis.$3Dmol = previous;
  }
  return { adapter, scene, clicks, errors, cameraSelections, element, canvas: canvases[0] };
}

test('pinned real protein parser preserves all eight variable inventories, identities and full precision', () => {
  assert.equal(realMol.buildInfo.version, '3.0.0');
  assert.equal(createHash('sha256').update(vendorSource).digest('hex'),
    vendorManifest.files.find((file) => file.file === '3dmol-3.0.0.min.js').sha256);
  const counts = new Set();
  for (const dataset of data.datasets) {
    const raw = dataset.structure.atoms.filter((atom) => atom.group === 'ATOM');
    const before = JSON.stringify(raw);
    const specs = matrixProteinSpecs(raw, realMol.Parsers.pdb, dataset.id);
    counts.add(specs.length);
    assert.equal(specs.length, dataset.inventory.protein_heavy_atoms);
    for (let index = 0; index < specs.length; index++) {
      const spec = specs[index], source = raw[index];
      assert.deepEqual([spec.x, spec.y, spec.z], source.xyz);
      assert.equal(spec.properties.coxAtomId, source.id);
      assert.equal(spec.properties.coxDatasetId, dataset.id);
      assert.equal(spec.properties.coxAuthResidue, source.auth_seq_id);
      assert.equal(spec.properties.coxSourceAtomId, source.source_atom_id);
      assert.equal(spec.atom, source.label_atom_id);
      assert.equal(spec.resi, Number(source.auth_seq_id));
      assert.ok(spec.bonds.every((at) => Number.isInteger(at) && at >= 0 && at < specs.length));
      assert.equal(spec.bondOrder.length, spec.bonds.length);
    }
    if (dataset.role === 'prediction') assert.ok(raw.some((atom) => atom.xyz.some((v) => v !== Number(v.toFixed(3)))));
    assert.equal(JSON.stringify(raw), before);
  }
  assert.ok(counts.size > 3, 'models are not forced to the earlier COX-2 inventory');
});

test('all eight scenes contain exact own atoms and only the paired experimental ligand overlay', () => {
  const { adapter, scene, clicks } = harness();
  const before = JSON.stringify(data);
  adapter.setData(data);
  for (const dataset of data.datasets) for (const overlay of [false, true]) {
    const diagnostics = adapter.renderState(state(dataset.case_id, dataset.role, { overlay }));
    const reference = caseFor(data, dataset.case_id).experiment_id;
    const hasOverlay = overlay && dataset.role === 'prediction';
    assert.equal(diagnostics.atomCount, dataset.inventory.total_atoms + (hasOverlay ? dataset.inventory.ligand_heavy_atoms : 0));
    assert.deepEqual(diagnostics.loadedSources, hasOverlay ? [dataset.id, reference] : [dataset.id]);
    assert.equal(diagnostics.maxCoordinateDeltaAngstrom, 0);
    assert.equal(diagnostics.additionalLigandFit, false);
    assert.equal(scene.models.length, hasOverlay ? 4 : 3);
    const displayed = scene.selectedAtoms({});
    const overlayAtoms = displayed.filter((atom) => atom.properties.coxOverlay);
    assert.equal(overlayAtoms.length, hasOverlay ? dataset.inventory.ligand_heavy_atoms : 0);
    for (const atom of displayed) {
      const source = datasetFor(data, atom.properties.coxDatasetId).byId.get(atom.properties.coxAtomId);
      assert.ok(source);
      assert.deepEqual([atom.x, atom.y, atom.z], source.xyz);
      assert.equal(atom.properties.coxDatasetId, atom.properties.coxOverlay ? reference : dataset.id);
      if (atom.properties.coxOverlay) assert.equal(atom.properties.coxKind, dataset.ligand_component_id);
    }
    const chosen = overlayAtoms[0] || displayed[0];
    scene.click(chosen);
    assert.equal(clicks.at(-1).datasetId, chosen.properties.coxDatasetId);
    assert.strictEqual(clicks.at(-1).atom, datasetFor(data, chosen.properties.coxDatasetId).byId.get(chosen.properties.coxAtomId));
    // Supplied molecular edges remain local to their own GLModel; no parser
    // infers short intermolecular distances as additional drug bonds.
    for (const component of scene.models.slice(1)) {
      const atoms = Array.from(component.selectedAtoms({}));
      assert.ok(atoms.every((atom) => atom.bonds.every((i) => i >= 0 && i < atoms.length)));
      const ds = datasetFor(data, atoms[0].properties.coxDatasetId);
      const instance = ligandInstance(ds, atoms[0].properties.coxKind);
      assert.equal(atoms.reduce((sum, atom) => sum + atom.bonds.length, 0), instance.bonds.length * 2);
      const byId = new Map(atoms.map((atom, index) => [atom.properties.coxAtomId, index]));
      for (const bond of instance.bonds) {
        const from = atoms[byId.get(bond.a)], at = from.bonds.indexOf(byId.get(bond.b));
        assert.ok(at >= 0);
        assert.equal(from.bondOrder[at], bond.numeric_order);
        if (bond.metal_coordination || bond.kind === 'metal_coordination') assert.equal(from.bondStyles[at].iswire, true);
      }
    }
  }
  assert.equal(JSON.stringify(data), before, 'GLModel and styling did not mutate source coordinates/graphs');
  adapter.destroy();
});

test('fixed source-owned contacts, both anchors and the verified ILE/VAL site are drawn without crossed identities', () => {
  const { adapter, scene } = harness();
  adapter.setData(data);
  for (const dataset of data.datasets) for (const contact of dataset.contacts) {
    const diagnostics = adapter.renderState(state(dataset.case_id, dataset.role, { contactId: contact.id }));
    const measurement = matrixContact(dataset, contact.id);
    assert.deepEqual(diagnostics.activeMeasurement, {
      datasetId: dataset.id, atomAId: measurement.atomA.id, atomBId: measurement.atomB.id, distanceAngstrom: measurement.distance,
    });
    const line = scene.shapes.find((shape) => shape.kind === 'cylinder');
    assert.deepEqual(line.start, point(measurement.atomA));
    assert.deepEqual(line.end, point(measurement.atomB));
    assert.equal(line.dashed, true);
    const protein = scene.models[0];
    for (const id of dataset.contacts.map((row) => row.hotspot_id)) {
      const hotspot = dataset.mapping.hotspots.find((row) => row.id === id);
      for (const atom of protein.selectedAtoms({ predicate: (a) => hotspot.atom_ids.includes(a.properties.coxAtomId) })) {
        assert.ok(atom.style.stick && atom.style.sphere, 'both anchors remain visible');
      }
    }
    const site = dataset.mapping.hotspots.find((row) => row.id === 'site523');
    const sidechain = protein.selectedAtoms({ predicate: (a) => site.atom_ids.includes(a.properties.coxAtomId) && a.elem === 'C' });
    assert.ok(sidechain.length >= 5);
    assert.ok(sidechain.every((atom) => atom.style.stick.colorfunc(atom) === SITE_COLOR));
    assert.equal(site.residue_name, dataset.case_id.startsWith('cox1') ? 'ILE' : 'VAL');
    assert.ok(scene.labels.some((label) => label.text.includes('Vergleichsstelle 523') && label.text.includes(site.auth_seq_id)));
    assert.ok(scene.labels.some((label) => label.text.includes(measurement.atomA.label_atom_id)));
    assert.ok(scene.labels.some((label) => label.text.includes(' Å')));
  }
  adapter.renderState(state('cox1-celecoxib', 'prediction', { showLabels: false, showSite523: false }));
  assert.equal(scene.labels.length, 0);
  assert.equal(adapter.getDiagnostics().activeMeasurement, null);
  adapter.destroy();
});

test('case, source, overlay and style switches retain the camera; reset/focus use one shared frame', () => {
  const { adapter, scene, cameraSelections } = harness();
  adapter.setData(data);
  assert.equal(cameraSelections.length, 3);
  assert.ok(scene.selectedAtoms({}).every((atom) => !atom.properties.coxMatrixFrame), 'framing helpers are removed');
  const defaults = {};
  for (const focus of ['pocket', 'molecule', 'overview']) {
    adapter.renderState(state(CASE_IDS[0], 'prediction', { focus }), { resetCamera: true });
    defaults[focus] = adapter.getDiagnostics().camera;
    adapter.rotate('left'); adapter.rotate('up'); adapter.zoom(1.13);
    const manuallyChosen = adapter.getDiagnostics().camera;
    for (const dataset of data.datasets) {
      adapter.renderState(state(dataset.case_id, dataset.role, { focus, overlay: false, showLabels: false, showSite523: false, dimProtein: false }));
      assert.deepEqual(adapter.getDiagnostics().camera, manuallyChosen);
    }
    adapter.resetView();
    assert.deepEqual(adapter.getDiagnostics().camera, defaults[focus]);
  }
  assert.notDeepEqual(defaults.pocket, defaults.molecule);
  assert.notDeepEqual(defaults.pocket, defaults.overview);
  assert.equal(cameraSelections.length, 3, 'source switching performs no refit or reframing');
  adapter.destroy();
});

test('molecule-only view supports achiral CEL, fluorine coloring, and exact IBP stereocenter identity', () => {
  const { adapter, scene } = harness();
  adapter.setData(data);
  for (const dataset of data.datasets) {
    adapter.renderState(state(dataset.case_id, dataset.role, { focus: 'molecule' }));
    assert.ok(scene.models[0].selectedAtoms({}).every((atom) => Object.keys(atom.style).length === 0));
    assert.equal(scene.shapes.length, 0);
    assert.equal(adapter.getDiagnostics().activeMeasurement, null);
    if (dataset.ligand_component_id === 'CEL') {
      assert.ok(!scene.labels.some((label) => label.text.includes('C*')));
      assert.ok(scene.labels.some((label) => label.text === 'Celecoxib'));
      const fluorines = scene.models[1].selectedAtoms({ elem: 'F' });
      assert.equal(fluorines.length, 3);
      assert.ok(fluorines.every((atom) => atom.style.stick.colorfunc(atom) === '#97d885'));
    } else {
      const center = scene.models[1].selectedAtoms({ predicate: (a) => a.properties.coxAtomId === dataset.chirality.center_atom_id });
      assert.equal(center.length, 1);
      assert.equal(center[0].style.sphere.radius, .4);
      assert.ok(scene.labels.some((label) => label.text === 'C* · S'));
    }
  }
  adapter.destroy();
});

test('all eight rigid display illustrations end exactly, preserve the successful camera and original graphs', () => {
  const { adapter, scene, clicks, canvas } = harness();
  const before = JSON.stringify(data);
  adapter.setData(data);
  const cameras = [], offsets = new Map();
  for (const dataset of data.datasets) {
    const contactId = dataset.contacts[0].id;
    adapter.renderState(state(dataset.case_id, dataset.role, { contactId, dimProtein: false }));
    adapter.rotate('right'); adapter.zoom(1.2);
    const started = adapter.beginApproach();
    assert.equal(started.approachActive, true);
    assert.equal(started.approachDisplayAtomCount, dataset.inventory.ligand_heavy_atoms);
    assert.equal(started.activeMeasurement, null);
    assert.equal(started.approachPath.kind, 'schematic-rigid-translation');
    assert.equal(started.approachPath.molecularDynamics, false);
    assert.equal(started.approachPath.openedPocket, true);
    assert.equal(canvas.style.pointerEvents, 'none');
    assert.equal(scene.shapes.length, 0, 'there is no intermediate distance or pseudo-result');
    const proteinStyles = Array.from(scene.models[0].selectedAtoms({})).filter((atom) => atom.style.cartoon);
    assert.ok(proteinStyles.length > 3000 && proteinStyles.every((atom) => atom.style.cartoon.opacity === .55));
    assert.ok(started.approachPath.omittedResidueIds.length > 0);
    const noClicks = clicks.length;
    scene.click(scene.selectedAtoms({})[0]);
    assert.equal(clicks.length, noClicks);
    assert.throws(() => adapter.exportPng({ title: 'X', lines: [] }), /Endlage/);
    assert.throws(() => adapter.rotate('left'), /Kamera/);
    assert.throws(() => adapter.zoom(2), /Kamera/);
    if (offsets.has(dataset.case_id)) assert.deepEqual(started.approachPath.offsetAngstrom, offsets.get(dataset.case_id));
    else offsets.set(dataset.case_id, started.approachPath.offsetAngstrom);
    const original = ligandInstance(dataset).atoms;
    const ghostModel = scene.models.at(-1);
    for (const progress of [0, .35, .73, 1]) {
      const diagnostics = adapter.setApproachProgress(progress);
      const atoms = Array.from(ghostModel.selectedAtoms({}));
      assert.equal(diagnostics.approachProgress, progress);
      assert.equal(atoms.length, original.length);
      assert.ok(atoms.every((atom) => atom.properties.coxApproach && atom.properties.coxDisplayOnly));
      const offset = [atoms[0].x, atoms[0].y, atoms[0].z].map((v, axis) => v - original[0].xyz[axis]);
      for (let i = 0; i < atoms.length; i++) {
        const xyz = [atoms[i].x, atoms[i].y, atoms[i].z];
        xyz.forEach((v, axis) => assert.ok(Math.abs(v - original[i].xyz[axis] - offset[axis]) < 1e-12));
        if (progress === 1) assert.deepEqual(xyz, original[i].xyz);
      }
      assert.deepEqual(diagnostics.camera, started.camera);
    }
    cameras.push(started.camera);
    const finalStart = scene.renderedViews.length;
    const done = adapter.endApproach({ preserveCamera: true });
    assert.equal(done.approachActive, false);
    assert.equal(done.approachDisplayAtomCount, 0);
    assert.equal(canvas.style.pointerEvents, '');
    assert.deepEqual(done.camera, started.camera);
    assert.ok(scene.renderedViews.slice(finalStart).every((view) => JSON.stringify(view) === JSON.stringify(started.camera)),
      'completion never renders a temporary different view');
    assert.equal(done.activeMeasurement.datasetId, dataset.id);
    assert.equal(done.activeMeasurement.atomAId, dataset.contacts[0].protein_atom_id);
    assert.equal(scene.shapes.filter((shape) => shape.kind === 'cylinder').length, 1);
    assert.ok(scene.selectedAtoms({}).every((atom) => !atom.properties.coxApproach && !atom.properties.coxMatrixFrame));
    assert.equal(done.maxCoordinateDeltaAngstrom, 0);
  }
  assert.ok(cameras.every((view) => JSON.stringify(view) === JSON.stringify(cameras[0])), 'all cases share one framing camera');
  assert.equal(JSON.stringify(data), before);
  adapter.destroy();
});

test('cancellation restores the former view and all context/source switches release the display copy', () => {
  const { adapter, scene, canvas, errors } = harness();
  adapter.setData(data);
  adapter.renderState(state('cox2-celecoxib', 'prediction', { dimProtein: true }));
  adapter.rotate('down');
  const previous = adapter.getDiagnostics().camera;
  adapter.beginApproach();
  adapter.setApproachProgress(.5);
  assert.ok(scene.models[0].selectedAtoms({}).filter((atom) => atom.style.cartoon).every((atom) => atom.style.cartoon.opacity === .06));
  assert.deepEqual(adapter.endApproach().camera, previous);
  assert.equal(canvas.style.pointerEvents, '');
  adapter.beginApproach();
  adapter.renderState(state('cox1-celecoxib', 'experiment'));
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.equal(canvas.style.pointerEvents, '');
  assert.deepEqual(adapter.getDiagnostics().loadedSources, ['cox1-celecoxib-experiment']);
  adapter.beginApproach();
  adapter.resetView();
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.equal(canvas.style.pointerEvents, '');
  adapter.beginApproach();
  canvas.listeners.get('webglcontextlost')({ preventDefault() {} });
  assert.equal(errors.length, 1);
  assert.throws(() => adapter.setApproachProgress(.5), /bereit/);
  adapter.destroy(); adapter.destroy();
  assert.equal(scene.destroyCalls, 1);
  assert.equal(canvas.style.pointerEvents, '');
  assert.equal(canvas.listeners.size, 0);
});

test('all eight near animations fit a complete shared path frame on desktop and narrow viewports without changing sources', () => {
  const { adapter, scene, element } = harness();
  const before = JSON.stringify(data);
  adapter.setData(data);
  adapter.renderState(state('cox2-ibuprofen'));
  const context = adapter.beginApproach().camera;
  adapter.endApproach();
  assert.throws(() => adapter.beginApproach({ cameraMode: 'invalid' }), /Animationsansicht/);
  for (const [width, height] of [[800, 600], [340, 390], [1200, 420]]) {
    element.offsetWidth = width; element.offsetHeight = height;
    const cameras = [];
    for (const dataset of data.datasets) {
      adapter.renderState(state(dataset.case_id, dataset.role, { contactId: dataset.contacts[0].id, dimProtein: false }));
      const preview = adapter.frameApproach('closeup');
      assert.equal(preview.approachActive, false);
      const started = adapter.beginApproach({ cameraMode: 'closeup' });
      cameras.push(started.camera);
      assert.deepEqual(started.camera, preview.camera);
      assert.deepEqual(started.camera.slice(0, 3), context.slice(0, 3));
      assert.deepEqual(started.camera.slice(4), context.slice(4));
      assert.equal(started.approachCameraMode, 'closeup');
      if (width === 800) assert.ok(started.camera[3] > context[3], 'near view increases desktop magnification');
      for (const progress of [0, .34, .71, 1]) {
        adapter.setApproachProgress(progress);
        const moving = scene.selectedAtoms({ predicate: (a) => a.properties.coxApproach });
        for (const p of scene.modelToScreen(moving)) assert.ok(p.x > 123 && p.x < 123 + width && p.y > 456 && p.y < 456 + height);
        const hotspots = new Set([...dataset.contacts.map((c) => c.hotspot_id), 'site523']);
        const anchors = dataset.mapping.hotspots.filter((row) => hotspots.has(row.id))
          .flatMap((row) => row.atom_ids.map((id) => point(dataset.byId.get(id))));
        for (const p of scene.modelToScreen(anchors)) assert.ok(p.x > 123 && p.x < 123 + width && p.y > 456 && p.y < 456 + height);
        assert.deepEqual(adapter.getDiagnostics().camera, started.camera);
      }
      const completed = adapter.endApproach({ preserveCamera: true });
      assert.deepEqual(completed.camera, started.camera);
      assert.equal(completed.activeMeasurement.distanceAngstrom, matrixContact(dataset, dataset.contacts[0].id).distance);
      assert.equal(completed.maxCoordinateDeltaAngstrom, 0);
      assert.deepEqual(adapter.beginApproach().camera, context);
      adapter.endApproach();
    }
    assert.ok(cameras.every((view) => JSON.stringify(view) === JSON.stringify(cameras[0])), 'all sources use one close-up frame');
  }
  assert.equal(JSON.stringify(data), before);
  adapter.destroy();
});

test('near matrix playback reframes on resize without advancing atoms and cancels cleanly on source change', () => {
  const { adapter, scene, element, canvas } = harness();
  adapter.setData(data);
  adapter.renderState(state('cox1-celecoxib', 'prediction'));
  adapter.rotate('left');
  const previous = adapter.getDiagnostics().camera;
  const original = adapter.beginApproach({ cameraMode: 'closeup' }).camera;
  adapter.setApproachProgress(.48);
  const ghost = scene.models.at(-1);
  const xyz = Array.from(ghost.selectedAtoms({})).map((a) => [a.x, a.y, a.z]);
  element.offsetWidth = 340; element.offsetHeight = 390;
  adapter.resize();
  assert.notDeepEqual(adapter.getDiagnostics().camera, original);
  assert.equal(adapter.getDiagnostics().approachProgress, .48);
  assert.deepEqual(Array.from(ghost.selectedAtoms({})).map((a) => [a.x, a.y, a.z]), xyz);
  assert.deepEqual(adapter.endApproach().camera, previous);
  adapter.beginApproach({ cameraMode: 'closeup' });
  adapter.renderState(state('cox2-ibuprofen', 'experiment'));
  assert.equal(adapter.getDiagnostics().approachActive, false);
  assert.equal(canvas.style.pointerEvents, '');
  assert.equal(adapter.getDiagnostics().maxCoordinateDeltaAngstrom, 0);
  adapter.destroy();
});
