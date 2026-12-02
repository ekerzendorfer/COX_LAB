/**
 * Data-path checks use the actual pinned 3Dmol parser and GLModel.
 * Only GLViewer drawing/camera/lifecycle calls are recorded by a narrow stub.
 * Passing these tests is NOT evidence of successful WebGL rendering, visual
 * legibility, clipping, lighting, or correct on-screen pointer interaction.
 */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import vm from 'node:vm';
import { createMolecularViewer, proteinPdb, makeLigandSpecs, validateViewSnapshot } from '../web/viewer.mjs';

const root = new URL('../', import.meta.url);
const read = (path) => readFileSync(new URL(path, root), 'utf8');
const dataset = 'data/4ph9/0.2a/';
const reference = Object.fromEntries([
  ['manifest', 'manifest.json'], ['structure', 'structure.json'],
  ['mapping', 'residue-mapping.json'], ['topology', 'ligand-topology.json'],
  ['validation', 'validation.json'],
].map(([key, file]) => [key, JSON.parse(read(dataset + file))]));
const rawById = new Map(reference.structure.atoms.map((atom) => [atom.id, atom]));

function sourceLoop(text, category) {
  const lines = text.split(/\r?\n/), prefix = `${category}.`;
  let at = lines.findIndex((line) => line.trim().startsWith(prefix));
  assert.ok(at >= 0, `Original source contains ${category}`);
  const fields = [], rows = [];
  while (lines[at]?.trim().startsWith(prefix)) fields.push(lines[at++].trim().slice(prefix.length));
  while (at < lines.length) {
    const line = lines[at++].trim();
    if (!line) continue;
    if (line.startsWith('#') || line === 'loop_' || line.startsWith('_')) break;
    const values = line.match(/'(?:[^']*)'|"(?:[^"]*)"|\S+/g).map((value) => {
      const quoted = (value.startsWith("'") && value.endsWith("'")) || (value.startsWith('"') && value.endsWith('"'));
      return quoted ? value.slice(1, -1) : value;
    });
    assert.equal(values.length, fields.length, 'Reviewed source loop has complete single-line records');
    rows.push(Object.fromEntries(fields.map((field, index) => [field, values[index]])));
  }
  return rows;
}

const originalAtoms = sourceLoop(read(dataset + 'source/4PH9.cif'), '_atom_site');
const originalById = new Map(originalAtoms.map((atom) => [`4ph9:${atom.pdbx_PDB_model_num}:${atom.id}`, atom]));
const sourcePoint = (id) => {
  const atom = originalById.get(id);
  assert.ok(atom, `Original source atom ${id} exists`);
  return { x: Number(atom.Cartn_x), y: Number(atom.Cartn_y), z: Number(atom.Cartn_z) };
};

const vendorSource = read('vendor/3dmol-3.0.0.min.js');
const vendorManifest = JSON.parse(read('vendor/3dmol-manifest.json'));
const sandbox = {
  console, TextDecoder, TextEncoder, setTimeout, clearTimeout, URL, Blob,
  document: {}, navigator: { userAgent: 'node-adapter-test' },
};
sandbox.window = sandbox;
sandbox.self = sandbox;
vm.runInNewContext(vendorSource, sandbox, { filename: '3dmol-3.0.0.min.js' });
const realMol = sandbox['3Dmol'];

function deepFreeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.freeze(value);
    Object.values(value).forEach(deepFreeze);
  }
  return value;
}
deepFreeze(reference);

test('temporary protein PDB and the pinned real parser preserve every selected original protein atom', () => {
  assert.equal(realMol.buildInfo.version, '3.0.0');
  assert.equal(createHash('sha256').update(vendorSource).digest('hex'),
    vendorManifest.files.find((file) => file.file === '3dmol-3.0.0.min.js').sha256);
  for (const chain of ['A', 'B']) {
    const source = originalAtoms.filter((atom) => atom.group_PDB === 'ATOM'
      && atom.label_asym_id === chain && ['.', 'A'].includes(atom.label_alt_id));
    const raw = source.map((atom) => rawById.get(`4ph9:${atom.pdbx_PDB_model_num}:${atom.id}`));
    assert.equal(source.length, 4472);
    const pdb = proteinPdb(raw), lines = pdb.trimEnd().split('\n');
    assert.equal(lines.pop(), 'END');
    assert.equal(lines.length, source.length);
    const parsed = realMol.Parsers.pdb(pdb, { keepH: true, altLoc: '*', assignBonds: true, doAssembly: false })[0];
    assert.equal(parsed.length, source.length);
    for (let index = 0; index < source.length; index += 1) {
      const row = source[index], line = lines[index], atom = parsed[index];
      assert.equal(line.slice(0, 6), 'ATOM  ');
      assert.equal(line.slice(6, 11).trim(), row.id);
      assert.equal(line.slice(12, 16).trim(), row.label_atom_id);
      assert.equal(line.slice(16, 17).trim(), row.label_alt_id === '.' ? '' : row.label_alt_id);
      assert.equal(line.slice(17, 20).trim(), row.label_comp_id);
      assert.equal(line.slice(21, 22), row.auth_asym_id);
      assert.equal(line.slice(22, 26).trim(), row.auth_seq_id);
      assert.deepEqual([Number(line.slice(30, 38)), Number(line.slice(38, 46)), Number(line.slice(46, 54))],
        [Number(row.Cartn_x), Number(row.Cartn_y), Number(row.Cartn_z)]);
      assert.equal(Number(line.slice(54, 60)), Number(row.occupancy));
      assert.equal(Number(line.slice(60, 66)), Number(row.B_iso_or_equiv));
      assert.equal(line.slice(76, 78).trim(), row.type_symbol);
      assert.equal(String(atom.serial), row.id);
      assert.equal(atom.atom, row.label_atom_id);
      assert.equal(atom.chain, row.auth_asym_id);
      assert.equal(atom.resi, Number(row.auth_seq_id));
      assert.deepEqual([atom.x, atom.y, atom.z], [Number(row.Cartn_x), Number(row.Cartn_y), Number(row.Cartn_z)]);
    }
  }
});

test('the pinned real GLModel retains the four CCD graphs, original coordinates and render-only Fe capitalization', () => {
  for (const [index, instance] of reference.topology.instances.entries()) {
    const raw = instance.atoms.map((atom) => rawById.get(atom.id));
    const specs = makeLigandSpecs(raw, instance);
    const model = new realMol.GLModel(index);
    model.addAtoms(specs);
    const displayed = Array.from(model.selectedAtoms({}));
    assert.equal(displayed.length, instance.component_id === 'IBP' ? 15 : 43);
    const names = new Set(raw.map((atom) => atom.label_atom_id));
    const ccd = sourceLoop(read(dataset + `source/${instance.component_id}.cif`), '_chem_comp_bond');
    const expectedGraph = ccd.filter((bond) => names.has(bond.atom_id_1) && names.has(bond.atom_id_2))
      .map((bond) => `${[bond.atom_id_1, bond.atom_id_2].sort().join('|')}|${bond.value_order}`).sort();
    const actualGraph = [];
    for (const [atomIndex, atom] of displayed.entries()) {
      const id = atom.properties.coxAtomId, source = originalById.get(id);
      assert.ok(source);
      assert.notStrictEqual(specs[atomIndex], raw[atomIndex]);
      assert.equal(atom.atom, source.label_atom_id);
      assert.equal(atom.properties.coxAuthChain, source.auth_asym_id);
      assert.equal(atom.properties.coxLabelChain, source.label_asym_id);
      assert.equal(String(atom.serial), source.id);
      assert.deepEqual({ x: atom.x, y: atom.y, z: atom.z }, sourcePoint(id));
      for (let bondIndex = 0; bondIndex < atom.bonds.length; bondIndex += 1) {
        const partnerIndex = atom.bonds[bondIndex];
        assert.ok(displayed[partnerIndex], 'Bond endpoint remains in the same instance');
        if (atomIndex < partnerIndex) {
          const order = { 1: 'SING', 2: 'DOUB', 3: 'TRIP' }[atom.bondOrder[bondIndex]];
          actualGraph.push(`${[atom.atom, displayed[partnerIndex].atom].sort().join('|')}|${order}`);
        }
        const partner = displayed[partnerIndex];
        if (atom.elem === 'Fe' || partner.elem === 'Fe') assert.equal(atom.bondStyles[bondIndex].iswire, true);
      }
      if (source.type_symbol === 'FE') {
        assert.equal(atom.elem, 'Fe');
        assert.equal(rawById.get(id).element, 'FE');
      }
    }
    assert.deepEqual(actualGraph.sort(), expectedGraph);
  }
});

function harness({ failConstruction = false, existingCanvas = false, dpr = 1,
  width = 800, height = 600, failCapture = false, emptyCapture = false, nullContext = false } = {}) {
  const canvases = [], errors = [], clicks = [], grids = [], captures = [], compositions = [];
  const pngStub = 'data:image/png;base64,STUB_NOT_A_RENDERED_PNG';
  // PNG composition is deliberately a narrow call-recording stub. It tests
  // restoration and empty-frame error handling, not image pixels or legibility.
  const ownerDocument = {
    defaultView: { devicePixelRatio: dpr },
    createElement(tag) {
      assert.equal(tag, 'canvas');
      const output = { width: 0, height: 0, toDataURL: () => pngStub };
      const context = {
        fillStyle: '',
        fillRect(...args) { this.fill = args; },
        drawImage(...args) { this.draw = args; },
        getImageData() {
          const rgb = [1, 3, 5].map((at) => parseInt(this.fillStyle.slice(at, at + 2), 16));
          return { data: new Uint8ClampedArray([...(emptyCapture ? rgb : [255, 0, 0]), 255]) };
        },
      };
      output.getContext = (kind) => { assert.equal(kind, '2d'); return context; };
      compositions.push({ output, context });
      return output;
    },
  };
  const makeCanvas = () => {
    const listeners = new Map();
    const canvas = {
      listeners, removed: false, width: Math.floor(width * dpr), height: Math.floor(height * dpr),
      style: { cssText: `width: ${width}px; height: ${height}px;` }, ownerDocument,
      addEventListener: (name, handler) => listeners.set(name, handler),
      removeEventListener: (name, handler) => { if (listeners.get(name) === handler) listeners.delete(name); },
      remove: () => { canvas.removed = true; canvases.splice(canvases.indexOf(canvas), 1); },
    };
    return canvas;
  };
  if (existingCanvas) canvases.push(makeCanvas());
  const element = {
    offsetWidth: width, offsetHeight: height, ownerDocument,
    querySelectorAll: (selector) => { assert.equal(selector, 'canvas'); return [...canvases]; },
    querySelector: (selector) => { assert.equal(selector, 'canvas'); return canvases[0] || null; },
  };
  const scene = {
    models: [], shapes: [], labels: [], renderCalls: 0, resizeCalls: 0, destroyCalls: 0,
    zoomToCalls: 0, view: [0, 0, 0, 1, 0, 0, 0, 1], width, height, background: '#101b2a',
    addModel() { const model = new realMol.GLModel(this.models.length); this.models.push(model); return model; },
    removeAllModels() { this.models = []; },
    selectedAtoms(selection) { return this.models.flatMap((model) => Array.from(model.selectedAtoms(selection))); },
    setClickable(selection, enabled, callback) { assert.equal(enabled, true); this.click = callback; },
    addStyle(selection, style) { this.models.forEach((model) => model.setStyle(selection, style, true)); },
    removeAllLabels() { this.labels = []; }, removeAllShapes() { this.shapes = []; },
    addLabel(text, style) { this.labels.push({ text, style }); },
    addLine(spec) { this.shapes.push({ kind: 'line', ...spec }); },
    addCylinder(spec) { this.shapes.push({ kind: 'cylinder', ...spec }); },
    getView() { return [...this.view]; }, setView(value) { this.view = [...value]; },
    // This records adapter camera contracts; it does not emulate WebGL or
    // assert that these numbers reproduce 3Dmol's real projection matrices.
    zoomTo(selection) {
      this.zoomToCalls += 1;
      const atoms = this.selectedAtoms(selection);
      assert.ok(atoms.length > 0, 'Camera focus resolves to original model atoms');
      this.view = ['x', 'y', 'z'].map((axis) => atoms.reduce((sum, atom) => sum + atom[axis], 0) / atoms.length)
        .concat([atoms.length, 0, 0, 0, 1]);
    },
    rotate(degrees, axis) {
      this.view[axis === 'x' ? 4 : 5] += degrees / 180;
      const norm = Math.hypot(...this.view.slice(4));
      this.view = this.view.slice(0, 4).concat(this.view.slice(4).map((number) => number / norm));
    },
    zoom(factor) { this.view[3] *= factor; }, setSlab(near, far) { this.slab = [near, far]; },
    updateCanvas() {
      const canvas = this.getCanvas();
      canvas.width = Math.floor(this.width * dpr); canvas.height = Math.floor(this.height * dpr);
      canvas.style.cssText = `width: ${this.width}px; height: ${this.height}px;`;
    },
    setWidth(value) { this.width = value; this.updateCanvas(); return this; },
    setHeight(value) { this.height = value; this.updateCanvas(); return this; },
    setBackgroundColor(value) { this.background = value; return this; },
    getCanvas() { return canvases.at(-1); },
    getRenderer() { return { getContext: () => nullContext ? null : { isContextLost: () => false } }; },
    pngURI() {
      captures.push({ width: this.getCanvas().width, height: this.getCanvas().height,
        camera: this.getView(), labels: structuredClone(this.labels), background: this.background });
      if (failCapture) throw new Error('Test: PNG capture failed');
      return pngStub;
    },
    render() { this.renderCalls += 1; return this; },
    resize() { this.resizeCalls += 1; this.width = element.offsetWidth; this.height = element.offsetHeight; this.updateCanvas(); return this; },
    destroy() { this.destroyCalls += 1; },
  };
  const previous = globalThis.$3Dmol;
  globalThis.$3Dmol = {
    Parsers: realMol.Parsers, buildInfo: realMol.buildInfo,
    createViewerGrid(target, configuration, options) {
      assert.strictEqual(target, element);
      grids.push({ configuration, options });
      canvases.push(makeCanvas());
      if (failConstruction) throw new Error('Test: no available GL context');
      return [[scene]];
    },
  };
  let adapter;
  try {
    adapter = createMolecularViewer(element, {
      onAtomSelected: (atom) => clicks.push(atom), onError: (error) => errors.push(error),
    });
  } catch (error) {
    globalThis.$3Dmol = previous;
    return { error, scene, canvases, grids };
  }
  globalThis.$3Dmol = previous;
  return { adapter, scene, canvases, grids, errors, clicks, element, captures, compositions, pngStub };
}

test('adapter passes exact A/B measurement endpoints to the viewer and preserves camera on layer changes', () => {
  const { adapter, scene, grids, clicks } = harness();
  assert.deepEqual(grids[0].configuration, { rows: 1, cols: 1, control_all: false });
  adapter.setReference(reference);
  const expected = {
    A: [['arg120', '4ph9:1:731', '4ph9:1:9125'], ['tyr355', '4ph9:1:2667', '4ph9:1:9125'], ['ser530', '4ph9:1:4117', '4ph9:1:9125']],
    B: [['arg120', '4ph9:1:5246', '4ph9:1:9284'], ['tyr355', '4ph9:1:7182', '4ph9:1:9284'], ['ser530', '4ph9:1:8623', '4ph9:1:9284']],
  };
  for (const chain of ['A', 'B']) {
    for (const [contactId, first, second] of expected[chain]) {
      const diagnostics = adapter.renderState({ chain, view: 'contacts', contactId });
      assert.equal(diagnostics.displayedAtomCount, 4530);
      assert.equal(diagnostics.maxCoordinateDeltaAngstrom, 0);
      assert.equal(diagnostics.coordinateTransformApplied, false);
      assert.equal(diagnostics.activeMeasurement.atomAId, first);
      assert.equal(diagnostics.activeMeasurement.atomBId, second);
      const lines = scene.shapes.filter((shape) => shape.kind === 'cylinder');
      assert.equal(lines.length, 1);
      assert.deepEqual(lines[0].start, sourcePoint(first));
      assert.deepEqual(lines[0].end, sourcePoint(second));
      assert.equal(lines[0].dashed, true);
      assert.ok(scene.labels.some((label) => label.text === `Ibuprofen · ${chain === 'A' ? 'O2' : 'O1'}`));
      const rendered = scene.selectedAtoms({}).find((atom) => atom.properties.coxAtomId === first);
      scene.click(rendered);
      assert.strictEqual(clicks.at(-1), rawById.get(first));
    }
  }
  adapter.renderState({ chain: 'A', view: 'pocket' });
  adapter.rotate('left');
  adapter.zoom(1.2);
  const userView = scene.getView(), cameraCalls = scene.zoomToCalls;
  for (const options of [
    { showLabels: false }, { showLabels: false, showWater: true },
    { showLabels: false, showWater: true, showPartner: true },
  ]) {
    adapter.renderState({ chain: 'A', view: 'pocket', ...options });
    assert.deepEqual(scene.getView(), userView);
    assert.equal(scene.zoomToCalls, cameraCalls);
  }
  assert.equal(adapter.getDiagnostics().displayedAtomCount, 10187);
  assert.equal(scene.labels.length, 0);
  const firstReset = adapter.resetView();
  adapter.rotate('up');
  adapter.zoom(0.8);
  assert.notDeepEqual(scene.getView(), firstReset);
  assert.deepEqual(adapter.resetView(), firstReset);
  assert.deepEqual(scene.getView(), firstReset);
  adapter.destroy();
});

test('context loss, failed construction and repeated teardown do not retain an active adapter', () => {
  const failed = harness({ failConstruction: true, existingCanvas: true });
  assert.match(failed.error.message, /WebGL/);
  assert.equal(failed.canvases.length, 1, 'Only the newly created failed canvas is removed');
  const { adapter, scene, canvases, errors } = harness();
  adapter.setReference(reference);
  adapter.renderState({ chain: 'A', view: 'overview' });
  adapter.resize();
  assert.equal(scene.resizeCalls, 1);
  let prevented = false;
  canvases[0].listeners.get('webglcontextlost')({ preventDefault: () => { prevented = true; } });
  assert.equal(prevented, true);
  assert.equal(errors.length, 1);
  assert.equal(adapter.getDiagnostics().contextLost, true);
  assert.throws(() => adapter.renderState({ chain: 'B', view: 'overview' }), /nicht verfügbar/);
  assert.throws(() => adapter.rotate('left'), /nicht verfügbar/);
  adapter.resize();
  assert.equal(scene.resizeCalls, 1);
  adapter.destroy();
  adapter.destroy();
  assert.equal(scene.destroyCalls, 1);
  assert.equal(canvases[0].listeners.size, 0);
  assert.equal(adapter.getDiagnostics().destroyed, true);
});

test('camera snapshots reject malformed values before any selection or camera mutation', () => {
  const { adapter, scene } = harness();
  adapter.setReference(reference);
  adapter.renderState({ chain: 'B', view: 'contacts', contactId: 'tyr355', showWater: true });
  adapter.rotate('right');
  const original = adapter.getViewSnapshot();
  assert.deepEqual(original.viewport, { width: 800, height: 600 });
  const validated = validateViewSnapshot(original);
  assert.deepEqual(validated, original);
  assert.notStrictEqual(validated.camera, original.camera);
  assert.notStrictEqual(validated.state, original.state);
  assert.notStrictEqual(validated.viewport, original.viewport);
  const bad = [
    null, {}, { ...original, extra: true },
    { ...original, camera: original.camera.slice(0, 7) },
    { ...original, camera: [NaN, ...original.camera.slice(1)] },
    { ...original, camera: ['0', ...original.camera.slice(1)] },
    { ...original, camera: [1e100, ...original.camera.slice(1)] },
    { ...original, camera: original.camera.slice(0, 4).concat([0, 0, 0, 0]) },
    { ...original, state: { ...original.state, chain: 'C' } },
    { ...original, state: { ...original.state, contactId: 'unknown' } },
    { ...original, state: { ...original.state, showWater: 'false' } },
    { ...original, state: { ...original.state, unrelated: true } },
    { ...original, viewport: { width: 0, height: 600 } },
    { ...original, viewport: { width: 800, height: Infinity } },
  ];
  const renders = scene.renderCalls;
  for (const candidate of bad) {
    assert.throws(() => adapter.restoreViewSnapshot(candidate));
    assert.deepEqual(adapter.getViewSnapshot(), original);
    assert.equal(scene.renderCalls, renders);
  }
  adapter.renderState({ chain: 'A', view: 'overview' });
  assert.deepEqual(adapter.restoreViewSnapshot(original), original);
  assert.equal(adapter.getDiagnostics().activeMeasurement.atomBId, '4ph9:1:9284');
  assert.equal(adapter.getDiagnostics().maxCoordinateDeltaAngstrom, 0);
  adapter.destroy();
});

test('PNG export uses the saved crop across screen sizes and restores camera, labels, size and CSS', () => {
  const { adapter, scene, element, captures, compositions, canvases, pngStub } = harness({ dpr: 2 });
  adapter.setReference(reference);
  adapter.renderState({ chain: 'A', view: 'contacts', contactId: 'arg120' });
  adapter.rotate('left');
  const saved = adapter.getViewSnapshot();
  element.offsetWidth = 1200; element.offsetHeight = 500;
  adapter.resize();
  adapter.restoreViewSnapshot(saved);
  const camera = scene.getView(), css = canvases[0].style.cssText;
  const sourceLabels = structuredClone(scene.labels);
  const coordinateFingerprint = scene.selectedAtoms({}).map((atom) => [atom.properties.coxAtomId, atom.x, atom.y, atom.z]);
  assert.deepEqual(adapter.getViewSnapshot().viewport, saved.viewport);
  assert.equal(adapter.exportImage({ width: 2400, height: 1800 }), pngStub);
  assert.deepEqual(captures.at(-1).camera, camera);
  assert.deepEqual([captures.at(-1).width, captures.at(-1).height], [2400, 1800]);
  assert.equal(captures.at(-1).labels[0].style.fontSize, sourceLabels[0].style.fontSize * 1.5);
  assert.deepEqual(compositions.at(-1).context.draw.slice(1), [0, 0, 2400, 1800]);
  assert.deepEqual([scene.width, scene.height, canvases[0].width, canvases[0].height], [1200, 500, 2400, 1000]);
  assert.deepEqual(scene.getView(), camera);
  assert.deepEqual(scene.labels, sourceLabels);
  assert.equal(canvases[0].style.cssText, css);
  assert.equal(scene.background, '#101b2a');
  assert.deepEqual(scene.selectedAtoms({}).map((atom) => [atom.properties.coxAtomId, atom.x, atom.y, atom.z]), coordinateFingerprint);
  adapter.exportImage({ width: 2400, height: 1800, sourceViewport: { width: 1200, height: 500 } });
  assert.deepEqual([captures.at(-1).width, captures.at(-1).height], [2400, 1000]);
  assert.deepEqual(compositions.at(-1).context.draw.slice(1), [0, 400, 2400, 1000]);
  assert.deepEqual(adapter.getViewSnapshot(), saved);
  // A pointer camera change not routed through adapter.rotate must also retire
  // the saved viewport, so subsequent exports match the newly observed view.
  scene.rotate(15, 'y');
  assert.deepEqual(adapter.getViewSnapshot().viewport, { width: 1200, height: 500 });
  adapter.destroy();
});

test('failed or empty PNG captures restore the view, while absent contexts and invalid sizes fail early', () => {
  for (const option of [{ failCapture: true }, { emptyCapture: true }, { nullContext: true }]) {
    const { adapter, scene, canvases, captures } = harness(option);
    adapter.setReference(reference);
    adapter.renderState({ chain: 'B', view: 'pocket' });
    adapter.zoom(1.1);
    const before = adapter.getViewSnapshot(), css = canvases[0].style.cssText;
    const labels = structuredClone(scene.labels);
    assert.throws(() => adapter.exportImage({ width: 2400, height: 1800 }),
      /PNG capture failed|keine sichtbare Struktur|WebGL/);
    assert.deepEqual(adapter.getViewSnapshot(), before);
    assert.deepEqual(scene.labels, labels);
    assert.equal(canvases[0].style.cssText, css);
    assert.deepEqual([scene.width, scene.height, canvases[0].width, canvases[0].height], [800, 600, 800, 600]);
    assert.equal(scene.background, '#101b2a');
    if (option.nullContext) assert.equal(captures.length, 0);
    adapter.destroy();
  }
  const { adapter, captures } = harness();
  adapter.setReference(reference);
  adapter.renderState({ chain: 'A', view: 'overview' });
  for (const options of [{ width: 0 }, { height: 5000 }, { width: 2400.5 },
    { background: 'red' }, { sourceViewport: { width: 0, height: 600 } }]) {
    assert.throws(() => adapter.exportImage(options));
  }
  assert.equal(captures.length, 0);
  adapter.destroy();
});
