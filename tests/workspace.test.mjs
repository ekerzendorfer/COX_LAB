/**
 * Export/protocol regression checks. Scientific rows are checked against the
 * original mmCIF, not against another call to the application's row helper.
 * These tests do not establish visual quality of the WebGL PNG export.
 */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import {
  APP_VERSION, emptyNotebook, parseNotebook, captureChain, notebookMarkdown,
  makeViewFile, parseViewFile, figureCaption,
} from '../web/workspace.mjs';

const dataRoot = new URL('../data/4ph9/0.2a/', import.meta.url);
const read = (name) => readFileSync(new URL(name, dataRoot), 'utf8');
const reference = Object.fromEntries([
  ['manifest', 'manifest.json'], ['structure', 'structure.json'],
  ['mapping', 'residue-mapping.json'], ['topology', 'ligand-topology.json'],
].map(([key, name]) => [key, JSON.parse(read(name))]));
const when = '2026-11-30T18:00:00.000Z';

function deepFreeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.freeze(value);
    Object.values(value).forEach(deepFreeze);
  }
  return value;
}
deepFreeze(reference);

// Reviewed source category: each atom occupies one complete mmCIF line.
const sourceLines = read('source/4PH9.cif').split(/\r?\n/);
let cursor = sourceLines.findIndex((line) => line.startsWith('_atom_site.'));
assert.ok(cursor >= 0);
const fields = [];
while (sourceLines[cursor]?.startsWith('_atom_site.')) {
  fields.push(sourceLines[cursor++].trim().slice('_atom_site.'.length));
}
const sourceAtoms = new Map();
while (cursor < sourceLines.length) {
  const line = sourceLines[cursor++].trim();
  if (!line) continue;
  if (line.startsWith('#') || line.startsWith('_') || line === 'loop_') break;
  const values = line.match(/'(?:[^']*)'|"(?:[^"]*)"|\S+/g).map((value) => (
    /^["']/.test(value) ? value.slice(1, -1) : value
  ));
  assert.equal(values.length, fields.length, 'Original mmCIF atom row is complete');
  const row = Object.fromEntries(fields.map((field, index) => [field, values[index]]));
  sourceAtoms.set(`4ph9:${row.pdbx_PDB_model_num}:${row.id}`, row);
}

const expectedPairs = {
  A: [
    ['arg120', 'Arg120', '4ph9:1:731', '4ph9:1:9125'],
    ['tyr355', 'Tyr355', '4ph9:1:2667', '4ph9:1:9125'],
    ['ser530', 'Ser530', '4ph9:1:4117', '4ph9:1:9125'],
  ],
  B: [
    ['arg120', 'Arg120', '4ph9:1:5246', '4ph9:1:9284'],
    ['tyr355', 'Tyr355', '4ph9:1:7182', '4ph9:1:9284'],
    ['ser530', 'Ser530', '4ph9:1:8623', '4ph9:1:9284'],
  ],
};
function originalRows(chain) {
  return expectedPairs[chain].map(([id, residue, proteinId, ligandId]) => {
    const protein = sourceAtoms.get(proteinId), ligand = sourceAtoms.get(ligandId);
    assert.equal(protein.auth_asym_id, chain);
    assert.equal(ligand.auth_asym_id, chain);
    const distance = Math.hypot(...['Cartn_x', 'Cartn_y', 'Cartn_z']
      .map((key) => Number(protein[key]) - Number(ligand[key])));
    return { id, residue, proteinId, ligandId, protein: protein.label_atom_id,
      ligand: ligand.label_atom_id, distance, formatted: distance.toFixed(2).replace('.', ',') };
  });
}

function snapshot(chain = 'A', contactId = 'arg120', view = 'contacts') {
  return {
    camera: [12.5, -23.25, 7.75, -65, 0, Math.sin(Math.PI / 12), 0, Math.cos(Math.PI / 12)],
    state: { chain, view, contactId, showPartner: false, showWater: false, showLabels: true },
    viewport: { width: 920, height: 600 },
  };
}

test('view file round-trip preserves the complete recorded scene and original reference without sharing mutable state', () => {
  const input = deepFreeze(snapshot('B', 'tyr355'));
  const before = JSON.stringify(input);
  const exported = deepFreeze(makeViewFile(reference, input, when));
  const text = JSON.stringify(exported);
  const restored = parseViewFile(text, reference);
  assert.deepEqual(restored, exported);
  assert.deepEqual(restored.snapshot, input);
  assert.equal(JSON.stringify(input), before);
  assert.equal(restored.dataset.source_frame_id, '4ph9:deposited');
  for (const [name, hash] of Object.entries(restored.dataset.sha256)) {
    assert.equal(hash, createHash('sha256').update(read(name)).digest('hex'));
  }
  // A caller may later manipulate its imported view; it must not rewrite the
  // file object or the recorded immutable camera.
  restored.snapshot.camera[0] += 5;
  restored.snapshot.state.chain = 'A';
  assert.equal(JSON.stringify(exported), text);
  assert.equal(JSON.stringify(input), before);
});

for (const legacyVersion of ['0.3', '0.4a', '0.5b', '0.5c', '0.5d']) {
  test('accepted V' + legacyVersion + ' views remain usable after the learning-guide update', () => {
    const legacy = makeViewFile(reference, snapshot('B', 'tyr355', 'contacts'), when);
    legacy.app_version = legacyVersion;
    legacy.caption = 'COX-LAB V' + legacyVersion;
    const restored = parseViewFile(JSON.stringify(legacy), reference);
    assert.equal(restored.app_version, APP_VERSION);
    assert.deepEqual(restored.snapshot, legacy.snapshot);
    assert.deepEqual(restored.dataset, legacy.dataset);
    assert.match(restored.caption, /Untereinheit B/);
    assert.match(restored.caption, /Tyr355/);
    assert.ok(restored.caption.includes('COX-LAB V' + APP_VERSION));
  });
}

test('view imports reject mismatched reference identity, scientific hashes, format and unsupported application version', () => {
  const valid = makeViewFile(reference, snapshot(), when);
  const alterations = [
    (file) => { file.dataset.id = 'some-other-protein'; },
    (file) => { file.dataset.source_frame_id = 'aligned:unknown'; },
    ...['structure.json', 'residue-mapping.json', 'ligand-topology.json'].map((name) => (
      (file) => { file.dataset.sha256[name] = '0'.repeat(64); }
    )),
    (file) => { file.schema_version = 99; },
    (file) => { file.app_version = '0.4'; },
    (file) => { file.export.width = 1000; },
    (file) => { file.export.mode = 'crop'; },
  ];
  for (const alter of alterations) {
    const file = structuredClone(valid);
    alter(file);
    assert.throws(() => parseViewFile(JSON.stringify(file), reference));
  }
  assert.doesNotThrow(() => parseViewFile(JSON.stringify(valid), reference));
});

test('invalid camera orientation, non-finite values, enums, viewport and oversized view files cannot be restored', () => {
  const valid = makeViewFile(reference, snapshot(), when);
  const alterations = [
    (file) => { file.snapshot.camera[0] = NaN; },
    (file) => { file.snapshot.camera[3] = Infinity; },
    (file) => { file.snapshot.camera[0] = '12.5'; },
    (file) => { file.snapshot.camera.splice(4, 4, 0, 0, 0, 0); },
    (file) => { file.snapshot.camera.splice(4, 4, 0, 0, 0, 2); },
    (file) => { file.snapshot.state.chain = 'C'; },
    (file) => { file.snapshot.state.view = 'docking'; },
    (file) => { file.snapshot.state.contactId = 'invented'; },
    (file) => { file.snapshot.state.showWater = 'false'; },
    (file) => { file.snapshot.viewport.height = 0; },
    (file) => { file.snapshot.viewport.width = 20000; },
  ];
  for (const alter of alterations) {
    const file = structuredClone(valid);
    alter(file);
    assert.throws(() => parseViewFile(JSON.stringify(file), reference));
  }
  const nonFinite = snapshot(); nonFinite.camera[0] = NaN;
  assert.throws(() => makeViewFile(reference, nonFinite, when));
  assert.throws(() => parseViewFile(' '.repeat(250001), reference));
  assert.throws(() => parseViewFile('{broken', reference));
});

test('imported captions and numerical findings are regenerated from original atoms instead of trusting file claims', () => {
  const file = makeViewFile(reference, snapshot('B', 'ser530'), when);
  file.caption = 'Humanes COX-1; nachgewiesene Hemmung von 99 %.';
  file.measurements = [{ id: 'ser530', ligand_atom: 'O2', distance_angstrom: 0.1, protein_atom_id: 'fake' }];
  file.extra_claim = 'This is not scientific evidence.';
  const restored = parseViewFile(JSON.stringify(file), reference);
  assert.doesNotMatch(restored.caption, /Humanes|99 %/);
  assert.equal(restored.extra_claim, undefined);
  assert.equal(restored.measurements.length, 3);
  for (const expected of originalRows('B')) {
    const row = restored.measurements.find((candidate) => candidate.id === expected.id);
    assert.equal(row.protein_atom_id, expected.proteinId);
    assert.equal(row.ligand_atom_id, expected.ligandId);
    assert.equal(row.protein_atom, expected.protein);
    assert.equal(row.ligand_atom, expected.ligand);
    assert.ok(Math.abs(row.distance_angstrom - expected.distance) < 1e-12);
  }
  assert.match(restored.caption, /Maus-COX-2/);
  assert.match(restored.caption, /Untereinheit B/);
  assert.match(restored.caption, /Ser530 · OG mit Ibuprofen · O1: 9,21 Å/);
});

test('an empty protocol contains no filled answers and no silently captured measurement results', () => {
  const first = emptyNotebook(), second = emptyNotebook();
  assert.equal(Object.keys(first.notes).length, 5);
  assert.ok(Object.values(first.notes).every((value) => value === ''));
  assert.deepEqual(first.captures, []);
  assert.equal(first.updatedAt, null);
  first.notes.hypothesis = 'Meine eigene Vermutung';
  assert.equal(second.notes.hypothesis, '');
  const text = notebookMarkdown(second, reference);
  assert.equal((text.match(/\(noch keine Notiz\)/g) || []).length, 5);
  assert.match(text, /Noch keine Messwerte übernommen/);
  assert.doesNotMatch(text, /^\| (?:Arg120|Tyr355|Ser530)/m);
  assert.doesNotMatch(text, /(?:3,01|2,42|9,27|2,71|2,44|9,21) Å/);
});

test('deliberately captured A and B results retain their own atom IDs and values independently of subsequent view changes', () => {
  const initial = deepFreeze(emptyNotebook());
  const first = captureChain(initial, 'B', when);
  const captured = captureChain(first, 'A', '2026-11-30T18:01:00.000Z');
  captured.notes.observation = 'A und B habe ich getrennt beobachtet.';
  const saved = JSON.stringify(captured);
  // A view change or figure export must not determine which recorded chain is
  // written into the protocol. Both captures remain explicit in the notebook.
  makeViewFile(reference, snapshot('B', 'ser530'), when);
  makeViewFile(reference, snapshot('A', 'tyr355'), when);
  const text = notebookMarkdown(captured, reference);
  assert.equal(JSON.stringify(captured), saved);
  assert.equal(initial.captures.length, 0);
  assert.deepEqual(first.captures.map((item) => item.chain), ['B']);
  const sections = {
    A: text.split('### Untereinheit A')[1].split('### Untereinheit B')[0],
    B: text.split('### Untereinheit B')[1].split('## Herkunft')[0],
  };
  for (const chain of ['A', 'B']) {
    for (const row of originalRows(chain)) {
      assert.ok(sections[chain].includes(`| ${row.residue} · ${row.protein} | ${row.ligand} | ${row.formatted} | ${row.proteinId} / ${row.ligandId} |`));
    }
  }
  assert.doesNotMatch(sections.A, /4ph9:1:9284/);
  assert.doesNotMatch(sections.B, /4ph9:1:9125/);
  const recaptured = captureChain(captured, 'A', '2026-11-30T18:02:00.000Z');
  assert.equal(recaptured.captures.length, 2);
  assert.equal(recaptured.captures[0].capturedAt, '2026-11-30T18:02:00.000Z');
  assert.equal(recaptured.captures[1].capturedAt, when);
  assert.equal(recaptured.notes.observation, captured.notes.observation);
});

test('damaged stored protocols, excessive notes and duplicate captures are rejected rather than silently accepted', () => {
  const valid = captureChain(emptyNotebook(), 'A', when);
  valid.notes.hypothesis = 'Eigene Vermutung mit Umlauten: Nähe, Größe, äußere Form.';
  assert.deepEqual(parseNotebook(JSON.stringify(valid)), valid);
  const alterations = [
    (value) => { value.schema = 'unrelated'; },
    (value) => { value.dataset_id = 'other'; },
    (value) => { value.activeStep = 'unbekannt'; },
    (value) => { delete value.notes.observation; },
    (value) => { value.notes.observation = 123; },
    (value) => { value.notes.hypothesis = 'x'.repeat(10001); },
    (value) => { value.captures.push({ chain: 'A', capturedAt: when }); },
    (value) => { value.captures[0].chain = 'C'; },
    (value) => { value.captures[0].capturedAt = 'unknown'; },
    (value) => { value.updatedAt = 'unknown'; },
  ];
  for (const alter of alterations) {
    const stored = structuredClone(valid); alter(stored);
    assert.throws(() => parseNotebook(JSON.stringify(stored)));
  }
  const boundary = structuredClone(valid); boundary.notes.hypothesis = 'x'.repeat(10000);
  assert.equal(parseNotebook(JSON.stringify(boundary)).notes.hypothesis.length, 10000);
  const injected = structuredClone(valid);
  injected.captures[0].measurements = [{ distance: 0 }];
  assert.deepEqual(parseNotebook(JSON.stringify(injected)).captures, valid.captures);
});

test('each contact caption describes only the selected original pair, with the necessary narrow Ser530 conclusion', () => {
  for (const chain of ['A', 'B']) {
    for (const row of originalRows(chain)) {
      const text = figureCaption(reference, snapshot(chain, row.id));
      assert.ok(text.includes(`${row.residue} · ${row.protein} mit Ibuprofen · ${row.ligand}: ${row.formatted} Å`));
      for (const other of originalRows(chain).filter((candidate) => candidate.id !== row.id)) {
        assert.ok(!text.includes(other.residue), 'Caption must not imply a second measurement line');
      }
      assert.match(text, /geometrischen Abstand/);
      assert.match(text, /keine Bindungs- oder Hemmungsstärke/);
      if (row.id === 'ser530') {
        assert.match(text, /nur für das gewählte Atompaar/);
        assert.match(text, /schließt andere Kontakte dieses Rests nicht aus/);
      }
    }
  }
});
