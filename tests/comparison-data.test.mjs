import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  decodeComparison, datasetFor, ligandInstance, comparisonContact,
  comparisonCaption, comparisonMarkdown, comparisonExportLines, checkedComparisonState,
  nextComparisonDataset, APPROACH_DATASET_IDS, DEFAULT_COMPARISON_STATE,
} from '../web/comparison-data.mjs';
import { decodeComparisonWithAf3 } from '../web/comparison-with-af3.mjs';

const readJson = (relative) => JSON.parse(readFileSync(new URL(relative, import.meta.url), 'utf8'));
const packed = readJson('../data/comparison/v0.4d/comparison.json');
const reports = {
  run1: readJson('../docs/pilots/20261202T211155Z-d6261d9c/scientific-review.json'),
  run2: readJson('../docs/pilots/20261203T080559Z-02e182a1/scientific-review.json'),
};
const fresh = () => structuredClone(packed);
const state = (datasetId, overrides = {}) => ({ ...DEFAULT_COMPARISON_STATE, datasetId, ...overrides });

function deepFreeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.freeze(value);
    for (const item of Object.values(value)) deepFreeze(item);
  }
  return value;
}

deepFreeze(packed);
const decoded = decodeComparison(packed);
const af3Packed = readJson('../data/af3/v0.5d/af3.json');
deepFreeze(af3Packed);
const fourSources = decodeComparisonWithAf3(packed, af3Packed);

test('four-source adapter retains AF3 identity, neutral chemistry, OXT and every exact coordinate', () => {
  assert.deepEqual(fourSources.datasets.map((dataset) => dataset.id), ['experiment', 'run1', 'run2', 'af3']);
  const allIds = fourSources.datasets.flatMap((dataset) => [...dataset.byId.keys()]);
  assert.equal(new Set(allIds).size, 4530 * 3 + 4531);
  const af3 = datasetFor(fourSources, 'af3');
  assert.equal(af3.source.model, 'AlphaFold 3');
  assert.equal(af3.source.model_index, 0);
  assert.equal(af3.source.run_id, undefined, 'AF3 must not pretend to be a Boltz run.');
  assert.equal(af3.chemistry.formal_charge, 0);
  assert.equal(af3.source.use_structure_templates, true);
  assert.equal(af3.structure.atoms.length, 4531);
  assert.equal(af3.structure.atoms.filter((atom) => atom.label_atom_id === 'OXT').length, 1);
  for (let index = 0; index < af3.structure.atoms.length; index++) {
    assert.deepEqual(af3.structure.atoms[index].xyz, af3Packed.dataset.structure.atoms[index].xyz);
    assert.notStrictEqual(af3.structure.atoms[index].xyz, af3Packed.dataset.structure.atoms[index].xyz);
  }
  for (const id of ['arg120', 'tyr355']) {
    const contact = comparisonContact(af3, id);
    assert.equal(contact.ligand_atom_name, 'O1');
    assert.ok(contact.atomA.id.startsWith('af3:1:'));
    assert.ok(contact.atomB.id.startsWith('af3:1:'));
    assert.ok(Math.abs(contact.distance - af3Packed.dataset.contacts.find((entry) => entry.id === id).distance_angstrom) < 1e-12);
  }
});

test('guided source order includes AF3 while illustration eligibility remains unchanged', () => {
  assert.deepEqual(['experiment', 'run1', 'run2', 'af3'].map(nextComparisonDataset), ['run1', 'run2', 'af3', null]);
  assert.deepEqual(checkedComparisonState(state('af3')), state('af3'));
  assert.throws(() => nextComparisonDataset('unknown'), /Unbekannt/);
  assert.deepEqual(APPROACH_DATASET_IDS, ['experiment', 'run2']);
});

test('AF3 captions and PNG legend name the actual method, both RMSDs and output conditions', () => {
  const af3 = datasetFor(fourSources, 'af3'), selected = state('af3', {contactId:'arg120'});
  const caption = comparisonCaption(fourSources, selected);
  assert.match(caption, /KI-Lauf 3 · AlphaFold 3/);
  assert.match(caption, /Aktive Quelle: AlphaFold Server \/ AlphaFold 3, Servermodell 0/);
  assert.match(caption, /0,29 Å \/ 0,85 Å RMSD/);
  assert.match(caption, /neutraler CCD-Eintrag IBP/);
  assert.match(caption, /Strukturvorlagen aktiviert/);
  assert.match(caption, /Arg120-NH2 zu Ibuprofen-O1: 2,78 Å/);
  assert.match(caption, /https:\/\/alphafoldserver\.com\/output-terms/);
  assert.ok(caption.includes(af3.source.mmcif.sha256));
  assert.doesNotMatch(caption, /Aktive Quelle: Boltz|Aktive Quelle: PDB|FEHLERBEISPIEL/);
  const imageLines = comparisonExportLines(af3, selected);
  assert.ok(imageLines.length <= 7, 'The concise legend fits the existing export strip.');
  assert.match(imageLines.join('\n'), /0,29 Å.*0,85 Å/);
  assert.match(imageLines.join('\n'), /AlphaFold Server Output Terms of Use/);
  assert.match(imageLines.join('\n'), /innere Geometrie unverändert/);
  assert.doesNotMatch(imageLines.join('\n'), /Boltz-2 · Lauf|undefined/);
});

test('four-source Markdown always records AF3 differences and conditions, also when a Boltz model is active', () => {
  const markdown = comparisonMarkdown(fourSources, state('run2'), 'Vier Quellen geprüft.');
  assert.match(markdown, /## Vier Quellen/);
  assert.match(markdown, /\| KI-Lauf 3 · AlphaFold 3 \| S erhalten \| 0,29 Å.*0,85 Å/);
  assert.match(markdown, /2,78 Å \| 2,56 Å \| O1/);
  assert.match(markdown, /kein dritter Boltz-Lauf/);
  assert.match(markdown, /neutraler COOH-Zuordnung/);
  assert.match(markdown, /https:\/\/alphafoldserver\.com\/output-terms/);
  assert.match(markdown, /FEHLERBEISPIEL|Fehlerbeispiel/);
  assert.match(markdown, /Vier Quellen geprüft/);
});

test('real package decodes all three separate inventories with genuine source numbering', () => {
  assert.deepEqual(decoded.datasets.map((dataset) => dataset.id), ['experiment', 'run1', 'run2']);
  const allIds = new Set();
  for (const dataset of decoded.datasets) {
    assert.equal(dataset.structure.atoms.length, 4530);
    assert.equal(dataset.byId.size, 4530);
    assert.equal(dataset.structure.atoms.filter((atom) => atom.group === 'ATOM').length, 4472);
    for (const atom of dataset.structure.atoms) {
      assert.equal(allIds.has(atom.id), false, 'Atom identifiers are unique across models');
      allIds.add(atom.id);
      assert.strictEqual(dataset.byId.get(atom.id), atom);
      assert.ok(atom.xyz.every(Number.isFinite));
    }
    const ligand = ligandInstance(dataset);
    assert.equal(ligand.atoms.length, 15);
    assert.equal(ligand.bonds.length, 15);
    assert.equal(ligandInstance(dataset, 'HEM').atoms.length, 43);
    const arg = comparisonContact(dataset, 'arg120').atomA;
    assert.equal(arg.label_comp_id, 'ARG');
    assert.equal(arg.label_atom_id, 'NH2');
    assert.equal(arg.auth_seq_id, dataset.id === 'experiment' ? '121' : '89');
    if (dataset.id !== 'experiment') {
      assert.equal(arg.reference_auth_seq_id, '121');
      assert.equal(arg.reference_label_seq_id, '89');
      assert.equal(ligand.source_component_id, 'LIG1');
      assert.ok(ligand.atoms.every((atom) => dataset.byId.get(atom.id).label_comp_id === 'LIG1'));
      assert.deepEqual(new Set(dataset.structure.atoms.map((atom) => atom.label_asym_id)), new Set(['A', 'L', 'H']));
      assert.equal(dataset.source.mmcif.sha256, reports[dataset.id].sources.prediction_mmcif.sha256);
      assert.match(dataset.source.scientific_review.path, new RegExp(dataset.source.run_id + '/scientific-review\\.json$'));
    }
  }
  assert.throws(() => datasetFor(decoded, 'uncomputed-cox1'), /Unbekannt/);
});

test('decoding preserves every packed coordinate and does not mutate or alias its XYZ arrays', () => {
  const before = JSON.stringify(packed);
  const data = decodeComparison(packed);
  for (let datasetIndex = 0; datasetIndex < packed.datasets.length; datasetIndex += 1) {
    const table = packed.datasets[datasetIndex].structure;
    const xyzColumn = table.atom_columns.indexOf('xyz');
    for (let index = 0; index < table.atom_rows.length; index += 1) {
      const expected = table.atom_rows[index][xyzColumn];
      const actual = data.datasets[datasetIndex].structure.atoms[index].xyz;
      assert.deepEqual(actual, expected);
      assert.notStrictEqual(actual, expected);
    }
  }
  assert.equal(JSON.stringify(packed), before);
  const run2 = datasetFor(data, 'run2');
  const expectedAtoms = reports.run2.ligand_comparison.chirality_respecting_atom_mapping;
  for (const expected of expectedAtoms) {
    const actual = run2.byId.get('run2:1:' + expected.prediction_atom_site_id);
    assert.deepEqual(actual.xyz, expected.prediction_aligned_xyz_angstrom);
  }
  const firstPoint = run2.structure.atoms[0].xyz;
  assert.ok(firstPoint.some((number) => number !== Number(number.toFixed(3))), 'Full transform precision survives loading');
  firstPoint[0] += 100;
  assert.equal(JSON.stringify(packed), before, 'A downstream render copy cannot change the packed source coordinates');
});

test('the first-run chemical gate rejects approval, numeric S-pose RMSD and relabelled handedness', () => {
  const rejectedChanges = [
    (first) => { first.scientific_approval_as_S_pose = true; },
    (first) => { first.review_status = 'reviewed_S_pose_comparison'; },
    (first) => { first.pose_rmsd_angstrom = 0.806; },
    (first) => { first.chirality.observed = 'S'; },
    (first) => { first.chirality.matches_expected = true; },
  ];
  for (const change of rejectedChanges) {
    const corrupt = fresh();
    change(corrupt.datasets[1]);
    assert.throws(() => decodeComparison(corrupt), /Fehlerbeispiel|Händigkeit/);
  }
  const first = datasetFor(decoded, 'run1');
  assert.equal(first.pose_rmsd_angstrom, null);
  assert.equal(first.chirality.observed, 'R');
  assert.equal(first.review_status, 'error_example_only');
  assert.ok(datasetFor(decoded, 'run2').pose_rmsd_angstrom > 0.71);
});

test('contact checks reject cross-model atom IDs and altered stored distances', () => {
  for (const field of ['protein_atom_id', 'ligand_atom_id']) {
    const corrupt = fresh();
    corrupt.datasets[2].contacts[0][field] = corrupt.datasets[1].contacts[0][field];
    assert.throws(() => decodeComparison(corrupt), /Messpunkt/);
  }
  const corrupt = fresh();
  corrupt.datasets[2].contacts[0].distance_angstrom += 0.1;
  assert.throws(() => decodeComparison(corrupt), /Messwert/);
});

test('contact identifiers cannot silently exchange Arg120 and Tyr355 or duplicate a pair', () => {
  const swapped = fresh();
  const pairs = swapped.datasets[2].contacts;
  [pairs[0].id, pairs[1].id] = [pairs[1].id, pairs[0].id];
  assert.throws(() => decodeComparison(swapped));
  const duplicate = fresh();
  duplicate.datasets[1].contacts[1].id = duplicate.datasets[1].contacts[0].id;
  assert.throws(() => decodeComparison(duplicate));
});

test('displayed distances reproduce independent scientific review values for the same fixed atoms', () => {
  for (const dataset of decoded.datasets) {
    const report = dataset.id === 'experiment' ? reports.run2 : reports[dataset.id];
    const oxygenField = dataset.id === 'experiment' ? 'reference_ligand_atom' : 'prediction_ligand_atom';
    const distanceField = dataset.id === 'experiment' ? 'reference_distance_angstrom' : 'prediction_distance_angstrom';
    for (const id of ['arg120', 'tyr355']) {
      const measurement = comparisonContact(dataset, id);
      const target = id === 'arg120' ? 'Arg120, ARG auth A121 NH2' : 'Tyr355, TYR auth A356 OH';
      const reviewed = report.contacts.carboxyl_oxygen_contacts.find((entry) => (
        entry.target === target && entry[oxygenField] === (dataset.id === 'experiment' ? 'O2' : 'O19')
      ));
      assert.ok(reviewed, 'The independently saved review contains the fixed contact');
      assert.ok(Math.abs(measurement.distance - reviewed[distanceField]) < 1e-12);
      assert.strictEqual(measurement.atomA, dataset.byId.get(measurement.protein_atom_id));
      assert.strictEqual(measurement.atomB, dataset.byId.get(measurement.ligand_atom_id));
      assert.equal(measurement.reference_ligand_atom_name, 'O2');
    }
    assert.throws(() => comparisonContact(dataset, 'imagined-bond'), /Unbekannt/);
  }
});

test('captions retain the active source, first-run error status and true measurement ownership', () => {
  const first = comparisonCaption(decoded, state('run1', { contactId: 'arg120' }));
  assert.match(first, /20261202T211155Z-d6261d9c/);
  assert.match(first, /FEHLERBEISPIEL/);
  assert.match(first, /Keine wissenschaftliche Freigabe als S-Pose/);
  assert.match(first, /Kein gültiger S-Pose-RMSD/);
  assert.doesNotMatch(first, /0[.,]806/);
  assert.match(first, /Protein und Messlinie gehören zum aktiven KI-Modell/);
  assert.match(first, /Arg120-NH2 zu Ibuprofen-O19/);
  assert.match(first, /549 Protein-Cα-Atome/);
  assert.match(first, /Kein separater Ligandenfit/);
  assert.ok(first.includes(datasetFor(decoded, 'run1').source.mmcif.sha256));

  const second = comparisonCaption(decoded, state('run2', { contactId: 'tyr355', overlay: false }));
  assert.match(second, /20261203T080559Z-02e182a1/);
  assert.match(second, /0,71 Å RMSD/);
  assert.match(second, /2,87 statt 2,12 Å/);
  assert.match(second, /Keine zusätzliche experimentelle Ligandenüberlagerung/);
  assert.match(second, /Tyr355-OH zu Ibuprofen-O19/);
  assert.ok(second.includes(datasetFor(decoded, 'run2').source.scientific_review.sha256));

  const experiment = comparisonCaption(decoded, state('experiment', { contactId: 'arg120' }));
  assert.match(experiment, /Aktive Quelle: PDB 4PH9, Untereinheit A/);
  assert.match(experiment, /Ibuprofen-O2/);
  assert.doesNotMatch(experiment, /Aktive Quelle: Boltz/);
});

test('Markdown export separates source claims and never ranks the invalid first-run RMSD', () => {
  const note = 'Meine Beobachtung: Eine ähnliche Lage reicht für eine korrekte S-Form nicht aus.';
  const markdown = comparisonMarkdown(decoded, state('run1'), note);
  assert.ok(markdown.includes(note));
  assert.match(markdown, /\| KI-Lauf 1 \| R statt S \| Kein gültiger S-Pose-RMSD; Fehlerbeispiel \|/);
  assert.match(markdown, /\| KI-Lauf 2 \| S erhalten \| 0,71 Å RMSD nach Proteinfit \|/);
  assert.match(markdown, /O2 der Referenz ist den O19-Atomen/);
  assert.match(markdown, /diagnostische Zuordnung für das Fehlerbeispiel/);
  assert.match(markdown, /20261202T211155Z-d6261d9c/);
  assert.match(markdown, /https:\/\/www\.rcsb\.org\/structure\/4PH9/);
  assert.match(markdown, /SHA256 [a-f0-9]{64}/);
  assert.doesNotMatch(markdown, /0[.,]806/);
  assert.match(markdown, /Häm-Koordination bleibt eine dokumentierte Grenze/);
  assert.throws(() => comparisonMarkdown(decoded, state('run2'), 'x'.repeat(10001)), /Notiz/);
});
