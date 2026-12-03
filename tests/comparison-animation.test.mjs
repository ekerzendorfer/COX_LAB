import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { decodeComparison, datasetFor, ligandInstance } from '../web/comparison-data.mjs';
import {
  APPROACH_DURATION_MS, makeApproachPlan, rigidApproachCoordinates, sweptResidueIds,
} from '../web/comparison-animation.mjs';

const data = decodeComparison(JSON.parse(readFileSync(new URL('../data/comparison/v0.4d/comparison.json', import.meta.url), 'utf8')));
const reference = datasetFor(data, 'experiment');
const ligand = ligandInstance(reference).atoms;
const protein = reference.structure.atoms.filter((atom) => atom.group === 'ATOM');
const near = protein.filter((atom) => ligand.some((other) =>
  Math.hypot(...atom.xyz.map((value, axis) => value - other.xyz[axis])) < 6));
const hotspots = reference.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id)).flatMap((row) => row.atom_ids);
const plan = makeApproachPlan(ligand, near, hotspots);
const distance = (a, b) => Math.hypot(...a.map((value, axis) => value - b[axis]));
const volume = ([a, b, c, d]) => {
  const [u, v, w] = [a, b, c].map((point) => point.map((value, axis) => value - d[axis]));
  return u[0] * (v[1] * w[2] - v[2] * w[1])
    - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
};

test('schematic timing and reference layout are deterministic and are not molecular dynamics', () => {
  assert.equal(APPROACH_DURATION_MS, 7000);
  assert.deepEqual(makeApproachPlan(ligand, near, hotspots), plan);
  assert.ok(Math.abs(Math.hypot(...plan.offset) - 12) < 1e-12);
  assert.equal(plan.offset[2], 0, 'Drawn travel remains visible in the approximate viewing plane');
  assert.equal(plan.molecularDynamics, false);
  assert.equal(plan.pathKind, 'schematic-rigid-translation');
});

test('every real ligand pair and tetrahedral orientation survive the entire rigid display motion', () => {
  for (const id of ['experiment', 'run2']) {
    const dataset = datasetFor(data, id);
    const atoms = ligandInstance(dataset).atoms;
    const before = JSON.stringify(atoms);
    const coordinates = atoms.map((atom) => atom.xyz);
    const tetrahedron = coordinates.slice(0, 4);
    assert.ok(Math.abs(volume(tetrahedron)) > 1e-6, 'The orientation check uses a non-planar tetrahedron');
    for (const progress of [0, .001, .2, .5, .83, .999, 1]) {
      const moved = rigidApproachCoordinates(coordinates, plan.offset, progress);
      for (let a = 0; a < moved.length; a++) for (let b = a + 1; b < moved.length; b++) {
        assert.ok(Math.abs(distance(moved[a], moved[b]) - distance(coordinates[a], coordinates[b])) < 1e-12);
      }
      assert.ok(Math.abs(volume(moved.slice(0, 4)) - volume(tetrahedron)) < 1e-10,
        'A translation cannot invert the chiral orientation');
      if (progress === 1) assert.deepEqual(moved, coordinates, 'Endpoint is copied exactly, not reconstructed approximately');
      assert.notStrictEqual(moved, coordinates);
      for (let index = 0; index < moved.length; index++) assert.notStrictEqual(moved[index], coordinates[index]);
    }
    assert.equal(JSON.stringify(atoms), before, 'Original evidence is never mutated');
  }
});

test('cutaway detects the continuous swept corridor rather than just sampled animation frames', () => {
  const atoms = [
    { id: 'hidden-midpoint', label_seq_id: '10', xyz: [4.123456, 0, 0] },
    { id: 'same-residue', label_seq_id: '10', xyz: [99, 99, 99] },
    { id: 'visible', label_seq_id: '11', xyz: [4, 3, 0] },
  ];
  const before = JSON.stringify(atoms);
  const omitted = sweptResidueIds(atoms, [[0, 0, 0]], [12, 0, 0], 2.2);
  assert.deepEqual([...omitted], ['10']);
  assert.equal(JSON.stringify(atoms), before);
});

test('invalid progress and malformed geometry cannot generate nonfinite display frames', () => {
  for (const progress of [NaN, Infinity, -.1, 1.1, '0.5']) {
    assert.throws(() => rigidApproachCoordinates([[0, 0, 0]], [12, 0, 0], progress));
  }
  assert.throws(() => rigidApproachCoordinates([[0, NaN, 0]], [12, 0, 0], .5));
  assert.throws(() => sweptResidueIds([], [[0, 0, 0]], [0, 0, 0]));
  assert.throws(() => makeApproachPlan([], []));
});
