import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  selectAtoms, getInstance, getHotspots, getContactMeasurements, formatDistance,
} from '../web/reference.mjs';

const dataset = new URL('../data/4ph9/0.2a/', import.meta.url);
const read = (file) => readFileSync(new URL(file, dataset), 'utf8');
const structure = JSON.parse(read('structure.json'));
const mapping = JSON.parse(read('residue-mapping.json'));
const topology = JSON.parse(read('ligand-topology.json'));

// These reviewed source loops have one complete record per line. Deliberately
// parse the original mmCIF/CCD, without importing any Python builder or using
// a second copy of the derived JSON as the measurement oracle.
function sourceLoop(text, category) {
  const prefix = `${category}.`;
  const lines = text.split(/\r?\n/);
  let at = lines.findIndex((line) => line.trim().startsWith(prefix));
  assert.ok(at >= 0, `Source category ${category} exists`);
  const fields = [];
  while (at < lines.length && lines[at].trim().startsWith(prefix)) {
    fields.push(lines[at++].trim().slice(prefix.length));
  }
  const rows = [];
  while (at < lines.length) {
    const line = lines[at++].trim();
    if (!line) continue;
    if (line.startsWith('#') || line === 'loop_' || line.startsWith('_')) break;
    const tokens = line.match(/'(?:[^']*)'|"(?:[^"]*)"|\S+/g).map((value) => (
      (value.startsWith("'") && value.endsWith("'")) || (value.startsWith('"') && value.endsWith('"'))
        ? value.slice(1, -1) : value
    ));
    assert.equal(tokens.length, fields.length, `Complete source row in ${category}`);
    rows.push(Object.fromEntries(fields.map((name, index) => [name, tokens[index]])));
  }
  return rows;
}

const sourceAtoms = sourceLoop(read('source/4PH9.cif'), '_atom_site');
const sourceById = new Map(sourceAtoms.map((atom) => [`4ph9:${atom.pdbx_PDB_model_num}:${atom.id}`, atom]));
const rawById = new Map(structure.atoms.map((atom) => [atom.id, atom]));
const ccdBonds = Object.fromEntries(['IBP', 'HEM'].map((component) => [
  component, sourceLoop(read(`source/${component}.cif`), '_chem_comp_bond'),
]));

function deepFreeze(value) {
  if (value && typeof value === 'object' && !Object.isFrozen(value)) {
    Object.freeze(value);
    for (const item of Object.values(value)) deepFreeze(item);
  }
  return value;
}
deepFreeze(structure);
deepFreeze(mapping);
deepFreeze(topology);

test('display selection contains the correct subunits and original ligand/cofactor instances', () => {
  for (const chain of ['A', 'B']) {
    const atoms = selectAtoms(structure, { chain });
    assert.equal(atoms.length, 4530);
    assert.ok(atoms.every((atom) => atom.auth_asym_id === chain));
    assert.ok(atoms.every((atom) => atom.alt_id === null || atom.alt_id === 'A'));
    assert.equal(atoms.filter((atom) => atom.label_comp_id === 'IBP').length, 15);
    assert.equal(atoms.filter((atom) => atom.label_comp_id === 'HEM').length, 43);
    assert.equal(atoms.filter((atom) => atom.label_comp_id === 'HOH').length, 0);
    assert.ok(atoms.every((atom) => atom.group === 'ATOM' || ['IBP', 'HEM'].includes(atom.label_comp_id)));
    assert.ok(atoms.every((atom) => rawById.get(atom.id) === atom));
  }
  const bothA = selectAtoms(structure, { chain: 'A', showPartner: true });
  const bothB = selectAtoms(structure, { chain: 'B', showPartner: true });
  assert.equal(bothA.length, 9060);
  assert.deepEqual(bothA.map((atom) => atom.id), bothB.map((atom) => atom.id));
  assert.deepEqual(new Set(bothA.map((atom) => atom.auth_asym_id)), new Set(['A', 'B']));
});

test('water and alternate-location filters preserve the source inventory without mutating it', () => {
  assert.equal(selectAtoms(structure, { chain: 'A', showWater: true }).length, 5075);
  assert.equal(selectAtoms(structure, { chain: 'B', showWater: true }).length, 5112);
  const displayed = selectAtoms(structure, { chain: 'A', showPartner: true, showWater: true });
  assert.equal(displayed.length, 10187);
  assert.equal(displayed.filter((atom) => atom.label_comp_id === 'HOH').length, 1127);
  assert.ok(displayed.some((atom) => atom.alt_id === 'A'));
  assert.ok(!displayed.some((atom) => atom.alt_id === 'B'));
  assert.equal(structure.atoms.length, 10527);
  assert.equal(structure.atoms.filter((atom) => atom.alt_id === 'B').length, 71);
  assert.ok(structure.atoms.some((atom) => !['IBP', 'HEM', 'HOH'].includes(atom.label_comp_id) && atom.group === 'HETATM'));
});

test('every displayed atom retains identity, original coordinates, and occupancy from mmCIF', () => {
  assert.equal(sourceAtoms.length, 10527);
  const displayed = selectAtoms(structure, { chain: 'A', showPartner: true, showWater: true });
  let previousSourceOrdinal = 0;
  for (const atom of displayed) {
    const source = sourceById.get(atom.id);
    assert.ok(source, `Original atom exists: ${atom.id}`);
    assert.deepEqual(atom.xyz, ['Cartn_x', 'Cartn_y', 'Cartn_z'].map((field) => Number(source[field])));
    assert.equal(atom.occupancy, Number(source.occupancy));
    assert.equal(atom.b_factor, Number(source.B_iso_or_equiv));
    assert.equal(atom.element, source.type_symbol);
    for (const field of ['label_atom_id', 'label_asym_id', 'auth_asym_id', 'auth_seq_id', 'label_comp_id']) {
      assert.equal(atom[field], source[field], `${atom.id}: ${field}`);
    }
    assert.ok(Number(atom.source_atom_id) > previousSourceOrdinal, 'Original source order is retained');
    previousSourceOrdinal = Number(atom.source_atom_id);
  }
});

test('instance selection retains the CCD bond graph and never invents a distance-based chemical bond', () => {
  for (const chain of ['A', 'B']) {
    for (const component of ['IBP', 'HEM']) {
      const instance = getInstance(topology, component, chain);
      assert.strictEqual(instance, topology.instances.find((item) => item.auth_asym_id === chain && item.component_id === component));
      const nameById = new Map(instance.atoms.map((atom) => [atom.id, atom.label_atom_id]));
      const observedNames = new Set(nameById.values());
      const expected = ccdBonds[component]
        .filter((bond) => observedNames.has(bond.atom_id_1) && observedNames.has(bond.atom_id_2))
        .map((bond) => `${[bond.atom_id_1, bond.atom_id_2].sort().join('|')}|${bond.value_order}|${bond.pdbx_aromatic_flag}`)
        .sort();
      const actual = instance.bonds.map((bond) => {
        assert.ok(nameById.has(bond.a) && nameById.has(bond.b));
        return `${[nameById.get(bond.a), nameById.get(bond.b)].sort().join('|')}|${bond.order}|${bond.aromatic ? 'Y' : 'N'}`;
      }).sort();
      assert.deepEqual(actual, expected);
      assert.equal(instance.bonds.length, component === 'IBP' ? 15 : 50);
      if (component === 'HEM') {
        assert.equal(instance.bonds.filter((bond) => bond.metal_coordination === true).length, 4);
        assert.equal(instance.atoms.find((atom) => atom.element.toUpperCase() === 'FE').ccd_formal_charge, null);
      }
    }
  }
});

test('hotspot selection respects historical-to-actual numbering in both subunits', () => {
  const expected = new Map([
    ['Arg120', ['ARG', '121']], ['Tyr355', ['TYR', '356']], ['Tyr385', ['TYR', '386']],
    ['Ile/Val434', ['VAL', '435']], ['His/Arg513', ['ARG', '514']],
    ['Ile/Val523', ['VAL', '524']], ['Ser530', ['SER', '531']],
  ]);
  for (const chain of ['A', 'B']) {
    const hotspots = getHotspots(mapping, chain);
    assert.equal(hotspots.length, 7);
    for (const hotspot of hotspots) {
      assert.ok(mapping.hotspots.includes(hotspot));
      assert.equal(hotspot.mapping_unambiguous, true);
      const [name, authNumber] = expected.get(hotspot.historical_id);
      assert.equal(hotspot.auth_seq_id, authNumber);
      for (const id of hotspot.atom_ids) {
        const source = sourceById.get(id);
        assert.equal(source.label_asym_id, chain);
        assert.equal(source.label_comp_id, name);
        assert.equal(source.auth_seq_id, authNumber);
      }
    }
  }
});

test('all six fixed measurements use the reviewed original atom IDs and mmCIF distances', () => {
  const expected = {
    A: [
      ['arg120', '4ph9:1:731', '4ph9:1:9125', '3,01', 'contact'],
      ['tyr355', '4ph9:1:2667', '4ph9:1:9125', '2,42', 'contact'],
      ['ser530', '4ph9:1:4117', '4ph9:1:9125', '9,27', 'comparison'],
    ],
    B: [
      ['arg120', '4ph9:1:5246', '4ph9:1:9284', '2,71', 'contact'],
      ['tyr355', '4ph9:1:7182', '4ph9:1:9284', '2,44', 'contact'],
      ['ser530', '4ph9:1:8623', '4ph9:1:9284', '9,21', 'comparison'],
    ],
  };
  for (const chain of ['A', 'B']) {
    const measurements = getContactMeasurements(structure, mapping, topology, chain);
    assert.equal(measurements.length, 3);
    for (const [index, measurement] of measurements.entries()) {
      const [id, first, second, display, kind] = expected[chain][index];
      assert.equal(measurement.id, id);
      assert.equal(measurement.atomA.id, first);
      assert.equal(measurement.atomB.id, second);
      assert.strictEqual(measurement.atomA, rawById.get(first));
      assert.strictEqual(measurement.atomB, rawById.get(second));
      const a = sourceById.get(first), b = sourceById.get(second);
      const squared = ['Cartn_x', 'Cartn_y', 'Cartn_z'].reduce((sum, axis) => (
        sum + (Number(a[axis]) - Number(b[axis])) ** 2
      ), 0);
      assert.ok(Math.abs(measurement.distance - Math.sqrt(squared)) < 1e-12);
      assert.equal(formatDistance(measurement.distance), display);
      assert.equal(measurement.kind, kind);
      assert.equal(measurement.atomA.auth_asym_id, chain);
      assert.equal(measurement.atomB.auth_asym_id, chain);
    }
  }
});

test('oxygen names and dictionary chemistry remain explicit across the A/B comparison', () => {
  const a = getContactMeasurements(structure, mapping, topology, 'A');
  const b = getContactMeasurements(structure, mapping, topology, 'B');
  assert.ok(a.every((item) => item.atomB.label_atom_id === 'O2'));
  assert.ok(b.every((item) => item.atomB.label_atom_id === 'O1'));
  for (const chain of ['A', 'B']) {
    const ibp = getInstance(topology, 'IBP', chain);
    assert.equal(ibp.bonds.find((bond) => bond.atom_names.includes('O1')).order, 'SING');
    assert.equal(ibp.bonds.find((bond) => bond.atom_names.includes('O2')).order, 'DOUB');
  }
});

test('missing or ambiguous reference selections fail rather than silently inventing a measurement', () => {
  assert.throws(() => selectAtoms(structure, { chain: 'C' }), /Unbekannte/);
  assert.throws(() => getInstance(topology, 'COX', 'A'), /Komponente/);
  assert.throws(() => getInstance({ instances: [...topology.instances, topology.instances[0]] }, 'IBP', 'A'), /genau ein/);
  const absentAtom = { ...structure, atoms: structure.atoms.filter((atom) => atom.id !== '4ph9:1:731') };
  assert.throws(() => getContactMeasurements(absentAtom, mapping, topology, 'A'), /Arg120-NH2/);
  const ambiguousMapping = { ...mapping, hotspots: mapping.hotspots.map((row) => (
    row.label_asym_id === 'A' && row.historical_id === 'Arg120' ? { ...row, mapping_unambiguous: false } : row
  )) };
  assert.throws(() => getContactMeasurements(structure, ambiguousMapping, topology, 'A'), /Mehrdeutige/);
  for (const invalid of [NaN, Infinity, -1]) assert.throws(() => formatDistance(invalid), /Ungültiger/);
});
