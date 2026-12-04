/** Separate decoder for the AF3 result: source identity and neutral chemistry stay intact. */
import { decodeComparison } from './comparison-data.mjs?v=0.5d';

export const METHODS_VERSION = '0.5d';
export const METHOD_IDS = Object.freeze(['experiment', 'run2', 'af3']);
export const METHOD_NAMES = Object.freeze({ experiment: 'Experiment', run2: 'Boltz-2', af3: 'AlphaFold 3' });
export const METHOD_COLORS = Object.freeze({ experiment: '#f2bf5b', run2: '#8bddd4', af3: '#c4acf3' });
export const DEFAULT_METHODS_STATE = Object.freeze({
  datasetId: 'af3', focus: 'pocket', overlay: true, showLabels: true, dimProtein: true, contactId: 'arg120',
});
export const COMPARISON_SHA256 = '8632a4336d383b3476f852e625a976946dc7c028007369f0a5f846f34b2491d3';
export const AF3_SHA256 = 'a58484cf620e86a3b593665248bf8af1c507b67b6d5c5e8994b284f815fae772';

function require(condition, message) { if (!condition) throw new Error(message); }

export function checkedMethodsState(value) {
  require(value && Object.keys(value).length === Object.keys(DEFAULT_METHODS_STATE).length
    && Object.keys(value).every((key) => Object.hasOwn(DEFAULT_METHODS_STATE, key))
    && METHOD_IDS.includes(value.datasetId) && ['pocket', 'molecule', 'overview'].includes(value.focus)
    && [null, 'arg120', 'tyr355'].includes(value.contactId)
    && ['overlay', 'showLabels', 'dimProtein'].every((key) => typeof value[key] === 'boolean'),
  'Ungültige Auswahl im Methodenvergleich.');
  return { ...value };
}

export function methodDataset(data, id) {
  const found = data.datasets.find((dataset) => dataset.id === id);
  require(found, 'Die gewählte Quelle fehlt.');
  return found;
}

export function methodLigand(dataset, component = 'IBP') {
  const found = dataset.topology.instances.find((instance) => instance.component_id === component);
  require(found, 'Eine Molekülkomponente fehlt.');
  return found;
}

export function methodContact(dataset, contactId) {
  const contact = dataset.contacts.find((entry) => entry.id === contactId);
  require(contact, 'Das gewählte Atompaar fehlt.');
  const atomA = dataset.byId.get(contact.protein_atom_id), atomB = dataset.byId.get(contact.ligand_atom_id);
  require(atomA && atomB, 'Die Messatome gehören nicht zur gewählten Quelle.');
  return { ...contact, atomA, atomB, distance: Math.hypot(...atomA.xyz.map((number, axis) => number - atomB.xyz[axis])) };
}

export function decodeAf3(packed) {
  require(packed?.schema_version === 'cox-af3-comparison-v1' && packed.dataset_version === '0.5d'
    && packed.frame?.id === '4ph9:deposited' && packed.frame.coordinate_units === 'angstrom'
    && packed.frame.fit_atom_count === 549 && packed.frame.ligand_refit === false
    && packed.frame.coordinate_repair === false && packed.frame.reflection === false,
  'Die AlphaFold-Datei gehört nicht zur geprüften Fallstudie.');
  const source = packed.dataset;
  require(source?.id === 'af3' && source.source?.model_index === 0
    && source.source.species === 'Mus musculus' && source.source.monomer === true
    && source.chemistry?.formal_charge === 0 && source.chemistry.coordinate_or_charge_repair === false
    && source.chirality?.expected === 'S' && source.chirality.observed === 'S'
    && source.chirality.matches_expected === true
    && source.terms?.url === 'https://alphafoldserver.com/output-terms',
  'Die Identität, chemische Form oder Auswahl des AlphaFold-Modells ist nicht belegt.');
  require(Array.isArray(source.structure?.atoms) && source.structure.atoms.length === 4531
    && source.structure.frame === '4ph9:deposited', 'Die AlphaFold-Atomtabelle ist unvollständig.');
  const atoms = source.structure.atoms.map((atom) => {
    require(atom && atom.id === 'af3:1:' + atom.source_atom_id && atom.model === '1'
      && ['ATOM', 'HETATM'].includes(atom.group) && Array.isArray(atom.xyz)
      && atom.xyz.length === 3 && atom.xyz.every(Number.isFinite)
      && Number.isFinite(atom.occupancy) && Number.isFinite(atom.b_factor), 'Ungültige AlphaFold-Atomidentität oder Koordinaten.');
    return { ...atom, xyz: [...atom.xyz] };
  });
  const byId = new Map(atoms.map((atom) => [atom.id, atom]));
  require(byId.size === atoms.length && byId.has(source.chirality.center_atom_id), 'Doppelte AlphaFold-Atomkennung.');
  const protein = atoms.filter((atom) => atom.group === 'ATOM');
  require(protein.length === 4473 && protein.every((atom) => atom.label_asym_id === 'A')
    && protein.filter((atom) => atom.label_atom_id === 'CA').length === 551,
  'Die einzelne AlphaFold-Proteinkette ist unvollständig.');
  for (const [component, chain, count] of [['IBP', 'B', 15], ['HEM', 'C', 43]]) {
    const instances = source.topology?.instances.filter((entry) => entry.component_id === component);
    require(instances?.length === 1 && instances[0].atoms.length === count
      && instances[0].label_asym_id === chain, 'Eine AlphaFold-Ligandeninstanz fehlt.');
    const instance = instances[0], ids = new Set(instance.atoms.map((atom) => atom.id));
    require(ids.size === count, 'Doppelte Ligandenatome.');
    for (const atom of instance.atoms) {
      const raw = byId.get(atom.id);
      require(raw?.group === 'HETATM' && raw.label_asym_id === chain
        && raw.label_atom_id === atom.label_atom_id && raw.label_comp_id === component
        && raw.xyz.every((value, axis) => value === atom.xyz[axis]), 'Ligandengraph und AlphaFold-Koordinaten passen nicht zusammen.');
    }
    require(instance.bonds.every((bond) => ids.has(bond.a) && ids.has(bond.b) && Number.isFinite(bond.numeric_order)),
      'Ungültiger AlphaFold-Ligandengraph.');
  }
  const dataset = { ...source, structure: { ...source.structure, atoms }, byId };
  require(dataset.contacts?.length === 2
    && new Set(dataset.contacts.map((contact) => contact.id)).size === 2, 'Zwei eindeutige AlphaFold-Messpaare werden benötigt.');
  for (const [id, historical, atomName] of [['arg120', 'Arg120', 'NH2'], ['tyr355', 'Tyr355', 'OH']]) {
    const contact = methodContact(dataset, id);
    const hotspot = dataset.mapping?.hotspots.find((row) => row.historical_id === historical);
    require(contact.historical_id === historical && contact.protein_atom_name === atomName
      && contact.ligand_atom_name === 'O1' && contact.reference_ligand_atom_name === 'O2'
      && contact.atomA.group === 'ATOM' && contact.atomA.label_atom_id === atomName
      && contact.atomB.label_comp_id === 'IBP' && contact.atomB.label_atom_id === 'O1'
      && hotspot?.atom_ids.includes(contact.atomA.id)
      && Math.abs(contact.distance - contact.distance_angstrom) < 1e-10,
    'Ein AlphaFold-Messwert oder seine Sauerstoffzuordnung ist nicht konsistent.');
  }
  require(Array.isArray(packed.all_models) && packed.all_models.length === 5
    && packed.all_models.every((model, index) => model.index === index && model.chirality === 'S'
      && ['common_heavy_atom_geometry_rmsd_angstrom', 'strict_neutral_acid_graph_pose_rmsd_angstrom', 'ranking_score']
        .every((key) => Number.isFinite(model[key]))), 'Die fünf AlphaFold-Ergebnisse fehlen.');
  const first = packed.all_models[0];
  require(Math.abs(first.common_heavy_atom_geometry_rmsd_angstrom - dataset.pose_rmsd_angstrom) < 1e-12
    && Math.abs(first.strict_neutral_acid_graph_pose_rmsd_angstrom - dataset.strict_neutral_pose_rmsd_angstrom) < 1e-12,
  'Die angezeigte AlphaFold-Auswahl entspricht nicht Server-Modell 0.');
  return { ...packed, dataset };
}

export function decodeMethods(comparisonPacked, af3Packed) {
  const comparison = decodeComparison(comparisonPacked), af3 = decodeAf3(af3Packed);
  const datasets = [comparison.datasets.find((item) => item.id === 'experiment'),
    comparison.datasets.find((item) => item.id === 'run2'), af3.dataset];
  require(new Set(datasets.flatMap((dataset) => [...dataset.byId.keys()])).size
    === datasets.reduce((total, dataset) => total + dataset.byId.size, 0), 'Quellkennungen wurden vermischt.');
  return { frame: af3.frame, datasets, af3 };
}

export function methodCopy(dataset) {
  if (dataset.id === 'af3') return {
    title: 'AlphaFold 3 · Server-Modell 0', badge: 'S-Form erhalten',
    description: 'Vorhergesagter Komplex · erstes ausgeliefertes Modell (Datei model_0).',
    finding: 'Ibuprofen liegt nahe der experimentellen Bindungslage. Die Prüfung bestätigt die S-Geometrie. Vergleiche die beiden Kontakte mit Experiment und Boltz-2.',
    form: 'Eingabe: neutraler CCD-Eintrag IBP (–COOH, Ladung 0).',
  };
  if (dataset.id === 'run2') return {
    title: 'Boltz-2 · geprüfter zweiter Lauf', badge: 'S-Form erhalten',
    description: 'Vorhergesagter Komplex · zusätzliche Hilfen für Molekülgeometrie.',
    finding: 'Unser zweiter Boltz-Lauf erhält die S-Form. Seine räumliche Lage ähnelt dem Experiment; die einzelnen Abstände stimmen unterschiedlich gut überein.',
    form: 'Eingabe: S-Ibuprofen-Carboxylat (–COO⁻, Ladung −1).',
  };
  return {
    title: 'Experiment · 4PH9', badge: 'Referenz',
    description: 'Experimentelles Strukturmodell · Untereinheit A · Röntgenbeugung.',
    finding: 'Diese experimentell bestimmte Struktur ist unser gemeinsamer Bezugspunkt. Wechsle zwischen den Vorhersagen und achte darauf, welche Unterschiede du tatsächlich erkennen kannst.',
    form: 'Die Wörterbuchform von IBP legt den Protonierungszustand im Experiment nicht fest.',
  };
}
