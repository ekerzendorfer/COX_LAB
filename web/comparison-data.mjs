/**
 * Read-only classroom comparison of three fixed, reviewed coordinate sets.
 * Decoding changes representation, never identity or atom coordinates.
 */
import { formatDistance } from './reference.mjs';

export const COMPARISON_VERSION = '0.4e.1';
export const DATASET_IDS = Object.freeze(['experiment', 'run1', 'run2']);
export const DEFAULT_COMPARISON_STATE = Object.freeze({
  datasetId: 'experiment', focus: 'pocket', overlay: true,
  showLabels: true, dimProtein: true, contactId: null,
});
export const SOURCE_COLORS = Object.freeze({
  experiment: '#f2bf5b', run1: '#f3a18a', run2: '#8bddd4',
});
const EXPECTED_COLUMNS = [
  'source_atom_id', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_seq_id',
  'auth_asym_id', 'auth_seq_id', 'element', 'group', 'alt_id', 'occupancy', 'b_factor', 'xyz',
];

function require(condition, message) {
  if (!condition) throw new Error(message);
}

export function checkedComparisonState(value) {
  require(value && typeof value === 'object' && !Array.isArray(value), 'Ungültige Vergleichsauswahl.');
  require(Object.keys(value).every((key) => Object.hasOwn(DEFAULT_COMPARISON_STATE, key))
    && DATASET_IDS.includes(value.datasetId)
    && ['pocket', 'molecule', 'overview'].includes(value.focus)
    && [null, 'arg120', 'tyr355'].includes(value.contactId)
    && ['overlay', 'showLabels', 'dimProtein'].every((key) => typeof value[key] === 'boolean'),
  'Unbekannte Auswahl im Vergleich.');
  return { ...value };
}

export function decodeComparison(packed) {
  require(packed?.schema_version === 'cox-comparison-v04d'
    && packed.frame?.id === '4ph9:deposited' && packed.frame.fit_atom_count === 549
    && packed.frame.ligand_refit === false && packed.frame.coordinate_repair === false
    && packed.frame.reflection === false
    && packed.datasets?.length === 3, 'Die Dateien gehören nicht zum freigegebenen Vergleich.');
  const globalIds = new Set();
  const datasets = packed.datasets.map((item, index) => {
    require(item.id === DATASET_IDS[index], 'Ein Vergleichsmodell fehlt oder wurde vertauscht.');
    const table = item.structure;
    require(table && JSON.stringify(table.atom_columns) === JSON.stringify(EXPECTED_COLUMNS)
      && Array.isArray(table.atom_rows) && table.atom_rows.length === 4530
      && table.atom_id_prefix === (item.id === 'experiment' ? '4ph9:1:' : item.id + ':1:'),
    'Die Atomtabelle des Vergleichs ist unvollständig.');
    const correspondence = new Map((table.residue_correspondence || [])
      .map((row) => [String(row.input_position), row]));
    const atoms = table.atom_rows.map((row) => {
      require(Array.isArray(row) && row.length === EXPECTED_COLUMNS.length, 'Unvollständige Atomzeile.');
      const atom = { ...table.atom_defaults,
        ...Object.fromEntries(EXPECTED_COLUMNS.map((key, at) => [key, row[at]])) };
      atom.id = table.atom_id_prefix + atom.source_atom_id;
      atom.xyz = [...atom.xyz];
      require(!globalIds.has(atom.id) && atom.xyz.length === 3 && atom.xyz.every(Number.isFinite)
        && ['ATOM', 'HETATM'].includes(atom.group) && atom.model === '1',
      'Ungültige Atomidentität oder Koordinaten.');
      globalIds.add(atom.id);
      const match = atom.group === 'ATOM' ? correspondence.get(atom.label_seq_id) : null;
      if (match) {
        atom.reference_auth_seq_id = match.reference_auth_seq_id;
        atom.reference_label_seq_id = match.reference_label_seq_id;
      }
      return atom;
    });
    const byId = new Map(atoms.map((atom) => [atom.id, atom]));
    require(atoms.filter((atom) => atom.group === 'ATOM').length === 4472
      && atoms.filter((atom) => atom.group === 'ATOM').every((atom) => atom.label_asym_id === 'A'),
    'Der Vergleich benötigt genau eine vollständige Proteinuntereinheit.');
    for (const [component, count] of [['IBP', 15], ['HEM', 43]]) {
      const instances = item.topology?.instances.filter((entry) => entry.component_id === component);
      require(instances?.length === 1 && instances[0].atoms.length === count,
        'Eine Ligandeninstanz ist unvollständig.');
      const instance = instances[0], ids = new Set(instance.atoms.map((atom) => atom.id));
      for (const atom of instance.atoms) {
        const raw = byId.get(atom.id);
        require(raw && raw.group === 'HETATM' && raw.label_atom_id === atom.label_atom_id
          && raw.xyz.every((number, axis) => number === atom.xyz[axis]), 'Ligand und Koordinaten passen nicht zusammen.');
      }
      require(instance.bonds.every((bond) => ids.has(bond.a) && ids.has(bond.b)
        && Number.isFinite(bond.numeric_order)), 'Eine Molekülbindung führt aus ihrer Instanz heraus.');
    }
    const expectedChirality = item.id === 'run1' ? 'R' : 'S';
    require(item.chirality?.expected === 'S' && item.chirality.observed === expectedChirality
      && item.chirality.matches_expected === (item.id !== 'run1')
      && byId.has(item.chirality.center_atom_id), 'Die geprüfte Händigkeit ist nicht eindeutig gekennzeichnet.');
    if (item.id === 'run1') {
      require(item.review_status === 'error_example_only' && item.scientific_approval_as_S_pose === false
        && item.pose_rmsd_angstrom === null, 'Lauf 1 darf nur als gekennzeichnetes Fehlerbeispiel erscheinen.');
    } else if (item.id === 'run2') {
      require(item.review_status === 'reviewed_S_pose_comparison' && item.scientific_approval_as_S_pose === true
        && Math.abs(item.pose_rmsd_angstrom - 0.714752161518816) < 1e-12,
      'Die Freigabe des zweiten Laufs stimmt nicht mit der Prüfung überein.');
    } else {
      require(item.review_status === 'experimental_reference' && item.pose_rmsd_angstrom === null,
        'Die experimentelle Referenz darf keine KI-Kennzahl erhalten.');
    }
    require(item.contacts?.length === 2, 'Die zwei geprüften Atompaare fehlen.');
    const contactSpecs = { arg120: ['Arg120', 'NH2'], tyr355: ['Tyr355', 'OH'] };
    require(new Set(item.contacts.map((contact) => contact.id)).size === 2
      && item.contacts.every((contact) => Object.hasOwn(contactSpecs, contact.id)),
    'Die Messpunktkennungen fehlen oder sind doppelt.');
    for (const contact of item.contacts) {
      const expected = contactSpecs[contact.id];
      require(contact.historical_id === expected[0] && contact.protein_atom_name === expected[1]
        && contact.ligand_atom_name === (item.id === 'experiment' ? 'O2' : 'O19')
        && contact.reference_ligand_atom_name === 'O2',
      'Ein Messpunktname stimmt nicht mit dem festgelegten Atompaar überein.');
      const a = byId.get(contact.protein_atom_id), b = byId.get(contact.ligand_atom_id);
      const ligand = item.topology.instances.find((instance) => instance.component_id === 'IBP');
      require(a?.group === 'ATOM' && b?.group === 'HETATM'
        && ligand.atoms.some((atom) => atom.id === b.id)
        && item.mapping.hotspots.some((hotspot) => hotspot.historical_id === contact.historical_id
          && hotspot.atom_ids.includes(a.id)),
      'Ein Messpunkt gehört nicht zum gewählten Modell oder Rest.');
      const actual = Math.hypot(...a.xyz.map((number, axis) => number - b.xyz[axis]));
      require(Math.abs(actual - contact.distance_angstrom) < 1e-10
        && a.label_atom_id === contact.protein_atom_name && b.label_atom_id === contact.ligand_atom_name,
      'Der gespeicherte Messwert passt nicht zum Atompaar.');
    }
    return { ...item, structure: { ...table, atoms }, byId };
  });
  return { ...packed, datasets };
}

export function datasetFor(data, id) {
  const result = data.datasets.find((dataset) => dataset.id === id);
  require(result, 'Unbekanntes Vergleichsmodell.');
  return result;
}

export function ligandInstance(dataset, component = 'IBP') {
  const result = dataset.topology.instances.find((instance) => instance.component_id === component);
  require(result, 'Molekülkomponente fehlt.');
  return result;
}

export function comparisonContact(dataset, contactId) {
  const contact = dataset.contacts.find((entry) => entry.id === contactId);
  require(contact, 'Unbekanntes Atompaar.');
  const atomA = dataset.byId.get(contact.protein_atom_id), atomB = dataset.byId.get(contact.ligand_atom_id);
  return { ...contact, atomA, atomB,
    distance: Math.hypot(...atomA.xyz.map((number, axis) => number - atomB.xyz[axis])) };
}

export function comparisonCopy(dataset) {
  if (dataset.id === 'run1') return {
    title: 'KI-Lauf 1 · Fehlerbeispiel', indicator: 'R statt S',
    description: 'Vorhergesagtes Protein und Ibuprofen mit falscher Händigkeit.',
    chemistryTitle: 'R statt S – Fehlerbeispiel',
    chemistry: 'Die räumliche Prüfung findet R-Geometrie. Die vorgegebene S-Form wurde in diesem KI-Modell nicht erhalten.',
    metric: 'Kein gültiger S-Pose-RMSD',
    position: 'Der Wirkstoff liegt nahe der Referenz. Wegen der falschen Händigkeit ist eine reguläre Bewertung als S-Ibuprofen-Pose hier nicht zulässig.',
  };
  if (dataset.id === 'run2') return {
    title: 'KI-Lauf 2 · S-Form erhalten', indicator: 'Geprüfter Vergleich',
    description: 'Vorhergesagter Komplex mit zusätzlich unterstützter Molekülgeometrie.',
    chemistryTitle: 'S-Form erhalten',
    chemistry: 'Die Prüfung der ausgegebenen Koordinaten bestätigt die vorgegebene S-Geometrie.',
    metric: formatDistance(dataset.pose_rmsd_angstrom) + ' Å RMSD',
    position: 'Gute räumliche Übereinstimmung der 15 Schweratome mit 4PH9 nach Überlagerung der Proteine. Die Häm-Koordination weicht weiterhin ab.',
  };
  return {
    title: 'Experiment · 4PH9', indicator: 'Referenz',
    description: 'Experimentelles Strukturmodell · Untereinheit A · Röntgenbeugung, 1,81 Å.',
    chemistryTitle: 'S-Ibuprofen als Referenz',
    chemistry: 'Die S-Form in dieser experimentell bestimmten Bindungslage dient als Vergleichsgrundlage.',
    metric: 'Experimentelle Referenz',
    position: 'Die beiden KI-Komplexe wurden am Protein auf diese Struktur ausgerichtet. Wähle als Nächstes KI-Lauf 1.',
  };
}

export function comparisonCaption(data, rawState) {
  const state = checkedComparisonState(rawState), dataset = datasetFor(data, state.datasetId);
  const info = comparisonCopy(dataset), lines = [
    'COX-LAB V' + COMPARISON_VERSION + ' · ' + info.title,
    'Maus-COX-2 / Ibuprofen; Ausschnitt: ' + ({ pocket: 'Bindungstasche', molecule: 'Molekülform', overview: 'Proteinübersicht' }[state.focus]) + '.',
    'Aktive Quelle: ' + (dataset.source.run_id ? 'Boltz-2, Lauf ' + dataset.source.run_id : 'PDB 4PH9, Untereinheit A') + '.',
    'Händigkeit der angezeigten Ligandengeometrie: ' + dataset.chirality.observed + '; Vorgabe/Vergleich: S.',
    info.metric + '. ' + info.position,
  ];
  lines.push(state.overlay && dataset.id !== 'experiment'
    ? 'Zusätzlich gezeigt: experimentelles Ibuprofen aus 4PH9 als dünne goldene Stäbe. Protein und Messlinie gehören zum aktiven KI-Modell.'
    : 'Keine zusätzliche experimentelle Ligandenüberlagerung.');
  if (state.contactId && state.focus === 'pocket') {
    const contact = comparisonContact(dataset, state.contactId);
    lines.push('Messlinie: ' + contact.historical_id + '-' + contact.protein_atom_name
      + ' zu Ibuprofen-' + contact.ligand_atom_name + ': ' + formatDistance(contact.distance) + ' Å.');
  }
  lines.push(
    'Gemeinsamer Rahmen: 4PH9; fester Fit über 549 Protein-Cα-Atome, eine starre Transformation pro KI-Komplex. Kein separater Ligandenfit, keine Koordinatenreparatur.',
    'Geometrische Abstände belegen weder Bindungsstärke noch Enzymhemmung. Einzelbeispiel mit möglichen Trainingskenntnissen; kein allgemeiner KI-Leistungstest.',
    'Quelle: https://www.rcsb.org/structure/4PH9',
  );
  if (dataset.id === 'run1') lines.push('FEHLERBEISPIEL: R-Ausgabe trotz S-Auftrag. Keine wissenschaftliche Freigabe als S-Pose; keine beobachtete chemische S→R-Reaktion.');
  if (dataset.id === 'run2') lines.push('Begrenzte Freigabe für den Ibuprofen-Posevergleich; Häm-Fe–Histidin-NE2: 2,87 statt 2,12 Å im Experiment (4PH9-Quellrest A389).');
  if (dataset.source.scientific_review) lines.push('Prüfbericht: ' + dataset.source.scientific_review.path + '; SHA256 ' + dataset.source.scientific_review.sha256);
  lines.push('Koordinatenquelle: ' + dataset.source.mmcif.path + '; SHA256 ' + dataset.source.mmcif.sha256);
  return lines.join('\n');
}

export function comparisonMarkdown(data, state, note = '') {
  require(typeof note === 'string' && note.length <= 10000, 'Die Notiz ist zu lang.');
  const lines = [
    '# COX-LAB V' + COMPARISON_VERSION + ' – Mein KI-Vergleich', '', '## Meine Beobachtung und Begründung', '',
    note.trim() || '(Noch keine eigene Notiz.)', '', '## Drei Quellen, getrennte Aussagen', '',
    '| Quelle | Händigkeit | S-Ibuprofen-Posevergleich |', '| --- | --- | --- |',
    '| Experiment 4PH9 | S | Vergleichsgrundlage |',
    '| KI-Lauf 1 | R statt S | Kein gültiger S-Pose-RMSD; Fehlerbeispiel |',
    '| KI-Lauf 2 | S erhalten | ' + formatDistance(datasetFor(data, 'run2').pose_rmsd_angstrom) + ' Å RMSD nach Proteinfit |',
    '', '## Dieselben zugeordneten Atompaare im jeweiligen Modell', '',
    '| Quelle | Arg120-NH2 → Ibuprofen-O | Tyr355-OH → Ibuprofen-O | Name des Ibuprofen-O |',
    '| --- | --- | --- | --- |',
  ];
  for (const dataset of data.datasets) {
    lines.push('| ' + dataset.label + ' | ' + formatDistance(comparisonContact(dataset, 'arg120').distance)
      + ' Å | ' + formatDistance(comparisonContact(dataset, 'tyr355').distance)
      + ' Å | ' + dataset.contacts[0].ligand_atom_name + ' |');
  }
  lines.push('', 'O2 der Referenz ist den O19-Atomen der KI-Ausgaben zugeordnet; bei Lauf 1 ist das nur eine diagnostische Zuordnung für das Fehlerbeispiel. Diese Abstände sind keine Bindungsenergien.',
    '', '## Aktuelle Auswahl und Quellen', '', comparisonCaption(data, state), '',
    '## Warum der zweite Lauf besser geeignet ist', '',
    'Gleiche Eingabe, gleiches Protein/MSA, gleicher Startwert; zusätzlich aktive Geometriehilfen. In diesem Lauf blieb die S-Händigkeit erhalten. Die selbst eingeschätzte KI-Sicherheit wurde nicht höher. Die Häm-Koordination bleibt eine dokumentierte Grenze.',
    '', 'Dieses Protokoll enthält überprüfte Quelldaten und meine eigene Notiz. Es bestätigt keine Messung der Medikamentenwirkung.', '');
  return lines.join('\n');
}
