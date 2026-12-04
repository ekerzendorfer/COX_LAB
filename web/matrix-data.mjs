/** Fixed, reviewed eight-model classroom matrix. No import-time fitting or repair. */
import { formatDistance } from './reference.mjs';

export const MATRIX_VERSION = '0.5b';
export const CASE_IDS = Object.freeze([
  'cox2-ibuprofen', 'cox2-celecoxib', 'cox1-ibuprofen', 'cox1-celecoxib',
]);
export const DEFAULT_MATRIX_STATE = Object.freeze({
  caseId: 'cox2-ibuprofen', source: 'prediction', focus: 'pocket', overlay: true,
  showLabels: true, dimProtein: true, contactId: null, showSite523: true,
});
export const SOURCE_COLORS = Object.freeze({ experiment: '#f2bf5b', prediction: '#8bddd4' });
export const SITE_COLOR = '#c9a7ee';
const EXPECTED_COLUMNS = [
  'source_atom_id', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_seq_id',
  'auth_asym_id', 'auth_seq_id', 'element', 'group', 'alt_id', 'occupancy', 'b_factor', 'xyz',
];
const REFERENCES = Object.freeze({
  'cox2-ibuprofen': '4PH9', 'cox2-celecoxib': '3LN1',
  'cox1-ibuprofen': '1EQG', 'cox1-celecoxib': '3KK6',
});
const SPECIES = Object.freeze({ 'Mus musculus': 'Maus', 'Ovis aries': 'Schaf' });

function require(condition, message) {
  if (!condition) throw new Error(message);
}
const vector = (value) => Array.isArray(value) && value.length === 3 && value.every(Number.isFinite);
const sha = (value) => typeof value === 'string' && /^[a-f0-9]{64}$/.test(value);
const squared = (point) => point.reduce((sum, value) => sum + value * value, 0);

export function checkedMatrixState(value) {
  require(value && typeof value === 'object' && !Array.isArray(value), 'Ungültige Matrixauswahl.');
  require(Object.keys(value).length === Object.keys(DEFAULT_MATRIX_STATE).length
    && Object.keys(value).every((key) => Object.hasOwn(DEFAULT_MATRIX_STATE, key))
    && CASE_IDS.includes(value.caseId) && ['experiment', 'prediction'].includes(value.source)
    && ['pocket', 'molecule', 'overview'].includes(value.focus)
    && (value.contactId === null || (typeof value.contactId === 'string' && /^[a-z][a-z0-9-]{0,40}$/.test(value.contactId)))
    && ['overlay', 'showLabels', 'dimProtein', 'showSite523'].every((key) => typeof value[key] === 'boolean'),
  'Unbekannte Auswahl in der Wirkstoffmatrix.');
  return { ...value };
}

function validateTransform(alignment) {
  const r = alignment?.rotation, t = alignment?.translation_angstrom;
  require(Array.isArray(r) && r.length === 3 && r.every(vector) && vector(t)
    && alignment.ligand_refit === false && alignment.coordinate_repair === false
    && alignment.reflection === false, 'Die starre Ausrichtung ist nicht eindeutig belegt.');
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      const dot = r[i].reduce((sum, value, k) => sum + value * r[j][k], 0);
      require(Math.abs(dot - (i === j ? 1 : 0)) < 1e-8, 'Die Ausrichtung verändert die Molekülgeometrie.');
    }
  }
  const det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
    - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
    + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
  require(Math.abs(det - 1) < 1e-8 && Number.isFinite(alignment.rotation_determinant)
    && Math.abs(alignment.rotation_determinant - det) < 1e-8,
  'Eine Spiegelung oder widersprüchliche Ausrichtung ist für den Vergleich nicht erlaubt.');
}

export function decodeMatrix(packed) {
  require(packed?.schema_version === 'cox-matrix-v05b'
    && packed.frame?.id === '4ph9:deposited'
    && packed.frame.ligand_refit === false && packed.frame.coordinate_repair === false
    && packed.frame.reflection === false
    && packed.cases?.length === 4 && packed.datasets?.length === 8,
  'Die Dateien gehören nicht zur geprüften Wirkstoffmatrix.');
  const copy = structuredClone(packed);
  const cases = new Map(copy.cases.map((entry) => [entry.id, entry]));
  require(cases.size === 4 && CASE_IDS.every((id) => cases.has(id)), 'Eine Enzym-/Wirkstoffkombination fehlt.');
  for (const [id, entry] of cases) {
    const [enzyme, drug] = id.split('-');
    require(entry.enzyme === enzyme && entry.ligand === drug && entry.pdb_id === REFERENCES[id]
      && entry.ligand_component_id === (drug === 'ibuprofen' ? 'IBP' : 'CEL')
      && entry.prediction_id === id + '-prediction' && entry.experiment_id === id + '-experiment'
      && entry.prediction_species === 'Mus musculus'
      && entry.experimental_species === (enzyme === 'cox1' ? 'Ovis aries' : 'Mus musculus')
      && Number.isFinite(entry.pose_rmsd_angstrom) && entry.pose_rmsd_angstrom > 0
      && entry.pose_rmsd_angstrom < 2 && typeof entry.label === 'string'
      && typeof entry.scientific_review?.path === 'string' && sha(entry.scientific_review?.sha256),
    'Kombination, Spezies, Referenz oder Prüfbericht wurden vertauscht.');
  }
  const datasetIds = new Set(), atomIds = new Set();
  const datasets = copy.datasets.map((item) => {
    const entry = cases.get(item.case_id);
    require(entry && ['experiment', 'prediction'].includes(item.role)
      && item.id === entry[item.role + '_id'] && !datasetIds.has(item.id)
      && item.ligand_component_id === entry.ligand_component_id,
    'Ein Matrixmodell fehlt, ist doppelt oder gehört zur falschen Kombination.');
    datasetIds.add(item.id);
    require(item.source?.species === entry[item.role === 'experiment' ? 'experimental_species' : 'prediction_species']
      && typeof item.source?.mmcif?.path === 'string' && sha(item.source?.mmcif?.sha256),
    'Die Koordinatenquelle ist nicht eindeutig zugeordnet.');
    if (item.role === 'experiment') {
      require(item.source.pdb_id === entry.pdb_id && item.source.auth_chain === 'A'
        && item.pose_rmsd_angstrom === null && item.review_status === 'experimental_reference'
        && ['confidence', 'confidence_score', 'iptm', 'ptm', 'plddt', 'ligand_plddt',
          'affinity', 'affinity_pred_value', 'affinity_probability_binary'].every((key) => item[key] == null),
      'Die experimentelle Referenz darf keine KI-Kennzahl erhalten.');
    } else {
      require(typeof item.source.run_id === 'string' && item.source.run_id.length > 10
        && item.review_status === 'reviewed_for_educational_comparison'
        && Number.isFinite(item.pose_rmsd_angstrom)
        && Math.abs(item.pose_rmsd_angstrom - entry.pose_rmsd_angstrom) < 1e-10,
      'Die begrenzte Freigabe der KI-Pose stimmt nicht mit ihrem Prüfbericht überein.');
    }
    validateTransform(item.alignment);
    const inventory = item.inventory, ligandCount = entry.ligand === 'ibuprofen' ? 15 : 26;
    require(inventory && Number.isInteger(inventory.protein_heavy_atoms) && inventory.protein_heavy_atoms > 4000
      && inventory.ligand_heavy_atoms === ligandCount && inventory.heme_heavy_atoms === 43
      && inventory.total_atoms === inventory.protein_heavy_atoms + ligandCount + 43,
    'Das vollständige Atomverzeichnis ist nicht konsistent.');
    const table = item.structure;
    require(table && JSON.stringify(table.atom_columns) === JSON.stringify(EXPECTED_COLUMNS)
      && Array.isArray(table.atom_rows) && table.atom_rows.length === inventory.total_atoms
      && typeof table.atom_id_prefix === 'string' && table.atom_id_prefix.startsWith(item.id + ':'),
    'Die Atomtabelle ist unvollständig oder verwendet fremde Identitäten.');
    const atoms = table.atom_rows.map((row) => {
      require(Array.isArray(row) && row.length === EXPECTED_COLUMNS.length, 'Unvollständige Atomzeile.');
      const atom = { ...table.atom_defaults,
        ...Object.fromEntries(EXPECTED_COLUMNS.map((column, i) => [column, row[i]])) };
      atom.id = table.atom_id_prefix + atom.source_atom_id;
      require(!atomIds.has(atom.id) && typeof atom.source_atom_id === 'string' && /^\d+$/.test(atom.source_atom_id)
        && vector(atom.xyz) && ['ATOM', 'HETATM'].includes(atom.group) && atom.model === '1'
        && !['H', 'D'].includes(atom.element) && Number.isFinite(atom.occupancy) && atom.occupancy > 0,
      'Ungültige Atomidentität, Besetzung oder Koordinate.');
      atom.xyz = [...atom.xyz];
      atomIds.add(atom.id);
      return atom;
    });
    const byId = new Map(atoms.map((atom) => [atom.id, atom]));
    const protein = atoms.filter((atom) => atom.group === 'ATOM');
    require(protein.length === inventory.protein_heavy_atoms
      && new Set(protein.map((atom) => atom.label_asym_id)).size === 1,
    'Die Ansicht benötigt genau eine vollständige Proteinuntereinheit.');
    require(item.topology?.instances.length === 2, 'Ligand oder Häm fehlt.');
    const componentIds = new Set();
    for (const [component, count] of [[item.ligand_component_id, ligandCount], ['HEM', 43]]) {
      const found = item.topology.instances.filter((instance) => instance.component_id === component);
      require(found.length === 1 && found[0].atoms.length === count, 'Eine Molekülinstanz ist unvollständig.');
      const instance = found[0], ids = new Set(instance.atoms.map((atom) => atom.id));
      require(ids.size === count, 'Doppelte Atome in einer Molekülinstanz.');
      for (const atom of instance.atoms) {
        const raw = byId.get(atom.id);
        require(raw && raw.group === 'HETATM' && raw.label_atom_id === atom.label_atom_id
          && raw.element === atom.element && vector(atom.xyz)
          && raw.xyz.every((value, axis) => value === atom.xyz[axis]) && !componentIds.has(atom.id),
        'Molekülgraph und Originalkoordinaten passen nicht zusammen.');
        componentIds.add(atom.id);
      }
      const edges = new Set();
      for (const bond of instance.bonds) {
        const edge = [bond.a, bond.b].sort().join('|');
        require(bond.a !== bond.b && ids.has(bond.a) && ids.has(bond.b) && !edges.has(edge)
          && Number.isFinite(bond.numeric_order) && bond.numeric_order > 0 && bond.numeric_order <= 3,
        'Eine Molekülbindung führt aus ihrer Instanz heraus oder ist doppelt.');
        edges.add(edge);
      }
    }
    require(componentIds.size === atoms.filter((atom) => atom.group === 'HETATM').length,
      'Ein nicht zugeordnetes kleines Molekül wurde in die Ansicht eingefügt.');
    const drug = item.topology.instances.find((instance) => instance.component_id === item.ligand_component_id);
    const expectedChirality = entry.ligand === 'ibuprofen' ? 'S' : 'achiral';
    require(item.chirality?.observed === expectedChirality && item.chirality.expected === expectedChirality
      && item.chirality.matches_expected === true
      && (expectedChirality === 'S' ? drug.atoms.some((atom) => atom.id === item.chirality.center_atom_id && atom.element === 'C')
        : item.chirality.center_atom_id === null),
    'Die geprüfte Molekülform ist nicht eindeutig gekennzeichnet.');
    require(Array.isArray(item.mapping?.hotspots) && item.mapping.hotspots.length >= 3,
      'Die zugeordneten Taschenreste fehlen.');
    const hotspots = new Map(item.mapping.hotspots.map((row) => [row.id, row]));
    require(hotspots.size === item.mapping.hotspots.length, 'Eine Restzuordnung ist doppelt.');
    for (const hotspot of hotspots.values()) {
      require(typeof hotspot.display_label === 'string' && hotspot.mapping_unambiguous === true
        && typeof hotspot.uniprot_accession === 'string' && Number.isInteger(hotspot.uniprot_position)
        && hotspot.uniprot_position > 0
        && hotspot.atom_ids?.length > 0 && new Set(hotspot.atom_ids).size === hotspot.atom_ids.length
        && hotspot.atom_ids.every((id) => byId.get(id)?.group === 'ATOM'
          && byId.get(id)?.label_comp_id === hotspot.residue_name
          && String(byId.get(id)?.label_seq_id) === String(hotspot.label_seq_id)
          && String(byId.get(id)?.auth_seq_id) === String(hotspot.auth_seq_id)),
      'Ein hervorgehobener Rest gehört nicht zu diesem Modell.');
    }
    const site = hotspots.get('site523');
    require(site && site.residue_name === (entry.enzyme === 'cox1' ? 'ILE' : 'VAL')
      && site.historical_id === (entry.enzyme === 'cox1' ? 'Ile523' : 'Val523'),
    'Die gemeinsame Vergleichsposition 523 ist falsch zugeordnet.');
    require(item.contacts?.length === 2 && new Set(item.contacts.map((row) => row.id)).size === 2,
      'Die zwei geprüften Atompaare fehlen oder sind doppelt.');
    for (const contact of item.contacts) {
      const a = byId.get(contact.protein_atom_id), b = byId.get(contact.ligand_atom_id);
      const hotspot = hotspots.get(contact.hotspot_id);
      require(typeof contact.id === 'string' && /^[a-z][a-z0-9-]{0,40}$/.test(contact.id)
        && a?.group === 'ATOM' && b?.group === 'HETATM' && drug.atoms.some((atom) => atom.id === b.id)
        && hotspot?.atom_ids.includes(a.id) && contact.historical_id === hotspot.historical_id
        && a.label_atom_id === contact.protein_atom_name && b.label_atom_id === contact.ligand_atom_name,
      'Ein Messpunkt gehört nicht zum gewählten Modell oder Rest.');
      const distance = Math.sqrt(squared(a.xyz.map((number, axis) => number - b.xyz[axis])));
      require(Number.isFinite(contact.distance_angstrom) && Math.abs(distance - contact.distance_angstrom) < 1e-9,
        'Der Messwert passt nicht zum festgelegten Atompaar.');
    }
    return { ...item, structure: { ...table, atoms }, byId };
  });
  require(datasetIds.size === 8, 'Die Matrix enthält nicht alle acht Quellen.');
  for (const entry of cases.values()) {
    const pair = datasets.filter((dataset) => dataset.case_id === entry.id);
    require(pair.length === 2
      && pair.map((dataset) => dataset.contacts.map((contact) => contact.id).sort().join('|'))[0]
        === pair.map((dataset) => dataset.contacts.map((contact) => contact.id).sort().join('|'))[1],
    'Die zugeordneten Messpunkte wechseln ihre Bedeutung zwischen den Quellen.');
  }
  return { ...copy, datasets };
}

export function caseFor(data, id) {
  const found = data.cases.find((entry) => entry.id === id);
  require(found, 'Unbekannte Enzym-/Wirkstoffkombination.');
  return found;
}
export function datasetFor(data, id) {
  const found = data.datasets.find((entry) => entry.id === id);
  require(found, 'Unbekanntes Matrixmodell.');
  return found;
}
export function selectedDataset(data, state) {
  const checked = checkedMatrixState(state), entry = caseFor(data, checked.caseId);
  return datasetFor(data, entry[checked.source + '_id']);
}
export function ligandInstance(dataset, component = dataset.ligand_component_id) {
  const found = dataset.topology.instances.find((instance) => instance.component_id === component);
  require(found, 'Molekülkomponente fehlt.');
  return found;
}
export function matrixContact(dataset, contactId) {
  const contact = dataset.contacts.find((entry) => entry.id === contactId);
  require(contact, 'Unbekanntes Atompaar in dieser Kombination.');
  const atomA = dataset.byId.get(contact.protein_atom_id), atomB = dataset.byId.get(contact.ligand_atom_id);
  return { ...contact, atomA, atomB, distance: Math.hypot(...atomA.xyz.map((value, i) => value - atomB.xyz[i])) };
}
export function speciesLabel(species) { return SPECIES[species] || species; }
export function matrixCaption(data, rawState) {
  const state = checkedMatrixState(rawState), entry = caseFor(data, state.caseId), dataset = selectedDataset(data, state);
  const lines = [
    `COX-LAB V${MATRIX_VERSION} · ${entry.label}`,
    `Aktive Quelle: ${state.source === 'prediction' ? 'KI-Vorhersage, Boltz-2' : 'Experimentelles Strukturmodell'} · ${speciesLabel(dataset.source.species)}.`,
    dataset.source.run_id ? `Lauf: ${dataset.source.run_id}.` : `PDB ${dataset.source.pdb_id}, Untereinheit ${dataset.source.auth_chain}.`,
    `Ausschnitt: ${{ pocket: 'Bindungstasche', molecule: 'Molekülform', overview: 'Proteinübersicht' }[state.focus]}.`,
    `Molekülform: ${entry.ligand === 'ibuprofen' ? 'S-Ibuprofen; KI-Eingabe als Carboxylat' : 'neutrales Celecoxib; achiraler Eingabegraph'}.`,
    `Vergleichsreferenz: ${entry.pdb_id}-A (${speciesLabel(entry.experimental_species)}); KI-Eingabe: ${speciesLabel(entry.prediction_species)}.`,
    `Geprüfter Pose-RMSD dieser Kombination: ${formatDistance(entry.pose_rmsd_angstrom)} Å nach Proteinfit, ohne separaten Ligandenfit.`,
  ];
  if (state.overlay && state.source === 'prediction') lines.push(`Dünne goldene Stäbe: experimenteller Wirkstoff derselben Kombination aus ${entry.pdb_id}. Protein und Messung gehören zum aktiven KI-Modell.`);
  if (state.showSite523 && state.focus === 'pocket') {
    const site = dataset.mapping.hotspots.find((row) => row.id === 'site523');
    lines.push(`Violette Vergleichsstelle: ${site.display_label} (Literaturposition 523), Quellrest ${site.auth_seq_id}, ${site.uniprot_accession || 'UniProt'} Position ${site.uniprot_position}.`);
  }
  if (state.contactId && state.focus === 'pocket') {
    const contact = matrixContact(dataset, state.contactId);
    lines.push(`Atomabstand: ${contact.historical_id}-${contact.protein_atom_name} zu ${entry.ligand === 'ibuprofen' ? 'Ibuprofen' : 'Celecoxib'}-${contact.ligand_atom_name}: ${formatDistance(contact.distance)} Å.`);
    if (contact.caution) lines.push('Einordnung: ' + contact.caution);
  }
  lines.push('Grenzen dieser Quelle:', ...dataset.limitations.map((text) => '- ' + text));
  lines.push('Die gemeinsame Blickrichtung entsteht durch dokumentierte Proteinüberlagerung. Originalgeometrie und Händigkeit bleiben erhalten.',
    'Geometrische Abstände und Pose-RMSD belegen keine Bindungsstärke, Enzymhemmung oder Selektivität. Werte verschiedener Referenzen bilden keine Rangliste.',
    `Koordinatenquelle: ${dataset.source.mmcif.path}; SHA-256 ${dataset.source.mmcif.sha256}.`,
    `Prüfbericht: ${entry.scientific_review.path}; SHA-256 ${entry.scientific_review.sha256}.`,
    `Experimentelle Quelle: https://www.rcsb.org/structure/${entry.pdb_id}`);
  return lines.join('\n');
}

export function matrixMarkdown(data, state, note = '') {
  require(typeof note === 'string' && note.length <= 10000, 'Die Notiz ist zu lang.');
  const lines = [`# COX-LAB V${MATRIX_VERSION} – Meine Enzym-/Wirkstoffmatrix`, '',
    '## Meine Beobachtung und Begründung', '', note.trim() || '(Noch keine eigene Notiz.)', '',
    '## Vier Kombinationen und ihre Vergleichsgrundlage', '',
    '| Kombination | KI-Spezies | Experiment | Pose-RMSD nach Proteinfit |', '| --- | --- | --- | --- |'];
  for (const id of CASE_IDS) {
    const entry = caseFor(data, id);
    lines.push(`| ${entry.label} | ${speciesLabel(entry.prediction_species)} | ${entry.pdb_id}-A · ${speciesLabel(entry.experimental_species)} | ${formatDistance(entry.pose_rmsd_angstrom)} Å |`);
  }
  lines.push('', 'Die Werte gehören zu verschiedenen Referenzen und bilden keine Rangliste der Vorhersagequalität oder Medikamentenwirkung.',
    '', '## Aktuelle Auswahl und Quellen', '', matrixCaption(data, state), '', '## Atompaare der gewählten Kombination', '',
    '| Quelle | Atompaar | Abstand | Einordnung |', '| --- | --- | --- | --- |');
  const entry = caseFor(data, state.caseId);
  for (const role of ['experiment', 'prediction']) {
    const dataset = datasetFor(data, entry[role + '_id']);
    for (const row of dataset.contacts) {
      const contact = matrixContact(dataset, row.id);
      lines.push(`| ${role === 'experiment' ? 'Experiment' : 'KI'} · ${speciesLabel(dataset.source.species)} | ${contact.historical_id}-${contact.protein_atom_name} → ${contact.ligand_atom_name} | ${formatDistance(contact.distance)} Å | ${String(contact.caution || contact.interpretation || 'Geometrischer Abstand').replaceAll('|', '/').replaceAll('\n', ' ')} |`);
    }
  }
  lines.push('', 'Eine mögliche Bindungslage und eine bestimmte Enzymhemmung sind unterschiedliche Befunde. Für Selektivität werden gesonderte experimentelle Hemmungsdaten benötigt.',
    'Die schematische Bewegung zeigt weder einen berechneten Eintrittsweg noch molekulare Zeit. Dieses Protokoll bezieht sich auf gespeicherte Endlagen.', '');
  return lines.join('\n');
}
