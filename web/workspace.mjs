/** Data-only helpers for the research notebook and reproducible figure files. */
import { getContactMeasurements, formatDistance } from './reference.mjs';
import { ARTICLE_QUESTION, RESEARCH_STEPS, EVIDENCE } from './research-content.mjs';

export const APP_VERSION = '0.5e';
// The reference workspace remains compatible; comparison files have their own schema.
const COMPATIBLE_VIEW_VERSIONS = new Set(['0.3', '0.4a', '0.4b', '0.4d', '0.4e', '0.4e.1', '0.5b', '0.5c', '0.5d', APP_VERSION]);
export const DATASET_ID = 'cox-reference-4ph9-0.2a';
// Keep existing notes: the notebook schema and scientific reference did not change.
export const STORAGE_KEY = 'cox-lab:research:0.3';
export const FIGURE_SIZE = Object.freeze({ width: 2400, height: 1800 });
const STEP_IDS = RESEARCH_STEPS.map((step) => step.id);
const VIEW_NAMES = { overview: 'Proteinübersicht', pocket: 'Bindungstasche', contacts: 'ausgewähltes Atompaar' };

export function emptyNotebook() {
  return {
    schema: 'cox-lab-research', schema_version: 1, dataset_id: DATASET_ID,
    activeStep: STEP_IDS[0], notes: Object.fromEntries(STEP_IDS.map((id) => [id, ''])),
    captures: [], updatedAt: null,
  };
}

function isObject(value) {
  return value !== null && typeof value === 'object' && !Array.isArray(value);
}

function validDate(value) {
  return typeof value === 'string' && value.length <= 40 && Number.isFinite(Date.parse(value));
}

/** Return only known fields; reject unreadable storage instead of replacing it. */
export function parseNotebook(text) {
  const value = JSON.parse(text);
  if (!isObject(value) || value.schema !== 'cox-lab-research' || value.schema_version !== 1
    || value.dataset_id !== DATASET_ID || !isObject(value.notes)
    || !STEP_IDS.includes(value.activeStep) || !Array.isArray(value.captures)
    || value.captures.length > 2 || (value.updatedAt !== null && !validDate(value.updatedAt))) {
    throw new Error('Das gespeicherte Protokoll hat kein passendes Format.');
  }
  const clean = emptyNotebook();
  for (const id of STEP_IDS) {
    if (typeof value.notes[id] !== 'string' || value.notes[id].length > 10000) {
      throw new Error('Eine gespeicherte Notiz ist unlesbar oder zu lang.');
    }
    clean.notes[id] = value.notes[id];
  }
  const seen = new Set();
  clean.captures = value.captures.map((capture) => {
    if (!isObject(capture) || !['A', 'B'].includes(capture.chain)
      || !validDate(capture.capturedAt) || seen.has(capture.chain)) {
      throw new Error('Die übernommenen Untereinheiten sind nicht eindeutig.');
    }
    seen.add(capture.chain);
    return { chain: capture.chain, capturedAt: capture.capturedAt };
  });
  clean.activeStep = value.activeStep;
  clean.updatedAt = value.updatedAt;
  return clean;
}

export function captureChain(notebook, chain, date = new Date().toISOString()) {
  if (!['A', 'B'].includes(chain) || !validDate(date)) throw new Error('Ungültige Messwertübernahme.');
  const copy = parseNotebook(JSON.stringify(notebook));
  copy.captures = [...copy.captures.filter((capture) => capture.chain !== chain), { chain, capturedAt: date }]
    .sort((a, b) => a.chain.localeCompare(b.chain));
  copy.updatedAt = date;
  return copy;
}

export function measurementRows(reference, chain) {
  return getContactMeasurements(reference.structure, reference.mapping, reference.topology, chain)
    .map((measurement) => ({
      id: measurement.id, residue: measurement.historicalId, kind: measurement.kind,
      protein_atom: measurement.atomA.label_atom_id, protein_atom_id: measurement.atomA.id,
      ligand_atom: measurement.atomB.label_atom_id, ligand_atom_id: measurement.atomB.id,
      distance_angstrom: measurement.distance,
    }));
}

export function notebookMarkdown(notebook, reference) {
  const data = parseNotebook(JSON.stringify(notebook));
  const lines = [
    '# COX-LAB V' + APP_VERSION + ' – Mein Forschungsprotokoll', '',
    '**Leitfrage:** ' + ARTICLE_QUESTION, '',
    '**Referenz:** Maus-COX-2 · S-Ibuprofen · PDB 4PH9 · Röntgenstruktur.', '',
    '**Datenbestand:** ' + DATASET_ID,
    '**Letzte Protokolländerung:** ' + (data.updatedAt || 'noch keine'), '',
    '## Eigene Notizen', '',
  ];
  for (const step of RESEARCH_STEPS) {
    lines.push('### ' + step.title, '', step.prompt, '', data.notes[step.id].trim() || '(noch keine Notiz)', '');
  }
  lines.push('## Bewusst übernommene Messwerte', '');
  if (!data.captures.length) lines.push('Noch keine Messwerte übernommen.', '');
  for (const capture of data.captures) {
    lines.push('### Untereinheit ' + capture.chain, '', 'Übernommen: ' + capture.capturedAt, '');
    if (!reference) {
      lines.push('Die Referenz ist in dieser Sitzung noch nicht geladen. Messwerte bitte erneut mit geladenen Daten exportieren.', '');
      continue;
    }
    lines.push('| Proteinrest · Atom | Ibuprofen-Atom | Abstand / Å | Original-Atom-IDs |',
      '|---|---|---:|---|');
    for (const row of measurementRows(reference, capture.chain)) {
      lines.push('| ' + row.residue + ' · ' + row.protein_atom + ' | ' + row.ligand_atom + ' | '
        + formatDistance(row.distance_angstrom) + ' | ' + row.protein_atom_id + ' / ' + row.ligand_atom_id + ' |');
    }
    lines.push('');
  }
  lines.push('## Herkunft und Aussagegrenzen', '',
    'Geometrische Abstände zwischen gewählten Atomen; keine Messung von Bindungs- oder Hemmungsstärke. '
      + 'Die zwei Dezimalstellen sind eine Anzeigekonvention. Das Ser530-Paar beurteilt ausschließlich OG zum gewählten Liganden-Sauerstoff.',
    '', 'Restnamen folgen der geprüften Literaturzuordnung; das Protein stammt von der Maus. '
      + 'Das gezeigte Modell ist eine experimentelle Referenz, keine eigene Docking- oder KI-Komplexvorhersage.', '',
    '- Struktur: https://doi.org/10.2210/pdb4PH9/pdb',
    '- Originalpublikation: https://doi.org/10.1016/j.jsb.2014.11.005');
  for (const evidence of EVIDENCE) {
    for (const source of evidence.sources) {
      if (!lines.some((line) => line.includes(source.url))) lines.push('- ' + source.label + ': ' + source.url);
    }
  }
  return lines.join('\n') + '\n';
}

function assertSnapshot(snapshot) {
  if (!isObject(snapshot) || !isObject(snapshot.state) || !isObject(snapshot.viewport)
    || !Array.isArray(snapshot.camera) || snapshot.camera.length !== 8
    || !snapshot.camera.every((value) => Number.isFinite(value) && Math.abs(value) <= 1e6)) {
    throw new Error('Die Ansichtsdatei enthält keine gültige Kamera.');
  }
  const { state, viewport } = snapshot;
  if (!['A', 'B'].includes(state.chain) || !Object.hasOwn(VIEW_NAMES, state.view)
    || !['arg120', 'tyr355', 'ser530'].includes(state.contactId)
    || ['showPartner', 'showWater', 'showLabels'].some((key) => typeof state[key] !== 'boolean')
    || ['width', 'height'].some((key) => !Number.isFinite(viewport[key]) || viewport[key] < 1 || viewport[key] > 16384)) {
    throw new Error('Die Ansichtsdatei enthält eine ungültige Auswahl oder Bildgröße.');
  }
  const quaternionLength = Math.hypot(...snapshot.camera.slice(4));
  if (Math.abs(quaternionLength - 1) > 0.001) throw new Error('Die Kamera enthält keine normierte Orientierung.');
  return {
    camera: [...snapshot.camera],
    state: {
      chain: state.chain, view: state.view, contactId: state.contactId,
      showPartner: state.showPartner, showWater: state.showWater, showLabels: state.showLabels,
    },
    viewport: { width: viewport.width, height: viewport.height },
  };
}

function referenceIdentity(reference) {
  const manifest = reference?.manifest;
  if (manifest?.dataset_id !== DATASET_ID || manifest.source_frame_id !== '4ph9:deposited') {
    throw new Error('Die erwartete Referenz ist noch nicht geladen.');
  }
  const names = ['structure.json', 'residue-mapping.json', 'ligand-topology.json'];
  const sha256 = Object.fromEntries(names.map((name) => {
    const hash = manifest.generated_files.find((file) => file.file === name)?.sha256;
    if (!/^[a-f0-9]{64}$/.test(hash || '')) throw new Error('Eine Referenz-Prüfsumme fehlt.');
    return [name, hash];
  }));
  return { id: DATASET_ID, source_frame_id: manifest.source_frame_id, sha256 };
}

export function figureCaption(reference, snapshot) {
  const { state } = assertSnapshot(snapshot);
  const manifest = reference.manifest;
  let observation;
  if (state.view === 'contacts') {
    const selected = measurementRows(reference, state.chain).find((row) => row.id === state.contactId);
    observation = 'Die gestrichelte Messlinie verbindet ' + selected.residue + ' · ' + selected.protein_atom
      + ' mit Ibuprofen · ' + selected.ligand_atom + ': ' + formatDistance(selected.distance_angstrom)
      + ' Å. Sie kennzeichnet einen geometrischen Abstand, keine zusätzlich nachgewiesene Bindung.';
  } else if (state.view === 'pocket') {
    observation = 'Gezeigt sind S-Ibuprofen und seine Umgebung; Arg120 und Tyr355 sind hervorgehoben. '
      + 'Die Proteinreste sind nach der geprüften Literaturzuordnung bezeichnet.';
  } else {
    observation = 'Proteinübersicht mit S-Ibuprofen und Häm. '
      + (state.showPartner ? 'Die Partneruntereinheit ist eingeblendet.' : 'Die aktive Untereinheit ist dargestellt.');
  }
  return [
    'Maus-COX-2 mit S-Ibuprofen (PDB 4PH9), ' + VIEW_NAMES[state.view] + ', aktive Untereinheit ' + state.chain + '.',
    'Experimentelle Röntgenreferenz; Auflösung ' + String(manifest.metrics.resolution_angstrom).replace('.', ',')
      + ' Å. ' + observation,
    'Farben der aktiven Untereinheit: Protein blaugrün, Ibuprofen-Kohlenstoff goldfarben, Sauerstoff rot, Stickstoff blau, Häm violett. '
      + (state.showPartner ? 'Die Partneruntereinheit und ihre gebundenen Moleküle sind gedämpft dargestellt. ' : '')
      + (state.showWater ? 'Wasser-Sauerstoff ist blaugrau dargestellt. ' : '')
      + 'Kamera und Darstellungsfilter ändern die ursprünglichen Atomkoordinaten nicht.',
    'Abstände allein bestimmen keine Bindungs- oder Hemmungsstärke. Zwei Dezimalstellen sind eine Anzeigekonvention. '
      + (state.view === 'contacts' && state.contactId === 'ser530'
        ? 'Die Ser530-Aussage gilt nur für das gewählte Atompaar und schließt andere Kontakte dieses Rests nicht aus. ' : '')
      + 'Die Ansicht ist keine eigene Docking- oder KI-Vorhersage.',
    'COX-LAB V' + APP_VERSION + '; Datenbestand ' + manifest.dataset_id
      + '; PDB-Eintragsversion ' + manifest.entry_version + '.',
    'Quellen: https://doi.org/10.2210/pdb4PH9/pdb ; https://doi.org/10.1016/j.jsb.2014.11.005',
  ].join('\n\n');
}

export function makeViewFile(reference, snapshot, createdAt = new Date().toISOString()) {
  const clean = assertSnapshot(snapshot);
  if (!validDate(createdAt)) throw new Error('Ungültiges Datum für die Ansichtsdatei.');
  return {
    schema: 'cox-lab-view', schema_version: 1, app_version: APP_VERSION, created_at: createdAt,
    dataset: referenceIdentity(reference),
    export: { ...FIGURE_SIZE, mode: 'contain', background: '#101b2a' },
    snapshot: clean,
    measurements: measurementRows(reference, clean.state.chain),
    caption: figureCaption(reference, clean),
  };
}

/** Import only selection/camera; never trust imported scientific values or text. */
export function parseViewFile(text, reference) {
  if (typeof text !== 'string' || text.length > 250000) throw new Error('Die Ansichtsdatei ist zu groß.');
  let value;
  try { value = JSON.parse(text); } catch { throw new Error('Die Datei enthält kein lesbares JSON.'); }
  const expected = referenceIdentity(reference);
  if (!isObject(value) || value.schema !== 'cox-lab-view' || value.schema_version !== 1
    || !COMPATIBLE_VIEW_VERSIONS.has(value.app_version) || !validDate(value.created_at)
    || !isObject(value.dataset) || value.dataset.id !== expected.id
    || value.dataset.source_frame_id !== expected.source_frame_id || !isObject(value.dataset.sha256)
    || Object.entries(expected.sha256).some(([key, hash]) => value.dataset.sha256[key] !== hash)) {
    throw new Error('Diese Ansichtsdatei gehört nicht zum passenden COX-LAB-Referenzbestand.');
  }
  if (!isObject(value.export) || value.export.width !== FIGURE_SIZE.width
    || value.export.height !== FIGURE_SIZE.height || value.export.mode !== 'contain'
    || value.export.background !== '#101b2a') {
    throw new Error('Das Exportformat der Ansichtsdatei wird nicht unterstützt.');
  }
  return makeViewFile(reference, assertSnapshot(value.snapshot), value.created_at);
}
