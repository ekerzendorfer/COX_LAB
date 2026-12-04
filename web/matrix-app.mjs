import { createMatrixViewer } from './matrix-viewer.mjs?v=0.5e';
import { createApproachPlayback } from './approach-playback.mjs?v=0.5e';
import { APPROACH_CAMERA_LABELS, checkedApproachCamera } from './approach-camera.mjs?v=0.5e';
import {
  MATRIX_VERSION, DEFAULT_MATRIX_STATE, SOURCE_COLORS, decodeMatrix,
  caseFor, datasetFor, selectedDataset, matrixContact, matrixCaption, matrixMarkdown, speciesLabel,
} from './matrix-data.mjs?v=0.5e';
import { formatDistance } from './reference.mjs';

const DATA_URL = new URL('../data/matrix-comparison/v0.5b/matrix.json', import.meta.url);
const DATA_SHA256 = '5619253d1db50c15399e43c8fe9e56c0e7238fcfc0a674e439bf64431b963dbe';
const ASSAY_URL = new URL('../data/teaching/cox-inhibition-v05b.json', import.meta.url);
const ASSAY_SHA256 = 'c06b1385934eeb5946a4ff0b8beeaaee6937441e415d77d3ae31432cf8e18497';
const NOTE_KEY = 'cox-lab:matrix:0.5b';
const FOCUS_NAMES = Object.freeze({ pocket: 'Bindungstasche', molecule: 'Molekülform', overview: 'Proteinübersicht' });
const SOURCE_NAMES = Object.freeze({ prediction: 'KI-Modell', experiment: 'Experiment' });
const $ = (id) => document.getElementById(id);
const state = { ...DEFAULT_MATRIX_STATE };
let data, assay, viewer, controller;
let dataReady = false, graphicsReady = false, exporting = false, generation = 0;
let approachCameraMode = 'context';
const motionPreference = globalThis.matchMedia?.('(prefers-reduced-motion: reduce)');

const playback = createApproachPlayback({
  onFrame: (progress) => {
    viewer.setApproachProgress(progress);
    $('matrix-approach-progress').value = progress;
  },
  onChange: () => { updateApproachUI(); setEnabled(); },
  onFinish: () => {
    // The exact stored endpoint is already on screen. Keep its camera while
    // replacing the display copy with original coordinates and the measurement.
    viewer.endApproach({ preserveCamera: true });
    if (!state.contactId) state.contactId = selectedDataset(data, state).contacts[0]?.id || null;
    render({ keepApproachState: true });
    announce('Gespeicherte Endlage erreicht. Blickrichtung und Lage bleiben erhalten; die Messlinie zeigt den gewählten Atomabstand.');
  },
  onError: (error) => {
    try { viewer?.endApproach(); } catch { /* Context loss is handled below. */ }
    showGraphicsError(error);
  },
});

function node(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}
function link(text, href) {
  const element = node('a', text);
  element.href = href;
  element.target = '_blank';
  element.rel = 'noopener';
  return element;
}
function announce(message) { $('matrix-status').textContent = message; }
function clearAtomDetail() {
  $('matrix-atom-detail').hidden = true;
  $('matrix-atom-detail').replaceChildren();
}
function approachCaption() {
  return `Endlage: ${state.source === 'prediction' ? 'KI-Vorhersage' : 'experimentelles Strukturmodell'}. Bewegung: schematische Veranschaulichung. Ansicht: ${APPROACH_CAMERA_LABELS[approachCameraMode]}.`;
}
function updateApproachUI() {
  const { phase, progress, active } = playback.getState();
  document.querySelectorAll('input[name="matrix-approach-view"]').forEach((input) => { input.checked = input.value === approachCameraMode; });
  $('matrix-approach-caption').textContent = approachCaption();
  $('matrix-approach-frame-caption').textContent = approachCaption();
  $('matrix-approach-frame-caption').hidden = !active;
  $('matrix-frame-note').textContent = active
    ? 'Schematische Einsetzbewegung · keine berechnete Flugbahn'
    : phase === 'complete' ? 'Endlage und Messung · Blickrichtung bleibt erhalten'
      : 'Gemeinsame Blickrichtung · unveränderte Molekülgeometrie';
  $('matrix-viewer').dataset.approachActive = String(active);
  $('matrix-approach-progress').value = progress;
  $('matrix-approach-state').textContent = ({ running: 'Wiedergabe läuft', paused: 'Wiedergabe pausiert', complete: 'Endlage erreicht' })[phase] || 'Statische Endlage';
  $('matrix-approach-pause').textContent = phase === 'paused' ? 'Fortsetzen' : 'Pause';
  $('matrix-approach-start').textContent = phase === 'complete' || phase === 'paused' ? 'Wiederholen'
    : motionPreference?.matches ? 'Bewegung trotzdem zeigen' : 'Bewegung zur Bindungslage zeigen';
  $('matrix-reduced-motion').hidden = !motionPreference?.matches;
  $('matrix-approach-hint').textContent = !graphicsReady
    ? 'Für die Bewegung wird die 3D-Ansicht benötigt. Quellen, Messwerte und Textprotokolle bleiben zugänglich.'
    : active
      ? 'Weg und Geschwindigkeit sind gestaltet. Messungen und Exporte pausieren bis zur Endlage. Ein Quellen-, Enzym-, Wirkstoff- oder Ansichtswechsel beendet die Bewegung.'
      : phase === 'complete'
        ? 'Wirkstoff und hervorgehobene Aminosäuren bleiben in derselben Blickrichtung. Du kannst jetzt wieder drehen, zoomen und die Atomabstände prüfen.'
        : 'Die Endlage ist bereits sichtbar. Die Animation startet nur auf deinen Klick.';
  $('matrix-contacts').hidden = active;
  $('matrix-contact-paused').hidden = !active;
  $('matrix-pose-detail').hidden = active;
  $('matrix-pose-paused').hidden = !active;
  $('matrix-contact-caution').hidden = active || !$('matrix-contact-caution').textContent;
  $('matrix-overlay-legend').hidden = active || !(state.overlay && state.source === 'prediction');
  $('matrix-interaction-hint').textContent = active
    ? 'Die Kamera bleibt während der Wiedergabe ruhig. Pause hält die Bewegung an; „Direkt zur Endlage“ zeigt das gespeicherte Modell.'
    : 'Ziehen zum Drehen · Mausrad oder zwei Finger zum Zoomen · Atom anklicken für seine Bezeichnung';
}
function setEnabled() {
  const { active, phase } = playback.getState();
  document.querySelectorAll('[data-case], [data-source]').forEach((el) => { el.disabled = !dataReady || exporting; });
  document.querySelectorAll('[data-focus], #matrix-reset').forEach((el) => { el.disabled = !graphicsReady || exporting; });
  document.querySelectorAll('[data-rotate], #matrix-zoom-in, #matrix-zoom-out').forEach((el) => { el.disabled = !graphicsReady || exporting || active; });
  document.querySelectorAll('.comparison-contact').forEach((el) => { el.disabled = !dataReady || exporting || active; });
  for (const id of ['matrix-labels', 'matrix-dim', 'matrix-site523', 'matrix-download-note', 'matrix-download-caption']) {
    $(id).disabled = !dataReady || exporting || active;
  }
  $('matrix-overlay').disabled = !dataReady || exporting || active || state.source === 'experiment';
  $('matrix-download-image').disabled = !graphicsReady || exporting || active;
  $('matrix-clear-contact').disabled = !dataReady || exporting || active || !state.contactId || state.focus !== 'pocket';
  $('matrix-approach-start').disabled = !graphicsReady || exporting || phase === 'running';
  $('matrix-approach-pause').disabled = !graphicsReady || exporting || !active;
  document.querySelectorAll('input[name="matrix-approach-view"]').forEach((input) => { input.disabled = !graphicsReady || exporting || active; });
  $('matrix-approach-end').disabled = !graphicsReady || exporting;
}
function cancelApproach() {
  if (playback.getState().active) viewer?.endApproach();
  playback.stop();
}
function startApproach() {
  if (!dataReady || !graphicsReady || exporting) return;
  try {
    cancelApproach();
    if (state.focus !== 'pocket') { state.focus = 'pocket'; render({ resetCamera: true }); }
    clearAtomDetail();
    viewer.beginApproach({ cameraMode: approachCameraMode });
    playback.start();
    if (playback.getState().active) announce('Schematische Bewegung gestartet. Die Endlage stammt aus dem ausgewählten Modell; Weg und Geschwindigkeit sind gestaltet.');
  } catch (error) { showGraphicsError(error); }
}
function showGraphicsError(error) {
  graphicsReady = false;
  if (playback.getState().active) {
    try { viewer?.endApproach(); } catch { /* Lost context cannot continue. */ }
    playback.stop();
  }
  $('matrix-loading').hidden = true;
  $('matrix-error').hidden = false;
  $('matrix-error-heading').textContent = 'Die 3D-Ansicht ist gerade nicht verfügbar.';
  $('matrix-error-text').textContent = 'Der Browser kann das 3D-Modell gerade nicht darstellen. Du kannst die Kombinationen, Quellen und Atomabstände weiterhin auswählen, die Hemmungsdaten lesen und dein Textprotokoll speichern.';
  clearAtomDetail();
  updateApproachUI();
  setEnabled();
  announce('3D nicht verfügbar. Quellen, Messwerte, Notiz und Textdownloads bleiben nutzbar.');
  console.warn('COX-LAB matrix viewer:', error);
}
function showAtomDetail(atom, datasetId) {
  if (!dataReady || !graphicsReady || playback.getState().active) return;
  const dataset = datasetFor(data, datasetId), sourceAtom = dataset.byId.get(atom?.id);
  if (!sourceAtom) return;
  const entry = caseFor(data, dataset.case_id), detail = $('matrix-atom-detail');
  const heading = node('p');
  heading.append(node('strong', `${entry.label} · ${SOURCE_NAMES[dataset.role]} · ${speciesLabel(dataset.source.species)}${dataset.id !== selectedDataset(data, state).id ? ' · überlagerter Wirkstoff' : ''}`));
  detail.replaceChildren(heading, node('p', `${sourceAtom.label_comp_id} · ${sourceAtom.label_atom_id} (${sourceAtom.element})`),
    node('small', `Quellkette ${sourceAtom.auth_asym_id}, Quellrest ${sourceAtom.auth_seq_id} · Atom-ID ${sourceAtom.id}`));
  const hotspot = dataset.mapping.hotspots.find((row) => row.atom_ids.includes(sourceAtom.id));
  if (hotspot) detail.append(node('p', `Vergleichsbezeichnung: ${hotspot.historical_id}; ${hotspot.uniprot_accession}, Position ${hotspot.uniprot_position}.`));
  if (sourceAtom.id === dataset.chirality.center_atom_id) detail.append(node('p', `C* · Händigkeit dieses Modells: ${dataset.chirality.observed}`));
  detail.hidden = false;
}
function updateContactButtons(dataset, entry) {
  const previous = document.activeElement?.dataset.contact;
  const buttons = dataset.contacts.map((row) => {
    const contact = matrixContact(dataset, row.id), button = node('button', undefined, 'comparison-contact');
    button.type = 'button'; button.dataset.contact = contact.id;
    button.setAttribute('aria-pressed', String(state.contactId === contact.id && state.focus === 'pocket'));
    const description = node('span', contact.title || contact.historical_id);
    description.append(node('small', `${contact.protein_atom_name} → ${entry.ligand === 'ibuprofen' ? 'Ibuprofen' : 'Celecoxib'}-${contact.ligand_atom_name}`));
    button.append(description, node('strong', formatDistance(contact.distance) + ' Å'));
    button.setAttribute('aria-label', `${contact.title || contact.historical_id}, ${contact.protein_atom_name} zu ${contact.ligand_atom_name}: ${formatDistance(contact.distance)} Å. ${SOURCE_NAMES[dataset.role]}, ${speciesLabel(dataset.source.species)}.`);
    button.addEventListener('click', () => {
      if (playback.getState().active || exporting) return;
      const resetCamera = state.focus !== 'pocket';
      state.contactId = contact.id; state.focus = 'pocket'; render({ resetCamera });
    });
    return button;
  });
  $('matrix-contacts').replaceChildren(...buttons);
  if (previous) buttons.find((button) => button.dataset.contact === previous)?.focus({ preventScroll: true });
  const selected = state.contactId ? matrixContact(dataset, state.contactId) : null;
  $('matrix-contact-caution').textContent = selected ? [selected.interpretation, selected.caution].filter(Boolean).join(' ') : '';
}
function updateText() {
  if (!dataReady) return;
  const entry = caseFor(data, state.caseId), dataset = selectedDataset(data, state);
  const site = dataset.mapping.hotspots.find((row) => row.id === 'site523');
  const species = speciesLabel(dataset.source.species), isPrediction = state.source === 'prediction';
  $('matrix-view-title').textContent = entry.label;
  $('matrix-view-description').textContent = `${isPrediction ? 'Geprüftes KI-Modell · Boltz-2' : 'Experimentelles Strukturmodell · ' + entry.pdb_id + '-A'} · ${species}`;
  $('matrix-source-indicator').textContent = SOURCE_NAMES[state.source];
  $('matrix-source-indicator').className = 'source-indicator ' + state.source;
  $('prediction-source-label').textContent = 'Maus · Boltz-2';
  $('experiment-source-label').textContent = `${speciesLabel(entry.experimental_species)} · ${entry.pdb_id}`;
  $('species-note').dataset.homolog = String(entry.enzyme === 'cox1');
  $('species-note').textContent = entry.enzyme === 'cox1'
    ? 'KI: Maus · Experiment: Schaf. Verglichen werden verwandte Enzyme verschiedener Tierarten; Unterschiede können auch damit zusammenhängen.'
    : 'KI und experimentelle Referenz: Maus. Eine Vorhersage und ein experimentelles Strukturmodell bleiben unterschiedliche Datenarten.';
  document.querySelectorAll('[data-case]').forEach((el) => el.setAttribute('aria-pressed', String(el.dataset.case === state.caseId)));
  document.querySelectorAll('[data-source]').forEach((el) => el.setAttribute('aria-pressed', String(el.dataset.source === state.source)));
  document.querySelectorAll('[data-focus]').forEach((el) => el.setAttribute('aria-pressed', String(el.dataset.focus === state.focus)));
  for (const [id, key] of [['matrix-overlay', 'overlay'], ['matrix-labels', 'showLabels'], ['matrix-dim', 'dimProtein'], ['matrix-site523', 'showSite523']]) $(id).checked = state[key];
  $('matrix-site-title').textContent = `${entry.enzyme === 'cox1' ? 'Isoleucin in COX-1' : 'Valin in COX-2'}`;
  $('matrix-site-detail').textContent = `${site.display_label} an der Literaturposition 523: Quellrest ${site.auth_seq_id}, ${site.uniprot_accession} Position ${site.uniprot_position}. Die Quellnummer kann von der Literaturbezeichnung abweichen.`;
  $('matrix-overlay-hint').textContent = isPrediction
    ? `Dünne goldene Stäbe: experimenteller Wirkstoff aus ${entry.pdb_id}. Protein und Messlinien gehören zum aktiven KI-Modell.`
    : 'Wähle „KI-Modell“, um den experimentellen Wirkstoff als goldene Vergleichslage zu überlagern.';
  $('matrix-ligand-color').style.backgroundColor = SOURCE_COLORS[state.source];
  $('matrix-ligand-legend').textContent = SOURCE_NAMES[state.source] + ' · C-Atome';
  $('matrix-cel-elements').hidden = entry.ligand !== 'celecoxib';
  $('matrix-site-legend').hidden = !state.showSite523 || state.focus !== 'pocket';
  $('matrix-protein-legend').hidden = state.focus === 'molecule';
  $('matrix-heme-legend').hidden = state.focus !== 'overview';
  $('matrix-contact-intro').textContent = `Wähle ein Atompaar im ${isPrediction ? 'KI-Modell' : 'experimentellen Modell'}. Beide Endpunkte gehören zu dieser Quelle (${species}).`;
  $('matrix-ligand-form').textContent = entry.ligand === 'ibuprofen'
    ? 'KI-Eingabe: S-Ibuprofen als negativ geladenes Carboxylat (−1). Die S-Geometrie der Ausgabe wurde geprüft. Die Ladung ist eine Modellannahme; sie wird aus dem Röntgenmodell nicht direkt abgelesen.'
    : 'KI-Eingabe: neutrales Celecoxib. Auch neutrale Gruppen können polar sein. Die gewählte Ladung ist eine Modellannahme.';
  $('matrix-source-detail').textContent = isPrediction
    ? `Boltz-2-Vorhersage mit einer Proteinuntereinheit und Häm · ${species} · Lauf ${dataset.source.run_id}.`
    : `Experimentelle Referenz ${entry.pdb_id}, Untereinheit ${dataset.source.auth_chain} · ${species}. Gezeigt wird der deponierte Strukturstand, einschließlich seiner lokalen Unsicherheiten.`;
  $('matrix-pose-detail').textContent = `Abweichung des KI-Wirkstoffs von ${entry.pdb_id}-A: Pose-RMSD ${formatDistance(entry.pose_rmsd_angstrom)} Å nach Proteinüberlagerung. Der Wert fasst die Lageunterschiede zugeordneter schwerer Wirkstoffatome zusammen; er ist keine Hemmstärke.`;
  $('matrix-limitations').replaceChildren(...dataset.limitations.map((text) => node('li', text)));
  $('matrix-source-links').replaceChildren(link(`Struktur ${entry.pdb_id} bei RCSB PDB ↗`, `https://www.rcsb.org/structure/${entry.pdb_id}`),
    link('Fachprüfung dieser Kombination (Markdown) ↗', new URL('../' + entry.review_document, import.meta.url).href));
  $('matrix-viewer').setAttribute('aria-label', `${entry.label}. ${SOURCE_NAMES[state.source]}, ${species}. ${FOCUS_NAMES[state.focus]}.`);
  updateContactButtons(dataset, entry);
  document.querySelectorAll('[data-assay-ligand]').forEach((el) => { el.dataset.selected = String(el.dataset.assayLigand === entry.ligand); });
  updateApproachUI(); setEnabled();
}
function render({ resetCamera = false, keepApproachState = false } = {}) {
  if (!dataReady) return;
  if (!keepApproachState) {
    try { cancelApproach(); } catch (error) { showGraphicsError(error); }
  }
  clearAtomDetail(); updateText();
  if (graphicsReady) {
    try { viewer.renderState(state, { resetCamera }); }
    catch (error) { showGraphicsError(error); }
  }
  const entry = caseFor(data, state.caseId), dataset = selectedDataset(data, state);
  announce(`${entry.label} · ${SOURCE_NAMES[state.source]} · ${speciesLabel(dataset.source.species)}. ${graphicsReady ? FOCUS_NAMES[state.focus] + '. Messwerte gehören zur aktiven Quelle.' : '3D nicht verfügbar; Quellen, Messwerte und Textdownloads bleiben nutzbar.'}`);
}
async function fetchCheckedJson(url, expectedHash, signal) {
  const response = await fetch(url, { signal, cache: 'no-cache' });
  if (!response.ok) throw new Error(`Die Daten konnten nicht geladen werden (HTTP ${response.status}).`);
  const bytes = await response.arrayBuffer();
  if (!globalThis.crypto?.subtle) throw new Error('Die Prüfsumme kann hier nicht geprüft werden. Bitte die veröffentlichte App über ihre HTTPS-Adresse öffnen.');
  const digest = await crypto.subtle.digest('SHA-256', bytes);
  const hash = [...new Uint8Array(digest)].map((byte) => byte.toString(16).padStart(2, '0')).join('');
  if (hash !== expectedHash) throw new Error('Die Prüfsumme stimmt nicht mit dem geprüften Stand überein. Bitte die Seite vollständig neu laden.');
  return JSON.parse(new TextDecoder().decode(bytes));
}
async function load() {
  try { cancelApproach(); } catch { playback.stop(); }
  const currentGeneration = ++generation;
  controller?.abort(); controller = new AbortController();
  dataReady = false; graphicsReady = false; clearAtomDetail(); setEnabled();
  $('matrix-loading').hidden = false; $('matrix-error').hidden = true; $('matrix-retry').disabled = true;
  announce('Vier Kombinationen werden geladen und geprüft.');
  try { viewer?.destroy(); } catch { /* A lost context can also fail during cleanup. */ }
  viewer = undefined;
  try {
    const decoded = decodeMatrix(await fetchCheckedJson(DATA_URL, DATA_SHA256, controller.signal));
    if (currentGeneration !== generation) return;
    data = decoded; dataReady = true; updateText();
    try {
      let initializationError;
      viewer = createMatrixViewer($('matrix-viewer'), {
        onAtomSelected: showAtomDetail,
        onError: (error) => {
          initializationError = error;
          if (currentGeneration === generation) showGraphicsError(error);
        },
      });
      viewer.setData(data);
      if (initializationError) throw initializationError;
      graphicsReady = true; render({ resetCamera: true });
      if (graphicsReady) { $('matrix-loading').hidden = true; $('matrix-error').hidden = true; }
    } catch (error) { showGraphicsError(error); }
  } catch (error) {
    if (currentGeneration !== generation || error.name === 'AbortError') return;
    data = undefined; dataReady = false; graphicsReady = false;
    $('matrix-loading').hidden = true; $('matrix-error').hidden = false;
    $('matrix-error-heading').textContent = 'Die Matrixdaten konnten nicht geladen werden.';
    $('matrix-error-text').textContent = error.message || 'Bitte die Seite erneut laden.';
    $('matrix-contacts').replaceChildren();
    for (const id of ['matrix-ligand-form', 'matrix-source-detail', 'matrix-site-detail', 'matrix-pose-detail', 'matrix-contact-caution']) $(id).textContent = '';
    $('matrix-limitations').replaceChildren(); $('matrix-source-links').replaceChildren();
    announce('Die Matrixdaten sind derzeit nicht verfügbar. Deine Notiz und die Lernbegleitung bleiben erhalten.');
    setEnabled();
  } finally { if (currentGeneration === generation) $('matrix-retry').disabled = false; }
}
function displayAssay() {
  const container = $('assay-content');
  const table = node('table', undefined, 'matrix-assay-table');
  table.append(node('caption', `Experimentelle IC₅₀-Werte in ${assay.unit} · ${assay.study.short_citation}, ${assay.study.table}`));
  const header = node('tr');
  for (const text of ['Wirkstoff', 'COX-1', 'WHMA-COX-2']) { const th = node('th', text); th.scope = 'col'; header.append(th); }
  const head = node('thead'); head.append(header); table.append(head);
  const body = node('tbody');
  for (const row of assay.rows) {
    const tr = node('tr'); tr.dataset.assayLigand = row.ligand;
    tr.dataset.selected = String(state.caseId.endsWith('-' + row.ligand));
    const title = node('th', row.name); title.scope = 'row';
    tr.append(title, node('td', String(row.cox1_ic50_um).replace('.', ',')), node('td', String(row.cox2_ic50_um).replace('.', ',')));
    body.append(tr);
  }
  table.append(body);
  const methods = node('div', undefined, 'matrix-assay-methods');
  for (const key of ['cox1', 'cox2']) {
    const p = node('p'); p.append(node('strong', assay.assays[key].label + ': '), document.createTextNode(assay.assays[key].material)); methods.append(p);
  }
  const explanation = node('ul'); explanation.append(...assay.interpretation.map((text) => node('li', text)));
  const details = node('details', undefined, 'comparison-details');
  details.append(node('summary', 'Versuchsbedingungen und Grenzen genauer ansehen'));
  for (const key of ['cox1', 'cox2']) details.append(node('p', assay.assays[key].method));
  const caveats = node('ul'); caveats.append(...assay.caveats.map((text) => node('li', text))); details.append(caveats);
  const sources = node('div', undefined, 'matrix-source-links');
  sources.append(...assay.primary_refs.map((source) => link(source.citation + ' ↗', source.url)));
  container.replaceChildren(node('p', assay.definition), table, methods, explanation, details, sources);
}
async function loadAssay() {
  try {
    const candidate = await fetchCheckedJson(ASSAY_URL, ASSAY_SHA256);
    if (candidate.schema_version !== 'cox-inhibition-v05b' || candidate.rows?.length !== 2
      || !candidate.rows.every((row) => ['ibuprofen', 'celecoxib'].includes(row.ligand) && Number.isFinite(row.cox1_ic50_um) && Number.isFinite(row.cox2_ic50_um))) throw new Error('Unbekannte Hemmungsdaten.');
    assay = candidate; displayAssay();
  } catch (error) {
    assay = undefined;
    $('assay-content').replaceChildren(node('p', 'Die Messdatenkarte konnte gerade nicht geladen werden. Die gleiche Tabelle mit Quellen steht in der Lernbegleitung.'),
      link('Lernbegleitung mit Hemmungsdaten öffnen ↗', './docs/unterricht/COX_LAB_Enzym_Wirkstoffvergleich_V0.5b.html'));
    console.warn('COX-LAB assay card:', error);
  }
}
function assayMarkdown() {
  if (!assay) return '\n\n## Experimentelle Hemmungsdaten\n\nDie Datenkarte war nicht geladen. Siehe Lernbegleitung V0.5b.\n';
  const lines = ['', '', '## Eigenständige experimentelle Hemmungsdaten', '', `${assay.study.short_citation}, ${assay.study.table}. ${assay.definition}`, '',
    '| Wirkstoff | COX-1 IC50 (µM) | WHMA-COX-2 IC50 (µM) |', '| --- | --- | --- |'];
  for (const row of assay.rows) lines.push(`| ${row.name} | ${String(row.cox1_ic50_um).replace('.', ',')} | ${String(row.cox2_ic50_um).replace('.', ',')} |`);
  for (const key of ['cox1', 'cox2']) lines.push('', `**${assay.assays[key].label}:** ${assay.assays[key].material} ${assay.assays[key].method}`);
  lines.push('', ...assay.interpretation.map((text) => '- ' + text), '', ...assay.caveats.map((text) => '- ' + text), '', ...assay.primary_refs.map((source) => `${source.citation}\n${source.url}\n`));
  return lines.join('\n');
}
function restoreNote() {
  try {
    const saved = JSON.parse(localStorage.getItem(NOTE_KEY));
    if (['0.5b', '0.5c', '0.5d', MATRIX_VERSION].includes(saved?.version) && typeof saved.note === 'string') $('matrix-note').value = saved.note.slice(0, 10000);
  } catch { $('matrix-note-status').textContent = 'Die lokale Notiz konnte nicht gelesen werden. Du kannst schreiben und dein Protokoll herunterladen.'; }
}
function saveNote() {
  try {
    localStorage.setItem(NOTE_KEY, JSON.stringify({ version: MATRIX_VERSION, note: $('matrix-note').value.slice(0, 10000) }));
    $('matrix-note-status').textContent = 'Notiz auf diesem Gerät gespeichert. Für eine dauerhafte Sicherung das Matrixprotokoll herunterladen.';
  } catch { $('matrix-note-status').textContent = 'Der Browser erlaubt keine lokale Speicherung. Bitte das Matrixprotokoll herunterladen, bevor du diese Seite verlässt.'; }
}
function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob), anchor = node('a');
  anchor.href = url; anchor.download = filename; document.body.append(anchor); anchor.click(); anchor.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1500);
}
function downloadText(contents, extension, kind, mimeType = 'text/plain') {
  if (playback.getState().active) return;
  downloadBlob(new Blob([contents, '\n'], { type: `${mimeType};charset=utf-8` }), `COX_LAB_V${MATRIX_VERSION}_${state.caseId}_${state.source}_${kind}.${extension}`);
}
function exportLines(exportState) {
  const entry = caseFor(data, exportState.caseId), dataset = selectedDataset(data, exportState);
  const lines = [
    `${SOURCE_NAMES[exportState.source]} · ${speciesLabel(dataset.source.species)} · ${FOCUS_NAMES[exportState.focus]}`,
    (entry.ligand === 'ibuprofen' ? 'S-Ibuprofen; KI-Eingabe als Carboxylat (−1).' : 'Celecoxib; KI-Eingabe neutral und achiral.')
      + (exportState.showSite523 && exportState.focus === 'pocket' ? ` Violett: ${entry.enzyme === 'cox1' ? 'Isoleucin' : 'Valin'} an der Vergleichsstelle 523.` : ''),
    `KI gegen ${entry.pdb_id}-A (${speciesLabel(entry.experimental_species)}): Pose-RMSD ${formatDistance(entry.pose_rmsd_angstrom)} Å nach Proteinfit, ohne Ligandenfit.`,
  ];
  if (exportState.overlay && exportState.source === 'prediction') lines.push(`Goldene Stäbe: ${entry.pdb_id}, ${speciesLabel(entry.experimental_species)}. Protein und Messung: aktives KI-Modell.`);
  if (exportState.contactId && exportState.focus === 'pocket') {
    const contact = matrixContact(dataset, exportState.contactId);
    lines.push(`${contact.historical_id}-${contact.protein_atom_name} zu ${contact.ligand_atom_name}: ${formatDistance(contact.distance)} Å. Atome derselben Quelle.`);
  }
  if (entry.id === 'cox1-celecoxib') lines.push(exportState.source === 'experiment'
    ? 'Lokale Überlappungen im experimentellen Modell: sehr kurze Kontakte sind keine besonders starken Bindungen.'
    : 'Lokale Geometrieauffälligkeiten: kurzer O···O-Kontakt und Überlappung nahe Ile523; siehe ausführliche Bildlegende.');
  lines.push('Die Lage und Atomabstände belegen keine Hemmstärke oder Selektivität.');
  return lines;
}
async function downloadImage() {
  if (!dataReady || !graphicsReady || exporting || playback.getState().active) return;
  const exportState = { ...state };
  exporting = true; setEnabled(); announce('Die Abbildung mit Quellenlegende wird erstellt.');
  try {
    const image = await viewer.exportPng({ title: `COX-LAB V${MATRIX_VERSION} · ${caseFor(data, exportState.caseId).label}`, lines: exportLines(exportState) });
    if (typeof image !== 'string' || !image.startsWith('data:image/png;base64,')) throw new Error('Keine gültige PNG-Abbildung erhalten.');
    const binary = atob(image.slice('data:image/png;base64,'.length));
    const bytes = new Uint8Array(binary.length);
    for (let i = 0; i < binary.length; i++) bytes[i] = binary.charCodeAt(i);
    downloadBlob(new Blob([bytes], { type: 'image/png' }), `COX_LAB_V${MATRIX_VERSION}_${exportState.caseId}_${exportState.source}_${exportState.focus}.png`);
    announce('PNG-Download mit Enzym, Wirkstoff, Quelle und Tierart ausgelöst. Die ausführliche Bildlegende kannst du zusätzlich als Text speichern.');
  } catch (error) { announce('Die Abbildung konnte nicht erstellt werden: ' + error.message); }
  finally { exporting = false; setEnabled(); }
}

document.querySelectorAll('[data-case]').forEach((button) => button.addEventListener('click', () => {
  if (!dataReady || exporting) return;
  if (state.caseId !== button.dataset.case) state.contactId = null;
  state.caseId = button.dataset.case; render();
}));
document.querySelectorAll('[data-source]').forEach((button) => button.addEventListener('click', () => {
  if (!dataReady || exporting) return;
  state.source = button.dataset.source;
  if (state.contactId && !selectedDataset(data, state).contacts.some((row) => row.id === state.contactId)) state.contactId = null;
  render();
}));
document.querySelectorAll('[data-focus]').forEach((button) => button.addEventListener('click', () => {
  if (!graphicsReady || exporting) return;
  state.focus = button.dataset.focus; render({ resetCamera: true });
}));
document.querySelectorAll('[data-rotate]').forEach((button) => button.addEventListener('click', () => {
  if (!graphicsReady || exporting || playback.getState().active) return;
  try { viewer.rotate(button.dataset.rotate); } catch (error) { showGraphicsError(error); }
}));
for (const [id, factor] of [['matrix-zoom-in', 1.18], ['matrix-zoom-out', 1 / 1.18]]) $(id).addEventListener('click', () => {
  if (!graphicsReady || exporting || playback.getState().active) return;
  try { viewer.zoom(factor); } catch (error) { showGraphicsError(error); }
});
$('matrix-reset').addEventListener('click', () => {
  if (!graphicsReady || exporting) return;
  try { render({ resetCamera: true }); announce(`${FOCUS_NAMES[state.focus]}: statische Endlage und Ausgangsblick wiederhergestellt.`); }
  catch (error) { showGraphicsError(error); }
});
for (const [id, key] of [['matrix-overlay', 'overlay'], ['matrix-labels', 'showLabels'], ['matrix-dim', 'dimProtein'], ['matrix-site523', 'showSite523']]) $(id).addEventListener('change', () => {
  if (!dataReady || exporting || playback.getState().active) return;
  state[key] = $(id).checked; render();
});
$('matrix-clear-contact').addEventListener('click', () => { state.contactId = null; render(); });
$('matrix-retry').addEventListener('click', () => { load(); if (!assay) loadAssay(); });
$('matrix-note').addEventListener('input', saveNote);
$('matrix-download-note').addEventListener('click', () => {
  if (!dataReady || playback.getState().active) return;
  try {
    downloadText(matrixMarkdown(data, state, $('matrix-note').value.slice(0, 10000)) + assayMarkdown(), 'md', 'Matrixprotokoll', 'text/markdown');
    announce('Matrixprotokoll mit deiner Notiz, Quellen, Atomabständen und getrennten Hemmungsdaten als Markdown heruntergeladen.');
  } catch (error) { announce('Das Protokoll konnte nicht erstellt werden: ' + error.message); }
});
$('matrix-download-caption').addEventListener('click', () => {
  if (!dataReady || playback.getState().active) return;
  try { downloadText(matrixCaption(data, state), 'txt', 'Bildlegende'); announce('Bildlegende für die aktuelle Auswahl als Text heruntergeladen.'); }
  catch (error) { announce('Die Bildlegende konnte nicht erstellt werden: ' + error.message); }
});
$('matrix-download-image').addEventListener('click', downloadImage);
document.querySelectorAll('input[name="matrix-approach-view"]').forEach((input) => input.addEventListener('change', () => {
  if (!input.checked || !dataReady || !graphicsReady || exporting || playback.getState().active) return;
  try {
    approachCameraMode = checkedApproachCamera(input.value);
    cancelApproach();
    state.focus = 'pocket';
    render();
    viewer.frameApproach(approachCameraMode);
    announce(`${APPROACH_CAMERA_LABELS[approachCameraMode]}: gespeicherte Endlage. Du kannst jetzt die schematische Bewegung starten.`);
  } catch (error) { showGraphicsError(error); }
}));
$('matrix-approach-start').addEventListener('click', startApproach);
$('matrix-approach-pause').addEventListener('click', () => {
  if (playback.getState().phase === 'running') { playback.pause(); announce('Schematische Bewegung pausiert. Das Zwischenbild ist keine berechnete Bindungslage.'); }
  else if (playback.getState().phase === 'paused') { playback.resume(); announce('Schematische Bewegung wird fortgesetzt.'); }
});
$('matrix-approach-end').addEventListener('click', () => {
  if (!graphicsReady || exporting) return;
  if (playback.getState().active) playback.finish();
  else {
    const resetCamera = state.focus !== 'pocket'; state.focus = 'pocket';
    if (!state.contactId) state.contactId = selectedDataset(data, state).contacts[0]?.id || null;
    render({ resetCamera }); announce('Gespeicherte Endlage mit geprüftem Atomabstand. Es wurde keine Bewegung gestartet.');
  }
});
document.addEventListener('visibilitychange', () => {
  if (document.hidden && playback.getState().phase === 'running') { playback.pause(); announce('Wiedergabe beim Verlassen des Tabs pausiert. Du kannst sie bewusst fortsetzen.'); }
});
window.addEventListener('pagehide', () => { try { cancelApproach(); } catch { playback.stop(); } });
window.addEventListener('beforeprint', () => { if (playback.getState().active) playback.finish(); });
motionPreference?.addEventListener?.('change', () => {
  if (motionPreference.matches && playback.getState().phase === 'running') playback.pause();
  updateApproachUI();
});
const resize = () => { if (graphicsReady) { try { viewer.resize(); } catch (error) { showGraphicsError(error); } } };
if (typeof ResizeObserver === 'function') { const observer = new ResizeObserver(resize); observer.observe($('matrix-viewer')); }
else window.addEventListener('resize', resize);
if (new URLSearchParams(location.search).get('qa') === '1') Object.defineProperty(globalThis, '__COX_MATRIX__', {
  value: Object.freeze({ getDiagnostics: () => viewer?.getDiagnostics(), getState: () => ({ ...state }), getPlayback: () => playback.getState() }),
  writable: false, configurable: false,
});
restoreNote();
load();
loadAssay();
