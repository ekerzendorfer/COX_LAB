import { createComparisonViewer } from './comparison-viewer.mjs';
import {
  COMPARISON_VERSION, DEFAULT_COMPARISON_STATE, SOURCE_COLORS,
  decodeComparison, datasetFor, comparisonContact, comparisonCopy,
  comparisonCaption, comparisonMarkdown,
} from './comparison-data.mjs';
import { formatDistance } from './reference.mjs';

const DATA_URL = new URL('../data/comparison/v0.4d/comparison.json', import.meta.url);
const DATA_SHA256 = '8632a4336d383b3476f852e625a976946dc7c028007369f0a5f846f34b2491d3';
const NOTE_KEY = 'cox-lab:comparison:0.4d';
const FOCUS_NAMES = Object.freeze({ pocket: 'Bindungstasche', molecule: 'Molekülform', overview: 'Proteinübersicht' });
const SHORT_NAMES = Object.freeze({ experiment: 'Experiment', run1: 'KI-Lauf 1', run2: 'KI-Lauf 2' });
const $ = (id) => document.getElementById(id);
const state = { ...DEFAULT_COMPARISON_STATE };

let data;
let viewer;
let dataReady = false;
let graphicsReady = false;
let exporting = false;
let generation = 0;
let controller;

function announce(message) {
  $('comparison-status').textContent = message;
}

function clearAtomDetail() {
  $('comparison-atom-detail').hidden = true;
  $('comparison-atom-detail').replaceChildren();
}

function setEnabled() {
  document.querySelectorAll('[data-comparison-data], .comparison-contact').forEach((element) => { element.disabled = !dataReady || exporting; });
  document.querySelectorAll('[data-comparison-graphics]').forEach((element) => { element.disabled = !graphicsReady || exporting; });
  $('comparison-overlay').disabled = !dataReady || exporting || state.datasetId === 'experiment';
  $('comparison-clear-contact').disabled = !dataReady || exporting || !state.contactId || state.focus !== 'pocket';
}

function showAtomDetail(atom, datasetId) {
  if (!dataReady || !graphicsReady) return;
  const dataset = datasetFor(data, datasetId);
  const sourceAtom = dataset.byId.get(atom?.id);
  if (!sourceAtom) return;
  const detail = $('comparison-atom-detail');
  const heading = document.createElement('p');
  const title = document.createElement('strong');
  title.textContent = comparisonCopy(dataset).title + (datasetId !== state.datasetId ? ' · überlagerte Referenz' : '');
  heading.append(title);
  const label = document.createElement('p');
  label.textContent = `${sourceAtom.label_comp_id} · ${sourceAtom.label_atom_id} (${sourceAtom.element})`;
  const identity = document.createElement('small');
  identity.textContent = `Quellkette ${sourceAtom.auth_asym_id}, Quellrest ${sourceAtom.auth_seq_id} · Atom-ID ${sourceAtom.id}`;
  detail.replaceChildren(heading, label, identity);
  const hotspot = dataset.mapping.hotspots.find((entry) => entry.atom_ids.includes(sourceAtom.id));
  if (hotspot) {
    const mapped = document.createElement('p');
    mapped.textContent = `Literaturbezeichnung: ${hotspot.historical_id}`;
    detail.append(mapped);
  }
  if (sourceAtom.id === dataset.chirality.center_atom_id) {
    const center = document.createElement('p');
    center.textContent = `C* · Händigkeit dieses Modells: ${dataset.chirality.observed}`;
    detail.append(center);
  }
  detail.hidden = false;
}

function showGraphicsError(error) {
  graphicsReady = false;
  $('comparison-loading').hidden = true;
  $('comparison-error').hidden = false;
  $('comparison-error-text').textContent = 'Der Browser kann das 3D-Modell gerade nicht darstellen. Die Quellen, Befunde und Atomabstände rechts bleiben auswählbar; deine Notiz und die Textdownloads funktionieren weiterhin.';
  clearAtomDetail();
  setEnabled();
  announce('3D nicht verfügbar. Quellenwechsel, Messwerte, Notiz und Textdownloads bleiben nutzbar.');
  // Keep the failure available for developer diagnosis without replacing the
  // learner-facing fallback with low-level graphics messages.
  console.warn('COX-LAB comparison viewer:', error);
}

function updateContactButtons(dataset) {
  const container = $('comparison-contacts');
  const focusedContact = document.activeElement?.dataset.contact;
  const buttons = dataset.contacts.map((entry) => {
    const contact = comparisonContact(dataset, entry.id);
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'comparison-contact';
    button.dataset.contact = contact.id;
    button.setAttribute('aria-pressed', String(state.contactId === contact.id && state.focus === 'pocket'));
    const description = document.createElement('span');
    description.textContent = contact.historical_id;
    const pair = document.createElement('small');
    pair.textContent = `${contact.protein_atom_name} → Ibuprofen-${contact.ligand_atom_name}`;
    description.append(pair);
    const value = document.createElement('strong');
    value.textContent = formatDistance(contact.distance) + ' Å';
    button.append(description, value);
    button.setAttribute('aria-label', `${contact.historical_id}, ${contact.protein_atom_name} zu Ibuprofen-${contact.ligand_atom_name}: ${formatDistance(contact.distance)} Å. ${comparisonCopy(dataset).title}.`);
    button.addEventListener('click', () => {
      const resetCamera = state.focus !== 'pocket';
      state.contactId = contact.id;
      state.focus = 'pocket';
      render({ resetCamera });
    });
    return button;
  });
  container.replaceChildren(...buttons);
  if (focusedContact) buttons.find((button) => button.dataset.contact === focusedContact)?.focus({ preventScroll: true });
}

function updateText() {
  if (!dataReady) return;
  const dataset = datasetFor(data, state.datasetId);
  const copy = comparisonCopy(dataset);
  $('comparison-view-title').textContent = copy.title;
  $('comparison-view-description').textContent = copy.description;
  $('source-indicator').textContent = copy.indicator;
  $('source-indicator').className = 'source-indicator ' + dataset.id;
  $('chirality-title').textContent = copy.chemistryTitle;
  $('chirality-explanation').textContent = copy.chemistry;
  $('pose-metric').textContent = copy.metric;
  $('pose-explanation').textContent = copy.position;
  document.querySelector('.result-card').dataset.active = dataset.id;
  document.querySelectorAll('[data-dataset]').forEach((button) => {
    button.setAttribute('aria-pressed', String(button.dataset.dataset === state.datasetId));
  });
  document.querySelectorAll('[data-focus]').forEach((button) => {
    button.setAttribute('aria-pressed', String(button.dataset.focus === state.focus));
  });
  $('comparison-overlay').checked = state.overlay;
  $('comparison-labels').checked = state.showLabels;
  $('comparison-dim').checked = state.dimProtein;
  $('overlay-hint').textContent = dataset.id === 'experiment'
    ? 'Wähle einen KI-Lauf, um die experimentelle Vergleichslage zusätzlich zu zeigen.'
    : 'Dünne goldene Stäbe zeigen das experimentelle Ibuprofen. Protein und Messlinien gehören zum aktiven KI-Modell.';
  $('overlay-legend').hidden = !(state.overlay && dataset.id !== 'experiment');
  $('active-ligand-color').style.backgroundColor = SOURCE_COLORS[dataset.id];
  $('active-ligand-legend').textContent = SHORT_NAMES[dataset.id] + ' · C-Atome';
  $('heme-legend').hidden = state.focus !== 'overview';
  document.querySelector('.comparison-protein').parentElement.hidden = state.focus === 'molecule';
  $('comparison-viewer').setAttribute('aria-label', `${copy.title}. ${FOCUS_NAMES[state.focus]}. ${copy.chemistry}`);
  updateContactButtons(dataset);
  setEnabled();
}

function render({ resetCamera = false } = {}) {
  if (!dataReady) return;
  clearAtomDetail();
  updateText();
  if (graphicsReady) {
    try { viewer.renderState(state, { resetCamera }); }
    catch (error) { showGraphicsError(error); }
  }
  announce(graphicsReady
    ? `${comparisonCopy(datasetFor(data, state.datasetId)).title} · ${FOCUS_NAMES[state.focus]}. Alle Messwerte gehören zur aktiven Quelle.`
    : `${comparisonCopy(datasetFor(data, state.datasetId)).title}. 3D nicht verfügbar; Befunde, Messwerte und Textdownloads bleiben nutzbar.`);
}

async function load() {
  const currentGeneration = ++generation;
  controller?.abort();
  controller = new AbortController();
  dataReady = false;
  graphicsReady = false;
  clearAtomDetail();
  setEnabled();
  $('comparison-loading').hidden = false;
  $('comparison-error').hidden = true;
  $('comparison-retry').disabled = true;
  announce('Vergleichsdaten werden geladen und geprüft.');
  try { viewer?.destroy(); } catch { /* A lost graphics context can also fail during cleanup. */ }
  viewer = undefined;
  try {
    const response = await fetch(DATA_URL, { signal: controller.signal, cache: 'no-cache' });
    if (!response.ok) throw new Error(`Die Vergleichsdaten konnten nicht geladen werden (HTTP ${response.status}).`);
    const bytes = await response.arrayBuffer();
    if (globalThis.crypto?.subtle) {
      const digest = await crypto.subtle.digest('SHA-256', bytes);
      const hash = [...new Uint8Array(digest)].map((byte) => byte.toString(16).padStart(2, '0')).join('');
      if (hash !== DATA_SHA256) throw new Error('Die Prüfsumme der Vergleichsdaten stimmt nicht mit dem freigegebenen Stand überein. Bitte die Seite vollständig neu laden.');
    }
    const decoded = decodeComparison(JSON.parse(new TextDecoder().decode(bytes)));
    if (currentGeneration !== generation) return;
    data = decoded;
    dataReady = true;
    updateText();
    try {
      let initializationError;
      viewer = createComparisonViewer($('comparison-viewer'), {
        onAtomSelected: showAtomDetail,
        onError: (error) => {
          initializationError = error;
          if (currentGeneration === generation) showGraphicsError(error);
        },
      });
      viewer.setData(data);
      if (initializationError) throw initializationError;
      graphicsReady = true;
      render({ resetCamera: true });
      if (graphicsReady) {
        $('comparison-loading').hidden = true;
        $('comparison-error').hidden = true;
      }
    } catch (error) { showGraphicsError(error); }
  } catch (error) {
    if (currentGeneration !== generation || error.name === 'AbortError') return;
    data = undefined;
    dataReady = false;
    graphicsReady = false;
    $('comparison-loading').hidden = true;
    $('comparison-error').hidden = false;
    $('comparison-error-text').textContent = error.message || 'Die geprüften Vergleichsdaten konnten nicht gelesen werden.';
    $('comparison-contacts').replaceChildren();
    $('pose-metric').textContent = 'Daten nicht verfügbar';
    $('pose-explanation').textContent = 'Bitte erneut laden. Die festgehaltene eigene Notiz bleibt erhalten.';
    announce('Die Vergleichsdaten sind derzeit nicht verfügbar. Deine Notiz bleibt erhalten.');
    setEnabled();
  } finally {
    if (currentGeneration === generation) $('comparison-retry').disabled = false;
  }
}

function restoreNote() {
  try {
    const raw = localStorage.getItem(NOTE_KEY);
    if (raw !== null) {
      const saved = JSON.parse(raw);
      if (saved?.version === COMPARISON_VERSION && typeof saved.note === 'string') {
        $('comparison-note').value = saved.note.slice(0, 10000);
      }
    }
  } catch {
    $('comparison-note-status').textContent = 'Die lokale Notiz konnte nicht gelesen werden. Du kannst hier schreiben und dein Protokoll herunterladen.';
  }
}

function saveNote() {
  try {
    localStorage.setItem(NOTE_KEY, JSON.stringify({ version: COMPARISON_VERSION, note: $('comparison-note').value.slice(0, 10000) }));
    $('comparison-note-status').textContent = 'Notiz auf diesem Gerät gespeichert. Für eine dauerhafte Sicherung das Vergleichsprotokoll herunterladen.';
  } catch {
    $('comparison-note-status').textContent = 'Der Browser erlaubt keine lokale Speicherung. Bitte dein Vergleichsprotokoll herunterladen, bevor du diese Seite verlässt.';
  }
}

function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement('a');
  anchor.href = url;
  anchor.download = filename;
  document.body.append(anchor);
  anchor.click();
  anchor.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1500);
}

function downloadText(contents, extension, kind, mimeType = 'text/plain') {
  downloadBlob(new Blob([contents, '\n'], { type: `${mimeType};charset=utf-8` }), `COX_LAB_V0.4d_${state.datasetId}_${kind}.${extension}`);
}

function exportLines(dataset, exportState) {
  const lines = [
    `Maus-COX-2 / Ibuprofen · ${FOCUS_NAMES[exportState.focus]} · ${dataset.chirality.observed}-Geometrie`,
    dataset.id === 'experiment' ? 'PDB 4PH9 · Untereinheit A · Röntgenstruktur 1,81 Å'
      : `Boltz-2 · Lauf ${dataset.source.run_id}`,
    dataset.id === 'run1' ? 'FEHLERBEISPIEL: R-Ausgabe trotz S-Auftrag. Kein gültiger S-Pose-RMSD.'
      : dataset.id === 'run2' ? 'S erhalten · Pose-RMSD 0,71 Å nach Proteinfit. Häm-Koordination weicht ab.'
        : 'Experimentelles Strukturmodell als Vergleichsgrundlage.',
  ];
  if (exportState.overlay && dataset.id !== 'experiment') lines.push('Dünne goldene Stäbe: experimentelles Ibuprofen. Protein: aktives KI-Modell.');
  if (exportState.contactId && exportState.focus === 'pocket') {
    const contact = comparisonContact(dataset, exportState.contactId);
    lines.push(`${contact.historical_id}-${contact.protein_atom_name} zu Ibuprofen-${contact.ligand_atom_name}: ${formatDistance(contact.distance)} Å. Atome desselben Modells.`);
  }
  lines.push('Geometrische Abstände sind keine Bindungsstärken. Kein separater Ligandenfit.');
  return lines;
}

async function downloadImage() {
  if (!dataReady || !graphicsReady || exporting) return;
  const exportState = { ...state };
  const dataset = datasetFor(data, exportState.datasetId);
  exporting = true;
  setEnabled();
  announce('Die Abbildung mit Quellen- und Befundlegende wird erstellt.');
  try {
    const image = await viewer.exportPng({ title: `COX-LAB V${COMPARISON_VERSION} · ${comparisonCopy(dataset).title}`, lines: exportLines(dataset, exportState) });
    if (typeof image !== 'string' || !image.startsWith('data:image/png;base64,')) throw new Error('Der Viewer hat keine gültige PNG-Abbildung geliefert.');
    const binary = atob(image.slice('data:image/png;base64,'.length));
    const bytes = new Uint8Array(binary.length);
    for (let index = 0; index < binary.length; index += 1) bytes[index] = binary.charCodeAt(index);
    downloadBlob(new Blob([bytes], { type: 'image/png' }), `COX_LAB_V0.4d_${exportState.datasetId}_${exportState.focus}.png`);
    announce(`PNG-Download für ${comparisonCopy(dataset).title} ausgelöst. Die ausführliche Bildlegende kannst du zusätzlich als Text speichern.`);
  } catch (error) {
    announce('Die Abbildung konnte nicht erstellt werden: ' + (error.message || 'Unbekannter Grafikfehler.'));
  } finally {
    exporting = false;
    setEnabled();
  }
}

document.querySelectorAll('[data-dataset]').forEach((button) => button.addEventListener('click', () => {
  if (!dataReady) return;
  state.datasetId = button.dataset.dataset;
  render();
}));
document.querySelectorAll('[data-focus]').forEach((button) => button.addEventListener('click', () => {
  if (!graphicsReady) return;
  state.focus = button.dataset.focus;
  render({ resetCamera: true });
}));
document.querySelectorAll('[data-rotate]').forEach((button) => button.addEventListener('click', () => {
  if (!graphicsReady) return;
  try { viewer.rotate(button.dataset.rotate); } catch (error) { showGraphicsError(error); }
}));
for (const [id, factor] of [['comparison-zoom-in', 1.18], ['comparison-zoom-out', 1 / 1.18]]) {
  $(id).addEventListener('click', () => {
    if (!graphicsReady) return;
    try { viewer.zoom(factor); } catch (error) { showGraphicsError(error); }
  });
}
$('comparison-reset').addEventListener('click', () => {
  if (!graphicsReady) return;
  clearAtomDetail();
  try { viewer.resetView(); announce(`${FOCUS_NAMES[state.focus]}: Ausgangsblick wiederhergestellt.`); }
  catch (error) { showGraphicsError(error); }
});
for (const [id, key] of [['comparison-overlay', 'overlay'], ['comparison-labels', 'showLabels'], ['comparison-dim', 'dimProtein']]) {
  $(id).addEventListener('change', () => { state[key] = $(id).checked; render(); });
}
$('comparison-clear-contact').addEventListener('click', () => { state.contactId = null; render(); });
$('comparison-retry').addEventListener('click', load);
$('comparison-note').addEventListener('input', saveNote);
$('comparison-download-note').addEventListener('click', () => {
  if (!dataReady) return;
  try {
    downloadText(comparisonMarkdown(data, state, $('comparison-note').value.slice(0, 10000)), 'md', 'Vergleichsprotokoll', 'text/markdown');
    announce('Vergleichsprotokoll mit deiner Notiz und den Quellen als Markdown heruntergeladen.');
  } catch (error) { announce('Das Protokoll konnte nicht erstellt werden: ' + error.message); }
});
$('comparison-download-caption').addEventListener('click', () => {
  if (!dataReady) return;
  try {
    downloadText(comparisonCaption(data, state), 'txt', 'Bildlegende');
    announce('Bildlegende für die aktuelle Auswahl als Text heruntergeladen.');
  } catch (error) { announce('Die Bildlegende konnte nicht erstellt werden: ' + error.message); }
});
$('comparison-download-image').addEventListener('click', downloadImage);

if (typeof ResizeObserver === 'function') {
  const resizeObserver = new ResizeObserver(() => {
    if (!graphicsReady) return;
    try { viewer.resize(); } catch (error) { showGraphicsError(error); }
  });
  resizeObserver.observe($('comparison-viewer'));
} else {
  window.addEventListener('resize', () => {
    if (!graphicsReady) return;
    try { viewer.resize(); } catch (error) { showGraphicsError(error); }
  });
}

if (new URLSearchParams(location.search).get('qa') === '1') {
  Object.defineProperty(globalThis, '__COX_COMPARISON__', {
    value: Object.freeze({ getDiagnostics: () => viewer?.getDiagnostics(), getState: () => ({ ...state }) }),
    writable: false, configurable: false,
  });
}

restoreNote();
load();
