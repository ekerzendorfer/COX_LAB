import { createMethodsViewer } from './methods-viewer.mjs?v=0.5e';
import { AF3_SHA256, COMPARISON_SHA256, DEFAULT_METHODS_STATE, METHOD_IDS, METHOD_NAMES, METHOD_COLORS,
  decodeMethods, methodDataset, methodContact, methodCopy } from './methods-data.mjs?v=0.5e';
import { formatDistance } from './reference.mjs';

const $ = (id) => document.getElementById(id);
const state = { ...DEFAULT_METHODS_STATE };
let data, viewer, dataReady = false, graphicsReady = false;
const controller = new AbortController();
const announce = (message) => { $('methods-status').textContent = message; };

async function readVerified(url, expectedHash) {
  const response = await fetch(url, { signal: controller.signal, cache: 'no-cache' });
  if (!response.ok) throw new Error('Eine Vergleichsdatei konnte nicht geladen werden.');
  const buffer = await response.arrayBuffer();
  if (!globalThis.crypto?.subtle) throw new Error('Die Datenprüfung benötigt HTTPS oder localhost.');
  const hash = [...new Uint8Array(await crypto.subtle.digest('SHA-256', buffer))].map((n) => n.toString(16).padStart(2, '0')).join('');
  if (hash !== expectedHash) throw new Error('Die Vergleichsdatei stimmt nicht mit dem geprüften Stand überein. Bitte die Seite neu laden.');
  return JSON.parse(new TextDecoder().decode(buffer));
}

function setEnabled() {
  document.querySelectorAll('[data-method-data]').forEach((element) => { element.disabled = !dataReady; });
  document.querySelectorAll('[data-method-graphics]').forEach((element) => { element.disabled = !graphicsReady; });
  $('methods-overlay').disabled = !graphicsReady || state.datasetId === 'experiment';
}

function showGraphicsError(error) {
  graphicsReady = false;
  $('methods-loading').hidden = true; $('methods-error').hidden = false;
  $('methods-error-message').textContent = error.message;
  $('methods-atom-detail').hidden = true;
  setEnabled();
  announce(dataReady ? 'Messwerte und Befunde sind verfügbar. Die 3D-Ansicht konnte nicht geöffnet werden.' : error.message);
}

function makeRow(values, selected = false) {
  const row = document.createElement('tr');
  if (selected) row.setAttribute('aria-current', 'true');
  values.forEach((value, index) => {
    const cell = document.createElement(index ? 'td' : 'th');
    if (!index) cell.scope = 'row';
    cell.textContent = value; row.append(cell);
  });
  return row;
}

function populateEvidence() {
  const af3 = methodDataset(data, 'af3'), boltz = methodDataset(data, 'run2');
  $('methods-rmsd-equivalent').textContent = formatDistance(af3.pose_rmsd_angstrom) + ' Å';
  $('methods-rmsd-strict').textContent = formatDistance(af3.strict_neutral_pose_rmsd_angstrom) + ' Å';
  $('methods-boltz-rmsd').textContent = 'Beim Boltz-Carboxylat ergibt der entsprechende Lagevergleich mit austauschbarem Sauerstoffpaar '
    + formatDistance(boltz.pose_rmsd_angstrom) + ' Å. Die unterschiedlichen Protonierungs- und Vorlagenbedingungen bleiben dabei bestehen.';
  $('methods-selection-note').textContent = 'Gezeigt wird das erste ausgelieferte Modell (Datei model_0), ausgewählt vor dem Vergleich mit dem Experiment. Alle fünf sichtbaren internen Rangwerte sind auf 0,96 gerundet; daraus lässt sich keine feinere Rangfolge rekonstruieren. Die folgenden Werte dokumentieren alle fünf Ergebnisse desselben Auftrags.';
  const threeDecimals = (value) => value.toLocaleString('de-AT', { minimumFractionDigits: 3, maximumFractionDigits: 3 }) + ' Å';
  $('methods-samples-body').replaceChildren(...data.af3.all_models.map((model) => makeRow([
    String(model.index) + (model.index === 0 ? ' · angezeigt' : ''), formatDistance(model.ranking_score), model.chirality,
    threeDecimals(model.common_heavy_atom_geometry_rmsd_angstrom), threeDecimals(model.strict_neutral_acid_graph_pose_rmsd_angstrom),
  ], model.index === 0)));
  $('methods-template-note').textContent = 'Für diesen AlphaFold-Auftrag waren Strukturvorlagen eingeschaltet. Zurückgegeben wurden '
    + af3.source.template_pdb_ids.join(', ') + '. 4PH9 ist nicht unter diesen vier Vorlageneinträgen. Der Boltz-Lauf verwendete keine Strukturvorlage; die Sequenzalignments unterscheiden sich ebenfalls.';
  $('methods-heme-note').textContent = 'Zusätzliche Kontrolle am Häm: Der Abstand zwischen Eisen und Histidin-NE2 beträgt im Experiment '
    + formatDistance(methodDataset(data, 'experiment').metrics.Fe_His_auth_A389_NE2_angstrom) + ' Å, bei Boltz-2 '
    + formatDistance(boltz.metrics.Fe_His_auth_A389_NE2_angstrom) + ' Å und in AlphaFold-Modell 0 '
    + formatDistance(af3.metrics.Fe_His_auth_A389_NE2_angstrom) + ' Å. Auch dieser Einzelabstand bewertet noch nicht die gesamte Struktur.';
  $('methods-oxygen-mapping').textContent = 'Für den räumlichen Vergleich sind einander O2 (Experiment), O19 (Boltz-2) und O1 (AlphaFold 3) zugeordnet. Diese Zuordnung behandelt das Sauerstoffpaar für den Lagevergleich als austauschbar; die unterschiedliche chemische Eingabe bleibt dokumentiert. Die Linien verbinden jeweils unveränderte Atome derselben Quelle.';
}

function updateReadouts() {
  const active = methodDataset(data, state.datasetId), copy = methodCopy(active);
  $('methods-view-title').textContent = copy.title;
  $('methods-view-description').textContent = copy.description;
  $('methods-source-badge').textContent = copy.badge;
  $('methods-finding-title').textContent = copy.badge === 'Referenz' ? 'Unser experimenteller Bezugspunkt' : copy.badge;
  $('methods-finding-text').textContent = copy.finding;
  $('methods-form').textContent = copy.form;
  $('methods-ligand-color').style.color = METHOD_COLORS[active.id];
  $('methods-ligand-legend').textContent = METHOD_NAMES[active.id] + ' · C-Atome';
  $('methods-overlay-legend').hidden = !(state.overlay && active.id !== 'experiment');
  document.querySelectorAll('[data-method-source]').forEach((button) => {
    button.setAttribute('aria-pressed', String(button.dataset.methodSource === active.id));
  });
  document.querySelectorAll('[data-method-focus]').forEach((button) => {
    button.setAttribute('aria-pressed', String(button.dataset.methodFocus === state.focus));
  });
  for (const [id, key] of [['methods-overlay', 'overlay'], ['methods-labels', 'showLabels'], ['methods-dim', 'dimProtein']]) $(id).checked = state[key];
  $('methods-contacts').replaceChildren(...active.contacts.map((entry) => {
    const contact = methodContact(active, entry.id), button = document.createElement('button');
    button.type = 'button'; button.dataset.methodContact = contact.id;
    button.setAttribute('aria-pressed', String(contact.id === state.contactId && state.focus === 'pocket'));
    const title = document.createElement('strong'); title.textContent = contact.historical_id + ' · ' + contact.protein_atom_name;
    const value = document.createElement('strong'); value.textContent = formatDistance(contact.distance) + ' Å';
    const atoms = document.createElement('small'); atoms.textContent = 'zu Ibuprofen · ' + contact.ligand_atom_name;
    button.append(title, value, atoms); return button;
  }));
  $('methods-values-body').replaceChildren(...METHOD_IDS.map((id) => {
    const dataset = methodDataset(data, id);
    return makeRow([METHOD_NAMES[id], dataset.chirality.observed,
      formatDistance(methodContact(dataset, 'arg120').distance) + ' Å',
      formatDistance(methodContact(dataset, 'tyr355').distance) + ' Å', dataset.contacts[0].ligand_atom_name], id === state.datasetId);
  }));
  setEnabled();
}

function render() {
  if (!dataReady) return;
  $('methods-atom-detail').hidden = true;
  updateReadouts();
  if (graphicsReady) {
    try { viewer.renderState(state); } catch (error) { showGraphicsError(error); }
  }
}

async function load() {
  try {
    const [comparison, af3] = await Promise.all([
      readVerified(new URL('../data/comparison/v0.4d/comparison.json', import.meta.url), COMPARISON_SHA256),
      readVerified(new URL('../data/af3/v0.5d/af3.json', import.meta.url), AF3_SHA256),
    ]);
    data = decodeMethods(comparison, af3); dataReady = true; populateEvidence(); updateReadouts();
    try {
      viewer = createMethodsViewer($('methods-viewer'), { onError: showGraphicsError,
        onAtomSelected: (atom, datasetId, overlay) => {
          const dataset = methodDataset(data, datasetId);
          const hotspot = dataset.mapping.hotspots.find((item) => item.atom_ids.includes(atom.id));
          const label = hotspot?.historical_id || atom.label_comp_id;
          $('methods-atom-detail').textContent = METHOD_NAMES[datasetId] + (overlay ? ' · Überlagerung' : '')
            + ' · ' + label + ' · ' + atom.label_atom_id + ' (Quelldatei: ' + atom.auth_asym_id + atom.auth_seq_id + ')';
          $('methods-atom-detail').hidden = false;
        },
      });
      viewer.setData(data); graphicsReady = true; render(); $('methods-loading').hidden = true;
      if (graphicsReady) announce('Experiment, Boltz-2 und AlphaFold 3 sind geladen. Die Bindungstasche und der erste Kontakt sind eingestellt.');
    } catch (error) { render(); showGraphicsError(error); }
  } catch (error) {
    if (error.name === 'AbortError') return;
    dataReady = false; showGraphicsError(error);
    $('methods-values-body').replaceChildren(makeRow(['Datenprüfung fehlgeschlagen', '—', '—', '—', '—']));
  }
}

document.querySelectorAll('[data-method-source]').forEach((button) => button.addEventListener('click', () => {
  if (!dataReady) return; state.datasetId = button.dataset.methodSource; render();
  announce(METHOD_NAMES[state.datasetId] + ' gewählt. Die Blickrichtung bleibt beim Quellenwechsel erhalten.');
}));
document.querySelectorAll('[data-method-focus]').forEach((button) => button.addEventListener('click', () => {
  if (!graphicsReady) return; state.focus = button.dataset.methodFocus; render();
}));
$('methods-contacts').addEventListener('click', (event) => {
  const button = event.target.closest('button[data-method-contact]');
  if (!button || !dataReady) return; state.contactId = button.dataset.methodContact; state.focus = 'pocket'; render();
  document.querySelector(`[data-method-contact="${state.contactId}"]`)?.focus({ preventScroll: true });
  const contact = methodContact(methodDataset(data, state.datasetId), state.contactId);
  announce(METHOD_NAMES[state.datasetId] + ': ' + contact.historical_id + ' zu Ibuprofen-' + contact.ligand_atom_name + ': ' + formatDistance(contact.distance) + ' Å.');
});
$('methods-clear-contact').addEventListener('click', () => { if (dataReady) { state.contactId = null; render(); } });
for (const [id, key] of [['methods-overlay', 'overlay'], ['methods-labels', 'showLabels'], ['methods-dim', 'dimProtein']]) {
  $(id).addEventListener('change', () => { if (graphicsReady) { state[key] = $(id).checked; render(); } });
}
const runViewerAction = (action) => { if (graphicsReady) { try { action(); } catch (error) { showGraphicsError(error); } } };
document.querySelectorAll('[data-method-rotate]').forEach((button) => button.addEventListener('click', () => runViewerAction(() => viewer.rotate(button.dataset.methodRotate))));
$('methods-zoom-in').addEventListener('click', () => runViewerAction(() => viewer.zoom(1.15)));
$('methods-zoom-out').addEventListener('click', () => runViewerAction(() => viewer.zoom(1 / 1.15)));
$('methods-reset').addEventListener('click', () => runViewerAction(() => viewer.resetView()));
if (typeof ResizeObserver === 'function') new ResizeObserver(() => runViewerAction(() => viewer.resize())).observe($('methods-viewer'));
else window.addEventListener('resize', () => runViewerAction(() => viewer.resize()));
window.addEventListener('pagehide', () => controller.abort());
if (new URLSearchParams(location.search).get('qa') === '1') Object.defineProperty(globalThis, '__COX_METHODS__', {
  value: Object.freeze({ getDiagnostics: () => viewer?.getDiagnostics(), getState: () => ({ ...state }), isDataReady: () => dataReady }), writable: false,
});
load();
