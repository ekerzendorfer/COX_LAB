import { createMolecularViewer } from './viewer.mjs';
import { getHotspots, getContactMeasurements, formatDistance } from './reference.mjs';
import { createWorkspace } from './workspace-ui.mjs?v=0.5e';
import { APP_VERSION } from './workspace.mjs?v=0.5e';

const DATA_ROOT = new URL('../data/4ph9/0.2a/', import.meta.url);
const FILES = {
  structure: 'structure.json',
  mapping: 'residue-mapping.json',
  topology: 'ligand-topology.json',
  validation: 'validation.json',
};
const DEFAULT_STATE = Object.freeze({
  chain: 'A', view: 'overview', contactId: 'arg120',
  showPartner: false, showWater: false, showLabels: true,
});
const state = { ...DEFAULT_STATE };
const $ = (id) => document.getElementById(id);
const escape = (value) => String(value).replace(/[&<>"']/g, (character) => ({
  '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;',
}[character]));

let reference;
let viewer;
let sourceAtoms;
let controller;
let ready = false;
let integrityVerified = false;
let loadGeneration = 0;
let workspace;

const lessons = {
  overview: {
    title: 'Das Protein im Überblick',
    subtitle: 'S-Ibuprofen und Häm im räumlichen Proteinmodell erkennen.',
    content: '<p class="lesson-kicker">Orientieren</p><h2 class="lesson-question">Wo liegt das kleine Molekül?</h2><p>Das gefaltete Protein ist blaugrün dargestellt. S-Ibuprofen ist goldfarben hervorgehoben; seine Sauerstoffatome sind rot. Die violette Hämgruppe gehört als Cofaktor zum Enzym.</p><div class="callout"><strong>Dein Auftrag</strong><p>Drehe das Modell und suche das Ibuprofen. Öffne danach die Bindungstasche, um seine Umgebung genauer zu betrachten.</p></div>',
  },
  pocket: {
    title: 'Die Bindungstasche erkunden',
    subtitle: 'Das gebundene Molekül und seine unmittelbare Umgebung betrachten.',
    content: '<p class="lesson-kicker">Genauer hinsehen</p><h2 class="lesson-question">Was umgibt das Ibuprofen?</h2><p>Der vergrößerte Ausschnitt zeigt das Ibuprofen und Aminosäurereste in seiner Nähe. Die hervorgehobenen Reste Arg120 und Tyr355 sind als Kugeln und Stäbe dargestellt. Die räumliche Lage stammt weiterhin aus derselben experimentellen Struktur.</p><div class="callout"><strong>Dein Auftrag</strong><p>Finde die beiden roten Sauerstoffatome des Ibuprofens. Welche Atome des Proteins liegen in ihrer Nähe? Ein Klick auf ein Atom zeigt seine Bezeichnung.</p></div>',
  },
  contacts: {
    title: 'Abstände vergleichen',
    subtitle: 'Drei ausgewählte Atompaare in derselben Bindungslage messen.',
    content: '<p class="lesson-kicker">Beobachten und begründen</p><h2 class="lesson-question">Nah genug für eine Wechselwirkung?</h2><p>Jede Messung verbindet ein Proteinatom mit demselben ausgewählten Sauerstoffatom des Ibuprofens. Wähle ein Atompaar und vergleiche die Abstände.</p><div class="callout"><strong>Dein Auftrag</strong><p>Welche zwei Abstände sind ähnlich kurz? Begründe, warum ein kurzer Abstand eine mögliche Wechselwirkung stützen kann, aber noch keine Bindungsstärke angibt.</p></div><p class="measurement-note">1 Å = 0,1 nm. Die Linien zeigen geometrische Abstände. Sie sind keine zusätzlich nachgewiesenen chemischen Bindungen.</p>',
  },
};

function announce(text) {
  $('status-message').textContent = text;
}

function setEnabled(enabled) {
  document.querySelectorAll('[data-needs-data]').forEach((element) => {
    element.disabled = !enabled;
  });
  workspace?.refresh();
}

async function readJson(file, { signal, record } = {}) {
  const response = await fetch(new URL(file, DATA_ROOT), { signal, cache: 'no-cache' });
  if (!response.ok) throw new Error(`Die Datei ${file} konnte nicht geladen werden (HTTP ${response.status}).`);
  const buffer = await response.arrayBuffer();
  if (record) {
    if (buffer.byteLength !== record.bytes) throw new Error(`Die Dateigröße von ${file} stimmt nicht mit dem Referenzbestand überein.`);
    if (globalThis.crypto?.subtle) {
      const digest = await crypto.subtle.digest('SHA-256', buffer);
      const hash = Array.from(new Uint8Array(digest), (byte) => byte.toString(16).padStart(2, '0')).join('');
      if (hash !== record.sha256) throw new Error(`Die Prüfsumme von ${file} stimmt nicht mit dem Referenzbestand überein.`);
    }
  }
  try {
    return JSON.parse(new TextDecoder().decode(buffer));
  } catch {
    throw new Error(`Die Datei ${file} enthält keine lesbaren Referenzdaten.`);
  }
}

function validateReference(data) {
  if (data.manifest.dataset_id !== 'cox-reference-4ph9-0.2a'
    || data.structure.structure_id !== '4ph9'
    || data.topology.source_frame_id !== data.structure.source_frame.id
    || data.structure.source_frame.transform_applied !== null
    || data.structure.atoms.length !== data.manifest.atom_count) {
    throw new Error('Die Dateien gehören nicht zum erwarteten experimentellen Referenzbestand.');
  }
  const ids = new Set(data.structure.atoms.map((atom) => atom.id));
  if (ids.size !== data.structure.atoms.length) throw new Error('Atomkennungen sind nicht eindeutig.');
  for (const chain of ['A', 'B']) {
    const hotspots = getHotspots(data.mapping, chain);
    if (hotspots.length !== 7 || hotspots.some((hotspot) => !hotspot.mapping_unambiguous)) {
      throw new Error(`Die Restzuordnung für Untereinheit ${chain} ist nicht vollständig.`);
    }
    const measurements = getContactMeasurements(data.structure, data.mapping, data.topology, chain);
    if (measurements.length !== 3 || measurements.some((measurement) =>
      !ids.has(measurement.atomA.id) || !ids.has(measurement.atomB.id) || !Number.isFinite(measurement.distance))) {
      throw new Error(`Die Messpunkte für Untereinheit ${chain} sind nicht vollständig.`);
    }
  }
}

function measurements() {
  return getContactMeasurements(reference.structure, reference.mapping, reference.topology, state.chain);
}

function atomPairText(measurement) {
  return `${measurement.atomA.label_atom_id} (${measurement.historicalId}) · ${measurement.atomB.label_atom_id} (Ibuprofen)`;
}

function updateMeasurements() {
  const values = measurements();
  const selected = values.find((measurement) => measurement.id === state.contactId);
  $('measurements').hidden = state.view !== 'contacts';
  $('measurements').innerHTML = values.map((measurement) => `
    <button type="button" class="measurement-card" data-contact="${escape(measurement.id)}"
      aria-pressed="${state.view === 'contacts' && state.contactId === measurement.id}"
      aria-label="${escape(measurement.title)}, ${escape(formatDistance(measurement.distance))} Ångström, ${viewer ? 'im Modell zeigen' : 'Erläuterung anzeigen'}">
      <span class="measurement-heading">${escape(measurement.title)}</span>
      <strong class="measurement-value">${escape(formatDistance(measurement.distance))}<span> Å</span></strong>
      <span class="measurement-atoms">${escape(atomPairText(measurement))}</span>
      <span class="measurement-note">${measurement.kind === 'comparison' ? 'Abstand zum Vergleich' : 'Ausgewählter naher Kontakt'}</span>
    </button>`).join('') + `<p class="measurement-note selected-contact-description">${escape(selected.description)}</p>`;
  $('fallback-measurements').innerHTML = values.map((measurement) => `<tr>
    <th scope="row">${escape(measurement.historicalId)}</th>
    <td>${escape(atomPairText(measurement))}</td>
    <td>${escape(formatDistance(measurement.distance))} Å</td></tr>`).join('');
}

function updateInformation() {
  const { manifest, validation } = reference;
  const protein = manifest.species.common_name_de;
  const hashes = integrityVerified
    ? 'Die vier geladenen Datendateien wurden im Browser mit ihren SHA-256-Prüfsummen verglichen.'
    : 'Dateigrößen und Datenzuordnung wurden geprüft. Die SHA-256-Prüfung ist in diesem Browserkontext nicht verfügbar; die dokumentierten Prüfsummen stehen im Manifest.';
  $('source-summary').innerHTML = `<dl class="source-grid">
    <div><dt>Protein</dt><dd>COX-2 der ${escape(protein)} · ${escape(manifest.species.scientific_name)}</dd></div>
    <div><dt>Methode</dt><dd>Röntgenstrukturanalyse · ${escape(String(manifest.metrics.resolution_angstrom).replace('.', ','))} Å Auflösung</dd></div>
    <div><dt>Quelle</dt><dd>PDB 4PH9 · Eintragsversion ${escape(manifest.entry_version)}</dd></div>
    <div><dt>Datenbestand</dt><dd>V${escape(manifest.dataset_version)} · ${manifest.atom_count.toLocaleString('de-DE')} ursprüngliche Atomdatensätze</dd></div>
    <div><dt>Ansicht</dt><dd>COX-LAB V${APP_VERSION} · Untereinheit ${state.chain}</dd></div></dl>
    <p>${hashes}</p>
    <p>Die Koordinaten bleiben unverändert. Wasser ist optional sichtbar; Zucker sind in dieser Lernansicht ausgeblendet. Bei alternativen Atomlagen wird die erste Lage A angezeigt. Sämtliche ursprünglichen Datensätze bleiben gespeichert.</p>
    <p><a href="./data/4ph9/0.2a/manifest.json" target="_blank" rel="noopener">Manifest mit Quellen und Prüfsummen</a> · <a href="./data/4ph9/0.2a/ibuprofen-A601.sdf" download>SDF-Export A601 mit Originalkoordinaten</a></p>
    <p>Der SDF-Export verwendet die neutrale CCD-Wörterbuchform. Sie belegt keinen experimentellen Protonierungszustand.</p>`;
  $('numbering-table').innerHTML = getHotspots(reference.mapping, state.chain).map((hotspot) => `<tr>
    <th scope="row">${escape(hotspot.historical_id)}</th>
    <td>${escape(hotspot.residue_name)} ${escape(hotspot.auth_seq_id)} · ${state.chain}</td>
    <td>${hotspot.mouse_position}</td></tr>`).join('');
  const ibuprofen = validation.source_validation.instances.filter((instance) => instance.component_id === 'IBP');
  const findings = ibuprofen.map((instance) => {
    const count = Object.values(instance.geometry_annotation_counts).reduce((total, value) => total + value, 0);
    return `Ibuprofen ${instance.auth_asym_id}601: ${count} ${count === 1 ? 'Anmerkung' : 'Anmerkungen'}`;
  }).join('; ');
  $('validation-summary').innerHTML = `<p>Der originale wwPDB-Bericht enthält Geometrieanmerkungen (${escape(findings)}). Auch die Befunde der Hämgruppen bleiben erhalten. Diese Ansicht korrigiert die experimentelle Geometrie nicht.</p>
    <p>Die App hat keine eigene Elektronendichteauswertung durchgeführt. Mehrere Anmerkungen können denselben Kontakt betreffen. Eine bestandene Datenprüfung bedeutet, dass die Quelle korrekt übernommen wurde.</p>
    <p><a href="./data/4ph9/0.2a/validation.json" target="_blank" rel="noopener">Übernommene Validierungsbefunde</a> · <a href="./docs/V0.2b_MESSPUNKTE.md" target="_blank" rel="noopener">Zuordnung der Messpunkte</a></p>`;
}

function showSelection(selected) {
  const atom = typeof selected === 'string' ? sourceAtoms.get(selected)
    : sourceAtoms.get(selected?.id ?? selected?.properties?.coxAtomId);
  if (!atom) return;
  const hotspot = reference.mapping.hotspots.find((entry) => entry.atom_ids.includes(atom.id));
  const name = hotspot?.historical_id ?? atom.label_comp_id;
  const element = $('selection-detail');
  element.hidden = false;
  element.innerHTML = `<strong>${escape(name)} · ${escape(atom.label_atom_id)}</strong><p>Element ${escape(atom.element)} · Untereinheit ${escape(atom.auth_asym_id)} · Strukturrest ${escape(atom.auth_seq_id)}</p><p class="measurement-note">Originalatom ${escape(atom.id)}</p>`;
}

function clearSelection() {
  $('selection-detail').hidden = true;
  $('selection-detail').replaceChildren();
}

function fallback(message) {
  ready = Boolean(reference);
  $('load-state').hidden = true;
  $('error-state').hidden = false;
  $('error-message').textContent = message;
  $('data-fallback').hidden = !reference;
  if (reference) {
    $('load-state').hidden = true;
    updateMeasurements();
    ['reset-view', 'rotate-left', 'rotate-right', 'rotate-up', 'rotate-down', 'zoom-in', 'zoom-out', 'show-partner', 'show-water', 'show-labels'].forEach((id) => { $(id).disabled = true; });
  }
  announce(reference ? '3D-Ansicht nicht verfügbar. Die Referenzdaten und Abstände sind als Tabelle lesbar.' : 'Die Referenzdaten konnten nicht geladen werden.');
  workspace?.refresh();
}

function updateView({ announceChange = true, renderModel = true } = {}) {
  if (!reference) return;
  const lesson = lessons[state.view];
  $('view-title').textContent = lesson.title;
  $('view-description').textContent = `${lesson.subtitle} Untereinheit ${state.chain}.`;
  $('lesson-content').innerHTML = lesson.content;
  const next = {
    overview: ['Bindungstasche öffnen', 'Ibuprofen gefunden? Sieh dir jetzt seine unmittelbare Umgebung an.'],
    pocket: ['Kontakte messen', 'Die roten Sauerstoffatome liegen nahe bei bestimmten Proteinresten. Vergleiche jetzt zwei Abstände.'],
    contacts: ['', 'Du kennst die experimentelle Bindungslage. Prüfe nun, was die KI vorhersagt und wo ein Fehler auffällt.'],
  }[state.view];
  $('next-view').hidden = state.view === 'contacts';
  $('next-section').hidden = state.view !== 'contacts';
  $('next-view').textContent = next[0];
  $('next-view-hint').textContent = next[1];
  document.querySelectorAll('[data-view]').forEach((button) => {
    button.setAttribute('aria-pressed', String(button.dataset.view === state.view));
  });
  $('chain-select').value = state.chain;
  for (const [id, property] of [['show-partner', 'showPartner'], ['show-water', 'showWater'], ['show-labels', 'showLabels']]) {
    $(id).checked = state[property];
  }
  updateMeasurements();
  updateInformation();
  if (viewer) {
    try {
      if (renderModel) viewer.renderState({ ...state });
      const diagnostics = viewer.getDiagnostics();
      const count = diagnostics?.displayedAtomCount ?? diagnostics?.visibleAtomCount ?? diagnostics?.atomCount;
      $('atom-count').textContent = Number.isFinite(count)
        ? `${count.toLocaleString('de-DE')} Atome im ausgewählten Strukturmodell`
        : `Untereinheit ${state.chain}${state.showPartner ? ' mit Partner' : ''}`;
    } catch (error) {
      viewer.destroy();
      viewer = undefined;
      fallback(`Die 3D-Ansicht konnte nicht dargestellt werden. ${error.message}`);
      return;
    }
  }
  workspace?.refresh();
  if (announceChange) {
    const selected = measurements().find((measurement) => measurement.id === state.contactId);
    const message = state.view === 'contacts'
      ? `${selected.historicalId}: ${formatDistance(selected.distance)} Ångström. Untereinheit ${state.chain}.`
      : `${lesson.title}. Untereinheit ${state.chain}.`;
    announce(viewer ? message : `Datenansicht ohne 3D-Darstellung. ${message}`);
  }
}

function transition(patch) {
  if (!ready) return;
  Object.assign(state, patch);
  clearSelection();
  updateView();
}

async function load() {
  const generation = ++loadGeneration;
  controller?.abort();
  controller = new AbortController();
  const signal = controller.signal;
  ready = false;
  reference = undefined;
  viewer?.destroy();
  viewer = undefined;
  setEnabled(false);
  clearSelection();
  $('measurements').replaceChildren();
  $('fallback-measurements').replaceChildren();
  $('numbering-table').replaceChildren();
  $('source-summary').textContent = 'Die Referenzdaten werden geladen und geprüft.';
  $('validation-summary').textContent = 'Die Quellenbefunde werden geladen.';
  $('atom-count').textContent = '—';
  $('load-state').hidden = false;
  $('load-message').textContent = 'Experimentelle Referenzdaten werden geladen …';
  $('error-state').hidden = true;
  $('data-fallback').hidden = true;
  announce('Experimentelle Referenzdaten werden geladen.');
  try {
    const manifest = await readJson('manifest.json', { signal });
    const records = new Map(manifest.generated_files.map((record) => [record.file, record]));
    const entries = await Promise.all(Object.entries(FILES).map(async ([key, file]) => {
      const record = records.get(file);
      if (!record) throw new Error(`Das Manifest enthält keinen Eintrag für ${file}.`);
      return [key, await readJson(file, { signal, record })];
    }));
    if (generation !== loadGeneration) return;
    const candidate = { manifest, ...Object.fromEntries(entries) };
    validateReference(candidate);
    reference = candidate;
    sourceAtoms = new Map(reference.structure.atoms.map((atom) => [atom.id, atom]));
    integrityVerified = Boolean(globalThis.crypto?.subtle);
    ready = true;
    setEnabled(true);
    updateView({ announceChange: false });
    try {
      viewer = createMolecularViewer($('molecular-viewer'), {
        onAtomSelected: showSelection,
        onError: (error) => {
          viewer?.destroy();
          viewer = undefined;
          fallback(error?.message ?? 'Die 3D-Ansicht ist nicht verfügbar. Die Referenzdaten bleiben als Tabelle lesbar.');
        },
      });
      viewer.setReference(reference);
      updateView();
      if (!viewer) return;
      $('load-state').hidden = true;
      $('error-state').hidden = true;
      announce(`Experimentelle Referenz geladen. Maus-COX-2 mit S-Ibuprofen, Untereinheit ${state.chain}.`);
    } catch (error) {
      viewer?.destroy();
      viewer = undefined;
      console.error('COX-LAB: Die 3D-Initialisierung ist fehlgeschlagen.', error.cause?.stack ?? error.cause ?? error.stack ?? error.message);
      fallback(error.message);
    }
  } catch (error) {
    if (error.name === 'AbortError' || generation !== loadGeneration) return;
    setEnabled(false);
    const suffix = location.protocol === 'file:'
      ? ' Bitte öffne die App über einen lokalen Webserver oder die veröffentlichte Website.' : '';
    fallback(`${error.message}${suffix}`);
  }
}

document.querySelectorAll('[data-view]').forEach((button) => {
  button.addEventListener('click', () => transition({ view: button.dataset.view }));
});
$('start-research').addEventListener('click', () => {
  transition({ ...DEFAULT_STATE });
  document.querySelector('.laboratory').scrollIntoView({ behavior: 'instant', block: 'start' });
  $('view-title').focus({ preventScroll: true });
});
$('next-view').addEventListener('click', () => {
  transition({ view: state.view === 'overview' ? 'pocket' : 'contacts', contactId: 'arg120' });
  $('view-title').focus({ preventScroll: true });
});
$('chain-select').addEventListener('change', (event) => transition({ chain: event.target.value }));
for (const [id, property] of [['show-partner', 'showPartner'], ['show-water', 'showWater'], ['show-labels', 'showLabels']]) {
  $(id).addEventListener('change', (event) => transition({ [property]: event.target.checked }));
}
$('measurements').addEventListener('click', (event) => {
  const button = event.target.closest('button[data-contact]');
  if (button && !button.disabled) transition({ view: 'contacts', contactId: button.dataset.contact });
});
$('reset-view').addEventListener('click', () => {
  viewer?.resetView();
  clearSelection();
  announce('Ausgangsblick der aktuellen Auswahl wiederhergestellt.');
});
for (const direction of ['left', 'right', 'up', 'down']) {
  $(`rotate-${direction}`).addEventListener('click', () => viewer?.rotate(direction));
}
$('zoom-in').addEventListener('click', () => viewer?.zoom(1.2));
$('zoom-out').addEventListener('click', () => viewer?.zoom(1 / 1.2));
$('retry-load').addEventListener('click', load);
$('info-open').addEventListener('click', () => $('info-dialog').showModal());
$('info-close').addEventListener('click', () => $('info-dialog').close());
$('info-dialog').addEventListener('click', (event) => {
  if (event.target === $('info-dialog')) {
    const bounds = event.target.getBoundingClientRect();
    if (event.clientX < bounds.left || event.clientX > bounds.right || event.clientY < bounds.top || event.clientY > bounds.bottom) event.target.close();
  }
});
if (typeof ResizeObserver !== 'undefined') {
  new ResizeObserver(() => viewer?.resize()).observe($('molecular-viewer'));
} else {
  window.addEventListener('resize', () => viewer?.resize());
}
window.addEventListener('pagehide', () => { controller?.abort(); viewer?.destroy(); });

workspace = createWorkspace({
  getReference: () => reference,
  getState: () => ({ ...state }),
  getViewer: () => viewer,
  transition,
  announce,
  applySnapshot(snapshot) {
    if (!viewer) throw new Error('Die 3D-Ansicht ist nicht verfügbar.');
    const activeViewer = viewer;
    const previous = activeViewer.getViewSnapshot();
    try {
      activeViewer.restoreViewSnapshot(snapshot);
      Object.assign(state, snapshot.state);
      clearSelection();
      updateView({ renderModel: false });
    } catch (error) {
      Object.assign(state, previous.state);
      if (viewer === activeViewer) {
        try {
          activeViewer.restoreViewSnapshot(previous);
          updateView({ renderModel: false, announceChange: false });
        } catch {
          activeViewer.destroy();
          viewer = undefined;
          fallback('Die Ansicht konnte nicht wiederhergestellt werden. Bitte die Referenz erneut laden.');
        }
      }
      throw error;
    }
  },
});

load();
