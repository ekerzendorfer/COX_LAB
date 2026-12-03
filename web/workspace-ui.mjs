import { ARTICLE_QUESTION, RESEARCH_STEPS, EVIDENCE } from './research-content.mjs';
import {
  APP_VERSION, STORAGE_KEY, FIGURE_SIZE, emptyNotebook, parseNotebook, captureChain, measurementRows,
  notebookMarkdown, makeViewFile, parseViewFile,
} from './workspace.mjs?v=0.4e.1';
import { formatDistance } from './reference.mjs';

const $ = (id) => document.getElementById(id);
const FILE_VERSION = APP_VERSION.replaceAll('.', '');
const escape = (value) => String(value).replace(/[&<>"']/g, (character) => ({
  '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;',
}[character]));

function download(content, filename, type) {
  const url = typeof content === 'string' && content.startsWith('data:image/png;')
    ? content : URL.createObjectURL(new Blob([content], { type }));
  const anchor = document.createElement('a');
  anchor.href = url;
  anchor.download = filename;
  document.body.append(anchor);
  anchor.click();
  anchor.remove();
  if (url.startsWith('blob:')) setTimeout(() => URL.revokeObjectURL(url), 30000);
}

const PRESETS = {
  pocket: { chain: 'A', view: 'pocket', contactId: 'arg120', showPartner: false, showWater: false, showLabels: true },
  contact: { chain: 'A', view: 'contacts', contactId: 'arg120', showPartner: false, showWater: false, showLabels: true },
  overview: { chain: 'A', view: 'overview', contactId: 'arg120', showPartner: true, showWater: false, showLabels: true },
};

export function createWorkspace({ getReference, getState, getViewer, transition, applySnapshot, announce }) {
  let notebook = emptyNotebook();
  let storage;
  let storageWritable = true;
  let storageMessage = 'Notizen werden auf diesem Gerät im Browser gespeichert.';
  let preview = null;
  let busy = false;
  try {
    storage = globalThis.localStorage;
    const saved = storage.getItem(STORAGE_KEY);
    if (saved) notebook = parseNotebook(saved);
  } catch {
    storageWritable = false;
    storageMessage = 'Vorhandene Notizen konnten nicht gelesen werden oder der Browserspeicher ist gesperrt. '
      + 'Neue Einträge bleiben in dieser Sitzung; bitte das Protokoll herunterladen.';
  }

  function saveNotebook() {
    notebook.updatedAt = new Date().toISOString();
    if (storageWritable) {
      try {
        storage.setItem(STORAGE_KEY, JSON.stringify(notebook));
        storageMessage = 'Auf diesem Gerät im Browser gespeichert. Für eine dauerhafte Sicherung das Protokoll herunterladen.';
      } catch {
        storageWritable = false;
        storageMessage = 'Der Browserspeicher ist nicht verfügbar. Deine Einträge bleiben in dieser Sitzung; bitte das Protokoll herunterladen.';
      }
    }
    $('research-storage-status').textContent = storageMessage;
    updateProgress();
  }

  function currentStep() {
    return RESEARCH_STEPS.find((step) => step.id === notebook.activeStep);
  }

  function updateProgress() {
    const count = RESEARCH_STEPS.filter((step) => notebook.notes[step.id].trim()).length;
    $('research-progress').textContent = count + ' von ' + RESEARCH_STEPS.length + ' Stationen mit eigener Notiz. Keine automatische Bewertung.';
  }

  function renderCaptured() {
    const reference = getReference();
    if (!notebook.captures.length) {
      $('research-measurements').innerHTML = '<p class="field-hint">Mit „Messwerte übernehmen“ kannst du die drei Werte der aktuell gewählten Untereinheit festhalten.</p>';
      return;
    }
    if (!reference) {
      $('research-measurements').textContent = 'Übernommene Untereinheiten: '
        + notebook.captures.map((capture) => capture.chain).join(', ') + '. Die Messwerte erscheinen nach dem Laden der Referenz.';
      return;
    }
    $('research-measurements').innerHTML = '<h3>Übernommene Messwerte</h3><div class="table-scroll"><table>'
      + '<thead><tr><th scope="col">Untereinheit</th><th scope="col">Proteinrest · Atom</th>'
      + '<th scope="col">Ibuprofen-Atom</th><th scope="col">Abstand / Å</th></tr></thead><tbody>'
      + notebook.captures.flatMap((capture) => measurementRows(reference, capture.chain).map((row) =>
        '<tr><th scope="row">' + capture.chain + '</th><td>' + escape(row.residue + ' · ' + row.protein_atom)
        + '</td><td>' + escape(row.ligand_atom) + '</td><td>' + formatDistance(row.distance_angstrom) + '</td></tr>')).join('')
      + '</tbody></table></div><p class="field-hint">Aus den unveränderten Referenzkoordinaten. '
      + 'Die Messwerte bleiben beim Wechsel der Modellansicht im Protokoll erhalten.</p>';
  }

  function renderStation() {
    const step = currentStep();
    const index = RESEARCH_STEPS.indexOf(step);
    $('research-steps').innerHTML = RESEARCH_STEPS.map((entry) =>
      '<button type="button" data-research-step="' + entry.id + '"'
      + (entry.id === step.id ? ' aria-current="step"' : '') + '>' + escape(entry.title) + '</button>').join('');
    $('research-title').textContent = step.title;
    $('research-prompt').textContent = step.prompt;
    $('research-guide-station').href = './docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.html#station-' + (index + 1);
    $('research-guide-station').setAttribute('aria-label', 'Hilfen zu ' + step.title + ' im Skriptum öffnen (neuer Tab)');
    $('research-note-label').textContent = 'Deine Notiz: ' + step.title;
    $('research-note').value = notebook.notes[step.id];
    $('research-note').placeholder = step.placeholder;
    $('research-prev').disabled = index === 0;
    $('research-next').disabled = index === RESEARCH_STEPS.length - 1;
    $('research-evidence').hidden = step.id !== 'crosscheck';
    $('research-evidence').innerHTML = step.id === 'crosscheck'
      ? EVIDENCE.map((item) => '<section><h4>' + escape(item.title) + '</h4><p>' + escape(item.text) + '</p><p>'
        + item.sources.map((source) => '<a href="' + escape(source.url)
          + '" target="_blank" rel="noopener">' + escape(source.label) + '</a>').join(' · ') + '</p></section>').join('')
      : '';
    $('research-storage-status').textContent = storageMessage;
    updateProgress();
    renderCaptured();
  }

  function selectStep(id) {
    if (!RESEARCH_STEPS.some((step) => step.id === id)) return;
    notebook.activeStep = id;
    saveNotebook();
    renderStation();
    $('research-note').focus({ preventScroll: true });
  }

  function openResearch() {
    $('research-panel').hidden = false;
    $('research-open').setAttribute('aria-expanded', 'true');
    $('research-heading').focus({ preventScroll: true });
    $('research-panel').scrollIntoView({ behavior: 'instant', block: 'start' });
  }

  function clearPreview() {
    preview = null;
    $('figure-preview').hidden = true;
    $('figure-preview').removeAttribute('src');
    $('figure-download-png').disabled = true;
  }

  function currentViewFile() {
    if (preview) return preview.record;
    const viewer = getViewer();
    if (!viewer) throw new Error('Eine funktionierende 3D-Ansicht ist für das Speichern einer Kamera erforderlich.');
    return makeViewFile(getReference(), viewer.getViewSnapshot());
  }

  function describeFigure() {
    const reference = getReference(), viewer = getViewer();
    if (!reference || !viewer) {
      $('figure-summary').textContent = 'Die interaktive Abbildungsansicht benötigt eine verfügbare 3D-Darstellung.';
      $('figure-caption').value = '';
      return;
    }
    try {
      const record = currentViewFile();
      const state = record.snapshot.state;
      const names = { arg120: 'Arg120', tyr355: 'Tyr355', ser530: 'Ser530' };
      const labels = { overview: 'Proteinübersicht', pocket: 'Bindungstasche', contacts: 'Kontakt ' + names[state.contactId] };
      $('figure-summary').textContent = 'Untereinheit ' + state.chain + ' · ' + labels[state.view]
        + ' · ' + (state.showLabels ? 'mit Beschriftungen' : 'ohne Beschriftungen')
        + (preview ? ' · Ansicht der erzeugten Vorschau' : ' · aktuelle Kamera');
      $('figure-caption').value = record.caption;
    } catch (error) {
      $('figure-status').textContent = error.message;
    }
  }

  function refresh() {
    const dataReady = Boolean(getReference()), graphicReady = Boolean(getViewer()) && dataReady;
    $('research-show-view').disabled = !dataReady;
    $('research-capture').disabled = !dataReady;
    $('figure-open').disabled = !dataReady || busy;
    for (const id of ['figure-preset-pocket', 'figure-preset-contact', 'figure-preset-overview',
      'figure-generate', 'figure-download-view', 'figure-download-caption', 'figure-import']) {
      $(id).disabled = !graphicReady || busy;
    }
    $('figure-download-png').disabled = !preview || busy;
    if (!graphicReady) {
      clearPreview();
      $('figure-status').textContent = dataReady
        ? 'Ohne verfügbare 3D-Darstellung lässt sich hier kein Viewer-Bild exportieren. Das Forschungsprotokoll und die vorbereitete Artikelabbildung bleiben verfügbar.'
        : 'Die Referenz wird geladen.';
    }
    renderCaptured();
    if ($('figure-dialog').open) describeFigure();
  }

  function figureFilename(extension, record = currentViewFile()) {
    const state = record.snapshot.state;
    return 'COX_LAB_V' + FILE_VERSION + '_4PH9_' + state.chain + '_' + state.view
      + (state.view === 'contacts' ? '_' + state.contactId : '') + '.' + extension;
  }

  $('research-open').addEventListener('click', openResearch);
  $('research-close').addEventListener('click', () => {
    $('research-panel').hidden = true;
    $('research-open').setAttribute('aria-expanded', 'false');
    $('research-open').focus();
  });
  $('research-steps').addEventListener('click', (event) => {
    const button = event.target.closest('button[data-research-step]');
    if (button) selectStep(button.dataset.researchStep);
  });
  $('research-prev').addEventListener('click', () => selectStep(RESEARCH_STEPS[RESEARCH_STEPS.indexOf(currentStep()) - 1]?.id));
  $('research-next').addEventListener('click', () => selectStep(RESEARCH_STEPS[RESEARCH_STEPS.indexOf(currentStep()) + 1]?.id));
  $('research-note').addEventListener('input', (event) => {
    notebook.notes[notebook.activeStep] = event.target.value.slice(0, 10000);
    saveNotebook();
  });
  $('research-show-view').addEventListener('click', () => {
    const step = currentStep();
    transition({ view: step.view || 'overview', ...(step.contactId ? { contactId: step.contactId } : {}) });
    document.querySelector('.viewer-card').scrollIntoView({ behavior: 'instant', block: 'start' });
    const button = document.querySelector('[data-view="' + (step.view || 'overview') + '"]');
    button?.focus({ preventScroll: true });
  });
  $('research-capture').addEventListener('click', () => {
    const chain = getState().chain;
    notebook = captureChain(notebook, chain);
    saveNotebook();
    renderCaptured();
    announce('Die drei Messwerte von Untereinheit ' + chain + ' wurden ins Forschungsprotokoll übernommen.');
  });
  $('research-download').addEventListener('click', () => {
    download(notebookMarkdown(notebook, getReference()), 'COX_LAB_V' + FILE_VERSION + '_Forschungsprotokoll.md', 'text/markdown;charset=utf-8');
    $('research-storage-status').textContent = 'Das Protokoll wurde zum Herunterladen bereitgestellt. Die Notizen bleiben im Browser erhalten.';
  });
  $('research-clear').addEventListener('click', () => {
    if (!globalThis.confirm('Alle eigenen Notizen und übernommenen Messwerte auf diesem Gerät leeren? Bereits heruntergeladene Dateien bleiben erhalten.')) return;
    notebook = emptyNotebook();
    try { storage = globalThis.localStorage; storageWritable = true; }
    catch { storageWritable = false; }
    saveNotebook();
    renderStation();
    $('research-note').focus();
  });

  $('figure-open').addEventListener('click', () => {
    clearPreview();
    $('figure-status').textContent = 'Wähle eine feste Ansicht oder verwende die aktuelle Perspektive. Die Vorschau wird aus dem tatsächlichen 3D-Modell erzeugt.';
    refresh();
    describeFigure();
    $('figure-dialog').showModal();
  });
  $('figure-close').addEventListener('click', () => $('figure-dialog').close());
  $('figure-dialog').addEventListener('click', (event) => {
    if (event.target !== $('figure-dialog')) return;
    const bounds = event.target.getBoundingClientRect();
    if (event.clientX < bounds.left || event.clientX > bounds.right
      || event.clientY < bounds.top || event.clientY > bounds.bottom) event.target.close();
  });
  for (const [id, preset] of Object.entries(PRESETS)) {
    $('figure-preset-' + id).addEventListener('click', () => {
      clearPreview();
      transition({ ...preset });
      getViewer()?.resetView();
      describeFigure();
      $('figure-status').textContent = 'Die feste Ansicht ist eingestellt. Erstelle eine Vorschau, um den Bildausschnitt zu prüfen.';
    });
  }
  $('figure-generate').addEventListener('click', async () => {
    clearPreview();
    busy = true;
    refresh();
    $('figure-status').textContent = 'Abbildung mit 2400 × 1800 Pixeln erzeugen …';
    try {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      const viewer = getViewer();
      if (!viewer) throw new Error('Die 3D-Ansicht ist nicht verfügbar.');
      const snapshot = viewer.getViewSnapshot();
      const record = makeViewFile(getReference(), snapshot);
      const image = await viewer.exportImage({ ...FIGURE_SIZE, sourceViewport: snapshot.viewport });
      if (typeof image !== 'string' || !image.startsWith('data:image/png;base64,')) {
        throw new Error('Der Renderer hat kein PNG-Bild geliefert.');
      }
      preview = { record, image };
      $('figure-preview').src = image;
      $('figure-preview').hidden = false;
      $('figure-preview').alt = 'Exportvorschau: ' + record.caption.split('\n')[0];
      $('figure-status').textContent = 'Vorschau erstellt. PNG, Legende und Ansichtsdatei gehören zu genau diesem Bildausschnitt. Bitte Bild und Beschriftungen vor der Verwendung prüfen.';
      describeFigure();
    } catch (error) {
      clearPreview();
      $('figure-status').textContent = 'Die Abbildung konnte nicht erzeugt werden. ' + error.message;
    } finally {
      busy = false;
      refresh();
    }
  });
  $('figure-download-png').addEventListener('click', () => {
    if (preview) download(preview.image, figureFilename('png', preview.record), 'image/png');
  });
  $('figure-download-view').addEventListener('click', () => {
    try {
      const record = currentViewFile();
      download(JSON.stringify(record, null, 2) + '\n', figureFilename('json', record), 'application/json');
      $('figure-status').textContent = 'Ansichtsdatei mit Kamera, Auswahl und Referenzprüfsummen zum Herunterladen bereitgestellt.';
    } catch (error) { $('figure-status').textContent = error.message; }
  });
  $('figure-download-caption').addEventListener('click', () => {
    try {
      const record = currentViewFile();
      download(record.caption + '\n', figureFilename('txt', record), 'text/plain;charset=utf-8');
      $('figure-status').textContent = 'Die passende Bildlegende wurde zum Herunterladen bereitgestellt.';
    } catch (error) { $('figure-status').textContent = error.message; }
  });
  $('figure-import').addEventListener('change', async (event) => {
    const file = event.target.files?.[0];
    event.target.value = '';
    if (!file) return;
    try {
      if (file.size > 250000) throw new Error('Die Ansichtsdatei darf höchstens 250 kB groß sein.');
      const record = parseViewFile(await file.text(), getReference());
      applySnapshot(record.snapshot);
      clearPreview();
      describeFigure();
      $('figure-status').textContent = 'Gespeicherte Auswahl und Kamera wiederhergestellt. Die Datenprüfsummen stimmen überein; erzeuge jetzt die Vorschau.';
    } catch (error) {
      $('figure-status').textContent = 'Die Ansicht wurde nicht geladen. ' + error.message;
    }
  });

  const question = document.querySelector('.research-action-question');
  if (question) question.textContent = ARTICLE_QUESTION;
  renderStation();
  refresh();
  return { refresh };
}
