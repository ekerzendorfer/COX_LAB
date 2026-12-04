/** Keep learners' accepted notes when the UI version changes. */
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import vm from 'node:vm';
import { COMPARISON_VERSION } from '../web/comparison-data.mjs';
import { MATRIX_VERSION } from '../web/matrix-data.mjs';

for (const [page, versionName, currentVersion] of [
  ['comparison', 'COMPARISON_VERSION', COMPARISON_VERSION],
  ['matrix', 'MATRIX_VERSION', MATRIX_VERSION],
]) {
  for (const previousVersion of ['0.5c', '0.5d']) {
  test(`${page}: restore a V${previousVersion} note before saving an edited current-version note`, () => {
    const source = readFileSync(new URL(`../web/${page}-app.mjs`, import.meta.url), 'utf8');
    // Execute the real browser storage routines, including their compatibility
    // check. No copied whitelist or replacement implementation is used here.
    const start = source.indexOf('function restoreNote() {');
    const end = source.indexOf('function downloadBlob(', start);
    assert.ok(start >= 0 && end > start, 'The note storage routines remain identifiable.');
    const routines = source.slice(start, end);
    const noteKey = 'accepted-note-fixture';
    const previousNote = 'S-Ibuprofen bleibt S.\nEin kurzer Abstand belegt keine Hemmstärke.';
    let stored = JSON.stringify({ version: previousVersion, note: previousNote });
    let writes = 0;
    const elements = new Map([
      [`${page}-note`, { value: '' }],
      [`${page}-note-status`, { textContent: '' }],
    ]);
    const context = vm.createContext({
      [versionName]: currentVersion,
      NOTE_KEY: noteKey,
      $: (id) => {
        assert.ok(elements.has(id), `Unexpected note UI element: ${id}`);
        return elements.get(id);
      },
      localStorage: {
        getItem(key) { assert.equal(key, noteKey); return stored; },
        setItem(key, value) { assert.equal(key, noteKey); stored = value; writes++; },
      },
    });
    new vm.Script(routines, { filename: `${page}-app-note-routines.mjs` }).runInContext(context);
    new vm.Script('restoreNote();').runInContext(context);
    assert.equal(elements.get(`${page}-note`).value, previousNote,
      'The previous accepted version must appear in the textarea before editing.');
    assert.equal(writes, 0, 'Restoring a note must not rewrite or discard stored work.');

    const editedNote = previousNote + '\nDie beiden KI-Läufe unterscheiden sich in der Geometrie.';
    elements.get(`${page}-note`).value = editedNote;
    new vm.Script('saveNote();').runInContext(context);
    assert.deepEqual(JSON.parse(stored), { version: currentVersion, note: editedNote });
    assert.equal(writes, 1);
  });
  }
}
