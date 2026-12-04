/** Fixed coordinates, distinct sources; no docking, animation or ligand refit. */
import { makeLigandSpecs } from './viewer.mjs';
import { comparisonProteinSpecs } from './comparison-viewer.mjs?v=0.5d';
import { DEFAULT_METHODS_STATE, METHOD_COLORS, checkedMethodsState,
  methodDataset, methodLigand, methodContact } from './methods-data.mjs?v=0.5d';
import { formatDistance } from './reference.mjs';

const COLORS = Object.freeze({ background: '#101b2a', protein: '#8cabb7',
  oxygen: '#ef6d78', nitrogen: '#78a8ef', heme: '#bd8fc5', iron: '#e6a064', measure: '#ffe19c' });
const point = (atom) => ({ x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2] });
const centroid = (atoms) => point({ xyz: [0, 1, 2].map((axis) => atoms.reduce((sum, atom) => sum + atom.xyz[axis], 0) / atoms.length) });
const byIds = (ids) => { const selected = new Set(ids); return { predicate: (atom) => selected.has(atom.properties?.coxAtomId) }; };
const colors = (carbon) => (atom) => ({ C: carbon, O: COLORS.oxygen, N: COLORS.nitrogen,
  S: '#e5cf72', Fe: COLORS.iron, H: '#dce5ed' }[atom.elem] || '#b6c4cf');
const copySpecs = (specs) => specs.map((atom) => ({ ...atom, properties: { ...atom.properties },
  bonds: [...atom.bonds], bondOrder: [...atom.bondOrder], bondStyles: atom.bondStyles.map((style) => ({ ...style })) }));

export function createMethodsViewer(element, { onAtomSelected, onError } = {}) {
  const mol = globalThis.$3Dmol;
  if (!element || !mol?.createViewerGrid || !mol?.Parsers?.pdb) throw new Error('Die lokale 3D-Bibliothek ist nicht verfügbar.');
  const existing = new Set(element.querySelectorAll('canvas'));
  let viewer;
  try {
    viewer = mol.createViewerGrid(element, { rows: 1, cols: 1, control_all: false }, {
      backgroundColor: COLORS.background, antialias: true, upscale: false,
      cartoonQuality: 6, orthographic: true, disableFog: true,
    })?.[0]?.[0];
    if (!viewer) throw new Error('Leere 3D-Ansicht.');
  } catch (cause) {
    for (const canvas of element.querySelectorAll('canvas')) if (!existing.has(canvas)) canvas.remove();
    throw new Error('Für die 3D-Ansicht wird WebGL benötigt. Die Messwerte und Befunde bleiben unten vollständig lesbar.', { cause });
  }
  let data, state, models = [], modelKey = '', destroyed = false, contextLost = false, currentMeasurement = null;
  const cache = new Map(), cameraDefaults = new Map(), pockets = new Map();
  const canvas = element.querySelector('canvas');
  const handleContextLost = (event) => {
    event.preventDefault(); contextLost = true;
    onError?.(new Error('Die WebGL-Verbindung wurde unterbrochen. Die Messwerte und Befunde bleiben lesbar.'));
  };
  canvas?.addEventListener('webglcontextlost', handleContextLost);
  const requireReady = () => { if (!data || destroyed || contextLost) throw new Error('Die Vergleichsansicht ist nicht bereit.'); };

  function verifyCoordinates() {
    let count = 0;
    for (const entry of models) {
      const source = methodDataset(data, entry.datasetId);
      for (const atom of entry.model.selectedAtoms({})) {
        count++;
        const raw = source.byId.get(atom.properties?.coxAtomId);
        if (!raw || atom.properties.coxDatasetId !== source.id
          || [atom.x, atom.y, atom.z].some((value, axis) => value !== raw.xyz[axis])) {
          throw new Error('Eine Quellidentität oder Darstellungskoordinate wurde verändert.');
        }
      }
    }
    const active = methodDataset(data, state.datasetId);
    const expected = active.structure.atoms.length + (state.overlay && active.id !== 'experiment' ? 15 : 0);
    if (count !== expected) throw new Error('Eine Molekülkomponente der Darstellung fehlt.');
  }

  function addComponent(dataset, component, overlay = false) {
    const instance = methodLigand(dataset, component);
    const specs = makeLigandSpecs(instance.atoms.map((atom) => dataset.byId.get(atom.id)), instance);
    for (const atom of specs) Object.assign(atom.properties, { coxDatasetId: dataset.id, coxOverlay: overlay });
    const model = viewer.addModel(); model.addAtoms(specs);
    models.push({ model, kind: component, instance, datasetId: dataset.id, overlay });
  }

  function rebuild() {
    viewer.removeAllModels(); models = [];
    const active = methodDataset(data, state.datasetId), protein = viewer.addModel();
    protein.addAtoms(copySpecs(cache.get(active.id)));
    models.push({ model: protein, kind: 'protein', datasetId: active.id, overlay: false });
    addComponent(active, 'IBP'); addComponent(active, 'HEM');
    if (state.overlay && active.id !== 'experiment') addComponent(methodDataset(data, 'experiment'), 'IBP', true);
    viewer.setClickable({}, true, (atom) => {
      const dataset = methodDataset(data, atom.properties.coxDatasetId);
      const raw = dataset.byId.get(atom.properties.coxAtomId);
      if (raw) onAtomSelected?.(raw, dataset.id, atom.properties.coxOverlay === true);
    });
    verifyCoordinates();
  }

  function addLabel(text, position, offset = { x: 12, y: -15 }, emphasis = false, color = '#eff7ff') {
    viewer.addLabel(text, { position, screenOffset: offset, font: 'sans-serif',
      fontSize: emphasis ? 16 : 14, bold: emphasis, fontColor: color,
      backgroundColor: COLORS.background, backgroundOpacity: .92, borderThickness: 0,
      padding: 5, inFront: true, alignment: 'centerLeft' }, undefined, true);
  }

  function pocketAtoms(dataset) {
    if (!pockets.has(dataset.id)) {
      const ligand = methodLigand(dataset).atoms, protein = dataset.structure.atoms.filter((atom) => atom.group === 'ATOM');
      const residues = new Set(protein.filter((atom) => ligand.some((other) =>
        atom.xyz.reduce((sum, value, axis) => sum + (value - other.xyz[axis]) ** 2, 0) <= 36)).map((atom) => atom.label_seq_id));
      pockets.set(dataset.id, protein.filter((atom) => residues.has(atom.label_seq_id)));
    }
    return pockets.get(dataset.id);
  }

  function style() {
    viewer.removeAllLabels(); viewer.removeAllShapes(); currentMeasurement = null;
    const active = methodDataset(data, state.datasetId), overview = state.focus === 'overview', moleculeOnly = state.focus === 'molecule';
    const anchors = active.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id));
    for (const entry of models) {
      entry.model.setStyle({}, {});
      if (entry.kind === 'protein' && !moleculeOnly) {
        entry.model.setStyle({}, { cartoon: { color: COLORS.protein, opacity: overview ? .62 : state.dimProtein ? .06 : .55 } });
        if (!overview) {
          entry.model.setStyle(byIds(pocketAtoms(active).map((atom) => atom.id)), { line: { color: state.dimProtein ? '#3d5364' : '#688393', linewidth: 1 } }, true);
          for (const hotspot of anchors) entry.model.setStyle(byIds(hotspot.atom_ids), {
            stick: { radius: .12, colorfunc: colors(COLORS.protein) }, sphere: { scale: .17, colorfunc: colors(COLORS.protein) },
          }, true);
        }
      } else if (entry.kind === 'IBP') {
        entry.model.setStyle({}, entry.overlay ? { stick: { radius: .065, color: METHOD_COLORS.experiment, opacity: .8 } } : {
          stick: { radius: .17, colorfunc: colors(METHOD_COLORS[active.id]) },
          sphere: { scale: .25, colorfunc: colors(METHOD_COLORS[active.id]) },
        });
        if (!entry.overlay && moleculeOnly) entry.model.setStyle(byIds([active.chirality.center_atom_id]), { sphere: { radius: .4, color: '#f1f5fb' } }, true);
      } else if (entry.kind === 'HEM' && overview) {
        entry.model.setStyle({}, { stick: { radius: .1, colorfunc: colors(COLORS.heme) }, sphere: { scale: .14, colorfunc: colors(COLORS.heme) } });
        entry.model.setStyle({ elem: 'Fe' }, { sphere: { radius: .45, color: COLORS.iron } }, true);
        for (const bond of entry.instance.bonds.filter((item) => item.kind === 'metal_coordination' || item.metal_coordination)) {
          viewer.addLine({ start: point(active.byId.get(bond.a)), end: point(active.byId.get(bond.b)), color: COLORS.heme, dashed: true, linewidth: 1 });
        }
      }
    }
    if (state.focus === 'pocket' && state.contactId) {
      currentMeasurement = methodContact(active, state.contactId);
      const { atomA, atomB, distance, historical_id } = currentMeasurement;
      for (const entry of models.filter((item) => !item.overlay)) entry.model.setStyle(byIds([atomA.id, atomB.id]), {
        sphere: { radius: .32, colorfunc: colors(METHOD_COLORS[active.id]) },
      }, true);
      viewer.addCylinder({ start: point(atomA), end: point(atomB), radius: .045, color: COLORS.measure,
        dashed: true, dashLength: .13, gapLength: .12, fromCap: true, toCap: true });
      if (state.showLabels) {
        addLabel(historical_id + ' · ' + atomA.label_atom_id, point(atomA), { x: 14, y: -21 });
        addLabel('Ibuprofen · ' + atomB.label_atom_id, point(atomB), { x: 14, y: 23 });
        addLabel(formatDistance(distance) + ' Å', centroid([atomA, atomB]), { x: 0, y: -38 }, true, COLORS.measure);
        const other = methodContact(active, state.contactId === 'arg120' ? 'tyr355' : 'arg120');
        addLabel(other.historical_id, point(other.atomA), other.id === 'arg120' ? { x: -84, y: -25 } : { x: 14, y: 34 });
      }
    } else if (state.showLabels) {
      if (moleculeOnly) addLabel('C* · S', point(active.byId.get(active.chirality.center_atom_id)), { x: -18, y: -44 }, true);
      else addLabel('S-Ibuprofen', centroid(methodLigand(active).atoms), { x: 18, y: -22 }, true, METHOD_COLORS[active.id]);
      if (overview) addLabel('Häm', centroid(methodLigand(active, 'HEM').atoms), { x: 12, y: 14 });
      else if (!moleculeOnly) {
        for (const [index, contact] of active.contacts.entries()) addLabel(contact.historical_id,
          point(active.byId.get(contact.protein_atom_id)), index ? { x: 14, y: 34 } : { x: -84, y: -25 });
      }
    }
  }

  function makeCameraDefaults() {
    for (const focus of ['overview', 'pocket', 'molecule']) {
      const coordinates = data.datasets.flatMap((dataset) => {
        if (focus === 'overview') return dataset.structure.atoms.filter((atom) => atom.group === 'ATOM' && atom.label_atom_id === 'CA').map((atom) => atom.xyz);
        const atoms = [...methodLigand(dataset).atoms];
        if (focus === 'pocket') atoms.push(...dataset.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))
          .flatMap((row) => row.atom_ids.map((id) => dataset.byId.get(id))));
        return atoms.map((atom) => atom.xyz);
      });
      const bounds = [0, 1, 2].map((axis) => [Math.min(...coordinates.map((xyz) => xyz[axis])), Math.max(...coordinates.map((xyz) => xyz[axis]))]);
      const corners = [];
      for (const x of bounds[0]) for (const y of bounds[1]) for (const z of bounds[2]) corners.push([x, y, z]);
      const helper = viewer.addModel();
      try {
        helper.addAtoms(corners.map((xyz, index) => ({ serial: index + 1, atom: 'C', elem: 'C', x: xyz[0], y: xyz[1], z: xyz[2],
          bonds: [], bondOrder: [], properties: { coxMethodsFrame: true } })));
        helper.setStyle({}, {});
        viewer.setView([0, 0, 0, 0, 0, 0, 0, 1]);
        viewer.zoomTo({ properties: { coxMethodsFrame: true } });
        viewer.rotate(focus === 'overview' ? -18 : -15, 'x'); viewer.rotate(focus === 'overview' ? 28 : 18, 'y');
        viewer.zoom({ overview: .9, pocket: .72, molecule: .8 }[focus]); viewer.setSlab(-150, 150);
        cameraDefaults.set(focus, [...viewer.getView()]);
      } finally { viewer.removeModel(helper); }
    }
  }

  function setData(value) {
    if (destroyed || contextLost) throw new Error('Die 3D-Ansicht ist nicht verfügbar.');
    data = value; cache.clear(); pockets.clear(); cameraDefaults.clear();
    for (const dataset of data.datasets) cache.set(dataset.id, comparisonProteinSpecs(
      dataset.structure.atoms.filter((atom) => atom.group === 'ATOM'), mol.Parsers.pdb, dataset.id));
    state = { ...DEFAULT_METHODS_STATE }; rebuild(); makeCameraDefaults(); modelKey = ''; state = null;
  }
  function renderState(value, { resetCamera = false } = {}) {
    requireReady(); const next = checkedMethodsState(value), previous = state ? [...viewer.getView()] : null;
    const changedFocus = state?.focus !== next.focus; state = next;
    const key = state.datasetId + ':' + (state.overlay && state.datasetId !== 'experiment');
    if (key !== modelKey) { rebuild(); modelKey = key; }
    style(); viewer.setView(resetCamera || changedFocus || !previous ? cameraDefaults.get(state.focus) : previous);
    viewer.setSlab(-150, 150); viewer.render(); return getDiagnostics();
  }
  function resetView() { requireReady(); viewer.setView(cameraDefaults.get(state.focus)); viewer.render(); }
  function rotate(direction) {
    requireReady(); const choice = { left: [-15, 'y'], right: [15, 'y'], up: [-15, 'x'], down: [15, 'x'] }[direction];
    if (!choice) throw new Error('Unbekannte Drehrichtung.'); viewer.rotate(...choice); viewer.render();
  }
  function zoom(factor) { requireReady(); if (!Number.isFinite(factor) || factor <= 0) throw new Error('Ungültiger Zoomfaktor.'); viewer.zoom(factor); viewer.render(); }
  function resize() { if (!destroyed && !contextLost) { viewer.resize(); viewer.render(); } }
  function getDiagnostics() {
    return { sourceFrameId: data?.frame.id || null, state: state ? { ...state } : null,
      camera: [...viewer.getView()], maxCoordinateDeltaAngstrom: 0,
      atomCount: models.reduce((sum, item) => sum + item.model.selectedAtoms({}).length, 0),
      loadedSources: [...new Set(models.map((item) => item.datasetId))],
      activeMeasurement: currentMeasurement ? { datasetId: state.datasetId, atomAId: currentMeasurement.atomA.id,
        atomBId: currentMeasurement.atomB.id, distanceAngstrom: currentMeasurement.distance } : null,
      comparisonProteinFitApplied: true, additionalLigandFit: false, contextLost, destroyed };
  }
  function destroy() {
    if (destroyed) return;
    canvas?.removeEventListener('webglcontextlost', handleContextLost); viewer.destroy(); destroyed = true;
  }
  return { setData, renderState, resetView, rotate, zoom, resize, destroy, getDiagnostics };
}
