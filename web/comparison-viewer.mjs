/**
 * Fixed-frame, read-only rendering of the reviewed comparison.
 * Small molecules always use their supplied graph. The temporary protein PDB
 * supplies backbone bonds/secondary structure only; exact JSON XYZ are restored
 * before any atom is handed to GLModel. Model switching never refits a ligand.
 */
import { proteinPdb, makeLigandSpecs } from './viewer.mjs';
import {
  COMPARISON_VERSION, DEFAULT_COMPARISON_STATE, SOURCE_COLORS, checkedComparisonState,
  datasetFor, ligandInstance, comparisonContact, comparisonSourceLabel, APPROACH_DATASET_IDS,
} from './comparison-data.mjs?v=0.5e';
import { formatDistance } from './reference.mjs';
import { makeApproachPlan, rigidApproachCoordinates, sweptResidueIds } from './comparison-animation.mjs?v=0.5e';
import { checkedApproachCamera, closeupApproachCamera } from './approach-camera.mjs?v=0.5e';

const COLORS = Object.freeze({
  background: '#101b2a', protein: '#8cabb7', context: '#506777',
  oxygen: '#ef6d78', nitrogen: '#78a8ef', heme: '#bd8fc5', iron: '#e6a064',
  measure: '#ffe19c',
});
const point = (atom) => ({ x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2] });
const byIds = (ids) => {
  const wanted = new Set(ids);
  return { predicate: (atom) => wanted.has(atom.properties?.coxAtomId) };
};
const elementName = (symbol) => symbol.slice(0, 1).toUpperCase() + symbol.slice(1).toLowerCase();
const colors = (carbon) => (atom) => ({
  C: carbon, O: COLORS.oxygen, N: COLORS.nitrogen,
  S: '#e5cf72', Fe: COLORS.iron, H: '#dce5ed',
}[atom.elem] || '#b6c4cf');

/** Source names/serials must survive the topology parser. XYZ are never rounded for display. */
export function comparisonProteinSpecs(atoms, parser, datasetId) {
  const parsed = parser(proteinPdb(atoms), {
    keepH: true, altLoc: '*', assignBonds: true, doAssembly: false,
  })[0];
  if (!parsed || parsed.length !== atoms.length) throw new Error('Unvollständige Proteinansicht.');
  return atoms.map((raw, index) => {
    const atom = parsed[index];
    if (String(atom.serial) !== raw.source_atom_id || atom.atom !== raw.label_atom_id
      || atom.chain !== raw.auth_asym_id || atom.resi !== Number(raw.auth_seq_id)
      || atom.elem !== elementName(raw.element)) {
      throw new Error('Der Proteinparser hat eine Quellidentität verändert.');
    }
    return {
      index, serial: Number(raw.source_atom_id), atom: raw.label_atom_id,
      elem: elementName(raw.element), x: raw.xyz[0], y: raw.xyz[1], z: raw.xyz[2],
      resn: raw.label_comp_id, resi: Number(raw.auth_seq_id),
      lresi: Number(raw.label_seq_id), chain: raw.auth_asym_id, lchain: raw.label_asym_id,
      icode: raw.insertion_code || '', altLoc: raw.alt_id || '', hetflag: false,
      b: raw.b_factor, bonds: [...atom.bonds], bondOrder: [...atom.bondOrder],
      bondStyles: atom.bonds.map(() => ({})),
      ss: atom.ss, ssbegin: atom.ssbegin, ssend: atom.ssend,
      properties: { coxAtomId: raw.id, coxDatasetId: datasetId, coxKind: 'protein',
        coxAuthChain: raw.auth_asym_id, coxAuthResidue: raw.auth_seq_id,
        coxLabelChain: raw.label_asym_id, coxSourceAtomId: raw.source_atom_id,
        occupancy: raw.occupancy },
    };
  });
}

function copySpecs(specs) {
  return specs.map((atom) => ({
    ...atom, properties: { ...atom.properties }, bonds: [...atom.bonds],
    bondOrder: [...atom.bondOrder], bondStyles: atom.bondStyles.map((style) => ({ ...style })),
  }));
}

function centroid(atoms) {
  return point({ xyz: [0, 1, 2].map((axis) => atoms.reduce((sum, atom) => sum + atom.xyz[axis], 0) / atoms.length) });
}

export function createComparisonViewer(element, { onAtomSelected, onError } = {}) {
  const mol = globalThis.$3Dmol;
  if (!element || !mol?.createViewerGrid || !mol?.Parsers?.pdb) {
    throw new Error('Die lokal gespeicherte 3D-Bibliothek ist nicht verfügbar.');
  }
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
    throw new Error('Für die 3D-Ansicht wird WebGL benötigt. Die Befunde und Messwerte kannst du weiter vergleichen.', { cause });
  }
  let data, state, models = [], cache = new Map(), cameraDefaults = new Map();
  let modelKey = '', destroyed = false, contextLost = false, exporting = false, labelScale = 1;
  let maxCoordinateDelta = 0, currentMeasurement = null;
  let approach = null, approachPlan = null;
  const canvas = element.querySelector('canvas');
  const handleContextLost = (event) => {
    event.preventDefault();
    contextLost = true;
    onError?.(new Error('Die WebGL-Verbindung wurde unterbrochen. Die Befunde bleiben lesbar. Bitte die Seite für 3D erneut laden.'));
  };
  canvas?.addEventListener('webglcontextlost', handleContextLost);
  const requireReady = () => {
    if (!data || destroyed || contextLost) throw new Error('Die Vergleichsansicht ist nicht bereit.');
  };

  function verifyCoordinates() {
    let count = 0;
    for (const item of models) {
      const displayed = item.model.selectedAtoms({});
      const source = datasetFor(data, item.datasetId);
      count += displayed.length;
      for (const atom of displayed) {
        const raw = source.byId.get(atom.properties?.coxAtomId);
        if (!raw || atom.properties.coxDatasetId !== item.datasetId) throw new Error('Modellidentitäten wurden vermischt.');
        const delta = Math.max(...[atom.x, atom.y, atom.z].map((value, axis) => Math.abs(value - raw.xyz[axis])));
        if (delta !== 0) throw new Error('Eine Darstellungskoordinate weicht von den geprüften Daten ab.');
      }
    }
    const expected = datasetFor(data, state.datasetId).structure.atoms.length + (state.overlay && state.datasetId !== 'experiment' ? 15 : 0);
    if (count !== expected) throw new Error('Die Atomzahl der Vergleichsansicht stimmt nicht.');
    maxCoordinateDelta = 0;
  }

  function addComponent(dataset, component, overlay = false) {
    const instance = ligandInstance(dataset, component);
    const atoms = instance.atoms.map((atom) => dataset.byId.get(atom.id));
    const specs = makeLigandSpecs(atoms, instance);
    for (const atom of specs) Object.assign(atom.properties, { coxDatasetId: dataset.id, coxOverlay: overlay });
    const model = viewer.addModel();
    model.addAtoms(specs);
    models.push({ model, kind: component, datasetId: dataset.id, instance, overlay });
  }

  function rebuild() {
    viewer.removeAllModels();
    models = [];
    const active = datasetFor(data, state.datasetId);
    const protein = viewer.addModel();
    protein.addAtoms(copySpecs(cache.get(active.id)));
    models.push({ model: protein, kind: 'protein', datasetId: active.id, overlay: false });
    addComponent(active, 'IBP');
    addComponent(active, 'HEM');
    if (state.overlay && active.id !== 'experiment') addComponent(datasetFor(data, 'experiment'), 'IBP', true);
    viewer.setClickable({}, true, (atom) => {
      if (approach) return;
      const dataset = datasetFor(data, atom.properties.coxDatasetId);
      const raw = dataset.byId.get(atom.properties.coxAtomId);
      if (raw) onAtomSelected?.(raw, dataset.id);
    });
    verifyCoordinates();
  }

  function addLabel(text, position, offset = { x: 12, y: -15 }, emphasis = false, color = '#eff7ff') {
    viewer.addLabel(text, {
      position, screenOffset: { x: offset.x * labelScale, y: offset.y * labelScale },
      font: 'sans-serif', fontSize: (emphasis ? 16 : 13) * labelScale, bold: emphasis,
      fontColor: color, backgroundColor: COLORS.background, backgroundOpacity: .92,
      borderThickness: 0, padding: 5 * labelScale, inFront: true, alignment: 'centerLeft',
    }, undefined, true);
  }

  function pocketAtoms(dataset) {
    const ligand = ligandInstance(dataset).atoms;
    const protein = dataset.structure.atoms.filter((atom) => atom.group === 'ATOM');
    const residues = new Set();
    for (const atom of protein) {
      if (ligand.some((other) => atom.xyz.reduce((sum, value, axis) => sum + (value - other.xyz[axis]) ** 2, 0) <= 36)) {
        residues.add(atom.label_seq_id);
      }
    }
    return protein.filter((atom) => residues.has(atom.label_seq_id));
  }

  function style() {
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    currentMeasurement = null;
    const active = datasetFor(data, state.datasetId), overview = state.focus === 'overview';
    const moleculeOnly = state.focus === 'molecule';
    for (const item of models) {
      item.model.setStyle({}, {});
      if (item.kind === 'protein' && !moleculeOnly) {
        item.model.setStyle({}, { cartoon: { color: COLORS.protein,
          opacity: overview ? .62 : (state.dimProtein ? .06 : .55) } });
        if (!overview) {
          item.model.setStyle(byIds(pocketAtoms(active).map((atom) => atom.id)), {
            line: { color: state.dimProtein ? '#3d5364' : '#688393', linewidth: 1 },
          }, true);
          // Both anchors remain recognizable when a contact is selected, also
          // when the moving display copy hands over to this exact static pose.
          const visibleHotspots = active.mapping.hotspots.filter((row) =>
            ['Arg120', 'Tyr355'].includes(row.historical_id));
          for (const hotspot of visibleHotspots) {
            item.model.setStyle(byIds(hotspot.atom_ids), {
              stick: { radius: .12, colorfunc: colors(COLORS.protein) },
              sphere: { scale: .17, colorfunc: colors(COLORS.protein) },
            }, true);
          }
        }
      } else if (item.kind === 'IBP') {
        if (item.overlay) {
          item.model.setStyle({}, { stick: { radius: .065, color: SOURCE_COLORS.experiment, opacity: .8 } });
        } else {
          item.model.setStyle({}, {
            stick: { radius: .17, colorfunc: colors(SOURCE_COLORS[active.id]) },
            sphere: { scale: .25, colorfunc: colors(SOURCE_COLORS[active.id]) },
          });
          if (moleculeOnly) {
            item.model.setStyle(byIds([active.chirality.center_atom_id]), {
              sphere: { radius: .4, color: '#f1f5fb' },
            }, true);
          }
        }
      } else if (item.kind === 'HEM' && overview) {
        item.model.setStyle({}, {
          stick: { radius: .1, colorfunc: colors(COLORS.heme) },
          sphere: { scale: .14, colorfunc: colors(COLORS.heme) },
        });
        item.model.setStyle({ elem: 'Fe' }, { sphere: { radius: .45, color: COLORS.iron } }, true);
        // Explicit intra-heme metal coordination is dashed, never invented as a covalent stick.
        for (const bond of item.instance.bonds.filter((entry) => entry.kind === 'metal_coordination' || entry.metal_coordination)) {
          viewer.addLine({ start: point(active.byId.get(bond.a)), end: point(active.byId.get(bond.b)),
            color: COLORS.heme, dashed: true, linewidth: 1 });
        }
      }
    }
    if (state.focus === 'pocket' && state.contactId) {
      currentMeasurement = comparisonContact(active, state.contactId);
      const { atomA, atomB, distance, historical_id } = currentMeasurement;
      const primary = models.filter((item) => !item.overlay);
      for (const item of primary) item.model.setStyle(byIds([atomA.id, atomB.id]), {
        sphere: { radius: .32, colorfunc: colors(SOURCE_COLORS[active.id]) },
      }, true);
      viewer.addCylinder({
        start: point(atomA), end: point(atomB), radius: .045, color: COLORS.measure,
        dashed: true, dashLength: .13, gapLength: .12, fromCap: true, toCap: true,
      });
      if (state.showLabels) {
        addLabel(historical_id + ' · ' + atomA.label_atom_id, point(atomA), { x: 14, y: -21 });
        addLabel('Ibuprofen · ' + atomB.label_atom_id, point(atomB), { x: 14, y: 23 });
        addLabel(formatDistance(distance) + ' Å', centroid([atomA, atomB]), { x: 0, y: -38 }, true, COLORS.measure);
        const otherContactId = state.contactId === 'arg120' ? 'tyr355' : 'arg120';
        const otherContact = comparisonContact(active, otherContactId);
        addLabel(otherContact.historical_id, point(otherContact.atomA),
          otherContactId === 'arg120' ? { x: -84, y: -25 } : { x: 14, y: 34 });
      }
    } else if (state.showLabels) {
      const ligand = ligandInstance(active).atoms;
      const ligandLabel = (active.id === 'run1' ? 'R-Geometrie · Fehlerbeispiel' : 'S-Ibuprofen');
      if (moleculeOnly) {
        addLabel('C* · ' + active.chirality.observed, point(active.byId.get(active.chirality.center_atom_id)),
          { x: -18, y: -44 }, true);
      } else {
        addLabel(ligandLabel, centroid(ligand), { x: 18, y: -22 }, true, SOURCE_COLORS[active.id]);
      }
      if (overview) addLabel('Häm', centroid(ligandInstance(active, 'HEM').atoms), { x: 12, y: 14 });
      else if (!moleculeOnly) {
        addLabel('Arg120', point(comparisonContact(active, 'arg120').atomA), { x: -84, y: -25 });
        addLabel('Tyr355', point(comparisonContact(active, 'tyr355').atomA), { x: 14, y: 34 });
      }
    }
  }

  function makeCameraDefaults() {
    const reference = datasetFor(data, 'experiment');
    for (const focus of ['overview', 'pocket', 'molecule']) {
      viewer.setView([0, 0, 0, 0, 0, 0, 0, 1]);
      if (focus === 'overview') {
        viewer.zoomTo({ properties: { coxKind: 'protein' } });
        viewer.rotate(-18, 'x');
        viewer.rotate(28, 'y');
        viewer.zoom(.9);
      } else {
        const ids = ligandInstance(reference).atoms.map((atom) => atom.id);
        if (focus === 'pocket') ids.push(...reference.contacts.map((entry) => entry.protein_atom_id));
        viewer.zoomTo(byIds(ids));
        viewer.rotate(-15, 'x');
        viewer.rotate(18, 'y');
        viewer.zoom(focus === 'pocket' ? .64 : .72);
      }
      viewer.setSlab(-150, 150);
      cameraDefaults.set(focus, [...viewer.getView()]);
    }
  }

  function setData(value) {
    if (destroyed || contextLost) throw new Error('Die 3D-Ansicht ist nicht verfügbar.');
    endApproach();
    data = value;
    approachPlan = null;
    cameraDefaults.clear();
    cache = new Map(data.datasets.map((dataset) => [
      dataset.id, comparisonProteinSpecs(dataset.structure.atoms.filter((atom) => atom.group === 'ATOM'), mol.Parsers.pdb, dataset.id),
    ]));
    // All default cameras are derived once from the same reference selection.
    state = { ...DEFAULT_COMPARISON_STATE };
    rebuild();
    makeCameraDefaults();
    modelKey = '';
    state = null;
  }

  function renderState(value, { resetCamera = false } = {}) {
    requireReady();
    endApproach();
    const next = checkedComparisonState(value);
    const previous = state ? [...viewer.getView()] : null;
    const changedFocus = state?.focus !== next.focus;
    state = next;
    const nextKey = state.datasetId + ':' + (state.overlay && state.datasetId !== 'experiment');
    if (nextKey !== modelKey) {
      rebuild();
      modelKey = nextKey;
    }
    style();
    viewer.setView(resetCamera || changedFocus || !previous ? cameraDefaults.get(state.focus) : previous);
    viewer.setSlab(-150, 150);
    viewer.render();
    return getDiagnostics();
  }

  function resetView() {
    requireReady();
    endApproach();
    viewer.setView(cameraDefaults.get(state.focus));
    viewer.render();
  }
  function rotate(direction) {
    requireReady();
    if (approach) throw new Error('Die Kamera bleibt während der Veranschaulichung ruhig.');
    const settings = { left: [-15, 'y'], right: [15, 'y'], up: [-15, 'x'], down: [15, 'x'] }[direction];
    if (!settings) throw new Error('Unbekannte Drehrichtung.');
    viewer.rotate(...settings);
    viewer.render();
  }
  function zoom(factor) {
    requireReady();
    if (approach) throw new Error('Die Kamera bleibt während der Veranschaulichung ruhig.');
    if (!Number.isFinite(factor) || factor <= 0) throw new Error('Ungültiger Zoomfaktor.');
    viewer.zoom(factor);
    viewer.render();
  }
  function resize() {
    if (!destroyed && !contextLost && !exporting) {
      viewer.resize();
      if (approach?.cameraMode === 'closeup' && element.offsetWidth > 0 && element.offsetHeight > 0) {
        viewer.setView(approachCamera('closeup'));
      }
      viewer.render();
    }
  }

  function makeApproachCamera() {
    if (cameraDefaults.has('approach')) return;
    const reference = datasetFor(data, 'experiment');
    const end = ligandInstance(reference).atoms.map((atom) => atom.xyz);
    const start = rigidApproachCoordinates(end, approachPlan.offset, 0);
    const contactPoints = reference.contacts.map((contact) => reference.byId.get(contact.protein_atom_id).xyz);
    // This invisible framing helper is discarded before rendering. It never
    // participates in source atom counts, measurements or model comparison.
    const helper = viewer.addModel();
    try {
      helper.addAtoms([...end, ...start, ...contactPoints].map((xyz, index) => ({
        serial: index + 1, atom: 'C', elem: 'C', x: xyz[0], y: xyz[1], z: xyz[2],
        bonds: [], bondOrder: [], properties: { coxApproachFrame: true },
      })));
      helper.setStyle({}, {});
      viewer.setView([0, 0, 0, 0, 0, 0, 0, 1]);
      viewer.zoomTo({ properties: { coxApproachFrame: true } });
      viewer.rotate(-15, 'x'); viewer.rotate(18, 'y'); viewer.zoom(.77);
      viewer.setSlab(-150, 150);
      cameraDefaults.set('approach', [...viewer.getView()]);
    } finally { viewer.removeModel(helper); }
  }

  function ensureApproachPlan() {
    if (approachPlan) return;
    const reference = datasetFor(data, 'experiment');
    approachPlan = makeApproachPlan(ligandInstance(reference).atoms, pocketAtoms(reference),
      reference.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))
        .flatMap((row) => row.atom_ids));
  }

  function approachCamera(cameraMode) {
    checkedApproachCamera(cameraMode);
    ensureApproachPlan();
    makeApproachCamera();
    if (cameraMode === 'context') return cameraDefaults.get('approach');
    const key = `approach-closeup:${element.offsetWidth}x${element.offsetHeight}`;
    if (!cameraDefaults.has(key)) {
      // Both permitted sources share one framing, without privileging either
      // ligand. R remains a static error example and has no animated path.
      const coordinates = data.datasets.filter((dataset) => APPROACH_DATASET_IDS.includes(dataset.id)).flatMap((dataset) => {
        const end = ligandInstance(dataset).atoms.map((atom) => atom.xyz);
        const start = rigidApproachCoordinates(end, approachPlan.offset, 0);
        const anchors = dataset.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))
          .flatMap((row) => row.atom_ids.map((id) => dataset.byId.get(id).xyz));
        return [...end, ...start, ...anchors];
      });
      cameraDefaults.set(key, closeupApproachCamera(viewer, element, coordinates, cameraDefaults.get('approach')));
    }
    return cameraDefaults.get(key);
  }

  /** Preview the stored endpoint in the chosen animation view without playback. */
  function frameApproach(cameraMode = 'context') {
    requireReady();
    checkedApproachCamera(cameraMode);
    if (!state || !APPROACH_DATASET_IDS.includes(state.datasetId) || exporting || approach) {
      throw new Error('Die Animationsansicht kann nur an einer statischen Endlage gewählt werden.');
    }
    viewer.setView(approachCamera(cameraMode));
    viewer.setSlab(-150, 150);
    viewer.render();
    return getDiagnostics();
  }

  function styleApproach() {
    const active = datasetFor(data, state.datasetId);
    const local = pocketAtoms(active);
    const omitted = sweptResidueIds(local, approach.endCoordinates, approachPlan.offset);
    approach.omittedResidues = [...omitted];
    const visible = local.filter((atom) => !omitted.has(atom.label_seq_id));
    viewer.removeAllLabels(); viewer.removeAllShapes();
    currentMeasurement = null;
    for (const item of models) {
      item.model.setStyle({}, {});
      if (item.kind !== 'protein') continue;
      // Respect the same protein-opacity choice as the static pocket. The
      // illustrative corridor stays open, so the opaque moving ligand remains
      // readable without suggesting a path through an intact protein wall.
      const contextIds = active.structure.atoms.filter((atom) => atom.group === 'ATOM'
        && !omitted.has(atom.label_seq_id)).map((atom) => atom.id);
      item.model.setStyle(byIds(contextIds), {
        cartoon: { color: COLORS.protein, opacity: state.dimProtein ? .06 : .55 },
      });
      item.model.setStyle(byIds(visible.map((atom) => atom.id)), {
        line: { color: state.dimProtein ? '#3d5364' : '#688393', linewidth: 1 },
      }, true);
      for (const hotspot of active.mapping.hotspots.filter((row) => ['Arg120', 'Tyr355'].includes(row.historical_id))) {
        const ids = hotspot.atom_ids.filter((id) => !omitted.has(active.byId.get(id).label_seq_id));
        if (ids.length) item.model.setStyle(byIds(ids), {
          stick: { radius: .12, colorfunc: colors(COLORS.protein) },
          sphere: { scale: .17, colorfunc: colors(COLORS.protein) },
        }, true);
      }
    }
    approach.model.setStyle({}, {
      stick: { radius: .17, colorfunc: colors(SOURCE_COLORS[active.id]) },
      sphere: { scale: .25, colorfunc: colors(SOURCE_COLORS[active.id]) },
    });
    if (state.showLabels) addLabel('Bindungstasche · geöffneter Ausschnitt',
      centroid(ligandInstance(active).atoms), { x: 16, y: -42 }, true);
  }

  /** Begin a display-only illustration; the application owns its playback clock. */
  function beginApproach({ cameraMode = 'context' } = {}) {
    checkedApproachCamera(cameraMode);
    requireReady();
    if (!state || !APPROACH_DATASET_IDS.includes(state.datasetId) || exporting) {
      throw new Error('Die Veranschaulichung ist nur für Experiment und KI-Lauf 2 verfügbar.');
    }
    endApproach();
    verifyCoordinates();
    const active = datasetFor(data, state.datasetId);
    const instance = ligandInstance(active);
    const atoms = instance.atoms.map((atom) => active.byId.get(atom.id));
    ensureApproachPlan();
    const previousCamera = [...viewer.getView()];
    const previousPointerEvents = canvas?.style?.pointerEvents || '';
    const model = viewer.addModel();
    const specs = makeLigandSpecs(atoms, instance);
    for (const atom of specs) Object.assign(atom.properties, {
      coxDatasetId: active.id, coxApproach: true, coxDisplayOnly: true,
    });
    approach = { model, endCoordinates: atoms.map((atom) => [...atom.xyz]), progress: 0,
      previousCamera, previousPointerEvents, omittedResidues: [], cameraMode };
    try {
      model.addAtoms(specs);
      makeApproachCamera();
      styleApproach();
      if (canvas?.style) canvas.style.pointerEvents = 'none';
      setApproachProgress(0);
      return getDiagnostics();
    } catch (error) {
      endApproach();
      throw error;
    }
  }

  function setApproachProgress(progress) {
    requireReady();
    if (!approach) throw new Error('Die Veranschaulichung wurde noch nicht gestartet.');
    const coordinates = rigidApproachCoordinates(approach.endCoordinates, approachPlan.offset, progress);
    // GLModel's supported array API invalidates its displayed geometry. Passing
    // a fresh single frame avoids accumulation and leaves all source models alone.
    const frames = approach.model.setCoordinates([coordinates], 'array');
    if (frames.length !== 1) throw new Error('Die Darstellungskopie konnte nicht bewegt werden.');
    approach.progress = progress;
    viewer.setView(approachCamera(approach.cameraMode));
    viewer.setSlab(-150, 150);
    viewer.render();
    return getDiagnostics();
  }

  /** Restore exact source atoms; successful completion keeps the animation view. */
  function endApproach({ preserveCamera = false } = {}) {
    if (!approach) return getDiagnostics();
    const previous = approach;
    const finalCamera = preserveCamera ? [...viewer.getView()] : previous.previousCamera;
    approach = null;
    if (canvas?.style) canvas.style.pointerEvents = previous.previousPointerEvents;
    if (!destroyed) viewer.removeModel(previous.model);
    if (!destroyed && !contextLost && data && state) {
      verifyCoordinates();
      style();
      viewer.setView(finalCamera);
      viewer.render();
    }
    return getDiagnostics();
  }

  /**
   * Capture actual WebGL pixels with an inseparable title/limitations strip.
   * The original viewport ratio, camera and canvas styles are restored.
   */
  function exportPng({ title, lines }) {
    requireReady();
    if (approach) throw new Error('Bitte zuerst die gespeicherte Endlage anzeigen; Zwischenbilder werden nicht exportiert.');
    if (exporting || typeof title !== 'string' || !Array.isArray(lines) || !lines.every((line) => typeof line === 'string')) {
      throw new Error('Ungültige Bildlegende.');
    }
    const snapshot = [...viewer.getView()];
    const active = datasetFor(data, state.datasetId);
    const liveWidth = element.offsetWidth, liveHeight = element.offsetHeight;
    if (liveWidth <= 0 || liveHeight <= 0) throw new Error('Die 3D-Ansicht hat keine sichtbare Größe.');
    const source = viewer.getCanvas();
    const document = source.ownerDocument, dpr = document.defaultView?.devicePixelRatio || 1;
    const originalCss = source.style.cssText;
    const output = document.createElement('canvas'), context = output.getContext('2d', { willReadFrequently: true });
    if (!context) throw new Error('Der Browser kann kein PNG erzeugen.');
    output.width = 2400; output.height = 1800;
    const availableWidth = 2320, availableHeight = 1260;
    const scale = Math.min(availableWidth / liveWidth, availableHeight / liveHeight);
    const width = Math.floor(liveWidth * scale), height = Math.floor(liveHeight * scale);
    exporting = true;
    try {
      viewer.setWidth(width / dpr);
      viewer.setHeight(height / dpr);
      labelScale = height / dpr / liveHeight;
      style();
      viewer.setView(snapshot);
      viewer.render();
      const capture = viewer.pngURI();
      if (contextLost || !capture?.startsWith('data:image/png;base64,') || !source.width || !source.height) {
        throw new Error('Die 3D-Abbildung konnte nicht gerendert werden.');
      }
      context.fillStyle = COLORS.background;
      context.fillRect(0, 0, output.width, output.height);
      context.drawImage(source, Math.floor((2400 - width) / 2), 120 + Math.floor((1260 - height) / 2), width, height);
      const pixels = context.getImageData(40, 120, 2320, 1260).data;
      let nonBackground = 0;
      for (let index = 0; index < pixels.length; index += 16) {
        if (Math.abs(pixels[index] - 16) + Math.abs(pixels[index + 1] - 27) + Math.abs(pixels[index + 2] - 42) > 24) nonBackground++;
      }
      if (nonBackground < 30) throw new Error('Im Bildausschnitt ist kein Molekül sichtbar. Bitte die Ansicht zurücksetzen.');
      context.fillStyle = state.datasetId === 'run1' ? '#ffd0be' : '#edf7ff';
      context.font = 'bold 42px sans-serif';
      context.fillText(title, 55, 66, 2290);
      context.fillStyle = '#b7ccda'; context.font = '27px sans-serif';
      context.fillText('Maus-COX-2 · Ibuprofen · COX-LAB V' + COMPARISON_VERSION + ' · aktive Quelle: ' + comparisonSourceLabel(active), 55, 106, 2290);
      context.fillStyle = '#f2f6fa'; context.fillRect(0, 1410, 2400, 390);
      context.fillStyle = '#203b4d'; context.font = '26px sans-serif';
      let y = 1455;
      const wrap = (text) => {
        let line = '';
        for (const word of text.split(/\s+/)) {
          const next = line ? line + ' ' + word : word;
          if (context.measureText(next).width > 2290 && line) {
            context.fillText(line, 55, y); y += 34; line = word;
          } else line = next;
        }
        if (line) { context.fillText(line, 55, y); y += 34; }
      };
      for (const line of lines) { wrap(line); y += 8; }
      if (y > 1790) throw new Error('Die Bildlegende ist zu lang für die Abbildung.');
      verifyCoordinates();
      return output.toDataURL('image/png');
    } finally {
      labelScale = 1;
      try {
        if (!destroyed && !contextLost) {
          viewer.setWidth(liveWidth); viewer.setHeight(liveHeight);
          style(); viewer.setView(snapshot); viewer.render();
        }
      } finally {
        source.style.cssText = originalCss;
        exporting = false;
      }
    }
  }

  function getDiagnostics() {
    return {
      library: '3Dmol.js', libraryVersion: mol.buildInfo?.version || '3.0.0',
      sourceFrameId: data?.frame.id || null, state: state ? { ...state } : null,
      camera: [...viewer.getView()], maxCoordinateDeltaAngstrom: maxCoordinateDelta,
      atomCount: models.reduce((sum, item) => sum + item.model.selectedAtoms({}).length, 0),
      loadedSources: [...new Set(models.map((item) => item.datasetId))],
      activeMeasurement: currentMeasurement ? {
        datasetId: state.datasetId, atomAId: currentMeasurement.atomA.id,
        atomBId: currentMeasurement.atomB.id, distanceAngstrom: currentMeasurement.distance,
      } : null,
      approachActive: Boolean(approach), approachProgress: approach?.progress ?? null,
      approachCameraMode: approach?.cameraMode ?? null,
      approachDisplayAtomCount: approach ? approach.model.selectedAtoms({}).length : 0,
      approachPath: approach ? {
        kind: approachPlan.pathKind, offsetAngstrom: [...approachPlan.offset],
        openedPocket: true, omittedResidueIds: [...approach.omittedResidues],
        molecularDynamics: false,
      } : null,
      comparisonProteinFitApplied: true, additionalLigandFit: false, contextLost, destroyed,
    };
  }
  function destroy() {
    if (destroyed) return;
    if (approach && canvas?.style) canvas.style.pointerEvents = approach.previousPointerEvents;
    approach = null;
    canvas?.removeEventListener('webglcontextlost', handleContextLost);
    viewer.destroy(); destroyed = true;
  }
  return { setData, renderState, resetView, rotate, zoom, resize, destroy, getDiagnostics, exportPng,
    beginApproach, setApproachProgress, endApproach, frameApproach };
}
