/**
 * A display adapter for the immutable 4PH9 reference.
 *
 * The camera may move; atom coordinates do not. Protein backbone/secondary
 * structure drawing is delegated to the pinned 3Dmol PDB parser. Small-molecule
 * atoms enter through addAtoms with the reviewed CCD graph, never assignBonds.
 */
import {
  selectAtoms, getInstance, getHotspots, getContactMeasurements, formatDistance,
} from './reference.mjs';

const COLORS = Object.freeze({
  background: '#101b2a', protein: '#6cc5c6', partner: '#708995',
  ligand: '#f2bf5b', heme: '#bd8fc5', oxygen: '#ef6d78', nitrogen: '#78a8ef',
  sulfur: '#e5cf72', iron: '#e6a064', context: '#425c6c', measure: '#ffe19c',
});
const INITIAL_STATE = Object.freeze({
  chain: 'A', view: 'overview', contactId: 'arg120',
  showPartner: false, showWater: false, showLabels: true,
});

function checkedViewport(value) {
  if (!value || typeof value !== 'object' || Array.isArray(value)
    || Object.keys(value).some((key) => !['width', 'height'].includes(key))
    || !['width', 'height'].every((key) => typeof value[key] === 'number'
      && Number.isFinite(value[key]) && value[key] > 0 && value[key] <= 32768)) {
    throw new Error('Die gespeicherte Ansichtsgröße ist ungültig.');
  }
  return { width: value.width, height: value.height };
}

function checkedState(value) {
  if (!value || typeof value !== 'object' || Array.isArray(value)
    || Object.keys(value).some((key) => !Object.hasOwn(INITIAL_STATE, key))
    || !['A', 'B'].includes(value.chain)
    || !['overview', 'pocket', 'contacts'].includes(value.view)
    || !['arg120', 'tyr355', 'ser530'].includes(value.contactId)
    || !['showPartner', 'showWater', 'showLabels'].every((key) => typeof value[key] === 'boolean')) {
    throw new Error('Die gespeicherte Auswahl ist ungültig.');
  }
  return Object.fromEntries(Object.keys(INITIAL_STATE).map((key) => [key, value[key]]));
}

/** Validate a camera-only snapshot before it can change the live reference view. */
export function validateViewSnapshot(value) {
  if (!value || typeof value !== 'object' || Array.isArray(value)
    || Object.keys(value).some((key) => !['camera', 'state', 'viewport'].includes(key))) {
    throw new Error('Die gespeicherte Ansicht hat ein unbekanntes Format.');
  }
  const camera = value.camera;
  if (!Array.isArray(camera) || camera.length !== 8
    || !camera.every((number) => typeof number === 'number' && Number.isFinite(number) && Math.abs(number) <= 1e6)
    || Math.abs(Math.hypot(...camera.slice(4)) - 1) > 0.001) {
    throw new Error('Die gespeicherte Kameraperspektive ist ungültig.');
  }
  return { camera: [...camera], state: checkedState(value.state), viewport: checkedViewport(value.viewport) };
}

function elementName(symbol) {
  return symbol.slice(0, 1).toUpperCase() + symbol.slice(1).toLowerCase();
}

function point(atom) {
  return { x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2] };
}

function atomSpec(atom, index, kind) {
  if (!atom || atom.xyz.length !== 3 || !atom.xyz.every(Number.isFinite)) {
    throw new Error('Ungültige Originalkoordinaten für die 3D-Ansicht.');
  }
  return {
    index, serial: Number(atom.source_atom_id), atom: atom.label_atom_id,
    elem: elementName(atom.element), x: atom.xyz[0], y: atom.xyz[1], z: atom.xyz[2],
    resn: atom.label_comp_id, resi: Number(atom.auth_seq_id),
    lresi: atom.label_seq_id === null ? undefined : Number(atom.label_seq_id),
    chain: atom.label_asym_id, lchain: atom.label_asym_id,
    icode: atom.insertion_code || '', altLoc: atom.alt_id || '',
    hetflag: atom.group !== 'ATOM', b: atom.b_factor,
    bonds: [], bondOrder: [], bondStyles: [],
    properties: {
      coxAtomId: atom.id, coxKind: kind, coxAuthChain: atom.auth_asym_id,
      coxAuthResidue: atom.auth_seq_id, coxLabelChain: atom.label_asym_id,
      coxSourceAtomId: atom.source_atom_id, occupancy: atom.occupancy,
    },
  };
}

/**
 * Transient, protein-only PDB input for 3Dmol's standard backbone parser.
 * All 4PH9 coordinates have three source decimals. No ligand passes this path.
 * Source IDs and coordinates are checked after parsing before any display.
 */
export function proteinPdb(atoms) {
  return atoms.map((atom) => {
    if (atom.group !== 'ATOM' || !['A', 'B'].includes(atom.label_asym_id)) {
      throw new Error('Der Proteinadapter akzeptiert ausschließlich Protein-ATOM-Datensätze.');
    }
    const name = atom.label_atom_id.length < 4
      ? (' ' + atom.label_atom_id).padEnd(4) : atom.label_atom_id;
    return 'ATOM  ' + atom.source_atom_id.padStart(5) + ' ' + name
      + (atom.alt_id || ' ') + atom.label_comp_id.padStart(3) + ' '
      + atom.auth_asym_id + atom.auth_seq_id.padStart(4) + (atom.insertion_code || ' ')
      + '   ' + atom.xyz.map((n) => n.toFixed(3).padStart(8)).join('')
      + atom.occupancy.toFixed(2).padStart(6) + atom.b_factor.toFixed(2).padStart(6)
      + '          ' + atom.element.padStart(2) + '  ';
  }).join('\n') + '\nEND\n';
}

function makeProteinSpecs(atoms, parser) {
  const parsed = parser(proteinPdb(atoms), {
    keepH: true, altLoc: '*', assignBonds: true, doAssembly: false,
  })[0];
  if (!parsed || parsed.length !== atoms.length) {
    throw new Error('Der Proteinparser hat die Zahl der Originalatome verändert.');
  }
  return atoms.map((raw, index) => {
    const parsedAtom = parsed[index];
    if (String(parsedAtom.serial) !== raw.source_atom_id
      || parsedAtom.atom !== raw.label_atom_id || parsedAtom.resi !== Number(raw.auth_seq_id)
      || parsedAtom.chain !== raw.auth_asym_id || parsedAtom.elem !== elementName(raw.element)
      || [parsedAtom.x, parsedAtom.y, parsedAtom.z].some((v, k) => v !== raw.xyz[k])) {
      throw new Error('Die Proteinidentität oder Koordinaten sind beim Einlesen verändert worden.');
    }
    const result = atomSpec(raw, index, 'protein');
    result.bonds = [...parsedAtom.bonds];
    result.bondOrder = [...parsedAtom.bondOrder];
    result.ss = parsedAtom.ss;
    result.ssbegin = parsedAtom.ssbegin;
    result.ssend = parsedAtom.ssend;
    return result;
  });
}

/**
 * Map the supplied CCD graph to copied render atoms. Metal coordination remains
 * in the graph, but is suppressed as a solid stick and drawn separately dashed.
 * Rendering never derives small-molecule bonds from interatomic distances.
 */
export function makeLigandSpecs(atoms, instance) {
  const byId = new Map(atoms.map((atom, index) => [atom.id, index]));
  if (byId.size !== atoms.length || atoms.length !== instance.atoms.length) {
    throw new Error('Die Ligandeninstanz ist unvollständig oder enthält doppelte Atom-IDs.');
  }
  const specs = atoms.map((atom, index) => atomSpec(atom, index, instance.component_id));
  for (const source of instance.atoms) {
    const index = byId.get(source.id);
    if (index === undefined || atoms[index].label_atom_id !== source.label_atom_id
      || atoms[index].xyz.some((value, k) => value !== source.xyz[k])) {
      throw new Error('Ligand und Originalstruktur stimmen nicht überein.');
    }
  }
  for (const bond of instance.bonds) {
    const a = byId.get(bond.a), b = byId.get(bond.b);
    if (a === undefined || b === undefined || !Number.isFinite(bond.numeric_order)) {
      throw new Error('Eine CCD-Bindung ist nicht eindeutig den Originalatomen zugeordnet.');
    }
    const metal = bond.kind === 'metal_coordination' || bond.metal_coordination === true;
    for (const [from, to] of [[a, b], [b, a]]) {
      specs[from].bonds.push(to);
      specs[from].bondOrder.push(bond.numeric_order);
      specs[from].bondStyles.push(metal ? { iswire: true } : {});
    }
  }
  return specs;
}

function copySpecs(specs) {
  return specs.map((atom) => ({
    ...atom, properties: { ...atom.properties }, bonds: [...atom.bonds],
    bondOrder: [...atom.bondOrder], bondStyles: atom.bondStyles.map((style) => ({ ...style })),
  }));
}

function colors(carbon) {
  return (atom) => ({
    C: carbon, O: COLORS.oxygen, N: COLORS.nitrogen, S: COLORS.sulfur,
    Fe: COLORS.iron, H: '#dce5ed',
  }[atom.elem] || '#b6c4cf');
}

function byIds(ids) {
  const wanted = new Set(ids);
  return { predicate: (atom) => wanted.has(atom.properties?.coxAtomId) };
}

function center(atoms) {
  const sum = atoms.reduce((s, a) => s.map((v, i) => v + a.xyz[i]), [0, 0, 0]);
  return { x: sum[0] / atoms.length, y: sum[1] / atoms.length, z: sum[2] / atoms.length };
}

export function createMolecularViewer(element, { onAtomSelected, onError } = {}) {
  const mol = globalThis.$3Dmol;
  if (!element || !mol?.createViewerGrid || !mol?.Parsers?.pdb) {
    throw new Error('Die lokal gespeicherte 3D-Bibliothek konnte nicht geladen werden.');
  }
  let viewer;
  const existingCanvases = new Set(element.querySelectorAll('canvas'));
  try {
    // A documented 1 x 1 grid selects 3Dmol's regular on-screen WebGL path.
    // In 3.0.0 the standalone OffscreenCanvas path lacks a WebGL1 fallback.
    // No global feature flags or browser settings are changed here.
    const grid = mol.createViewerGrid(element, { rows: 1, cols: 1, control_all: false }, {
      backgroundColor: COLORS.background, antialias: true, upscale: false,
      cartoonQuality: 6, orthographic: true, disableFog: true,
    });
    viewer = grid?.[0]?.[0];
    if (!viewer) throw new Error('Die 3D-Bibliothek hat keine Ansicht zurückgegeben.');
  } catch (cause) {
    // The grid factory appends its canvas before constructing the viewer.
    // Retire only a newly created canvas if construction cannot finish.
    for (const candidate of element.querySelectorAll('canvas')) {
      if (!existingCanvases.has(candidate)) candidate.remove();
    }
    throw new Error('Die 3D-Ansicht benötigt verfügbares WebGL. Die Messwerte bleiben in der Datenansicht zugänglich.', { cause });
  }

  let reference = null;
  let rawById = new Map();
  let loadedIds = new Set();
  let proteinCache = new Map();
  let models = [];
  let state = null;
  let modelKey = '';
  let defaultView = null;
  let activeMeasurement = null;
  let maxCoordinateDelta = 0;
  let destroyed = false;
  let contextLost = false;
  let labelScale = 1;
  let restoredViewport = null;
  let exportInProgress = false;

  const canvas = element.querySelector('canvas');
  const handleContextLost = (event) => {
    event.preventDefault();
    contextLost = true;
    onError?.(new Error('Die WebGL-Verbindung wurde unterbrochen. Bitte die Seite neu laden; die Messwerte bleiben verfügbar.'));
  };
  canvas?.addEventListener('webglcontextlost', handleContextLost);

  function requireReady() {
    if (destroyed || contextLost) throw new Error('Die 3D-Ansicht ist nicht verfügbar.');
    if (!reference) throw new Error('Die experimentelle Referenz ist noch nicht geladen.');
  }

  function label(text, position, offset = { x: 12, y: -12 }, emphasis = false) {
    viewer.addLabel(text, {
      position, screenOffset: { x: offset.x * labelScale, y: offset.y * labelScale },
      font: 'sans-serif', fontSize: (emphasis ? 17 : 14) * labelScale,
      bold: emphasis, fontColor: emphasis ? COLORS.measure : '#f0f5fa',
      backgroundColor: COLORS.background, backgroundOpacity: 0.91,
      borderThickness: 0, padding: 5 * labelScale, inFront: true, alignment: 'centerLeft',
    }, undefined, true);
  }

  function verifyRenderedCoordinates() {
    let maximum = 0;
    const displayed = viewer.selectedAtoms({});
    if (displayed.length !== loadedIds.size) throw new Error('Die 3D-Atomzahl stimmt nicht mit der Anzeigeauswahl überein.');
    for (const atom of displayed) {
      const raw = rawById.get(atom.properties?.coxAtomId);
      if (!raw || !loadedIds.has(raw.id)) throw new Error('Die 3D-Ansicht enthält ein Atom ohne Originalzuordnung.');
      const delta = Math.max(...[atom.x, atom.y, atom.z].map((v, k) => Math.abs(v - raw.xyz[k])));
      if (delta !== 0) throw new Error('Die 3D-Ansicht hat eine Originalkoordinate verändert.');
      maximum = Math.max(maximum, delta);
    }
    maxCoordinateDelta = maximum;
  }

  function rebuildModels(next) {
    viewer.removeAllModels();
    models = [];
    const displayed = selectAtoms(reference.structure, next);
    loadedIds = new Set(displayed.map((atom) => atom.id));
    const chains = next.showPartner ? ['A', 'B'] : [next.chain];
    for (const chain of chains) {
      const proteinModel = viewer.addModel();
      proteinModel.addAtoms(copySpecs(proteinCache.get(chain)));
      models.push({ model: proteinModel, kind: 'protein', chain });
      for (const component of ['IBP', 'HEM']) {
        const instance = getInstance(reference.topology, component, chain);
        const atoms = instance.atoms.map((atom) => rawById.get(atom.id));
        const model = viewer.addModel();
        model.addAtoms(makeLigandSpecs(atoms, instance));
        models.push({ model, kind: component, chain, instance });
      }
      if (next.showWater) {
        const waters = displayed.filter((atom) => atom.label_comp_id === 'HOH' && atom.auth_asym_id === chain);
        const model = viewer.addModel();
        model.addAtoms(waters.map((atom, index) => atomSpec(atom, index, 'water')));
        models.push({ model, kind: 'water', chain });
      }
    }
    viewer.setClickable({}, true, (atom) => {
      const raw = rawById.get(atom.properties?.coxAtomId);
      if (raw) onAtomSelected?.(raw);
    });
    verifyRenderedCoordinates();
  }

  function selectedLigand() {
    return getInstance(reference.topology, 'IBP', state.chain).atoms.map((atom) => rawById.get(atom.id));
  }

  function pocketAtoms() {
    const ligand = selectedLigand();
    const protein = reference.structure.atoms.filter((atom) => atom.group === 'ATOM'
      && atom.label_asym_id === state.chain && loadedIds.has(atom.id));
    const residues = new Set();
    for (const atom of protein) {
      if (ligand.some((lig) => atom.xyz.reduce((s, v, k) => s + (v - lig.xyz[k]) ** 2, 0) <= 36)) {
        residues.add(atom.label_seq_id);
      }
    }
    return protein.filter((atom) => residues.has(atom.label_seq_id));
  }

  function drawCoordination(instance) {
    const connections = [
      ...instance.bonds.filter((bond) => bond.kind === 'metal_coordination'),
      ...instance.external_connections.filter((bond) => bond.type === 'metalc'),
    ];
    for (const connection of connections) {
      if (!loadedIds.has(connection.a) || !loadedIds.has(connection.b)) continue;
      viewer.addLine({
        start: point(rawById.get(connection.a)), end: point(rawById.get(connection.b)),
        color: COLORS.heme, dashed: true, linewidth: labelScale,
      });
    }
  }

  function applyStyles() {
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    const overview = state.view === 'overview';
    const hotspots = getHotspots(reference.mapping, state.chain);
    for (const item of models) {
      const primary = item.chain === state.chain;
      item.model.setStyle({}, {});
      if (item.kind === 'protein') {
        item.model.setStyle({}, {
          cartoon: { color: primary ? COLORS.protein : COLORS.partner,
            opacity: overview ? (primary ? 0.8 : 0.36) : (primary ? 0.12 : 0.05) },
        });
        if (primary && !overview) {
          const pocket = pocketAtoms();
          item.model.setStyle(byIds(pocket.map((atom) => atom.id)), {
            line: { color: COLORS.context, linewidth: 1.2 * labelScale },
          }, true);
          const visibleHotspots = state.view === 'contacts'
            ? hotspots.filter((h) => h.historical_id === activeMeasurement.historicalId)
            : hotspots.filter((h) => ['Arg120', 'Tyr355'].includes(h.historical_id));
          for (const hotspot of visibleHotspots) {
            item.model.setStyle(byIds(hotspot.atom_ids), {
              stick: { radius: 0.14, colorfunc: colors(COLORS.protein) },
              sphere: { scale: 0.19, colorfunc: colors(COLORS.protein) },
            }, true);
          }
        }
      } else if (item.kind === 'IBP') {
        item.model.setStyle({}, {
          stick: { radius: primary ? 0.19 : 0.13, colorfunc: colors(primary ? COLORS.ligand : '#958664') },
          sphere: { scale: primary ? 0.27 : 0.19, colorfunc: colors(primary ? COLORS.ligand : '#958664') },
        });
      } else if (item.kind === 'HEM') {
        item.model.setStyle({}, {
          stick: { radius: 0.11, colorfunc: colors(primary ? COLORS.heme : '#71657e') },
          sphere: { scale: 0.13, colorfunc: colors(primary ? COLORS.heme : '#71657e') },
        });
        item.model.setStyle({ elem: 'Fe' }, { sphere: { radius: 0.47, color: COLORS.iron } }, true);
        drawCoordination(item.instance);
      } else {
        item.model.setStyle({}, { sphere: { radius: 0.18, color: '#7797ae', opacity: 0.6 } });
      }
    }
    if (state.view === 'contacts') {
      const { atomA, atomB, distance, historicalId } = activeMeasurement;
      viewer.addStyle(byIds([atomA.id, atomB.id]), {
        sphere: { radius: 0.34, colorfunc: colors(COLORS.protein) },
      });
      viewer.addCylinder({
        start: point(atomA), end: point(atomB), radius: 0.045, color: COLORS.measure,
        dashed: true, dashLength: 0.13, gapLength: 0.12, fromCap: true, toCap: true,
      });
      if (state.showLabels) {
        label(historicalId + ' · ' + atomA.label_atom_id, point(atomA), { x: 14, y: -20 });
        label('Ibuprofen · ' + atomB.label_atom_id, point(atomB), { x: 14, y: 24 });
        label(formatDistance(distance) + ' Å', center([atomA, atomB]), { x: 0, y: -34 }, true);
      }
    } else if (state.showLabels) {
      const ligand = selectedLigand();
      label('S-Ibuprofen', center(ligand), { x: 18, y: -22 }, true);
      if (overview) {
        const heme = getInstance(reference.topology, 'HEM', state.chain);
        label('Häm', center(heme.atoms), { x: 12, y: 14 });
      } else {
        const contacts = getContactMeasurements(reference.structure, reference.mapping, reference.topology, state.chain);
        label('Arg120', point(contacts[0].atomA), { x: -82, y: -25 });
        label('Tyr355', point(contacts[1].atomA), { x: 14, y: 34 });
      }
    }
  }

  function applyDefaultCamera() {
    viewer.setView([0, 0, 0, 0, 0, 0, 0, 1]);
    if (state.view === 'overview') {
      viewer.zoomTo({ properties: { coxKind: 'protein' } });
      viewer.rotate(-18, 'x');
      viewer.rotate(28, 'y');
      viewer.zoom(0.93);
    } else {
      let focus = selectedLigand();
      if (state.view === 'contacts') {
        const hotspot = getHotspots(reference.mapping, state.chain)
          .find((h) => h.historical_id === activeMeasurement.historicalId);
        focus = [...focus, ...hotspot.atom_ids.filter((id) => loadedIds.has(id)).map((id) => rawById.get(id))];
      } else {
        const contactAtoms = getContactMeasurements(reference.structure, reference.mapping, reference.topology, state.chain)
          .slice(0, 2).map((m) => m.atomA);
        focus = [...focus, ...contactAtoms];
      }
      viewer.zoomTo(byIds(focus.map((atom) => atom.id)));
      viewer.rotate(-15, 'x');
      viewer.rotate(18, 'y');
      viewer.zoom(state.view === 'contacts' ? 0.76 : 0.64);
    }
    viewer.setSlab(-150, 150);
    defaultView = [...viewer.getView()];
  }

  function setReference(data) {
    if (data?.structure?.source_frame?.id !== '4ph9:deposited'
      || data?.topology?.source_frame_id !== '4ph9:deposited') {
      throw new Error('Die Referenzdateien verwenden keinen gemeinsamen Original-Koordinatenrahmen.');
    }
    reference = data;
    rawById = new Map(data.structure.atoms.map((atom) => [atom.id, atom]));
    proteinCache = new Map(['A', 'B'].map((chain) => {
      const atoms = selectAtoms(data.structure, { chain }).filter((atom) => atom.group === 'ATOM');
      return [chain, makeProteinSpecs(atoms, mol.Parsers.pdb)];
    }));
    modelKey = '';
    state = null;
    restoredViewport = null;
  }

  function renderState(nextState) {
    requireReady();
    const next = checkedState({ ...INITIAL_STATE, ...nextState });
    const nextCameraKey = next.chain + ':' + next.view + ':' + (next.view === 'contacts' ? next.contactId : '');
    const oldCameraKey = state && state.chain + ':' + state.view + ':' + (state.view === 'contacts' ? state.contactId : '');
    const previousView = state ? [...viewer.getView()] : null;
    const nextModelKey = [next.chain, next.showPartner, next.showWater].join(':');
    state = next;
    activeMeasurement = getContactMeasurements(reference.structure, reference.mapping, reference.topology, state.chain)
      .find((measurement) => measurement.id === state.contactId);
    if (!activeMeasurement) throw new Error('Unbekanntes Messpunktpaar.');
    if (modelKey !== nextModelKey) {
      rebuildModels(state);
      modelKey = nextModelKey;
    }
    applyStyles();
    if (nextCameraKey !== oldCameraKey) {
      restoredViewport = null;
      applyDefaultCamera();
    }
    else if (previousView) viewer.setView(previousView);
    viewer.render();
    return getDiagnostics();
  }

  function resetView() {
    requireReady();
    if (!state) return;
    restoredViewport = null;
    applyDefaultCamera();
    viewer.render();
    return [...defaultView];
  }

  function rotate(direction) {
    requireReady();
    const rotation = { left: [-15, 'y'], right: [15, 'y'], up: [-15, 'x'], down: [15, 'x'] }[direction];
    if (!rotation) throw new Error('Unbekannte Drehrichtung.');
    restoredViewport = null;
    viewer.rotate(...rotation);
    viewer.render();
  }

  function zoom(factor) {
    requireReady();
    if (!Number.isFinite(factor) || factor <= 0) throw new Error('Ungültiger Zoomfaktor.');
    restoredViewport = null;
    viewer.zoom(factor);
    viewer.render();
  }

  function resize() {
    if (!destroyed && !contextLost && !exportInProgress) viewer.resize().render();
  }

  function liveViewport() {
    // These are the same CSS dimensions used by the pinned GLViewer's resize().
    return checkedViewport({ width: element.offsetWidth, height: element.offsetHeight });
  }

  function getViewSnapshot() {
    requireReady();
    if (!state) throw new Error('Es ist noch keine Referenzansicht ausgewählt.');
    const camera = [...viewer.getView()];
    // A restored camera carries its source frame across different browser sizes.
    // Direct pointer interactions also invalidate that frame once the camera moves.
    if (restoredViewport && camera.some((value, index) => value !== restoredViewport.camera[index])) {
      restoredViewport = null;
    }
    return validateViewSnapshot({
      camera, state,
      viewport: restoredViewport ? restoredViewport.viewport : liveViewport(),
    });
  }

  function restoreViewSnapshot(value) {
    requireReady();
    const snapshot = validateViewSnapshot(value);
    renderState(snapshot.state);
    viewer.setView(snapshot.camera);
    viewer.render();
    restoredViewport = { camera: [...snapshot.camera], viewport: { ...snapshot.viewport } };
    return getViewSnapshot();
  }

  /**
   * Render real 3Dmol pixels at a larger resolution and letterbox them into the
   * requested PNG. Source viewport + camera determine the same molecular crop,
   * including after restoration on a differently sized screen. GPU rasterization
   * and fonts can differ across browsers; bit-identical pixels are not promised.
   * No source atom, global DPR setting or camera orientation is changed.
   */
  function exportImage({ width = 2400, height = 1800, sourceViewport, background = COLORS.background } = {}) {
    requireReady();
    if (exportInProgress) throw new Error('Ein Bildexport läuft bereits.');
    if (![width, height].every((value) => Number.isInteger(value) && value >= 64 && value <= 4096)
      || width * height > 16777216 || typeof background !== 'string' || !/^#[0-9a-f]{6}$/i.test(background)) {
      throw new Error('Die Bildgröße oder Hintergrundfarbe ist ungültig.');
    }
    const snapshot = getViewSnapshot();
    const frame = sourceViewport === undefined ? snapshot.viewport : checkedViewport(sourceViewport);
    const liveSize = liveViewport();
    const sourceCanvas = viewer.getCanvas();
    const context = viewer.getRenderer()?.getContext();
    const requireContext = () => {
      requireReady();
      if (!context || context.isContextLost?.() || !sourceCanvas || !sourceCanvas.width || !sourceCanvas.height) {
        throw new Error('Für den Bildexport ist ein aktiver WebGL-Kontext erforderlich.');
      }
    };
    requireContext();
    const ownerDocument = sourceCanvas.ownerDocument || element.ownerDocument;
    const output = ownerDocument?.createElement('canvas');
    const compose = output?.getContext('2d', { willReadFrequently: true });
    if (!compose) throw new Error('Der Browser kann keine PNG-Abbildung erzeugen.');
    output.width = width;
    output.height = height;
    const scale = Math.min(width / frame.width, height / frame.height);
    const renderWidth = Math.max(1, Math.floor(frame.width * scale));
    const renderHeight = Math.max(1, Math.floor(frame.height * scale));
    const dpr = ownerDocument.defaultView?.devicePixelRatio || 1;
    if (!Number.isFinite(dpr) || dpr <= 0 || dpr > 16) throw new Error('Die Bildschirmauflösung ist ungültig.');
    const originalCss = sourceCanvas.style.cssText;
    exportInProgress = true;
    try {
      viewer.setWidth(renderWidth / dpr);
      viewer.setHeight(renderHeight / dpr);
      viewer.setBackgroundColor(background);
      labelScale = renderHeight / dpr / frame.height;
      applyStyles();
      viewer.setView(snapshot.camera);
      viewer.render();
      // The library flushes any pending pointer render before capturing pixels.
      const capture = viewer.pngURI();
      requireContext();
      if (typeof capture !== 'string' || !capture.startsWith('data:image/png;base64,')
        || Math.abs(sourceCanvas.width - renderWidth) > 1 || Math.abs(sourceCanvas.height - renderHeight) > 1) {
        throw new Error('Die 3D-Ansicht konnte nicht in der angeforderten Auflösung ausgegeben werden.');
      }
      compose.fillStyle = background;
      compose.fillRect(0, 0, width, height);
      compose.drawImage(sourceCanvas, Math.floor((width - renderWidth) / 2), Math.floor((height - renderHeight) / 2),
        renderWidth, renderHeight);
      // Do not report a background-only or empty WebGL frame as a useful image.
      const pixels = compose.getImageData(0, 0, width, height).data;
      const rgb = [1, 3, 5].map((at) => parseInt(background.slice(at, at + 2), 16));
      let visible = false;
      for (let index = 0; index < pixels.length; index += 4) {
        if (pixels[index + 3] > 0 && rgb.some((value, channel) => Math.abs(pixels[index + channel] - value) > 3)) {
          visible = true;
          break;
        }
      }
      if (!visible) throw new Error('Der Bildausschnitt enthält keine sichtbare Struktur. Bitte die Ansicht zurücksetzen.');
      const png = output.toDataURL('image/png');
      if (!png.startsWith('data:image/png;base64,')) throw new Error('Der PNG-Export ist fehlgeschlagen.');
      return png;
    } finally {
      labelScale = 1;
      try {
        if (!destroyed && !contextLost) {
          viewer.setWidth(liveSize.width);
          viewer.setHeight(liveSize.height);
          viewer.setBackgroundColor(COLORS.background);
          applyStyles();
          viewer.setView(snapshot.camera);
          viewer.render();
        }
      } finally {
        sourceCanvas.style.cssText = originalCss;
        exportInProgress = false;
      }
    }
  }

  function getDiagnostics() {
    return {
      library: '3Dmol.js', libraryVersion: mol.buildInfo?.version || '3.0.0',
      rendererPath: 'onscreen-grid-1x1',
      sourceFrameId: '4ph9:deposited', displayedAtomCount: loadedIds.size,
      loadedAtomCount: loadedIds.size, sourceAtomCount: reference?.structure.atoms.length || 0,
      maxCoordinateDeltaAngstrom: maxCoordinateDelta,
      state: state ? { ...state } : null,
      view: viewer.getView().slice(), defaultView: defaultView?.slice() || null,
      activeMeasurement: activeMeasurement ? {
        id: activeMeasurement.id, atomAId: activeMeasurement.atomA.id,
        atomBId: activeMeasurement.atomB.id, distanceAngstrom: activeMeasurement.distance,
      } : null,
      loadedInstances: models.filter((m) => m.instance).map((m) => m.instance.instance_id),
      coordinateTransformApplied: false, contextLost, destroyed,
    };
  }

  function destroy() {
    if (destroyed) return;
    canvas?.removeEventListener('webglcontextlost', handleContextLost);
    viewer.destroy();
    destroyed = true;
  }

  return {
    setReference, renderState, resetView, rotate, zoom, resize, getDiagnostics, destroy,
    getViewSnapshot, restoreViewSnapshot, exportImage,
  };
}
