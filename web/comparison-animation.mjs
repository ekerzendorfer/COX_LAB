/**
 * Geometry for a deliberately schematic insertion, never a molecular trajectory.
 * Only a rigid translation is used. Original source coordinates are read-only.
 */
export const APPROACH_DURATION_MS = 7000;
export const APPROACH_DISPLACEMENT_ANGSTROM = 12;
export const APPROACH_CLEARANCE_ANGSTROM = 2.2;

const validPoint = (value) => Array.isArray(value) && value.length === 3 && value.every(Number.isFinite);

function checkedCoordinates(coordinates) {
  if (!Array.isArray(coordinates) || !coordinates.length || !coordinates.every(validPoint)) {
    throw new Error('Ungültige Koordinaten für die Veranschaulichung.');
  }
}

/** Fresh coordinates; no accumulation and no rounding, including at the endpoint. */
export function rigidApproachCoordinates(endCoordinates, offset, progress) {
  checkedCoordinates(endCoordinates);
  if (!validPoint(offset) || !Number.isFinite(progress) || progress < 0 || progress > 1) {
    throw new Error('Ungültiger Fortschritt der Veranschaulichung.');
  }
  if (progress === 1) return endCoordinates.map((xyz) => [...xyz]);
  const remaining = 1 - progress * progress * (3 - 2 * progress);
  return endCoordinates.map((xyz) => xyz.map((coordinate, axis) => coordinate + remaining * offset[axis]));
}

/** Distance from a fixed atom to the whole straight display segment. */
function segmentDistanceSquared(point, end, offset) {
  const normSquared = offset.reduce((sum, value) => sum + value * value, 0);
  const fraction = Math.max(0, Math.min(1,
    point.reduce((sum, value, axis) => sum + (value - end[axis]) * offset[axis], 0) / normSquared));
  return point.reduce((sum, value, axis) => sum + (value - end[axis] - fraction * offset[axis]) ** 2, 0);
}

/**
 * Whole residues crossing the drawn corridor are omitted from the open excerpt.
 * This is a display cutaway; it is not a clash-free path through the intact enzyme.
 */
export function sweptResidueIds(proteinAtoms, endCoordinates, offset,
  clearance = APPROACH_CLEARANCE_ANGSTROM) {
  checkedCoordinates(endCoordinates);
  if (!validPoint(offset) || Math.hypot(...offset) === 0 || !Number.isFinite(clearance) || clearance <= 0) {
    throw new Error('Ungültiger Taschenausschnitt.');
  }
  const omitted = new Set();
  for (const atom of proteinAtoms) {
    if (!validPoint(atom.xyz) || typeof atom.label_seq_id !== 'string') {
      throw new Error('Unvollständiger Proteinrest im Taschenausschnitt.');
    }
    if (endCoordinates.some((end) => segmentDistanceSquared(atom.xyz, end, offset) < clearance ** 2)) {
      omitted.add(atom.label_seq_id);
    }
  }
  return omitted;
}

/**
 * Deterministic reference-based layout. Candidate directions lie in the viewing
 * plane approximately, so movement is visible. The drawing direction minimizes
 * omissions in the local excerpt; it does not estimate an entry mechanism.
 */
export function makeApproachPlan(ligandAtoms, pocketAtoms, hotspotAtomIds = []) {
  const endCoordinates = ligandAtoms.map((atom) => atom.xyz);
  checkedCoordinates(endCoordinates);
  const hotspotIds = new Set(hotspotAtomIds);
  const hotspotResidues = new Set(pocketAtoms.filter((atom) => hotspotIds.has(atom.id))
    .map((atom) => atom.label_seq_id));
  let best;
  for (let index = 0; index < 32; index++) {
    // Start with a leftward layout so equivalent candidates have a stable tie break.
    const angle = Math.PI + index * 2 * Math.PI / 32;
    const offset = [Math.cos(angle) * APPROACH_DISPLACEMENT_ANGSTROM,
      Math.sin(angle) * APPROACH_DISPLACEMENT_ANGSTROM, 0];
    const omitted = sweptResidueIds(pocketAtoms, endCoordinates, offset);
    const omittedHotspots = [...omitted].filter((id) => hotspotResidues.has(id)).length;
    const score = omittedHotspots * 100 + omitted.size;
    if (!best || score < best.score) best = { offset, omitted, score };
  }
  return Object.freeze({
    offset: Object.freeze(best.offset),
    lengthAngstrom: APPROACH_DISPLACEMENT_ANGSTROM,
    clearanceAngstrom: APPROACH_CLEARANCE_ANGSTROM,
    pathKind: 'schematic-rigid-translation',
    molecularDynamics: false,
  });
}
