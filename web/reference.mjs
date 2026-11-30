/**
 * Pure selections and reviewed geometric measurements for the 4PH9 reference.
 * Returned atoms are the original structure.json objects. Nothing is moved,
 * relabelled, inferred as a chemical bond, or removed from the stored dataset.
 */

const CHAINS = new Set(['A', 'B']);
const DISPLAYED_COMPONENTS = new Set(['IBP', 'HEM']);
const CONTACT_SPECS = Object.freeze([
  Object.freeze({
    id: 'arg120', historicalId: 'Arg120', proteinAtom: 'NH2',
    title: 'Arg120 · Stickstoff–Sauerstoff', kind: 'contact',
    description: 'Der ausgewählte Stickstoff von Arg120 liegt nahe am Sauerstoff der Carboxylgruppe. Der gemessene Abstand allein bestimmt keine Bindungsstärke.',
  }),
  Object.freeze({
    id: 'tyr355', historicalId: 'Tyr355', proteinAtom: 'OH',
    title: 'Tyr355 · Sauerstoff–Sauerstoff', kind: 'contact',
    description: 'Vergleiche den Sauerstoff der OH-Gruppe von Tyr355 mit demselben Sauerstoff des Ibuprofens. Die Messlinie zeigt einen Abstand und keine zusätzliche chemische Bindung.',
  }),
  Object.freeze({
    id: 'ser530', historicalId: 'Ser530', proteinAtom: 'OG',
    title: 'Ser530 · Vergleich', kind: 'comparison',
    description: 'Vergleiche denselben Sauerstoff des Ibuprofens mit der OH-Gruppe von Ser530. Dieses Atompaar liegt weiter auseinander; das bewertet nicht alle möglichen Kontakte dieses Rests.',
  }),
]);

function requireChain(chain) {
  if (!CHAINS.has(chain)) throw new RangeError(`Unbekannte Proteinuntereinheit: ${chain}`);
  return chain;
}

function acceptedAtom(atom) {
  return atom.model === '1' && (atom.alt_id === null || atom.alt_id === 'A');
}

function requireOne(matches, description) {
  if (matches.length !== 1) {
    throw new Error(`${description}: genau ein Eintrag erwartet, ${matches.length} gefunden.`);
  }
  return matches[0];
}

/**
 * Select the active protein, its original IBP/HEM, and optionally its partner
 * and deposited waters. Glycans and other components remain in the source but
 * are not displayed by this introductory viewer. Source order is retained.
 */
export function selectAtoms(structure, { chain = 'A', showPartner = false, showWater = false } = {}) {
  requireChain(chain);
  const selectedChains = showPartner ? CHAINS : new Set([chain]);
  return structure.atoms.filter((atom) => {
    if (!acceptedAtom(atom) || !selectedChains.has(atom.auth_asym_id)) return false;
    if (atom.group === 'ATOM') return selectedChains.has(atom.label_asym_id);
    if (DISPLAYED_COMPONENTS.has(atom.label_comp_id)) return true;
    return showWater && atom.label_comp_id === 'HOH';
  });
}

/** Return the original, unique CCD-backed instance for an auth-chain. */
export function getInstance(topology, componentId, chain = 'A') {
  requireChain(chain);
  if (!DISPLAYED_COMPONENTS.has(componentId)) {
    throw new RangeError(`Nicht unterstützte Komponente: ${componentId}`);
  }
  return requireOne(topology.instances.filter((instance) => (
    instance.component_id === componentId && instance.auth_asym_id === chain && instance.model === '1'
  )), `${componentId} in Untereinheit ${chain}`);
}

/** Return the reviewed mapping rows, without converting historical numbers. */
export function getHotspots(mapping, chain = 'A') {
  requireChain(chain);
  return mapping.hotspots.filter((hotspot) => hotspot.label_asym_id === chain);
}

/**
 * Three fixed, reviewed pairs per chain, measured in the original frame.
 * The chosen carboxyl oxygen is explicitly O2 in A and O1 in B. These source
 * names are never renamed or claimed to establish a protonation state.
 */
export function getContactMeasurements(structure, mapping, topology, chain = 'A') {
  requireChain(chain);
  const byId = new Map(structure.atoms.map((atom) => [atom.id, atom]));
  if (byId.size !== structure.atoms.length) throw new Error('Doppelte Atom-IDs in der Referenz.');
  const ligand = getInstance(topology, 'IBP', chain);
  const oxygenName = chain === 'A' ? 'O2' : 'O1';
  const ligandIds = new Set(ligand.atoms.map((atom) => atom.id));
  const atomB = requireOne(structure.atoms.filter((atom) => (
    ligandIds.has(atom.id) && acceptedAtom(atom) && atom.label_atom_id === oxygenName
    && atom.auth_asym_id === chain && atom.label_asym_id === ligand.label_asym_id
    && atom.label_comp_id === 'IBP'
  )), `Ibuprofen-${oxygenName} in Untereinheit ${chain}`);
  const hotspots = getHotspots(mapping, chain);

  return CONTACT_SPECS.map((spec) => {
    const hotspot = requireOne(hotspots.filter((row) => row.historical_id === spec.historicalId), spec.historicalId);
    if (!hotspot.mapping_unambiguous) throw new Error(`Mehrdeutige Restzuordnung: ${spec.historicalId}`);
    const atomA = requireOne(hotspot.atom_ids.map((id) => byId.get(id)).filter((atom) => (
      atom && acceptedAtom(atom) && atom.label_atom_id === spec.proteinAtom
      && atom.label_asym_id === chain && atom.auth_asym_id === chain
      && atom.auth_seq_id === hotspot.auth_seq_id && atom.label_comp_id === hotspot.residue_name
    )), `${spec.historicalId}-${spec.proteinAtom} in Untereinheit ${chain}`);
    const coords = [...atomA.xyz, ...atomB.xyz];
    if (atomA.xyz.length !== 3 || atomB.xyz.length !== 3 || !coords.every(Number.isFinite)) {
      throw new Error('Ungültige Koordinaten eines Messpunkts.');
    }
    const distance = Math.hypot(...atomA.xyz.map((value, axis) => value - atomB.xyz[axis]));
    return {
      id: spec.id, title: spec.title, description: spec.description,
      atomA, atomB, distance, kind: spec.kind, historicalId: spec.historicalId,
    };
  });
}

/** German numeric display, without a unit; callers append Å explicitly. */
export function formatDistance(distance) {
  if (!Number.isFinite(distance) || distance < 0) throw new RangeError('Ungültiger Atomabstand.');
  return distance.toFixed(2).replace('.', ',');
}
