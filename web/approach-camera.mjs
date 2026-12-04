/** Camera-only framing for the optional illustrative close-up. No atom moves. */
export const APPROACH_CAMERA_LABELS = Object.freeze({
  context: 'Protein und Umgebung', closeup: 'Bindungstasche nah',
});

export function checkedApproachCamera(value) {
  if (!Object.hasOwn(APPROACH_CAMERA_LABELS, value)) throw new Error('Unbekannte Animationsansicht.');
  return value;
}

/**
 * Fit projected endpoints and anchors into a viewport with room for sticks,
 * labels and the persistent illustration caption. A straight rigid translation
 * stays inside the convex bounds of its start/end coordinates at every frame.
 */
export function closeupZoomFactor(points, center, width, height) {
  if (!Array.isArray(points) || !points.length
    || ![center, ...points].every((p) => p && Number.isFinite(p.x) && Number.isFinite(p.y))
    || !Number.isFinite(width) || !Number.isFinite(height) || width <= 0 || height <= 0) {
    throw new Error('Die Nahansicht benötigt eine sichtbare Bildfläche.');
  }
  const halfWidth = Math.max(...points.map((p) => Math.abs(p.x - center.x)));
  const halfHeight = Math.max(...points.map((p) => Math.abs(p.y - center.y)));
  const availableX = width / 2 - Math.min(140, width * .2);
  const availableY = height / 2 - Math.min(90, height * .2);
  return Math.min(2.4, availableX / Math.max(halfWidth, 1), availableY / Math.max(halfHeight, 1));
}

export function closeupApproachCamera(viewer, element, coordinates, contextCamera) {
  if (!coordinates.length || coordinates.some((xyz) => !Array.isArray(xyz)
    || xyz.length !== 3 || !xyz.every(Number.isFinite))) {
    throw new Error('Die Nahansicht enthält ungültige Rahmenpunkte.');
  }
  viewer.setView(contextCamera);
  // The actual pinned viewer's projection handles its orthographic field of
  // view and aspect ratio. Include a small molecular envelope around each atom.
  const envelope = coordinates.flatMap((xyz) => [0, 1, 2].flatMap((axis) => [-.6, .6].map((delta) => {
    const p = [...xyz]; p[axis] += delta;
    return { x: p[0], y: p[1], z: p[2] };
  })));
  const center = viewer.modelToScreen({ x: -contextCamera[0], y: -contextCamera[1], z: -contextCamera[2] });
  const projected = viewer.modelToScreen(envelope);
  const factor = closeupZoomFactor(projected, center, element.offsetWidth, element.offsetHeight);
  viewer.zoom(factor);
  return [...viewer.getView()];
}
