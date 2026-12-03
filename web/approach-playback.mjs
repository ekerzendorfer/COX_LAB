/** Explicit, pausable illustration clock. Its time is playback time, not molecular time. */
export const APPROACH_DURATION_MS = 7000;

export function createApproachPlayback({
  duration = APPROACH_DURATION_MS,
  requestFrame = (callback) => globalThis.requestAnimationFrame(callback),
  cancelFrame = (id) => globalThis.cancelAnimationFrame(id),
  now = () => globalThis.performance.now(),
  onFrame = () => {}, onChange = () => {}, onFinish = () => {}, onError = () => {},
} = {}) {
  if (!Number.isFinite(duration) || duration <= 0) throw new Error('Ungültige Wiedergabedauer.');
  let phase = 'idle', elapsed = 0, startedAt = 0, handle = null, generation = 0;
  const getState = () => ({ phase, progress: elapsed / duration, active: phase === 'running' || phase === 'paused' });
  const clearFrame = () => {
    generation++;
    if (handle !== null) cancelFrame(handle);
    handle = null;
  };
  const notify = () => onChange(getState());

  function fail(error) {
    clearFrame(); phase = 'idle'; elapsed = 0;
    onError(error);
    notify();
  }
  function complete() {
    clearFrame(); elapsed = duration; phase = 'complete';
    onFrame(1);
    onFinish();
    notify();
  }
  function queue() {
    const token = generation;
    handle = requestFrame(() => {
      if (token !== generation || phase !== 'running') return;
      handle = null;
      try {
        const time = now();
        elapsed = Math.min(duration, elapsed + Math.max(0, time - startedAt));
        startedAt = time;
        if (elapsed === duration) { complete(); return; }
        onFrame(elapsed / duration);
        queue();
      } catch (error) { fail(error); }
    });
  }
  function start() {
    clearFrame(); elapsed = 0; startedAt = now(); phase = 'running';
    try { onFrame(0); notify(); queue(); }
    catch (error) { fail(error); }
  }
  function pause() {
    if (phase !== 'running') return;
    clearFrame();
    try {
      elapsed = Math.min(duration, elapsed + Math.max(0, now() - startedAt));
      if (elapsed === duration) { complete(); return; }
      phase = 'paused'; onFrame(elapsed / duration); notify();
    } catch (error) { fail(error); }
  }
  function resume() {
    if (phase !== 'paused') return;
    startedAt = now(); phase = 'running';
    try { notify(); queue(); }
    catch (error) { fail(error); }
  }
  function finish() {
    if (!getState().active) return;
    try { complete(); } catch (error) { fail(error); }
  }
  function stop() {
    clearFrame(); phase = 'idle'; elapsed = 0; notify();
  }
  return Object.freeze({ start, pause, resume, finish, stop, getState });
}
