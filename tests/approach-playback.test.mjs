import test from 'node:test';
import assert from 'node:assert/strict';
import { createApproachPlayback, APPROACH_DURATION_MS } from '../web/approach-playback.mjs';

function harness(overrides = {}) {
  let time = 0, next = 0;
  const pending = new Map(), frames = [], phases = [], finished = [], errors = [];
  const clock = createApproachPlayback({
    requestFrame: (fn) => { pending.set(++next, fn); return next; },
    cancelFrame: (id) => pending.delete(id), now: () => time,
    onFrame: (p) => frames.push(p), onChange: (s) => phases.push(s.phase),
    onFinish: () => finished.push(time), onError: (error) => errors.push(error), ...overrides,
  });
  const advance = (ms, render = true) => {
    time += ms;
    if (render) { const callbacks = [...pending.values()]; pending.clear(); callbacks.forEach((cb) => cb()); }
  };
  return { clock, pending, frames, phases, finished, errors, advance };
}

test('no automatic start; an explicit start reaches the exact endpoint once', () => {
  const h = harness();
  assert.equal(h.pending.size, 0);
  h.clock.start(); h.advance(APPROACH_DURATION_MS / 2);
  assert.equal(h.clock.getState().progress, .5);
  h.advance(APPROACH_DURATION_MS);
  assert.deepEqual(h.clock.getState(), { phase: 'complete', progress: 1, active: false });
  assert.equal(h.frames.at(-1), 1); assert.equal(h.finished.length, 1);
  h.advance(50000); assert.equal(h.finished.length, 1); assert.equal(h.pending.size, 0);
});

test('pause and resume exclude hidden-tab or deliberate pause duration', () => {
  const h = harness(); h.clock.start(); h.advance(2100); h.clock.pause();
  assert.equal(h.clock.getState().phase, 'paused');
  const progress = h.clock.getState().progress;
  h.advance(60000); assert.equal(h.clock.getState().progress, progress);
  assert.equal(h.pending.size, 0);
  h.clock.resume(); h.advance(700);
  assert.ok(Math.abs(h.clock.getState().progress - .4) < 1e-12);
  h.clock.pause(); h.clock.finish();
  assert.equal(h.frames.at(-1), 1); assert.equal(h.finished.length, 1);
});

test('source switch cancellation ignores an already queued stale callback', () => {
  const h = harness(); h.clock.start();
  const stale = [...h.pending.values()][0];
  h.clock.stop(); h.advance(5000, false); stale();
  assert.equal(h.clock.getState().phase, 'idle'); assert.equal(h.frames.length, 1);
  assert.equal(h.finished.length, 0); assert.equal(h.pending.size, 0);
  h.clock.start(); h.advance(700); assert.equal(h.clock.getState().progress, .1);
});

test('repeat starts at zero and drawing failure stops all future frames', () => {
  const h = harness(); h.clock.start(); h.clock.finish(); h.clock.start();
  assert.equal(h.frames.at(-1), 0); assert.equal(h.clock.getState().phase, 'running');
  h.clock.stop();
  const failure = new Error('context lost');
  const broken = harness({ onFrame: () => { throw failure; } });
  broken.clock.start(); assert.equal(broken.clock.getState().phase, 'idle');
  assert.deepEqual(broken.errors, [failure]); assert.equal(broken.pending.size, 0);
});
