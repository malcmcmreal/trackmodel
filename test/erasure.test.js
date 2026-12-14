import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Simulation } from '../src/physics/simulation.js';

const run = (A, tau) => {
  const s = new Simulation({ mineral: 'monazite', uMean: 1000, uSd: 0, trackScale: 50, seed: 1, trackLifetime: tau });
  s.runPath([{ t: A, T: 20 }, { t: 0, T: 20 }]);
  return s.statsAt();
};

test('track erasure caps monazite ages near the lifetime', () => {
  const off = run(300, 0);
  const on = run(300, 10);
  assert.ok(off.age > 100);
  assert.ok(on.age > 3 && on.age < 8, `age ${on.age}`);
  // survivors are young, so lengths are not shorter than without erasure
  assert.ok(on.mtl >= off.mtl - 0.05);
  // a long hold and a short one give about the same age
  assert.ok(Math.abs(run(60, 10).age - on.age) < 1);
});
