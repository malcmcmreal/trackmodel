import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation } from '../src/physics/simulation.js';
import { Slice } from '../src/physics/slice.js';
import { HexPrismGrain } from '../src/physics/grain.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

test('slice cross-section areas', () => {
  const g = new HexPrismGrain({ width: 100, length: 200 });
  const prism = new Slice(g, { angle: 0, margin: 0 });
  close(prism.fullArea, 2 * g.circumradius * 200, 1e-6, 'central prism-parallel slice');
  const basal = new Slice(g, { angle: 90, margin: 0 });
  close(basal.fullArea, g.volume / 200, 1e-6, 'basal slice = hexagon');
  const inset = new Slice(g, { angle: 0, margin: 10 });
  assert.ok(inset.area < prism.fullArea);
  const off = new Slice(g, { angle: 0, offset: 200 });
  assert.equal(off.outline.length, 0, 'plane outside the grain');
});

test('slice age on a prism face matches the Ketcham pooled age', () => {
  for (const path of [
    [{ t: 31.4, T: 20 }, { t: 0, T: 20 }],
    [{ t: 100, T: 120 }, { t: 0, T: 20 }],
  ]) {
    const sim = new Simulation({ uMean: 100, uSd: 0, width: 300, length: 400 }).runPath(path);
    const r = new Slice(sim.grain, { angle: 0 }).analyse(sim, sim.snapshot());
    const pooled = sim.statsAt().age;
    close(r.age, pooled, 3 * r.ageErr, `slice age for ${JSON.stringify(path)}`);
  }
});

test('unannealed semi-tracks average about half a full track', () => {
  const sim = new Simulation({ uMean: 500, uSd: 0, width: 300, length: 300 }).runPath([{ t: 0.5, T: 0 }, { t: 0, T: 0 }]);
  const r = new Slice(sim.grain, { angle: 0 }).analyse(sim, sim.snapshot());
  // For lengths l weighted by |cos ψ|, the semi-track is uniform on (0, l):
  // mean ≈ l/2 ≈ 8.1 µm for Durango
  close(r.meanSemiLength, 8.1, 0.4, 'mean semi-track length');
  assert.ok(r.semis.every((s) => s.depth >= -1e-6 && s.projected <= s.length + 1e-6));
});

test('surface U on the slice tracks the U field', () => {
  const sim = new Simulation({ uMean: 30, uSd: 10, seed: 3 });
  const s = new Slice(sim.grain, { angle: 0 });
  close(s.meanU(sim.uField), sim.uField.meanPpm, 2, 'slice U ~ grain U');
});

test('zircon and monazite grains are tetragonal prisms', async () => {
  const { Simulation } = await import('../src/physics/simulation.js');
  for (const mineral of ['zircon', 'monazite']) {
    const sim = new Simulation({ mineral, width: 100, length: 200, seed: 1 });
    const g = sim.grain;
    assert.equal(g.sides, 4);
    close(g.volume, 100 * 100 * 200, 1e-9, `${mineral} volume`);
    // prism-parallel central slice is a 100 × 200 rectangle; basal slice a 100 × 100 square
    close(new Slice(g, { angle: 0, margin: 0 }).fullArea, 100 * 200, 1e-6, `${mineral} prism slice`);
    close(new Slice(g, { angle: 90, margin: 0 }).fullArea, 100 * 100, 1e-6, `${mineral} basal slice`);
    assert.ok(g.contains([49, 49, 0]) && !g.contains([51, 0, 0]));
    close(g.extentAlong([1, 0, 0]), 50, 1e-9, 'extent');
  }
  assert.equal(new Simulation({ mineral: 'apatite', seed: 1 }).grain.sides, 6);
});
