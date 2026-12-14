import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation } from '../src/physics/simulation.js';
import { Slice } from '../src/physics/slice.js';
import { HexPrismGrain, UField } from '../src/physics/grain.js';
import { makeRng } from '../src/physics/random.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

const hexVolume = (apothem, length) => 2 * Math.sqrt(3) * apothem * apothem * length;

test('depth below the surface for concentric and radial zoning', () => {
  const g = new HexPrismGrain({ width: 100, length: 200 });
  const conc = new UField(g, { mean: 10, sd: 0, rng: makeRng(1), zoning: 'coreRim', rim: 50 });
  const rad = new UField(g, { mean: 10, sd: 0, rng: makeRng(1), zoning: 'coreRim', rim: 50, zoneShape: 'radial' });
  close(conc.depth([0, 0, 0]), 50, 1e-9, 'centre');
  close(conc.depth([45, 0, 0]), 5, 1e-9, 'near a prism face');
  close(conc.depth([0, 0, 97]), 3, 1e-9, 'near the basal face');
  close(rad.depth([0, 0, 97]), 50, 1e-9, 'radial zoning ignores basal faces');
  assert.equal(conc.ppmAt([0, 0, 97]), 50);
  assert.equal(rad.ppmAt([0, 0, 97]), 10);
});

test('core–rim mean U is the volume-weighted mean of the zones', () => {
  const sim = new Simulation({ uZoning: 'coreRim', uMean: 10, uRim: 60, uZoneWidth: 10, uSd: 0 });
  const g = sim.grain;
  const V = g.volume;
  const Vc = hexVolume(g.apothem - 10, g.length - 20);
  const expected = (10 * Vc + 60 * (V - Vc)) / V;
  close(sim.uField.meanPpm, expected, 0.02 * expected, 'concentric mean U');

  const rad = new Simulation({ uZoning: 'coreRim', uMean: 10, uRim: 60, uZoneWidth: 10, uSd: 0, uZoneShape: 'radial' });
  const Vr = hexVolume(g.apothem - 10, g.length);
  const expR = (10 * Vr + 60 * (V - Vr)) / V;
  close(rad.uField.meanPpm, expR, 0.02 * expR, 'radial mean U');
});

test('linear and oscillatory profiles', () => {
  const g = new HexPrismGrain({ width: 100, length: 200 });
  const lin = new UField(g, { mean: 40, sd: 0, rng: makeRng(1), zoning: 'linear', rim: 0 });
  close(lin.profileAt(0), 0, 1e-12);
  close(lin.profileAt(25), 20, 1e-12);
  close(lin.profileAt(50), 40, 1e-12);
  const osc = new UField(g, { mean: 5, sd: 0, rng: makeRng(1), zoning: 'oscillatory', rim: 30, width: 8 });
  assert.deepEqual([1, 9, 17, 25].map((d) => osc.profileAt(d)), [30, 5, 30, 5]);
});

test('fission sites follow the zoned U', () => {
  const sim = new Simulation({ uZoning: 'coreRim', uMean: 10, uRim: 60, uZoneWidth: 10, uSd: 0, seed: 4 });
  const rng = makeRng(9);
  const N = 20000;
  let rim = 0;
  for (let i = 0; i < N; i++) if (sim.uField.depth(sim.uField.randomFissionSite(rng)) < 10) rim++;
  const g = sim.grain;
  const Vc = hexVolume(g.apothem - 10, g.length - 20);
  const Vr = g.volume - Vc;
  const expected = (60 * Vr) / (60 * Vr + 10 * Vc);
  close(rim / N, expected, 4 * Math.sqrt((expected * (1 - expected)) / N), 'fraction of fissions in the rim');
});

test('zoning with no contrast matches the unzoned field', () => {
  const a = new Simulation({ uMean: 20, uSd: 4, seed: 5 }).runPath([{ t: 50, T: 60 }, { t: 0, T: 20 }]);
  const b = new Simulation({ uMean: 20, uSd: 4, seed: 5, uZoning: 'coreRim', uRim: 20 }).runPath([{ t: 50, T: 60 }, { t: 0, T: 20 }]);
  // same voxel noise; only the mean differs by voxel-centre vs fine-grid averaging
  close(b.uField.meanPpm, a.uField.meanPpm, 0.2, 'mean U');
  close(b.n, a.n, 0.02 * a.n, 'track count');
});

test('a slice through the core measures core U', () => {
  const sim = new Simulation({ uZoning: 'coreRim', uMean: 10, uRim: 60, uZoneWidth: 8, uSd: 0 });
  // central prism-parallel slice, counting area kept 10 µm from the edges
  const s = new Slice(sim.grain, { angle: 0, margin: 10 });
  close(s.meanU(sim.uField), 10, 1e-9, 'core U');
  assert.ok(sim.uField.meanPpm > 15, 'grain mean includes the rich rim');
});
