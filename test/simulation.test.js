import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation } from '../src/physics/simulation.js';
import { HexPrismGrain } from '../src/physics/grain.js';
import { EtchEfficiency } from '../src/physics/etching.js';
import * as A from '../src/physics/annealing.js';
import { makeRng, randomDirection } from '../src/physics/random.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

test('hexagonal prism volume and clipping', () => {
  const g = new HexPrismGrain({ width: 100, length: 200 });
  close(g.volume, (Math.sqrt(3) / 2) * 100 * 100 * 200, 1e-6);
  const rng = makeRng(3);
  for (let i = 0; i < 500; i++) {
    const p = g.randomPoint(rng);
    const d = randomDirection(rng);
    const [s0, s1] = g.clipLine(p, d);
    assert.ok(s0 <= 0 && s1 >= 0);
    for (const s of [s0, s1]) {
      const q = p.map((x, a) => x + s * d[a] * 0.999999);
      assert.ok(g.contains(q), 'clipped end inside grain');
    }
  }
});

test('uranium field follows the requested normal distribution', () => {
  const sim = new Simulation({ uMean: 20, uSd: 5, voxel: 5, seed: 7 });
  close(sim.uField.meanPpm, 20, 0.3, 'mean ppm');
  const v = Array.from(sim.uField.values);
  const m = v.reduce((a, b) => a + b, 0) / v.length;
  const sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / v.length);
  close(sd, 5, 0.3, 'sd ppm');
});

test('number of tracks matches the spontaneous fission rate', () => {
  const sim = new Simulation({ uMean: 30, uSd: 0, seed: 11 }).runPath([{ t: 50, T: 20 }, { t: 0, T: 20 }]);
  const expected = sim.expectedFissions(50, 0);
  // 30 ppm, ~1.73e6 µm^3 grain, 50 Myr: about 1,800 fissions
  assert.ok(expected > 1500 && expected < 2200, `expected ${expected}`);
  close(sim.n, expected, 4 * Math.sqrt(expected), 'Poisson count');
});

test('etch efficiency reproduces the Ketcham (2000) density curve', () => {
  const e = new EtchEfficiency(A.initialLengthsFromDpar(1.83).l0c);
  close(e.geometric(1), 1, 1e-9);
  for (let rc = 0.66; rc <= 1; rc += 0.02) {
    const modelled = e.geometric(rc) * e.efficiency(rc);
    close(modelled, A.densityFromRc(rc), 0.07, `rc=${rc.toFixed(2)}`);
  }
  // non-increasing as rc falls
  for (let rc = 0.56; rc < 1; rc += 0.01) assert.ok(e.efficiency(rc) <= e.efficiency(rc + 0.01) + 1e-12);
});

test('simulated confined MTL agrees with the Ketcham population model', () => {
  const paths = [
    [{ t: 31.4, T: 20 }, { t: 0, T: 20 }],
    [{ t: 100, T: 120 }, { t: 0, T: 20 }],
  ];
  for (const p of paths) {
    const sim = new Simulation({ uMean: 60, seed: 5 }).runPath(p);
    const st = Simulation.confinedStats(sim.snapshot());
    const ref = A.modelPath(p);
    close(st.mtl, ref.mtl, 0.4, `MTL for ${JSON.stringify(p)}`);
  }
});

test('snapshots of earlier steps are reproduced exactly when scrubbing back', () => {
  const sim = new Simulation({ uMean: 30, seed: 2 });
  const path = A.discretisePath([{ t: 40, T: 20 }, { t: 20, T: 100 }, { t: 0, T: 20 }]);
  let mid;
  path.forEach((s, k) => {
    sim.advance(s.tStart, s.dt, s.T);
    if (k === 30) mid = sim.snapshot();
  });
  const again = sim.snapshot(30);
  assert.equal(again.count, mid.count);
  assert.deepEqual(Array.from(again.length), Array.from(mid.length));
  assert.deepEqual(Array.from(again.etchable), Array.from(mid.etchable));
});

test('etchant choice changes the Dpar scale but not the Durango kinetics', () => {
  const a = new Simulation({ etchant: '5.5M' });
  const b = new Simulation({ etchant: '5.0M' });
  close(b.options.dpar, 1.71, 0.01, 'Durango Dpar at 5.0 M');
  close(a.kinetics.rmr0, b.kinetics.rmr0, 1e-9);
  close(a.kinetics.l0c, b.kinetics.l0c, 1e-9);
  // The same measured Dpar means different kinetics under the two etchants
  const k55 = A.kineticsFromDpar(2.5, '5.5M');
  const k50 = A.kineticsFromDpar(2.5, '5.0M');
  close(k50.dpar55, 2.559, 0.001, '5.0 M Dpar on the 5.5 M scale');
  assert.ok(k50.rmr0 < k55.rmr0, 'a larger 5.5 M equivalent Dpar gives a smaller rmr0');
});

test('statsAt agrees with snapshot-based statistics and the population age', () => {
  const p = [{ t: 100, T: 120 }, { t: 0, T: 20 }];
  const sim = new Simulation({ uMean: 30, seed: 4 }).runPath(p);
  const st = sim.statsAt();
  const fromSnap = Simulation.confinedStats(sim.snapshot());
  close(st.mtl, fromSnap.mtl, 0.02, 'MTL'); // snapshot stores rc as float32
  close(st.confined, fromSnap.count, Math.max(2, fromSnap.count * 0.01), 'confined count');
  close(st.age, A.modelPath(p).age, 1e-3, 'pooled age'); // history stored as float32
});

test('l0 override is used for track lengths', () => {
  const run = (l0c) => {
    const sim = new Simulation({ l0c, uMean: 1000, seed: 9 }).runPath([{ t: 1, T: 0 }, { t: 0, T: 0 }]);
    const s = sim.snapshot();
    let sum = 0;
    let n = 0;
    for (let i = 0; i < s.count; i++) if (s.theta[i] < 15 && s.fullLength[i] > 0) { sum += s.fullLength[i]; n++; }
    return { sim, mean: sum / n };
  };
  const a = run(17);
  const b = run(null);
  assert.equal(a.sim.kinetics.l0c, 17);
  close(a.mean - b.mean, 17 - b.sim.kinetics.l0c, 0.15, 'low-angle tracks lengthen by the l0 difference');
});

test('unannealed tracks have the natural length spread', () => {
  const sim = new Simulation({ uMean: 1000, seed: 12 }).runPath([{ t: 2, T: 0 }, { t: 0, T: 0 }]);
  const s = sim.snapshot();
  const xs = [];
  for (let i = 0; i < s.count; i++) if (s.theta[i] < 25) xs.push(s.fullLength[i]);
  const m = xs.reduce((a, b) => a + b, 0) / xs.length;
  const sd = Math.sqrt(xs.reduce((a, b) => a + (b - m) ** 2, 0) / xs.length);
  close(sd, 0.8, 0.2, 'SD of low-angle unannealed lengths (µm)');
});

test('tracks shorter than the observable limit never show, and short ones collapse', () => {
  const sim = new Simulation({ uMean: 300, width: 200, length: 300, seed: 21, lengthModel: 'geometric' }).runPath(
    [{ t: 100, T: 140 }, { t: 70, T: 100 }, { t: 40, T: 45 }, { t: 25, T: 90 }, { t: 0, T: 15 }],
  );
  const s = sim.snapshot();
  let n = 0;
  let below4 = 0;
  for (let i = 0; i < s.count; i++) {
    if (!s.etchable[i] || !s.confined[i]) continue;
    n++;
    assert.ok(s.fullLength[i] >= 2.18, `track of ${s.fullLength[i]} µm is visible`);
    if (s.fullLength[i] < 4) below4++;
  }
  assert.ok(below4 / n < 0.01, `${below4} of ${n} confined tracks under 4 µm`);
});

test('segmented high-angle tracks leave no separate short group in confined lengths', () => {
  const sim = new Simulation({ uMean: 500, width: 200, length: 300, seed: 3, lengthModel: 'geometric' }).runPath(
    [{ t: 100, T: 170 }, { t: 10, T: 170 }, { t: 0, T: 20 }],
  );
  const s = sim.snapshot();
  let n = 0;
  let short = 0;
  let seg = 0;
  for (let i = 0; i < s.count; i++) {
    if (s.etchable[i] && s.segmented[i]) seg++;
    if (!s.etchable[i] || !s.confined[i]) continue;
    n++;
    if (s.fullLength[i] < 7.5) short++;
  }
  assert.ok(seg > 0, 'some tracks segment');
  assert.ok(short / n < 0.002, `${short} of ${n} confined tracks under 7.5 µm`);
});

test('Ketcham length model reproduces the HeFTy-style population distribution', () => {
  for (const path of [
    [{ t: 100, T: 170 }, { t: 10, T: 170 }, { t: 0, T: 20 }],
    [{ t: 100, T: 120 }, { t: 0, T: 20 }],
    [{ t: 100, T: 140 }, { t: 70, T: 100 }, { t: 40, T: 45 }, { t: 25, T: 85 }, { t: 0, T: 15 }],
  ]) {
    const sim = new Simulation({ uMean: 300, width: 200, length: 300, seed: 8 }).runPath(path);
    const st = Simulation.confinedStats(sim.snapshot());
    const ref = A.modelPath(path);
    close(st.mtl, ref.mtl, 0.1, 'MTL');
    close(st.sd, ref.sdLength, 0.15, 'SD');
  }
});
