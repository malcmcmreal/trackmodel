import test from 'node:test';
import assert from 'node:assert/strict';
import * as M from '../src/physics/monazite.js';
import { Simulation } from '../src/physics/simulation.js';
import { Slice } from '../src/physics/slice.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

const tempFor = (r, tMyr) => {
  let lo = -150;
  let hi = 300;
  for (let k = 0; k < 80; k++) {
    const m = (lo + hi) / 2;
    if (M.rMonazite(tMyr, m) > r) lo = m;
    else hi = m;
  }
  return lo;
};

test('Jones et al. (2021) Table 4 MPAZ limits, fanning model T0 = ∞', () => {
  close(tempFor(0.95, 1), -64.3, 0.5, 'r=0.95, 1 Myr');
  close(tempFor(0.95, 10), -71.12, 0.5, 'r=0.95, 10 Myr');
  close(tempFor(0.5, 1), 157.33, 0.5, 'r=0.5, 1 Myr');
  close(tempFor(0.5, 10), 143.26, 0.5, 'r=0.5, 10 Myr');
});

test('monazite equivalent time inverts the isothermal model and stepping is consistent', () => {
  for (const T of [0, 50, 150]) {
    const r = M.rMonazite(3, T);
    close(M.equivalentTimeMonazite(r, T), 3, 1e-6 * 3, `T=${T}`);
  }
  const a = new M.MonaziteAnnealer();
  for (let k = 0; k < 20; k++) a.step(20 - k, 1, 40);
  close(a.rmr[0], M.rMonazite(20, 40), 1e-9, 'stepped = isothermal');
});

test('monazite grain: track rate, lengths, and slice age', () => {
  const path = [{ t: 20, T: 20 }, { t: 0, T: 20 }];
  const sim = new Simulation({ mineral: 'monazite', monaziteModel: 'jones2021', uMean: 1000, uSd: 0, width: 150, length: 150, seed: 4 }).runPath(path);
  close(sim.n, sim.expectedFissions(20, 0), 4 * Math.sqrt(sim.n), 'Poisson count');
  const st = Simulation.confinedStats(sim.snapshot());
  // Tracks at 20 °C reach r ≈ 0.76 within ~10 Myr, so MTL ≈ 8 µm
  assert.ok(st.mtl > 7.5 && st.mtl < 9, `MTL ${st.mtl}`);
  const r = new Slice(sim.grain, { angle: 0 }).analyse(sim, sim.snapshot());
  close(r.age, sim.statsAt().age, 3 * r.ageErr, 'slice age vs pooled age');
  assert.ok(sim.statsAt().age < 20 * 0.85, 'low-temperature annealing reduces the age');
});

test('monazite resets at high temperature', () => {
  const sim = new Simulation({ mineral: 'monazite', uMean: 1000 }).runPath([{ t: 10, T: 180 }, { t: 0, T: 180 }]);
  assert.equal(sim.statsAt().confined, 0);
  assert.ok(sim.statsAt().age < 0.05);
});

test('monazite closure temperature is below ~55 °C (Jones et al.: < 50 °C)', () => {
  const L = Math.log(2) / 4.4683e3;
  for (const rate of [1, 10]) {
    const t0 = 200 / rate;
    const sim = new Simulation({ mineral: 'monazite', monaziteModel: 'jones2021', uMean: 10 }).runPath([{ t: t0, T: 200 }, { t: 0, T: 0 }], { maxDt: t0 / 2000, maxDT: 0.5 });
    const tc = sim.statsAt().age * rate;
    assert.ok(tc > 30 && tc < 55, `TC at ${rate} °C/Myr = ${tc}`);
  }
});

test('KTB refit reproduces the KTB borehole mean lengths (Nakajima et al. 2026)', () => {
  const ktb = [[8.75, 9.56, 0.48], [31.6, 8.74, 0.34], [33.8, 8.99, 0.28], [51.9, 8.12, 0.64], [61.6, 7.43, 0.59], [71.6, 6.62, 0.76], [81.7, 5.5, 0.77]];
  for (const [T, L, ci] of ktb) {
    const l = M.rMonazite(50, T, M.KTB2026_FA) * 10.6;
    assert.ok(Math.abs(l - L) <= ci, `T=${T}: model ${l.toFixed(2)} vs ${L} ± ${ci}`);
    close(M.equivalentTimeMonazite(l / 10.6, T, M.KTB2026_FA), 50, 1e-6 * 50, `teq T=${T}`);
  }
});
