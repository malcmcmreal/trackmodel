import test from 'node:test';
import assert from 'node:assert/strict';
import * as A from '../src/physics/annealing.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

test('Durango kinetic parameters', () => {
  const rmr0 = A.rmr0FromDpar(1.83);
  close(rmr0, 0.826, 0.001, 'rmr0');
  close(A.kappaFromRmr0(rmr0), 0.214, 0.001, 'kappa');
  const { l0c, l0m } = A.initialLengthsFromDpar(1.83);
  close(l0c, 16.48, 0.01, 'l0c');
  close(l0m, 16.15, 0.01, 'l0m');
  assert.equal(A.rmr0FromDpar(1.5), 0.84);
  assert.equal(A.rmr0FromDpar(5), 0);
});

test('equivalent time is the exact inverse of the isothermal model', () => {
  for (const T of [20, 60, 100, 150, 300]) {
    for (const t of [1e-9, 1e-4, 0.1, 10, 500]) {
      const r = A.rmrIsothermal(t, T);
      if (r >= 1 - 1e-12) continue;
      close(A.equivalentTime(r, T) / t, 1, 1e-9, `T=${T} t=${t}`);
    }
  }
});

test('isothermal annealing is monotonic in time and temperature', () => {
  let prev = 1;
  for (const t of [0.001, 0.01, 0.1, 1, 10, 100]) {
    const r = A.rmrIsothermal(t, 80);
    assert.ok(r < prev);
    prev = r;
  }
  prev = 1;
  for (const T of [0, 40, 80, 120, 160]) {
    const r = A.rmrIsothermal(10, T);
    assert.ok(r < prev);
    prev = r;
  }
});

test('forward cohort stepping matches the classic backward algorithm', () => {
  const paths = [
    [{ t: 100, T: 120 }, { t: 0, T: 20 }],
    [{ t: 100, T: 20 }, { t: 50, T: 90 }, { t: 0, T: 20 }],
    [{ t: 60, T: 20 }, { t: 20, T: 100 }, { t: 0, T: 10 }],
  ];
  for (const p of paths) {
    const r = A.modelPath(p);
    const back = A.presentRmrBackward(r.steps);
    for (let i = 0; i < back.length; i++) {
      close(r.annealer.rc(i), A.rcFromRmr(back[i], r.rmr0, r.annealer.kappa), 0.005, `cohort ${i}`);
    }
  }
});

test('results converge with step size', () => {
  const p = [{ t: 100, T: 20 }, { t: 50, T: 90 }, { t: 0, T: 20 }];
  const a = A.modelPath(p);
  const b = A.modelPath(p, { maxDt: 0.05, maxDT: 0.2 });
  close(a.age / b.age, 1, 0.005, 'age');
  close(a.mtl / b.mtl, 1, 0.005, 'MTL');
});

test('benchmark: Durango apatite at surface temperature since 31.4 Ma', () => {
  // Observed Durango spontaneous MTL ≈ 14.4–14.7 µm, density reduction
  // relative to induced ≈ 0.89 (14.47/16.21; e.g. Green 1988, Ketcham 2000).
  const r = A.modelPath([{ t: 31.4, T: 20 }, { t: 0, T: 20 }]);
  assert.ok(r.mtl > 14.3 && r.mtl < 15.0, `MTL ${r.mtl}`);
  close(r.age / 31.4, 0.90, 0.02, 'density reduction');
});

test('benchmark: partial annealing zone for a 10 Myr isothermal hold', () => {
  const age = (T) => A.modelPath([{ t: 10, T }, { t: 0, T }]).age;
  assert.ok(age(50) > 8, 'little age reduction at 50 °C');
  assert.ok(age(100) > 3 && age(100) < 8, 'partial reset at 100 °C');
  assert.ok(age(130) < 0.5, 'essentially reset by 130 °C');
});

test('density and length conversions', () => {
  assert.equal(A.densityFromRc(1), 1);
  close(A.densityFromRc(0.9), 0.84, 1e-12);
  assert.equal(A.densityFromRc(0.5), 0);
  assert.equal(A.rcFromRmr(0.8, 0.826), 0);
  close(A.rmFromRc(1), 0.997, 0.001);
});

test('track length versus angle to c-axis', () => {
  // Unannealed: ellipse with l(0°) = lc, l(90°) = 1.632 lc − 10.879
  close(A.lengthAtAngle(16.48, 0), 16.48, 1e-9);
  close(A.lengthAtAngle(16.48, 90), 1.632 * 16.48 - 10.879, 1e-9);
  // Length decreases with angle, and high-angle tracks shorten fastest
  for (const lc of [16, 13, 11]) {
    let prev = Infinity;
    for (let th = 0; th <= 90; th += 5) {
      const l = A.lengthAtAngle(lc, th);
      assert.ok(l <= prev + 1e-9);
      prev = l;
    }
  }
  assert.ok(A.lengthAtAngle(11, 90) / 11 < A.lengthAtAngle(16, 90) / 16);
});

test('benchmark: Durango index temperatures of Ketcham et al. (2007a) Table 5a', () => {
  const { rmr0, kappa } = { rmr0: 0.79757, kappa: 0.22127 };
  const rc = (rmr) => A.rcFromRmr(rmr, rmr0, kappa);
  // Fading temperature TF,10: a single population fully anneals (rc 0.55) in 10 Myr
  let lo = 50;
  let hi = 250;
  for (let k = 0; k < 60; k++) {
    const m = (lo + hi) / 2;
    if (rc(A.rmrIsothermal(10, m)) > 0) lo = m;
    else hi = m;
  }
  close(lo, 112.7, 0.5, 'TF,10');
  // Total annealing temperature TA,10: heating at 10 °C/Myr
  let rmr = 1;
  let T = 0;
  const dt = 0.01;
  while (rc(rmr) > 0) {
    rmr = A.stepRmr(rmr, dt, T + 5 * dt);
    T += 10 * dt;
  }
  close(T, 132.6, 0.5, 'TA,10');
});
