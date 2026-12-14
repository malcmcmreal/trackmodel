import test from 'node:test';
import assert from 'node:assert/strict';
import * as Z from '../src/physics/zircon.js';
import { Simulation } from '../src/physics/simulation.js';
import { Slice } from '../src/physics/slice.js';

const close = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} expected ${b} ± ${tol}, got ${a}`);

const tempFor = (r, tMyr, model) => {
  let lo = 0;
  let hi = 800;
  for (let k = 0; k < 80; k++) {
    const m = (lo + hi) / 2;
    if (Z.rZircon(tMyr, m, model) > r) lo = m;
    else hi = m;
  }
  return lo;
};

test('both zircon models fit the same Yamada et al. (2007) data', () => {
  // Laboratory (1 h) and geological (10 Myr) conditions: the two fits agree
  // within a few per cent of r where the data constrain them
  const hour = 1 / (365.25 * 24 * 1e6);
  for (const T of [500, 600, 700, 800]) close(Z.rZircon(hour, T, 'guenthner2013'), Z.rZircon(hour, T, 'yamada2007'), 0.015, `1 h at ${T} °C`);
  for (const T of [150, 200, 250, 300]) close(Z.rZircon(10, T, 'guenthner2013'), Z.rZircon(10, T, 'yamada2007'), 0.035, `10 Myr at ${T} °C`);
});

test('zircon partial annealing zone for 10 Myr', () => {
  for (const model of ['guenthner2013', 'yamada2007']) {
    const top = tempFor(0.95, 10, model);
    const total = tempFor(Z.ZIRCON.rTotal, 10, model);
    assert.ok(top > 140 && top < 165, `${model} r = 0.95 at ${top} °C`);
    assert.ok(total > 330 && total < 380, `${model} total annealing at ${total} °C`);
  }
});

test('zircon equivalent time inverts the isothermal model and stepping is consistent', () => {
  for (const model of ['guenthner2013', 'yamada2007']) {
    for (const T of [200, 300]) {
      const r = Z.rZircon(3, T, model);
      close(Z.equivalentTimeZircon(r, T, model), 3, 1e-6 * 3, `${model} T=${T}`);
    }
    const a = new Z.ZirconAnnealer({ model });
    for (let k = 0; k < 20; k++) a.step(20 - k, 1, 260);
    close(a.rmr[0], Z.rZircon(20, 260, model), 1e-9, `${model} stepped = isothermal`);
  }
});

test('Tagami et al. (1999) length–density relation', () => {
  assert.equal(Z.densityZircon(1), 1);
  close(Z.densityZircon(0.6), 0.5, 1e-12);
  assert.equal(Z.densityZircon(0.19), 0);
});

test('zircon grain: track rate, lengths, and slice age', () => {
  const path = [{ t: 50, T: 20 }, { t: 0, T: 20 }];
  const sim = new Simulation({ mineral: 'zircon', uMean: 300, uSd: 0, width: 120, length: 200, seed: 4 }).runPath(path);
  close(sim.n, sim.expectedFissions(50, 0), 4 * Math.sqrt(sim.n), 'Poisson count');
  const st = Simulation.confinedStats(sim.snapshot());
  // no annealing at 20 °C: MTL ≈ l0 = 11.17 µm
  close(st.mtl, 11.17, 0.25, 'MTL');
  close(sim.statsAt().age, 50, 0.5, 'pooled age');
  const r = new Slice(sim.grain, { angle: 0 }).analyse(sim, sim.snapshot());
  close(r.age, 50, 3 * r.ageErr, 'slice age');
});

test('zircon keeps its age through the apatite PAZ and resets above 400 °C', () => {
  const warm = new Simulation({ mineral: 'zircon', uMean: 300 }).runPath([{ t: 30, T: 120 }, { t: 0, T: 120 }]);
  assert.ok(warm.statsAt().age > 28, `age at 120 °C ${warm.statsAt().age}`);
  const hot = new Simulation({ mineral: 'zircon', uMean: 300 }).runPath([{ t: 10, T: 420 }, { t: 0, T: 420 }]);
  assert.ok(hot.statsAt().age < 0.1, `age at 420 °C ${hot.statsAt().age}`);
});
