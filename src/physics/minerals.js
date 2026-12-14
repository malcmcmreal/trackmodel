// Mineral adapters: everything the grain simulation needs to know about a
// mineral's annealing, track geometry, density and observation.

import {
  CohortAnnealer,
  kineticsFromDpar,
  lengthAtAngle,
  rcFromRmr,
  densityFromRc,
  reducedStdDev,
  inAlrRegime,
  rmFromRc,
} from './annealing.js';
import { DURANGO } from './constants.js';
import { EtchEfficiency, observability } from './etching.js';
import { MonaziteAnnealer, MONAZITE, MONAZITE_MODELS, densityMonazite } from './monazite.js';
import { ZirconAnnealer, ZIRCON, ZIRCON_MODELS, densityZircon } from './zircon.js';

export function makeApatite(o) {
  const kinetics = kineticsFromDpar(o.dpar ?? DURANGO.dpar[o.etchant], o.etchant);
  if (o.kinetics === 'durango') {
    kinetics.rmr0 = DURANGO.rmr0;
    kinetics.kappa = DURANGO.kappa;
    kinetics.source = 'Durango fit, Ketcham et al. (2007a) Table 5a';
  } else {
    kinetics.source = 'Dpar conversion, Ketcham et al. (2007a)';
  }
  if (o.l0c != null) {
    kinetics.l0m *= o.l0c / kinetics.l0c; // keep mean-length l0 in proportion
    kinetics.l0c = o.l0c;
  }
  const etch = new EtchEfficiency(kinetics.l0c, { minLength: o.minLength, collapseLength: o.collapseLength });
  return {
    id: 'apatite',
    name: 'Apatite',
    density: DURANGO.density,
    rcMin: 0.55,
    kinetics,
    etch,
    annealer: new CohortAnnealer({ rmr0: kinetics.rmr0, kappa: kinetics.kappa }),
    rcFromState: (x) => rcFromRmr(x, kinetics.rmr0, kinetics.kappa),
    // per-track reduced c-axis length with the Ketcham et al. (2003) spread
    trackRc: (rc, z) => (rc <= 0 ? 0 : Math.max(0, rc + z * reducedStdDev(rc, true))),
    lengthAt: lengthAtAngle,
    relDensity: densityFromRc,
    segmented: (lc, theta) => o.segmentHighAngle && inAlrRegime(lc, theta),
    // HeFTy/QTQt-style confined length for the Ketcham model, or null for geometric
    populationLength: o.lengthModel === 'ketcham'
      ? (rc, z) => {
          const rm = rmFromRc(rc);
          return Math.max(0, rm + z * reducedStdDev(rm, false)) * kinetics.l0m;
        }
      : null,
  };
}

export function makeMonazite(o) {
  const l0 = o.l0c ?? MONAZITE.l0;
  const mode = o.monaziteDensity ?? 'linear';
  const relDensity = (r) => densityMonazite(r, mode);
  const model = MONAZITE_MODELS[o.monaziteModel ?? 'jones2021'] ?? MONAZITE_MODELS.jones2021;
  const obs = (l) => observability(l, o.minLength, o.collapseLength);
  return {
    id: 'monazite',
    name: 'Monazite',
    density: MONAZITE.density,
    rcMin: MONAZITE.rTotal,
    kinetics: { l0c: l0, l0m: l0, source: model.name },
    // isotropic tracks: geometry gives ρ ∝ r, so the etch efficiency is the
    // ratio of the chosen density relation to r
    etch: {
      efficiency: (r) => (r > 0 ? Math.min(1, relDensity(r) / r) : 0),
      observability: obs,
    },
    annealer: new MonaziteAnnealer({ model: model.fa }),
    rcFromState: (x) => (x >= MONAZITE.rTotal ? x : 0),
    trackRc: (r, z) => (r <= 0 ? 0 : Math.max(0, r + z * MONAZITE.reducedSd)),
    lengthAt: (l) => l, // isotropic
    relDensity,
    segmented: () => false,
    populationLength: null,
  };
}

export function makeZircon(o) {
  const l0 = o.l0c ?? ZIRCON.l0;
  const model = ZIRCON_MODELS[o.zirconModel] ?? ZIRCON_MODELS.guenthner2013;
  const obs = (l) => observability(l, o.minLength, o.collapseLength);
  return {
    id: 'zircon',
    name: 'Zircon',
    density: ZIRCON.density,
    rcMin: ZIRCON.rTotal,
    kinetics: { l0c: l0, l0m: l0, source: model.name },
    // isotropic tracks: geometry gives ρ ∝ r, so the etch efficiency is the
    // ratio of Tagami's density relation to r (always ≤ 1)
    etch: {
      efficiency: (r) => (r > 0 ? Math.min(1, densityZircon(r) / r) : 0),
      observability: obs,
    },
    annealer: new ZirconAnnealer({ model }),
    rcFromState: (x) => (x >= ZIRCON.rTotal ? x : 0),
    trackRc: (r, z) => (r <= 0 ? 0 : Math.max(0, r + z * ZIRCON.reducedSd)),
    lengthAt: (l) => l, // isotropic
    relDensity: densityZircon,
    segmented: () => false,
    populationLength: null,
  };
}

export function makeMineral(o) {
  if (o.mineral === 'monazite') return makeMonazite(o);
  if (o.mineral === 'zircon') return makeZircon(o);
  return makeApatite(o);
}
