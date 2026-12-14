// Zircon fission-track annealing.
//
// Two published zero-damage models, both fitted to the annealing data of
// Yamada et al. (2007), "A zero-damage model for fission-track annealing in
// zircon", Chem. Geol. 236, 75–91, doi:10.1016/j.chemgeo.2006.09.002:
//
//  'guenthner2013'  Fanning curvilinear with the simplified Box-Cox transform
//                   (the form Ketcham et al. 2007 use for apatite), re-fitted
//                   by Guenthner et al. (2013), Am. J. Sci. 313, 145–198,
//                   doi:10.2475/03.2013.01:
//                     ((1/r − 1)^α − C0)/C1 = (ln t − C2)/(ln(1/T) − C3)
//  'yamada2007'     Parallel curvilinear (Yamada et al. 2007):
//                     ln(−ln r) = c0 + c1 (ln t − b ln(1/T))
//
// t in seconds, T in kelvin. Coefficients as implemented in Thermochron.jl
// (Yamada c0 converted from ln(hours) to ln(seconds)).
//
// Track density follows Tagami et al. (1999): ρ = 1.25 (r − 0.2), so tracks
// are fully annealed at r = 0.2. Unannealed length l0 = 11.17 µm
// (Thermochron.jl default for zircon).
//
// Assumptions, flagged because zircon lacks apatite's supporting calibrations
// in this app:
//   - tracks are isotropic (zircon's etching and annealing anisotropy, with
//     tracks parallel to c lasting longer, is not modelled)
//   - zero-damage kinetics: radiation damage (alpha dose), which makes zircon
//     anneal more easily, is not included
//   - spread of individual track lengths: reduced SD 0.07 (about 0.8 µm)

import { SEC_PER_MYR } from './constants.js';

export const ZIRCON_MODELS = Object.freeze({
  guenthner2013: Object.freeze({
    type: 'fc',
    name: 'Guenthner et al. (2013), fanning curvilinear',
    C0: 6.24534,
    C1: -0.11977,
    C2: -314.93688,
    C3: -14.2868,
    alpha: -0.057206897,
  }),
  yamada2007: Object.freeze({
    type: 'pc',
    name: 'Yamada et al. (2007), parallel curvilinear',
    c0: -63.37 - 0.212 * Math.log(3600),
    c1: 0.212,
    b: 43.0,
  }),
});

export const ZIRCON = Object.freeze({
  name: 'Zircon',
  l0: 11.17, // µm
  density: 4.65, // g/cm^3
  rTotal: 0.2, // Tagami et al. (1999): ρ = 0 at r = 0.2
  reducedSd: 0.07, // assumed spread of individual track lengths
});

const toK = (tc) => tc + 273.15;
const getModel = (m) => (typeof m === 'string' ? ZIRCON_MODELS[m] : m) ?? ZIRCON_MODELS.guenthner2013;

/** Reduced length r after an isothermal anneal of tMyr at tempC. */
export function rZircon(tMyr, tempC, model = 'guenthner2013') {
  const m = getModel(model);
  if (!(tMyr > 0)) return 1;
  const lnt = Math.log(tMyr * SEC_PER_MYR);
  const lnInvT = Math.log(1 / toK(tempC));
  if (m.type === 'pc') return Math.exp(-Math.exp(m.c0 + m.c1 * (lnt - m.b * lnInvT)));
  const g = m.C0 + (m.C1 * (lnt - m.C2)) / (lnInvT - m.C3);
  if (g <= 0) return 0; // C1 < 0: g falls with time, g → 0 is total annealing
  return 1 / (Math.pow(g, 1 / m.alpha) + 1);
}

/** Time (Myr) at tempC that gives reduced length r (inverse of rZircon). */
export function equivalentTimeZircon(r, tempC, model = 'guenthner2013') {
  const m = getModel(model);
  if (r >= 1) return 0;
  if (r <= 0) return Infinity;
  const lnInvT = Math.log(1 / toK(tempC));
  let lnt;
  if (m.type === 'pc') lnt = (Math.log(-Math.log(r)) - m.c0) / m.c1 + m.b * lnInvT;
  else lnt = m.C2 + ((Math.pow(1 / r - 1, m.alpha) - m.C0) / m.C1) * (lnInvT - m.C3);
  return Math.exp(lnt) / SEC_PER_MYR;
}

/** Relative track density from reduced length, Tagami et al. (1999). */
export function densityZircon(r) {
  if (r < ZIRCON.rTotal) return 0;
  return Math.min(1, 1.25 * (r - 0.2));
}

/** Forward cohort annealer with the same interface as CohortAnnealer. */
export class ZirconAnnealer {
  constructor({ model = 'guenthner2013' } = {}) {
    this.model = getModel(model);
    this.birth = [];
    this.weight = [];
    this.rmr = []; // reduced length r of each cohort (named for interface parity)
    this.time = null;
  }

  step(tStart, dt, tempC, weight = dt) {
    for (let i = 0; i < this.rmr.length; i++) {
      const r = this.rmr[i];
      if (r >= ZIRCON.rTotal) this.rmr[i] = rZircon(equivalentTimeZircon(r, tempC, this.model) + dt, tempC, this.model);
    }
    this.birth.push(tStart);
    this.weight.push(weight);
    this.rmr.push(rZircon(dt, tempC, this.model));
    this.time = tStart - dt;
  }

  rcFromState(r) {
    return r >= ZIRCON.rTotal ? r : 0;
  }

  rc(i) {
    return this.rcFromState(this.rmr[i]);
  }

  get length() {
    return this.rmr.length;
  }
}
