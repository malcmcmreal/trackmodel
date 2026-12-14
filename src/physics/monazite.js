// Monazite fission-track annealing following Jones et al. (2021),
// "Thermal annealing of implanted 252Cf fission tracks in monazite",
// Geochronology 3, 89–102, doi:10.5194/gchron-3-89-2021.
//
// Their preferred fanning model with T0 = ∞ (Eq. 11) is linear in r:
//
//   r = C0 − T · (a · ln t + b),   t in seconds, T in kelvin
//
// with C0 = 1.374, a = 2.979e-5 and b = 1.105e-3. These coefficients
// reproduce the paper's monazite partial annealing zone (MPAZ) limits
// (r = 0.95 and r = 0.5 for 1 and 10 Myr, Table 4).
//
// Assumptions, because monazite lacks apatite's supporting calibrations:
//   - tracks are isotropic (Jones et al. found anisotropy small and within error)
//   - r < 0.5 is total annealing (the top of their MPAZ)
//   - relative density ρ = 2(r − 0.5), falling to zero at total annealing (as in
//     Thermochron.jl). This gives closure temperatures of ~45–52 °C (1–10 °C/Myr),
//     consistent with Jones et al.'s < 50 °C. The purely geometric ρ = r is kept as
//     an option but gives ~100 °C, because tracks then still count at half
//     density at the moment they totally anneal.
//   - spread of individual track lengths: reduced SD 0.08 (about 0.85 µm)
//   - no radiation-enhanced (alpha) annealing

import { SEC_PER_MYR } from './constants.js';

export const JONES2021_FA = Object.freeze({ form: 'linear', C0: 1.374, a: 2.979e-5, b: 1.105e-3 });

// KTB borehole refit (Nakajima et al. 2026, EPSL 690, 120184, Table 1):
// mean confined lengths of 7 samples held isothermally at ~9–82 °C for
// 25–100 Myr (50 Myr used; the fit barely changes over 25–100), l0 = 10.6 µm.
// Fanning form in ln(1 − r), which fits the concave KTB profile (weighted rms
// 0.14 µm, every sample within its 95% CI; linear r gives 0.33 µm):
//
//   ln(1 − r) = C0 + T · (a · ln t + b)
//
// a/b is fixed at Jones et al.'s FL2 ratio, so the iso-annealing lines fan
// from the same point in ln t as their lab model; KTB sets C0 and the scale.
// Only one geological timescale constrains it, so the time dependence is
// borrowed from Jones et al. Gives r = 0.95 / 0.5 at −17 / 93 °C for 10 Myr.
const KTB_B = 1.099952e-2;
export const KTB2026_FA = Object.freeze({ form: 'log1m', C0: -8.35399, a: (KTB_B * 2.979e-5) / 1.105e-3, b: KTB_B });

export const MONAZITE_MODELS = Object.freeze({
  jones2021: { name: 'Jones et al. (2021) lab fit, fanning (Eq. 11)', fa: JONES2021_FA },
  ktb2026: { name: 'KTB borehole refit (Nakajima et al. 2026 lengths)', fa: KTB2026_FA },
});
export const MONAZITE = Object.freeze({
  name: 'Monazite',
  l0: 10.6, // µm, unannealed 252Cf track length, Jones et al. (2021)
  density: 5.15, // g/cm^3
  rTotal: 0.5, // reduced length at total annealing (top of the MPAZ)
  reducedSd: 0.08, // assumed spread of individual track lengths
});

const toK = (tc) => tc + 273.15;

/** Reduced length after an isothermal anneal of tMyr at tempC. */
export function rMonazite(tMyr, tempC, m = JONES2021_FA) {
  if (!(tMyr > 0)) return 1;
  const f = toK(tempC) * (m.a * Math.log(tMyr * SEC_PER_MYR) + m.b);
  const r = m.form === 'log1m' ? 1 - Math.exp(m.C0 + f) : m.C0 - f;
  return Math.max(0, Math.min(1, r));
}

/** Time (Myr) at tempC that gives reduced length r (inverse of rMonazite). */
export function equivalentTimeMonazite(r, tempC, m = JONES2021_FA) {
  if (r >= 1) return 0;
  const f = m.form === 'log1m' ? Math.log(1 - r) - m.C0 : m.C0 - r;
  const lnT = (f / toK(tempC) - m.b) / m.a;
  return Math.exp(lnT) / SEC_PER_MYR;
}

/** Relative track density from reduced length. */
export function densityMonazite(r, mode = 'linear') {
  if (r < MONAZITE.rTotal) return 0;
  if (mode === 'linear') return Math.min(1, 2 * (r - 0.5));
  return Math.min(1, r);
}

/** Forward cohort annealer with the same interface as CohortAnnealer. */
export class MonaziteAnnealer {
  constructor({ model = JONES2021_FA } = {}) {
    this.model = model;
    this.birth = [];
    this.weight = [];
    this.rmr = []; // reduced length r of each cohort (named for interface parity)
    this.time = null;
  }

  step(tStart, dt, tempC, weight = dt) {
    for (let i = 0; i < this.rmr.length; i++) {
      const r = this.rmr[i];
      if (r >= MONAZITE.rTotal) this.rmr[i] = rMonazite(equivalentTimeMonazite(r, tempC, this.model) + dt, tempC, this.model);
    }
    this.birth.push(tStart);
    this.weight.push(weight);
    this.rmr.push(rMonazite(dt, tempC, this.model));
    this.time = tStart - dt;
  }

  rcFromState(r) {
    return r >= MONAZITE.rTotal ? r : 0;
  }

  rc(i) {
    return this.rcFromState(this.rmr[i]);
  }

  get length() {
    return this.rmr.length;
  }
}
