// Apatite fission-track annealing following Ketcham et al. (2007).
//
// Conventions
//   time      Myr (durations), or Ma (ages before present)
//   T         °C in the public API, kelvin internally
//   rmr       reduced c-axis projected length of the reference apatite (B-5)
//   rc        reduced c-axis projected length of the modelled apatite (lc,mod / l0,c)
//
// References
//   Ketcham, Carter, Donelick, Barbarand & Hurford (2007a) Am. Min. 92, 799-810
//     "Improved modeling of fission-track annealing in apatite"
//   Ketcham, Donelick & Carlson (1999) Am. Min. 84, 1235-1255
//   Ketcham, Donelick & Donelick (2000) Am. Min. 85, 1213-1229 (length -> density)
//   Ketcham et al. (2003) Am. Min. 88, 817-829 (projected -> mean length)
//   Carlson, Donelick & Ketcham (1999) Am. Min. 84, 1213-1223 (initial lengths)

import {
  SEC_PER_MYR,
  KETCHAM2007_FC,
  RC_TOTAL_ANNEALING,
  LAMBDA_238_TOTAL,
  DURANGO,
} from './constants.js';

const toK = (tc) => tc + 273.15;

// ---------------------------------------------------------------------------
// Kinetic parameters

/**
 * Convert a Dpar measured with a given etchant to its 5.5 M HNO3 equivalent,
 * Ketcham et al. (2007a): Dpar(5.5 M) = 0.9231 · Dpar(5.0 M) + 0.2515.
 * @param {number} dpar µm
 * @param {'5.5M'|'5.0M'} etchant
 */
export function dparTo55M(dpar, etchant = '5.5M') {
  if (etchant === '5.5M') return dpar;
  if (etchant === '5.0M') return 0.9231 * dpar + 0.2515;
  throw new Error(`unknown etchant ${etchant}`);
}

/** Inverse of dparTo55M. */
export function dparFrom55M(dpar55, etchant = '5.5M') {
  if (etchant === '5.5M') return dpar55;
  if (etchant === '5.0M') return (dpar55 - 0.2515) / 0.9231;
  throw new Error(`unknown etchant ${etchant}`);
}

/**
 * rmr0 from Dpar, Ketcham et al. (2007a) Fig. 6b / eq. 14 (defined for
 * 5.5 M HNO3; 5.0 M values are converted first).
 * @param {number} dpar µm
 * @param {'5.5M'|'5.0M'} etchant
 */
export function rmr0FromDpar(dpar, etchant = '5.5M') {
  const d = dparTo55M(dpar, etchant);
  if (d <= 1.75) return 0.84;
  if (d >= 4.58) return 0;
  return 0.84 * Math.pow((4.58 - d) / 2.98, 0.21);
}

/** κ = 1.04 − rmr0, Ketcham et al. (2007a). */
export const kappaFromRmr0 = (rmr0) => 1.04 - rmr0;

/**
 * Initial (unannealed) lengths from Dpar, Carlson et al. (1999) eqs. 1-2,
 * which are calibrated on 5.5 M HNO3 Dpar.
 * @returns {{l0c:number, l0m:number}} c-axis projected and mean lengths, µm
 */
export function initialLengthsFromDpar(dpar, etchant = '5.5M') {
  const d = dparTo55M(dpar, etchant);
  return { l0c: 16.10 + 0.205 * d, l0m: 15.63 + 0.283 * d };
}

/**
 * All kinetic quantities for an apatite described by Dpar and etchant.
 * The grain's annealing behaviour does not depend on the etchant; the
 * etchant only changes how a measured Dpar maps onto the 5.5 M scale the
 * calibrations use.
 */
export function kineticsFromDpar(dpar, etchant = '5.5M') {
  const dpar55 = dparTo55M(dpar, etchant);
  const rmr0 = rmr0FromDpar(dpar55);
  return { dpar, etchant, dpar55, rmr0, kappa: kappaFromRmr0(rmr0), ...initialLengthsFromDpar(dpar55) };
}

// ---------------------------------------------------------------------------
// Reference-apatite (B-5) isothermal model and its inverse

/**
 * Reduced length rmr of the reference apatite after an isothermal anneal.
 * Fanning curvilinear model with the simplified Box-Cox transform:
 *   ((1/r − 1)^α − C0) / C1 = (ln t − C2) / (ln(1/T) − C3),  t in s, T in K
 */
export function rmrIsothermal(tMyr, tempC, model = KETCHAM2007_FC) {
  if (!(tMyr > 0)) return 1;
  const g =
    model.C0 +
    (model.C1 * (Math.log(tMyr * SEC_PER_MYR) - model.C2)) /
      (Math.log(1 / toK(tempC)) - model.C3);
  if (g <= 0) return 1;
  return 1 / (Math.pow(g, 1 / model.alpha) + 1);
}

/**
 * Inverse of rmrIsothermal: the time (Myr) at temperature T that produces
 * reduced length rmr. This is the "equivalent time" of Goswami et al. (1984)
 * used to carry annealing state across temperature changes.
 */
export function equivalentTime(rmr, tempC, model = KETCHAM2007_FC) {
  if (rmr >= 1) return 0;
  if (rmr <= 0) return Infinity;
  const g = Math.pow(1 / rmr - 1, model.alpha);
  const lnT = model.C2 + ((g - model.C0) / model.C1) * (Math.log(1 / toK(tempC)) - model.C3);
  return Math.exp(lnT) / SEC_PER_MYR;
}

// ---------------------------------------------------------------------------
// Conversions from the reference apatite to the modelled apatite and to
// observable quantities

/**
 * rc of the modelled apatite from rmr of the reference apatite,
 * Ketcham et al. (1999) eq. 8 with κ of Ketcham et al. (2007a).
 * Returns 0 for tracks that are fully annealed (rc < RC_TOTAL_ANNEALING).
 */
export function rcFromRmr(rmr, rmr0, kappa = kappaFromRmr0(rmr0)) {
  if (rmr <= rmr0) return 0;
  const rc = Math.pow((rmr - rmr0) / (1 - rmr0), kappa);
  return rc < RC_TOTAL_ANNEALING ? 0 : rc;
}

/**
 * Relative track density ρ/ρ0 from rc, Ketcham et al. (2000) eqs. 7a-b.
 * Captures both shortening and the disproportionate loss of etchable
 * tracks at advanced annealing.
 */
export function densityFromRc(rc) {
  if (rc >= 1) return 1;
  if (rc >= 0.765) return 1.6 * rc - 0.6;
  if (rc >= RC_TOTAL_ANNEALING) return Math.max(0, 9.205 * rc * rc - 9.157 * rc + 2.269);
  return 0;
}

/**
 * Reduced mean (unprojected) length from rc, Ketcham et al. (2003)
 * (spontaneous tracks, no 252Cf irradiation).
 */
export function rmFromRc(rc) {
  if (rc <= 0) return 0;
  return Math.max(0, -1.2101 + 3.0864 * rc - 0.8792 * rc * rc);
}

/**
 * Standard deviation of the reduced length distribution for a single
 * cohort, Ketcham et al. (2003) / Carlson & Donelick. `projected` selects
 * c-axis projected (true) or unprojected (false) lengths.
 */
export function reducedStdDev(r, projected = true) {
  return projected
    ? 0.1081 - 0.1642 * r + 0.1052 * r * r
    : 0.4572 - 0.8815 * r + 0.4947 * r * r;
}

// ---------------------------------------------------------------------------
// Anisotropy: length of a track at angle θ to the c-axis
// Donelick et al. (1999) ellipse + "accelerated length reduction" (ALR)
// segment, as used by Ketcham et al. (2007b) and Thermochron.jl.

/**
 * Length (µm) of a track at angle `thetaDeg` to the c-axis, given the
 * c-axis projected length lc (µm) of its cohort.
 */
export function lengthAtAngle(lc, thetaDeg) {
  if (lc <= 0) return 0;
  const th = (thetaDeg * Math.PI) / 180;
  const c = Math.cos(th);
  const s = Math.sin(th);
  const la = Math.max(1.632 * lc - 10.879, 1e-6); // half-axis perpendicular to c
  let l = 1 / Math.sqrt((c * c) / (lc * lc) + (s * s) / (la * la));
  if (lc <= 12.96) {
    const thAlr = 0.304 * Math.exp(0.439 * lc); // degrees
    if (thetaDeg > thAlr) {
      const tanA = Math.tan((thAlr * Math.PI) / 180);
      const b = 0.1035 * thAlr - 2.25; // intercept, µm
      const denom = s - c * tanA;
      if (denom > 0) l = Math.min(l, Math.max(0, b / denom));
    }
  }
  return l;
}

/**
 * True when a track at angle θ in a cohort with c-axis length lc lies in the
 * accelerated-length-reduction regime of Donelick et al. (1999): lc ≤ 12.96 µm,
 * θ beyond θalr, and the ALR line shorter than the ellipse. Ketcham et al.
 * (1999) attribute this regime to segmentation, by which high-angle tracks
 * are lost rather than measured.
 */
export function inAlrRegime(lc, thetaDeg) {
  if (lc <= 0 || lc > 12.96) return false;
  const thAlr = 0.304 * Math.exp(0.439 * lc);
  if (thetaDeg <= thAlr) return false;
  const th = (thetaDeg * Math.PI) / 180;
  const c = Math.cos(th);
  const s = Math.sin(th);
  const la = Math.max(1.632 * lc - 10.879, 1e-6);
  const lEllipse = 1 / Math.sqrt((c * c) / (lc * lc) + (s * s) / (la * la));
  const denom = s - c * Math.tan((thAlr * Math.PI) / 180);
  return denom > 0 && (0.1035 * thAlr - 2.25) / denom < lEllipse;
}

// ---------------------------------------------------------------------------
// Time stepping

/**
 * Advance the annealing state of one cohort by `dt` Myr at temperature `tempC`.
 * Uses the equivalent-time principle: the cohort's current rmr is mapped to
 * the time that would produce it at the new temperature, and dt is added.
 */
export function stepRmr(rmr, dt, tempC, model = KETCHAM2007_FC) {
  const teq = equivalentTime(rmr, tempC, model);
  return rmrIsothermal(teq + dt, tempC, model);
}

/**
 * Discretise a t–T path into steps.
 * @param {{t:number, T:number}[]} path nodes, t in Ma (decreasing to 0), T in °C
 * @param {{maxDt?:number, maxDT?:number}} opts largest step in Myr and °C
 * @returns {{tStart:number, tEnd:number, dt:number, T:number}[]} steps, oldest first,
 *          with T the mid-step temperature
 */
export function discretisePath(path, { maxDt = 0.5, maxDT = 1 } = {}) {
  const nodes = [...path].sort((a, b) => b.t - a.t);
  const steps = [];
  for (let i = 0; i < nodes.length - 1; i++) {
    const a = nodes[i];
    const b = nodes[i + 1];
    const span = a.t - b.t;
    if (span <= 0) continue;
    const n = Math.max(1, Math.ceil(span / maxDt), Math.ceil(Math.abs(b.T - a.T) / maxDT));
    for (let k = 0; k < n; k++) {
      const t0 = a.t - (span * k) / n;
      const t1 = a.t - (span * (k + 1)) / n;
      const T0 = a.T + ((b.T - a.T) * k) / n;
      const T1 = a.T + ((b.T - a.T) * (k + 1)) / n;
      steps.push({ tStart: t0, tEnd: t1, dt: t0 - t1, T: 0.5 * (T0 + T1) });
    }
  }
  return steps;
}

/**
 * Forward-in-time annealing of track cohorts along a discretised path.
 * One cohort is born at the start of each step and annealed through the
 * rest of the path. This is the form the interactive model uses: it can be
 * advanced one step at a time from a temperature slider.
 */
export class CohortAnnealer {
  constructor({ rmr0, kappa = kappaFromRmr0(rmr0), model = KETCHAM2007_FC } = {}) {
    this.rmr0 = rmr0;
    this.kappa = kappa;
    this.model = model;
    this.birth = []; // Ma
    this.weight = []; // relative number of tracks produced (dt · e^{λt})
    this.rmr = []; // reference-apatite reduced length
    this.time = null; // current time, Ma
  }

  /** Advance by dt (Myr) at temperature tempC, creating a new cohort. */
  step(tStart, dt, tempC, weight = dt) {
    const m = this.model;
    for (let i = 0; i < this.rmr.length; i++) {
      if (this.rmr[i] > this.rmr0) this.rmr[i] = stepRmr(this.rmr[i], dt, tempC, m);
    }
    this.birth.push(tStart);
    this.weight.push(weight);
    this.rmr.push(rmrIsothermal(dt, tempC, m));
    this.time = tStart - dt;
  }

  rc(i) {
    return rcFromRmr(this.rmr[i], this.rmr0, this.kappa);
  }

  get length() {
    return this.rmr.length;
  }
}

/**
 * Reference implementation of the classic backward (youngest-first)
 * equivalent-time loop used by AFTSolve/HeFTy, pyFTracks and Thermochron.jl.
 * Returns present-day rmr for each step's cohort (oldest first).
 * Kept for cross-checking the forward CohortAnnealer.
 */
export function presentRmrBackward(steps, model = KETCHAM2007_FC) {
  const n = steps.length;
  const out = new Array(n);
  let teq = 0;
  for (let i = n - 1; i >= 0; i--) {
    if (i < n - 1) {
      const r = out[i + 1];
      teq = equivalentTime(r, steps[i].T, model);
    }
    teq += steps[i].dt;
    out[i] = rmrIsothermal(teq, steps[i].T, model);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Whole-path predictions

/**
 * Model a t–T path and return the present-day cohort state and summary
 * statistics (pooled age, mean lengths, length distribution).
 *
 * @param {{t:number,T:number}[]} path
 * @param {object} opts
 * @param {number} [opts.dpar=1.83]  µm (Durango, 5.5 M)
 * @param {'5.5M'|'5.0M'} [opts.etchant='5.5M'] etchant used to measure Dpar
 * @param {'durango'|'dpar'} [opts.kinetics='durango'] fitted Durango rmr0, κ
 *        (Ketcham et al. 2007a Table 5a) or the Dpar conversion
 * @param {number} [opts.rmr0]       overrides both
 * @param {number} [opts.kappa]      defaults to 1.04 − rmr0
 * @param {number} [opts.stdDensityReduction=1] age-standard density reduction
 *        (e.g. 0.893 for zeta-calibrated Durango); 1 gives an absolute age
 */
export function modelPath(path, opts = {}) {
  const { dpar = 1.83, etchant = '5.5M', maxDt, maxDT, stdDensityReduction = 1, kinetics = 'durango' } = opts;
  const durango = kinetics === 'durango' && opts.rmr0 == null;
  const rmr0 = opts.rmr0 ?? (durango ? DURANGO.rmr0 : rmr0FromDpar(dpar, etchant));
  const kappa = opts.kappa ?? (durango ? DURANGO.kappa : kappaFromRmr0(rmr0));
  const { l0c, l0m } = initialLengthsFromDpar(dpar, etchant);
  const steps = discretisePath(path, { maxDt, maxDT });
  const ann = new CohortAnnealer({ rmr0, kappa });
  for (const s of steps) {
    const mid = 0.5 * (s.tStart + s.tEnd);
    ann.step(s.tStart, s.dt, s.T, s.dt * Math.exp(LAMBDA_238_TOTAL * mid));
  }
  return summarise(ann, { l0c, l0m, stdDensityReduction, rmr0, steps });
}


/**
 * Pooled age from the cohorts' relative densities, following the
 * Thermochron.jl / Ketcham (2000) formulation:
 *   Σ dt·ρr·e^{λt} = (e^{λ·age} − 1)/λ
 */
export function pooledAge(ann, stdDensityReduction = 1) {
  let ft = 0;
  for (let i = 0; i < ann.length; i++) {
    ft += ann.weight[i] * densityFromRc(ann.rc(i));
  }
  ft /= stdDensityReduction;
  return Math.log(1 + LAMBDA_238_TOTAL * ft) / LAMBDA_238_TOTAL;
}

function summarise(ann, { l0c, l0m, stdDensityReduction, rmr0, steps }) {
  // Weighted length distribution of confined tracks. Each cohort contributes
  // in proportion to tracks produced × relative density (probability that a
  // confined track is etched scales with density, Ketcham 2000).
  const nbins = 200;
  const binW = 20 / nbins;
  const pdf = new Float64Array(nbins);
  const axis = Array.from({ length: nbins }, (_, i) => (i + 0.5) * binW);
  let wSum = 0;
  let lcSum = 0;
  let lmSum = 0;
  for (let i = 0; i < ann.length; i++) {
    const rc = ann.rc(i);
    if (rc <= 0) continue;
    const w = ann.weight[i] * densityFromRc(rc);
    if (w <= 0) continue;
    const rm = rmFromRc(rc);
    wSum += w;
    lcSum += w * rc * l0c;
    lmSum += w * rm * l0m;
    const sd = reducedStdDev(rm, false);
    for (let b = 0; b < nbins; b++) {
      const z = (rm - axis[b] / l0m) / sd;
      if (Math.abs(z) <= 4) pdf[b] += (w / sd) * Math.exp(-0.5 * z * z);
    }
  }
  const pSum = pdf.reduce((a, b) => a + b, 0) || 1;
  for (let b = 0; b < nbins; b++) pdf[b] /= pSum;
  let mtl = 0;
  let m2 = 0;
  for (let b = 0; b < nbins; b++) {
    mtl += axis[b] * pdf[b];
    m2 += axis[b] * axis[b] * pdf[b];
  }
  return {
    rmr0,
    l0c,
    l0m,
    steps,
    annealer: ann,
    age: pooledAge(ann, stdDensityReduction),
    meanLc: wSum ? lcSum / wSum : 0,
    meanLength: wSum ? lmSum / wSum : 0,
    mtl,
    sdLength: Math.sqrt(Math.max(0, m2 - mtl * mtl)),
    lengthAxis: axis,
    lengthPdf: Array.from(pdf),
  };
}
