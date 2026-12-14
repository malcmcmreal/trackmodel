// Single-grain fission track simulation.
//
// Each time step: (1) existing track cohorts anneal at the step temperature,
// (2) new spontaneous fission tracks form at random U-weighted positions with
// isotropic directions and join a new cohort. A track's current length comes
// from its cohort's rc and its angle to the c-axis; it is clipped where it
// leaves the grain, and it is etchable while its fixed random number is
// below the etch efficiency for its rc.
//
// The full annealing history is stored so any earlier step can be
// reconstructed when scrubbing back in time.

import { discretisePath, reducedStdDev } from './annealing.js';
import { LAMBDA_238_TOTAL, LAMBDA_238_FISSION, DURANGO, KETCHAM2007_FC } from './constants.js';
import { HexPrismGrain, UField, u238AtomsPerUm3 } from './grain.js';
import { makeMineral } from './minerals.js';
import { makeRng, poisson, randomDirection, normal } from './random.js';

/**
 * Reduced c-axis length of an individual track: its cohort's rc plus the
 * track's own fixed deviate z times the c-axis projected length spread of
 * Ketcham et al. (2003) / Carlson & Donelick. This gives the natural spread
 * of lengths within a cohort (about 0.8 µm for unannealed tracks).
 */
export function trackRc(rc, z) {
  if (rc <= 0) return 0;
  return Math.max(0, rc + z * reducedStdDev(rc, true));
}

const DEFAULTS = {
  mineral: 'apatite', // 'apatite', 'monazite' or 'zircon'
  zirconModel: 'guenthner2013', // 'guenthner2013' (fanning curvilinear) or 'yamada2007' (parallel curvilinear)
  monaziteDensity: 'linear', // monazite ρ(r): 'linear' (2(r − 0.5), zero at total annealing) or 'geometric' (ρ = r)
  width: 100, // µm, across prism flats
  length: 200, // µm, along c
  uMean: 10, // ppm
  uSd: 2, // ppm, voxel-to-voxel spread
  // Uranium zoning (see UField in grain.js). uMean is the core U when zoned.
  uZoning: 'none', // 'none' | 'coreRim' | 'linear' | 'oscillatory'
  uRim: 10, // ppm, rim U (outermost band for oscillatory zoning)
  uZoneWidth: 10, // µm, rim thickness (coreRim) or band thickness (oscillatory)
  uZoneShape: 'concentric', // 'concentric' (all faces) | 'radial' (prism faces only)
  voxel: 10, // µm
  etchant: '5.5M',
  kinetics: 'durango', // 'durango' = fitted Durango rmr0, κ (Ketcham et al. 2007a Table 5a); 'dpar' = from Dpar
  dpar: null, // µm; null means Durango for the chosen etchant (also sets l0)
  l0c: null, // µm; c-axis projected initial length, null means from Dpar (Carlson et al. 1999)
  seed: 1,
  trackScale: 1, // real tracks represented by each simulated track
  minLength: 2.18, // µm, shorter tracks are unobservable (Carlson et al. 1999; Ketcham 2000)
  collapseLength: 4.0, // µm, tracks below this progressively break up and stop etching
  // High-angle tracks past the Donelick ALR transition are segmented: a
  // segment still etches where it cuts a polished surface, but the track can
  // no longer be revealed and measured as a confined track.
  segmentHighAngle: true,
  // Confined track length model:
  //  'ketcham'   each track's measurable length is drawn from Ketcham's mean
  //              (non-projected) length and spread for its cohort, weighted by
  //              relative density, which is how HeFTy and QTQt predict lengths
  //  'geometric' length from the track's angle to c (Donelick ellipse,
  //              segmentation), length-biased (Laslett et al. 1982)
  lengthModel: 'ketcham',
  // Whole-track erasure lifetime τ (Myr); 0 = off. Tracks vanish at rate 1/τ
  // regardless of length (e.g. ambient/radiation-enhanced healing in monazite).
  trackLifetime: 0,
};

export class Simulation {
  constructor(options = {}) {
    const o = { ...DEFAULTS, ...options };
    if (o.dpar == null) o.dpar = DURANGO.dpar[o.etchant];
    if (o.mineral !== 'apatite') o.segmentHighAngle = false;
    this.options = o;
    this.rng = makeRng(o.seed);
    this.grain = new HexPrismGrain({ width: o.width, length: o.length });
    this.uField = new UField(this.grain, {
      mean: o.uMean,
      sd: o.uSd,
      voxel: o.voxel,
      rng: this.rng,
      zoning: o.uZoning,
      rim: o.uRim,
      width: o.uZoneWidth,
      zoneShape: o.uZoneShape,
    });
    this.mineral = makeMineral(o);
    this.kinetics = this.mineral.kinetics;
    this.etch = this.mineral.etch;
    this.annealer = this.mineral.annealer;
    // 238U atoms in the grain today
    this.u238Atoms = u238AtomsPerUm3(this.uField.meanPpm, this.mineral.density) * this.grain.volume;

    this.steps = []; // {tStart, tEnd, dt, T}
    this.rmrHistory = []; // rmrHistory[k][i]: cohort i's rmr at end of step k
    this.trackCountAtStep = []; // tracks existing at end of step k

    // Track storage (grows as needed)
    this.n = 0;
    this._cap = 0;
    this._grow(1024);
  }

  _grow(cap) {
    const copy = (Old, size) => {
      const a = new Old.constructor(size);
      a.set(Old.subarray(0, this.n * (Old.length / this._cap)));
      return a;
    };
    if (this._cap === 0) {
      this.centre = new Float32Array(cap * 3);
      this.dir = new Float32Array(cap * 3);
      this.clip = new Float32Array(cap * 2);
      this.theta = new Float32Array(cap);
      this.cohort = new Uint32Array(cap);
      this.etchU = new Float32Array(cap);
      this.zLen = new Float32Array(cap);
      this.collapseU = new Float32Array(cap);
      this.fadeU = new Float32Array(cap);
    } else {
      this.centre = copy(this.centre, cap * 3);
      this.dir = copy(this.dir, cap * 3);
      this.clip = copy(this.clip, cap * 2);
      this.theta = copy(this.theta, cap);
      this.cohort = copy(this.cohort, cap);
      this.etchU = copy(this.etchU, cap);
      this.zLen = copy(this.zLen, cap);
      this.collapseU = copy(this.collapseU, cap);
      this.fadeU = copy(this.fadeU, cap);
    }
    this._cap = cap;
  }

  /** Current time (Ma), or null before the first step. */
  get time() {
    return this.steps.length ? this.steps[this.steps.length - 1].tEnd : null;
  }

  /** Expected number of real spontaneous fissions in the grain between ages t0 > t1 (Ma). */
  expectedFissions(t0, t1) {
    const L = LAMBDA_238_TOTAL;
    return (LAMBDA_238_FISSION * this.u238Atoms * (Math.exp(L * t0) - Math.exp(L * t1))) / L;
  }

  /**
   * Advance from age tStart (Ma) by dt (Myr) at temperature T (°C).
   * Returns the number of new simulated tracks.
   */
  advance(tStart, dt, T) {
    const tEnd = tStart - dt;
    const mid = 0.5 * (tStart + tEnd);
    this.annealer.step(tStart, dt, T, dt * Math.exp(LAMBDA_238_TOTAL * mid));
    const cohort = this.annealer.length - 1;
    const nNew = poisson(this.rng, this.expectedFissions(tStart, tEnd) / this.options.trackScale);
    if (this.n + nNew > this._cap) this._grow(Math.max(this._cap * 2, this.n + nNew));
    for (let j = 0; j < nNew; j++) {
      const i = this.n++;
      const p = this.uField.randomFissionSite(this.rng);
      const d = randomDirection(this.rng);
      this.centre.set(p, i * 3);
      this.dir.set(d, i * 3);
      this.clip.set(this.grain.clipLine(p, d), i * 2);
      this.theta[i] = (Math.acos(Math.abs(d[2])) * 180) / Math.PI;
      this.cohort[i] = cohort;
      this.etchU[i] = this.rng();
      this.zLen[i] = Math.max(-3, Math.min(3, normal(this.rng)));
      this.collapseU[i] = this.rng();
      this.fadeU[i] = this.rng();
    }
    this.steps.push({ tStart, tEnd, dt, T });
    this.rmrHistory.push(Float32Array.from(this.annealer.rmr));
    this.trackCountAtStep.push(this.n);
    return nNew;
  }

  /**
   * Whether track i, with cohort reduced length r and full length l, can be
   * etched and seen: it must pass the rc-dependent etch efficiency and must
   * not have collapsed. Both use fixed per-track random numbers, and both
   * probabilities only fall as the track shortens, so a lost track stays lost.
   */
  /**
   * Confined-track measurement for track i (cohort rc r, geometric length l):
   * returns [length, weight] or null if it can't be measured. Assumes the
   * track lies wholly inside the grain.
   */
  _confined(i, r, l) {
    if (r <= 0) return null;
    const pop = this.mineral.populationLength;
    if (!pop) {
      if (!this._observable(i, r, l) || this._segmented(i, r)) return null;
      return [l, l];
    }
    const lm = pop(r, this.zLen[i]);
    if (this.collapseU[i] >= this.etch.observability(lm)) return null;
    const w = this.mineral.relDensity(r);
    return w > 0 ? [lm, w] : null;
  }

  /** Current full (unclipped) length of track i for cohort reduced length r. */
  _length(i, r) {
    return r > 0 ? this.mineral.lengthAt(this.mineral.trackRc(r, this.zLen[i]) * this.kinetics.l0c, this.theta[i]) : 0;
  }

  _segmented(i, r) {
    return this.mineral.segmented(this.mineral.trackRc(r, this.zLen[i]) * this.kinetics.l0c, this.theta[i]);
  }

  /**
   * Fraction of each cohort's tracks not yet erased at the end of step k.
   * Optional whole-track erasure (trackLifetime τ, Myr): every track is
   * removed at a constant rate 1/τ, independently of its length, so
   * S = exp(−age/τ). Null when erasure is off.
   */
  _survival(k) {
    const tau = this.options.trackLifetime;
    if (!(tau > 0)) return null;
    const tk = this.steps[k].tEnd;
    const n = this.rmrHistory[k].length;
    const S = new Float64Array(n);
    for (let c = 0; c < n; c++) {
      const st = this.steps[c];
      S[c] = Math.exp(-Math.max(0, 0.5 * (st.tStart + st.tEnd) - tk) / tau);
    }
    return S;
  }

  _observable(i, r, l) {
    return this.etchU[i] < this.etch.efficiency(r) && this.collapseU[i] < this.etch.observability(l);
  }

  /** Run a whole t–T path (nodes {t: Ma, T: °C}). */
  runPath(path, { maxDt = 0.5, maxDT = 1 } = {}) {
    for (const s of discretisePath(path, { maxDt, maxDT })) this.advance(s.tStart, s.dt, s.T);
    return this;
  }

  /**
   * State of every track at the end of step k (default: latest).
   * Returns typed arrays ready for drawing and analysis:
   *   seg     [x0,y0,z0,x1,y1,z1] per track (current, clipped segment), µm
   *   length  current segment length, µm
   *   fullLength length before clipping (what a confined track would show)
   *   rc      cohort reduced c-axis length
   *   etchable 1 if the track would etch, else 0
   *   confined 1 if the whole track lies inside the grain
   *   birth   age at formation, Ma
   */
  snapshot(k = this.steps.length - 1) {
    if (k < 0) return { time: null, T: null, count: 0 };
    const n = this.trackCountAtStep[k];
    const rmr = this.rmrHistory[k];
    const rcCohort = new Float32Array(rmr.length);
    for (let c = 0; c < rmr.length; c++) rcCohort[c] = this.mineral.rcFromState(rmr[c]);
    const S = this._survival(k);

    const seg = new Float32Array(n * 6);
    const length = new Float32Array(n);
    const fullLength = new Float32Array(n);
    const rc = new Float32Array(n);
    const etchable = new Uint8Array(n);
    const confined = new Uint8Array(n);
    const segmented = new Uint8Array(n);
    const confLength = new Float32Array(n);
    const confWeight = new Float32Array(n);
    const birth = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      const r = S && this.fadeU[i] >= S[this.cohort[i]] ? 0 : rcCohort[this.cohort[i]];
      rc[i] = r;
      birth[i] = this.steps[this.cohort[i]].tStart;
      const l = this._length(i, r);
      fullLength[i] = l;
      const h = l / 2;
      const s0 = Math.max(-h, this.clip[i * 2]);
      const s1 = Math.min(h, this.clip[i * 2 + 1]);
      const len = Math.max(0, s1 - s0);
      length[i] = len;
      segmented[i] = r > 0 && this._segmented(i, r) ? 1 : 0;
      const inside = l > 0 && this.clip[i * 2] <= -h && this.clip[i * 2 + 1] >= h;
      const c = inside ? this._confined(i, r, l) : null;
      confined[i] = c ? 1 : 0;
      if (c) {
        confLength[i] = c[0];
        confWeight[i] = c[1];
      }
      etchable[i] = len > 0 && this._observable(i, r, l) ? 1 : 0;
      for (let a = 0; a < 3; a++) {
        const c0 = this.centre[i * 3 + a];
        const d0 = this.dir[i * 3 + a];
        seg[i * 6 + a] = c0 + s0 * d0;
        seg[i * 6 + 3 + a] = c0 + s1 * d0;
      }
    }
    const step = this.steps[k];
    return { k, time: step.tEnd, T: step.T, count: n, seg, length, fullLength, rc, etchable, confined, confLength, confWeight, segmented, birth, theta: this.theta.subarray(0, n) };
  }

  /**
   * Lightweight summary at the end of step k without building geometry:
   * track counts, length-weighted confined MTL and SD, and the pooled
   * Ketcham model age the grain would give if sampled at that moment.
   */
  statsAt(k = this.steps.length - 1) {
    if (k < 0) return null;
    const n = this.trackCountAtStep[k];
    const rmr = this.rmrHistory[k];
    const rcCohort = new Float64Array(rmr.length);
    let ft = 0;
    const tk = this.steps[k].tEnd;
    const S = this._survival(k);
    for (let c = 0; c < rmr.length; c++) {
      rcCohort[c] = this.mineral.rcFromState(rmr[c]);
      ft += this.annealer.weight[c] * Math.exp(-LAMBDA_238_TOTAL * tk) * this.mineral.relDensity(rcCohort[c]) * (S ? S[c] : 1);
    }
    const age = Math.log(1 + LAMBDA_238_TOTAL * ft) / LAMBDA_238_TOTAL;
    let etchable = 0;
    let confined = 0;
    let w = 0;
    let s1 = 0;
    let s2 = 0;
    for (let i = 0; i < n; i++) {
      if (S && this.fadeU[i] >= S[this.cohort[i]]) continue;
      const r = rcCohort[this.cohort[i]];
      if (r <= 0) continue;
      const l = this._length(i, r);
      const h = l / 2;
      const inside = this.clip[i * 2] <= -h && this.clip[i * 2 + 1] >= h;
      if (this._observable(i, r, l) && Math.max(-h, this.clip[i * 2]) < Math.min(h, this.clip[i * 2 + 1])) etchable++;
      if (!inside) continue;
      const c = this._confined(i, r, l);
      if (!c) continue;
      confined++;
      w += c[1];
      s1 += c[1] * c[0];
      s2 += c[1] * c[0] * c[0];
    }
    const mtl = w ? s1 / w : 0;
    return {
      k,
      time: tk,
      T: this.steps[k].T,
      tracks: n,
      etchable,
      confined,
      mtl,
      sd: w ? Math.sqrt(Math.max(0, s2 / w - mtl * mtl)) : 0,
      age,
    };
  }

  /**
   * Confined track length statistics from a snapshot, using each confined
   * track's measured length and weight (see lengthModel): relative density
   * for the Ketcham model, length (Laslett et al. 1982) for the geometric one.
   */
  static confinedStats(snap, { binWidth = 0.25, maxLength = 20 } = {}) {
    const nb = Math.ceil(maxLength / binWidth);
    const hist = new Float64Array(nb);
    let w = 0;
    let s = 0;
    let s2 = 0;
    let count = 0;
    for (let i = 0; i < snap.count; i++) {
      if (!snap.confined[i]) continue;
      const l = snap.confLength[i];
      const wi = snap.confWeight[i];
      w += wi;
      s += wi * l;
      s2 += wi * l * l;
      count++;
      hist[Math.min(nb - 1, Math.floor(l / binWidth))] += wi;
    }
    const mtl = w ? s / w : 0;
    const sd = w ? Math.sqrt(Math.max(0, s2 / w - mtl * mtl)) : 0;
    if (w) for (let b = 0; b < nb; b++) hist[b] /= w;
    return { mtl, sd, count, binWidth, hist: Array.from(hist) };
  }

}

export { KETCHAM2007_FC };
