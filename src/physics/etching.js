// Etch efficiency: reconciles geometric track counting with the empirical
// length–density relation of Ketcham et al. (2000).
//
// A polished surface intersects a track with probability proportional to the
// track's length projected onto the surface normal. For a population of
// randomly oriented tracks of reduced c-axis length rc, the geometric
// density relative to unannealed tracks, on a surface parallel to c (a prism
// face, the usual mount orientation), is
//
//   G(rc) = ∫ l(rc, θ) sin²θ dθ / ∫ l(1, θ) sin²θ dθ ,  θ = angle to c
//
// (the azimuthal integral cancels). Observed density falls faster than G
// because short, highly annealed tracks are less often etched. We give each
// track a fixed random number u at birth and treat it as etchable while
// u < η(rc) = ρ_emp(rc) / G(rc). Because η falls as rc falls, a track that
// stops being etchable never comes back.

import { lengthAtAngle, densityFromRc, reducedStdDev, inAlrRegime } from './annealing.js';
import { RC_TOTAL_ANNEALING } from './constants.js';

const N_THETA = 180;
// 5-point Gauss–Hermite nodes/weights for averaging over the per-track
// length deviate z ~ N(0, 1)
const GH = [
  [-2.856970013872806, 0.011257411327720691],
  [-1.355626179974266, 0.2220759220056126],
  [0, 0.5333333333333333],
  [1.355626179974266, 0.2220759220056126],
  [2.856970013872806, 0.011257411327720691],
];

/** Default limits on observable track length (µm). */
export const MIN_OBSERVABLE_LENGTH = 2.18; // shortest of >38,000 confined tracks, Carlson et al. (1999); Ketcham (2000)
export const COLLAPSE_LENGTH = 4.0; // below this, tracks break up and are rarely revealed

/**
 * Probability that a track of full length l (µm) is still a continuous,
 * revealable track: 0 below minLength, 1 above collapseLength, and falling
 * steeply (cubic) between, so that tracks shrinking below ~4 µm break into
 * segments and stop etching rather than lingering as short tracks.
 */
export function observability(l, minLength = MIN_OBSERVABLE_LENGTH, collapseLength = COLLAPSE_LENGTH) {
  if (l < minLength) return 0;
  if (l >= collapseLength || collapseLength <= minLength) return 1;
  const x = (l - minLength) / (collapseLength - minLength);
  return x * x * x;
}

function weightedLength(rc, l0c, obs, segment) {
  let s = 0;
  const sd = reducedStdDev(rc, true);
  for (let i = 0; i < N_THETA; i++) {
    const th = ((i + 0.5) / N_THETA) * 90; // fold to 0–90°
    const r = (th * Math.PI) / 180;
    const w = Math.sin(r) * Math.sin(r);
    for (const [z, wz] of GH) {
      const lc = Math.max(0, rc + z * sd) * l0c;
      if (segment && inAlrRegime(lc, th)) continue;
      const l = lengthAtAngle(lc, th);
      s += wz * w * l * obs(l);
    }
  }
  return s / N_THETA;
}

export class EtchEfficiency {
  /**
   * @param {number} l0c
   * @param {object} o
   * @param {number} [o.minLength]      µm, tracks shorter than this are never seen
   * @param {number} [o.collapseLength] µm, tracks shorter than this fade out
   * @param {boolean} [o.segmentHighAngle=false] drop ALR-regime tracks from the surface count too
   *        (off by default: a segmented track still etches where a segment cuts the surface)
   */
  constructor(l0c, { step = 0.002, minLength = MIN_OBSERVABLE_LENGTH, collapseLength = COLLAPSE_LENGTH, segmentHighAngle = false } = {}) {
    this.l0c = l0c;
    this.segmentHighAngle = segmentHighAngle;
    this.step = step;
    this.minLength = minLength;
    this.collapseLength = collapseLength;
    const obs = (l) => observability(l, minLength, collapseLength);
    this.observability = obs;
    this.ref = weightedLength(1, l0c, obs, segmentHighAngle);
    this.rcMin = RC_TOTAL_ANNEALING;
    const n = Math.round((1 - this.rcMin) / step) + 1;
    this.G = new Float64Array(n);
    this.eta = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      const rc = this.rcMin + i * step;
      const g = weightedLength(rc, l0c, obs, segmentHighAngle) / this.ref;
      this.G[i] = g;
      this.eta[i] = g > 0 ? Math.min(1, densityFromRc(rc) / g) : 0;
    }
    // Make η non-increasing as rc falls, so a track never becomes etchable
    // again once lost. Where geometry alone already removes more tracks than
    // the empirical curve (rc below about 0.65), η is capped at 1.
    for (let i = n - 2; i >= 0; i--) this.eta[i] = Math.min(this.eta[i], this.eta[i + 1]);
  }

  _interp(arr, rc) {
    if (rc >= 1) return arr[arr.length - 1];
    if (rc < this.rcMin) return 0;
    const x = (rc - this.rcMin) / this.step;
    const i = Math.floor(x);
    const f = x - i;
    return i + 1 < arr.length ? arr[i] * (1 - f) + arr[i + 1] * f : arr[i];
  }

  /** Probability that a track of reduced c-axis length rc is etchable. */
  efficiency(rc) {
    return this._interp(this.eta, rc);
  }

  /** Geometric (length-only) relative density on a prism face. */
  geometric(rc) {
    return this._interp(this.G, rc);
  }
}
