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

import { lengthAtAngle, densityFromRc } from './annealing.js';
import { RC_TOTAL_ANNEALING } from './constants.js';

const N_THETA = 360;

function weightedLength(lc) {
  let s = 0;
  for (let i = 0; i < N_THETA; i++) {
    const th = ((i + 0.5) / N_THETA) * 90; // fold to 0–90°
    const r = (th * Math.PI) / 180;
    s += lengthAtAngle(lc, th) * Math.sin(r) * Math.sin(r);
  }
  return s / N_THETA;
}

export class EtchEfficiency {
  constructor(l0c, { step = 0.001 } = {}) {
    this.l0c = l0c;
    this.step = step;
    this.ref = weightedLength(l0c);
    this.rcMin = RC_TOTAL_ANNEALING;
    const n = Math.round((1 - this.rcMin) / step) + 1;
    this.G = new Float64Array(n);
    this.eta = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      const rc = this.rcMin + i * step;
      const g = weightedLength(rc * l0c) / this.ref;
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
