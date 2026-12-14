// Polished slice through the grain: semi-tracks, surface density and age.
//
// The slice is a plane n·p = d. Material on the +n side is polished away;
// tracks that cross the plane leave a semi-track in the retained material,
// running from the surface intersection to the track's end below it.
//
// Apparent age (absolute, external-detector-free form, like LA-ICP-MS dating
// with a known U concentration):
//
//   ρs = λf · N238 · Q · (e^{λt} − 1)/λ
//
// where ρs is the surface density of etchable semi-tracks, N238 the 238U atom
// density measured on the slice, and Q the mean projected length E[l0|n·d]
// of unannealed, randomly oriented tracks on a plane of this orientation.
// Annealing lowers ρs through shorter tracks (geometry) and lost tracks
// (etch efficiency), so the slice age falls below the formation age just as
// a real fission track age does.

import { LAMBDA_238_TOTAL, LAMBDA_238_FISSION } from './constants.js';
import { lengthAtAngle } from './annealing.js';
import { u238AtomsPerUm3 } from './grain.js';
import { makeRng } from './random.js';

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a) => {
  const l = Math.hypot(...a);
  return a.map((x) => x / l);
};

/**
 * @param {object} o
 * @param {number} [o.angle=0]  angle between the polished surface and the
 *        c-axis in degrees: 0 = parallel to c (prism face), 90 = basal
 * @param {number} [o.offset=0] position of the surface along its normal, µm
 *        from the grain centre
 * @param {number} [o.margin=10] µm; only count tracks whose surface
 *        intersection is at least this far from the grain edge, as an
 *        analyst would avoid the edges
 */
export class Slice {
  constructor(grain, { angle = 0, offset = 0, margin = 10 } = {}) {
    this.grain = grain;
    this.angle = angle;
    this.offset = offset;
    this.margin = margin;
    const a = (angle * Math.PI) / 180;
    this.n = [Math.cos(a), 0, Math.sin(a)];
    this.d = offset;
    // In-plane basis: v follows the c-axis as closely as possible
    const c = [0, 0, 1];
    let v = sub(c, this.n.map((x) => x * dot(c, this.n)));
    if (Math.hypot(...v) < 1e-6) v = [0, 1, 0];
    this.v = norm(v);
    this.u = norm(cross(this.v, this.n));
    this.outline = this._polygon(0);
    this.countPolygon = this._polygon(margin);
    this.area = polygonArea(this.countPolygon.map((p) => this.to2D(p)));
    this.fullArea = polygonArea(this.outline.map((p) => this.to2D(p)));
  }

  to2D(p) {
    return [dot(p, this.u), dot(p, this.v)];
  }

  /** Cross-section polygon of the grain (shrunk inwards by `inset`) in 3D. */
  _polygon(inset) {
    const R = 4 * Math.max(this.grain.length, this.grain.circumradius);
    const o = this.n.map((x) => x * this.d);
    let poly = [
      [-R, -R],
      [R, -R],
      [R, R],
      [-R, R],
    ].map(([a, b]) => [0, 1, 2].map((k) => o[k] + a * this.u[k] + b * this.v[k]));
    for (const { n, d } of this.grain.planes) {
      const dd = d - inset;
      const out = [];
      for (let i = 0; i < poly.length; i++) {
        const P = poly[i];
        const Q = poly[(i + 1) % poly.length];
        const sp = dot(n, P) - dd;
        const sq = dot(n, Q) - dd;
        if (sp <= 0) out.push(P);
        if (sp * sq < 0) {
          const f = sp / (sp - sq);
          out.push([0, 1, 2].map((k) => P[k] + f * (Q[k] - P[k])));
        }
      }
      poly = out;
      if (!poly.length) break;
    }
    return poly;
  }

  _inCountArea(p) {
    for (const { n, d } of this.grain.planes) if (dot(n, p) > d - this.margin) return false;
    return true;
  }

  /**
   * Mean projected unannealed length E[l0(θ)·|n·d|] for this orientation, µm.
   * `lengthAt(lc, θ)` gives track length versus angle (apatite: Donelick
   * ellipse; isotropic minerals: lc).
   */
  geometricFactor(l0c, lengthAt = lengthAtAngle) {
    if (this._q && this._q.l0c === l0c && this._q.lengthAt === lengthAt) return this._q.value;
    const nTh = 180;
    const nPh = 72;
    let s = 0;
    let w = 0;
    for (let i = 0; i < nTh; i++) {
      const th = ((i + 0.5) / nTh) * Math.PI; // angle to c
      const st = Math.sin(th);
      const l = lengthAt(l0c, (Math.min(th, Math.PI - th) * 180) / Math.PI);
      for (let j = 0; j < nPh; j++) {
        const ph = ((j + 0.5) / nPh) * 2 * Math.PI;
        const d = [st * Math.cos(ph), st * Math.sin(ph), Math.cos(th)];
        s += l * Math.abs(dot(d, this.n)) * st;
        w += st;
      }
    }
    this._q = { l0c, lengthAt, value: s / w };
    return this._q.value;
  }

  /** Mean U (ppm) over the counting area, as a spot analysis would measure it. */
  meanU(uField, nSamples = 2000, seed = 99) {
    const poly2 = this.countPolygon.map((p) => this.to2D(p));
    if (poly2.length < 3) return uField.meanPpm;
    const xs = poly2.map((p) => p[0]);
    const ys = poly2.map((p) => p[1]);
    const [x0, x1, y0, y1] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
    const rng = makeRng(seed);
    const o = this.n.map((x) => x * this.d);
    let s = 0;
    let c = 0;
    for (let k = 0; k < nSamples * 4 && c < nSamples; k++) {
      const a = x0 + rng() * (x1 - x0);
      const b = y0 + rng() * (y1 - y0);
      const p = [0, 1, 2].map((q) => o[q] + a * this.u[q] + b * this.v[q]);
      if (!this._inCountArea(p)) continue;
      s += uField.ppmAt(p);
      c++;
    }
    return c ? s / c : uField.meanPpm;
  }

  /**
   * Analyse a simulation snapshot.
   * @returns semi-tracks (3D and surface-projected lengths, 2D drawing
   *   coordinates), counts, density (tracks/cm²), U, and apparent age.
   */
  analyse(sim, snap, { minSemiLength = 0 } = {}) {
    const n = this.n;
    const d = this.d;
    const semis = [];
    const seg = snap.seg;
    let counted = 0;
    for (let i = 0; i < snap.count; i++) {
      if (!snap.etchable[i]) continue;
      const A = [seg[i * 6], seg[i * 6 + 1], seg[i * 6 + 2]];
      const B = [seg[i * 6 + 3], seg[i * 6 + 4], seg[i * 6 + 5]];
      const sA = dot(n, A) - d;
      const sB = dot(n, B) - d;
      if (sA * sB >= 0) continue;
      const f = sA / (sA - sB);
      const P = [0, 1, 2].map((k) => A[k] + f * (B[k] - A[k]));
      const E = sA < 0 ? A : B; // end in the retained material
      const r = sub(E, P);
      const len = Math.hypot(...r);
      if (len < minSemiLength) continue;
      const depth = -dot(r, n);
      const proj = Math.sqrt(Math.max(0, len * len - depth * depth));
      const inArea = this._inCountArea(P);
      if (inArea) counted++;
      const p2 = this.to2D(P);
      const e2 = this.to2D(E);
      semis.push({ i, length: len, projected: proj, depth, inArea, p: p2, e: e2, rc: snap.rc[i], birth: snap.birth[i] });
    }
    const scale = sim.options.trackScale;
    const areaUm2 = this.area;
    const rhoUm2 = areaUm2 > 0 ? (counted * scale) / areaUm2 : 0;
    const uPpm = this.meanU(sim.uField);
    const n238 = u238AtomsPerUm3(uPpm, sim.mineral.density);
    const Q = this.geometricFactor(sim.kinetics.l0c, sim.mineral.lengthAt);
    const L = LAMBDA_238_TOTAL;
    const x = (L * rhoUm2) / (LAMBDA_238_FISSION * n238 * Q);
    const age = n238 > 0 ? Math.log(1 + x) / L : NaN;
    // Poisson counting error only (U assumed exact)
    const ageErr = counted > 0 ? age / Math.sqrt(counted) : NaN;
    // age is relative to the moment of the snapshot
    const inArea = semis.filter((s) => s.inArea);
    const mean = (k) => (inArea.length ? inArea.reduce((a, s) => a + s[k], 0) / inArea.length : 0);
    return {
      semis,
      counted,
      countedReal: counted * scale,
      area: areaUm2,
      densityPerCm2: rhoUm2 * 1e8,
      uPpm,
      Q,
      age,
      ageErr,
      meanSemiLength: mean('length'),
      meanProjectedLength: mean('projected'),
    };
  }
}

export function polygonArea(pts) {
  let s = 0;
  for (let i = 0; i < pts.length; i++) {
    const [x0, y0] = pts[i];
    const [x1, y1] = pts[(i + 1) % pts.length];
    s += x0 * y1 - x1 * y0;
  }
  return Math.abs(s) / 2;
}
