// Apatite grain geometry and uranium distribution.
//
// The grain is a hexagonal prism with the crystallographic c-axis along z,
// centred on the origin. Lengths are in µm.

import { normal } from './random.js';
import { AVOGADRO, U238_ATOMIC_FRACTION, U_MOLAR_MASS, DURANGO } from './constants.js';

const HEX_NORMALS = [0, 60, 120].map((d) => {
  const r = (d * Math.PI) / 180;
  return [Math.cos(r), Math.sin(r)];
});

export class HexPrismGrain {
  /**
   * @param {object} o
   * @param {number} [o.width=100]  distance across the prism flats, µm
   * @param {number} [o.length=200] length along c, µm
   */
  constructor({ width = 100, length = 200 } = {}) {
    this.width = width;
    this.length = length;
    this.apothem = width / 2;
    this.circumradius = this.apothem / Math.cos(Math.PI / 6);
    // Bounding planes as {n, d}: points inside satisfy n·p <= d.
    this.planes = [];
    for (const [x, y] of HEX_NORMALS) {
      this.planes.push({ n: [x, y, 0], d: this.apothem });
      this.planes.push({ n: [-x, -y, 0], d: this.apothem });
    }
    this.planes.push({ n: [0, 0, 1], d: length / 2 });
    this.planes.push({ n: [0, 0, -1], d: length / 2 });
  }

  get volume() {
    return 2 * Math.sqrt(3) * this.apothem * this.apothem * this.length; // µm^3
  }

  contains(p) {
    for (const pl of this.planes) {
      if (pl.n[0] * p[0] + pl.n[1] * p[1] + pl.n[2] * p[2] > pl.d) return false;
    }
    return true;
  }

  /** Uniform random point inside the grain. */
  randomPoint(rng) {
    const R = this.circumradius;
    for (;;) {
      const p = [(2 * rng() - 1) * R, (2 * rng() - 1) * R, (rng() - 0.5) * this.length];
      if (this.contains(p)) return p;
    }
  }

  /**
   * Parameter range [s0, s1] for which centre + s·dir lies inside the grain
   * (Cyrus–Beck clipping against the convex prism).
   */
  clipLine(centre, dir) {
    let s0 = -Infinity;
    let s1 = Infinity;
    for (const { n, d } of this.planes) {
      const nd = n[0] * dir[0] + n[1] * dir[1] + n[2] * dir[2];
      const nc = n[0] * centre[0] + n[1] * centre[1] + n[2] * centre[2];
      if (Math.abs(nd) < 1e-15) {
        if (nc > d) return [0, 0];
        continue;
      }
      const s = (d - nc) / nd;
      if (nd > 0) s1 = Math.min(s1, s);
      else s0 = Math.max(s0, s);
    }
    return s0 <= s1 ? [s0, s1] : [0, 0];
  }
}

/** 238U atoms per µm³ for a concentration in ppm (by weight). */
export function u238AtomsPerUm3(ppm, density = DURANGO.density) {
  const perCm3 = (ppm * 1e-6 * density * AVOGADRO * U238_ATOMIC_FRACTION) / U_MOLAR_MASS;
  return perCm3 * 1e-12;
}

/**
 * Uranium field on a regular voxel grid. In "normal" mode each voxel's
 * concentration is drawn from N(mean, sd), truncated at zero; sd = 0 gives a
 * homogeneous grain. Zoning profiles can be added as other field types with
 * the same interface: ppmAt(p), maxPpm, meanPpm.
 */
export class NormalUField {
  constructor(grain, { mean = 10, sd = 2, voxel = 10, rng }) {
    this.grain = grain;
    this.mean = mean;
    this.sd = sd;
    this.voxel = voxel;
    const R = grain.circumradius;
    this.origin = [-R, -R, -grain.length / 2];
    this.dims = [
      Math.ceil((2 * R) / voxel),
      Math.ceil((2 * R) / voxel),
      Math.ceil(grain.length / voxel),
    ];
    const n = this.dims[0] * this.dims[1] * this.dims[2];
    this.values = new Float32Array(n);
    let max = 0;
    for (let i = 0; i < n; i++) {
      const v = sd > 0 ? Math.max(0, mean + sd * normal(rng)) : mean;
      this.values[i] = v;
      if (v > max) max = v;
    }
    this.maxPpm = max;
    // Mean over voxels whose centres fall inside the grain
    let s = 0;
    let c = 0;
    for (let k = 0; k < this.dims[2]; k++)
      for (let j = 0; j < this.dims[1]; j++)
        for (let i = 0; i < this.dims[0]; i++) {
          const p = this._centre(i, j, k);
          if (grain.contains(p)) {
            s += this.values[this._index(i, j, k)];
            c++;
          }
        }
    this.meanPpm = c ? s / c : mean;
  }

  _index(i, j, k) {
    return i + this.dims[0] * (j + this.dims[1] * k);
  }

  _centre(i, j, k) {
    const v = this.voxel;
    return [this.origin[0] + (i + 0.5) * v, this.origin[1] + (j + 0.5) * v, this.origin[2] + (k + 0.5) * v];
  }

  ppmAt(p) {
    const v = this.voxel;
    const i = Math.min(this.dims[0] - 1, Math.max(0, Math.floor((p[0] - this.origin[0]) / v)));
    const j = Math.min(this.dims[1] - 1, Math.max(0, Math.floor((p[1] - this.origin[1]) / v)));
    const k = Math.min(this.dims[2] - 1, Math.max(0, Math.floor((p[2] - this.origin[2]) / v)));
    return this.values[this._index(i, j, k)];
  }

  /** Random point with probability proportional to local U (rejection sampling). */
  randomFissionSite(rng) {
    if (this.maxPpm <= 0) return this.grain.randomPoint(rng);
    for (;;) {
      const p = this.grain.randomPoint(rng);
      if (rng() * this.maxPpm <= this.ppmAt(p)) return p;
    }
  }
}
