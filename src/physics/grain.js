// Grain geometry and uranium distribution.
//
// The grain is a right prism with the crystallographic c-axis along z,
// centred on the origin: hexagonal for apatite, tetragonal (square cross
// section) for zircon and monazite. Lengths are in µm.

import { normal } from './random.js';
import { AVOGADRO, U238_ATOMIC_FRACTION, U_MOLAR_MASS, DURANGO } from './constants.js';

/** Outward prism-face normals in the xy plane; one face always faces +x. */
function prismNormals(sides) {
  return Array.from({ length: sides }, (_, k) => {
    const r = (2 * Math.PI * k) / sides;
    return [Math.cos(r), Math.sin(r)];
  });
}

export class PrismGrain {
  /**
   * @param {object} o
   * @param {number} [o.sides=6]    6 = hexagonal prism, 4 = tetragonal prism
   * @param {number} [o.width=100]  distance across the prism flats, µm
   * @param {number} [o.length=200] length along c, µm
   */
  constructor({ sides = 6, width = 100, length = 200 } = {}) {
    this.sides = sides;
    this.shape = sides === 4 ? 'tetragonal' : sides === 6 ? 'hexagonal' : `${sides}-sided`;
    this.width = width;
    this.length = length;
    this.apothem = width / 2;
    this.circumradius = this.apothem / Math.cos(Math.PI / sides);
    this.prismNormals = prismNormals(sides);
    // Cross-section corners, between adjacent prism faces
    this.ring = Array.from({ length: sides }, (_, k) => {
      const a = (Math.PI * (2 * k + 1)) / sides;
      return [this.circumradius * Math.cos(a), this.circumradius * Math.sin(a)];
    });
    // Bounding planes as {n, d}: points inside satisfy n·p <= d.
    this.planes = this.prismNormals.map(([x, y]) => ({ n: [x, y, 0], d: this.apothem }));
    this.planes.push({ n: [0, 0, 1], d: length / 2 });
    this.planes.push({ n: [0, 0, -1], d: length / 2 });
  }

  /** Half-width of the grain along unit vector n (max of n·p over the grain). */
  extentAlong(n) {
    let r = 0;
    for (const [x, y] of this.ring) r = Math.max(r, Math.abs(n[0] * x + n[1] * y));
    return r + Math.abs(n[2]) * (this.length / 2);
  }

  get volume() {
    const a = this.apothem;
    return this.sides * a * a * Math.tan(Math.PI / this.sides) * this.length; // µm^3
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

/** Apatite habit: hexagonal prism. */
export class HexPrismGrain extends PrismGrain {
  constructor(o = {}) {
    super({ ...o, sides: 6 });
  }
}

/** Zircon / monazite habit: tetragonal (square) prism. */
export class TetragonalPrismGrain extends PrismGrain {
  constructor(o = {}) {
    super({ ...o, sides: 4 });
  }
}

/** Prism sides for each mineral's grain. */
export const GRAIN_SIDES = { apatite: 6, zircon: 4, monazite: 4 };

/** 238U atoms per µm³ for a concentration in ppm (by weight). */
export function u238AtomsPerUm3(ppm, density = DURANGO.density) {
  const perCm3 = (ppm * 1e-6 * density * AVOGADRO * U238_ATOMIC_FRACTION) / U_MOLAR_MASS;
  return perCm3 * 1e-12;
}

/** Uranium zoning styles understood by UField. */
export const ZONING = ['none', 'coreRim', 'linear', 'oscillatory'];

/**
 * Uranium field: a zoning profile plus voxel-to-voxel noise.
 *
 * The profile depends only on a point's depth below the grain surface, so
 * zones are nested shells parallel to the crystal faces, as growth zoning is.
 *  - zoneShape 'concentric': depth to the nearest face, prism or basal
 *  - zoneShape 'radial':     depth to the nearest prism face only, so zones
 *                            are prismatic tubes around the c-axis
 *
 * Zoning styles (mean = core U, rim = rim U, width in µm):
 *  - 'none'        homogeneous at `mean`
 *  - 'coreRim'     `rim` within `width` of the surface, `mean` inside
 *  - 'linear'      linear from `rim` at the surface to `mean` at the centre
 *  - 'oscillatory' bands `width` thick, alternating `rim` (outermost) and
 *                  `mean`
 *
 * On top of the profile each voxel (default 10 µm) gets an additive deviate
 * drawn from N(0, sd); concentrations are truncated at zero. With zoning
 * 'none' this is the original normal-distribution field: each voxel is
 * N(mean, sd).
 */
export class UField {
  constructor(grain, { mean = 10, sd = 2, voxel = 10, rng, zoning = 'none', rim = mean, width = 10, zoneShape = 'concentric' }) {
    if (!ZONING.includes(zoning)) throw new Error(`unknown zoning '${zoning}'`);
    this.grain = grain;
    this.mean = mean;
    this.sd = sd;
    this.voxel = voxel;
    this.zoning = zoning;
    this.rim = rim;
    this.width = Math.max(1e-6, width);
    this.zoneShape = zoneShape;
    // Depth of the grain centre below the zoned faces
    this.maxDepth = zoneShape === 'radial' ? grain.apothem : Math.min(grain.apothem, grain.length / 2);
    const R = grain.circumradius;
    this.origin = [-R, -R, -grain.length / 2];
    this.dims = [
      Math.ceil((2 * R) / voxel),
      Math.ceil((2 * R) / voxel),
      Math.ceil(grain.length / voxel),
    ];
    const n = this.dims[0] * this.dims[1] * this.dims[2];
    // Per-voxel additive noise (same random stream as the original field)
    this.noise = new Float32Array(n);
    let maxNoise = 0;
    for (let i = 0; i < n; i++) {
      const v = sd > 0 ? sd * normal(rng) : 0;
      this.noise[i] = v;
      if (v > maxNoise) maxNoise = v;
    }
    // Concentration at each voxel centre (handy for maps and checks)
    this.values = new Float32Array(n);
    for (let k = 0; k < this.dims[2]; k++)
      for (let j = 0; j < this.dims[1]; j++)
        for (let i = 0; i < this.dims[0]; i++) this.values[this._index(i, j, k)] = this.ppmAt(this._centre(i, j, k));
    const pmax = zoning === 'none' ? mean : Math.max(mean, rim);
    this.maxPpm = Math.max(0, pmax + maxNoise);
    this.meanPpm = zoning === 'none' ? this._voxelMean() : this._fineMean();
  }

  /** Depth (µm) below the nearest zoned face; 0 on the surface. */
  depth(p) {
    const g = this.grain;
    let h = 0;
    for (const [x, y] of g.prismNormals) h = Math.max(h, Math.abs(x * p[0] + y * p[1]));
    let d = g.apothem - h;
    if (this.zoneShape !== 'radial') d = Math.min(d, g.length / 2 - Math.abs(p[2]));
    return Math.max(0, d);
  }

  /** Zoning profile at depth d (µm), without the voxel noise. */
  profileAt(d) {
    const { mean, rim, width } = this;
    switch (this.zoning) {
      case 'coreRim':
        return d < width ? rim : mean;
      case 'linear':
        return rim + (mean - rim) * Math.min(1, d / this.maxDepth);
      case 'oscillatory':
        return Math.floor(d / width) % 2 === 0 ? rim : mean;
      default:
        return mean;
    }
  }

  /** Mean over voxel centres inside the grain (unzoned field). */
  _voxelMean() {
    // Mean over voxels whose centres fall inside the grain
    let s = 0;
    let c = 0;
    for (let k = 0; k < this.dims[2]; k++)
      for (let j = 0; j < this.dims[1]; j++)
        for (let i = 0; i < this.dims[0]; i++) {
          const p = this._centre(i, j, k);
          if (this.grain.contains(p)) {
            s += Math.max(0, this.mean + this.noise[this._index(i, j, k)]);
            c++;
          }
        }
    return c ? s / c : this.mean;
  }

  /** Volume mean of a zoned field on a sub-voxel grid (zone edges are sharp). */
  _fineMean() {
    const g = this.grain;
    const step = Math.min(this.voxel / 4, this.width / 4, 2);
    const R = g.circumradius;
    const nx = Math.ceil((2 * R) / step);
    const nz = Math.ceil(g.length / step);
    let s = 0;
    let c = 0;
    const p = [0, 0, 0];
    for (let k = 0; k < nz; k++) {
      p[2] = -g.length / 2 + (k + 0.5) * (g.length / nz);
      for (let j = 0; j < nx; j++) {
        p[1] = -R + (j + 0.5) * ((2 * R) / nx);
        for (let i = 0; i < nx; i++) {
          p[0] = -R + (i + 0.5) * ((2 * R) / nx);
          if (!g.contains(p)) continue;
          s += this.ppmAt(p);
          c++;
        }
      }
    }
    return c ? s / c : this.mean;
  }

  _index(i, j, k) {
    return i + this.dims[0] * (j + this.dims[1] * k);
  }

  _centre(i, j, k) {
    const v = this.voxel;
    return [this.origin[0] + (i + 0.5) * v, this.origin[1] + (j + 0.5) * v, this.origin[2] + (k + 0.5) * v];
  }

  _voxelAt(p) {
    const v = this.voxel;
    const i = Math.min(this.dims[0] - 1, Math.max(0, Math.floor((p[0] - this.origin[0]) / v)));
    const j = Math.min(this.dims[1] - 1, Math.max(0, Math.floor((p[1] - this.origin[1]) / v)));
    const k = Math.min(this.dims[2] - 1, Math.max(0, Math.floor((p[2] - this.origin[2]) / v)));
    return this._index(i, j, k);
  }

  ppmAt(p) {
    const base = this.zoning === 'none' ? this.mean : this.profileAt(this.depth(p));
    return Math.max(0, base + this.noise[this._voxelAt(p)]);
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

/** The original unzoned field: each voxel N(mean, sd), truncated at zero. */
export class NormalUField extends UField {
  constructor(grain, o) {
    super(grain, { ...o, zoning: 'none' });
  }
}
