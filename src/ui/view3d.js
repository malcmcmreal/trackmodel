// Dependency-free 3D view of the grain and its tracks on a 2D canvas.
// Orthographic projection with drag-to-rotate and wheel zoom.

import { fitCanvas } from './plots.js';

// Perceptually ordered colour ramp (viridis-like), t in [0, 1]
const RAMP = [
  [68, 1, 84], [72, 40, 120], [62, 74, 137], [49, 104, 142], [38, 130, 142],
  [31, 158, 137], [53, 183, 121], [109, 205, 89], [180, 222, 44], [253, 231, 37],
];
export function ramp(t) {
  const x = Math.max(0, Math.min(1, t)) * (RAMP.length - 1);
  const i = Math.min(RAMP.length - 2, Math.floor(x));
  const f = x - i;
  const c = RAMP[i].map((v, k) => Math.round(v + (RAMP[i + 1][k] - v) * f));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}

// Formation-time colours (magma-like, light end trimmed so lines stay visible on white).
// f = age / start age: 1 = oldest (dark purple), 0 = present day (coral).
const TIME_RAMP = [
  [251, 135, 97], [229, 80, 100], [181, 54, 122], [129, 37, 129], [79, 18, 123], [28, 16, 68],
];
export function timeRamp(f) {
  const x = Math.max(0, Math.min(1, f)) * (TIME_RAMP.length - 1);
  const i = Math.min(TIME_RAMP.length - 2, Math.floor(x));
  const g = x - i;
  const c = TIME_RAMP[i].map((v, k) => Math.round(v + (TIME_RAMP[i + 1][k] - v) * g));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}

const NBINS = 24;

export class GrainView {
  constructor(canvas) {
    this.canvas = canvas;
    this.yaw = 0.6;
    this.pitch = 0.35;
    this.zoom = 1;
    this.grain = null;
    this.snap = null;
    this.colorBy = 'rc';
    this.showGhost = false;
    this.ageRange = [100, 0];
    this.rcMin = 0.55;
    let last = null;
    canvas.addEventListener('pointerdown', (e) => {
      last = [e.clientX, e.clientY];
      canvas.setPointerCapture(e.pointerId);
    });
    canvas.addEventListener('pointermove', (e) => {
      if (!last) return;
      this.yaw += (e.clientX - last[0]) * 0.01;
      this.pitch = Math.max(-1.5, Math.min(1.5, this.pitch + (e.clientY - last[1]) * 0.01));
      last = [e.clientX, e.clientY];
      this.draw();
    });
    canvas.addEventListener('pointerup', () => (last = null));
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      this.zoom = Math.max(0.3, Math.min(8, this.zoom * Math.exp(-e.deltaY * 0.001)));
      this.draw();
    }, { passive: false });
  }

  setGrain(grain) {
    this.grain = grain;
    // Hexagon vertices in the xy plane (prism flats face ±x at 0°, 60°, 120°)
    const R = grain.circumradius;
    const hz = grain.length / 2;
    const ring = [];
    for (let k = 0; k < 6; k++) {
      const a = (Math.PI / 3) * k + Math.PI / 6;
      ring.push([R * Math.cos(a), R * Math.sin(a)]);
    }
    this.edges = [];
    for (let k = 0; k < 6; k++) {
      const [x0, y0] = ring[k];
      const [x1, y1] = ring[(k + 1) % 6];
      this.edges.push([[x0, y0, hz], [x1, y1, hz]], [[x0, y0, -hz], [x1, y1, -hz]], [[x0, y0, -hz], [x0, y0, hz]]);
    }
  }

  setSnapshot(snap) {
    this.snap = snap;
  }

  /** Slice to draw (or null): uses slice.outline (3D polygon). */
  setSlice(slice) {
    this.slice = slice;
  }

  _project() {
    const cy = Math.cos(this.yaw);
    const sy = Math.sin(this.yaw);
    const cp = Math.cos(this.pitch);
    const sp = Math.sin(this.pitch);
    const size = Math.max(this.grain.length, 2 * this.grain.circumradius);
    const s = (this.zoom * Math.min(this.w, this.h) * 0.85) / size;
    const cx = this.w / 2;
    const cyy = this.h / 2;
    // c-axis (z) drawn vertical on screen at zero pitch
    return (x, y, z) => {
      const X = cy * x - sy * y;
      const Y = sy * x + cy * y;
      const Zs = cp * z - sp * Y;
      return [cx + s * X, cyy - s * Zs];
    };
  }

  draw() {
    const { ctx, w, h } = fitCanvas(this.canvas);
    this.w = w;
    this.h = h;
    ctx.clearRect(0, 0, w, h);
    if (!this.grain) return;
    const P = this._project();

    ctx.lineWidth = 1;
    ctx.strokeStyle = '#9aa0a6';
    ctx.beginPath();
    for (const [a, b] of this.edges) {
      const p = P(...a);
      const q = P(...b);
      ctx.moveTo(p[0], p[1]);
      ctx.lineTo(q[0], q[1]);
    }
    ctx.stroke();

    // c-axis arrow
    const hz = this.grain.length / 2;
    const top = P(0, 0, hz * 1.12);
    const bot = P(0, 0, hz);
    ctx.strokeStyle = '#c0c4c8';
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(bot[0], bot[1]);
    ctx.lineTo(top[0], top[1]);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = '#6b7078';
    ctx.font = '11px system-ui, sans-serif';
    ctx.fillText('c', top[0] + 4, top[1]);

    const s = this.snap;
    if (!s || !s.count) {
      this._drawSlice(ctx, P);
      return;
    }
    const seg = s.seg;

    if (this.showGhost) {
      ctx.strokeStyle = 'rgba(150,150,150,0.25)';
      ctx.beginPath();
      for (let i = 0; i < s.count; i++) {
        if (s.etchable[i] || s.length[i] <= 0) continue;
        const p = P(seg[i * 6], seg[i * 6 + 1], seg[i * 6 + 2]);
        const q = P(seg[i * 6 + 3], seg[i * 6 + 4], seg[i * 6 + 5]);
        ctx.moveTo(p[0], p[1]);
        ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke();
    }

    // Segmented high-angle tracks: still etch at a surface, but not measurable
    if (s.segmented) {
      ctx.strokeStyle = 'rgba(120,120,120,0.55)';
      ctx.setLineDash([2, 2]);
      ctx.beginPath();
      for (let i = 0; i < s.count; i++) {
        if (!s.etchable[i] || !s.segmented[i]) continue;
        const p = P(seg[i * 6], seg[i * 6 + 1], seg[i * 6 + 2]);
        const q = P(seg[i * 6 + 3], seg[i * 6 + 4], seg[i * 6 + 5]);
        ctx.moveTo(p[0], p[1]);
        ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke();
      ctx.setLineDash([]);
    }

    const bins = Array.from({ length: NBINS }, () => []);
    const [aOld, aYoung] = this.ageRange;
    for (let i = 0; i < s.count; i++) {
      if (!s.etchable[i] || (s.segmented && s.segmented[i])) continue;
      const v = this.colorBy === 'rc'
        ? (s.rc[i] - this.rcMin) / (1 - this.rcMin)
        : this.colorBy === 'len'
          ? s.fullLength[i] / 17
          : (s.birth[i] - aYoung) / Math.max(1e-9, aOld - aYoung);
      bins[Math.max(0, Math.min(NBINS - 1, Math.floor(v * NBINS)))].push(i);
    }
    ctx.lineWidth = 1.2;
    bins.forEach((list, b) => {
      if (!list.length) return;
      ctx.strokeStyle = this.colorBy === 'age' ? timeRamp((b + 0.5) / NBINS) : ramp((b + 0.5) / NBINS);
      ctx.beginPath();
      for (const i of list) {
        const p = P(seg[i * 6], seg[i * 6 + 1], seg[i * 6 + 2]);
        const q = P(seg[i * 6 + 3], seg[i * 6 + 4], seg[i * 6 + 5]);
        ctx.moveTo(p[0], p[1]);
        ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke();
    });
    this._drawSlice(ctx, P);
  }

  _drawSlice(ctx, P) {
    const sl = this.slice;
    if (!sl || sl.outline.length < 3) return;
    ctx.beginPath();
    sl.outline.forEach((p, i) => {
      const q = P(...p);
      if (i) ctx.lineTo(q[0], q[1]);
      else ctx.moveTo(q[0], q[1]);
    });
    ctx.closePath();
    ctx.fillStyle = 'rgba(208,88,44,0.10)';
    ctx.fill();
    ctx.strokeStyle = 'rgba(208,88,44,0.9)';
    ctx.lineWidth = 1.5;
    ctx.stroke();
  }
}
