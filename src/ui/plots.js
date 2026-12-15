// Minimal canvas plotting: axes, lines, histograms and a t–T path editor.

export function fitCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const r = canvas.getBoundingClientRect();
  const w = Math.max(10, Math.round(r.width * dpr));
  const h = Math.max(10, Math.round(r.height * dpr));
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: r.width, h: r.height };
}

function niceTicks(a, b, n = 5) {
  const lo = Math.min(a, b);
  const hi = Math.max(a, b);
  const span = hi - lo || 1;
  const raw = span / n;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n) || 10 * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}

/** Axes with a linear mapping. x0/x1 and y0/y1 may run in either direction. */
export class Axes {
  // y0 is drawn at the bottom unless invertY is set (then y0 is at the top)
  constructor(canvas, { x0, x1, y0, y1, xlabel = '', ylabel = '', invertY = false, pad = { l: 46, r: 12, t: 10, b: 34 } }) {
    Object.assign(this, { canvas, x0, x1, y0, y1, xlabel, ylabel, invertY, pad });
  }

  begin() {
    const { ctx, w, h } = fitCanvas(this.canvas);
    this.ctx = ctx;
    this.w = w;
    this.h = h;
    ctx.clearRect(0, 0, w, h);
    return ctx;
  }

  px(x) {
    const { l, r } = this.pad;
    return l + ((x - this.x0) / (this.x1 - this.x0)) * (this.w - l - r);
  }

  py(y) {
    const { t, b } = this.pad;
    const f = (y - this.y0) / (this.y1 - this.y0);
    return t + (this.invertY ? f : 1 - f) * (this.h - t - b);
  }

  ix(px) {
    const { l, r } = this.pad;
    return this.x0 + ((px - l) / (this.w - l - r)) * (this.x1 - this.x0);
  }

  iy(py) {
    const { t, b } = this.pad;
    const f = (py - t) / (this.h - t - b);
    return this.y0 + (this.invertY ? f : 1 - f) * (this.y1 - this.y0);
  }

  drawFrame() {
    const c = this.ctx;
    const { l, r, t, b } = this.pad;
    c.save();
    c.strokeStyle = '#e8e8e2';
    c.fillStyle = '#6b7078';
    c.font = '11px system-ui, sans-serif';
    c.lineWidth = 1;
    c.textAlign = 'center';
    c.textBaseline = 'top';
    for (const v of niceTicks(this.x0, this.x1)) {
      const x = this.px(v);
      c.beginPath();
      c.moveTo(x, t);
      c.lineTo(x, this.h - b);
      c.stroke();
      c.fillText(String(v), x, this.h - b + 4);
    }
    c.textAlign = 'right';
    c.textBaseline = 'middle';
    for (const v of niceTicks(this.y0, this.y1, 4)) {
      const y = this.py(v);
      c.beginPath();
      c.moveTo(l, y);
      c.lineTo(this.w - r, y);
      c.stroke();
      c.fillText(String(v), l - 5, y);
    }
    c.strokeStyle = '#b9bab3';
    c.strokeRect(l, t, this.w - l - r, this.h - t - b);
    c.textAlign = 'center';
    c.textBaseline = 'bottom';
    c.fillText(this.xlabel, l + (this.w - l - r) / 2, this.h - 2);
    c.save();
    c.translate(11, t + (this.h - t - b) / 2);
    c.rotate(-Math.PI / 2);
    c.textBaseline = 'middle';
    c.fillText(this.ylabel, 0, 0);
    c.restore();
    c.restore();
  }

  clip() {
    const { l, r, t, b } = this.pad;
    this.ctx.save();
    this.ctx.beginPath();
    this.ctx.rect(l, t, this.w - l - r, this.h - t - b);
    this.ctx.clip();
  }

  unclip() {
    this.ctx.restore();
  }

  line(xs, ys, { color = '#2a6fdb', width = 1.8, dash = null, from = 0, to = xs.length } = {}) {
    const c = this.ctx;
    c.save();
    c.strokeStyle = color;
    c.lineWidth = width;
    if (dash) c.setLineDash(dash);
    c.beginPath();
    let started = false;
    for (let i = from; i < to; i++) {
      if (ys[i] == null || Number.isNaN(ys[i])) {
        started = false;
        continue;
      }
      const X = this.px(xs[i]);
      const Y = this.py(ys[i]);
      if (!started) c.moveTo(X, Y);
      else c.lineTo(X, Y);
      started = true;
    }
    c.stroke();
    c.restore();
  }

  /** Polyline whose colour changes along its length: colourAt(x) gives each segment's colour. */
  gradientLine(xs, ys, colourAt, { width = 2.2, from = 0, to = xs.length, sub = 1 } = {}) {
    const c = this.ctx;
    c.save();
    c.lineWidth = width;
    c.lineCap = 'round';
    for (let i = Math.max(from, 0); i < to - 1; i++) {
      if (ys[i] == null || ys[i + 1] == null || Number.isNaN(ys[i]) || Number.isNaN(ys[i + 1])) continue;
      // split long segments so the colour follows time smoothly
      for (let j = 0; j < sub; j++) {
        const f0 = j / sub;
        const f1 = (j + 1) / sub;
        const xa = xs[i] + (xs[i + 1] - xs[i]) * f0;
        const xb = xs[i] + (xs[i + 1] - xs[i]) * f1;
        const ya = ys[i] + (ys[i + 1] - ys[i]) * f0;
        const yb = ys[i] + (ys[i + 1] - ys[i]) * f1;
        c.strokeStyle = colourAt((xa + xb) / 2);
        c.beginPath();
        c.moveTo(this.px(xa), this.py(ya));
        c.lineTo(this.px(xb), this.py(yb));
        c.stroke();
      }
    }
    c.restore();
  }

  /** Small horizontal colour bar with end labels, drawn at the top right of the plot area. */
  colourBar(colourAt, x0, x1, { label = '', width = 90, bottom = false } = {}) {
    const c = this.ctx;
    const right = this.w - this.pad.r - 8;
    const top = bottom ? this.h - this.pad.b - 40 : this.pad.t + 6;
    const left = right - width;
    c.save();
    for (let i = 0; i < width; i++) {
      c.fillStyle = colourAt(x0 + ((x1 - x0) * (i + 0.5)) / width);
      c.fillRect(left + i, top + 14, 1.2, 7);
    }
    c.strokeStyle = 'rgba(0,0,0,0.25)';
    c.strokeRect(left, top + 14, width, 7);
    c.fillStyle = '#6b7078';
    c.font = '10px system-ui, sans-serif';
    c.textBaseline = 'top';
    c.textAlign = 'left';
    c.fillText(`${x0} Ma`, left, top + 23);
    c.textAlign = 'right';
    c.fillText(`${x1} Ma`, right, top + 23);
    if (label) c.fillText(label, right, top);
    c.restore();
  }

  band(xs, lo, hi, { color = 'rgba(42,111,219,0.12)', from = 0, to = xs.length } = {}) {
    const c = this.ctx;
    if (to - from < 2) return;
    c.save();
    c.fillStyle = color;
    c.beginPath();
    for (let i = from; i < to; i++) c.lineTo(this.px(xs[i]), this.py(hi[i]));
    for (let i = to - 1; i >= from; i--) c.lineTo(this.px(xs[i]), this.py(lo[i]));
    c.closePath();
    c.fill();
    c.restore();
  }

  vline(x, color = '#d0582c') {
    const c = this.ctx;
    c.save();
    c.strokeStyle = color;
    c.lineWidth = 1.5;
    c.beginPath();
    c.moveTo(this.px(x), this.pad.t);
    c.lineTo(this.px(x), this.h - this.pad.b);
    c.stroke();
    c.restore();
  }

  text(str, x, y, { align = 'left', color = '#1d1f22', font = '12px system-ui, sans-serif' } = {}) {
    const c = this.ctx;
    c.save();
    c.fillStyle = color;
    c.font = font;
    c.textAlign = align;
    c.textBaseline = 'top';
    c.fillText(str, x, y);
    c.restore();
  }
}

/** Interactive t–T path editor. Nodes are {t, T}; endpoints keep their time. */
export class TTEditor {
  constructor(canvas, { onChange }) {
    this.canvas = canvas;
    this.onChange = onChange;
    this.editable = true;
    this.path = [];
    this.history = null; // {t[], T[]} for slider mode
    this.marker = null; // {t, T}
    this.axes = new Axes(canvas, { x0: 100, x1: 0, y0: 0, y1: 200, xlabel: 'Time (Ma)', ylabel: 'Temperature (°C)', invertY: true });
    this.drag = -1;
    canvas.addEventListener('pointerdown', (e) => this._down(e));
    canvas.addEventListener('pointermove', (e) => this._move(e));
    canvas.addEventListener('pointerup', () => this._up());
    canvas.addEventListener('pointerleave', () => this._up());
    canvas.addEventListener('dblclick', (e) => this._dbl(e));
  }

  setRange(startAge, tMax = 200) {
    this.axes.x0 = startAge;
    this.axes.y1 = tMax;
  }

  _pos(e) {
    const r = this.canvas.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  }

  _hit(p) {
    for (let i = 0; i < this.path.length; i++) {
      const dx = this.axes.px(this.path[i].t) - p.x;
      const dy = this.axes.py(this.path[i].T) - p.y;
      if (dx * dx + dy * dy < 81) return i;
    }
    return -1;
  }

  _clampNode(i, t, T) {
    const n = this.path.length;
    T = Math.max(0, Math.min(this.axes.y1, T));
    if (i === 0) t = this.axes.x0;
    else if (i === n - 1) t = 0;
    else {
      const eps = this.axes.x0 * 0.002;
      t = Math.min(this.path[i - 1].t - eps, Math.max(this.path[i + 1].t + eps, t));
    }
    return { t, T: Math.round(T * 10) / 10 };
  }

  _down(e) {
    if (!this.editable) return;
    const p = this._pos(e);
    let i = this._hit(p);
    if (i < 0) {
      const t = this.axes.ix(p.x);
      const T = this.axes.iy(p.y);
      if (t <= 0 || t >= this.axes.x0) return;
      i = this.path.findIndex((n) => n.t < t);
      this.path.splice(i, 0, { t, T });
      this.path[i] = this._clampNode(i, t, T);
      this.onChange(this.path);
    }
    this.drag = i;
    this.canvas.setPointerCapture(e.pointerId);
    this.draw();
  }

  _move(e) {
    if (this.drag < 0) return;
    const p = this._pos(e);
    this.path[this.drag] = this._clampNode(this.drag, this.axes.ix(p.x), this.axes.iy(p.y));
    this.draw();
    this.onChange(this.path, { dragging: true });
  }

  _up() {
    if (this.drag >= 0) {
      this.drag = -1;
      this.onChange(this.path);
    }
  }

  _dbl(e) {
    if (!this.editable) return;
    const i = this._hit(this._pos(e));
    if (i > 0 && i < this.path.length - 1) {
      this.path.splice(i, 1);
      this.onChange(this.path);
      this.draw();
    }
  }

  draw() {
    const a = this.axes;
    a.begin();
    a.drawFrame();
    a.clip();
    const c = a.ctx;
    // shade the partial annealing zone for orientation
    const paz = this.paz || { lo: 60, hi: 110, label: 'PAZ ~60–110 °C' };
    c.fillStyle = 'rgba(208,88,44,0.07)';
    c.fillRect(a.px(a.x0), a.py(paz.lo), a.px(0) - a.px(a.x0), a.py(paz.hi) - a.py(paz.lo));
    a.text(paz.label, a.px(a.x0) + 6, a.py(paz.lo) + 3, { color: 'rgba(208,88,44,0.6)', font: '11px system-ui' });
    const col = this.timeColour || (() => '#2a6fdb');
    if (this.history && this.history.t.length) {
      a.gradientLine(this.history.t, this.history.T, col, { width: 3 });
    }
    if (this.editable && this.path.length) {
      a.gradientLine(this.path.map((n) => n.t), this.path.map((n) => n.T), col, { width: 3, sub: 40 });
      for (const n of this.path) {
        c.beginPath();
        c.arc(a.px(n.t), a.py(n.T), 5, 0, 2 * Math.PI);
        c.fillStyle = col(n.t);
        c.fill();
        c.strokeStyle = '#1d1f22';
        c.lineWidth = 1.5;
        c.stroke();
      }
    }
    if (this.marker) {
      a.vline(this.marker.t, '#1d1f22');
      c.beginPath();
      c.arc(a.px(this.marker.t), a.py(this.marker.T), 4, 0, 2 * Math.PI);
      c.fillStyle = '#1d1f22';
      c.fill();
    }
    a.unclip();
    if (this.timeColour) a.colourBar(this.timeColour, a.x0, 0, { label: 'colour = time', bottom: true });
  }
}
