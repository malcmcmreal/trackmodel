// trackmodel GUI: wires the physics simulation to the controls and plots.

import { Simulation } from '../physics/simulation.js';
import { DURANGO } from '../physics/constants.js';
import { kineticsFromDpar } from '../physics/annealing.js';
import { MONAZITE } from '../physics/monazite.js';
import { ZIRCON, ZIRCON_MODELS } from '../physics/zircon.js';
import { Slice } from '../physics/slice.js';
import { makeRng } from '../physics/random.js';
import { Axes, TTEditor, fitCanvas } from './plots.js';
import { GrainView, ramp, timeRamp } from './view3d.js';

const $ = (id) => document.getElementById(id);
const MAX_TRACKS = 20000; // simulated tracks; above this each one stands for several
const STEPS_TARGET = 400; // time steps across the whole history

const DEFAULT_PATH = [
  { t: 100, T: 140 },
  { t: 70, T: 100 },
  { t: 40, T: 45 },
  { t: 25, T: 85 },
  { t: 0, T: 15 },
];
// Zircon anneals at far higher temperatures: a path through the ZPAZ
const ZIRCON_PATH = [
  { t: 100, T: 420 },
  { t: 70, T: 300 },
  { t: 40, T: 180 },
  { t: 25, T: 260 },
  { t: 0, T: 15 },
];
const TMAX = { apatite: 200, monazite: 200, zircon: 500 };

/** Colour for an age in Ma, shared by the t–T path, MTL curve, histogram and age-coloured tracks. */
const timeColour = (t) => timeRamp(t / state.startAge);

const state = {
  mode: 'path',
  startAge: 100,
  path: DEFAULT_PATH.map((n) => ({ ...n })),
  sim: null,
  series: [], // statsAt(k) per step
  k: -1, // displayed step
  playing: false,
  dirty: false,
};

// ---------------------------------------------------------------------------
// Parameters

function params() {
  const num = (id) => parseFloat($(id).value);
  const l0 = $('l0c').value.trim();
  return {
    mineral: $('mineral').value,
    monaziteModel: $('monaziteModel').value,
    monaziteDensity: $('monaziteDensity').value,
    zirconModel: $('zirconModel').value,
    width: num('width'),
    length: num('length'),
    uMean: Math.max(0, num('uMean')),
    uSd: Math.max(0, num('uSd')),
    uZoning: $('uZoning').value,
    uRim: Math.max(0, num('uRim') || 0),
    uZoneWidth: Math.max(0.5, num('uZoneWidth') || 10),
    uZoneShape: $('uZoneShape').value,
    seed: Math.max(1, Math.round(num('seed'))),
    etchant: $('etchant').value,
    dpar: num('dpar'),
    l0c: l0 ? parseFloat(l0) : null,
    kinetics: $('kinetics-src').value,
    minLength: Math.max(0, num('minLength') || 0),
    collapseLength: Math.max(0, num('collapseLength') || 0),
    segmentHighAngle: $('segment').checked,
    lengthModel: $('lengthModel').value,
  };
}

function showZoning() {
  const z = $('uZoning').value;
  const zoned = z !== 'none';
  $('zoneControls').hidden = !zoned;
  $('zoneHelp').hidden = !zoned;
  $('uMeanLabel').textContent = zoned ? (z === 'oscillatory' ? 'U, inner bands (ppm)' : 'U core (ppm)') : 'U mean (ppm)';
  $('uRimLabel').textContent = z === 'oscillatory' ? 'U, outer bands (ppm)' : 'U rim (ppm)';
  $('zoneWidthRow').hidden = z === 'linear';
  $('zoneWidthLabel').textContent = z === 'oscillatory' ? 'Band thickness (µm)' : 'Rim thickness (µm)';
}

function newSim() {
  const sim = new Simulation(params());
  const expected = sim.expectedFissions(state.startAge, 0);
  sim.options.trackScale = Math.max(1, Math.ceil(expected / MAX_TRACKS));
  return sim;
}

function showKinetics() {
  const p = params();
  if (p.mineral === 'monazite') {
    const src = p.monaziteModel === 'jones2021' ? 'Jones et al. (2021) lab fit' : 'KTB borehole refit (Nakajima et al. 2026)';
    $('kinetics').innerHTML = `${src}<br>l₀ ${(p.l0c ?? MONAZITE.l0).toFixed(2)} µm${p.l0c ? ' (your value)' : ' (Jones et al. 2021)'}<br>Total annealing at r = 0.5`;
    return;
  }
  if (p.mineral === 'zircon') {
    $('kinetics').innerHTML = `${ZIRCON_MODELS[p.zirconModel].name}<br>l₀ ${(p.l0c ?? ZIRCON.l0).toFixed(2)} µm${p.l0c ? ' (your value)' : ''}<br>Total annealing at r = 0.2`;
    return;
  }
  const k = kineticsFromDpar(p.dpar, p.etchant);
  if (p.kinetics === 'durango') {
    k.rmr0 = DURANGO.rmr0;
    k.kappa = DURANGO.kappa;
  }
  const l0c = p.l0c ?? k.l0c;
  $('kinetics').innerHTML =
    `Dpar on 5.5 M scale ${k.dpar55.toFixed(2)} µm${p.kinetics === 'durango' ? ' (sets l₀ only)' : ''}<br>` +
    `rmr₀ ${k.rmr0.toFixed(3)}, κ ${k.kappa.toFixed(3)}<br>` +
    `l₀,c ${l0c.toFixed(2)} µm${p.l0c ? ' (your value)' : ' (Carlson et al. 1999)'}`;
}

// ---------------------------------------------------------------------------
// Simulation runs

function stepSize() {
  return state.startAge / STEPS_TARGET;
}

function runPathMode() {
  const sim = newSim();
  sim.runPath(state.path, { maxDt: stepSize(), maxDT: 2 });
  state.sim = sim;
  state.series = sim.steps.map((_, k) => sim.statsAt(k));
  state.k = state.series.length - 1;
  setupScrubber();
  render();
}

function resetSliderMode() {
  state.sim = newSim();
  state.series = [];
  state.k = -1;
  setupScrubber();
  render();
}

/** Slider mode: rebuild the simulation up to step k (used after scrubbing back). */
function truncateTo(k) {
  const old = state.sim;
  const sim = newSim();
  for (let j = 0; j <= k; j++) {
    const s = old.steps[j];
    sim.advance(s.tStart, s.dt, s.T);
  }
  state.sim = sim;
  state.series = state.series.slice(0, k + 1);
}

function sliderAdvance(myr) {
  const sim = state.sim;
  if (state.k < sim.steps.length - 1) truncateTo(state.k);
  const T = parseFloat($('temp').value);
  const dtNom = stepSize();
  let remaining = myr;
  while (remaining > 1e-12) {
    const t0 = sim.time ?? state.startAge;
    if (t0 <= 1e-9) {
      stop();
      break;
    }
    const dt = Math.min(dtNom, remaining, t0);
    sim.advance(t0, dt, T);
    state.series.push(sim.statsAt());
    remaining -= dt;
  }
  state.k = state.series.length - 1;
  setupScrubber();
}

// ---------------------------------------------------------------------------
// Rendering

const view = new GrainView($('view3d'));
const tt = new TTEditor($('tt'), { onChange: onPathChange });
const mtlAxes = new Axes($('mtl'), { x0: 100, x1: 0, y0: 6, y1: 17, xlabel: 'Time (Ma)', ylabel: 'MTL (µm)' });
const histAxes = new Axes($('hist'), { x0: 0, x1: 20, y0: 0, y1: 0.2, xlabel: 'Confined length (µm)', ylabel: 'Fraction' });
const semiAxes = new Axes($('semi'), { x0: 0, x1: 18, y0: 0, y1: 0.2, xlabel: 'Semi-track length (µm)', ylabel: 'Fraction' });

// ---------------------------------------------------------------------------
// Slice

function sliceExtent(grain, angle) {
  const a = (angle * Math.PI) / 180;
  return grain.circumradius * Math.abs(Math.cos(a)) + (grain.length / 2) * Math.abs(Math.sin(a));
}

function currentSlice() {
  if (!$('showSlice').checked) return null;
  const angle = parseFloat($('sliceAngle').value);
  const ext = sliceExtent(state.sim.grain, angle);
  const slider = $('sliceOffset');
  slider.min = (-ext).toFixed(1);
  slider.max = ext.toFixed(1);
  const offset = Math.max(-ext, Math.min(ext, parseFloat(slider.value)));
  $('angleOut').textContent = `${angle}°${angle === 0 ? ' (prism face)' : angle === 90 ? ' (basal)' : ''}`;
  $('offsetOut').textContent = `${offset.toFixed(1)} µm`;
  return new Slice(state.sim.grain, { angle, offset, margin: Math.max(0, parseFloat($('sliceMargin').value) || 0) });
}

function drawSurface(slice, res) {
  const { ctx, w, h } = fitCanvas($('surface'));
  ctx.clearRect(0, 0, w, h);
  if (!slice || slice.outline.length < 3) {
    ctx.fillStyle = '#6b7078';
    ctx.font = '12px system-ui, sans-serif';
    ctx.fillText(slice ? 'The plane does not cut the grain.' : 'Slice hidden.', 12, 24);
    return;
  }
  const out = slice.outline.map((p) => slice.to2D(p));
  const xs = out.map((p) => p[0]);
  const ys = out.map((p) => p[1]);
  const [x0, x1, y0, y1] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
  const pad = 14;
  const sc = Math.min((w - 2 * pad) / (x1 - x0 || 1), (h - 2 * pad - 28) / (y1 - y0 || 1));
  const cx = w / 2 - (sc * (x0 + x1)) / 2;
  const cy = h / 2 + (sc * (y0 + y1)) / 2;
  const X = (p) => [cx + sc * p[0], cy - sc * p[1]];
  const poly = (pts, opts) => {
    ctx.beginPath();
    pts.forEach((p, i) => {
      const q = X(p);
      if (i) ctx.lineTo(q[0], q[1]);
      else ctx.moveTo(q[0], q[1]);
    });
    ctx.closePath();
    Object.assign(ctx, opts);
  };
  poly(out, { fillStyle: '#fbf7f2', strokeStyle: '#9aa0a6', lineWidth: 1 });
  ctx.fill();
  if ($('showUMap').checked) drawUMap(ctx, slice, X, sc, [x0, x1, y0, y1], () => poly(out, {}));
  poly(out, { strokeStyle: '#9aa0a6', lineWidth: 1 });
  ctx.stroke();
  const inner = slice.countPolygon.map((p) => slice.to2D(p));
  if (inner.length >= 3) {
    poly(inner, { strokeStyle: 'rgba(208,88,44,0.7)', lineWidth: 1 });
    ctx.setLineDash([4, 3]);
    ctx.stroke();
    ctx.setLineDash([]);
  }
  let note = '';
  if (res) note = drawSemis(ctx, X, res, inner, slice);
  // scale bar
  const bar = [10, 20, 50, 100].find((b) => b * sc > 40) || 100;
  ctx.fillStyle = '#1d1f22';
  ctx.fillRect(w - pad - bar * sc, h - 8, bar * sc, 2);
  ctx.font = '11px system-ui, sans-serif';
  ctx.textAlign = 'right';
  ctx.fillText(`${bar} µm`, w - pad, h - 12);
  ctx.textAlign = 'left';
  ctx.fillStyle = '#6b7078';
  ctx.fillText(`dots: surface intersections · dashed: counting area${$('showUMap').checked ? ' · shading: U' : ''}`, pad, 12);
  if (note) ctx.fillText(note, pad, 26);
}

const MAX_DRAWN_SEMIS = 60000;

function pointInPolygon([x, y], poly) {
  let inside = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [xi, yi] = poly[i];
    const [xj, yj] = poly[j];
    if (yi > y !== yj > y && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) inside = !inside;
  }
  return inside;
}

/**
 * Draw semi-tracks at the true surface density. When each simulated track
 * stands for `scale` real tracks, every simulated semi-track inside the
 * counting area is drawn together with scale − 1 stand-ins: each borrows the
 * shape of a randomly chosen simulated semi-track and sits within about one
 * track spacing of the original, so U zoning patterns are kept.
 */
function drawSemis(ctx, X, res, inner, slice) {
  const by = $('colorBy').value;
  const rcMin = state.sim.mineral.rcMin;
  const colour = (s) => ramp(by === 'rc' ? (s.rc - rcMin) / (1 - rcMin) : by === 'len' ? s.length / 17 : s.birth / state.startAge);
  const scale = state.sim.options.trackScale;
  // draw every semi on the whole surface; the dashed counting area is only for the stats
  const inArea = res.semis;
  const outline = slice.outline.map((p) => slice.to2D(p));
  const wanted = inArea.length * scale;
  void inner;
  const keep = Math.min(1, MAX_DRAWN_SEMIS / Math.max(1, wanted));
  const rng = makeRng(12345);
  const nb = 16;
  const bins = Array.from({ length: nb }, () => []);
  const binOf = (s) => {
    const v = by === 'rc' ? (s.rc - rcMin) / (1 - rcMin) : by === 'len' ? s.length / 17 : s.birth / state.startAge;
    return Math.max(0, Math.min(nb - 1, Math.floor(v * nb)));
  };
  let drawn = 0;
  const add = (p, shape) => {
    const e = [p[0] + shape.e[0] - shape.p[0], p[1] + shape.e[1] - shape.p[1]];
    bins[binOf(shape)].push(p, e);
    drawn++;
  };
  // the simulated semis themselves
  for (const s of inArea) if (keep >= 1 || rng() <= keep) add(s.p, s);
  // stand-ins for the other (scale - 1) real tracks each simulated one represents:
  // placed afresh over the counting area with probability ∝ local U on the slice
  // (not next to their parent, which would copy the parent's clustering), and
  // given the shape of a random simulated semi
  const extra = Math.round(inArea.length * (scale - 1) * keep);
  if (extra > 0 && inArea.length && outline.length >= 3) {
    const field = state.sim.uField;
    const o = slice.n.map((x) => x * slice.d);
    const uAt = (q) => field.ppmAt([0, 1, 2].map((i) => o[i] + q[0] * slice.u[i] + q[1] * slice.v[i]));
    const xs = outline.map((q) => q[0]);
    const ys = outline.map((q) => q[1]);
    const [ax, bx, ay, by2] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
    const hi = field.maxPpm || 1;
    let placed = 0;
    for (let tries = 0; placed < extra && tries < extra * 200; tries++) {
      const p = [ax + rng() * (bx - ax), ay + rng() * (by2 - ay)];
      if (!pointInPolygon(p, outline)) continue;
      if (rng() * hi > uAt(p)) continue;
      add(p, inArea[Math.floor(rng() * inArea.length)]);
      placed++;
    }
  }
  const dense = drawn > 5000;
  // stand-ins borrow shapes, so clip to the grain section
  ctx.save();
  ctx.beginPath();
  outline.forEach((q, i) => { const r = X(q); if (i) ctx.lineTo(r[0], r[1]); else ctx.moveTo(r[0], r[1]); });
  ctx.closePath();
  ctx.clip();
  ctx.lineWidth = dense ? 0.7 : 1.3;
  bins.forEach((list, b) => {
    if (!list.length) return;
    ctx.strokeStyle = by === 'age' ? timeRamp((b + 0.5) / nb) : ramp((b + 0.5) / nb);
    ctx.beginPath();
    for (let i = 0; i < list.length; i += 2) {
      const a = X(list[i]);
      const c = X(list[i + 1]);
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(c[0], c[1]);
    }
    ctx.stroke();
  });
  if (!dense) {
    ctx.fillStyle = '#1d1f22';
    for (const list of bins) for (let i = 0; i < list.length; i += 2) {
      const a = X(list[i]);
      ctx.fillRect(a[0] - 1, a[1] - 1, 2, 2);
    }
  }
  ctx.restore();
  void colour;
  if (scale <= 1) return '';
  const shown = keep < 1 ? ` (${Math.round(keep * 100)}% drawn)` : '';
  return `true density: ${Math.round(wanted).toLocaleString()} semi-tracks${shown}`;
}

/** Shade the polished surface by U concentration (light grey = low, dark = high). */
function drawUMap(ctx, slice, X, sc, [x0, x1, y0, y1], clipPath) {
  const field = state.sim.uField;
  const hi = field.maxPpm;
  if (!(hi > 0)) return;
  const cell = Math.max(Math.max(x1 - x0, y1 - y0) / 160, field.zoning === 'none' ? field.voxel / 2 : Math.min(field.voxel, field.width) / 4);
  const o = slice.n.map((x) => x * slice.d);
  ctx.save();
  clipPath();
  ctx.clip();
  for (let a = x0; a < x1; a += cell)
    for (let b = y0; b < y1; b += cell) {
      const p = [0, 1, 2].map((q) => o[q] + (a + cell / 2) * slice.u[q] + (b + cell / 2) * slice.v[q]);
      const f = field.ppmAt(p) / hi;
      ctx.fillStyle = `rgba(214,170,60,${(0.08 + 0.5 * f).toFixed(3)})`;
      const [px, py] = X([a, b + cell]);
      ctx.fillRect(px, py, cell * sc + 0.6, cell * sc + 0.6);
    }
  ctx.restore();
}

function drawSemiHist(res) {
  const a = semiAxes;
  a.begin();
  const bw = 0.5;
  const nb = Math.ceil(a.x1 / bw);
  const hist = new Array(nb).fill(0);
  const proj = new Array(nb).fill(0);
  let n = 0;
  if (res) {
    for (const s of res.semis) {
      if (!s.inArea) continue;
      hist[Math.min(nb - 1, Math.floor(s.length / bw))]++;
      proj[Math.min(nb - 1, Math.floor(s.projected / bw))]++;
      n++;
    }
  }
  if (n) for (let b = 0; b < nb; b++) {
    hist[b] /= n;
    proj[b] /= n;
  }
  a.y1 = Math.ceil(Math.max(0.1, ...hist, ...proj) * 1.15 * 20) / 20;
  a.drawFrame();
  if (!n) return;
  const c = a.ctx;
  c.fillStyle = 'rgba(208,88,44,0.7)';
  hist.forEach((f, b) => {
    if (!f) return;
    const x0 = a.px(b * bw);
    const x1 = a.px((b + 1) * bw);
    c.fillRect(x0 + 0.5, a.py(f), x1 - x0 - 1, a.py(0) - a.py(f));
  });
  const xs = proj.map((_, b) => (b + 0.5) * bw);
  a.line(xs, proj, { color: '#1d1f22', width: 1.3 });
  a.text(`mean ${res.meanSemiLength.toFixed(2)} µm (bars, true 3D length)`, a.pad.l + 8, a.pad.t + 6);
  a.text(`mean ${res.meanProjectedLength.toFixed(2)} µm (line, projected on surface)`, a.pad.l + 8, a.pad.t + 22, { color: '#6b7078', font: '11px system-ui' });
}

function setupScrubber() {
  const n = state.series.length;
  $('scrub').max = Math.max(0, n - 1);
  $('scrub').value = Math.max(0, state.k);
}

function render() {
  const { sim, series, k } = state;
  view.setGrain(sim.grain);
  view.ageRange = [state.startAge, 0];
  view.rcMin = sim.mineral.rcMin;
  const mid = sim.mineral.id;
  tt.paz = mid === 'monazite'
    ? { lo: 0, hi: 143, label: 'MPAZ (10 Myr) from below 0 to ~143 °C' }
    : mid === 'zircon'
      ? { lo: 150, hi: 350, label: 'ZPAZ (10 Myr, zero damage) ~150–350 °C' }
      : { lo: 60, hi: 110, label: 'PAZ ~60–110 °C' };
  mtlAxes.y0 = mid === 'apatite' ? 6 : 3;
  mtlAxes.y1 = mid === 'apatite' ? 17 : 12;
  view.colorBy = $('colorBy').value;
  view.showGhost = $('showGhost').checked;
  const snap = k >= 0 ? sim.snapshot(k) : null;
  view.setSnapshot(snap);
  const slice = currentSlice();
  const sliceRes = slice && snap && slice.outline.length >= 3 ? slice.analyse(sim, snap) : null;
  state.sliceRes = sliceRes;
  view.setSlice(slice);
  drawSurface(slice, sliceRes);
  drawSemiHist(sliceRes);
  view.draw();
  drawLegend();

  // t–T plot
  tt.setRange(state.startAge, TMAX[sim.mineral.id] ?? 200);
  tt.editable = state.mode === 'path';
  tt.timeColour = timeColour;
  tt.path = state.path;
  if (state.mode === 'slider') {
    const t = [state.startAge];
    const T = [series.length ? series[0].T : parseFloat($('temp').value)];
    for (const s of series) {
      t.push(s.time);
      T.push(s.T);
    }
    tt.history = { t, T };
    const cur = k >= 0 ? series[k] : null;
    tt.marker = cur ? { t: cur.time, T: cur.T } : { t: state.startAge, T: parseFloat($('temp').value) };
  } else {
    tt.history = null;
    tt.marker = k >= 0 ? { t: series[k].time, T: series[k].T } : null;
  }
  tt.draw();

  // MTL through time
  mtlAxes.x0 = state.startAge;
  const a = mtlAxes;
  a.begin();
  a.drawFrame();
  a.clip();
  const xs = series.map((s) => s.time);
  const ys = series.map((s) => (s.confined >= 5 ? s.mtl : null));
  const lo = series.map((s) => Math.max(mtlAxes.y0, s.mtl - s.sd));
  const hi = series.map((s) => Math.min(mtlAxes.y1, s.mtl + s.sd));
  if (state.mode === 'path') {
    a.line(xs, ys, { color: '#d6d7d2', width: 1.5 });
  }
  const upto = k + 1;
  const first = ys.findIndex((y) => y != null);
  if (first >= 0 && first < upto) a.band(xs, lo, hi, { from: first, to: upto, color: 'rgba(29,31,34,0.07)' });
  a.gradientLine(xs, ys, timeColour, { to: upto, width: 2.6 });
  if (k >= 0) a.vline(series[k].time, '#1d1f22');
  a.unclip();
  a.colourBar(timeColour, state.startAge, 0, { label: 'colour = time' });

  // Histogram
  state.histStats = snap ? Simulation.confinedStats(snap, { binWidth: 0.5 }) : null;
  drawHist();

  renderReadouts();
}

function drawHist() {
  const h = histAxes;
  const st = state.histStats;
  h.begin();
  const ymax = st ? Math.max(0.1, ...st.hist) * 1.15 : 0.2;
  h.y1 = Math.ceil(ymax * 20) / 20;
  h.drawFrame();
  if (!st || !st.count) return;
  const c = h.ctx;
  // each bar coloured by the mean age at which its tracks formed
  st.hist.forEach((f, b) => {
    if (!f) return;
    const x0 = h.px(b * st.binWidth);
    const x1 = h.px((b + 1) * st.binWidth);
    c.fillStyle = timeColour(st.birth[b]);
    c.fillRect(x0 + 0.5, h.py(f), x1 - x0 - 1, h.py(0) - h.py(f));
    if (b === state.histHover) {
      c.strokeStyle = '#1d1f22';
      c.lineWidth = 1.5;
      c.strokeRect(x0 + 0.5, h.py(f), x1 - x0 - 1, h.py(0) - h.py(f));
    }
  });
  h.colourBar(timeColour, state.startAge, 0, { label: 'bar colour = mean formation age' });
  h.text(`MTL ${st.mtl.toFixed(2)} ± ${st.sd.toFixed(2)} µm`, h.pad.l + 8, h.pad.t + 6);
  h.text(`n = ${st.count} (${state.sim.mineral.populationLength ? 'density-weighted, Ketcham' : 'length-weighted, geometric'})`, h.pad.l + 8, h.pad.t + 22, { color: '#6b7078', font: '11px system-ui' });
  const b = state.histHover;
  if (b != null && st.hist[b] > 0) {
    const lo = b * st.binWidth;
    h.text(`${lo.toFixed(1)}–${(lo + st.binWidth).toFixed(1)} µm: ${(st.hist[b] * 100).toFixed(1)}%, formed on average at ${st.birth[b].toFixed(1)} Ma`,
      h.pad.l + 8, h.pad.t + 38, { font: '11px system-ui' });
  }
}

$('hist').addEventListener('pointermove', (e) => {
  const r = $('hist').getBoundingClientRect();
  const st = state.histStats;
  const x = histAxes.ix(e.clientX - r.left);
  const b = st && x >= 0 ? Math.floor(x / st.binWidth) : null;
  const next = b != null && b < st.hist.length && st.hist[b] > 0 ? b : null;
  if (next !== state.histHover) {
    state.histHover = next;
    drawHist();
  }
});
$('hist').addEventListener('pointerleave', () => {
  state.histHover = null;
  drawHist();
});

function drawLegend() {
  const el = $('legend');
  const by = $('colorBy').value;
  const [lo, hi] = by === 'rc' ? [String(state.sim.mineral.rcMin), '1.0'] : by === 'len' ? ['0 µm', '17 µm'] : [`${state.startAge} Ma`, '0 Ma'];
  el.innerHTML = `<span>${lo}</span><canvas width="90" height="8"></canvas><span>${hi}</span>`;
  const c = el.querySelector('canvas').getContext('2d');
  for (let i = 0; i < 90; i++) {
    c.fillStyle = by === 'age' ? timeRamp(1 - i / 89) : ramp(i / 89);
    c.fillRect(i, 0, 1, 8);
  }
}

function sliceRows(row, scale) {
  const r = state.sliceRes;
  const out = ['<span class="h">Polished slice</span>'];
  if (!r) return [...out, row('Slice', '—')];
  out.push(
    row('Semi-tracks counted', Math.round(r.countedReal).toLocaleString()),
    row('Counting area', `${(r.area / 1e4).toFixed(2)} × 10⁴ µm²`),
    row('Track density', `${(r.densityPerCm2 / 1e6).toFixed(3)} × 10⁶ cm⁻²`),
    row('U on slice', `${r.uPpm.toFixed(1)} ppm`),
    row('Slice age', r.counted ? `${r.age.toFixed(1)} ± ${(r.ageErr).toFixed(1)} Ma` : '—'),
    row('Mean semi-track', r.counted ? `${r.meanSemiLength.toFixed(2)} µm` : '—'),
  );
  return out;
}

function renderReadouts() {
  const { sim, series, k } = state;
  const s = k >= 0 ? series[k] : null;
  const scale = sim.options.trackScale;
  const row = (key, v) => `<span class="k">${key}</span><span class="v">${v}</span>`;
  const fmt = (n) => Math.round(n * scale).toLocaleString();
  $('readouts').innerHTML = [
    row('Time', s ? `${s.time.toFixed(1)} Ma` : `${state.startAge.toFixed(1)} Ma`),
    row('Temperature', s ? `${s.T.toFixed(1)} °C` : '—'),
    row('Tracks formed', s ? fmt(s.tracks) : '0'),
    row('Etchable tracks', s ? fmt(s.etchable) : '0'),
    row('Confined MTL', s && s.confined >= 3 ? `${s.mtl.toFixed(2)} ± ${s.sd.toFixed(2)} µm` : '—'),
    row('Model age (pooled)', s ? `${s.age.toFixed(1)} Ma` : '—'),
    row('Grain U (mean)', `${sim.uField.meanPpm.toFixed(1)} ppm`),
    ...sliceRows(row, scale),
    `<div class="note">${scale > 1 ? `Each drawn track stands for ${scale} real tracks. ` : ''}Pooled model age: Ketcham (2000) age the grain would give if sampled at this time. Slice age: from the semi-track density and the U measured on the slice, with Poisson counting error only.</div>`,
  ].join('');
  $('timeOut').textContent = s
    ? `${s.time.toFixed(1)} Ma · ${s.T.toFixed(0)} °C`
    : `${state.startAge} Ma`;
}

// ---------------------------------------------------------------------------
// Playback

let lastFrame = 0;
function frame(ts) {
  if (!state.playing) return;
  const dtSec = lastFrame ? Math.min(0.1, (ts - lastFrame) / 1000) : 0;
  lastFrame = ts;
  if (state.mode === 'path') {
    // play through at about 8 s for the whole history
    const stepsPerSec = state.series.length / 8;
    state.kf = (state.kf ?? state.k) + stepsPerSec * dtSec;
    state.k = Math.min(state.series.length - 1, Math.floor(state.kf));
    if (state.k >= state.series.length - 1) stop();
    $('scrub').value = state.k;
  } else {
    sliderAdvance(parseFloat($('speed').value) * dtSec);
  }
  render();
  if (state.playing) requestAnimationFrame(frame);
}

function play() {
  if (state.mode === 'path' && state.k >= state.series.length - 1) state.k = 0;
  if (state.mode === 'slider' && state.sim.time !== null && state.sim.time <= 1e-9 && state.k >= state.series.length - 1) return;
  state.kf = state.k;
  state.playing = true;
  lastFrame = 0;
  $('play').textContent = '❚❚';
  requestAnimationFrame(frame);
}

function stop() {
  state.playing = false;
  $('play').textContent = '▶';
}

// ---------------------------------------------------------------------------
// Events

let pathTimer = null;
function onPathChange(path, { dragging = false } = {}) {
  state.path = path.map((n) => ({ ...n }));
  clearTimeout(pathTimer);
  pathTimer = setTimeout(() => {
    stop();
    runPathMode();
  }, dragging ? 120 : 0);
}

function rebuild() {
  stop();
  showKinetics();
  if (state.mode === 'path') runPathMode();
  else resetSliderMode();
}

function setMode(mode) {
  state.mode = mode;
  $('mode-path').classList.toggle('on', mode === 'path');
  $('mode-slider').classList.toggle('on', mode === 'slider');
  $('slider-box').hidden = mode !== 'slider';
  $('path-help').hidden = mode !== 'path';
  rebuild();
}

$('mode-path').onclick = () => setMode('path');
$('mode-slider').onclick = () => setMode('slider');
$('play').onclick = () => (state.playing ? stop() : play());
$('reset').onclick = () => {
  stop();
  if (state.mode === 'slider') resetSliderMode();
  else {
    state.k = 0;
    setupScrubber();
    render();
  }
};
$('scrub').oninput = () => {
  stop();
  state.k = parseInt($('scrub').value, 10);
  render();
};
$('temp').oninput = () => {
  $('tempOut').textContent = `${$('temp').value} °C`;
  if (!state.playing) render();
};
$('startAge').onchange = () => {
  const a = Math.max(1, parseFloat($('startAge').value) || 100);
  const old = state.startAge;
  state.startAge = a;
  // rescale the drawn path to the new start age
  state.path = state.path.map((n) => ({ t: (n.t / old) * a, T: n.T }));
  rebuild();
};
for (const id of ['uZoning', 'uRim', 'uZoneWidth', 'uZoneShape']) $(id).onchange = () => {
  showZoning();
  rebuild();
};
for (const id of ['width', 'length', 'uMean', 'uSd', 'seed', 'dpar', 'l0c', 'kinetics-src', 'minLength', 'collapseLength', 'segment', 'lengthModel']) $(id).onchange = rebuild;
let prevEtchant = $('etchant').value;
$('etchant').onchange = () => {
  // If Dpar is still the Durango value, keep it Durango on the new scale
  const wasDurango = Math.abs(parseFloat($('dpar').value) - DURANGO.dpar[prevEtchant]) < 0.006;
  prevEtchant = $('etchant').value;
  if (wasDurango) $('dpar').value = DURANGO.dpar[prevEtchant].toFixed(2);
  rebuild();
};
$('durango').onclick = () => {
  $('dpar').value = DURANGO.dpar[$('etchant').value].toFixed(2);
  $('l0c').value = '';
  rebuild();
};
$('colorBy').onchange = render;
$('monaziteDensity').onchange = rebuild;
$('monaziteModel').onchange = rebuild;
$('zirconModel').onchange = rebuild;
$('mineral').onchange = () => {
  const m = $('mineral').value;
  const mz = m === 'monazite';
  const zr = m === 'zircon';
  // switch to a path in the right temperature range when entering or leaving zircon
  const wasZircon = state.sim?.mineral.id === 'zircon';
  if (zr !== wasZircon) {
    const base = zr ? ZIRCON_PATH : DEFAULT_PATH;
    state.path = base.map((n) => ({ t: (n.t / 100) * state.startAge, T: n.T }));
  }
  $('temp').max = TMAX[m];
  if (parseFloat($('temp').value) > TMAX[m]) $('temp').value = TMAX[m];
  $('tempOut').textContent = `${$('temp').value} °C`;
  $('monazite-only').hidden = !mz;
  $('zircon-only').hidden = !zr;
  $('apatite-only').hidden = m !== 'apatite';
  $('apatite-only-2').hidden = m !== 'apatite';
  $('l0label').textContent = m === 'apatite' ? 'l₀,c override (µm)' : 'l₀ override (µm)';
  $('l0c').placeholder = mz ? '10.60 (Jones et al.)' : zr ? '11.17' : 'from Dpar';
  $('l0c').value = '';
  const set = (id, v) => ($(id).value = v);
  if (mz) {
    set('uMean', 2000); set('uRim', 8000); set('uSd', 300); set('width', 80); set('length', 120);
  } else if (zr) {
    set('uMean', 300); set('uRim', 1000); set('uSd', 50); set('width', 80); set('length', 160);
  } else {
    set('uMean', 20); set('uRim', 80); set('uSd', 4); set('width', 100); set('length', 200);
  }
  $('subtitle').textContent = mz
    ? 'Fission track formation and annealing in a single monazite grain · Jones et al. (2021)'
    : zr
      ? 'Fission track formation and annealing in a single zircon grain · Yamada et al. (2007), Guenthner et al. (2013)'
      : 'Fission track formation and annealing in a single apatite grain · Ketcham et al. (2007)';
  rebuild();
};
for (const id of ['showSlice', 'sliceAngle', 'sliceOffset', 'sliceMargin']) $(id).oninput = () => !state.playing && render();
$('showGhost').onchange = render;
$('showUMap').onchange = render;
window.addEventListener('resize', () => render());
window.addEventListener('keydown', (e) => {
  if (e.code === 'Space' && e.target.tagName !== 'INPUT') {
    e.preventDefault();
    $('play').click();
  }
});

// expose for debugging in the console
window.trackmodel = state;

showZoning();
setMode('path');
