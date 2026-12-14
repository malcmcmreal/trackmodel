// trackmodel GUI: wires the physics simulation to the controls and plots.

import { Simulation } from '../physics/simulation.js';
import { DURANGO } from '../physics/constants.js';
import { kineticsFromDpar } from '../physics/annealing.js';
import { Axes, TTEditor } from './plots.js';
import { GrainView, ramp } from './view3d.js';

const $ = (id) => document.getElementById(id);
const MAX_TRACKS = 20000; // simulated tracks; above this each one stands for several
const STEPS_TARGET = 400; // time steps across the whole history

const state = {
  mode: 'path',
  startAge: 100,
  path: [
    { t: 100, T: 140 },
    { t: 70, T: 100 },
    { t: 40, T: 45 },
    { t: 25, T: 85 },
    { t: 0, T: 15 },
  ],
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
    width: num('width'),
    length: num('length'),
    uMean: Math.max(0, num('uMean')),
    uSd: Math.max(0, num('uSd')),
    seed: Math.max(1, Math.round(num('seed'))),
    etchant: $('etchant').value,
    dpar: num('dpar'),
    l0c: l0 ? parseFloat(l0) : null,
  };
}

function newSim() {
  const sim = new Simulation(params());
  const expected = sim.expectedFissions(state.startAge, 0);
  sim.options.trackScale = Math.max(1, Math.ceil(expected / MAX_TRACKS));
  return sim;
}

function showKinetics() {
  const p = params();
  const k = kineticsFromDpar(p.dpar, p.etchant);
  const l0c = p.l0c ?? k.l0c;
  $('kinetics').innerHTML =
    `Dpar on 5.5 M scale ${k.dpar55.toFixed(2)} µm<br>` +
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

function setupScrubber() {
  const n = state.series.length;
  $('scrub').max = Math.max(0, n - 1);
  $('scrub').value = Math.max(0, state.k);
}

function render() {
  const { sim, series, k } = state;
  view.setGrain(sim.grain);
  view.ageRange = [state.startAge, 0];
  view.colorBy = $('colorBy').value;
  view.showGhost = $('showGhost').checked;
  const snap = k >= 0 ? sim.snapshot(k) : null;
  view.setSnapshot(snap);
  view.draw();
  drawLegend();

  // t–T plot
  tt.setRange(state.startAge);
  tt.editable = state.mode === 'path';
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
    a.line(xs, ys, { color: '#b9c9ea', width: 1.5 });
  }
  const upto = k + 1;
  const first = ys.findIndex((y) => y != null);
  if (first >= 0 && first < upto) a.band(xs, lo, hi, { from: first, to: upto });
  a.line(xs, ys, { to: upto });
  if (k >= 0) a.vline(series[k].time);
  a.unclip();

  // Histogram
  const h = histAxes;
  h.begin();
  let st = null;
  if (snap) st = Simulation.confinedStats(snap, { binWidth: 0.5 });
  const ymax = st ? Math.max(0.1, ...st.hist) * 1.15 : 0.2;
  h.y1 = Math.ceil(ymax * 20) / 20;
  h.drawFrame();
  if (st && st.count) {
    const c = h.ctx;
    c.fillStyle = 'rgba(42,111,219,0.75)';
    st.hist.forEach((f, b) => {
      if (!f) return;
      const x0 = h.px(b * st.binWidth);
      const x1 = h.px((b + 1) * st.binWidth);
      c.fillRect(x0 + 0.5, h.py(f), x1 - x0 - 1, h.py(0) - h.py(f));
    });
    h.text(`MTL ${st.mtl.toFixed(2)} ± ${st.sd.toFixed(2)} µm`, h.pad.l + 8, h.pad.t + 6);
    h.text(`n = ${st.count} (length-weighted)`, h.pad.l + 8, h.pad.t + 22, { color: '#6b7078', font: '11px system-ui' });
  }

  renderReadouts();
}

function drawLegend() {
  const el = $('legend');
  const by = $('colorBy').value;
  const [lo, hi] = by === 'rc' ? ['0.55', '1.0'] : [`${state.startAge} Ma`, '0 Ma'];
  el.innerHTML = `<span>${lo}</span><canvas width="90" height="8"></canvas><span>${hi}</span>`;
  const c = el.querySelector('canvas').getContext('2d');
  for (let i = 0; i < 90; i++) {
    c.fillStyle = ramp(by === 'rc' ? i / 89 : 1 - i / 89);
    c.fillRect(i, 0, 1, 8);
  }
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
    `<div class="note">${scale > 1 ? `Each drawn track stands for ${scale} real tracks. ` : ''}Model age is the Ketcham (2000) pooled age the grain would give if sampled at this time; surface counts and slice ages come in step 4.</div>`,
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
for (const id of ['width', 'length', 'uMean', 'uSd', 'seed', 'dpar', 'l0c']) $(id).onchange = rebuild;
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
$('showGhost').onchange = render;
window.addEventListener('resize', () => render());
window.addEventListener('keydown', (e) => {
  if (e.code === 'Space' && e.target.tagName !== 'INPUT') {
    e.preventDefault();
    $('play').click();
  }
});

// expose for debugging in the console
window.trackmodel = state;

setMode('path');
