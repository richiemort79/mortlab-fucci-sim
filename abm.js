'use strict';

/* =====================================================================
   Fucci fibroblast ABM — off-lattice, multistage cell cycle
   Units: space in µm, time in hours.
   Phases: 0 = G1, 1 = G1/S transition, 2 = S, 3 = G2/M  (4 = divide)
   ===================================================================== */

const W = 1000, H = 1000;   // domain (µm): square field of view
const DT = 0.05;            // time step (h)
const MAXC = 12000;         // hard cap on cell count (cells are held in G1 as it is approached)
const CI_RANGE = 2.2;       // contact radius for neighbour counting (centre distance, in cell radii; touching = 2)
const SENSE = 3;            // radius (in cell radii) over which a cell senses local confluence
const RECORD_EVERY = 0.25;  // h between time-series samples
const NPH = 4;
const PHASE_NAMES = ['G1', 'G1/S', 'S', 'G2/M'];
const PHASE_CSS = ['#ff4a3d', '#ffb43f', '#3dd96a', '#4aa8ff'];   // chart colours (reporter-independent)

/* ---------------- Fucci reporters ----------------
   Each reporter maps (phase p, progress f ∈ [0,1] within the phase, G0 flag)
   to intensities [ch0, ch1, ch2] of its fluorescent channels, drawn additively. */
const RGB = {
  red:   [255, 45, 35],     // mCherry / mKO2
  green: [45, 255, 70],     // mVenus / mAG
  cer:   [70, 140, 255],    // Cerulean
  cerQ:  [60, 215, 255],    // Cerulean for Qucci p27K⁻: greener, so that with full red it adds up to white (G0)
  white: [235, 235, 235],   // legend swatch for Qucci G0 (red + Cerulean)
};
const css = c => `rgb(${c.join(',')})`;

// Reporter kinetics follow Sakaue-Sawano et al. 2017 (Mol Cell) and Sudderick et al. 2026 (PLoS Biol, FuChi).
// Reporter functions take (p, f, g0, m, sc): phase (0 G1, 1 G1/S, 2 S, 3 G2/M), progress through the phase,
// arrested in G0, in mitosis (last quarter of G2/M), and position through the whole cycle (0–1).

// Probe kinetics: each Fucci probe follows dI/dt = 1 − k_deg · I, with a degradation rate set by the E3 ligase
// active in each cell cycle segment [G1, G1/S, S, G2, early M, late M] (1/h). The periodic solution over one
// average cycle (normalised to a peak of 1) gives smooth, saturating build-ups and exponential decays.
const PROBE_KDEG = {
  saCdt1: [0.12, 0.5, 1.6, 2.5, 2.5, 2.5],      // hCdt1(30/120): stable in G1, SCF-Skp2 from G1/S (slow tail into S)
  caCdt1: [0.5, 8, 8, 0.5, 0.5, 0.5],    // hCdt1(1/100)PIP: CUL4-Ddb1 in G1/S–S only; accumulates G2 → M → G1
  gem:    [10, 0.6, 0.6, 0.6, 0.6, 10],    // hGem(1/110): APC/Cdh1 in G1, APC/Cdc20 in late M
};
const PROF_N = 400;
const PROF = {};
function segmentAt(sc, T, tot) {   // cycle position sc ∈ [0,1] → segment index 0..5
  let tau = sc * tot, p = 0;
  while (p < NPH - 1 && tau >= T[p]) { tau -= T[p]; p++; }
  if (p < NPH - 1) return p;
  const f = tau / T[p];
  return f < M_FRAC ? 3 : (f - M_FRAC) / (1 - M_FRAC) < 0.5 ? 4 : 5;
}
function buildProfiles() {
  const T = [0, 1, 2, 3].map(q => P['T' + q]), tot = T.reduce((a, b) => a + b, 0), dt = 0.01;
  const nSteps = Math.round(tot / dt), seg = Array.from({ length: nSteps }, (_, i) => segmentAt((i + 0.5) / nSteps, T, tot));
  // ligase activity switches on/off over ~0.5 h rather than instantly: smooth k(t) with a cyclic moving average
  const w = Math.max(1, Math.round(0.5 / dt));
  const smoothK = kd => {
    const raw = seg.map(g => kd[g]), out = new Float64Array(nSteps);
    let acc = 0;
    for (let i = -w; i <= w; i++) acc += raw[(i + nSteps) % nSteps];
    for (let i = 0; i < nSteps; i++) {
      out[i] = acc / (2 * w + 1);
      acc += raw[(i + w + 1) % nSteps] - raw[(i - w + nSteps) % nSteps];
    }
    return out;
  };
  for (const [key, kdeg] of Object.entries(PROBE_KDEG)) {
    const kd = smoothK(kdeg);
    let I = 0;
    const out = new Float32Array(PROF_N + 1);
    for (let cyc = 0; cyc < 5; cyc++) {           // converge to the periodic solution
      for (let i = 0; i < nSteps; i++) {
        const k = kd[i], e = Math.exp(-k * dt);
        I = I * e + (1 - e) / k;                   // exact step of dI/dt = 1 − k I
        if (cyc === 4) { const j = Math.round((i + 1) / nSteps * PROF_N); out[j] = I; }
      }
      if (cyc === 4) out[0] = out[PROF_N];        // division keeps concentration: cycle start = cycle end
    }
    let mx = 0; for (const v of out) mx = Math.max(mx, v);
    for (let j = 0; j <= PROF_N; j++) out[j] /= mx;
    PROF[key] = out;
  }
}
const prof = (key, sc) => {
  const x = Math.min(1, Math.max(0, sc)) * PROF_N, j = Math.min(PROF_N - 1, Math.floor(x)), u = x - j, a = PROF[key];
  return a ? a[j] * (1 - u) + a[j + 1] * u : 0;
};

// Fucci(SA) and Fucci(CA): [Cdt1 probe, Geminin probe] at cycle position sc; G0 cells hold high Cdt1
function fucciSA(p, f, g0, m, sc) { return g0 ? [1, 0] : [prof('saCdt1', sc), prof('gem', sc)]; }
function fucciCA(p, f, g0, m, sc) { return g0 ? [1, 0] : [prof('caCdt1', sc), prof('gem', sc)]; }

// Histone-Cerulean (H2B / H1.0) tracks chromatin: roughly proportional to DNA content (rising through S),
// and much brighter in mitosis as the chromatin condenses
function histone(p, f, mitosis) {
  if (mitosis) return 1;
  return p < 2 ? 0.45 : p === 2 ? 0.45 + 0.15 * f : 0.6;
}

// Qucci p27K⁻: G0 cells are at 1; cycling cells peak at Q_PEAK in mid-G1 (pink, not white). G0 is scored above
// Q_G0, midway, which leaves room for noise on both sides (the analysis page uses the same cut-off)
const Q_PEAK = 0.5, Q_G0 = 0.75;
const REPORTERS = {
  sa: {
    name: 'Fucci(SA)', desc: 'mCherry-hCdt1(30/120) + mVenus-hGem(1/110)',
    ch: [RGB.red, RGB.green], chNames: ['hCdt1', 'hGem'], fn: fucciSA,
    legend: [[RGB.red, 'G1 (dim in early G1)'], [[255, 220, 50], 'G1/S'], [RGB.green, 'S/G2/M'], [RGB.red, 'G0']],
  },
  h2bsa: {
    name: 'H2B-Fucci(SA)', desc: 'Fucci(SA) + H2B-Cerulean nuclear marker for tracking',
    ch: [RGB.red, RGB.green, RGB.cer], chNames: ['hCdt1', 'hGem', 'H2B'],
    fn: (p, f, g0, m, sc) => [...fucciSA(p, f, g0, m, sc), histone(p, f, m)],
    legend: [[RGB.red, 'G1'], [[255, 220, 50], 'G1/S'], [RGB.green, 'S/G2/M'], [RGB.cer, 'H2B-Cerulean (all nuclei, bright in M)']],
  },
  ca: {
    name: 'Fucci(CA)', desc: 'mCherry-hCdt1(1/100)Cy(−) + mVenus-hGem(1/110)',
    ch: [RGB.red, RGB.green], chNames: ['hCdt1(CA)', 'hGem'], fn: fucciCA,
    legend: [[RGB.red, 'G1 (red from birth)'], [RGB.green, 'S'], [[255, 220, 50], 'G2/M'], [RGB.red, 'G0']],
  },
  h1ca: {
    name: 'H1.0-Fucci(CA)', desc: 'Fucci(CA) + H1.0-Cerulean nuclear marker for tracking',
    ch: [RGB.red, RGB.green, RGB.cer], chNames: ['hCdt1(CA)', 'hGem', 'H1.0'],
    fn: (p, f, g0, m, sc) => [...fucciCA(p, f, g0, m, sc), histone(p, f, m)],
    legend: [[RGB.red, 'G1'], [RGB.green, 'S'], [[255, 220, 50], 'G2/M'], [RGB.cer, 'H1.0-Cerulean (all nuclei, bright in M)']],
  },
  qucci: {
    name: 'Qucci', desc: 'Fucci(CA) + p27K⁻-Cerulean marking quiescent (G0) cells',
    ch: [RGB.red, RGB.green, RGB.cerQ], chNames: ['hCdt1(CA)', 'hGem', 'p27K⁻'], quiescent: true,
    // p27K⁻ is high in G0, where Cdt1 is also high (red + blue = white), and shows a transient peak at half that
    // in mid-G1 of cycling cells (red + a little blue = pink)
    fn: (p, f, g0, m, sc) => g0 ? [1, 0, 1] : [...fucciCA(p, f, false, m, sc), p === 0 ? Q_PEAK * Math.exp(-(((f - 0.5) / 0.17) ** 2)) : 0],
    legend: [[RGB.red, 'G1'], [[255, 150, 160], 'mid-G1 (p27 peak)'], [RGB.green, 'S'], [[255, 220, 50], 'G2/M'], [RGB.white, 'G0: red + blue → white (needs contact inhibition)']],
  },
  arl: {
    name: 'Arl13b-Fucci(SA)', desc: 'Fucci(SA) + Arl13b-Cerulean primary cilium (cell/cilia cycle biosensor)',
    ch: [RGB.red, RGB.green, RGB.cer], chNames: ['hCdt1', 'hGem', 'Arl13b'],
    fn: (p, f, g0, m, sc) => [...fucciSA(p, f, g0, m, sc), 0], cilia: true,   // channel 3 carries only the cilia
    legend: [[RGB.red, 'G1'], [[255, 220, 50], 'G1/S'], [RGB.green, 'S/G2/M'], [RGB.cer, 'cilium: from late G1, grows, resorbed at M']],
  },
};

/* ---------------- controls ---------------- */
// Playback speeds in simulated hours per real second (slider steps)
const SPEEDS = [0.25, 0.5, 1, 2, 3, 5, 10];
const CONTROLS = [
  { group: 'Display', items: [
    { id: 'speedIdx', label: 'Playback speed', min: 0, max: SPEEDS.length - 1, step: 1, val: SPEEDS.indexOf(1),
      fmt: v => `${SPEEDS[v]} h/s` },
    { id: 'logy', label: 'Log-scale population', type: 'check', val: false },
  ]},
  { group: 'Reporter', items: [
    { id: 'reporter', label: 'Fucci reporter', type: 'select', val: 'sa',
      options: Object.entries(REPORTERS).map(([k, r]) => [k, r.name]) },
  ]},
  { group: 'Cell cycle (multistage)', items: [
    { id: 'T0', label: 'G1 duration', min: 1, max: 40, step: 0.5, val: 10, fmt: v => `${v} h · K = ${stagesFor(v)}`, dot: 0, cycle: true },
    { id: 'T1', label: 'G1/S duration', min: 0.25, max: 10, step: 0.25, val: 1.5, fmt: v => `${v} h · K = ${stagesFor(v)}`, dot: 1, cycle: true },
    { id: 'T2', label: 'S duration', min: 1, max: 30, step: 0.5, val: 6.5, fmt: v => `${v} h · K = ${stagesFor(v)}`, dot: 2, cycle: true },
    { id: 'T3', label: 'G2/M duration', min: 0.5, max: 20, step: 0.5, val: 4, fmt: v => `${v} h · K = ${stagesFor(v)}`, dot: 3, cycle: true },
  ]},
  { group: 'Motility', items: [
    { id: 'D', label: 'Motility coefficient D', min: 0, max: 500, step: 5, val: 25, unit: 'µm²/h', fbm: true },
    { id: 'align', label: 'Neighbour alignment', min: 0, max: 3, step: 0.1, val: 1, unit: '/h' },
    { id: 'hurst', label: 'Hurst exponent', min: 0.1, max: 0.95, step: 0.05, val: 0.75, fbm: true,
      fmt: v => `${v.toFixed(2)} (${v > 0.5 ? 'persistent' : v < 0.5 ? 'anti-persistent' : 'Brownian'})` },
  ]},
  { group: 'Mechanics & crowding', below: true, items: [
    { id: 'boundary', label: 'Boundary', type: 'select', val: 'periodic',
      options: [['periodic', 'Periodic (wraps around)'], ['wall', 'Well edge (stop)'], ['reflect', 'Reflecting (bounce)'],
        ['channel', 'Wound assay (wraps top/bottom)']] },
    { id: 'R', label: 'Cell radius at division', min: 5, max: 20, step: 0.5, val: 10, unit: 'µm' },
    { id: 'ci', label: 'Contact inhibition (G0)', type: 'check', val: true },
    { id: 'autoPause', label: 'Pause at confluence', type: 'check', val: true },
    { id: 'conf', label: 'Arrest at confluence ≥', min: 30, max: 120, step: 5, val: 75, unit: '%' },
    { id: 'tArrest', label: 'Time to arrest when crowded', min: 0, max: 12, step: 0.25, val: 2, unit: 'h' },
    { id: 'rPoint', label: 'Restriction point', min: 0, max: 100, step: 5, val: 70, fmt: v => `${v}% through G1` },
  ]},
  { group: 'Dispersal after division', below: true, items: [
    { id: 'burstT', label: 'Fast migration after birth', min: 0, max: 8, step: 0.5, val: 3,
      fmt: v => v > 0 ? `${v} h` : 'off' },
    { id: 'burstV', label: 'Extra speed in that period', min: 0, max: 40, step: 1, val: 10, unit: 'µm/h' },
  ]},
  { group: 'Initial conditions (restarts the run)', below: true, items: [
    { id: 'N0', label: 'Initial cells', min: 1, max: 2000, step: 1, val: 150, restart: true },
    { id: 'layout', label: 'Seeding', type: 'select', val: 'colony', restart: true,
      options: [['uniform', 'Uniform'], ['colony', 'Central colony'], ['confluent', 'Near-confluent'], ['wound', 'Wound healing (two edges)']] },
    { id: 'scratchW', label: 'Scratch / wound gap width', min: 50, max: 1200, step: 10, val: 500, unit: 'µm' },
    { id: 'sync', label: 'Cycle state', type: 'select', val: 'async', restart: true,
      options: [['async', 'Asynchronous'], ['sync', 'Synchronised (start of G1)']] },
  ]},
  { group: 'Track recording (Fucci_Tools)', below: true, items: [
    { id: 'record', label: 'Record tracks', type: 'check', val: false },
    { id: 'frameMin', label: 'Frame interval', min: 5, max: 60, step: 5, val: 20, unit: 'min' },
    { id: 'nTrack', label: 'Mothers tracked', min: 1, max: 500, step: 1, val: 50 },
    { id: 'noise', label: 'Measurement noise', min: 0, max: 20, step: 1, val: 5, unit: '%' },
  ]},
];
// Display state for the channel bar under the image (like a multichannel confocal TIFF)
const P = { showC0: true, showC1: true, showC2: true, bodies: true, lut: 'composite', split: false };
const inputs = {};

function buildControls() {
  const root = document.getElementById('sliders');
  for (const g of CONTROLS) {
    const fs = document.createElement('fieldset');
    const lg = document.createElement('legend');
    lg.textContent = g.group;
    fs.appendChild(lg);
    let rowBox = null;
    for (const c of g.items) {
      P[c.id] = c.val;
      const row = document.createElement('label');
      row.className = 'ctl';
      if (c.type === 'check') {
        row.classList.add('check');
        const inp = document.createElement('input');
        inp.type = 'checkbox'; inp.checked = c.val;
        inp.addEventListener('change', () => { P[c.id] = inp.checked; onParam(c); });
        const lab = document.createElement('span'); lab.textContent = c.label;
        row.append(inp, lab);
        inputs[c.id] = { inp, row, lab };
      } else if (c.type === 'select') {
        const lab = document.createElement('span'); lab.textContent = c.label;
        const sel = document.createElement('select');
        for (const [v, t] of c.options) { const o = document.createElement('option'); o.value = v; o.textContent = t; sel.appendChild(o); }
        sel.value = c.val;
        sel.addEventListener('change', () => { P[c.id] = sel.value; onParam(c); });
        row.append(lab, sel);
        inputs[c.id] = { inp: sel, row };
      } else {
        const lab = document.createElement('span');
        if (c.dot !== undefined) {
          const d = document.createElement('span'); d.className = 'dot'; d.style.background = PHASE_CSS[c.dot];
          lab.appendChild(d);
        }
        lab.appendChild(document.createTextNode(c.label));
        const val = document.createElement('span'); val.className = 'val';
        const inp = document.createElement('input');
        inp.type = 'range'; inp.min = c.min; inp.max = c.max; inp.step = c.step; inp.value = c.val;
        const show = () => { val.textContent = c.fmt ? c.fmt(P[c.id]) : `${P[c.id]}${c.unit ? ' ' + c.unit : ''}`; };
        inp.addEventListener('input', () => { P[c.id] = +inp.value; show(); onParam(c); });
        show();
        row.append(lab, val, inp);
        inputs[c.id] = { inp, row };
      }
      if (c.row) {
        if (!rowBox) { rowBox = document.createElement('div'); rowBox.className = 'checks'; fs.appendChild(rowBox); }
        rowBox.appendChild(row);
      } else fs.appendChild(row);
      if (c.id === 'scratchW') {   // one-off action: clear a strip through the centre of the current culture
        const b = document.createElement('button');
        b.type = 'button'; b.className = 'subbtn'; b.textContent = 'Scratch a wound now';
        b.title = 'Remove all cells in a vertical strip of this width through the centre of the dish';
        b.addEventListener('click', () => { scratch(); updateStats(); });
        fs.appendChild(b);
      }
      if (c.id === 'noise') {   // download the recorded tracks as a Fucci_Tools results table
        const b = document.createElement('button');
        b.type = 'button'; b.className = 'subbtn primary'; b.id = 'recDownload'; b.textContent = 'Download Fucci_Tools table';
        b.title = 'Fucci_Tools results table: one row per tracked cell per frame, with reporter intensities';
        b.addEventListener('click', downloadTracks);
        const o = document.createElement('button');
        o.type = 'button'; o.className = 'subbtn primary'; o.id = 'recAnalyse'; o.textContent = 'Open in the analysis page';
        o.title = 'Open the recorded tracks in the Fucci analysis page, in a new tab';
        o.addEventListener('click', openInAnalysis);
        const st = document.createElement('div'); st.className = 'recstatus'; st.id = 'recStatus';
        fs.append(b, o, st);
      }
    }
    (g.below ? document.getElementById('sliders-below') : root).appendChild(fs);
  }
}

function onParam(c) {
  if (c.id === 'hurst') FBM = fitFBM(P.hurst);
  if (c.cycle) computeTheory();
  if (c.id === 'logy') drawCharts();
  if (c.id === 'record') { if (P.record) startRecording(); else { rec.on = false; updateRecUI(); } }
  // Starting conditions restart the run, so they can be explored directly. The gap width only does so for wound seeding:
  // otherwise it sets the width for 'Scratch a wound now', and the current culture is kept.
  if (c.restart || (c.id === 'scratchW' && P.layout === 'wound')) { reset(); updateStats(); }
  if (c.id === 'reporter') {
    updateReporterUI();
    try { const u = new URL(location.href); u.searchParams.set('reporter', P.reporter); history.replaceState(null, '', u); } catch (e) { /* file:// */ }
  }
}

function updateReporterUI() {
  const rep = REPORTERS[P.reporter];
  inputs.reporter.inp.title = rep.desc;   // full construct names on hover
  document.getElementById('repName').textContent = rep.name;
  document.getElementById('legend').innerHTML = rep.legend
    .map(([c, t]) => `<span><span class="dot" style="background:${css(c)}"></span>${t}</span>`).join('');
  buildChannelBar();
  if (charts.cPop && charts.cPop.ctx) { sizeCharts(); drawCharts(); }   // channel bar height may change: re-level the columns
}

const GRAY = [235, 235, 235];
const lutOf = (rep, k, mode = P.lut) => mode === 'gray' ? GRAY : rep.ch[k];

function buildChannelBar() {
  const rep = REPORTERS[P.reporter], bar = document.getElementById('channelbar');
  bar.innerHTML = '';
  const btn = (text, colour, key, title) => {
    const b = document.createElement('button');
    b.type = 'button'; b.className = 'chbtn'; b.title = title;
    b.innerHTML = `<span class="sw" style="--c:${colour}"></span>${text}`;
    const sync = () => b.setAttribute('aria-pressed', P[key] ? 'true' : 'false');
    b.addEventListener('click', () => { P[key] = !P[key]; sync(); });
    b._sync = sync; sync();
    bar.appendChild(b);
    return b;
  };
  rep.ch.forEach((c, k) => btn(`C${k + 1} <span class="fl">${rep.chNames[k]}</span>`, css(lutOf(rep, k)), 'showC' + k, `Toggle channel ${k + 1} (key ${k + 1})`));
  btn('<span class="fl">Cytoplasm</span>', 'rgb(165,165,165)', 'bodies', 'Toggle grey cytoplasm (key B)');
  const seg = document.createElement('span'); seg.className = 'seg';
  for (const [v, t] of [['composite', 'Colour'], ['gray', 'Grey']]) {
    const b = document.createElement('button');
    b.type = 'button'; b.textContent = t; b.setAttribute('aria-pressed', P.lut === v ? 'true' : 'false');
    b.addEventListener('click', () => { P.lut = v; buildChannelBar(); });
    seg.appendChild(b);
  }
  const sp = document.createElement('button');
  sp.type = 'button'; sp.textContent = 'Split'; sp.title = 'Split-channel montage: each channel plus the merge (key S)';
  sp.setAttribute('aria-pressed', P.split ? 'true' : 'false');
  sp.addEventListener('click', () => { P.split = !P.split; buildChannelBar(); });
  seg.appendChild(sp);
  bar.appendChild(seg);
}

document.addEventListener('keydown', e => {
  if (e.target.closest && e.target.closest('input, select, textarea')) return;
  if (e.ctrlKey || e.metaKey || e.altKey) return;
  const rep = REPORTERS[P.reporter];
  let key = null;
  if (/^[1-3]$/.test(e.key) && +e.key <= rep.ch.length) key = 'showC' + (+e.key - 1);
  else if (e.key === 'b' || e.key === 'B') key = 'bodies';
  else if (e.key === 's' || e.key === 'S') key = 'split';
  if (!key) return;
  P[key] = !P[key];
  buildChannelBar();
});

/* ---------------- random numbers ---------------- */
const expRand = r => -Math.log(1 - Math.random()) / r;
let gaussSpare = null;
function gauss() {
  if (gaussSpare !== null) { const g = gaussSpare; gaussSpare = null; return g; }
  let u, v, s;
  do { u = 2 * Math.random() - 1; v = 2 * Math.random() - 1; s = u * u + v * v; } while (s >= 1 || s === 0);
  const m = Math.sqrt(-2 * Math.log(s) / s);
  gaussSpare = v * m;
  return u * m;
}

// ---- fractional Brownian motion (Markovian approximation) ----
// Per-axis displacement = white noise + Σ velocity-OU + Σ position-OU components (unit-variance OU states).
// Non-negative weights are fitted so that per-axis MSD ≈ 2D·t^(2H) for t in 0.05–150 h; weak components are pruned.
const FBM_TAUS = [0.1, 0.5, 2.5, 12.5, 60, 300];
const FBM_T = Array.from({ length: 41 }, (_, k) => 0.05 * Math.pow(150 / 0.05, k / 40));
function fbmBasis(type, tau, t) {
  return type === 'w' ? t : type === 'v' ? tau * tau * (t / tau - 1 + Math.exp(-t / tau)) : 1 - Math.exp(-t / tau);
}
function nnlsFit(comps, h) {
  const A = FBM_T.map(t => comps.map(q => fbmBasis(q.type, q.tau, t) / Math.pow(t, 2 * h)));
  const m = comps.length, c = new Array(m).fill(1e-3), AtB = new Array(m).fill(0);
  const AtA = Array.from({ length: m }, () => new Array(m).fill(0));
  for (const row of A) for (let j = 0; j < m; j++) { AtB[j] += row[j]; for (let k = 0; k < m; k++) AtA[j][k] += row[j] * row[k]; }
  for (let it = 0; it < 4000; it++) for (let j = 0; j < m; j++) {          // Lee–Seung multiplicative NNLS
    let d = 0; for (let k = 0; k < m; k++) d += AtA[j][k] * c[k];
    c[j] *= AtB[j] / (d + 1e-300);
  }
  return c;
}
function fitFBM(h) {
  let comps = [{ type: 'w', tau: 0 }];
  for (const tau of FBM_TAUS) comps.push({ type: 'v', tau }, { type: 'p', tau });
  let c = nnlsFit(comps, h);
  const keep = comps.map((q, j) => Math.max(...FBM_T.map(t => c[j] * fbmBasis(q.type, q.tau, t) / Math.pow(t, 2 * h))) > 0.03);
  comps = comps.filter((_, j) => keep[j]);
  c = nnlsFit(comps, h);
  return comps.map((q, j) => ({ ...q, c: c[j] }));
}
const FBM_MAX = 1 + 2 * FBM_TAUS.length;
let FBM = [];   // active components for the current H (refitted when the H slider moves)

/* ---------------- cell state (struct of arrays) ---------------- */
const X = new Float64Array(MAXC), Y = new Float64Array(MAXC), TH = new Float64Array(MAXC);
// Drawing only: where each cell was one step ago, and where it is drawn, part-way between the last two steps. The model moves
// in steps of DT, which rarely line up with the screen's refreshes, so drawing whole steps would look jerky
const PX = new Float64Array(MAXC), PY = new Float64Array(MAXC), PTH = new Float64Array(MAXC);
const SX = new Float64Array(MAXC), SY = new Float64Array(MAXC), STH = new Float64Array(MAXC);
function placeCells(f) {
  const perX = P.boundary === 'periodic', perY = perX || P.boundary === 'channel';
  for (let i = 0; i < n; i++) {
    let dx = X[i] - PX[i], dy = Y[i] - PY[i];
    if (perX) { if (dx > W / 2) dx -= W; else if (dx < -W / 2) dx += W; }   // the short way round, across the edge
    if (perY) { if (dy > H / 2) dy -= H; else if (dy < -H / 2) dy += H; }
    let x = X[i] - (1 - f) * dx, y = Y[i] - (1 - f) * dy;
    if (perX) x = (x + W) % W;
    if (perY) y = (y + H) % H;
    SX[i] = x; SY[i] = y; STH[i] = TH[i] - (1 - f) * (TH[i] - PTH[i]);
  }
}
const TAU = new Float64Array(MAXC), BIRTH = new Float64Array(MAXC);
const PH = new Uint8Array(MAXC), ST = new Uint16Array(MAXC), NB = new Uint8Array(MAXC), G0 = new Uint8Array(MAXC);
const FX = new Float64Array(MAXC), FY = new Float64Array(MAXC);
const OU = new Float64Array(MAXC * FBM_MAX * 2);              // per-cell motility OU states (x, y per component)
const VX = new Float64Array(MAXC), VY = new Float64Array(MAXC); // smoothed displacement (direction of travel)
// Cell shape: TH is the long axis (nematic, i.e. defined mod π); AR is the aspect ratio of the drawn ellipse,
// which always has the same area as the mechanical disc. Cells round up when crowded and in mitosis.
const AR = new Float64Array(MAXC), C2 = new Float64Array(MAXC), S2 = new Float64Array(MAXC), ALN = new Float64Array(MAXC);
const AR_SPARSE = 2.5, AR_CROWDED = 1.6, AR_MITOSIS = 1.05, AR_TAU = 0.5;   // aspect ratios; relaxation time (h)
const ROT_NOISE = 0.1;                                                       // rotational diffusion of the axis (1/h)
// Post-division dispersal (Riddell et al. 2023, PLoS Biol): newly born cells migrate fast and persistently for the
// first few hours of interphase, sisters heading apart along the division axis. BA is the heading of that run
// (radians, slowly diffusing) and BEND the time it ends.
const BA = new Float64Array(MAXC), BEND = new Float64Array(MAXC);
// Cell size: each cell has an ideal radius for its cycle stage, from R/√2 at birth to R at division (area doubles).
// The actual radius relaxes towards it, but growth stalls while the cell is compressed, and division halves the area.
// So in a packed sheet cells get smaller with each division instead of piling on top of each other.
const RAD = new Float64Array(MAXC), OVL = new Float64Array(MAXC), CONF = new Float64Array(MAXC);
const GROW_TAU = 1;                   // h: relaxation time towards the ideal size when there is room
const KREP = 0.4;                    // fraction of overlap resolved per step (repulsion stiffness)
const COMPRESSED = 0.15;              // summed overlap (in units of own radius) above which growth stalls
let committed = 0;                    // cells past G1 (each will add one cell when it divides)
const cumT = new Float64Array(NPH + 1);
function updateCumT() { cumT[0] = 0; for (let p = 0; p < NPH; p++) cumT[p + 1] = cumT[p] + P['T' + p]; }
function idealRadius(i) {
  const p = PH[i], prog = (cumT[p] + ST[i] / kOf(p) * P['T' + p]) / cumT[NPH];   // expected fraction of cycle completed
  return P.R * Math.sqrt((1 + Math.min(1, prog)) / 2);
}
function setRadius(i) { RAD[i] = idealRadius(i); OVL[i] = 0; }
const NEXT = new Int32Array(MAXC);
// Track recording: ID is the cell's track in the recording (−1 if not tracked). CLK is the cell's cycling time
// since birth (paused in G0) and STC the CLK at which its current stage began, so exported traces can place
// each frame within its stage rather than at the stage midpoint.
const ID = new Int32Array(MAXC), CLK = new Float64Array(MAXC), STC = new Float64Array(MAXC);
const CON = new Float64Array(MAXC), CLEN = new Float64Array(MAXC);   // primary cilium: onset (cycle fraction), length scale (µm)
let n = 0, t = 0, nextRecord = 0;
let series = [];        // {t, n, f:[NPH], g0}
let cycleTimes = [];    // measured birth→division times

// Number of stages is tied to duration: one stage per hour (k = T rounded, at least 1), so each stage averages ~1 h
const stagesFor = T => Math.max(1, Math.round(T));
const kOf = p => stagesFor(P['T' + p]);
const rateOf = p => kOf(p) / P['T' + p];

function addCell(x, y, phase, stage, birth, theta) {
  if (n >= MAXC) return -1;
  const i = n++;
  X[i] = x; Y[i] = y;
  TH[i] = theta ?? Math.random() * 2 * Math.PI;
  PX[i] = x; PY[i] = y; PTH[i] = TH[i];
  PH[i] = phase; ST[i] = stage;
  TAU[i] = expRand(rateOf(phase));
  BIRTH[i] = birth;
  NB[i] = 0; G0[i] = 0; VX[i] = 0; VY[i] = 0; AR[i] = AR_SPARSE; ALN[i] = 0;
  ID[i] = -1; CLK[i] = 0; STC[i] = 0; BEND[i] = -Infinity;
  newCilium(i);
  for (let k = i * FBM_MAX * 2, e = k + FBM_MAX * 2; k < e; k++) OU[k] = gauss();   // stationary start
  if (phase > 0) committed++;
  setRadius(i);
  return i;
}

function removeCell(i) {
  if (PH[i] > 0) committed--;
  const j = --n;
  if (i === j) return;
  PX[i] = PX[j]; PY[i] = PY[j]; PTH[i] = PTH[j];
  X[i] = X[j]; Y[i] = Y[j]; TH[i] = TH[j]; TAU[i] = TAU[j]; BIRTH[i] = BIRTH[j];
  PH[i] = PH[j]; ST[i] = ST[j]; NB[i] = NB[j]; G0[i] = G0[j]; RAD[i] = RAD[j]; OVL[i] = OVL[j];
  VX[i] = VX[j]; VY[i] = VY[j]; AR[i] = AR[j]; ALN[i] = ALN[j]; ID[i] = ID[j]; CLK[i] = CLK[j]; STC[i] = STC[j]; BA[i] = BA[j]; BEND[i] = BEND[j];
  CON[i] = CON[j]; CLEN[i] = CLEN[j];
  OU.copyWithin(i * FBM_MAX * 2, j * FBM_MAX * 2, (j + 1) * FBM_MAX * 2);
}

/* ---------------- theory ---------------- */
const TH_ = { mean: 0, cv: 0, lambda: 0, frac: new Array(NPH).fill(0), stageCdf: [], pdfT: [], pdf: [], tmax: 60 };

function computeTheory() {
  updateCumT();
  buildProfiles();
  const k = [], T = [];
  for (let p = 0; p < NPH; p++) { k.push(kOf(p)); T.push(P['T' + p]); }
  const r = k.map((kk, i) => kk / T[i]);
  const mean = T.reduce((a, b) => a + b, 0);
  const variance = T.reduce((s, Ti, i) => s + Ti * Ti / k[i], 0);
  TH_.mean = mean;
  TH_.cv = Math.sqrt(variance) / mean;

  // Malthusian growth rate: 2 * prod (r/(r+λ))^k = 1
  const f = lam => Math.log(2) + k.reduce((s, kk, i) => s + kk * Math.log(r[i] / (r[i] + lam)), 0);
  let lo = 0, hi = 1;
  while (f(hi) > 0) hi *= 2;
  for (let it = 0; it < 80; it++) { const m = 0.5 * (lo + hi); if (f(m) > 0) lo = m; else hi = m; }
  const lam = 0.5 * (lo + hi);
  TH_.lambda = lam;

  // Stable stage distribution: c_1 ∝ 1/(λ+r_1), c_n = c_{n-1} r_{n-1}/(λ+r_n)
  const stages = [];
  let prev = null;
  for (let p = 0; p < NPH; p++) for (let j = 0; j < k[p]; j++) {
    const c = prev === null ? 1 / (lam + r[p]) : prev.c * prev.r / (lam + r[p]);
    prev = { p, j, c, r: r[p] };
    stages.push(prev);
  }
  const tot = stages.reduce((s, x) => s + x.c, 0);
  TH_.frac = new Array(NPH).fill(0);
  let acc = 0;
  TH_.stageCdf = stages.map(s => { TH_.frac[s.p] += s.c / tot; acc += s.c / tot; return { p: s.p, j: s.j, cum: acc }; });

  // Cycle-time pdf: convolution of the phase Erlang densities on a grid
  const tmax = mean + 5 * Math.sqrt(variance);
  const N = 500, h = tmax / N;
  const erlang = p => {
    const lf = lfact(k[p] - 1), out = new Float64Array(N + 1);
    for (let i = 0; i <= N; i++) {
      const ti = i * h;
      out[i] = ti === 0 ? (k[p] === 1 ? r[p] : 0)
        : Math.exp(k[p] * Math.log(r[p]) + (k[p] - 1) * Math.log(ti) - r[p] * ti - lf);
    }
    return out;
  };
  const conv = (a, b) => {
    const out = new Float64Array(N + 1);
    for (let i = 0; i <= N; i++) { let s = 0; for (let m = 0; m <= i; m++) s += a[m] * b[i - m]; out[i] = s * h; }
    return out;
  };
  let pdf = erlang(0);
  for (let p = 1; p < NPH; p++) pdf = conv(pdf, erlang(p));
  TH_.pdf = pdf;
  TH_.pdfT = Array.from({ length: N + 1 }, (_, i) => i * h);
  TH_.tmax = tmax;
  drawCharts();
}
function lfact(m) { let s = 0; for (let i = 2; i <= m; i++) s += Math.log(i); return s; }

/* ---------------- initialisation ---------------- */
function reset() {
  n = 0; t = 0; nextRecord = 0; series = []; confluentPaused = false; pauseRequest = false; cycleTimes = []; committed = 0; stepCount = 0;
  updateCumT();
  const R = P.R;
  const sample = () => {
    if (P.sync === 'sync') return { p: 0, j: 0 };
    const u = Math.random();
    for (const s of TH_.stageCdf) if (u <= s.cum) return s;
    return TH_.stageCdf[TH_.stageCdf.length - 1];
  };
  let N0 = P.N0;
  if (P.layout === 'confluent') N0 = Math.min(MAXC, Math.round(0.8 * W * H / (Math.PI * R * R)));
  // Wound healing: near-confluent sheets against the left and right edges, empty gap in the middle
  const sheetW = Math.max(2 * R, (W - P.scratchW) / 2);
  if (P.layout === 'wound') {
    N0 = Math.min(MAXC, Math.round(0.75 * 2 * sheetW * H / (Math.PI * R * R)));
    if (P.boundary === 'periodic') {   // full wrap would join the two sheets across the edge
      P.boundary = 'channel'; inputs.boundary.inp.value = 'channel';
    }
  }
  for (let i = 0; i < N0; i++) {
    let x, y;
    if (P.layout === 'colony') {
      const rc = Math.sqrt(N0) * R * 1.3, a = Math.random() * 2 * Math.PI, rr = rc * Math.sqrt(Math.random());
      x = W / 2 + rr * Math.cos(a); y = H / 2 + rr * Math.sin(a);
    } else if (P.layout === 'wound') {
      const u = Math.random() * (sheetW - R);
      x = i % 2 ? R + u : W - R - u; y = Math.random() * H;
    } else {
      x = R + Math.random() * (W - 2 * R); y = R + Math.random() * (H - 2 * R);
    }
    const s = sample();
    addCell(clamp(x, R, W - R), clamp(y, R, H - R), s.p, s.j, NaN);
  }
  record();
  if (P.record) startRecording();
  drawCharts();
}
const clamp = (v, a, b) => v < a ? a : v > b ? b : v;

/* ---------------- one time step ---------------- */
// Uniform grid whose bins are at least `range` wide (≥ 3 bins so periodic wrapping never double-counts)
let gridHead = new Int32Array(1), gw = 0, gh = 0, bw = 1, bh = 1;
const binX = x => Math.min(gw - 1, (x / bw) | 0), binY = y => Math.min(gh - 1, (y / bh) | 0);

function buildGrid(range) {
  gw = Math.max(3, Math.floor(W / range)); gh = Math.max(3, Math.floor(H / range));
  bw = W / gw; bh = H / gh;
  if (gridHead.length < gw * gh) gridHead = new Int32Array(gw * gh);
  gridHead.fill(-1, 0, gw * gh);
  for (let i = 0; i < n; i++) {
    const c = binX(X[i]) + binY(Y[i]) * gw;
    NEXT[i] = gridHead[c]; gridHead[c] = i;
  }
}

// fraction of a disc of radius r centred at c that lies inside [0, L] (one axis; corners treated independently)
function discInside(c, L, r) {
  const seg = d => d >= r ? 0 : (r * r * Math.acos(d / r) - d * Math.sqrt(r * r - d * d)) / (Math.PI * r * r);
  return 1 - seg(Math.max(0, c)) - seg(Math.max(0, L - c));
}

// walls: reflecting reverses the persistent (velocity) memory on that axis; a well edge clears it (cell stops)
function hitWall(comps, base, axis, reflect) {
  for (let k = 0; k < comps.length; k++) if (comps[k].type === 'v') OU[base + 2 * k + axis] *= reflect ? -1 : 0;
}

const CONF_EVERY = 4;   // local confluence only matters on the ~h arrest timescale, so refresh it every 4 steps
let stepCount = 0;

function step() {
  PX.set(X.subarray(0, n)); PY.set(Y.subarray(0, n)); PTH.set(TH.subarray(0, n));
  const R = P.R, cf2 = (CI_RANGE / 2) ** 2;   // contact if centre distance < 1.1 × (sum of radii)
  updateCumT();
  const perX = P.boundary === 'periodic', perY = perX || P.boundary === 'channel', hw = W / 2, hh = H / 2;

  // local confluence: cell-covered fraction of a disc of radius 3R (only the part of the disc inside the dish)
  if (stepCount++ % CONF_EVERY === 0) {
    const Rs = SENSE * R, Rs2 = Rs * Rs;
    buildGrid(Rs);
    for (let i = 0; i < n; i++) {
      let r2 = RAD[i] * RAD[i];
      const cx = binX(X[i]), cy = binY(Y[i]), xi = X[i], yi = Y[i];
      for (let oy = -1; oy <= 1; oy++) {
        let gy = cy + oy;
        if (perY) gy = (gy + gh) % gh; else if (gy < 0 || gy >= gh) continue;
        for (let ox = -1; ox <= 1; ox++) {
          let gx = cx + ox;
          if (perX) gx = (gx + gw) % gw; else if (gx < 0 || gx >= gw) continue;
          for (let j = gridHead[gx + gy * gw]; j !== -1; j = NEXT[j]) {
            if (j === i) continue;
            let dx = xi - X[j], dy = yi - Y[j];
            if (perX) { if (dx > hw) dx -= W; else if (dx < -hw) dx += W; }
            if (perY) { if (dy > hh) dy -= H; else if (dy < -hh) dy += H; }
            const dd = dx * dx + dy * dy;
            if (dd < Rs2) r2 += RAD[j] * RAD[j];
          }
        }
      }
      CONF[i] = r2 / (Rs2 * (perX ? 1 : discInside(X[i], W, Rs)) * (perY ? 1 : discInside(Y[i], H, Rs)));
    }
  }

  // contact forces, overlap, contact counts and nematic alignment with touching neighbours
  for (let i = 0; i < n; i++) { C2[i] = Math.cos(2 * TH[i]); S2[i] = Math.sin(2 * TH[i]); }
  buildGrid(CI_RANGE * R);
  for (let i = 0; i < n; i++) {
    let fx = 0, fy = 0, cnt = 0, ovs = 0, sc = 0, ss = 0;
    const ri = RAD[i];
    const cx = binX(X[i]), cy = binY(Y[i]), xi = X[i], yi = Y[i];
    for (let oy = -1; oy <= 1; oy++) {
      let gy = cy + oy;
      if (perY) gy = (gy + gh) % gh; else if (gy < 0 || gy >= gh) continue;
      for (let ox = -1; ox <= 1; ox++) {
        let gx = cx + ox;
        if (perX) gx = (gx + gw) % gw; else if (gx < 0 || gx >= gw) continue;
        for (let j = gridHead[gx + gy * gw]; j !== -1; j = NEXT[j]) {
          if (j === i) continue;
          let dx = xi - X[j], dy = yi - Y[j];
          if (perX) { if (dx > hw) dx -= W; else if (dx < -hw) dx += W; }
          if (perY) { if (dy > hh) dy -= H; else if (dy < -hh) dy += H; }
          const dd = dx * dx + dy * dy;
          const rs = ri + RAD[j];
          if (dd < cf2 * rs * rs) { cnt++; sc += C2[j]; ss += S2[j]; }
          if (dd < rs * rs) {
            if (dd < 1e-12) { fx += (Math.random() - 0.5) * R; fy += (Math.random() - 0.5) * R; continue; }
            const d = Math.sqrt(dd), ov = rs - d;
            ovs += ov;
            fx += dx / d * ov; fy += dy / d * ov;
          }
        }
      }
    }
    FX[i] = fx; FY[i] = fy; NB[i] = cnt > 255 ? 255 : cnt; OVL[i] = ovs;
    ALN[i] = cnt ? (ss * C2[i] - sc * S2[i]) / cnt : 0;   // mean sin(2(θj − θi)) over touching neighbours
  }

  // movement + cell cycle
  // fractional Brownian motion: per-axis MSD = 2D·t^(2H), from the fitted mix of white noise and OU components
  const comps = FBM.map(q => {
    const e = Math.exp(-DT / (q.tau || 1));
    return { type: q.type, e, s: Math.sqrt(1 - e * e), b: q.type === 'w' ? Math.sqrt(2 * q.c * P.D * DT) : Math.sqrt(q.c * P.D) };
  });
  const nc = comps.length, reflect = P.boundary === 'reflect';
  const pArrest = P.tArrest > 0 ? 1 - Math.exp(-DT / P.tArrest) : 1;
  const nNow = n;
  for (let i = 0; i < nNow; i++) {
    let mx = 0, my = 0;
    const base = i * FBM_MAX * 2;
    for (let k = 0; k < nc; k++) {
      const q = comps[k];
      if (q.type === 'w') { mx += q.b * gauss(); my += q.b * gauss(); continue; }
      const o = base + 2 * k, x0 = OU[o], y0 = OU[o + 1];
      OU[o] = x0 * q.e + q.s * gauss(); OU[o + 1] = y0 * q.e + q.s * gauss();
      if (q.type === 'v') { mx += q.b * 0.5 * (x0 + OU[o]) * DT; my += q.b * 0.5 * (y0 + OU[o + 1]) * DT; }
      else { mx += q.b * (OU[o] - x0); my += q.b * (OU[o + 1] - y0); }
    }
    // cells crawl preferentially along their long axis: redistribute the step between the axis and its normal
    // (total variance unchanged, so the D/H calibration of the MSD is kept)
    const el = (AR[i] - 1) / (AR_SPARSE - 1), fa = Math.sqrt(2 * (0.5 + 0.4 * el)), fp = Math.sqrt(2 * (0.5 - 0.4 * el));
    const ct = Math.cos(TH[i]), st = Math.sin(TH[i]);
    const along = (mx * ct + my * st) * fa, perp = (-mx * st + my * ct) * fp;
    mx = along * ct - perp * st; my = along * st + perp * ct;
    // post-division burst: a persistent run away from the sister, fading out over its last half hour
    if (t < BEND[i]) {
      const v = P.burstV * Math.min(1, (BEND[i] - t) / 0.5) * DT;
      mx += v * Math.cos(BA[i]); my += v * Math.sin(BA[i]);
      BA[i] += Math.sqrt(2 * ROT_NOISE * DT) * gauss();
    }
    VX[i] = 0.9 * VX[i] + 0.1 * mx; VY[i] = 0.9 * VY[i] + 0.1 * my;

    // long axis: nematic alignment with touching neighbours, turning towards the direction of travel, and noise
    const psi = Math.atan2(VY[i], VX[i]);
    TH[i] += DT * (P.align * ALN[i] + 0.5 * Math.sin(2 * (psi - TH[i]))) + Math.sqrt(2 * ROT_NOISE * DT) * gauss();

    // shape: elongated when sparse, rounder when locally confluent, round in late G2/M (mitotic rounding)
    const crowd = Math.min(1, Math.max(0, (CONF[i] - 0.3) / 0.5));
    const arT = inMitosis(i) ? AR_MITOSIS : AR_SPARSE - (AR_SPARSE - AR_CROWDED) * crowd;
    AR[i] += (arT - AR[i]) * Math.min(1, DT / AR_TAU);

    let x = X[i] + KREP * FX[i] + mx, y = Y[i] + KREP * FY[i] + my;

    if (perX) x = (x % W + W) % W;
    else if (x < R || x > W - R) {
      if (reflect) x = x < R ? 2 * R - x : 2 * (W - R) - x;
      hitWall(comps, base, 0, reflect); x = clamp(x, R, W - R);
    }
    if (perY) y = (y % H + H) % H;
    else if (y < R || y > H - R) {
      if (reflect) y = y < R ? 2 * R - y : 2 * (H - R) - y;
      hitWall(comps, base, 1, reflect); y = clamp(y, R, H - R);
    }
    X[i] = x; Y[i] = y;

    // growth towards the ideal size, stalled while compressed (and shrink at once if R was lowered)
    const target = idealRadius(i);
    if (RAD[i] > target) RAD[i] = target;
    else if (OVL[i] < COMPRESSED * RAD[i]) RAD[i] += (target - RAD[i]) * Math.min(1, DT / GROW_TAU);

    // Contact inhibition. A G1 cell is 'crowded' if local confluence (cell-covered fraction within 3 radii)
    // exceeds the threshold, or if it has been unable to grow (size checkpoint). A crowded G1 cell that has not yet passed the restriction point enters G0
    // at rate 1/tArrest (so brief collisions rarely arrest it). Exit back to G1 is symmetric: it needs
    // sustained space, otherwise jostling in a packed sheet lets cells creep past the restriction point.
    // crowded = locally confluent, or prevented from growing (G1 size checkpoint: no room → no commitment)
    const crowded = CONF[i] >= P.conf / 100 || RAD[i] < 0.9 * idealRadius(i);
    if (G0[i]) { if (!P.ci || (!crowded && Math.random() < pArrest)) G0[i] = 0; }   // exit also needs sustained space
    else if (P.ci && crowded && PH[i] === 0 && ST[i] < P.rPoint / 100 * kOf(0) && Math.random() < pArrest) G0[i] = 1;
    if (G0[i]) continue;

    TAU[i] -= DT; CLK[i] += DT;
    const rStage = Math.ceil(P.rPoint / 100 * kOf(0));   // first G1 stage past the restriction point
    while (TAU[i] <= 0) {
      // restriction point checkpoint: a crowded cell cannot commit; it arrests in G0 here instead
      if (P.ci && crowded && PH[i] === 0 && ST[i] + 1 === rStage) { G0[i] = 1; TAU[i] = DT; break; }
      STC[i] = CLK[i] + TAU[i];   // the next stage began TAU (≤ 0) ago
      ST[i]++;
      if (ST[i] >= kOf(PH[i])) {
        // near the memory cap, hold cells at the end of G1 (red) rather than let them commit to division
        if (PH[i] === 0 && n + committed >= MAXC) { ST[i] = kOf(0) - 1; TAU[i] = DT; break; }
        ST[i] = 0; PH[i]++;
        if (PH[i] === 1) committed++;
      }
      if (PH[i] === NPH) { committed--; divide(i); break; }
      TAU[i] += expRand(rateOf(PH[i]));
    }
  }

  t += DT;
  if (t >= nextRecord) record();
  if (rec.on && t >= rec.next - 1e-9) sampleFrame();
}

function divide(i) {
  const carry = TAU[i];                 // ≤ 0: time elapsed since division within this step
  const tDiv = t + DT + carry;
  if (n >= MAXC) {                      // safety net only: the G1 hold above should prevent this
    committed++; PH[i] = NPH - 1; ST[i] = kOf(NPH - 1) - 1; TAU[i] = 1; return;
  }
  if (!Number.isNaN(BIRTH[i])) {
    cycleTimes.push(tDiv - BIRTH[i]);
    if (cycleTimes.length > 4000) cycleTimes.splice(0, cycleTimes.length - 4000);
  }
  // two half-area daughters (radius R/√2) placed along the mother's long axis; they start round
  const a = TH[i] + 0.2 * gauss(), off = 0.7 * RAD[i] / Math.SQRT2;
  const ca = Math.cos(a) * off, sa = Math.sin(a) * off;
  const x = X[i], y = Y[i];
  const mTrack = rec.on && ID[i] >= 0 ? rec.tracks[ID[i]] : null;
  if (mTrack) mTrack.endClk = CLK[i] + carry;   // cycling time at division ends the mother's last stage
  ID[i] = mTrack ? newTrack(mTrack.name + 'a', 0, mTrack) : -1;
  CLK[i] = -carry; STC[i] = 0; newCilium(i);
  X[i] = x + ca; Y[i] = y + sa; TH[i] = a;
  PH[i] = 0; ST[i] = 0; BIRTH[i] = tDiv; TAU[i] = carry + expRand(rateOf(0));
  const rd = RAD[i] / Math.SQRT2;       // area halves
  RAD[i] = rd;
  const j = addCell(x - ca, y - sa, 0, 0, tDiv, a + Math.PI);
  AR[i] = AR_MITOSIS; PTH[i] = a;
  BA[i] = a; BEND[i] = P.burstT > 0 ? tDiv + P.burstT : -Infinity;
  if (j >= 0) {
    PX[j] = PX[i]; PY[j] = PY[i];   // drawn parting from the mother
    BA[j] = a + Math.PI; BEND[j] = BEND[i];
    TAU[j] = carry + expRand(rateOf(0)); RAD[j] = rd; AR[j] = AR_MITOSIS;
    CLK[j] = -carry;
    if (mTrack) ID[j] = newTrack(mTrack.name + 'b', 0, mTrack);
    // sisters inherit opposite motility memory, so they move apart along the division axis
    for (let k = 0, bi = i * FBM_MAX * 2, bj = j * FBM_MAX * 2; k < FBM_MAX * 2; k++) OU[bj + k] = -OU[bi + k];
  }
}

// Auto-pause: once the dish is covered and the population has stopped growing (contact inhibition, or the
// cell cap), nothing new happens, so pause rather than keep spending CPU. Fires once per run; Play resumes.
const STALL_H = 12, STALL_GROWTH = 0.02, CONFLUENT_COVER = 0.7;
let confluentPaused = false, pauseRequest = false;
// fraction of the dish covered by cells (discs; overlaps counted twice, so it can pass 100% when packed)
function coverNow() { let s = 0; for (let i = 0; i < n; i++) s += RAD[i] * RAD[i]; return Math.PI * s / (W * H); }
function checkConfluence() {
  if (!P.autoPause || confluentPaused || t < STALL_H || !running) return;
  let k = series.length - 1;
  while (k > 0 && series[k].t > t - STALL_H) k--;
  if (series[k].t > t - STALL_H + 1e-9 || n > (1 + STALL_GROWTH) * series[k].n) return;
  let cover = 0;
  for (let i = 0; i < n; i++) cover += RAD[i] * RAD[i];
  if (Math.PI * cover / (W * H) >= CONFLUENT_COVER) { confluentPaused = true; pauseRequest = true; }
}

function record() {
  const f = new Array(NPH).fill(0);
  let g0 = 0;
  for (let i = 0; i < n; i++) { f[PH[i]]++; g0 += G0[i]; }
  series.push({ t, n, f: f.map(v => n ? v / n : 0), g0: n ? g0 / n : 0 });
  if (series.length > 2000) series = series.filter((_, i) => i % 2 === 0 || i === series.length - 1);
  nextRecord = t + RECORD_EVERY;
  checkConfluence();
}

function scratch() {
  const half = P.scratchW / 2;
  for (let i = n - 1; i >= 0; i--) if (Math.abs(X[i] - W / 2) < half) removeCell(i);
}

/* ---------------- track recording (Fucci_Tools results table) ----------------
   Founder cells are picked at random when recording starts. Each founder is track "N" (Mother? = 1); at division its
   daughters become "Na" and "Nb" (Mother? = 0), their daughters "Naa", "Nab", and so on. Only the cell state is stored
   per frame; intensities are computed at download with the current reporter, so one recording can be exported
   for any reporter. Positions are unwrapped across periodic edges so tracks stay continuous (1 µm = 1 px). */
const rec = { on: false, tracks: [], rows: [], frame: 0, next: 0, nFounders: 0, full: false };
const REC_F = 12;              // fields per row: track, frame, x, y, phase, stage, K, CLK, STC, G0, cilium onset, cilium length scale
const REC_MAX_ROWS = 400000;   // keeps the CSV to a few tens of MB

function newTrack(name, mother, parent) {
  rec.tracks.push({ name, mother, endClk: NaN,
    rx: parent ? parent.rx : NaN, ry: parent ? parent.ry : NaN, ux: parent ? parent.ux : NaN, uy: parent ? parent.uy : NaN });
  return rec.tracks.length - 1;
}

function startRecording() {
  Object.assign(rec, { on: true, tracks: [], rows: [], frame: 0, next: t, nFounders: 0, full: false });
  ID.fill(-1, 0, n);
  const idx = Array.from({ length: n }, (_, i) => i), m = Math.min(P.nTrack, n);
  for (let k = 0; k < m; k++) {   // partial Fisher–Yates: m random founders
    const r = k + Math.floor(Math.random() * (n - k));
    [idx[k], idx[r]] = [idx[r], idx[k]];
    ID[idx[k]] = newTrack(String(++rec.nFounders), 1, null);
  }
  sampleFrame();
}

function sampleFrame() {
  const perX = P.boundary === 'periodic', perY = perX || P.boundary === 'channel';
  rec.frame++;
  for (let i = 0; i < n; i++) {
    const id = ID[i];
    if (id < 0) continue;
    const tr = rec.tracks[id];
    let ux = X[i], uy = Y[i];
    if (!Number.isNaN(tr.rx)) {   // unwrap: shortest displacement since the last frame, across periodic edges
      let dx = X[i] - tr.rx, dy = Y[i] - tr.ry;
      if (perX) dx -= W * Math.round(dx / W);
      if (perY) dy -= H * Math.round(dy / H);
      ux = tr.ux + dx; uy = tr.uy + dy;
    }
    tr.rx = X[i]; tr.ry = Y[i]; tr.ux = ux; tr.uy = uy;
    rec.rows.push(id, rec.frame, ux, uy, PH[i], ST[i], kOf(PH[i]), CLK[i], STC[i], G0[i], CON[i], CLEN[i]);
  }
  rec.next += P.frameMin / 60;
  if (rec.rows.length >= REC_MAX_ROWS * REC_F) {
    rec.on = false; rec.full = true; P.record = false; inputs.record.inp.checked = false;
  }
  updateRecUI();
}

function updateRecUI() {
  const el = document.getElementById('recStatus'), btn = document.getElementById('recDownload');
  if (!el) return;
  const rows = rec.rows.length / REC_F;
  btn.disabled = rows === 0;
  document.getElementById('recAnalyse').disabled = rows === 0;
  if (!rows && !rec.on) { el.textContent = 'Off. Tick to record tracks from now (or from t = 0 on Reset).'; return; }
  const hrs = ((rec.frame - 1) * P.frameMin / 60).toFixed(1);
  el.textContent = `${rec.on ? 'Recording' : rec.full ? 'Stopped (row limit reached)' : 'Stopped'}: ` +
    `${rec.nFounders} founders, ${rec.tracks.length} tracks, ${rec.frame} frames (${hrs} h), ${rows.toLocaleString()} rows`;
}

// the recorded tracks as a Fucci_Tools results table: { name, text }, or null if nothing has been recorded
function tracksTable() {
  const rows = rec.rows, nr = rows.length / REC_F;
  if (!nr) return null;
  const rep = REPORTERS[P.reporter];
  updateCumT();
  const T = [0, 1, 2, 3].map(q => P['T' + q]), tot = cumT[NPH];
  const cumK = [0]; for (let p = 0; p < NPH; p++) cumK.push(cumK[p] + kOf(p));
  const AMP = 1000, BG = 30, BF = 800, nz = P.noise / 100;
  const meas = v => Math.max(0, BG + AMP * v + nz * AMP * Math.sqrt(0.02 + v) * gauss());   // camera offset + shot-like noise
  const f4 = v => v.toFixed(4);
  const imageId = `FucciSim_${P.reporter}_${P.frameMin}min`;   // the analysis page reads the frame interval from this

  // rows of each track, in frame order (rows were appended frame by frame)
  const byTrack = rec.tracks.map(() => []);
  for (let r = 0; r < nr; r++) byTrack[rows[r * REC_F]].push(r);
  // lineage order: 1, 1a, 1aa, 1ab, 1b, ..., 2, ...
  const order = rec.tracks.map((_, k) => k).filter(k => byTrack[k].length).sort((a, b) => {
    const A = rec.tracks[a].name, B = rec.tracks[b].name, na = parseInt(A, 10), nb = parseInt(B, 10);
    if (na !== nb) return na - nb;
    const sa = A.replace(/^\d+/, ''), sb = B.replace(/^\d+/, '');
    return sa < sb ? -1 : sa > sb ? 1 : 0;
  });

  // Arl13b-Fucci(SA) also gets the Fucci_Tools cilia Length column (pixels = µm here; 0 = no cilium)
  const lines = [' ,Image_ID,Track,Mother?,Frame,X,Y,Ch1_Mean,Ch2_Mean,Ch3_Mean,Ch4_Mean' + (rep.cilia ? ',Length' : '')];
  let num = 1;
  for (const k of order) {
    const tr = rec.tracks[k], list = byTrack[k], L = list.length;
    const g = list.map(r => cumK[rows[r * REC_F + 4]] + rows[r * REC_F + 5]);   // global stage index of each row
    const nextDiff = new Int32Array(L);   // first later row in a different stage
    for (let q = L - 1; q >= 0; q--) nextDiff[q] = q + 1 >= L ? -1 : g[q + 1] !== g[q] ? q + 1 : nextDiff[q + 1];
    for (let q = 0; q < L; q++) {
      const o = list[q] * REC_F, frame = rows[o + 1], ux = rows[o + 2], uy = rows[o + 3];
      const p = rows[o + 4], st = rows[o + 5], K = rows[o + 6], clk = rows[o + 7], stc = rows[o + 8], g0 = rows[o + 9] === 1;
      // When does this stage end? It lasted at least until its last sampled frame (clkLast). If the next stage seen
      // is d stages on (or the track ends in division, d stages from the end of the cycle), the stage ends in
      // that gap and the d stages share it equally. Otherwise use the mean stage length.
      const qn = nextDiff[q], clkLast = rows[list[qn >= 0 ? qn - 1 : L - 1] * REC_F + 7];
      let end = Math.max(stc + T[p] / K, clkLast + DT);
      if (qn >= 0 && g[qn] > g[q]) end = clkLast + (rows[list[qn] * REC_F + 8] - clkLast) / (g[qn] - g[q]);
      else if (qn < 0 && !Number.isNaN(tr.endClk)) end = clkLast + (tr.endClk - clkLast) / Math.max(1, cumK[NPH] - g[q]);
      const u = end > stc ? clamp((clk - stc) / (end - stc), 0, 1) : 0.5;
      const f = Math.max(1e-3, Math.min(1, (st + u) / K)), m = p === NPH - 1 && f >= M_FRAC;
      const sc = (cumT[p] + f * T[p]) / tot, v = rep.fn(p, f, g0, m, sc);
      const X0 = Math.round(ux), Y0 = Math.round(uy);
      // Fucci_Tools profile order: Ch1 cyan (Cerulean), Ch2 green (hGem), Ch3 red (hCdt1), Ch4 brightfield
      const c1 = meas(rep.ch.length > 2 && !rep.cilia ? v[2] : 0), c2 = meas(v[1]), c3 = meas(v[0]);
      const c4 = Math.max(0, BF + 0.5 * nz * AMP * gauss());
      const row = [num++, imageId, tr.name, tr.mother, frame, X0, Y0, f4(c1), f4(c2), f4(c3), f4(c4)];
      if (rep.cilia) {   // measured length scatters by about 12% at the default 5% noise, like hand-traced cilia
        const L = ciliumLength(sc, rows[o + 10], rows[o + 11], g0, m);
        row.push(f4(L > 0 ? Math.max(0.5, L * (1 + 2.5 * nz * gauss())) : 0));
      }
      lines.push(row.join(','));
    }
  }
  return { name: `${imageId}_Results.csv`, text: lines.join('\n') + '\n' };
}
function downloadTracks() {
  const t = tracksTable();
  if (!t) return;
  const url = URL.createObjectURL(new Blob([t.text], { type: 'text/csv' }));
  const a = document.createElement('a');
  a.href = url; a.download = t.name;
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
// Open the analysis page in a new tab and hand it the table once it says it is ready (as the lineage tool does). The
// page reads the reporter and frame interval from the table's Image_ID; positions are in µm (1 µm per pixel).
const ANALYSIS_URL = location.protocol === 'file:' ? new URL('../mortlab-fucci-analysis/index.html', location.href).href
  : 'https://richiemort79.github.io/mortlab-fucci-analysis/';
function openInAnalysis() {
  const t = tracksTable();
  if (!t) return;
  const w = window.open(ANALYSIS_URL);
  if (!w) { alert('The browser blocked the new tab. Allow pop-ups for this page, or download the tracks instead.'); return; }
  const msg = { type: 'fucci-table', name: t.name, csv: t.text, dt: P.frameMin, cal: 1, preset: P.reporter };
  const target = ANALYSIS_URL.startsWith('file:') ? '*' : new URL(ANALYSIS_URL).origin;   // a page on disk has no origin to name
  const onReady = e => {
    if (e.source !== w || !e.data || e.data.type !== 'fucci-ready') return;
    window.removeEventListener('message', onReady);
    w.postMessage(msg, target);
  };
  window.addEventListener('message', onReady);
}

/* ---------------- rendering ---------------- */
const view = document.getElementById('view');
const vctx = view.getContext('2d');
const LEVELS = 10;
const buckets = Array.from({ length: 3 * LEVELS }, () => []);
const progress = i => (ST[i] + 0.5) / kOf(PH[i]);   // stage midpoint
// expected fraction of the cycle completed; mitotic cells are shown in early M (Geminin breaks down only at anaphase)
const cyclePos = i => (cumT[PH[i]] + (inMitosis(i) ? M_FRAC + 0.3 * (1 - M_FRAC) : progress(i)) * P['T' + PH[i]]) / cumT[NPH];
const intensities = (rep, i) => rep.fn(PH[i], progress(i), G0[i] === 1, inMitosis(i), cyclePos(i));

// Mitosis (M) is taken as the last quarter of the G2/M phase
const M_FRAC = 0.75;
const inMitosis = i => PH[i] === NPH - 1 && ST[i] >= M_FRAC * kOf(NPH - 1);

// Primary cilium (Ford et al. 2018, Dev Cell), fitted to the 16 Arl13b-Fucci(SA) daughter tracks in the Fucci_Tools example:
// it appears 39 ± 12% of the way through the cycle (late G1), persists through G1/S, S and G2 while lengthening
// (about 4 → 7 µm), and is resorbed at mitosis. Each cell draws its own onset point (CON, cycle fraction) and length
// scale (CLEN, µm) at birth; G0 cells keep a full-length cilium.
const CIL_ON = 0.39, CIL_ON_SD = 0.12, CIL_LEN = 5.5, CIL_LEN_SD = 0.35;   // onset fraction; lognormal median (µm) and σ
function newCilium(i) {
  CON[i] = clamp(CIL_ON + CIL_ON_SD * gauss(), 0.15, 0.85);
  CLEN[i] = CIL_LEN * Math.exp(CIL_LEN_SD * gauss());
}
// cilium length (µm) at cycle fraction sc: 0.75 × the cell's scale at onset, rising to 1.25 × by division
function ciliumLength(sc, on, len, g0, mitotic) {
  if (g0) return len;
  if (mitotic || sc < on) return 0;
  return len * (0.75 + 0.5 * (sc - on) / (1 - on));
}
const ciliumOf = i => ciliumLength(cyclePos(i), CON[i], CLEN[i], G0[i] === 1, inMitosis(i));

function sizeView() {
  const dpr = window.devicePixelRatio || 1;
  const w = view.clientWidth;
  view.width = Math.round(w * dpr);
  view.height = Math.round(w * H / W * dpr);
}

// Periodic boundary: also draw copies of cells near an edge on the opposite side
function eachImage(i, s, m, fn) {
  const x = SX[i], y = SY[i];
  fn(x * s, y * s);
  const perX = P.boundary === 'periodic', perY = perX || P.boundary === 'channel';
  if (!perX && !perY) return;
  const ox = perX ? (x < m ? W : x > W - m ? -W : 0) : 0, oy = perY ? (y < m ? H : y > H - m ? -H : 0) : 0;
  if (ox) fn((x + ox) * s, y * s);
  if (oy) fn(x * s, (y + oy) * s);
  if (ox && oy) fn((x + ox) * s, (y + oy) * s);
}

// Add a disc (and its periodic images near the edges) to the current path, without per-cell closures
let rPerX = false, rPerY = false;
function addDisc(c, i, s, m, r) {
  const x = SX[i], y = SY[i];
  c.moveTo(x * s + r, y * s); c.arc(x * s, y * s, r, 0, 6.283185307179586);
  const ox = rPerX ? (x < m ? W : x > W - m ? -W : 0) : 0, oy = rPerY ? (y < m ? H : y > H - m ? -H : 0) : 0;
  if (ox) { c.moveTo((x + ox) * s + r, y * s); c.arc((x + ox) * s, y * s, r, 0, 6.283185307179586); }
  if (oy) { c.moveTo(x * s + r, (y + oy) * s); c.arc(x * s, (y + oy) * s, r, 0, 6.283185307179586); }
  if (ox && oy) { c.moveTo((x + ox) * s + r, (y + oy) * s); c.arc((x + ox) * s, (y + oy) * s, r, 0, 6.283185307179586); }
}

// Intensities are computed once per frame and shared by all panels of a split view
let INT = new Float32Array(MAXC * 3);

// Draw one image panel into the square (ox, oy, size): the given fluorescence channels (array of channel
// indices), optionally the cytoplasm, using colour mode 'composite' or 'gray'
function drawPanel(c, ox, oy, size, chans, bodies, mode) {
  const s = size / W, dpr = window.devicePixelRatio || 1, R = P.R, rep = REPORTERS[P.reporter], m = 1.8 * R;
  c.save();
  c.beginPath(); c.rect(ox, oy, size, size); c.clip();
  c.translate(ox, oy);
  c.globalCompositeOperation = 'source-over';
  c.fillStyle = '#000'; c.fillRect(0, 0, size, size);

  const nrOf = i => Math.max(1.2 * dpr, 0.55 * RAD[i] * s);
  if (bodies) {
    // grey cytoplasm (one path, so overlapping cells don't stack brighter)
    c.fillStyle = 'rgba(165,165,165,0.32)';
    c.beginPath();
    for (let i = 0; i < n; i++) eachImage(i, s, m, (x, y) => {
      const sq = Math.sqrt(AR[i]), rx = RAD[i] * sq * s, ry = RAD[i] / sq * s;   // same area as the mechanical disc
      c.moveTo(x + rx * Math.cos(STH[i]), y + rx * Math.sin(STH[i]));
      c.ellipse(x, y, rx, ry, STH[i], 0, 2 * Math.PI);
    });
    c.fill();
    // nuclear shadow: the nucleus excludes cytoplasm, so Fucci colours stay pure and dim nuclei read as dark
    c.fillStyle = '#000';
    c.beginPath();
    for (let i = 0; i < n; i++) addDisc(c, i, s, m, nrOf(i));
    c.fill();
  }

  // nuclei: one additive layer per fluorescent channel, bucketed by intensity
  c.globalCompositeOperation = 'lighter';
  for (const k of chans) {
    if (k >= rep.ch.length) continue;
    for (const b of buckets) b.length = 0;
    for (let i = 0; i < n; i++) {
      const v = INT[i * 3 + k];
      if (v >= 0.04) buckets[Math.min(LEVELS - 1, Math.floor(v * LEVELS))].push(i);
    }
    const col = lutOf(rep, k, mode).join(',');
    for (let l = 0; l < LEVELS; l++) {
      const list = buckets[l];
      if (!list.length) continue;
      c.fillStyle = `rgba(${col},${((l + 1) / LEVELS).toFixed(2)})`;
      c.beginPath();
      for (let q = 0; q < list.length; q++) addDisc(c, list[q], s, m, nrOf(list[q]));
      c.fill();
    }
  }

  // Arl13b-Cerulean primary cilia (channel 3)
  if (rep.cilia && chans.includes(2)) {
    c.strokeStyle = css(lutOf(rep, 2, mode));
    c.lineWidth = Math.max(1.2 * dpr, 0.22 * R * s);
    c.lineCap = 'round';
    c.beginPath();
    for (let i = 0; i < n; i++) {
      const L = ciliumOf(i);
      if (L <= 0) continue;
      const r0 = 0.75 * RAD[i] * s, r1 = r0 + 1.2 * L * s;   // drawn 1.2 × its length so it is visible
      const a = STH[i] + Math.PI + 0.6;   // trailing edge, near the nucleus
      eachImage(i, s, m, (x, y) => {
        c.moveTo(x + r0 * Math.cos(a), y + r0 * Math.sin(a));
        c.lineTo(x + r1 * Math.cos(a), y + r1 * Math.sin(a));
      });
    }
    c.stroke();
  }
  c.restore();
}

function scaleBar(c, ox, oy, size) {
  const dpr = window.devicePixelRatio || 1, bar = 100 * size / W, pad = 10 * dpr;
  c.fillStyle = '#f0f0f0';
  c.fillRect(ox + size - pad - bar, oy + size - pad - 3 * dpr, bar, 3 * dpr);
  c.font = `${11 * dpr}px Roboto, system-ui, sans-serif`;
  c.textAlign = 'center';
  c.fillText('100 µm', ox + size - pad - bar / 2, oy + size - pad - 8 * dpr);
}

// Panel layout for the split view: each fluorescence channel, then (for two-channel reporters) the cytoplasm,
// then the merge, in a 2 × 2 grid
function splitPanels() {
  const rep = REPORTERS[P.reporter], nch = rep.ch.length, out = [];
  for (let k = 0; k < nch; k++) out.push({ chans: [k], bodies: false, mode: P.lut, label: `C${k + 1}  ${rep.chNames[k]}`, col: css(lutOf(rep, k)) });
  if (nch < 3) out.push({ chans: [], bodies: true, mode: 'composite', label: 'Cytoplasm', col: 'rgb(165,165,165)' });
  const shown = [0, 1, 2].filter(k => k < nch && P['showC' + k]);
  out.push({ chans: shown, bodies: P.bodies, mode: 'composite', label: 'Merge', col: '#f0f0f0', merge: true });
  return out;
}
const SPLIT_GAP = 2;   // px (×dpr) between montage panels

function render() {
  rPerX = P.boundary === 'periodic'; rPerY = rPerX || P.boundary === 'channel';
  const cw = view.width, ch = view.height, dpr = window.devicePixelRatio || 1, c = vctx, rep = REPORTERS[P.reporter];
  placeCells(Math.min(1, stepDebt));
  if (INT.length < n * 3) INT = new Float32Array(MAXC * 3);
  for (let i = 0; i < n; i++) {
    const v = intensities(rep, i);
    INT[i * 3] = v[0]; INT[i * 3 + 1] = v[1]; INT[i * 3 + 2] = v[2] || 0;
  }
  c.globalCompositeOperation = 'source-over';
  c.fillStyle = '#161616';
  c.fillRect(0, 0, cw, ch);

  if (!P.split) {
    drawPanel(c, 0, 0, cw, [0, 1, 2].filter(k => P['showC' + k]), P.bodies, P.lut);
    scaleBar(c, 0, 0, cw);
  } else {
    const g = SPLIT_GAP * dpr, size = (cw - g) / 2;
    splitPanels().forEach((pn, idx) => {
      const ox = (idx % 2) * (size + g), oy = Math.floor(idx / 2) * (size + g);
      drawPanel(c, ox, oy, size, pn.chans, pn.bodies, pn.mode);
      c.font = `600 ${11 * dpr}px Roboto, system-ui, sans-serif`;
      c.textAlign = 'left';
      const tw = c.measureText(pn.label).width, lx = ox + 6 * dpr, ly = oy + size - 6 * dpr;
      c.fillStyle = 'rgba(0,0,0,0.7)';
      c.fillRect(lx, ly - 15 * dpr, tw + 8 * dpr, 15 * dpr);
      c.fillStyle = pn.col;
      c.fillText(pn.label, lx + 4 * dpr, ly - 4 * dpr);
      if (pn.merge) scaleBar(c, ox, oy, size);
    });
  }

  // clock
  c.fillStyle = '#f0f0f0';
  c.font = `${12 * dpr}px Roboto, system-ui, sans-serif`;
  c.textAlign = 'left';
  const days = Math.floor(t / 24), hrs = t - days * 24, pad = 12 * dpr;
  c.fillText(`t = ${t.toFixed(1)} h  (${days} d ${hrs.toFixed(0)} h)   N = ${n}`, pad, pad + 10 * dpr);
  if (confluentPaused && !running) c.fillText('Paused: confluent, growth has stopped. Press Play to continue.', pad, pad + 26 * dpr);
}

/* ---------------- stats ---------------- */
const statsEl = document.getElementById('stats');
function visibleColours() {
  // classify what an observer would score by eye with the current reporter
  const rep = REPORTERS[P.reporter], out = { red: 0, yellow: 0, green: 0, white: 0, dark: 0 };
  const isQucci = !!rep.quiescent;
  for (let i = 0; i < n; i++) {
    const v = intensities(rep, i);
    if (isQucci && v[2] > Q_G0) out.white++;
    else if (v[0] > 0.4 && v[1] > 0.4) out.yellow++;
    else if (v[0] > 0.4) out.red++;
    else if (v[1] > 0.4) out.green++;
    else out.dark++;
  }
  return out;
}

function updateStats() {
  const last = series.length ? series[series.length - 1] : { f: [0, 0, 0, 0], g0: 0 };
  const m = cycleTimes.length ? cycleTimes.reduce((a, b) => a + b, 0) / cycleTimes.length : NaN;
  const sd = cycleTimes.length > 1 ? Math.sqrt(cycleTimes.reduce((a, b) => a + (b - m) ** 2, 0) / (cycleTimes.length - 1)) : NaN;
  const fmt = (v, d = 1) => Number.isFinite(v) ? v.toFixed(d) : '–';
  const pc = v => n ? (100 * v / n).toFixed(0) : '0';
  const vis = visibleColours();
  const sw = c => `<span class="dot" style="background:${c}"></span>`;
  const visStr = [['#ff2d23', vis.red], ['#ffdc32', vis.yellow], ['#2dff46', vis.green]]
    .concat(REPORTERS[P.reporter].quiescent ? [['#ebebeb', vis.white]] : [])
    .map(([c, v]) => `${sw(c)}${pc(v)}`).join(' ') + ` <small>% (dim ${pc(vis.dark)})</small>`;
  const tiles = [
    ['Cells', `${n}`],
    ['Confluence', `${(100 * coverNow()).toFixed(0)} <small>%</small>`],   // area covered by cells (the analysis page's D correction uses this)
    ['Arrested in G0', `${(100 * last.g0).toFixed(0)} <small>%</small>`],
    ['Visible nuclei (scored by colour)', visStr, 'wide'],
    ['G1 / G1-S / S / G2-M', `${last.f.map(v => (100 * v).toFixed(0)).join(' / ')} <small>%</small>`, 'wide'],
  ];
  statsEl.innerHTML = tiles.map(([k, v, cls]) => `<div class="stat ${cls || ''}"><div class="k">${k}</div><div class="v">${v}</div></div>`).join('');
}

/* ---------------- charts ---------------- */
const charts = {};
for (const id of ['cPop', 'cPhase', 'cHist']) charts[id] = { el: document.getElementById(id) };

const traceChart = { el: document.getElementById('cTrace') };

function sizeCharts() {
  const dpr = window.devicePixelRatio || 1;
  {   // reference trace in the controls column: fills its (CSS-sized) box
    const tc = traceChart, w = tc.el.clientWidth, h = tc.el.clientHeight;
    tc.el.width = Math.round(w * dpr); tc.el.height = Math.round(h * dpr);
    tc.ctx = tc.el.getContext('2d'); tc.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    tc.w = w; tc.h = h;
  }
  // In the three-column layout, size the charts so the right-hand column ends level with the image column
  let h = 130;
  if (window.innerWidth > 1180) {
    const colH = document.querySelector('.viewcol').offsetHeight;
    const chartsBox = document.querySelector('.sidecol .charts');
    let over = 0;   // everything in each chart panel except its canvas (title, padding, border)
    for (const k in charts) over += charts[k].el.parentElement.offsetHeight - charts[k].el.offsetHeight;
    const cs = getComputedStyle(chartsBox);
    const gaps = parseFloat(cs.marginTop) + 2 * (parseFloat(cs.rowGap) || 8);
    h = Math.floor(Math.min(240, Math.max(60, (colH - statsEl.offsetHeight - gaps - over) / 3)));
  }
  for (const k in charts) {
    const ch = charts[k], w = ch.el.clientWidth;
    ch.el.width = Math.round(w * dpr); ch.el.height = Math.round(h * dpr);
    ch.el.style.height = h + 'px';
    ch.ctx = ch.el.getContext('2d');
    ch.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ch.w = w; ch.h = h;
  }
}

function niceTicks(lo, hi, count = 4) {
  const span = hi - lo || 1;
  const raw = span / count, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => span / s <= count) || 10 * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toPrecision(10));
  return out;
}
const fmtTick = v => Math.abs(v) >= 1000 ? (v / 1000) + 'k' : String(+v.toPrecision(4));

function axes(ch, x0, x1, y0, y1, { logy = false, compact = false } = {}) {
  const c = ch.ctx, L = compact ? 4 : 38, Rm = compact ? 4 : 8, T = compact ? 2 : 6, B = compact ? 3 : 22;
  c.clearRect(0, 0, ch.w, ch.h);
  const pw = ch.w - L - Rm, ph = ch.h - T - B;
  const ly0 = logy ? Math.log10(Math.max(y0, 1)) : y0, ly1 = logy ? Math.log10(y1) : y1;
  const sx = v => L + (v - x0) / (x1 - x0 || 1) * pw;
  const sy = v => T + ph - ((logy ? Math.log10(Math.max(v, 1e-9)) : v) - ly0) / (ly1 - ly0 || 1) * ph;
  c.font = compact ? '9px Roboto, system-ui, sans-serif' : '11px Roboto, system-ui, sans-serif';
  c.lineWidth = 1;
  let yt;
  if (logy) { yt = []; for (let e = Math.floor(ly0); e <= Math.ceil(ly1); e++) if (e >= ly0 - 1e-9 && e <= ly1 + 1e-9) yt.push(10 ** e); }
  else yt = niceTicks(y0, y1, 4);
  c.textAlign = 'right'; c.textBaseline = 'middle';
  for (const v of yt) {
    const y = Math.round(sy(v)) + 0.5;
    c.strokeStyle = '#262626'; c.beginPath(); c.moveTo(L, y); c.lineTo(L + pw, y); c.stroke();
    if (!compact) { c.fillStyle = '#9a9a9a'; c.fillText(fmtTick(v), L - 5, y); }
  }
  c.textAlign = 'center'; c.textBaseline = 'top';
  c.fillStyle = '#9a9a9a';
  const xt = niceTicks(x0, x1, compact ? 3 : 5);
  if (!compact) for (const v of xt) c.fillText(fmtTick(v), sx(v), T + ph + 4);
  c.strokeStyle = '#3a3a3a';
  c.beginPath(); c.moveTo(L + 0.5, T); c.lineTo(L + 0.5, T + ph + 0.5); c.lineTo(L + pw, T + ph + 0.5); c.stroke();
  return { c, sx, sy, L, T, pw, ph };
}

function line(a, xs, ys) {
  a.c.beginPath();
  xs.forEach((x, i) => i ? a.c.lineTo(a.sx(x), a.sy(ys[i])) : a.c.moveTo(a.sx(x), a.sy(ys[i])));
  a.c.stroke();
}

// Reference: reporter intensities through one average cell cycle (each phase at its mean duration)
function drawTrace() {
  const tc = traceChart;
  if (!tc.ctx || tc.h < 40) return;
  const rep = REPORTERS[P.reporter], T = [0, 1, 2, 3].map(p => P['T' + p]), tot = T.reduce((a, b) => a + b, 0);
  const a = axes(tc, 0, tot, 0, 1.15, { compact: true });
  const c = a.c;
  // state at time τ through the cycle
  const state = tau => {
    let p = 0, s0 = 0;
    while (p < NPH - 1 && tau >= s0 + T[p]) { s0 += T[p]; p++; }
    const f = Math.min(1, Math.max(1e-3, (tau - s0) / T[p]));
    return { p, f, m: p === NPH - 1 && f >= M_FRAC, sc: tau / tot };
  };
  const N = 300, ts = Array.from({ length: N + 1 }, (_, i) => tot * i / N), st = ts.map(state);
  // Gaussian smoothing (σ ≈ 0.5 h) so the traces look like measured intensity time courses
  const sig = 0.25 / (tot / N), half = Math.ceil(3 * sig);
  const ker = Array.from({ length: 2 * half + 1 }, (_, i) => Math.exp(-(((i - half) / sig) ** 2) / 2));
  const smooth = ys => ys.map((_, i) => {
    let sw = 0, sv = 0;
    for (let k = -half; k <= half; k++) { const j = Math.min(N, Math.max(0, i + k)), w = ker[k + half]; sw += w; sv += w * ys[j]; }
    return sv / sw;
  });
  const curve = (ys, col, w, dash) => {
    c.strokeStyle = col; c.lineWidth = w; c.lineJoin = 'round'; c.lineCap = 'round'; c.setLineDash(dash || []);
    line(a, ts, smooth(ys));
  };
  for (let k = 0; k < rep.ch.length; k++) {
    if (rep.cilia && k === 2) continue;   // Arl13b channel carries only the cilium, drawn below
    curve(st.map(q => rep.fn(q.p, q.f, false, q.m, q.sc)[k] || 0), css(rep.ch[k]), 2.2);
  }
  // mean cilium length through the cycle, as a fraction of the longest (cells differ in onset, so it ramps up in late G1)
  if (rep.cilia) {
    const ons = Array.from({ length: 71 }, (_, k) => 0.15 + 0.01 * k), wts = ons.map(on => Math.exp(-0.5 * ((on - CIL_ON) / CIL_ON_SD) ** 2));
    const wsum = wts.reduce((x, y) => x + y, 0);
    const Lm = st.map(q => ons.reduce((sum, on, k) => sum + wts[k] * ciliumLength(q.sc, on, 1, false, q.m), 0) / wsum);
    const mx = Math.max(...Lm) || 1;
    curve(Lm.map(v => 0.92 * v / mx), css(RGB.cer), 1.8, [4, 3]);
  }
  c.setLineDash([]); c.lineWidth = 1;
}

function drawCharts() {
  drawTrace();
  if (!charts.cPop.ctx) return;
  const ts = series.map(s => s.t);
  const tEnd = Math.max(1, ts.length ? ts[ts.length - 1] : 1);
  // Population
  {
    const nMax = Math.max(10, ...series.map(s => s.n)) * 1.05;
    const a = axes(charts.cPop, 0, tEnd, P.logy ? 1 : 0, nMax, { logy: P.logy });
    if (series.length) {
      const n0 = series[0].n, tt = Array.from({ length: 61 }, (_, k) => tEnd * k / 60);
      a.c.save(); a.c.beginPath(); a.c.rect(a.L, a.T, a.pw, a.ph); a.c.clip();
      a.c.setLineDash([4, 4]); a.c.strokeStyle = '#9a9a9a';
      line(a, tt, tt.map(x => n0 * Math.exp(TH_.lambda * x)));
      a.c.restore();
    }
    a.c.strokeStyle = '#4f9cf0'; a.c.lineWidth = 2;
    line(a, ts, series.map(s => s.n));
  }
  // Phase fractions
  {
    const a = axes(charts.cPhase, 0, tEnd, 0, 1);
    for (let p = 0; p < NPH; p++) {
      a.c.strokeStyle = PHASE_CSS[p];
      a.c.setLineDash([4, 4]); a.c.lineWidth = 1;
      line(a, [0, tEnd], [TH_.frac[p], TH_.frac[p]]);
      a.c.setLineDash([]); a.c.lineWidth = 2;
      line(a, ts, series.map(s => s.f[p]));
    }
  }
  // Cycle-time histogram
  {
    const xmax = TH_.tmax, bins = 36, bw = xmax / bins;
    const counts = new Array(bins).fill(0);
    for (const v of cycleTimes) { const b = Math.floor(v / bw); if (b >= 0 && b < bins) counts[b]++; }
    const dens = counts.map(c => cycleTimes.length ? c / (cycleTimes.length * bw) : 0);
    let pmax = 0; for (const v of TH_.pdf) if (v > pmax) pmax = v;
    const ymax = Math.max(pmax, ...dens) * 1.1 || 0.1;
    const a = axes(charts.cHist, 0, xmax, 0, ymax);
    a.c.fillStyle = 'rgba(79,156,240,0.5)';
    dens.forEach((d, b) => {
      if (!d) return;
      const x0 = a.sx(b * bw), x1 = a.sx((b + 1) * bw);
      a.c.fillRect(x0 + 0.5, a.sy(d), Math.max(1, x1 - x0 - 1), a.sy(0) - a.sy(d));
    });
    a.c.strokeStyle = '#f0f0f0'; a.c.lineWidth = 1.5;
    line(a, TH_.pdfT, Array.from(TH_.pdf));
    if (!cycleTimes.length) {
      a.c.fillStyle = '#9a9a9a'; a.c.textAlign = 'center'; a.c.textBaseline = 'middle';
      a.c.fillText('waiting for first complete cycles…', a.L + a.pw / 2, a.T + a.ph / 2);
    }
  }
}

/* ---------------- main loop & UI ---------------- */
let running = true, frame = 0;
const playBtn = document.getElementById('play');

let lastTs = null, stepDebt = 0, viewDirty = true;
for (const ev of ['input', 'change', 'click', 'keydown']) document.addEventListener(ev, () => { viewDirty = true; });
function loop(ts) {
  // advance simulated time at SPEEDS[P.speedIdx] h per real second, independent of refresh rate
  const dtReal = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);   // cap catch-up after tab switches
  lastTs = ts;
  if (running) {
    stepDebt += SPEEDS[P.speedIdx] * dtReal / DT;
    const nSteps = Math.floor(stepDebt);
    stepDebt -= nSteps;
    for (let k = 0; k < nSteps && !pauseRequest; k++) step();
    if (pauseRequest) { pauseRequest = false; togglePlay(); }
    viewDirty = true;
  }
  // while paused, redraw only after something changes (a control, a click, a key, a resize)
  if (viewDirty) {
    render();
    if (running ? frame % 10 === 0 : true) { updateStats(); drawCharts(); }
    viewDirty = running;
  }
  frame++;
  requestAnimationFrame(loop);
}

function togglePlay() {
  running = !running;
  playBtn.innerHTML = running ? '&#10074;&#10074; Pause' : '&#9654; Play';
}
playBtn.addEventListener('click', togglePlay);
document.addEventListener('keydown', e => {
  if (e.key !== ' ' || (e.target.closest && e.target.closest('input, select, textarea, button'))) return;
  e.preventDefault(); togglePlay();
});
document.getElementById('reset').addEventListener('click', () => { reset(); updateStats(); });
view.addEventListener('click', e => {
  const rect = view.getBoundingClientRect();
  let u = (e.clientX - rect.left) / rect.width, v = (e.clientY - rect.top) / rect.height;
  if (P.split) { u = (u * 2) % 1; v = (v * 2) % 1; }   // any montage panel maps to the same field
  const x = u * W, y = v * H;
  const i = addCell(clamp(x, P.R, W - P.R), clamp(y, P.R, H - P.R), 0, 0, t);
  if (i >= 0 && rec.on) ID[i] = newTrack(String(++rec.nFounders), 1, null);   // a cell you add is always tracked
});
window.addEventListener('resize', () => { sizeView(); sizeCharts(); drawCharts(); viewDirty = true; });

buildControls();
FBM = fitFBM(P.hurst); computeTheory();   // needed by any starting condition set from the URL, which restarts the run
// Any control can be set from the URL, e.g. ?reporter=qucci&layout=wound, so other pages can link to a set-up
if (new URLSearchParams(location.search).get('split') === '1') P.split = true;
for (const [k, v] of new URLSearchParams(location.search)) {
  const e = inputs[k];
  if (!e || !(k in P)) continue;
  if (e.inp.type === 'checkbox') { P[k] = v !== '0' && v !== 'false'; e.inp.checked = P[k]; }
  else if (e.inp.tagName === 'SELECT') { if ([...e.inp.options].some(o => o.value === v)) { P[k] = v; e.inp.value = v; } }
  else if (Number.isFinite(+v)) { P[k] = +v; e.inp.value = v; e.inp.dispatchEvent(new Event('input')); }
}
document.getElementById('phaseLegend').innerHTML = PHASE_NAMES
  .map((nm, p) => `<span style="color:${PHASE_CSS[p]}">${nm}</span>`).join(' · ') + ' · dashed: theory';
updateReporterUI();
updateRecUI();
FBM = fitFBM(P.hurst);
sizeView();
sizeCharts();
computeTheory();
reset();
updateStats();
sizeCharts();   // again, now that the stats panel has its real height
drawCharts();
requestAnimationFrame(loop);
