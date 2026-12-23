// Families of periodic orbits of the CR3BP: controls, plots and the 3D view.
import * as K from "./cr3bp.js";
import { View3D } from "./view3d.js";
import { findConnections } from "./connections.js";

// MATLAB's parula, sampled from the colour bars of the thesis figures (64 steps)
const PARULA = [[0.2431,0.1529,0.6745],[0.2510,0.1686,0.7216],[0.2588,0.1843,0.7608],[0.2667,0.2000,0.8078],[0.2706,0.2196,0.8471],[0.2745,0.2392,0.8784],[0.2784,0.2588,0.9020],[0.2824,0.2824,0.9255],[0.2824,0.3059,0.9451],[0.2824,0.3255,0.9608],[0.2784,0.3490,0.9725],[0.2745,0.3686,0.9843],[0.2667,0.3922,0.9922],[0.2549,0.4157,0.9961],[0.2392,0.4392,0.9961],[0.2196,0.4627,0.9922],[0.1922,0.4902,0.9882],[0.1843,0.5098,0.9765],[0.1804,0.5333,0.9647],[0.1765,0.5529,0.9490],[0.1647,0.5725,0.9333],[0.1529,0.5922,0.9216],[0.1451,0.6078,0.9098],[0.1373,0.6235,0.8941],[0.1255,0.6392,0.8706],[0.1098,0.6549,0.8431],[0.0863,0.6706,0.8157],[0.0549,0.6824,0.7843],[0.0235,0.6941,0.7529],[0.0078,0.7059,0.7255],[0.0196,0.7176,0.6941],[0.0588,0.7255,0.6627],[0.1020,0.7529,0.7098],[0.1529,0.7451,0.6039],[0.1922,0.7529,0.5647],[0.2353,0.7608,0.5255],[0.2784,0.7647,0.4863],[0.3333,0.7686,0.4431],[0.3961,0.7686,0.4000],[0.4627,0.7647,0.3608],[0.5294,0.7569,0.3216],[0.5882,0.7490,0.2902],[0.6431,0.7412,0.2588],[0.6941,0.7333,0.2275],[0.7451,0.7255,0.1961],[0.7922,0.7176,0.1686],[0.8353,0.7098,0.1451],[0.8157,0.7490,0.1529],[0.9098,0.7020,0.1490],[0.9451,0.7098,0.1569],[0.9725,0.7294,0.1608],[0.9922,0.7569,0.1569],[0.9961,0.7882,0.1490],[0.9882,0.8196,0.1373],[0.9765,0.8510,0.1255],[0.9647,0.8784,0.1137],[0.9569,0.9098,0.0980],[0.9569,0.9373,0.0863],[0.9608,0.9647,0.0784],[0.9725,0.9765,0.0784],[0.9765,0.9804,0.0824],[0.9765,0.9804,0.0824],[0.9765,0.9804,0.0824],[0.9765,0.9804,0.0824]];
const parula = (t) => { const x = Math.max(0, Math.min(1, t)) * (PARULA.length - 1), i = Math.min(PARULA.length - 2, Math.floor(x)), f = x - i;
  return [0, 1, 2].map((k) => PARULA[i][k] * (1 - f) + PARULA[i + 1][k] * f); };
// the families use all of parula, each colour darkened in linear light until its luminance is at most
// 0.30, so that the yellow end becomes an olive gold that stays visible on white
const famColor = (t) => {
  const lin = parula(t).map((v) => (v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4));
  const L = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2], k = Math.min(1, 0.30 / L);
  return lin.map((v) => (v * k <= 0.0031308 ? 12.92 * v * k : 1.055 * (v * k) ** (1 / 2.4) - 0.055));
};

// Families the page shows in part, or whose lines are spaced along one initial condition (the one the
// continuation stepped): the northern L1 halo family stops at orbit 283, the last one that stays above
// the lunar surface (9 km at perilune; orbit 284 passes 19 km below it). Its CSV table has all 739.
const SHOW = {
  "MOON/halo-l1": { last: 283, by: 2, lines: 48,
    note: "Shown up to orbit 283, the last one that stays above the lunar surface; the CSV table has all 739 orbits of the family." },
};
const css = (c) => `rgb(${c.map((v) => Math.round(v * 255)).join(",")})`;

const $ = (id) => document.getElementById(id);
const SVGNS = "http://www.w3.org/2000/svg";
const el = (tag, attrs = {}, parent) => { const e = document.createElementNS(SVGNS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); if (parent) parent.appendChild(e); return e; };
const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
const GROUP_NAME = { Lyapunov: "Lyapunov", Halo: "Halo", Axial: "Axial", Vertical: "Vertical", DRO: "Around the Moon", DPO: "Around the Moon", LPO: "Around the Moon" };
const EPS = 1e-6, N_MAN = 30;

const state = { sys: "MOON", fam: "lyapunov-l1", i: 0, view: "3d", drag: "rotate", br: "all", family: true, zvc: true, man: false, conn: false };
let INDEX = null, FAM = null, orbit = null, playing = false, manGen = 0, famGeo = null, connGen = 0, connFrame = false;
const cache = new Map();

/* ------------------------------------------------------------ formatting */
const sup = (n) => String(n).replace(/-/g, "−");
function sci(v, d = 2) {
  if (!isFinite(v)) return "–";
  if (v === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(v)));
  if (e >= -2 && e < 4) return v.toPrecision(d + 1).replace("-", "−");
  const m = v / 10 ** e;
  return `${m.toFixed(d - 1).replace("-", "−")} × 10<sup>${sup(e)}</sup>`;
}
const fix = (v, d) => v.toFixed(d).replace("-", "−");
const fmtNu = (n) => n.im ? `${fix(n.re, 4)} ± ${fix(Math.abs(n.im), 4)}i` : (Math.abs(n.re) >= 1e4 ? sci(n.re, 4) : n.re.toPrecision(6).replace("-", "−"));

/* ------------------------------------------------------------ data */
async function getFamily(sys, id) {
  const key = `${sys}/${id}`;
  if (!cache.has(key)) cache.set(key, fetch(`data/${sys.toLowerCase()}/${id}.json`).then((r) => r.json()).then((d) => {
    const show = SHOW[key];
    if (show && show.last < d.n) {
      const m = show.last;
      d.n = m; d.X0 = d.X0.slice(0, 6 * m); d.C = d.C.slice(0, m); d.T = d.T.slice(0, m); d.stab = d.stab.slice(0, 3 * m); d.ab = d.ab.slice(0, 2 * m);
    }
    // stability indices from the stored alpha and beta (real parts): 2 nu solves s^2 + alpha s + beta - 2 = 0
    d.nu = [];
    for (let k = 0; k < d.n; k++) {
      const a = d.ab[2 * k], b = d.ab[2 * k + 1], disc = a * a - 4 * (b - 2);
      if (disc >= 0) { const q = -0.5 * (a + Math.sign(a || 1) * Math.sqrt(disc)); const s = [q / 2, q !== 0 ? (b - 2) / q / 2 : 0].sort((x, y) => x - y); d.nu.push(s); }
      else d.nu.push([-a / 4, -a / 4]);
    }
    d.Tdays = d.T.map((t) => t * INDEX.systems[sys].tu_s / 86400);
    return d;
  }));
  return cache.get(key);
}

/* ------------------------------------------------------------ plots */
function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n + 0.5);
  const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : +v.toPrecision(12));
  return out;
}
const symlog = (v) => Math.sign(v) * Math.log10(1 + Math.abs(v));
const unsym = (u) => Math.sign(u) * (10 ** Math.abs(u) - 1);
function symTicks(lo, hi) {
  const out = [0];
  for (let e = 0; e <= 8; e++) { const v = 10 ** e; if (v <= hi) out.push(v); if (-v >= lo) out.push(-v); }
  return out.sort((a, b) => a - b);
}
const SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
const fmtTick = (v) => {
  const a = Math.abs(v);
  if (a === 0 || (a >= 1e-3 && a < 1e5)) return String(+v.toPrecision(6)).replace("-", "−");
  const e = Math.floor(Math.log10(a) + 1e-9), m = +(v / 10 ** e).toPrecision(3);
  const p = "10" + String(e).split("").map((c) => SUP[c]).join("");
  return (Math.abs(m) === 1 ? (m < 0 ? "−" : "") : `${String(m).replace("-", "−")}×`) + p;
};

class Plot {
  constructor(svg, opt) {
    this.svg = svg; this.opt = opt; this.tip = svg.parentElement.querySelector(".tip");
    this.W = 380; this.H = 300; this.m = { l: 58, r: 12, t: 10, b: 42 };
    svg.addEventListener("pointermove", (e) => this.hover(e));
    svg.addEventListener("pointerleave", () => { this.tip.style.display = "none"; this.hl?.setAttribute("visibility", "hidden"); });
    svg.addEventListener("click", (e) => { const k = this.nearest(e); if (k >= 0) opt.onPick(k); });
  }
  // data: {x: [], ys: [[...], ...], colors: [...], xlab, ylab, ylog, xr, yr, extra(g, X, Y)}
  draw(d) {
    this.d = d;
    const { W, H, m } = this, s = this.svg; s.innerHTML = "";
    const fy = d.ylog ? symlog : (v) => v;
    let [x0, x1] = d.xr || [Math.min(...d.x), Math.max(...d.x)];
    let yv = d.ys.flat().filter(isFinite).map(fy);
    let [y0, y1] = d.yr ? d.yr.map(fy) : [Math.min(...yv), Math.max(...yv)];
    if (x1 - x0 < 1e-12) { x0 -= 0.5; x1 += 0.5; } if (y1 - y0 < 1e-12) { y0 -= 0.5; y1 += 0.5; }
    if (!d.xr) { const p = (x1 - x0) * 0.04; x0 -= p; x1 += p; }
    if (!d.yr) { const p = (y1 - y0) * 0.06; y0 -= p; y1 += p; }
    const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = (u) => H - m.b - (u - y0) / (y1 - y0) * (H - m.t - m.b);
    this.X = X; this.Y = (v) => Y(fy(v)); this.fy = fy;
    const g = el("g", {}, s);
    el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "none", stroke: "#d2d2d7" }, g);
    const xt = niceTicks(x0, x1, 4);
    for (const v of xt) { const x = X(v); el("line", { x1: x, x2: x, y1: H - m.b, y2: H - m.b + 4, stroke: "#86868b" }, g); el("text", { x, y: H - m.b + 16, "text-anchor": "middle" }, g).textContent = fmtTick(v); }
    const yt = d.ylog ? symTicks(unsym(y0), unsym(y1)) : niceTicks(y0, y1, 5);
    for (const v of yt) { const y = Y(fy(v)); if (y < m.t - 0.5 || y > H - m.b + 0.5) continue; el("line", { x1: m.l - 4, x2: m.l, y1: y, y2: y, stroke: "#86868b" }, g); el("text", { x: m.l - 7, y: y + 4, "text-anchor": "end" }, g).textContent = fmtTick(v); }
    const clip = el("clipPath", { id: s.id + "-clip" }, s); el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }, clip);
    const body = el("g", { "clip-path": `url(#${s.id}-clip)` }, s);
    d.extra?.(body, X, (v) => Y(fy(v)), [x0, x1, unsym(y0), unsym(y1)], d.ylog ? [unsym(y0), unsym(y1)] : [y0, y1]);
    d.ys.forEach((ys, j) => {
      let path = "", pen = false;
      ys.forEach((v, k) => { if (!isFinite(v) || !isFinite(d.x[k])) { pen = false; return; } path += `${pen ? "L" : "M"}${X(d.x[k]).toFixed(1)},${Y(fy(v)).toFixed(1)}`; pen = true; });
      el("path", { d: path, fill: "none", stroke: d.colors[j], "stroke-width": 1.6, "stroke-linejoin": "round" }, body);
    });
    el("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle", class: "axl" }, s).innerHTML = d.xlab;
    const yl = el("text", { x: 14, y: (m.t + H - m.b) / 2, "text-anchor": "middle", class: "axl", transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, s); yl.innerHTML = d.ylab;
    this.marks = d.ys.map((_, j) => el("circle", { r: 5, fill: d.colors[j], stroke: "#fff", "stroke-width": 1.5 }, s));
    this.hl = el("circle", { r: 4, fill: "none", stroke: "#1d1d1f", "stroke-width": 1.2, visibility: "hidden" }, s);
    this.mark(state.i);
  }
  mark(k) {
    if (!this.d) return;
    this.d.ys.forEach((ys, j) => { const v = ys[k], x = this.d.x[k], c = this.marks[j];
      if (!isFinite(v) || !isFinite(x)) { c.setAttribute("visibility", "hidden"); return; }
      const X = this.X(x), Y = this.Y(v), m = this.m, inside = X >= m.l && X <= this.W - m.r && Y >= m.t && Y <= this.H - m.b;
      c.setAttribute("visibility", inside ? "visible" : "hidden"); c.setAttribute("cx", X); c.setAttribute("cy", Y); });
  }
  nearest(e) {
    if (!this.d) return -1;
    const r = this.svg.getBoundingClientRect(), sx = (e.clientX - r.left) / r.width * this.W, sy = (e.clientY - r.top) / r.height * this.H;
    let best = -1, bd = 14 * 14;
    const { x, ys } = this.d;
    for (let k = 0; k < x.length; k++) for (const s of ys) {
      const v = s[k]; if (!isFinite(v)) continue;
      const dx = this.X(x[k]) - sx, dy = this.Y(v) - sy, dd = dx * dx + dy * dy;
      if (dd < bd) { bd = dd; best = k; }
    }
    return best;
  }
  hover(e) {
    const k = this.nearest(e);
    if (k < 0) { this.tip.style.display = "none"; this.hl.setAttribute("visibility", "hidden"); return; }
    const s = this.d.ys.map((ys) => ys[k]).find(isFinite);
    const X = this.X(this.d.x[k]), Y = this.Y(s), r = this.svg.getBoundingClientRect();
    this.hl.setAttribute("cx", X); this.hl.setAttribute("cy", Y); this.hl.setAttribute("visibility", "visible");
    this.tip.innerHTML = this.opt.tip(k);
    this.tip.style.left = `${X / this.W * r.width}px`; this.tip.style.top = `${Y / this.H * r.height}px`; this.tip.style.display = "block";
  }
}

const tipText = (k) => `<b>Orbit ${k + 1}</b><br>C = ${FAM.C[k].toFixed(6)}<br>T = ${FAM.Tdays[k].toFixed(3)} days`;
const plots = {
  per: new Plot($("p-per"), { onPick: select, tip: tipText }),
  stab: new Plot($("p-stab"), { onPick: select, tip: (k) => `${tipText(k)}<br>ν₁ = ${FAM.nu[k][0].toPrecision(5)}, ν₂ = ${FAM.nu[k][1].toPrecision(5)}` }),
  br: new Plot($("p-br"), { onPick: select, tip: (k) => `${tipText(k)}<br>α = ${FAM.ab[2 * k].toPrecision(5)}, β = ${FAM.ab[2 * k + 1].toPrecision(5)}` }),
};

// Bifurcation lines of the Broucke diagram: a multiplier exp(2 pi i p/q) gives beta = 2 - s^2 - alpha s, s = 2 cos(2 pi p/q)
const BROUCKE = [
  { name: "Tangent", s: 2, color: "#0072bd" }, { name: "Period doubling", s: -2, color: "#d95319" },
  { name: "Period tripling", s: -1, color: "#edb120" }, { name: "Period quadrupling", s: 0, color: "#7e2f8e" },
  { name: "Period quintupling", s: 2 * Math.cos(2 * Math.PI / 5), s2: 2 * Math.cos(4 * Math.PI / 5), color: "#6e6e73" },
];
$("br-legend").innerHTML = BROUCKE.map((b) => `<span><i style="background:${b.color}"></i>${b.name}</span>`).join("") + `<span><i style="background:#a2142f"></i>Secondary Hopf</span>`;

function drawPlots() {
  const sys = INDEX.systems[state.sys];
  plots.per.draw({ x: FAM.C, ys: [FAM.Tdays], colors: ["#1d1d1f"], xlab: '<tspan class="m">C</tspan>', ylab: "Period (days)" });
  plots.stab.draw({ x: FAM.C, ys: [FAM.nu.map((v) => v[0]), FAM.nu.map((v) => v[1])], colors: ["#0072bd", "#d95319"], ylog: true,
    xlab: '<tspan class="m">C</tspan>', ylab: '<tspan class="m">ν</tspan>',
    extra: (g, X, Y, box) => { for (const v of [-1, 1]) el("line", { x1: X(box[0]), x2: X(box[1]), y1: Y(v), y2: Y(v), stroke: "#86868b", "stroke-dasharray": "3 3" }, g); } });
  const a = FAM.ab.filter((_, i) => i % 2 === 0), b = FAM.ab.filter((_, i) => i % 2 === 1);
  let xr, yr;
  if (state.br === "zoom") { xr = [-5, 5]; yr = [-3, 7]; }
  else {
    const fin = (v) => v.filter(isFinite);
    xr = [Math.min(-5, ...fin(a)), Math.max(5, ...fin(a))]; yr = [Math.min(-3, ...fin(b)), Math.max(7, ...fin(b))];
    const px = (xr[1] - xr[0]) * 0.05, py = (yr[1] - yr[0]) * 0.06; xr = [xr[0] - px, xr[1] + px]; yr = [yr[0] - py, yr[1] + py];
  }
  plots.br.draw({ x: a, ys: [b], colors: ["#1d1d1f"], xr, yr, xlab: '<tspan class="m">α</tspan>', ylab: '<tspan class="m">β</tspan>',
    extra: (g, X, Y) => {
      // linearly stable region: both s real with |s| < 2
      let poly = "";
      const N = 80; for (let k = 0; k <= N; k++) { const al = -4 + 8 * k / N; poly += `${k ? "L" : "M"}${X(al)},${Y(al * al / 4 + 2)}`; }
      poly += `L${X(0)},${Y(-2)}Z`;
      el("path", { d: poly, fill: "#e6eff8" }, g);
      for (const l of BROUCKE) for (const s of [l.s, l.s2].filter((v) => v !== undefined))
        el("line", { x1: X(xr[0]), y1: Y(2 - s * s - xr[0] * s), x2: X(xr[1]), y2: Y(2 - s * s - xr[1] * s), stroke: l.color, "stroke-width": 1 }, g);
      let p = ""; const M = 200; for (let k = 0; k <= M; k++) { const al = xr[0] + (xr[1] - xr[0]) * k / M; p += `${k ? "L" : "M"}${X(al).toFixed(1)},${Y(al * al / 4 + 2).toFixed(1)}`; }
      el("path", { d: p, fill: "none", stroke: "#a2142f", "stroke-width": 1 }, g);
    } });
  void sys;
}

/* ------------------------------------------------------------ 3D */
const view = new View3D($("view"), $("labels"));

function familyGeometry() {
  // about 36 orbits spread evenly along the family (or along one initial condition), coloured by C
  const show = SHOW[`${state.sys}/${state.fam}`] || {}, n = FAM.n, m = Math.min(n, show.lines || 36);
  let idx;
  if (show.by !== undefined) {           // the orbit closest to each of m evenly spaced values of X0[by]
    const v = Array.from({ length: n }, (_, k) => FAM.X0[6 * k + show.by]), lo = v[0], hi = v[n - 1];
    idx = [...new Set(Array.from({ length: m }, (_, j) => {
      const target = lo + (hi - lo) * j / (m - 1);
      let best = 0; for (let k = 1; k < n; k++) if (Math.abs(v[k] - target) < Math.abs(v[best] - target)) best = k;
      return best;
    }))];
  } else idx = [...new Set(Array.from({ length: m }, (_, j) => Math.round(j * (n - 1) / Math.max(1, m - 1))))];
  const [c0, c1] = [Math.min(...FAM.C), Math.max(...FAM.C)];
  const lines = [], lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const k of idx) {
    const X0 = FAM.X0.slice(6 * k, 6 * k + 6), T = FAM.T[k];
    const sol = K.dop853((y, dy) => K.rhs6(FAM.mu, y, dy), 6, 0, X0, T, { rtol: 1e-10, atol: 1e-12, record: true, maxStep: T / 120 });
    const yT = sol.y; const clos = Math.hypot(...[0, 1, 2, 3, 4, 5].map((i) => yT[i] - X0[i]));
    if (!(clos < 1e-2)) continue;                 // skip an orbit that does not come back to its start
    const pts = new Float32Array(sol.rec.y.length * 3);
    sol.rec.y.forEach((y, i) => { for (let a = 0; a < 3; a++) { pts[3 * i + a] = y[a]; lo[a] = Math.min(lo[a], y[a]); hi[a] = Math.max(hi[a], y[a]); } });
    lines.push({ pts, color: famColor((FAM.C[k] - c0) / (c1 - c0 || 1)) });
  }
  const c = [0, 1, 2].map((a) => (lo[a] + hi[a]) / 2);
  const r = 0.5 * Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
  return { lines, c, r, c0, c1 };
}

function zvcBox() {
  const { c, r } = famGeo, h = Math.max(r * 3.5, 0.04);
  return [c[0] - h, c[0] + h, c[1] - h, c[1] + h];
}

/* ------------------------------------------------------------ selection */
function updateSliderFill() { const s = $("slider"); s.style.setProperty("--p", `${(s.value - s.min) / (s.max - s.min || 1) * 100}%`); }

let pending = null;
function select(k) {
  state.i = Math.max(0, Math.min(FAM.n - 1, k | 0));
  $("slider").value = state.i; $("num").value = state.i + 1; updateSliderFill();
  if (!pending) pending = requestAnimationFrame(() => { pending = null; compute(); });
}

function compute() {
  const k = state.i, sys = INDEX.systems[state.sys];
  const X0 = FAM.X0.slice(6 * k, 6 * k + 6), T = FAM.T[k];
  orbit = K.propagateOrbit(FAM.mu, X0, T, FAM.group, { samples: N_MAN });
  orbit.X0 = X0; orbit.T = T;
  view.setOrbit(orbit.states, orbit.times, famGeo.r);
  if (state.zvc) view.setZVC(FAM.C[k], zvcBox());
  for (const p of Object.values(plots)) p.mark(k);

  $("r-C").textContent = FAM.C[k].toPrecision(12);
  $("r-T").textContent = FAM.Tdays[k].toFixed(4);
  $("r-Tu").innerHTML = `days, <span class="math">T</span> = ${T.toFixed(6)}`;
  const lamMax = orbit.nu.reduce((m, n) => { const s = { re: 2 * n.re, im: 2 * n.im };
    // multipliers solve lambda^2 - s lambda + 1 = 0
    const dr = s.re * s.re - s.im * s.im - 4, di = 2 * s.re * s.im, mod = Math.hypot(dr, di), sr = Math.sqrt((mod + dr) / 2), si = Math.sign(di || 1) * Math.sqrt(Math.max(0, (mod - dr) / 2));
    const l1 = Math.hypot((s.re + sr) / 2, (s.im + si) / 2), l2 = Math.hypot((s.re - sr) / 2, (s.im - si) / 2);
    return Math.max(m, l1, l2); }, 0);
  $("r-lam").innerHTML = lamMax < 1 + 1e-6 ? "1 (stable)" : (lamMax >= 1e4 ? sci(lamMax, 3) : lamMax.toPrecision(5));
  $("r-nu").innerHTML = orbit.nu.map(fmtNu).join(", &nbsp;");
  $("r-clos").innerHTML = sci(orbit.closure, 2);
  $("kv-clos").classList.toggle("warn", orbit.closure > 1e-3);
  const alt1 = orbit.minR1 * sys.d_km - sys.r1_km, alt2 = orbit.minR2 * sys.d_km - sys.r2_km;
  const near = alt1 / sys.r1_km < alt2 / sys.r2_km ? [sys.primary, alt1] : [sys.secondary, alt2];
  $("r-cak").textContent = `Closest approach to ${near[0] === "Earth" || near[0] === "Moon" ? "the " + near[0] : near[0]}`;
  $("r-ca").textContent = near[1] < 0 ? "inside" : Math.round(near[1]).toLocaleString("en-US");
  $("kv-ca").classList.toggle("warn", near[1] < 0);

  const st = [];
  if (orbit.closure > 1e-3) st.push(`After one period this orbit misses its initial state by ${sci(orbit.closure, 1).replace(/<[^>]+>/g, (m) => m)}. It is still periodic, since it crosses its plane of symmetry at half period, but it is so unstable that the last digits of its stored state grow past 10<sup>−3</sup> in one period.`);
  if (near[1] < 0) st.push(`The orbit passes inside ${near[0] === "Moon" || near[0] === "Earth" ? "the " + near[0] : near[0]}: the model treats the primaries as point masses.`);
  orbit.unstable = K.unstableDirection(orbit.M, orbit);
  const manOK = orbit.unstable && Math.abs(orbit.unstable.lambda) > 1.0001 && orbit.closure < 1e-3;
  setSwitch("t-man", manOK, state.man);
  if (!orbit.unstable) st.push(orbit.complex ? "Its multipliers form a complex quadruplet (complex instability), so it has no real unstable direction to draw manifolds from." : "The orbit is linearly stable: it has no stable and unstable manifolds.");
  $("status").innerHTML = st.join(" ");

  const fmt = (v) => (v === 0 ? "0" : String(v));
  $("ic").textContent = `mu = ${FAM.mu};   % ${sys.name}\nX0 = [${X0.map(fmt).join(", ")}];   % x y z vx vy vz\nT  = ${T};   % ${FAM.Tdays[k].toFixed(4)} days\nC  = ${FAM.C[k]};   % ${FAM.name}, orbit ${k + 1} of ${FAM.n}`;
  history.replaceState(null, "", `#${state.sys.toLowerCase()}/${state.fam}/${k + 1}`);

  view.setManifolds([], []);
  manGen++;
  if (state.man && manOK && !playing) drawManifolds(manGen);

  // homoclinic connections, for the Lyapunov orbits of L1 and L2 (chapter 4 of the thesis)
  const connOK = FAM.group === "Lyapunov" && (FAM.L === 1 || FAM.L === 2) && manOK;
  setSwitch("t-conn", connOK, state.conn);
  view.setConnections([]);
  connGen++;
  if (state.conn && connOK) {
    if (!playing) drawConnections(connGen);
    else clearConnections("Paused while the family runs.");
  } else $("conn-panel").hidden = true;
}

// a switch that does nothing for this orbit is greyed out and shown off; it comes back as the visitor left it
function setSwitch(id, ok, on) {
  const t = $(id);
  t.disabled = !ok; t.checked = ok && on;
  t.closest(".tog").classList.toggle("dis", !ok);
}

/* ------------------------------------------------------------ homoclinic connections */
const CONN_COLORS = ["#1f9e3a", "#cc22cc", "#1a9fe0", "#7e2f8e", "#e07b00", "#8c6d00", "#127a7a", "#a0303a"];
const CONN_EXAMPLES = [
  { fam: "lyapunov-l1", C: 3.182, label: "L<sub>1</sub>, <span class=\"math\">C</span> = 3.182" },
  { fam: "lyapunov-l2", C: 3.165, label: "L<sub>2</sub>, <span class=\"math\">C</span> = 3.165" },
  { fam: "lyapunov-l1", C: 3.12, label: "L<sub>1</sub>, <span class=\"math\">C</span> = 3.12" },
  { fam: "lyapunov-l2", C: 3.1, label: "L<sub>2</sub>, <span class=\"math\">C</span> = 3.1" },
];
const hexRGB = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16) / 255);

function clearConnections(msg) {
  $("conn-panel").hidden = !state.conn;
  $("conn-status").innerHTML = msg || "";
  $("conn-list").innerHTML = "";
  for (const id of ["p-sec", "p-far"]) $(id).innerHTML = "";
  for (const id of ["c-sec", "c-far"]) $(id).innerHTML = "";
  connAbout();
}

function connAbout() {
  const S = INDEX.systems[state.sys], far = FAM.L === 2 ? "exterior" : "interior";
  $("conn-about").innerHTML = `A homoclinic connection leaves the orbit along its unstable manifold <span class="math">W</span><sup>u</sup> and comes back along its stable manifold
    <span class="math">W</span><sup>s</sup>, with no burn. The page starts ${CONN_N} trajectories of <span class="math">W</span><sup>u</sup> 10<sup>−6</sup> away from the orbit and cuts them with the plane
    <span class="math">x</span> = 1 − <span class="math">μ</span> through the ${S.secondary} (branch towards the ${S.secondary}, first and second crossing) and with the plane
    <span class="math">y</span> = 0 at <span class="math">x</span> &lt; 0 (other branch, first crossing, in the ${far} region). <span class="math">W</span><sup>s</sup> is the mirror image of
    <span class="math">W</span><sup>u</sup> through <span class="math">y</span> → −<span class="math">y</span>, so its cuts are those of <span class="math">W</span><sup>u</sup> reflected.
    Each crossing of the two curves is made exact by Newton's method on the two starting points along the orbit; (<span class="math">p</span>, <span class="math">q</span>) counts the
    crossings of <span class="math">W</span><sup>u</sup> and <span class="math">W</span><sup>s</sup> with the plane. Same method as in chapter 4 of the thesis.`;
}
const CONN_N = 200;

function drawConnections(gen) {
  const S = INDEX.systems[state.sys];
  clearConnections(`Looking for homoclinic connections of orbit ${state.i + 1}…`);
  const job = findConnections({ mu: FAM.mu, X0: orbit.X0, T: orbit.T, vu: orbit.unstable.v, lambda: orbit.unstable.lambda,
    radii: [S.r1_km / S.d_km, S.r2_km / S.d_km] }, { n: CONN_N });
  const step = () => {
    if (gen !== connGen) return;
    const t0 = performance.now();
    let r = { done: false };
    while (!r.done && performance.now() - t0 < 18) r = job.next();
    if (!r.done) { requestAnimationFrame(step); return; }
    showConnections(r.value);
  };
  requestAnimationFrame(step);
}

function showConnections(res) {
  const S = INDEX.systems[state.sys], far = FAM.L === 2 ? "exterior" : "interior";
  // letters as in the thesis: around the secondary first, highest crossing velocity first
  const sec = res.connections.filter((c) => c.key === "secondary").sort((a, b) => b.point[1] - a.point[1]);
  const fr = res.connections.filter((c) => c.key === "far");
  const letters = (i) => { let t = ""; for (i++; i > 0; i = Math.floor((i - 1) / 26)) t = String.fromCharCode(65 + (i - 1) % 26) + t; return t; };   // A ... Z, AA ...
  const all = [...sec, ...fr].map((c, i) => ({ ...c, label: letters(i), color: CONN_COLORS[i % CONN_COLORS.length] }));
  view.setConnections(all.map((c) => {
    const pts = new Float32Array(c.pts.length * 3);
    c.pts.forEach((y, i) => { pts[3 * i] = y[0]; pts[3 * i + 1] = y[1]; pts[3 * i + 2] = y[2]; });
    return { pts, color: hexRGB(c.color) };
  }));
  const where = (c) => c.key === "secondary" ? `around the ${S.secondary}` : `${far} region${c.symmetric ? ", symmetric" : ""}`;
  $("conn-status").innerHTML = all.length
    ? `${all.length} homoclinic connection${all.length > 1 ? "s" : ""} of orbit ${state.i + 1} (<span class="math">C</span> = ${FAM.C[state.i].toFixed(4)}):`
    : `No homoclinic connections of orbit ${state.i + 1} (<span class="math">C</span> = ${FAM.C[state.i].toFixed(4)}) on these two planes: the cuts of <span class="math">W</span><sup>u</sup> and <span class="math">W</span><sup>s</sup> do not cross.`;
  const MAXLIST = 12;
  $("conn-list").innerHTML = all.slice(0, MAXLIST).map((c) => `<li><i style="background:${c.color}"></i><b>${c.label}</b><span>(${c.p},${c.q}), ${where(c)}</span></li>`).join("")
    + (all.length > MAXLIST ? `<li><i></i><b></b><span>and ${all.length - MAXLIST} more, on the map and in the view</span></li>` : "");
  const dotted = (v) => `<tspan class="m">${v === "y" ? "ẏ" : "ẋ"}</tspan>`;
  drawMap($("p-sec"), res.curves.secondary, all.filter((c) => c.key === "secondary"), ["y", dotted("y")], 0.3);
  drawMap($("p-far"), res.curves.far, all.filter((c) => c.key === "far"), ["x", dotted("x")]);
  $("c-sec").innerHTML = `Plane <span class="math">x</span> = 1 − <span class="math">μ</span>, through the ${S.secondary}: first cut of <span class="math">W</span><sup>u</sup> (blue) and second cut of <span class="math">W</span><sup>s</sup> (red).`;
  $("c-far").innerHTML = `Plane <span class="math">y</span> = 0, <span class="math">x</span> &lt; 0, in the ${far} region: first cuts of <span class="math">W</span><sup>u</sup> (blue) and <span class="math">W</span><sup>s</sup> (red).`;
  if (connFrame && all.length) {               // after the switch or an example: the connections from above, as in the thesis
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const y of [...all.flatMap((c) => c.pts), ...orbit.states]) for (let a = 0; a < 3; a++) { lo[a] = Math.min(lo[a], y[a]); hi[a] = Math.max(hi[a], y[a]); }
    const c = lo.map((v, a) => (v + hi[a]) / 2), r = 0.56 * Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    setView("xy", false); view.frame(c, r, "xy");
  }
  connFrame = false;
}

// Poincare map: the cut of W^u (blue) and of W^s (red) as curves, the connections as labelled points
function drawMap(svg, curve, conns, labels, window) {
  const W = 380, H = 300, m = { l: 58, r: 12, t: 10, b: 42 };
  svg.innerHTML = "";
  if (!curve) return;
  const pts = [...curve.U, ...curve.S].filter((p) => p && (!window || Math.abs(p[0]) <= window));
  if (pts.length < 3) {
    el("text", { x: W / 2, y: H / 2, "text-anchor": "middle" }, svg).textContent = "No crossings of this plane";
    return;
  }
  // the axes cover the bulk of the points: trajectories that graze a primary make a few very large values
  const q = (arr, f) => { const s = [...arr].sort((a, b) => a - b); return s[Math.min(s.length - 1, Math.max(0, Math.round(f * (s.length - 1))))]; };
  const rng = (i) => {                    // all points but outliers beyond 3 interquartile ranges
    const a = pts.map((p) => p[i]), q1 = q(a, 0.25), q3 = q(a, 0.75), w = 3 * (q3 - q1 || 1e-3);
    const keep = a.filter((v) => v >= q1 - w && v <= q3 + w);
    let lo = Math.min(...keep), hi = Math.max(...keep);
    for (const c of conns) { lo = Math.min(lo, c.point[i]); hi = Math.max(hi, c.point[i]); }
    const pad = (hi - lo || 1) * 0.07; return [lo - pad, hi + pad];
  };
  const [x0, x1] = rng(0), [y0, y1] = rng(1);
  const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "none", stroke: "#d2d2d7" }, svg);
  for (const v of niceTicks(x0, x1, 4)) { const x = X(v); el("line", { x1: x, x2: x, y1: H - m.b, y2: H - m.b + 4, stroke: "#86868b" }, svg); el("text", { x, y: H - m.b + 16, "text-anchor": "middle" }, svg).textContent = fmtTick(v); }
  for (const v of niceTicks(y0, y1, 5)) { const y = Y(v); el("line", { x1: m.l - 4, x2: m.l, y1: y, y2: y, stroke: "#86868b" }, svg); el("text", { x: m.l - 7, y: y + 4, "text-anchor": "end" }, svg).textContent = fmtTick(v); }
  const clip = el("clipPath", { id: svg.id + "-clip" }, svg); el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }, clip);
  const body = el("g", { "clip-path": `url(#${svg.id}-clip)` }, svg);
  for (const [P, color] of [[curve.U, "#2357c6"], [curve.S, "#d2352b"]]) {
    // one closed curve along the orbit's phase, broken where a trajectory was cut short or jumps
    const seg = []; for (let i = 0; i < P.length; i++) { const a = P[i], b = P[(i + 1) % P.length]; if (a && b) seg.push(Math.hypot(X(b[0]) - X(a[0]), Y(b[1]) - Y(a[1]))); }
    const lim = 25 * (q(seg, 0.5) || 1);
    let d = "", pen = false;
    for (let i = 0; i <= P.length; i++) {
      const a = P[i % P.length], prev = P[(i - 1 + P.length) % P.length];
      if (!a) { pen = false; continue; }
      const jump = !prev || prev[2] !== a[2] || Math.hypot(X(a[0]) - X(prev[0]), Y(a[1]) - Y(prev[1])) > lim;
      d += `${pen && !jump ? "L" : "M"}${X(a[0]).toFixed(1)},${Y(a[1]).toFixed(1)}`; pen = true;
    }
    el("path", { d, fill: "none", stroke: color, "stroke-width": 1.6, "stroke-linejoin": "round" }, body);
  }
  const taken = conns.map((c) => [X(c.point[0]), Y(c.point[1])]);   // labels keep clear of the points and of each other
  for (const c of conns) el("circle", { cx: X(c.point[0]), cy: Y(c.point[1]), r: 4.5, fill: c.color, stroke: "#fff", "stroke-width": 1.5 }, svg);
  const boxes = [];
  for (const c of conns) {
    const cx = X(c.point[0]), cy = Y(c.point[1]);
    const free = (x, y) => boxes.every(([a, b]) => Math.abs(a - x) > 11 || Math.abs(b - y) > 13) && taken.every(([a, b]) => Math.hypot(a - x - 4, b - y + 4) > 8);
    const at = [[7, -6], [7, 14], [-16, -6], [-16, 14], [7, -20], [-16, -20], [7, 28], [-16, 28]].map(([dx, dy]) => [cx + dx, cy + dy]).find(([x, y]) => free(x, y)) || [cx + 7, cy - 6];
    boxes.push(at);
    el("text", { x: at[0], y: at[1], class: "axl" }, svg).textContent = c.label;
  }
  el("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle", class: "axl" }, svg).innerHTML = `<tspan class="m">${labels[0]}</tspan>`;
  el("text", { x: 14, y: (m.t + H - m.b) / 2, "text-anchor": "middle", class: "axl", transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, svg).innerHTML = labels[1];
}

async function connExample(ex) {
  if (playing) stopPlay();
  state.conn = true; $("t-conn").checked = true; connFrame = true;
  const d = await getFamily("MOON", ex.fam);
  let k = 0; for (let i = 0; i < d.n; i++) if (Math.abs(d.C[i] - ex.C) < Math.abs(d.C[k] - ex.C)) k = i;
  if (state.sys !== "MOON") await setSystem("MOON", ex.fam, k);
  else if (state.fam !== ex.fam) await loadFamily(ex.fam, k);
  else select(k);
}

function drawManifolds(gen) {
  const sys = INDEX.systems[state.sys], mu = FAM.mu, o = orbit;
  const lam = o.unstable.lambda, T = o.T;
  const tmax = T * Math.min(6, Math.log(1 / EPS) / Math.log(Math.abs(lam)) + 1.5);
  const R1 = sys.r1_km / sys.d_km, R2 = sys.r2_km / sys.d_km, { c, r } = famGeo, bound = 2.5 * r;
  const stop = (y) => Math.hypot(y[0] + mu, y[1], y[2]) < R1 || Math.hypot(y[0] - 1 + mu, y[1], y[2]) < R2 || Math.hypot(y[0] - c[0], y[1] - c[1], y[2] - c[2]) > bound;
  const seeds = K.manifoldSeeds(o, o.unstable.v, EPS), U = [], S = [];
  let j = 0;
  $("status").textContent = "Computing the manifolds…";
  const step = () => {
    if (gen !== manGen) return;
    const t0 = performance.now();
    while (j < seeds.length && performance.now() - t0 < 24) {
      const p = K.propagateBranch(mu, seeds[j].y, tmax, stop, T / 80);
      U.push(p); S.push(K.mirrorPoints(FAM.group, p)); j++;
    }
    view.setManifolds(U, S);
    if (j < seeds.length) requestAnimationFrame(step);
    else $("status").innerHTML = `Multiplier <span class="math">λ</span> = ${Math.abs(lam) >= 1e4 ? sci(lam, 3) : String(+lam.toPrecision(5)).replace("-", "−")}: ${seeds.length} trajectories on each manifold, propagated for up to ${(tmax / T).toFixed(1)} periods.`;
  };
  requestAnimationFrame(step);
}

/* ------------------------------------------------------------ family / system */
function fillFamilies() {
  const sel = $("family"); sel.innerHTML = "";
  const groups = new Map();
  for (const f of INDEX.families.filter((f) => f.system === state.sys)) {
    const g = GROUP_NAME[f.group]; if (!groups.has(g)) groups.set(g, []); groups.get(g).push(f);
  }
  for (const [g, fs] of groups) {
    const og = document.createElement("optgroup"); og.label = g;
    for (const f of fs) { const o = document.createElement("option"); o.value = f.id; o.textContent = f.name; og.appendChild(o); }
    sel.appendChild(og);
  }
}

async function loadFamily(id, k) {
  stopPlay();
  state.fam = id; $("family").value = id;
  FAM = await getFamily(state.sys, id);
  if (FAM.system !== state.sys || FAM.id !== state.fam) return;
  famGeo = familyGeometry();
  view.setFamily(famGeo.lines); view.show("family", state.family);
  const s = $("slider"); s.max = FAM.n - 1;
  $("num").max = FAM.n; $("of").textContent = `of ${FAM.n.toLocaleString("en-US")}`;
  const show = SHOW[`${state.sys}/${id}`];
  $("fam-note").hidden = !show; $("fam-note").textContent = show ? show.note : "";
  $("c-lo").textContent = FAM.C[0].toFixed(4); $("c-hi").textContent = FAM.C[FAM.n - 1].toFixed(4);
  $("cb-lo").textContent = famGeo.c0.toFixed(3); $("cb-hi").textContent = famGeo.c1.toFixed(3);
  $("cb-g").style.background = `linear-gradient(to right, ${Array.from({ length: 13 }, (_, i) => css(famColor(i / 12))).join(",")})`;
  $("csv").href = `https://github.com/giuliomacri/CR3BP/blob/main/data/${state.sys.toLowerCase()}/${id}.csv`;
  view.frame(famGeo.c, famGeo.r * 0.95, state.view);
  drawPlots();
  select(k ?? Math.floor(FAM.n / 3));
}

async function setSystem(sys, fam, k) {
  state.sys = sys;
  for (const b of $("seg-sys").children) b.setAttribute("aria-pressed", b.dataset.v === sys);
  const S = INDEX.systems[sys];
  view.setSystem(S, S.mu);
  view.setLagrange(K.lagrangePoints(S.mu));
  fillFamilies();
  const first = INDEX.families.find((f) => f.system === sys);
  await loadFamily(fam && INDEX.families.some((f) => f.system === sys && f.id === fam) ? fam : first.id, k);
}

/* ------------------------------------------------------------ play */
let playT = 0, playPos = 0;
function stopPlay() { playing = false; $("play-ico").innerHTML = '<path d="M3 1.5v11l9-5.5z" fill="currentColor"/>'; $("play").setAttribute("aria-label", "Run through the family"); }
function playLoop(now) {
  if (!playing) return;
  const dt = Math.min(0.1, (now - playT) / 1000); playT = now;
  playPos += dt * FAM.n / 14;                      // the whole family in about 14 s
  if (playPos >= FAM.n - 1) { select(FAM.n - 1); stopPlay(); compute(); return; }
  select(Math.floor(playPos));
  requestAnimationFrame(playLoop);
}
$("play").addEventListener("click", () => {
  if (playing) { stopPlay(); compute(); return; }
  playing = true; playT = performance.now(); playPos = state.i >= FAM.n - 2 ? 0 : state.i;
  $("play-ico").innerHTML = '<path d="M3 2h3v10H3zM8 2h3v10H8z" fill="currentColor"/>'; $("play").setAttribute("aria-label", "Pause");
  requestAnimationFrame(playLoop);
});

/* ------------------------------------------------------------ wiring */
$("slider").addEventListener("input", (e) => { if (playing) stopPlay(); select(+e.target.value); });
$("num").addEventListener("change", (e) => select((+e.target.value || 1) - 1));
$("family").addEventListener("change", (e) => loadFamily(e.target.value));
for (const b of $("seg-sys").children) b.addEventListener("click", () => { if (b.dataset.v !== state.sys) setSystem(b.dataset.v); });
function setView(v, frame = true) {
  state.view = v; for (const c of $("seg-view").children) c.setAttribute("aria-pressed", c.dataset.v === v);
  if (frame) view.frame(famGeo.c, famGeo.r * 0.95, state.view);
}
for (const b of $("seg-view").children) b.addEventListener("click", () => setView(b.dataset.v));
function setDrag(m) {
  state.drag = m; for (const c of $("seg-drag").children) c.setAttribute("aria-pressed", c.dataset.v === m);
  view.setDrag(m);
}
for (const b of $("seg-drag").children) b.addEventListener("click", () => setDrag(b.dataset.v));
setDrag(state.drag);
for (const b of $("seg-br").children) b.addEventListener("click", () => {
  state.br = b.dataset.v; for (const c of $("seg-br").children) c.setAttribute("aria-pressed", c === b); drawPlots();
});
$("t-family").addEventListener("change", (e) => { state.family = e.target.checked; view.show("family", state.family); });
$("t-zvc").addEventListener("change", (e) => { state.zvc = e.target.checked; view.show("zvc", state.zvc); if (state.zvc) view.setZVC(FAM.C[state.i], zvcBox()); });
$("t-man").addEventListener("change", (e) => { state.man = e.target.checked; compute(); });
$("t-conn").addEventListener("change", (e) => { state.conn = e.target.checked; connFrame = state.conn; $("conn-panel").hidden = !state.conn; compute(); });
$("conn-ex").innerHTML = CONN_EXAMPLES.map((x, i) => `<button type="button" data-i="${i}">${x.label}</button>`).join("");
for (const b of $("conn-ex").children) b.addEventListener("click", () => connExample(CONN_EXAMPLES[+b.dataset.i]));
$("copy").addEventListener("click", async () => {
  try { await navigator.clipboard.writeText($("ic").textContent); $("copy").textContent = "Copied"; } catch { $("copy").textContent = "Select and copy"; }
  setTimeout(() => { $("copy").textContent = "Copy"; }, 1600);
});
view.setPeriodAnim(!reduced);

async function accuracy() {
  try {
    const a = await (await fetch("data/accuracy.json")).json();
    for (const sys of ["MOON", "GANYMEDE"]) {           // one table for each system
      const rows = a.families.filter((f) => f.system === sys).map((f) =>
        `<tr><td>${f.name}</td><td>${f.n.toLocaleString("en-US")}</td><td>${f.closing.toLocaleString("en-US")}</td><td>${sci(f.median, 1)}</td></tr>`).join("");
      $(`acc-${sys.toLowerCase()}`).innerHTML = `<thead><tr><th>${INDEX.systems[sys].name}</th><th>Orbits</th><th>Within 10<sup>−6</sup></th><th>Median miss</th></tr></thead><tbody>${rows}</tbody>`;
    }
    $("acc-text").innerHTML = a.text;
    $("acc-left").innerHTML = a.left_out || "";
  } catch { document.querySelector(".acc-block")?.remove(); }
}

(async function init() {
  INDEX = await (await fetch("data/index.json")).json();
  for (const c of $("seg-view").children) c.setAttribute("aria-pressed", c.dataset.v === state.view);
  for (const c of $("seg-br").children) c.setAttribute("aria-pressed", c.dataset.v === state.br);
  const h = location.hash.slice(1).split("/");
  const sys = h[0] && INDEX.systems[h[0].toUpperCase()] ? h[0].toUpperCase() : "MOON";
  await setSystem(sys, h[1] || "halo-l1", h[2] ? (+h[2] - 1) : undefined);
  accuracy();
})();
