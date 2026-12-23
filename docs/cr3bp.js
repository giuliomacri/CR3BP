// Circular restricted three-body problem in the browser: equations of motion with the state
// transition matrix, a Dormand–Prince 8(5,3) integrator, monodromy matrix, stability indices,
// Broucke's alpha and beta, and the invariant manifolds of unstable orbits.
// Giulio Macrì, MIT License. Port of CR3BP_eom.m, STM.m and stab_index.m.

// Dormand–Prince 8(5,3) coefficients (Hairer, Nørsett & Wanner, Solving ODEs I; values as in SciPy's DOP853)
const C = [0.0, 0.05260015195876773, 0.0789002279381516, 0.1183503419072274, 0.2816496580927726, 0.3333333333333333, 0.25, 0.3076923076923077, 0.6512820512820513, 0.6, 0.8571428571428571, 1.0];
const A = [
  [],
  [0.05260015195876773],
  [0.0197250569845379, 0.0591751709536137],
  [0.02958758547680685, 0.0, 0.08876275643042054],
  [0.2413651341592667, 0.0, -0.8845494793282861, 0.924834003261792],
  [0.037037037037037035, 0.0, 0.0, 0.17082860872947386, 0.12546768756682242],
  [0.037109375, 0.0, 0.0, 0.17025221101954405, 0.06021653898045596, -0.017578125],
  [0.03709200011850479, 0.0, 0.0, 0.17038392571223998, 0.10726203044637328, -0.015319437748624402, 0.008273789163814023],
  [0.6241109587160757, 0.0, 0.0, -3.3608926294469414, -0.868219346841726, 27.59209969944671, 20.154067550477894, -43.48988418106996],
  [0.47766253643826434, 0.0, 0.0, -2.4881146199716677, -0.590290826836843, 21.230051448181193, 15.279233632882423, -33.28821096898486, -0.020331201708508627],
  [-0.9371424300859873, 0.0, 0.0, 5.186372428844064, 1.0914373489967295, -8.149787010746927, -18.52006565999696, 22.739487099350505, 2.4936055526796523, -3.0467644718982196],
  [2.273310147516538, 0.0, 0.0, -10.53449546673725, -2.0008720582248625, -17.9589318631188, 27.94888452941996, -2.8589982771350235, -8.87285693353063, 12.360567175794303, 0.6433927460157636],
];
const B = [0.054293734116568765, 0.0, 0.0, 0.0, 0.0, 4.450312892752409, 1.8915178993145003, -5.801203960010585, 0.3111643669578199, -0.1521609496625161, 0.20136540080403034, 0.04471061572777259];
const E3 = [-0.18980075407240762, 0.0, 0.0, 0.0, 0.0, 4.450312892752409, 1.8915178993145003, -5.801203960010585, -0.4226823213237919, -0.1521609496625161, 0.20136540080403034, 0.02265179219836082, 0.0];
const E5 = [0.01312004499419488, 0.0, 0.0, 0.0, 0.0, -1.2251564463762044, -0.4957589496572502, 1.6643771824549864, -0.35032884874997366, 0.3341791187130175, 0.08192320648511571, -0.022355307863886294, 0.0];

const N_STAGES = 12;
const SAFETY = 0.9, MIN_FACTOR = 0.2, MAX_FACTOR = 10, ERR_EXP = -1 / 8;

/* ------------------------------------------------------------ equations of motion */
// Barycentric rotating frame, larger primary at x = -mu, smaller one at x = 1 - mu,
// lengths in units of their distance, time in units of 1/n (thesis Eq. for CR3BP_eom.m).
export function rhs6(mu, y, dy) {
  const x = y[0], yy = y[1], z = y[2], vx = y[3], vy = y[4];
  const dx1 = x + mu, dx2 = x - 1 + mu, yz2 = yy * yy + z * z;
  const r1 = Math.sqrt(dx1 * dx1 + yz2), r2 = Math.sqrt(dx2 * dx2 + yz2);
  const a = (1 - mu) / (r1 * r1 * r1), b = mu / (r2 * r2 * r2);
  dy[0] = vx; dy[1] = vy; dy[2] = y[5];
  dy[3] = 2 * vy + x - a * dx1 - b * dx2;
  dy[4] = -2 * vx + yy - a * yy - b * yy;
  dy[5] = -a * z - b * z;
}

// State and state transition matrix (row-major, y[6 + 6 i + j] = Phi_ij), as in STM.m.
export function rhs42(mu, y, dy) {
  rhs6(mu, y, dy);
  const x = y[0], yy = y[1], z = y[2];
  const dx1 = x + mu, dx2 = x - 1 + mu, yz2 = yy * yy + z * z;
  const r1s = dx1 * dx1 + yz2, r2s = dx2 * dx2 + yz2;
  const r1 = Math.sqrt(r1s), r2 = Math.sqrt(r2s);
  const a3 = (1 - mu) / (r1s * r1), b3 = mu / (r2s * r2);
  const a5 = 3 * (1 - mu) / (r1s * r1s * r1), b5 = 3 * mu / (r2s * r2s * r2);
  const Uxx = 1 - a3 - b3 + a5 * dx1 * dx1 + b5 * dx2 * dx2;
  const Uyy = 1 - a3 - b3 + (a5 + b5) * yy * yy;
  const Uzz = -a3 - b3 + (a5 + b5) * z * z;
  const Uxy = (a5 * dx1 + b5 * dx2) * yy;
  const Uxz = (a5 * dx1 + b5 * dx2) * z;
  const Uyz = (a5 + b5) * yy * z;
  for (let j = 0; j < 6; j++) {
    const p0 = y[6 + j], p1 = y[12 + j], p2 = y[18 + j], p3 = y[24 + j], p4 = y[30 + j], p5 = y[36 + j];
    dy[6 + j] = p3; dy[12 + j] = p4; dy[18 + j] = p5;
    dy[24 + j] = Uxx * p0 + Uxy * p1 + Uxz * p2 + 2 * p4;
    dy[30 + j] = Uxy * p0 + Uyy * p1 + Uyz * p2 - 2 * p3;
    dy[36 + j] = Uxz * p0 + Uyz * p1 + Uzz * p2;
  }
}

export function jacobi(mu, y) {
  const x = y[0], yy = y[1], z = y[2];
  const r1 = Math.hypot(x + mu, yy, z), r2 = Math.hypot(x - 1 + mu, yy, z);
  return x * x + yy * yy + 2 * (1 - mu) / r1 + 2 * mu / r2 - (y[3] * y[3] + y[4] * y[4] + y[5] * y[5]);
}

// Twice the effective potential on the plane z = 0: the zero-velocity curves are 2 Omega = C.
export function twoOmega(mu, x, yy) {
  const r1 = Math.hypot(x + mu, yy), r2 = Math.hypot(x - 1 + mu, yy);
  return x * x + yy * yy + 2 * (1 - mu) / r1 + 2 * mu / r2;
}

// Lagrange points: the collinear ones by Newton's method on dOmega/dx = 0.
export function lagrangePoints(mu) {
  const f = (x) => x - (1 - mu) * (x + mu) / Math.abs(x + mu) ** 3 - mu * (x - 1 + mu) / Math.abs(x - 1 + mu) ** 3;
  const df = (x) => 1 + 2 * (1 - mu) / Math.abs(x + mu) ** 3 + 2 * mu / Math.abs(x - 1 + mu) ** 3;
  const g = Math.cbrt(mu / 3), out = [];
  for (const x0 of [1 - mu - g, 1 - mu + g, -1 - 5 * mu / 12]) {
    let x = x0;
    for (let k = 0; k < 60; k++) { const dx = f(x) / df(x); x -= dx; if (Math.abs(dx) < 1e-15) break; }
    out.push([x, 0, 0]);
  }
  out.push([0.5 - mu, Math.sqrt(3) / 2, 0], [0.5 - mu, -Math.sqrt(3) / 2, 0]);
  return out;
}

/* ------------------------------------------------------------ Dormand–Prince 8(5,3) */
// Adaptive integration from t0 to tf (either direction) with the step control of SciPy's DOP853.
// opts: rtol, atol, maxStep, stops (sorted times where the state is wanted exactly),
// record (keep every accepted step), stop(t, y) -> true to end early, maxSteps.
export function dop853(f, n, t0, y0, tf, opts = {}) {
  const rtol = opts.rtol ?? 1e-12, atol = opts.atol ?? 1e-13, maxStep = opts.maxStep ?? Infinity;
  const dir = tf >= t0 ? 1 : -1, stops = (opts.stops || []).slice(), maxSteps = opts.maxSteps ?? 200000;
  const K = Array.from({ length: N_STAGES + 1 }, () => new Float64Array(n));
  const ytmp = new Float64Array(n), ynew = new Float64Array(n);
  let y = Float64Array.from(y0), t = t0;
  const rec = opts.record ? { t: [t], y: [Float64Array.from(y)] } : null;
  const atStops = [];
  f(y, K[0]);
  // initial step (Hairer's algorithm, as in SciPy's select_initial_step)
  let d0 = 0, d1 = 0;
  for (let i = 0; i < n; i++) { const sc = atol + Math.abs(y[i]) * rtol; d0 += (y[i] / sc) ** 2; d1 += (K[0][i] / sc) ** 2; }
  d0 = Math.sqrt(d0 / n); d1 = Math.sqrt(d1 / n);
  let h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1;
  h0 = Math.min(h0, Math.abs(tf - t0));
  for (let i = 0; i < n; i++) ytmp[i] = y[i] + dir * h0 * K[0][i];
  f(ytmp, K[1]);
  let d2 = 0;
  for (let i = 0; i < n; i++) { const sc = atol + Math.abs(y[i]) * rtol; d2 += ((K[1][i] - K[0][i]) / sc) ** 2; }
  d2 = Math.sqrt(d2 / n) / h0;
  const h1 = (d1 <= 1e-15 && d2 <= 1e-15) ? Math.max(1e-6, h0 * 1e-3) : (0.01 / Math.max(d1, d2)) ** (1 / 8);
  let hAbs = Math.min(100 * h0, h1, maxStep);
  let steps = 0, stopped = false;
  while (dir * (tf - t) > 0) {
    if (++steps > maxSteps) break;
    let target = tf;
    if (stops.length && dir * (stops[0] - t) > 0 && dir * (stops[0] - tf) < 0) target = stops[0];
    let accepted = false, rejected = false, err = 0, tNew = t;
    while (!accepted) {
      const minStep = 10 * Math.abs(t) * Number.EPSILON + 1e-300;
      if (hAbs < minStep) { return { t, y, rec, atStops, ok: false, steps }; }
      let h = dir * Math.min(hAbs, maxStep);
      tNew = t + h;
      const cut = dir * (tNew - target) >= 0;      // this step lands on a stop or on tf
      if (cut) tNew = target;
      h = tNew - t;
      for (let s = 1; s < N_STAGES; s++) {
        const As = A[s];
        for (let i = 0; i < n; i++) {
          let acc = 0;
          for (let j = 0; j < s; j++) acc += As[j] * K[j][i];
          ytmp[i] = y[i] + h * acc;
        }
        f(ytmp, K[s]);
      }
      for (let i = 0; i < n; i++) {
        let acc = 0;
        for (let j = 0; j < N_STAGES; j++) acc += B[j] * K[j][i];
        ynew[i] = y[i] + h * acc;
      }
      f(ynew, K[N_STAGES]);
      let e5 = 0, e3 = 0;
      for (let i = 0; i < n; i++) {
        const sc = atol + Math.max(Math.abs(y[i]), Math.abs(ynew[i])) * rtol;
        let a5 = 0, a3 = 0;
        for (let j = 0; j <= N_STAGES; j++) { a5 += E5[j] * K[j][i]; a3 += E3[j] * K[j][i]; }
        e5 += (a5 / sc) ** 2; e3 += (a3 / sc) ** 2;
      }
      err = (e5 === 0 && e3 === 0) ? 0 : Math.abs(h) * e5 / Math.sqrt((e5 + 0.01 * e3) * n);
      if (err < 1) {
        let fac = err === 0 ? MAX_FACTOR : Math.min(MAX_FACTOR, SAFETY * err ** ERR_EXP);
        if (rejected) fac = Math.min(1, fac);
        // a step cut short to land on a stop or on tf leaves the proposed step size as it was
        if (!cut || Math.abs(h) >= Math.min(hAbs, maxStep)) hAbs = Math.abs(h) * fac;
        accepted = true;
      } else {
        hAbs = Math.abs(h) * Math.max(MIN_FACTOR, SAFETY * err ** ERR_EXP);
        rejected = true;
      }
    }
    t = tNew;
    y.set(ynew);
    K[0].set(K[N_STAGES]);
    if (rec) { rec.t.push(t); rec.y.push(Float64Array.from(y)); }
    if (stops.length && t === stops[0]) { atStops.push(Float64Array.from(y)); stops.shift(); }
    if (opts.stop && opts.stop(t, y)) { stopped = true; break; }
  }
  return { t, y, rec, atStops, ok: true, stopped, steps };
}

/* ------------------------------------------------------------ periodic orbits */
// Symmetry that leaves each family's orbits invariant (with time reversed): the xz plane for the
// orbits that start perpendicular to it ([x 0 z 0 vy 0]), the x axis for the axial and vertical
// orbits, which start on it ([x 0 0 0 vy vz]).
export const SYMMETRY = { Lyapunov: "xz", Halo: "xz", DRO: "xz", DPO: "xz", LPO: "xz", Vertical: "x", Axial: "x" };

function matmul(A, B) {
  const C = new Float64Array(36);
  for (let i = 0; i < 6; i++) for (let k = 0; k < 6; k++) {
    const a = A[6 * i + k]; if (a === 0) continue;
    for (let j = 0; j < 6; j++) C[6 * i + j] += a * B[6 * k + j];
  }
  return C;
}
const trace = (M) => M[0] + M[7] + M[14] + M[21] + M[28] + M[35];

// Monodromy matrix from the STM at half period, Breakwell & Brown (1979) Eqs. 2.6-2.7,
// as in stab_index.m (valid for orbits symmetric with respect to the xz plane).
export function monodromyFromHalf(P) {
  const K = [[0, 2, 0], [-2, 0, 0], [0, 0, 0]];
  const Bm = new Float64Array(36), Cm = new Float64Array(36), Am = new Float64Array(36), Pt = new Float64Array(36);
  for (let i = 0; i < 3; i++) {
    Bm[6 * i + 3 + i] = 1; Bm[6 * (3 + i) + i] = -1;
    Cm[6 * i + 3 + i] = -1; Cm[6 * (3 + i) + i] = 1;
    for (let j = 0; j < 3; j++) { Bm[6 * (3 + i) + 3 + j] = K[i][j]; Cm[6 * i + j] = K[i][j]; }
  }
  [1, -1, 1, -1, 1, -1].forEach((v, i) => { Am[7 * i] = v; });
  for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) Pt[6 * i + j] = P[6 * j + i];
  return matmul(matmul(matmul(matmul(matmul(Am, Bm), Pt), Cm), Am), P);
}

// Stability indices and Broucke's alpha, beta from the monodromy matrix. The nontrivial
// multipliers solve s^2 + alpha s + beta - 2 = 0 with s = lambda + 1/lambda = 2 nu.
export function stability(M) {
  const t1 = trace(M), t2 = trace(matmul(M, M));
  const alpha = 2 - t1, beta = 0.5 * (alpha * alpha + 2 - t2);
  const disc = alpha * alpha - 4 * (beta - 2);
  let nu;
  if (disc >= 0) {
    const q = -0.5 * (alpha + Math.sign(alpha || 1) * Math.sqrt(disc));   // stable quadratic roots
    const s1 = q, s2 = q !== 0 ? (beta - 2) / q : 0;
    nu = [s1 / 2, s2 / 2].sort((a, b) => a - b).map((re) => ({ re, im: 0 }));
  } else {
    const re = -alpha / 4, im = Math.sqrt(-disc) / 4;
    nu = [{ re, im: -im }, { re, im }];
  }
  return { alpha, beta, nu, complex: disc < 0 };
}

// Propagate one orbit over its period with its STM. Returns the trajectory, the closure error,
// the Jacobi drift, the monodromy matrix and the stability indices.
export function propagateOrbit(mu, X0, T, group, opts = {}) {
  const f = (y, dy) => rhs42(mu, y, dy);
  const y0 = new Float64Array(42);
  y0.set(X0); for (let i = 0; i < 6; i++) y0[6 + 7 * i] = 1;
  const nSample = opts.samples ?? 0;
  const sampleTimes = [];
  for (let k = 1; k < nSample; k++) sampleTimes.push(k * T / nSample);
  const stops = [...new Set([T / 2, ...sampleTimes])].sort((a, b) => a - b);
  const sol = dop853(f, 42, 0, y0, T, { rtol: opts.rtol ?? 1e-12, atol: opts.atol ?? 1e-13, record: true, stops, maxStep: T / (opts.drawSteps ?? 300) });
  const states = sol.rec.y, times = sol.rec.t;
  const at = new Map(stops.map((t, i) => [t, sol.atStops[i]]));
  const half = at.get(T / 2);
  const XT = sol.y;
  const phiT = XT.subarray(6, 42);
  let closure = 0;
  for (let i = 0; i < 6; i++) closure += (XT[i] - X0[i]) ** 2;
  closure = Math.sqrt(closure);
  const C0 = jacobi(mu, X0);
  let dC = 0, minR1 = Infinity, minR2 = Infinity;
  for (const s of states) {
    dC = Math.max(dC, Math.abs(jacobi(mu, s) - C0));
    minR1 = Math.min(minR1, Math.hypot(s[0] + mu, s[1], s[2]));
    minR2 = Math.min(minR2, Math.hypot(s[0] - 1 + mu, s[1], s[2]));
  }
  const M = SYMMETRY[group] === "xz" ? monodromyFromHalf(half.subarray(6, 42)) : Float64Array.from(phiT);
  const st = stability(M);
  const samples = nSample ? [Float64Array.from(y0), ...sampleTimes.map((t) => at.get(t))] : [];
  return { times, states, closure, dC, C0, M, ...st, minR1, minR2, samples, ok: sol.ok, steps: sol.steps };
}

/* ------------------------------------------------------------ invariant manifolds */
function solve6(M, b) {
  const a = Array.from({ length: 6 }, (_, i) => [...M.subarray(6 * i, 6 * i + 6), b[i]]);
  for (let c = 0; c < 6; c++) {
    let p = c;
    for (let r = c + 1; r < 6; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r;
    [a[c], a[p]] = [a[p], a[c]];
    const piv = a[c][c] || 1e-300;
    for (let r = c + 1; r < 6; r++) {
      const m = a[r][c] / piv; if (m === 0) continue;
      for (let k = c; k < 7; k++) a[r][k] -= m * a[c][k];
    }
  }
  const x = new Float64Array(6);
  for (let r = 5; r >= 0; r--) {
    let s = a[r][6];
    for (let k = r + 1; k < 6; k++) s -= a[r][k] * x[k];
    x[r] = s / (a[r][r] || 1e-300);
  }
  return x;
}
const unit = (v) => { const n = Math.hypot(...v) || 1; return v.map((x) => x / n); };

// Eigenvector of the real multiplier of largest modulus, |lambda_u| > 1, by inverse iteration with the
// exact shift. lambda_u is negative when the stability index is below -1 (the orbit flips each period).
export function unstableDirection(M, st) {
  if (st.complex) return null;
  const s = 2 * (Math.abs(st.nu[0].re) > Math.abs(st.nu[1].re) ? st.nu[0].re : st.nu[1].re);
  if (!(Math.abs(s) > 2)) return null;
  const lam = 0.5 * (s + Math.sign(s) * Math.sqrt(s * s - 4));
  const S = Float64Array.from(M);
  const shift = lam * (1 + 1e-10);
  for (let i = 0; i < 6; i++) S[7 * i] -= shift;
  let v = unit([1, 0.3, -0.2, 0.1, 0.5, -0.4]);
  for (let k = 0; k < 4; k++) v = unit([...solve6(S, v)]);
  return { lambda: lam, v };
}

// Initial states of the unstable manifold: X(t_k) +/- eps v(t_k), with v(t_k) = Phi(t_k, 0) v_u
// normalised over the full state, at the N points along the orbit returned in orbit.samples.
export function manifoldSeeds(orbit, vu, eps) {
  const seeds = [];
  for (const s of orbit.samples) {
    const v = new Array(6).fill(0);
    for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) v[i] += s[6 + 6 * i + j] * vu[j];
    const u = unit(v);
    for (const sg of [1, -1]) seeds.push({ sign: sg, y: Float64Array.from({ length: 6 }, (_, i) => s[i] + sg * eps * u[i]) });
  }
  return seeds;
}

// Propagate one manifold trajectory forward for at most tmax; stop(y) ends it early.
export function propagateBranch(mu, y0, tmax, stop, maxStep) {
  const sol = dop853((y, dy) => rhs6(mu, y, dy), 6, 0, y0, tmax, { rtol: 1e-10, atol: 1e-12, record: true, maxStep, stop: (t, y) => stop(y), maxSteps: 20000 });
  const pts = new Float32Array(sol.rec.y.length * 3);
  sol.rec.y.forEach((y, i) => { pts[3 * i] = y[0]; pts[3 * i + 1] = y[1]; pts[3 * i + 2] = y[2]; });
  return pts;
}

// The stable manifold of a symmetric orbit is the image of the unstable one through the symmetry
// that leaves the orbit invariant (with time reversed): y -> -y for "xz", (y, z) -> (-y, -z) for "x".
export function mirrorPoints(group, pts) {
  const out = Float32Array.from(pts), flipZ = SYMMETRY[group] === "x";
  for (let i = 0; i < out.length; i += 3) { out[i + 1] = -out[i + 1]; if (flipZ) out[i + 2] = -out[i + 2]; }
  return out;
}
