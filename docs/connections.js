// Homoclinic connections of a planar Lyapunov orbit, as in chapter 4 of the thesis.
//
// A homoclinic connection leaves the orbit along its unstable manifold W^u and comes back along its
// stable manifold W^s. Lyapunov orbits are symmetric about the xz plane, so W^s is the mirror image of
// W^u through (x, y, vx, vy) -> (x, -y, -vx, vy) with time reversed, and only W^u has to be propagated.
// Connections are the intersections of the Poincare cuts of W^u and W^s:
//   - around the secondary (the Moon, or Ganymede): cuts with the plane x = 1 - mu of the branch of W^u
//     that heads towards it; (1,2)-connections meet the 2nd cut of W^s with the 1st cut of W^u;
//   - in the interior region (L1 orbits) or the exterior region (L2 orbits): the first cut with the plane
//     y = 0 at x < 0 of the other branch; (1,1)-connections.
// Each cut is a closed curve in the (y, vy) or (x, vx) plane, sampled at N points of the orbit; the
// crossings of the two curves are refined by Newton's method on the two phases along the orbit.
import { dop853, rhs6, rhs42 } from "./cr3bp.js";

const mirror = (s) => [s[0], -s[1], s[2], -s[3], s[4], -s[5]];
const unit = (v) => { const n = Math.hypot(...v); return v.map((c) => c / n); };

// Seeds of W^u, X(tau) + sign * eps * Phi(tau) v_u / |Phi(tau) v_u|, for any phase tau along the orbit
function sampler(mu, X0, T, vu, eps, n) {
  const f = (y, dy) => rhs42(mu, y, dy);
  const y0 = new Float64Array(42); y0.set(X0); for (let i = 0; i < 6; i++) y0[6 + 7 * i] = 1;
  const stops = Array.from({ length: n - 1 }, (_, k) => (k + 1) * T / n);
  const at = [y0, ...dop853(f, 42, 0, y0, T, { rtol: 1e-12, atol: 1e-13, stops }).atStops];
  const make = (s, sign) => {
    const v = new Array(6).fill(0);
    for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) v[i] += s[6 + 6 * i + j] * vu[j];
    const u = unit(v);
    return Float64Array.from({ length: 6 }, (_, i) => s[i] + sign * eps * u[i]);
  };
  return {
    seed: (k, sign) => make(at[k], sign),
    seedAt(tau, sign) {
      tau = ((tau % T) + T) % T;
      const k = Math.min(n - 1, Math.floor(tau / (T / n))), t0 = k * T / n;
      if (tau - t0 < 1e-14) return make(at[k], sign);
      return make(dop853(f, 42, 0, at[k], tau - t0, { rtol: 1e-12, atol: 1e-13 }).y, sign);
    },
  };
}

// The first `count` crossings of a section {g = 0 and cond} by the trajectory from y0, forward in time.
// The crossing time is found by regula falsi (Illinois) on the step that changes the sign of g.
// Stops at a collision with a primary. With keep, also returns the trajectory up to the last crossing.
function cuts(mu, y0, sec, count, tmax, radii, keep) {
  const f = (y, dy) => rhs6(mu, y, dy);
  const go = (s, h) => Float64Array.from(dop853(f, 6, 0, s, h, { rtol: 1e-13, atol: 1e-14 }).y);
  const out = [];
  let prev = Float64Array.from(y0), tp = 0, gp = sec.g(prev);
  const sol = dop853(f, 6, 0, y0, tmax, { rtol: 1e-11, atol: 1e-12, maxSteps: 60000, record: !!keep, stop: (t, y) => {
    const gy = sec.g(y);
    if (gp !== 0 && gp * gy <= 0) {
      let a = 0, b = t - tp, ga = gp, gb = gy, side = 0, yh = Float64Array.from(y), h = b;
      for (let it = 0; it < 60 && Math.abs(gb - ga) > 0; it++) {
        h = (a * gb - b * ga) / (gb - ga); yh = go(prev, h);
        const gh = sec.g(yh);
        if (Math.abs(gh) < 1e-14 || b - a < 1e-13) break;
        if (gh * gb > 0) { b = h; gb = gh; if (side === -1) ga /= 2; side = -1; } else { a = h; ga = gh; if (side === 1) gb /= 2; side = 1; }
      }
      if (sec.cond(yh)) { out.push({ t: tp + h, y: yh }); if (out.length >= count) return true; }
    }
    if (Math.hypot(y[0] + mu, y[1], y[2]) < radii[0] || Math.hypot(y[0] - 1 + mu, y[1], y[2]) < radii[1]) return true;
    prev = Float64Array.from(y); tp = t; gp = gy;
    return false;
  } });
  if (!keep) return { cuts: out };
  // the recorded trajectory up to the last crossing, which ends it exactly
  const last = out[out.length - 1], pts = [];
  if (last) { for (let i = 0; i < sol.rec.t.length && sol.rec.t[i] < last.t; i++) pts.push(sol.rec.y[i]); pts.push(last.y); }
  return { cuts: out, pts };
}

// The two Poincare sections: coordinates of a state on the map, and the sign of the velocity across it.
function sections(mu) {
  return {
    secondary: { g: (y) => y[0] - (1 - mu), cond: () => true, map: (y) => [y[1], y[4]], dir: (y) => Math.sign(y[3]), axes: ["y", "ẏ"] },
    far: { g: (y) => y[1], cond: (y) => y[0] < 0, map: (y) => [y[0], y[3]], dir: (y) => Math.sign(y[4]), axes: ["x", "ẋ"] },
  };
}

// Intersections of two closed curves given at the same N phases; each point is [a, b, dir] or null.
// Segments that join far-apart points (where a trajectory was cut short or changed side) are skipped.
function crossingsOfCurves(U, S) {
  const n = U.length, seg = (P) => {
    const L = [];
    for (let i = 0; i < n; i++) { const p = P[i], q = P[(i + 1) % n]; if (p && q && p[2] === q[2]) L.push([i, p, q, Math.hypot(q[0] - p[0], q[1] - p[1])]); }
    const med = L.map((s) => s[3]).sort((a, b) => a - b)[Math.floor(L.length / 2)] || 0;
    return L.filter((s) => s[3] < 25 * med + 1e-12);
  };
  const su = seg(U), ss = seg(S), hits = [];
  for (const [i, p, q] of su) for (const [j, r, s] of ss) {
    if (p[2] !== r[2]) continue;
    const d1 = [q[0] - p[0], q[1] - p[1]], d2 = [s[0] - r[0], s[1] - r[1]], den = d1[0] * d2[1] - d1[1] * d2[0];
    if (Math.abs(den) < 1e-30) continue;
    const w = [r[0] - p[0], r[1] - p[1]], a = (w[0] * d2[1] - w[1] * d2[0]) / den, b = (w[0] * d1[1] - w[1] * d1[0]) / den;
    if (a >= 0 && a <= 1 && b >= 0 && b <= 1) hits.push([i + a, j + b]);
  }
  return hits;
}

// Generator: yields between pieces of work so that the page stays responsive; returns the result.
// orbit: { mu, X0, T, vu, lambda, L (1 or 2), radii: [R1, R2] } in non-dimensional units.
export function* findConnections(o, opts = {}) {
  const n = opts.n ?? 200, eps = opts.eps ?? 1e-6, { mu, X0, T, vu, radii } = o;
  const smp = sampler(mu, X0, T, vu, eps, n);
  yield;
  // the branch of W^u that heads towards the secondary: x0 is the far side of the orbit from it
  const k0 = smp.seed(0, 1);
  const towards = Math.sign(k0[0] - X0[0]) === Math.sign(1 - mu - X0[0]) ? 1 : -1;
  const tmax = T * (Math.log(0.1 / eps) / Math.log(Math.abs(o.lambda)) + 2) + 4 * Math.PI;
  const S = sections(mu);
  const jobs = [
    { key: "secondary", sec: S.secondary, sign: towards, p: 1, q: 2 },
    { key: "far", sec: S.far, sign: -towards, p: 1, q: 1 },
  ];
  const result = { curves: {}, connections: [] };
  for (const job of jobs) {
    // the curves: cut p of W^u (U) and the mirror image of cut q of W^u, i.e. cut q of W^s (S)
    const cutP = [], cutQ = [];
    for (let k = 0; k < n; k++) {
      const c = cuts(mu, smp.seed(k, job.sign), job.sec, Math.max(job.p, job.q), tmax, radii).cuts;
      const pt = (s) => s ? [...job.sec.map(s), job.sec.dir(s)] : null;
      cutP.push(pt(c[job.p - 1]?.y));
      cutQ.push(pt(c[job.q - 1] ? mirror(c[job.q - 1].y) : null));
      if (k % 10 === 9) yield;
    }
    result.curves[job.key] = { U: cutP, S: cutQ, axes: job.sec.axes, p: job.p, q: job.q };

    // refine every crossing of the two curves
    const at = (tau, count, mir) => {
      const c = cuts(mu, smp.seedAt(tau, job.sign), job.sec, count, tmax, radii).cuts[count - 1];
      return c ? (mir ? mirror(c.y) : c.y) : null;
    };
    const F = (tu, ts) => {
      const a = at(tu, job.p, false), b = at(ts, job.q, true);
      if (!a || !b || job.sec.dir(a) !== job.sec.dir(b)) return null;
      const A = job.sec.map(a), B = job.sec.map(b);
      return { r: [A[0] - B[0], A[1] - B[1]], a, b };
    };
    for (const [iu, is] of crossingsOfCurves(cutP, cutQ)) {
      let tu = iu * T / n, ts = is * T / n, cur = F(tu, ts), ok = false;
      for (let it = 0; it < 20 && cur; it++) {
        const res = Math.hypot(...cur.r);
        if (res < 1e-9) { ok = true; break; }
        const dh = 1e-7 * T, fu = F(tu + dh, ts), fs = F(tu, ts + dh);
        if (!fu || !fs) break;
        const J = [[(fu.r[0] - cur.r[0]) / dh, (fs.r[0] - cur.r[0]) / dh], [(fu.r[1] - cur.r[1]) / dh, (fs.r[1] - cur.r[1]) / dh]];
        const det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
        if (!det) break;
        let du = -(J[1][1] * cur.r[0] - J[0][1] * cur.r[1]) / det, ds = -(-J[1][0] * cur.r[0] + J[0][0] * cur.r[1]) / det;
        let next = null;
        for (let damp = 0; damp < 8; damp++) {          // halve the step until the residual drops
          next = F(tu + du, ts + ds);
          if (next && Math.hypot(...next.r) < res) break;
          du /= 2; ds /= 2; next = null;
        }
        if (!next) break;
        tu += du; ts += ds; cur = next;
        yield;
      }
      if (!ok) continue;
      // the whole state must match, not only its projection on the map
      const gap = Math.hypot(...cur.a.map((v, i) => v - cur.b[i]));
      if (gap > 1e-7) continue;
      tu = ((tu % T) + T) % T; ts = ((ts % T) + T) % T;
      const dup = result.connections.some((c) => c.key === job.key && Math.abs(c.tu - tu) < 1e-6 * T && Math.abs(c.ts - ts) < 1e-6 * T);
      if (dup) continue;
      // the trajectory: W^u from the seed at tu to the meeting point, then W^s, the mirror image of the
      // W^u trajectory from the seed at ts, run backwards, from the meeting point back to the orbit
      const u = cuts(mu, smp.seedAt(tu, job.sign), job.sec, job.p, tmax, radii, true).pts;
      const s = cuts(mu, smp.seedAt(ts, job.sign), job.sec, job.q, tmax, radii, true).pts.map(mirror).reverse();
      const pts = [...u, ...s.slice(1)];
      const point = job.sec.map(cur.a);
      result.connections.push({ key: job.key, p: job.p, q: job.q, tu, ts, point, state: Array.from(cur.a), pts,
        symmetric: job.key === "far" ? Math.abs(cur.a[3]) < 1e-6 : false });
      yield;
    }
  }
  return result;
}
