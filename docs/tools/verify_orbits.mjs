// Propagate every stored orbit over one period with the page's own code (docs/cr3bp.js) and compare
// with the thesis data: miss after one period, drift of the Jacobi constant, alpha and beta.
//
//     node docs/tools/verify_orbits.mjs        (writes verification.csv and verification.json here)
import * as K from '../cr3bp.js';
import fs from 'fs';
const root = new URL('../data', import.meta.url).pathname;
const index = JSON.parse(fs.readFileSync(`${root}/index.json`));
const rows = ['system,family,orbit,closure,jacobi_drift,jacobi_x0_minus_stored,alpha,beta,alpha_stored,beta_stored,steps'];
const summary = [];
const t0 = Date.now();
for (const f of index.families) {
  const d = JSON.parse(fs.readFileSync(`${root}/${f.system.toLowerCase()}/${f.id}.json`));
  const out = [];
  for (let k = 0; k < d.n; k++) {
    const X0 = d.X0.slice(6 * k, 6 * k + 6);
    const o = K.propagateOrbit(d.mu, X0, d.T[k], d.group, { drawSteps: 60 });
    const a = d.ab[2 * k], b = d.ab[2 * k + 1];
    out.push({ clos: o.closure, dC: o.dC, dC0: o.C0 - d.C[k], ra: Math.abs(o.alpha - a) / Math.max(1, Math.abs(a)), rb: Math.abs(o.beta - b) / Math.max(1, Math.abs(b)) });
    rows.push([f.system, f.id, k + 1, o.closure, o.dC, o.C0 - d.C[k], o.alpha, o.beta, a, b, o.steps].join(','));
  }
  const q = (arr, p) => { const s = [...arr].sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.floor(p * (s.length - 1)))]; };
  const cl = out.map((r) => r.clos), good = out.filter((r) => r.clos < 1e-3);
  summary.push({
    system: f.system, id: f.id, name: f.name, n: d.n,
    closing: cl.filter((c) => c < 1e-6).length, open: cl.filter((c) => c >= 1e-3).length,
    median: q(cl, 0.5), p99: q(cl, 0.99), max: Math.max(...cl),
    dC: Math.max(...out.map((r) => r.dC)), dC0: Math.max(...out.map((r) => Math.abs(r.dC0))),
    alpha_rel_median: q(good.map((r) => r.ra), 0.5), alpha_rel_p99: q(good.map((r) => r.ra), 0.99), beta_rel_median: q(good.map((r) => r.rb), 0.5),
  });
  console.log(f.system.padEnd(9), f.id.padEnd(12), String(d.n).padStart(5), 'clos med', q(cl, .5).toExponential(1), 'p99', q(cl, .99).toExponential(1), 'max', Math.max(...cl).toExponential(1),
    '<1e-6', summary.at(-1).closing, '>=1e-3', summary.at(-1).open, 'dC', summary.at(-1).dC.toExponential(1), 'a med', summary.at(-1).alpha_rel_median.toExponential(1), 'p99', summary.at(-1).alpha_rel_p99.toExponential(1));
}
fs.writeFileSync('verification.csv', rows.join('\n') + '\n');
fs.writeFileSync('verification.json', JSON.stringify(summary, null, 1));
console.log('total', summary.reduce((s, f) => s + f.n, 0), 'orbits in', ((Date.now() - t0) / 1000).toFixed(0), 's');
