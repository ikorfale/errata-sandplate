// Sand plate: a square plate shaken at one point (dx,dy) with one pitch f.
// Simplified physics: mode (a,b) has shape cos(a pi x)cos(b pi y) and pitch a^2+b^2. The plate answers with every mode at once,
// each weighted by how close its pitch is and by how much the shaken point moves in it. Sand gathers where the plate stays still.
const M = 11, ETA = 0.03, FMIN = 3, FMAX = 90, HZ = 22;
const pitch = s => FMIN * Math.pow(FMAX / FMIN, s), slot = f => Math.log(f / FMIN) / Math.log(FMAX / FMIN);
const tables = {};
function table(n) {                                    // cos(a pi x) at cell centres
  if (tables[n]) return tables[n];
  const t = new Float64Array((M + 1) * n);
  for (let a = 0; a <= M; a++) for (let i = 0; i < n; i++) t[a * n + i] = (a ? Math.SQRT2 : 1) * Math.cos(a * Math.PI * (i + .5) / n);
  return tables[n] = t;
}
// amplitude |u| on an n x n grid (row = y), scaled to rms 1; .power = how loudly the plate answers
function field(f, dx, dy, n) {
  const C = table(n), out = new Float32Array(n * n), re = new Float64Array(n * n), im = new Float64Array(n * n);
  const cx = [], cy = [];
  for (let a = 0; a <= M; a++) { const k = a ? Math.SQRT2 : 1; cx.push(k * Math.cos(a * Math.PI * dx)); cy.push(k * Math.cos(a * Math.PI * dy)); }
  const pr = new Float64Array(n), pi = new Float64Array(n);
  for (let b = 0; b <= M; b++) {
    pr.fill(0); pi.fill(0);
    for (let a = 0; a <= M; a++) {
      if (a + b === 0) continue;
      const w = a * a + b * b, d = w * w - f * f, e = ETA * w * f, q = cx[a] * cy[b] * f * f / (d * d + e * e);
      for (let i = 0; i < n; i++) { const c = C[a * n + i]; pr[i] += q * d * c; pi[i] -= q * e * c; }
    }
    for (let j = 0; j < n; j++) { const c = C[b * n + j]; for (let i = 0; i < n; i++) { re[j * n + i] += pr[i] * c; im[j * n + i] += pi[i] * c; } }
  }
  let s = 0;
  for (let k = 0; k < n * n; k++) { const v = re[k] * re[k] + im[k] * im[k]; s += v; out[k] = v; }
  const r = Math.sqrt(s / (n * n)) || 1e-9;
  for (let k = 0; k < n * n; k++) out[k] = Math.sqrt(out[k]) / r;
  out.power = r;
  return out;
}
const SIG = 0.35, N = 40;                              // where the sand lies: thick where |u| is small
const sand = u => Float32Array.from(u, v => Math.exp(-v * v / (2 * SIG * SIG)));
function match(p, q) {                                 // correlation of two sand maps, 0..1
  const n = p.length; let a = 0, b = 0, x = 0, y = 0, z = 0;
  for (let i = 0; i < n; i++) { a += p[i]; b += q[i]; }
  a /= n; b /= n;
  for (let i = 0; i < n; i++) { const c = p[i] - a, d = q[i] - b; x += c * c; y += d * d; z += c * d; }
  return Math.max(0, z / Math.sqrt(x * y));
}
const WIN = 0.85;
const MID = [.5, .5], COR = [.02, .02];
// f = pitch of the target, at = shaken point of the target, move = the player may move that point
const LEVELS = [
  { f: 8, at: MID }, { f: 20, at: MID }, { f: 16, at: MID }, { f: 40, at: MID }, { f: 52, at: MID },
  { f: 5, at: COR }, { f: 13, at: COR }, { f: 25, at: COR }, { f: 34, at: COR }, { f: 65, at: COR },
  { f: 13, at: [.5, .3], move: 1 }, { f: 20, at: [.4, .24], move: 1 }, { f: 29, at: [.38, .4], move: 1 }, { f: 17, at: [.16, .44], move: 1 }, { f: 45, at: [.3, .34], move: 1 }
];
// Daily plates: found by random search, each one checked by test.js. [pitch, x, y]
const PLATES = [[10,0.24,0.34],[17,0.02,0.2],[37,0.22,0.5],[26,0.2,0.2],[10,0.06,0.18],[20,0.22,0.46],[17,0.18,0.18],[40,0.08,0.48],[26,0.1,0.44],[10,0.16,0.28],[13,0.22,0.38],[29,0.32,0.38],[34,0.04,0.38],[10,0.02,0.38],[20,0.04,0.22],[37,0.02,0.08],[8,0.28,0.32],[5,0.08,0.38],[29,0.1,0.22],[41,0.06,0.24],[17,0.02,0.1],[37,0.18,0.2],[25,0.22,0.22],[61,0.18,0.18],[25,0.02,0.34],[45,0.08,0.5],[29,0.22,0.48],[45,0.36,0.38],[41,0.24,0.24],[45,0.1,0.32],[13,0.4,0.42],[58,0.42,0.42],[29,0.44,0.46],[20,0.26,0.32],[45,0.28,0.38],[58,0.32,0.32],[17,0.34,0.46],[40,0.08,0.34],[37,0.1,0.16],[17,0.06,0.32],[20,0.02,0.4],[13,0.08,0.14],[5,0.22,0.28],[13,0.28,0.28],[34,0.28,0.44],[58,0.28,0.4],[26,0.1,0.12],[29,0.06,0.46],[58,0.26,0.26],[34,0.38,0.4],[20,0.08,0.32],[25,0.2,0.42],[13,0.26,0.46],[37,0.08,0.36],[41,0.16,0.24],[45,0.24,0.5],[20,0.14,0.24],[13,0.14,0.32],[25,0.42,0.42],[26,0.1,0.36],[40,0.08,0.12],[34,0.18,0.3],[26,0.02,0.18],[37,0.1,0.48],[41,0.08,0.08],[10,0.08,0.32],[17,0.16,0.36],[34,0.1,0.24],[10,0.1,0.42],[41,0.26,0.4],[29,0.08,0.1],[26,0.18,0.46],[45,0.08,0.14],[5,0.16,0.36]];
function daily(day) { const p = PLATES[day % PLATES.length]; return { f: p[0], at: [p[1], p[2]], move: 1 }; }   // day = days since 1970, UTC
if (typeof module !== 'undefined') module.exports = { field, sand, match, pitch, slot, LEVELS, PLATES, daily, WIN, N, MID, FMIN, FMAX };
