// node test.js [part/parts]   e.g. three shells with 0/3 1/3 2/3 run the whole check in parallel
// Every plate: exactly one winning stretch of the slider, wide enough to hit; plates with a movable point: not solvable from the
// centre, and at least 1% of the points on the plate work.
const c = require('./core.js'); const [p, P] = (process.argv[2] || '0/1').split('/').map(Number); const S = 1000, G = 16; let bad = 0, n = 0;
const mid = Array.from({ length: S + 1 }, (_, i) => c.sand(c.field(c.pitch(i / S), .5, .5, c.N)));   // the sweep from the centre is the same for every plate
const all = c.LEVELS.map((L, k) => ['level ' + (k + 1), L]).concat(c.PLATES.map((q, k) => ['daily ' + k, { f: q[0], at: [q[1], q[2]], move: 1 }]));
all.forEach(([name, L], k) => { if (k % P !== p) return; n++;
  const t = c.sand(c.field(L.f, ...L.at, c.N)), m = (f, x, y) => c.match(c.sand(c.field(f, x, y, c.N)), t) >= c.WIN;
  let runs = 0, size = 0, prev = false, err = []; for (let i = 0; i <= S; i++) { const h = m(c.pitch(i / S), ...L.at); size += h; runs += h && !prev; prev = h; }
  if (runs !== 1) err.push(runs + ' stretches'); if (size / S < .006) err.push('too narrow'); let share = '';
  if (L.move) { let ok = 0; for (let i = 0; i < G * G; i++) ok += m(L.f, (i % G + .5) / G, (Math.floor(i / G) + .5) / G); share = ' points ' + (100 * ok / G / G).toFixed(1) + '%'; if (ok / G / G < .01) err.push('point too hard');
    for (let i = 0; i <= S; i++) if (c.match(mid[i], t) >= c.WIN) { err.push('solved from the centre'); break; } }
  if (err.length) bad++; if (err.length || k < c.LEVELS.length) console.log(name, 'f=' + L.f, 'slider ' + (size / S * 100).toFixed(1) + '%' + share, err.join('; ') || 'ok'); });
console.log('part', p + '/' + P, 'checked', n, bad ? 'FAIL ' + bad : 'PASS'); process.exit(bad ? 1 : 0);
