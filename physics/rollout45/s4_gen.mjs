// Protocol 45G A1, S4: FloodSim CPU runs on random 48 m lots, a depth frame every 30 s, as training data for step-forward emulators.
//   node physics/rollout45/s4_gen.mjs <FloodSim dir> <seed> <outDir>
import { readFileSync, writeFileSync } from 'node:fs';
const [FS, seedS, out] = process.argv.slice(2), seed = +seedS;
const { CPUSolver } = await import(`${FS}/src/solver-cpu.js`);
const { parsePFDS, hyetograph } = await import(`${FS}/src/storm.js`);
const { rng } = await import(`${FS}/src/emulator.js`);
const n = 48, N = n * n, MMHR = 1 / 3.6e6, R = rng(7000 + seed), U = (a, b) => a + (b - a) * R();
const z = new Float64Array(N), mask = new Uint8Array(N).fill(1), manning = new Float64Array(N), infil = new Float64Array(N);
const dir = U(0, 2 * Math.PI), slope = U(0.002, 0.015), bumps = Array.from({ length: 6 }, (_, q) => [U(0, n), U(0, n), U(3, 10), q < 2 ? U(-0.35, -0.10) : U(-0.18, 0.18)]);
for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
  let e = 10 + slope * (Math.cos(dir) * i + Math.sin(dir) * j);
  for (const [cx, cy, s, a] of bumps) e += a * Math.exp(-((i - cx) ** 2 + (j - cy) ** 2) / (2 * s * s));
  z[j * n + i] = e; manning[j * n + i] = 0.05; infil[j * n + i] = 6 * MMHR;
}
for (let p = 0; p < 3; p++) { const x0 = Math.floor(U(0, n - 8)), y0 = Math.floor(U(0, n - 8)), w = Math.floor(U(5, 22)), h = Math.floor(U(5, 22));   // paved patches
  for (let j = y0; j < Math.min(n, y0 + h); j++) for (let i = x0; i < Math.min(n, x0 + w); i++) { manning[j * n + i] = 0.016; infil[j * n + i] = 0; } }
const nh = 1 + (R() < 0.5 ? 1 : 0), leaders = [];
for (let p = 0; p < nh; p++) { const w = Math.floor(U(7, 12)), h = Math.floor(U(7, 12)), x0 = Math.floor(U(4, n - w - 4)), y0 = Math.floor(U(4, n - h - 4));
  for (let j = y0; j < y0 + h; j++) for (let i = x0; i < x0 + w; i++) mask[j * n + i] = 0;
  leaders.push([x0 + (w >> 1), y0 - 1, w * h / 2], [x0 + (w >> 1), y0 + h, w * h / 2]); }
const S = new CPUSolver({ nx: n, ny: n, dx: 1, z, manning, mask, lts: 3, bc: { east: 'outflow', west: 'outflow', north: 'outflow', south: 'outflow' } }), P = (k) => S.idx(k % n, (k / n) | 0);
for (let k = 0; k < N; k++) if (mask[k]) S.infil[P(k)] = infil[k];
const rf = new Float64Array(S.NX * S.NY), rfi = new Float32Array(N); for (let k = 0; k < N; k++) if (mask[k]) { rf[P(k)] = 1; rfi[k] = 1; }
for (const [x, y, a] of leaders) { const k = y * n + x; if (mask[k]) { rf[P(k)] += a; rfi[k] += a; } }
S.rainField = rf;
const pf = parsePFDS(readFileSync(`${FS}/tests/fixtures/atlas14-eastwick-pds-metric.txt`, 'utf8'));
const ari = [2, 5, 10, 25, 50, 100][Math.floor(U(0, 6))], st = hyetograph(pf, { ari, durationMin: 60, blockMin: 5 });
const T = 180, frames = new Float32Array((T + 1) * N), rain = new Float32Array(T), t0 = Date.now();
for (let t = 0; t < T; t++) { const b = Math.floor(t / 10); rain[t] = b < st.intensity.length ? st.intensity[b] * MMHR : 0; S.rainRate = rain[t]; S.run((t + 1) * 30); frames.set(S.field('h'), (t + 1) * N); }
const w = (name, a) => writeFileSync(`${out}/s${seed}.${name}.f32`, Buffer.from(Float32Array.from(a).buffer));
w('h', frames); w('rain', rain); w('z', z); w('mask', mask); w('man', manning); w('infil', infil); w('rf', rfi);
const mb = S.massBalance(); let mx = 0; for (const v of frames) if (v > mx) mx = v;
writeFileSync(`${out}/s${seed}.json`, JSON.stringify({ seed, ari, slope, houses: nh, seconds: (Date.now() - t0) / 1000, maxDepth: mx, massRel: mb.rel }));
console.log('seed', seed, 'ari', ari, ((Date.now() - t0) / 1000).toFixed(0) + ' s', 'max depth', mx.toFixed(3), 'mass rel', mb.rel.toExponential(1));
