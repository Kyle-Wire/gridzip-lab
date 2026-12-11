// Protocol 45G sandbox S3: how much does each model input move the flood reading, when it is wrong the way its source is wrong?
//   node physics/rollout45/s3_inputs.mjs <FloodSim dir> <arm> <seed> <out.json>
// Scene and storm follow FloodSim benchmarks/emulator/street.mjs (16 lots, 10-yr 1-h storm), CPU solver, FloodSim not edited.
import { readFileSync, writeFileSync } from 'node:fs';
const [FS, arm, seedS, out] = process.argv.slice(2), seed = +seedS;
const { CPUSolver } = await import(`${FS}/src/solver-cpu.js`);
const { parsePFDS, hyetograph } = await import(`${FS}/src/storm.js`);
const { rng } = await import(`${FS}/src/emulator.js`);
const L = 16, W = 16, ny = 64, nx = L * W, streetY = 10, hy0 = 18, hy1 = 28, side = 3, MMHR = 1 / 3.6e6, N = nx * ny;
const r0 = rng(5), lots = Array.from({ length: L }, () => ({ off: 0.08 * Math.sqrt(-2 * Math.log(r0() + 1e-12)) * Math.cos(2 * Math.PI * r0()), slope: 0.01 + 0.01 * r0(), dish: 0.004 * r0() }));
lots[13].off -= 0.25;
const z = new Float64Array(N);
for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
  const k = j * nx + i;
  if (j < streetY) { z[k] = 10 + 0.003 * (nx - i) + 0.08 * (1 - Math.abs(j - streetY / 2) / (streetY / 2)); continue; }
  const q = Math.floor(i / W), p = lots[q], x = i - q * W;
  let e = 10 + 0.003 * (nx - i) + 0.15 + p.off + 0.02 * Math.min(j - streetY, 8) + p.slope * Math.max(0, j - hy1) + p.dish * (x - W / 2) ** 2 / 8;
  if (q === 4) e -= 0.22 * Math.exp(-((i + 0.5 - (q * W + W / 2)) ** 2 + (j + 0.5 - (hy1 + 5)) ** 2) / (2 * 3.5 ** 2));
  if (q === 10 && j >= hy1) e += 0.30 * Math.min(1, (x + 0.5) / 1.5);
  z[k] = e;
}
const R = rng(1000 + seed), gauss = () => Math.sqrt(-2 * Math.log(R() + 1e-12)) * Math.cos(2 * Math.PI * R());
function blur(a, s) {              // separable Gaussian, edge-clamped
  const h = Math.ceil(3 * s), w = []; let sum = 0; for (let d = -h; d <= h; d++) { w.push(Math.exp(-d * d / (2 * s * s))); sum += w[w.length - 1]; }
  const b = new Float64Array(N), c = new Float64Array(N);
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { let v = 0; for (let d = -h; d <= h; d++) v += w[d + h] * a[j * nx + Math.min(nx - 1, Math.max(0, i + d))]; b[j * nx + i] = v / sum; }
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { let v = 0; for (let d = -h; d <= h; d++) v += w[d + h] * b[Math.min(ny - 1, Math.max(0, j + d)) * nx + i]; c[j * nx + i] = v / sum; }
  return c;
}
function noise(sd, corr) { const a = Float64Array.from({ length: N }, gauss), b = blur(a, corr); let s = 0; for (const v of b) s += v * v; s = Math.sqrt(s / N); return b.map(v => v * sd / s); }
const trueHouse = new Uint8Array(N), house = new Uint8Array(N), paved = new Uint8Array(N);
const sh = arm === 'roof' ? 1 : 0;
for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
  const k = j * nx + i, x = i % W; if (j >= hy0 && j < hy1 && x >= side && x < W - side) trueHouse[k] = 1;
  const xs = (i - sh) % W; if (j - sh >= hy0 && j - sh < hy1 && xs >= side && xs < W - side && i - sh >= 0) house[k] = 1;
  paved[k] = j < streetY ? 1 : 0;
}
if (arm === 'cover') for (let J = 0; J < ny; J += 4) for (let I = 0; I < nx; I += 4) if (R() < 0.15) for (let j = J; j < J + 4; j++) for (let i = I; i < I + 4; i++) paved[j * nx + i] ^= 1;
let zz = z;
if (arm === 'elev_lidar') { const e = noise(0.10, 8); zz = z.map((v, k) => v + e[k]); }
if (arm === 'elev_image') { const e = noise(0.50, 8); zz = z.map((v, k) => v + e[k]); }
if (arm === 'elev_smooth') zz = blur(z, 5);
const mask = new Uint8Array(N).fill(1), manning = new Float64Array(N);
for (let k = 0; k < N; k++) { if (house[k]) mask[k] = 0; manning[k] = paved[k] ? 0.016 : 0.05; }
const t0 = Date.now(), S = new CPUSolver({ nx, ny, dx: 1, z: zz, manning, mask, lts: 3, bc: { east: 'outflow' } }), P = (k) => S.idx(k % nx, (k / nx) | 0);
for (let k = 0; k < N; k++) if (mask[k] && !paved[k]) S.infil[P(k)] = 10 * MMHR * 0.6;
const rf = new Float64Array(S.NX * S.NY); for (let k = 0; k < N; k++) if (mask[k]) rf[P(k)] = 1;
if (arm !== 'leaders') for (let q = 0; q < L; q++) { const cx = q * W + W / 2 + sh; rf[P((hy0 - 1 + sh) * nx + cx)] += 50; rf[P((hy1 + sh) * nx + cx)] += 50; }
S.rainField = rf;
const pf = parsePFDS(readFileSync(`${FS}/tests/fixtures/atlas14-eastwick-pds-metric.txt`, 'utf8'));
const st = hyetograph(pf, { ari: 10, durationMin: 60, blockMin: 5 });
for (let b = 0; b < st.intensity.length + 6; b++) { S.rainRate = b < st.intensity.length ? st.intensity[b] * MMHR : 0; S.run((b + 1) * 300); }
const depth = S.field('maxDepth'), ring = [];
for (let q = 0; q < L; q++) {
  const cells = [];
  for (let j = hy0 - 2; j < hy1 + 2 + sh; j++) for (let i = q * W + side - 2; i < q * W + W - side + 2 + sh; i++) { const k = j * nx + i; if (!trueHouse[k] && !house[k]) cells.push(k); }
  const d = cells.map(k => depth[k]).sort((a, b) => a - b); ring.push(d[Math.floor(0.9 * (d.length - 1))]);
}
writeFileSync(out, JSON.stringify({ arm, seed, ring, seconds: (Date.now() - t0) / 1000, nx, ny, depth: arm === 'base' || seed === 0 ? Array.from(depth, v => +v.toFixed(4)) : undefined, z: arm === 'base' ? Array.from(zz, v => +v.toFixed(4)) : undefined, house: arm === 'base' ? Array.from(trueHouse) : undefined }));
console.log(arm, seed, ((Date.now() - t0) / 1000).toFixed(0) + ' s', ring.map(v => (100 * v).toFixed(1)).join(' '));
