// Protocol 30 case G2: a straight walled channel at an angle on FloodSim's CPU reference solver (square cells).
// Usage: node g2_channel.mjs <FloodSim checkout> <thetaDeg> <widthCells> [dx=1] [T=900] > out.json
// Exact answer: Manning normal depth for the true width (walls frictionless in the 2D model, so the analytic uses
// the bed-only hydraulic radius R = h, which is what a 2D depth-averaged model solves).
const [root, thS, wS, dxS, TS, modeS] = process.argv.slice(2);
const mode = modeS ?? 'wall';   // wall: cells outside the channel are walls (buildings); bank: they are ground 2 m higher
const { CPUSolver } = await import(`${root}/src/solver-cpu.js`);
const th = (+thS) * Math.PI / 180, Wc = +wS, dx = +(dxS ?? 1), T = +(TS ?? 900);
const S = 0.01, n = 0.035, q = 0.25;               // slope, Manning, unit discharge m2/s
const W = Wc * dx, Q = q * W, L = 150;             // physical width (m), discharge, reach length along the axis (m)
const hn = Math.pow(q * n / Math.sqrt(S), 0.6);    // 2D normal depth: q = h^(5/3) S^0.5 / n
const m = 4 * dx + W;                              // margin
const t = [Math.cos(th), Math.sin(th)], nr = [-Math.sin(th), Math.cos(th)];
const nx = Math.ceil((L * t[0] + m + W) / dx), ny = Math.ceil((L * t[1] + 2 * m) / dx);
const P0 = [m, m];
const N = nx * ny, z = new Float64Array(N), mask = new Uint8Array(N), sAx = new Float64Array(N);
let nSrc = 0;
for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
  const k = j * nx + i, px = (i + 0.5) * dx - P0[0], py = (j + 0.5) * dx - P0[1];
  const s = px * t[0] + py * t[1], d = px * nr[0] + py * nr[1];
  sAx[k] = s; z[k] = -S * s;
  if (s >= 0 && Math.abs(d) <= W / 2) { mask[k] = 1; if (s < 4 * dx) nSrc++; }
  else if (mode === 'bank' && s >= -2 * dx) { z[k] += 2.0; }
}
function sAxMask() { const mm = new Uint8Array(N); for (let k = 0; k < N; k++) mm[k] = sAx[k] >= -2 * dx ? 1 : 0; return mm; }
const sol = new CPUSolver({ nx, ny, dx, z, manning: n, mask: mode === 'bank' ? sAxMask() : mask, bc: { west: 'wall', south: 'wall', east: 'outflow', north: 'outflow' } });
const rf = new Float64Array(sol.NX * sol.NY);
for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const k = j * nx + i; if (mask[k] && sAx[k] < 4 * dx) rf[sol.idx(i, j)] = 1; }
sol.rainField = rf; sol.rainRate = Q / (nSrc * dx * dx);   // m/s over the source cells
const win = []; for (let k = 0; k < N; k++) if (mask[k] && sAx[k] > 0.35 * L && sAx[k] < 0.6 * L) win.push(k);
const read = () => { const h = sol.field('h'); let a = 0; for (const k of win) a += h[k]; return a / win.length; };
sol.run(T * 2 / 3); const h1 = read(); sol.run(T); const h2 = read();
// discharge across a section at s = 0.5 L: sum of (hu, hv) . t over cells in a 1-cell band
const H = sol.field('h'), HU = sol.field('hu'), HV = sol.field('hv'); let qs = 0, nb = 0;
for (let k = 0; k < N; k++) if (mask[k] && Math.abs(sAx[k] - 0.5 * L) < 0.5 * dx / Math.max(t[0], t[1])) { qs += HU[k] * t[0] + HV[k] * t[1]; nb++; }
const Qsec = qs * dx * dx / (dx / Math.max(t[0], t[1]));   // band area / band length along the axis
const area = win.length * dx * dx / (0.25 * L);           // wetted plan area per metre of axis = effective width
const prof = []; for (let b = 0; b < 10; b++) { let a = 0, c = 0; for (let k = 0; k < N; k++) if (mask[k] && sAx[k] >= b * L / 10 && sAx[k] < (b + 1) * L / 10) { a += H[k]; c++; } prof.push(+(a / c).toFixed(3)); }
console.log(JSON.stringify({ mode, prof, theta: +thS, width_cells: Wc, dx, W, hn, h: h2, h_prev: h1, err: h2 / hn - 1,
  eff_width: area, Q, Q_section: Qsec, cells: N, mass: sol.massBalance().rel }));
