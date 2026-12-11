"""Protocol 45G sandbox S1: do teacher forcing / noise ("diffusion forcing") / pushforward ("self forcing") training
recipes change how a step-forward emulator's error grows, on a chaotic toy (W) and a flood-like toy (F)?
  python physics/rollout45/s1_rollout.py W|F > results/physics/rollout45/s1_W.json
Emulator: one shared local stencil -> random tanh features + ridge (numpy only, closed form, seconds).
"""
import json, sys
import numpy as np

# ----------------------------------------------------------------------------------------------- emulator family
class RF:
    def __init__(self, d, m, rng, scale=1.0):
        self.W = rng.normal(size=(d, m)) * scale / np.sqrt(d); self.b = rng.uniform(-1, 1, m); self.beta = None
    def phi(self, X): return np.c_[np.tanh(X @ self.W + self.b), X, np.ones(len(X))]
    def fit(self, X, Y, lam=1e-6):
        P = self.phi(X); A = P.T @ P; A[np.diag_indices_from(A)] += lam * len(X); self.beta = np.linalg.solve(A, P.T @ Y); return self
    def __call__(self, X): return self.phi(X) @ self.beta

# ----------------------------------------------------------------------------------------------- world W: Lorenz-96
NW, FW, DT = 40, 8.0, 0.05
def l96(x): return (np.roll(x, -1, -1) - np.roll(x, 2, -1)) * np.roll(x, 1, -1) - x + FW
def stepW(x, n=5):
    h = DT / n
    for _ in range(n):
        k1 = l96(x); k2 = l96(x + h / 2 * k1); k3 = l96(x + h / 2 * k2); k4 = l96(x + h * k3); x = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return x
def trajW(rng, T, B):
    x = FW + rng.normal(size=(B, NW)); 
    for _ in range(400): x = stepW(x)
    out = [x]
    for _ in range(T): out.append(stepW(out[-1]))
    return np.array(out)                                   # [T+1, B, N]
SW = 3.64                                                   # climate sd of L96 at F = 8
def stenW(x): return np.stack([np.roll(x, s, -1) for s in (2, 1, 0, -1, -2)], -1).reshape(-1, 5) / SW
class EmuW:
    def __init__(self, rng): self.f = RF(5, 300, rng, 2.0)
    def fit(self, X, Y): self.f.fit(stenW(X), ((Y - X) / SW).reshape(-1, 1)); return self
    def step(self, x): return x + SW * self.f(stenW(x)).reshape(x.shape)

# ----------------------------------------------------------------------------------------------- world F: 1-D flood
NF, DX, G, MAN, DTE = 128, 2.0, 9.81, 0.035, 10.0
def groundF(rng, B):
    x = np.arange(NF) * DX; z = 0.004 * (x[-1] - x)[None] + np.zeros((B, 1))
    for _ in range(6):
        c = rng.uniform(0, x[-1], (B, 1)); w = rng.uniform(4, 20, (B, 1)); a = rng.uniform(-0.25, 0.25, (B, 1)); z = z + a * np.exp(-(x[None] - c) ** 2 / (2 * w ** 2))
    return z
def rainF(rng, B, T):                                       # m/s per emulator step: a design-storm-like pulse
    t = np.arange(T)[:, None]; pk = rng.uniform(40, 160, (1, B)); wd = rng.uniform(20, 60, (1, B)); tot = rng.uniform(0.02, 0.09, (1, B))
    r = np.exp(-(t - pk) ** 2 / (2 * wd ** 2)); return r / r.sum(0) * tot / DTE
def solveF(z, h, q, rain, dt=0.25):                         # local-inertial (Bates et al. 2010), one emulator step; returns face volumes too
    vol = np.zeros((h.shape[0], NF + 1))
    for _ in range(int(DTE / dt)):
        eta = z + h; hf = np.maximum(np.maximum(eta[:, 1:], eta[:, :-1]) - np.maximum(z[:, 1:], z[:, :-1]), 0)
        S = (eta[:, 1:] - eta[:, :-1]) / DX
        qn = np.where(hf > 1e-4, (q - G * hf * dt * S) / (1 + G * dt * MAN ** 2 * np.abs(q) / np.maximum(hf, 1e-4) ** (7 / 3)), 0.0)
        qn = np.clip(qn, -h[:, 1:] * DX / dt / 2, h[:, :-1] * DX / dt / 2)      # cannot take more than half a cell's water per step
        qout = np.minimum(h[:, -1] * np.sqrt(G * np.maximum(h[:, -1], 0)), h[:, -1] * DX / dt / 2)   # free outfall, right end
        qa = np.c_[np.zeros(len(h)), qn, qout]
        h = np.maximum(h + dt / DX * (qa[:, :-1] - qa[:, 1:]) + rain[:, None] * dt, 0); q = qn; vol += qa * dt
    return h, q, vol
def trajF(rng, T, B):
    z = groundF(rng, B); R = rainF(rng, B, T); h = np.zeros((B, NF)); q = np.zeros((B, NF - 1)); H = [h]; V = []
    for t in range(T): h, q, v = solveF(z, h, q, R[t]); H.append(h); V.append(v)
    return np.array(H), z, R, np.array(V)                   # [T+1,B,N], [B,N], [T,B], [T,B,N+1]
K = 4; HS, ZS, RS = 0.05, 0.05, 1e-5
def stenF(h, z, r):                                         # per cell: depths and ground relative to the cell, rain
    hp = np.pad(h, ((0, 0), (K, K)), mode="edge"); zp = np.pad(z, ((0, 0), (K, K)), mode="edge")
    cols = [hp[:, K + s:K + s + NF] / HS for s in range(-K, K + 1)] + [np.clip((zp[:, K + s:K + s + NF] - z) / ZS, -8, 8) for s in range(-K, K + 1) if s]
    return np.stack(cols + [np.repeat(r[:, None], NF, 1) / RS], -1).reshape(-1, 4 * K + 2)
def stenFace(h, z, r):                                      # per interior face: 2K cells around it
    hp = np.pad(h, ((0, 0), (K, K)), mode="edge"); zp = np.pad(z, ((0, 0), (K, K)), mode="edge"); zf = 0.5 * (z[:, 1:] + z[:, :-1])
    cols = [hp[:, K + s:K + s + NF - 1] / HS for s in range(-K + 1, K + 1)] + [np.clip((zp[:, K + s:K + s + NF - 1] - zf) / ZS, -8, 8) for s in range(-K + 1, K + 1)]
    return np.stack(cols + [np.repeat(r[:, None], NF - 1, 1) / RS], -1).reshape(-1, 4 * K + 1)
class EmuF:
    def __init__(self, rng, flux=False): self.flux = flux; self.f = RF(4 * K + (1 if flux else 2), 400, rng, 1.0)
    def fit(self, X, Y, lam=1e-5):
        h, z, r = X
        if self.flux: self.f.fit(stenFace(h, z, r), (Y[:, 1:-1] / DX / HS).reshape(-1, 1), lam)      # Y = face volumes
        else: self.f.fit(stenF(h, z, r), ((Y - h) / HS).reshape(-1, 1), lam)                         # Y = next depth
        return self
    def step(self, h, z, r):
        if not self.flux: return np.maximum(h + HS * self.f(stenF(h, z, r)).reshape(h.shape), 0)
        v = HS * DX * self.f(stenFace(h, z, r)).reshape(len(h), NF - 1)
        v = np.clip(v, -h[:, 1:] * DX / 2, h[:, :-1] * DX / 2)                                        # a face cannot move water that is not there
        vout = np.minimum(h[:, -1] * np.sqrt(G * h[:, -1]) * DTE, h[:, -1] * DX / 2); va = np.c_[np.zeros(len(h)), v, vout]
        return np.maximum(h + (va[:, :-1] - va[:, 1:]) / DX + r[:, None] * DTE, 0)

# ----------------------------------------------------------------------------------------------- recipes + scoring
def run_W(seed):
    rng = np.random.default_rng(seed); tr = trajW(rng, 300, 12); dev = trajW(rng, 400, 24); te = trajW(rng, 2000, 48)
    X, Y, Y2 = tr[:-2].reshape(-1, NW), tr[1:-1].reshape(-1, NW), tr[2:].reshape(-1, NW)
    def valid(m, tj, T=400):
        x = tj[0].copy(); vt = np.full(len(x), T, float); alive = np.ones(len(x), bool); curve = []
        for t in range(1, T + 1):
            x = np.clip(m.step(x), -1e3, 1e3); e = np.sqrt(((x - tj[t]) ** 2).mean(1)) / SW; curve.append(e)
            hit = alive & (e > 0.5); vt[hit] = t; alive &= ~hit
        return vt * DT, np.array(curve)
    def long(m, tj, T=2000):
        x = tj[0].copy(); blown = np.zeros(len(x), bool); keep = []
        for t in range(T):
            x = m.step(x); blown |= ~np.isfinite(x).all(1) | (np.abs(x) > 50).any(1); x = np.nan_to_num(np.clip(x, -1e3, 1e3))
            if t >= 500: keep.append(x[~blown])
        k = np.concatenate(keep) if keep and len(keep[0]) else np.zeros((1, NW))
        return float(blown.mean()), float(k.mean()), float(k.std())
    tf = EmuW(np.random.default_rng(seed + 1)).fit(X, Y); e1 = float(np.sqrt(((tf.step(X) - Y) ** 2).mean()))
    arms = {"TF": tf}
    best = None
    for mult in (1, 3, 10, 30):                               # noise level picked on DEV
        s = rng.uniform(0, mult * e1, (len(X), 1)); Xn = X + s * rng.normal(size=X.shape)
        m = EmuW(np.random.default_rng(seed + 1)).fit(np.r_[X, Xn], np.r_[Y, Y]); v = np.median(valid(m, dev)[0])
        if best is None or v > best[0]: best = (v, mult, m)
    arms["NOISE"] = best[2]; noise_mult = best[1]
    best = None; Xa, Ya = X, Y; m = tf
    for rounds in (1, 2, 3):                                  # pushforward rounds picked on DEV
        Xp = m.step(X); Xa, Ya = np.r_[Xa, Xp], np.r_[Ya, Y2]
        m = EmuW(np.random.default_rng(seed + 1)).fit(Xa, Ya); v = np.median(valid(m, dev)[0])
        if best is None or v > best[0]: best = (v, rounds, m)
    arms["PUSH"] = best[2]; push_rounds = best[1]
    out = {"seed": seed, "one_step_rmse_TF": e1, "noise_mult": noise_mult, "push_rounds": push_rounds, "arms": {}}
    for k, m in arms.items():
        vt, curve = valid(m, te[:401]); b, mu, sd = long(m, te)
        out["arms"][k] = {"valid_time_median": float(np.median(vt)), "blowup_share": b, "clim_mean": mu, "clim_sd": sd,
                          "curve_med": np.median(curve, 1).tolist(), "one_step": float(np.sqrt(((m.step(X) - Y) ** 2).mean()))}
    out["truth_clim"] = [float(te[500:].mean()), float(te[500:].std())]
    return out

def run_F(seed):
    rng = np.random.default_rng(seed); T = 360
    def pairs(B): H, z, R, V = trajF(rng, T, B); return H, z, R, V
    Htr, ztr, Rtr, Vtr = pairs(24); Hd, zd, Rd, _ = pairs(12); Ht, zt, Rt, _ = pairs(32)
    flat = lambda H, z, R: (H[:-1].reshape(-1, NF), np.tile(z, (T, 1)), R.reshape(-1))
    h0, zz, rr = flat(Htr, ztr, Rtr); Y = Htr[1:].reshape(-1, NF); Vf = Vtr.reshape(-1, NF + 1)
    sub = rng.choice(len(h0), 2500, replace=False)            # same data budget for every arm
    def roll(m, H, z, R):
        h = H[0].copy(); e = []; vol = []
        for t in range(T):
            h = m.step(h, z, R[t]); e.append(np.sqrt(((h - H[t + 1]) ** 2).mean(1))); vol.append((h.sum(1) - H[t + 1].sum(1)) / np.maximum(H[t + 1].sum(1), 1e-9))
        return np.array(e), np.array(vol)
    mk = lambda flux=False: EmuF(np.random.default_rng(seed + 1), flux)
    X = (h0[sub], zz[sub], rr[sub]); tf = mk().fit(X, Y[sub]); e1 = float(np.sqrt(((tf.step(*X) - Y[sub]) ** 2).mean()))
    arms = {"TF": tf, "FLUX": mk(True).fit(X, Vf[sub])}
    best = None
    for mult in (1, 3, 10, 30):
        s = rng.uniform(0, mult * e1, (len(sub), 1)); hn = np.maximum(X[0] + s * rng.normal(size=X[0].shape) * (X[0] > 0), 0)
        m = mk().fit((np.r_[X[0], hn], np.r_[X[1], X[1]], np.r_[X[2], X[2]]), np.r_[Y[sub], Y[sub]]); v = roll(m, Hd, zd, Rd)[0][-1].mean()
        if best is None or v < best[0]: best = (v, mult, m)
    arms["NOISE"] = best[2]; noise_mult = best[1]
    # pushforward: model's own next state as input, true state after that as target
    ok = sub[(sub % (T * 24)) < len(h0) - 24]; ok = ok[((ok // 24) < T - 1)]           # rows that have a successor step
    best = None; m = tf; Xa = [X[0]], [X[1]], [X[2]]; Ya = [Y[sub]]
    for rounds in (1, 2, 3):
        hp = m.step(h0[ok], zz[ok], rr[ok]); Xa[0].append(hp); Xa[1].append(zz[ok]); Xa[2].append(rr[ok + 24]); Ya.append(Y[ok + 24])
        m = mk().fit(tuple(np.concatenate(a) for a in Xa), np.concatenate(Ya)); v = roll(m, Hd, zd, Rd)[0][-1].mean()
        if best is None or v < best[0]: best = (v, rounds, m)
    arms["PUSH"] = best[2]
    out = {"seed": seed, "one_step_rmse_TF": e1, "noise_mult": noise_mult, "push_rounds": best[1], "arms": {},
           "mean_peak_depth": float(Ht.max(0).mean()), "mean_depth_1h": float(Ht[-1].mean())}
    for k, m in arms.items():
        e, vol = roll(m, Ht, zt, Rt)
        out["arms"][k] = {"rmse_1h": float(e[-1].mean()), "rmse_peak": float(e.mean(1).max()), "vol_err_1h": float(np.median(vol[-1])),
                          "vol_err_abs_1h": float(np.median(np.abs(vol[-1]))), "curve_mean": e.mean(1).tolist(), "vol_curve": np.median(vol, 1).tolist()}
    return out

if __name__ == "__main__":
    which = sys.argv[1]; seeds = range(5)
    print(json.dumps([{"W": run_W, "F": run_F}[which](s) for s in seeds]))
