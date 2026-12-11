"""Protocol 45G A1, S4: step-forward networks on FloodSim CPU output; training recipes compared on 90-minute rollouts.
  python physics/rollout45/s4_train.py <data dir> <seed> <out.json>
Arms: TF, NOISE, PUSH, FLUX, FLUX+NOISE (see PROTOCOL-45G.md A1). Small CNN from scratch, CPU."""
import json, os, sys, time
import numpy as np, torch, torch.nn as nn, torch.nn.functional as F
D, seed, outp = sys.argv[1], int(sys.argv[2]), sys.argv[3]
torch.set_num_threads(1); n, T, DT, HS = 48, 180, 30.0, 0.05
def scene(s):
    g = lambda k: np.fromfile(f"{D}/s{s}.{k}.f32", np.float32)
    h = g("h").reshape(T + 1, n, n); z = g("z").reshape(n, n); m = g("mask").reshape(n, n); rf = g("rf").reshape(n, n)
    edge = np.zeros((n, n), np.float32); edge[0] = edge[-1] = 1; edge[:, 0] = edge[:, -1] = 1
    stat = np.stack([(z - z[m > 0].mean()) / 0.2, m, (g("man").reshape(n, n) < 0.03).astype(np.float32), np.log1p(rf) / 4, edge])
    return dict(h=torch.tensor(h), stat=torch.tensor(stat), rain=torch.tensor(g("rain")), rf=torch.tensor(rf), m=torch.tensor(m))
TR, DEV, TE = [scene(s) for s in range(36)], [scene(s) for s in range(36, 40)], [scene(s) for s in range(40, 48)]

class Net(nn.Module):
    def __init__(s, flux):
        super().__init__(); s.flux = flux; c = 32
        s.inp = nn.Conv2d(7, c, 3, padding=1)
        s.body = nn.ModuleList([nn.Conv2d(c, c, 3, padding=d, dilation=d) for d in (1, 2, 1, 2, 1)])
        s.out = nn.Conv2d(c, 3 if flux else 1, 1); nn.init.zeros_(s.out.weight); nn.init.zeros_(s.out.bias)
    def forward(s, h, stat, rain, rf, m):
        """h [B,n,n] m; rain [B] m/s. Returns the next depth."""
        r = (rain[:, None, None] * rf) * DT                                  # rain depth this step (roof leaders included)
        x = torch.cat([(h / HS)[:, None], stat, (rain[:, None, None, None] / 2e-5).expand(-1, 1, n, n)], 1)
        y = F.gelu(s.inp(x))
        for l in s.body: y = y + F.gelu(l(y))
        o = s.out(y)
        if not s.flux: return F.relu(h + HS * o[:, 0]) * m
        fx, fy, sink = HS * o[:, 0], HS * o[:, 1], HS * F.softplus(o[:, 2] - 4)   # depth moved east / north out of each cell, and lost (soak, edge)
        fx = fx * m * F.pad(m[:, :, 1:], (0, 1)) ; fy = fy * m * F.pad(m[:, 1:], (0, 0, 0, 1))   # no flow into houses; last column / row: none (edge loss goes in sink)
        fxw = F.pad(fx[:, :, :-1], (1, 0)); fys = F.pad(fy[:, :-1], (0, 0, 1, 0))                # what the west / south neighbour sends
        out = F.relu(fx) + F.relu(-fxw) + F.relu(fy) + F.relu(-fys) + sink
        k = torch.clamp((h + r) / (out + 1e-9), max=1.0)                      # a cell cannot give more water than it has
        ke = F.pad(k[:, :, 1:], (0, 1)); kn = F.pad(k[:, 1:], (0, 0, 0, 1))
        gx = F.relu(fx) * k - F.relu(-fx) * ke; gy = F.relu(fy) * k - F.relu(-fy) * kn
        gxw = F.pad(gx[:, :, :-1], (1, 0)); gys = F.pad(gy[:, :-1], (0, 0, 1, 0))
        return F.relu(h + r - gx + gxw - gy + gys - sink * k) * m

def batch(rng, B, k=1):
    S = [TR[i] for i in rng.integers(0, len(TR), B)]; t = rng.integers(0, T - k + 1, B)
    return (torch.stack([s["h"][ti:ti + k + 1] for s, ti in zip(S, t)]), torch.stack([s["stat"] for s in S]),
            torch.stack([s["rain"][ti:ti + k] for s, ti in zip(S, t)]), torch.stack([s["rf"] for s in S]), torch.stack([s["m"] for s in S]))
def noisy(h, lvl, g):
    s = torch.rand(h.shape[0], 1, 1, generator=g) * lvl
    return F.relu(h * torch.exp(s * torch.randn(h.shape, generator=g)) + 0.1 * s * HS * torch.randn(h.shape, generator=g) * (F.max_pool2d(h[:, None], 5, 1, 2)[:, 0] > 1e-4))
def train(arm, lvl=0.0, steps=int(os.environ.get("STEPS", 2500)), B=8):
    torch.manual_seed(seed); rng = np.random.default_rng(seed); g = torch.Generator().manual_seed(seed)
    net = Net("FLUX" in arm); opt = torch.optim.AdamW(net.parameters(), 2e-3); sch = torch.optim.lr_scheduler.OneCycleLR(opt, 2e-3, total_steps=steps)
    k = 4 if arm == "PUSH" else 1
    for it in range(steps):
        H, st, rn, rf, m = batch(rng, B, k); h = H[:, 0] * m; loss = 0
        if "NOISE" in arm: h = noisy(h, lvl, g) * m
        for j in range(k):
            h = net(h, st, rn[:, j], rf, m); loss = loss + (((h - H[:, j + 1] * m) / HS) ** 2).mean()
        opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(net.parameters(), 1.0); opt.step(); sch.step()
    return net
@torch.no_grad()
def roll(net, S):
    st = torch.stack([s["stat"] for s in S]); rf = torch.stack([s["rf"] for s in S]); m = torch.stack([s["m"] for s in S]); H = torch.stack([s["h"] for s in S]) * m[:, None]
    h = H[:, 0].clone(); rm, vol, peak = [], [], torch.zeros_like(h)
    for t in range(T):
        h = net(h, st, torch.stack([s["rain"][t] for s in S]), rf, m); h = torch.nan_to_num(h, 0, 10, 0).clamp(0, 10); peak = torch.maximum(peak, h)
        wet = (H[:, t + 1] > 1e-3).float(); rm.append(torch.sqrt((((h - H[:, t + 1]) ** 2) * wet).sum((1, 2)) / wet.sum((1, 2)).clamp(min=1)).mean().item())
        vol.append(((h.sum((1, 2)) - H[:, t + 1].sum((1, 2))) / H[:, t + 1].sum((1, 2)).clamp(min=1e-6)).abs().median().item())
    tp = H.max(1).values; w = (tp > 0.01).float()
    return dict(curve=rm, rmse_60=rm[119], rmse_90=rm[-1], vol_90=vol[-1], vol_60=vol[119], peak_rmse=torch.sqrt((((peak - tp) ** 2) * w).sum((1, 2)) / w.sum((1, 2)).clamp(min=1)).mean().item(),
                true_peak_mean=float((tp * w).sum() / w.sum()))
out = {"seed": seed, "arms": {}, "dev": {}}; t0 = time.time()
for arm in ("TF", "FLUX", "PUSH"):
    out["arms"][arm] = roll(train(arm), TE); print(arm, round(out["arms"][arm]["rmse_90"], 4), round(time.time() - t0), "s", flush=True)
for arm in ("NOISE", "FLUX+NOISE"):
    best = None
    for lvl in (0.15, 0.5):
        net = train(arm, lvl); d = roll(net, DEV)["rmse_90"]; out["dev"][f"{arm}@{lvl}"] = d
        if best is None or d < best[0]: best = (d, lvl, net)
    out["arms"][arm] = dict(roll(best[2], TE), level=best[1]); print(arm, best[1], round(out["arms"][arm]["rmse_90"], 4), round(time.time() - t0), "s", flush=True)
json.dump(out, open(outp, "w"))
