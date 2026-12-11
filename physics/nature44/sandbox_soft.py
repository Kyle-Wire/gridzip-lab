"""Protocol 44N A1 sandbox: does softening a sharp photo make the round-7 vote miss trees, and does sharpening a
soft one bring them back? Inference only. Needs the climate-home-inspection tools/nature/unet2.py on PYTHONPATH.
Usage: python -m physics.nature44.sandbox_soft <nature data dir> <site> <soften|sharpen> <out.json>"""
import json, sys
import numpy as np, torch
from scipy.ndimage import gaussian_filter, uniform_filter
from unet2 import UNet2
from physics.nature44.table import META

D, site, mode, OUT = sys.argv[1:5]; torch.set_num_threads(2); N = 2048
pre = META[site][0]; d = f"{D}/{pre}_{site}"
naip = np.load(f"{d}/naip.npy"); lab = np.load(f"{d}/lab_v5.npy"); ndvi = np.load(f"{d}/ndvi.npy"); tm = np.load(f"{d}/tm7.npy")
best = None      # the window with the most reference tree cells, on a coarse grid
for r in range(0, lab.shape[0] - N + 1, 320):
    for c in range(0, lab.shape[1] - N + 1, 320):
        v = int((lab[r:r + N, c:c + N] == 3).sum())
        if best is None or v > best[0]: best = (v, r, c)
_, r0, c0 = best; x0 = naip[:, r0:r0 + N, c0:c0 + N].astype(np.float32); L = lab[r0:r0 + N, c0:c0 + N]; ok = (L < 6) & tm[r0:r0 + N, c0:c0 + N]
plant = ndvi[r0:r0 + N, c0:c0 + N] > 0.12
nets = []
for s in (0, 1, 2):
    net = UNet2(c=16, ctx=True); net.load_state_dict(torch.load(f"{D}/r2/r7_s{s}.pt")); net.eval(); nets.append(net)


def texture(x):
    nir = x[3]; m = uniform_filter(nir, 5); return float(np.sqrt(np.maximum(uniform_filter(nir * nir, 5) - m * m, 0))[plant].mean())


def apply(x, k):      # k < 0: blur with sigma -k; k > 0: unsharp mask, amount k, sigma 1.5
    if k == 0: return x
    if k < 0: return np.stack([gaussian_filter(b, -k) for b in x])
    return np.clip(np.stack([b + k * (b - gaussian_filter(b, 1.5)) for b in x]), 0, 255)


def to_texture(target):
    lo, hi = (-3.0, 0.0) if mode == "soften" else (0.0, 6.0)
    for _ in range(14):
        mid = (lo + hi) / 2
        if texture(apply(x0, mid)) < target: lo = mid
        else: hi = mid
    return (lo + hi) / 2


def predict(x):
    x = np.round(x).astype(np.uint8); H = W = N; PAD = 880; xp = np.pad(x, ((0, 0), (PAD, PAD), (PAD, PAD)), mode="reflect")
    pred = np.zeros((H, W), np.uint8); S, M = 512, 32; p = S + 2 * M
    with torch.no_grad():
        for r in range(0, H, S):
            for c in range(0, W, S):
                ra, ca = max(min(r - M, H - p), 0), max(min(c - M, W - p), 0)
                t = torch.from_numpy(x[:, ra:ra + p, ca:ca + p].astype(np.float32))[None] / 255
                w = xp[:, ra + PAD - 3 * p // 2:ra + PAD + 5 * p // 2, ca + PAD - 3 * p // 2:ca + PAD + 5 * p // 2]
                xc = torch.from_numpy(w.reshape(4, p, 4, p, 4).mean((2, 4)).astype(np.float32))[None] / 255; pr = 0
                for net in nets:
                    pr = pr + torch.softmax(net(t, xc)[0], 1)
                    for dims in ((2,), (3,), (2, 3)): pr = pr + torch.softmax(net(t.flip(dims), xc.flip(dims))[0], 1).flip(dims)
                k = pr[0].argmax(0).numpy(); pred[r:min(r + S, H), c:min(c + S, W)] = k[r - ra:r - ra + min(S, H - r), c - ca:c - ca + min(S, W - c)]
    return pred


def score(p):
    rt = (L == 3) & ok; pt = (p == 3) & ok; alive_r = (L >= 3) & ok; alive_p = (p >= 3) & (p <= 5) & ok
    return {"recall": float((rt & pt).sum() / max(rt.sum(), 1)), "precision": float((rt & pt).sum() / max(pt.sum(), 1)), "iou": float((rt & pt).sum() / max((rt | pt).sum(), 1)),
            "agree": float(((p == L) & ok).sum() / ok.sum()), "living_ref": float(100 * alive_r.sum() / ok.sum()), "living_net": float(100 * alive_p.sum() / ok.sum())}


res = {"site": site, "mode": mode, "window": [r0, c0, N], "runs": []}
for target in ([None, 14, 11] if mode == "soften" else [None, 16, 19]):
    k = 0.0 if target is None else to_texture(target); x = apply(x0, k)
    o = {"target": target, "k": k, "texture": texture(np.round(x))}; o.update(score(predict(x))); res["runs"].append(o); print(site, o, flush=True)
    json.dump(res, open(OUT, "w"), indent=1)
