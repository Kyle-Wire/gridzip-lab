"""Protocol 44N A2: score one or more single networks (flips averaged) on the fixed 2,048-cell window of each spent
place, as flown and (two sharp places) softened to texture 11.
Usage: python -m physics.nature44.sandbox_train <nature data dir> <out.json> <model name> <site,site,...>"""
import json, sys
import numpy as np, torch
from scipy.ndimage import gaussian_filter, uniform_filter
from unet2 import UNet2
from physics.nature44.table import META

D, OUT, name, sites = sys.argv[1:5]; torch.set_num_threads(2); N = 2048
net = UNet2(c=16, ctx=True); net.load_state_dict(torch.load(f"{D}/r2/{name}.pt")); net.eval()


def predict(x):
    x = np.round(x).astype(np.uint8); PAD = 880; xp = np.pad(x, ((0, 0), (PAD, PAD), (PAD, PAD)), mode="reflect")
    pred = np.zeros((N, N), np.uint8); S, M = 512, 32; p = S + 2 * M
    with torch.no_grad():
        for r in range(0, N, S):
            for c in range(0, N, S):
                ra, ca = max(min(r - M, N - p), 0), max(min(c - M, N - p), 0)
                t = torch.from_numpy(x[:, ra:ra + p, ca:ca + p].astype(np.float32))[None] / 255
                w = xp[:, ra + PAD - 3 * p // 2:ra + PAD + 5 * p // 2, ca + PAD - 3 * p // 2:ca + PAD + 5 * p // 2]
                xc = torch.from_numpy(w.reshape(4, p, 4, p, 4).mean((2, 4)).astype(np.float32))[None] / 255
                pr = torch.softmax(net(t, xc)[0], 1)
                for dims in ((2,), (3,), (2, 3)): pr = pr + torch.softmax(net(t.flip(dims), xc.flip(dims))[0], 1).flip(dims)
                k = pr[0].argmax(0).numpy(); pred[r:min(r + S, N), c:min(c + S, N)] = k[r - ra:r - ra + min(S, N - r), c - ca:c - ca + min(S, N - c)]
    return pred


res = {}
for site in sites.split(","):
    pre = META[site][0]; d = f"{D}/{pre}_{site}"; naip = np.load(f"{d}/naip.npy", mmap_mode="r"); lab = np.load(f"{d}/lab_v5.npy"); tm = np.load(f"{d}/tm7.npy")
    best = None
    for r in range(0, lab.shape[0] - N + 1, 320):
        for c in range(0, lab.shape[1] - N + 1, 320):
            v = int((lab[r:r + N, c:c + N] == 3).sum())
            if best is None or v > best[0]: best = (v, r, c)
    _, r0, c0 = best; x0 = np.asarray(naip[:, r0:r0 + N, c0:c0 + N], np.float32); L = lab[r0:r0 + N, c0:c0 + N]; ok = (L < 6) & tm[r0:r0 + N, c0:c0 + N]
    plant = np.load(f"{d}/ndvi.npy", mmap_mode="r")[r0:r0 + N, c0:c0 + N] > 0.12

    def score(p):
        rt = (L == 3) & ok; pt = (p == 3) & ok
        return {"recall": float((rt & pt).sum() / max(rt.sum(), 1)), "precision": float((rt & pt).sum() / max(pt.sum(), 1)), "iou": float((rt & pt).sum() / max((rt | pt).sum(), 1)),
                "agree": float(((p == L) & ok).sum() / ok.sum()), "living_ref": float(100 * ((L >= 3) & ok).sum() / ok.sum()), "living_net": float(100 * ((p >= 3) & (p <= 5) & ok).sum() / ok.sum())}

    o = {"flown": score(predict(x0))}
    if site in ("spokane_wa", "flagstaff_az"):
        def tex(x):
            m = uniform_filter(x[3], 5); return float(np.sqrt(np.maximum(uniform_filter(x[3] * x[3], 5) - m * m, 0))[plant].mean())
        lo, hi = 0.0, 3.0
        for _ in range(14):
            mid = (lo + hi) / 2
            if tex(np.stack([gaussian_filter(b, mid) for b in x0])) > 11: lo = mid
            else: hi = mid
        o["soft11"] = score(predict(np.stack([gaussian_filter(b, (lo + hi) / 2) for b in x0]))); o["soft_sigma"] = (lo + hi) / 2
    res[site] = o; print(name, site, {k: (round(v["recall"], 3), round(v["iou"], 3)) for k, v in o.items() if isinstance(v, dict)}, flush=True)
    json.dump(res, open(OUT, "w"), indent=1)
