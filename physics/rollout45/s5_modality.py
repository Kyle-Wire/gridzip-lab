"""Protocol 45G A1, S5: modality forcing on the nature land-cover network.
  python physics/rollout45/s5_modality.py train PHOTO|MF <nature code dir> <data dir> <out.pt> [iters]
  python physics/rollout45/s5_modality.py score <nature code dir> <data dir> <photo.pt> <mf.pt> <out.json>
MF = the same UNet2 (c=16, context branch) with two more input channels: lidar height above ground and how much of it
is there (1 clean, 0.5 degraded, 0 hidden). In training a third of samples see clean height, a third none, a third a
degraded copy. Labels are the lidar + greenness reference (lab_v5), so 'clean' scores are a consistency check only."""
import sys, os, json, time, numpy as np, torch, torch.nn.functional as F
from scipy import ndimage as ndi
mode = sys.argv[1]
CODE = sys.argv[3] if mode == "train" else sys.argv[2]; sys.path.insert(0, CODE)
from unet2 import UNet2
TRAIN = "wide_albuquerque_nm wide_birmingham_al wide_columbus_oh wide_fresno_ca wide_houston_tx wide_kansascity_mo wide_lasvegas_nv wide_nashville_tn wide_sandiego_ca wide_westhartford_ct".split()
DEV = "hard_yuma_az hard_lakehavasu_az hard_champaign_il hard_siouxfalls_sd hard_coeurdalene_id hard_kalispell_mt".split()
P, B, PAD, HSC = 128, 8, 880, 20.0

def degrade(h, rng, blur_m=None, swap=0.15):
    """Old or coarse lidar: blurred to blur_m metres, and patches where crowns are missing or phantom."""
    s = (blur_m if blur_m is not None else rng.uniform(3, 10)) / 0.6
    hd = ndi.gaussian_filter(h.astype(np.float32), s) if s > 0 else h.astype(np.float32).copy()
    if swap > 0:
        f = ndi.gaussian_filter(rng.normal(size=h.shape).astype(np.float32), 12); lo, hi = np.quantile(f[::4, ::4], [swap / 2, 1 - swap / 2])
        hd[f < lo] = 0.0; hd[f > hi] = rng.uniform(6, 15)
    return hd
def rule_map(ndvi_plant, h):
    lab = np.full(h.shape, 2, np.uint8); lab[~ndvi_plant & (h >= 2.5)] = 1; lab[ndvi_plant & (h < 1)] = 5; lab[ndvi_plant & (h >= 1) & (h < 4)] = 4; lab[ndvi_plant & (h >= 4)] = 3; return lab
def load(d):
    x = np.load(d + "/naip.npy"); return dict(x=x, xp=np.pad(x, ((0, 0), (PAD, PAD), (PAD, PAD)), mode="reflect"), lab=np.load(d + "/lab_v5.npy"), h=np.load(d + "/h_v5.npy").astype(np.float32).clip(0, 60))
def ctx_of(S, r, c, p):
    w = S["xp"][:, r + PAD - 3 * p // 2:r + PAD + 5 * p // 2, c + PAD - 3 * p // 2:c + PAD + 5 * p // 2]; return w.reshape(4, p, 4, p, 4).mean((2, 4))
def pack(x, xc, h, flag, mf):
    """x, xc: [B,4,p,p] in 0..1; h: [B,p,p] metres or None."""
    if not mf: return x, xc
    hh = torch.zeros_like(x[:, :1]) if h is None else (h[:, None] / HSC)
    return torch.cat([x, hh, torch.full_like(x[:, :1], flag) if not torch.is_tensor(flag) else flag], 1), torch.cat([xc, torch.zeros_like(xc[:, :2])], 1)

if mode == "train":
    arm, D, pt = sys.argv[2], sys.argv[4], sys.argv[5]; iters = int(sys.argv[6]) if len(sys.argv) > 6 else 3000
    torch.manual_seed(0); np.random.seed(0); rng = np.random.default_rng(0); torch.set_num_threads(int(os.environ.get("NT", 2))); mf = arm == "MF"
    sets = [load(f"{D}/{s}") for s in TRAIN]; net = UNet2(cin=6 if mf else 4, c=16, ctx=True)
    opt = torch.optim.AdamW(net.parameters(), 2e-3, weight_decay=1e-4); sched = torch.optim.lr_scheduler.OneCycleLR(opt, 2e-3, total_steps=iters)
    cnt = sum(np.bincount(S["lab"][S["lab"] < 6][::50], minlength=6) for S in sets) + 1; w = torch.tensor((cnt.sum() / cnt) ** 0.5, dtype=torch.float32); w = w / w.mean()
    t0 = time.time()
    for it in range(1, iters + 1):
        xb, cb, yb, hb, fb = [], [], [], [], []
        for _ in range(B):
            S = sets[rng.integers(len(sets))]; H, W = S["lab"].shape; r = rng.integers(0, H - P); c = rng.integers(0, W - P)
            parts = [S["x"][:, r:r + P, c:c + P], S["lab"][r:r + P, c:c + P], S["h"][r:r + P, c:c + P], ctx_of(S, r, c, P)]
            k = rng.integers(4); f = rng.random() < .5; parts = [(np.rot90(t, k, (-2, -1))[..., ::-1] if f else np.rot90(t, k, (-2, -1))).copy() for t in parts]
            u = rng.random(); h = parts[2]
            if u < 1 / 3: flag = 1.0
            elif u < 2 / 3: flag = 0.0; h = np.zeros_like(h)
            else: flag = 0.5; h = degrade(h, rng, swap=rng.uniform(0.05, 0.3))
            xb.append(parts[0]); yb.append(parts[1]); hb.append(h); cb.append(parts[3]); fb.append(flag)
        x = torch.from_numpy(np.stack(xb)).float() / 255; y = torch.from_numpy(np.stack(yb)).long(); xc = torch.from_numpy(np.stack(cb)).float() / 255
        g = 1 + 0.1 * (torch.rand(B, 1, 1, 1) - .5); o = 0.04 * (torch.rand(B, 4, 1, 1) - .5); x = x * g + o; xc = xc * g + o
        xi, xci = pack(x, xc, torch.from_numpy(np.stack(hb)).float(), torch.tensor(fb).view(B, 1, 1, 1).expand(B, 1, P, P), mf)
        lg, _ = net(xi, xci); loss = F.cross_entropy(lg, y, weight=w, ignore_index=255)
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
        if it % 250 == 0: print(f"[{it}/{iters}] loss {loss.item():.3f} {time.time() - t0:.0f} s", flush=True); torch.save(net.state_dict(), pt)
    torch.save(net.state_dict(), pt); print("ALL_DONE", flush=True)

if mode == "score":
    D, ppt, mpt, outp = sys.argv[3:7]; torch.set_num_threads(4)
    nets = {}
    for k, f, cin in (("PHOTO", ppt, 4), ("MF", mpt, 6)):
        nets[k] = UNet2(cin=cin, c=16, ctx=True); nets[k].load_state_dict(torch.load(f)); nets[k].eval()
    @torch.no_grad()
    def predict(net, S, r0, c0, n, h=None, flag=0.0, mf=False, p=512):
        out = np.zeros((n, n), np.uint8)
        for r in range(r0, r0 + n, p):
            for c in range(c0, c0 + n, p):
                x = torch.from_numpy(S["x"][None, :, r:r + p, c:c + p].copy()).float() / 255; xc = torch.from_numpy(ctx_of(S, r, c, p)[None].copy()).float() / 255
                xi, xci = pack(x, xc, None if h is None else torch.from_numpy(h[None, r - r0:r - r0 + p, c - c0:c - c0 + p].copy()).float(), flag, mf)
                out[r - r0:r - r0 + p, c - c0:c - c0 + p] = net(xi, xci)[0][0].argmax(0).numpy()
        return out
    def score(pred, lab):
        k = lab < 6; t, q = (lab == 3) & k, (pred == 3) & k; return {"tree_iou": float((t & q).sum() / max(1, (t | q).sum())), "agree": float((pred[k] == lab[k]).mean())}
    res = {}
    for s in DEV:
        S = load(f"{D}/{s}"); H, W = S["lab"].shape; n = 1536; r0, c0 = (H - n) // 2, (W - n) // 2
        lab = S["lab"][r0:r0 + n, c0:c0 + n]; h = S["h"][r0:r0 + n, c0:c0 + n]; x = S["x"][:, r0:r0 + n, c0:c0 + n].astype(np.float32); plant = (x[3] - x[0]) / (x[3] + x[0] + 1e-6) > 0.12
        rng = np.random.default_rng(45); deg = {"stale+coarse": degrade(h, rng, blur_m=5, swap=0.15), "coarse only": degrade(h, rng, blur_m=6, swap=0), "stale only": degrade(h, rng, blur_m=0, swap=0.15)}
        R = {"PHOTO": score(predict(nets["PHOTO"], S, r0, c0, n), lab), "MF hidden": score(predict(nets["MF"], S, r0, c0, n, None, 0.0, True), lab),
             "MF clean": score(predict(nets["MF"], S, r0, c0, n, h, 1.0, True), lab)}
        for k, hd in deg.items():
            R[f"MF {k}"] = score(predict(nets["MF"], S, r0, c0, n, hd, 0.5, True), lab); R[f"rule {k}"] = score(rule_map(plant, hd), lab)
        res[s] = R; print(s, {k: round(v["tree_iou"], 3) for k, v in R.items()}, flush=True)
    json.dump(res, open(outp, "w"), indent=1)
