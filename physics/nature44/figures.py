"""Protocol 44N figure. Usage: python -m physics.nature44.figures results/physics/nature44 <out.png>"""
import json, sys, glob
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

R, OUT = sys.argv[1:3]; S = json.load(open(f"{R}/sizeclass.json")); PE = json.load(open(f"{R}/place_effect.json")); RES = json.load(open(f"{R}/result.json"))
NAME = {"bozeman_mt": "Bozeman", "dallas_tx": "Dallas", "jacksonville_fl": "Jacksonville", "madison_wi": "Madison", "pittsburgh_pa": "Pittsburgh", "spokane_wa": "Spokane", "lascruces_nm": "Las Cruces",
        "yuma_az": "Yuma", "lakehavasu_az": "Lake Havasu", "champaign_il": "Champaign", "siouxfalls_sd": "Sioux Falls", "flagstaff_az": "Flagstaff", "coeurdalene_id": "Coeur d'Alene", "kalispell_mt": "Kalispell"}
ok = lambda s: S[s]["iou"] >= 0.60; G, O = "#14532d", "#c2410c"
f, ax = plt.subplots(1, 4, figsize=(26, 7.2), dpi=100, gridspec_kw={"width_ratios": [1, 1.15, 1, 1.15]})
a = ax[0]; c = RES["outcomes"]["miss"]; v = [100 * c["ceiling_photo"]["trees_oof_r2"], 100 * c["ceiling_no_lidar"]["trees_oof_r2"], 100 * c["ceiling_all"]["trees_oof_r2"]]
b = a.bar(["Photo terms\n(brightness,\ngreenness, texture)", "Plus sun, date,\nplace terms", "Plus what the\ntrees are like\n(size, height, cover)"], v, color=["#94a3b8", "#64748b", G], width=0.62)
for r_, x in zip(b, v): a.text(r_.get_x() + r_.get_width() / 2, x + 1.5, f"{x:.0f} %", ha="center", fontsize=15, weight="bold")
a.set_ylim(0, 85); a.set_ylabel("Share of the tree miss explained, on places left out", fontsize=12); a.set_title("1. What explains the misses\n(2,046 blocks, 14 unseen places)\n", fontsize=14, loc="left")
a = ax[1]; x = np.arange(5)
ends = []
for s, o in S.items():
    y = [bb["found"] if bb["share"] >= 0.03 else np.nan for bb in o["by_size"]]
    a.plot(x, y, "-o", color=G if ok(s) else O, lw=2, ms=5, alpha=0.85)
    j = max(i for i in range(5) if not np.isnan(y[i])); ends.append([j, y[j], s])
for j in range(5):      # stagger labels that would sit on top of each other
    grp = sorted([e for e in ends if e[0] == j], key=lambda e: e[1]); last = -1
    for e in grp:
        yy = max(e[1], last + 0.034); last = yy; a.text(j + 0.09, yy, NAME[e[2]], fontsize=9.5, color=G if ok(e[2]) else O, va="center")
a.set_xticks(x); a.set_xticklabels(["under 270", "270 to\n1,100", "1,100 to\n4,300", "4,300 to\n17,000", "over\n17,000"], fontsize=11); a.set_xlim(-0.2, 5.3); a.set_ylim(0, 1.16)
a.set_xlabel("Size of the tree patch (square feet)", fontsize=12); a.set_ylabel("Share of tree cells the network found", fontsize=12)
a.set_title("2. Small tree patches are missed everywhere;\nsome places miss trees at every size\n", fontsize=14, loc="left")
a.text(0.02, 0.99, "green = passed the tree bar, orange = missed\n(size classes under 3 % of a place's trees not drawn)", transform=a.transAxes, fontsize=10, va="top", color="#444")
a = ax[2]; pl = PE["places"]; tx = PE["X"]["nir_texture"]; rs = PE["resid"]
for p, t, r_ in zip(pl, tx, rs):
    a.scatter(t, r_, s=90, color=G if ok(p) else O, zorder=3); a.text(t + 0.3, r_ + (0.012 if p in ('madison_wi','pittsburgh_pa') else -0.012 if p in ('bozeman_mt','coeurdalene_id') else 0), NAME[p], fontsize=10, va="center")
a.axhline(0, color="#888", lw=1); a.set_xlabel("Fine detail in the photo's plant cells (near-infrared roughness)", fontsize=12)
a.set_ylabel("Trees found, beyond what tree size and height predict", fontsize=12); a.set_xlim(8.5, 30)
s_ = PE["screen"]["nir_texture"]; a.set_title(f"3. The leftover place effect tracks photo detail\n(rank link {s_['rho']:+.2f}, chance check p {s_['fam_p']:.2f}:\nsuggestive, not proven)", fontsize=14, loc="left")
a = ax[3]
for fn in sorted(glob.glob(f"{R}/soft_*.json") + glob.glob(f"{R}/sharp_*.json")):
    d = json.load(open(fn)); rr = sorted(d["runs"], key=lambda q: q["texture"]); soft = d["mode"] == "soften"; col = "#1d4ed8" if soft else "#a21caf"
    a.plot([q["texture"] for q in rr], [q["recall"] for q in rr], "-", color=col, lw=2.2)
    for q in rr: a.scatter(q["texture"], q["recall"], s=110 if q["target"] is None else 45, color=col, edgecolor="black" if q["target"] is None else col, zorder=3)
    q0 = [q for q in rr if q["target"] is None][0]; a.text(q0["texture"] + (0.4 if soft else -0.4), q0["recall"] + 0.03, NAME[d["site"]], fontsize=10, color=col, ha="left" if soft else "right")
a.set_ylim(0, 1); a.set_xlabel("Fine detail after the photo is filtered (black ring = photo as flown)", fontsize=12); a.set_ylabel("Share of tree cells the network found", fontsize=12)
a.set_title("4. Direct test: blur a sharp photo and trees\nvanish (blue); sharpening a soft photo does\nnot bring them back (purple)", fontsize=14, loc="left")
for a in ax: a.grid(alpha=0.25); a.spines[["top", "right"]].set_visible(False)
f.suptitle("Nature map, compressor check (Protocol 44N): the network alone reads trees from fine photo detail, so small crowns and soft photos are where it fails. Round-7 network, no lidar help.", fontsize=15.5, x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.93)); plt.savefig(OUT, facecolor="white")
