"""Protocol 17 figure: the contrast word across Case C and its held-out copy."""
import json, sys
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "physics")); sys.path.insert(0, str(ROOT))
import street_fields as S

C, T1 = S.load("C"), S.load("1H")
fig, ax = plt.subplots(1, 1, figsize=(8, 5.2), dpi=150, constrained_layout=True); ax = [ax]
for p, lab, col in ((C, "AIJ Case C (step 6, D/16)", "#d55e00"), (T1, "Held-out district, all low (step 10)", "#0072b2")):
    sp = p["pred"] / np.median(p["pred"]); g = S.geometry(p["x"], p["y"])
    m = np.where(g["along"] > 0, "s", np.where(g["cross"] > 0, "^", "o"))
    for mk, nm in (("s", "along-wind street"), ("^", "cross street"), ("o", "intersection")):
        k = m == mk
        ax[0].scatter(sp[k], np.exp(p["r"][k]), marker=mk, color=col, s=26, alpha=.8, label=f"{lab}: {nm}")
xx = np.linspace(0.2, 2.2, 50)
ax[0].plot(xx, xx ** 0.39, "k--", lw=1.5, label="compressor's word: error ∝ (model speed)^0.39")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].axhline(1, color="0.5", lw=.8)
ax[0].set_xlabel("model speed ÷ its own median (fast streets right)"); ax[0].set_ylabel("simulated ÷ measured")
ax[0].set_title("The model exaggerates its own speed contrasts,\nin both datasets"); ax[0].legend(fontsize=6.5, loc="upper left")
fig.savefig(ROOT / "physics" / "figures" / "street" / "street_contrast.png")
for p, lab in ((C, "C"), (T1, "T1")):
    sp = p["pred"] / np.median(p["pred"]); r = np.exp(p["r"]); corr = r / sp ** 0.39; corr /= np.exp(np.mean(np.log(corr)))
    print(lab, "within 25% raw", np.mean(np.abs(r / np.exp(np.mean(np.log(r))) - 1) <= .25).round(2), "after", np.mean(np.abs(corr - 1) <= .25).round(2))
