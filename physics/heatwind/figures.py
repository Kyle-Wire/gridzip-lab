"""Protocol 21 figures: S1 maps (WindSim street wind ratio, PET change), S2 street-air curves, S3 wind bins."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

w = Path(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
z = np.load(w / "s1_maps.npz"); s1 = json.loads((w / "s1_pet.json").read_text())
bh = z["building_height"]; com = z["common"]
rows, cols = np.where(com); r0, r1, c0, c1 = rows.min(), rows.max() + 1, cols.min(), cols.max() + 1
sl = np.s_[r0:r1, c0:c1]
fig, ax = plt.subplots(1, 3, figsize=(16, 5.6))
bmask = np.where(bh[sl] > 0.5, 1.0, np.nan)
a = ax[0]; a.imshow(np.full(bh[sl].shape, 0.4) * bmask, cmap="Greys", vmin=0, vmax=1)
im = a.imshow(np.where(com[sl], z["median_ratio"][sl], np.nan), cmap="viridis", vmin=0, vmax=0.8)
a.set_title("WindSim street wind at 1 m, share of 10 m wind\n(5 directions; HeatSim uses 0.40 everywhere)")
plt.colorbar(im, ax=a, fraction=0.046)
for i, (k, ttl) in enumerate((("t1_windsim_median", "PET change at 3 PM EDT, 29 Jul 2025\nWindSim street wind in place of HeatSim's one wind"),
                              ("t1_windsim_median_div1.3", "Same, with WindSim's known 1.3x street\nexcess taken out"))):
    a = ax[i + 1]; a.imshow(np.full(bh[sl].shape, 0.4) * bmask, cmap="Greys", vmin=0, vmax=1)
    im = a.imshow(z[k][sl], cmap="RdBu_r", vmin=-6, vmax=6); a.set_title(ttl); plt.colorbar(im, ax=a, fraction=0.046, label="K (red = hotter)")
for a in ax: a.set_xticks([]); a.set_yticks([]); a.set_xlabel("260 m box around the sample block, grey = buildings")
fig.text(0.01, 0.01, "Grey = buildings. HeatSim 0.7.0 street layer (radiant temperature, air temperature, humidity unchanged); WindSim LBM-LES 2 m, unconverged screening runs. "
         "Pixels where WindSim's air is below 0.1 m/s are set to 0.1 m/s.", fontsize=8)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(out / "hw-01-pet-map.png", dpi=130); plt.close(fig)

# S1 bars: median PET change by variant and hour
fig, a = plt.subplots(figsize=(9, 4.2))
labels = {"windsim_median": "WindSim wind (floor 0.1 m/s)", "windsim_median_div1.3": "WindSim wind ÷ 1.3", "windsim_median_floor0.5": "WindSim wind, floor 0.5 m/s (HeatSim's floor)"}
hrs = ["11 AM", "3 PM", "7 PM"]
for j, (k, lab) in enumerate(labels.items()):
    med = [t["v"][k]["dpet_p10_50_90"][1] for t in s1["times"]]; lo = [t["v"][k]["dpet_p10_50_90"][0] for t in s1["times"]]; hi = [t["v"][k]["dpet_p10_50_90"][2] for t in s1["times"]]
    x = np.arange(3) + (j - 1) * 0.27
    a.bar(x, med, 0.25, label=lab); a.errorbar(x, med, yerr=[np.subtract(med, lo), np.subtract(hi, med)], fmt="none", ecolor="k", lw=1)
a.axhline(1.0, color="grey", ls="--", lw=1); a.text(2.45, 1.05, "rule: 1 K", fontsize=8, color="grey")
a.set_xticks(range(3), hrs); a.set_ylabel("PET change, K (bar = median, line = 10th to 90th pct)")
a.set_title("How much PET moves on the sample block if HeatSim used WindSim's street wind (29 Jul 2025)")
a.legend(fontsize=8, frameon=False); fig.tight_layout(); fig.savefig(out / "hw-02-pet-bars.png", dpi=130); plt.close(fig)

# S2 curves
s2 = json.loads((w / "s2_canyon.json").read_text())
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, U in zip(ax, ("1.5", "3.0")):
    for mode, ls in (("ucan", "-"), ("ucan+top", "--")):
        for h, col in (("15.0", "tab:red"), ("5.0", "tab:blue")):
            r = s2[f"{mode}|{U}"]; fs = sorted(map(float, r)); base = r["1.0"][h]["Ta_C"]
            a.plot(fs, [r[str(f) if str(f) in r else f"{f}"][h]["Ta_C"] - base for f in fs], ls, color=col, marker="o", ms=3,
                   label=f"{'3 PM' if h == '15.0' else '5 AM'}, {'in-street wind only' if mode == 'ucan' else 'street + roof-level exchange'}")
    a.axhspan(-0.45, 0.45, color="grey", alpha=0.15); a.set_xscale("log", base=2); a.set_xticks([0.25, 0.5, 1, 2], ["¼", "½", "1", "2"])
    a.set_xlabel("street ventilation as a multiple of HeatSim's"); a.set_title(f"10 m wind {U} m/s")
ax[0].set_ylabel("street air temperature change, K"); ax[0].legend(fontsize=8, frameon=False)
fig.suptitle("HeatSim's street air barely moves with in-street wind; it moves when the street's exchange with the air above changes\n(grey band = noise between street sensors 0-100 m apart, 0.45 K)", fontsize=10)
fig.tight_layout(); fig.savefig(out / "hw-03-street-air.png", dpi=130); plt.close(fig)
print("ok")

# S3: street-to-street spread by wind, observed vs model
p3 = w / "s3_compressor.json"
if p3.exists():
    s3 = json.loads(p3.read_text()); t = s3["by_wind"]
    lab = ["<1", "1-2", "2-3", "3-4", "4-6", "≥6"]; x = np.arange(len(t))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    a = ax[0]
    a.plot(x, [r["obs_spread"] for r in t], "o-", color="tab:red", label="street sensors (measured)")
    a.plot(x, [r["model_spread"] for r in t], "o-", color="tab:blue", label="HeatSim 0.7.0 at the same sensors")
    a.set_xticks(x, lab); a.set_xlabel("10 m wind, m/s (one value per city-hour)"); a.set_ylabel("spread between sensors, K (sd)")
    a.set_title("Calm hours pull streets apart. The model follows the\nsame shape (both about double from windy to calm)")
    a.legend(frameon=False, fontsize=9); a.set_ylim(0, 1.5)
    a = ax[1]
    a.bar(x, [r["slope"] for r in t], color="#888"); a.axhline(1, color="k", lw=0.8, ls="--")
    a.set_xticks(x, lab); a.set_xlabel("10 m wind, m/s"); a.set_ylim(0, 1.1)
    a.set_title("How much of the model's street contrast shows up in\nthe measurements: flat with wind (no wind fault)")
    a.set_ylabel("measured departure per K of modelled departure")
    for i, r in enumerate(t): a.text(i, r["slope"] + 0.02, f"{int(r['n'] / 1000)}k", ha="center", fontsize=8)
    fig.text(0.01, 0.01, f"{s3['sensors']} sensors, 13 networks (12 FAIRUrbTemp cities + NYC), 1 Jul-15 Aug, every 3rd hour; spent data, diagnosis only. "
             f"Wind terms explain {100 * s3['wind_share_of_variance']:.1f} % of the leftover error; the best wind term fails the New York hold-out.", fontsize=8)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(out / "hw-04-sensors-by-wind.png", dpi=130); plt.close(fig)
    print("ok s3")
