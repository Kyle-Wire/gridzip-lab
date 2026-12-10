"""Protocol 45G charts. python physics/rollout45/figures45.py <outdir>"""
import json, sys, glob
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results/physics/rollout45"; OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA, YELLOW, INK, MUTE, GRID = "#257de0", "#f47230", "#00b894", "#f2a600", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans", "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
def save(fig, name): fig.savefig(OUT / name, dpi=170, bbox_inches="tight"); plt.close(fig); print(name)

# ---------------------------------------------------------------- 1. ranking (judgment)
rows = [("Modality forcing", 4.5, "one model that works with whatever layers a place has\n(lidar or none, new photo or old)", "fast-loop test now (CPU)"),
        ("Diffusion forcing (noise-trained rollouts)", 4.0, "any emulator that steps through time: train it on\nslightly wrong inputs so its own errors do not snowball", "use when a time-stepping emulator is built"),
        ("Teacher forcing vs rollout training", 3.0, "hurricane weather model already trained this way\n(72 h miss 268 to 224 km); nothing more to gain there", "already in use"),
        ("From-scratch pretraining", 3.0, "already our rule; borrow the staged curriculum\n(small and cheap first, then longer and sharper)", "already our rule"),
        ("Bidirectional diffusion", 2.5, "filling gaps between known states: InSAR time series,\nsensor gaps, keyframes-then-infill forecasts", "after launch"),
        ("Multimodal autoregressive diffusion transformer", 2.0, "a candidate backbone for the hazard world model;\nAtlas is 14 billion parameters, a compute game", "after launch, small version only"),
        ("Neural deformable optimizer (learned solver step)", 1.5, "learn the solver's update, physics residual stays the judge;\nour limit is accuracy, not speed", "parked"),
        ("New view prediction", 1.0, "we measure geometry with lidar instead of guessing it;\nniche use for report visuals", "parked")]
fig, ax = plt.subplots(figsize=(12.5, 7.2)); y = np.arange(len(rows))[::-1]
col = {"fast-loop test now (CPU)": AQUA, "use when a time-stepping emulator is built": BLUE, "already in use": MUTE, "already our rule": MUTE}
for yi, (n, s, why, st) in zip(y, rows):
    ax.barh(yi, s, height=0.5, color=col.get(st, "#c9c9c9"), zorder=3)
    ax.text(-0.08, yi, n, ha="right", va="center", fontsize=11.5, fontweight="bold")
    ax.text(s + 0.08, yi + 0.05, why, va="center", fontsize=9.8, color=INK, linespacing=1.25)
    ax.text(7.3, yi, st, va="center", ha="left", fontsize=9.8, color=MUTE, style="italic")
ax.set_xlim(0, 5); ax.set_ylim(-0.6, len(rows) - 0.4); ax.set_yticks([]); ax.set_xticks(range(6)); ax.xaxis.grid(True, color=GRID, zorder=0); ax.spines["left"].set_visible(False)
ax.set_xlabel("Value to SPARC models, 0 to 5 (Claude's judgment after reading the sources and running the sandboxes, not a measurement)")
ax.text(7.3, len(rows) - 0.45, "When", fontsize=10.5, fontweight="bold")
ax.set_title("Eight ideas from generative AI, ranked by what they could do for SPARC's models", loc="left", fontsize=14, fontweight="bold", x=-0.52)
save(fig, "gen-01-ranking.png")

# ---------------------------------------------------------------- 2. S1 sandbox
W = json.load(open(R / "s1_W.json")); F = json.load(open(R / "s1_F.json")); laws = json.load(open(R / "s2_s1.json"))
names = {"TF": "Teacher forcing\n(true inputs only)", "NOISE": "Noise-trained\n(diffusion forcing idea)", "PUSH": "Trained on own outputs\n(self forcing idea)", "FLUX": "Predicts flow between\ncells (keeps the books)"}
cols = {"TF": MUTE, "NOISE": BLUE, "PUSH": ORANGE, "FLUX": AQUA}
fig, axs = plt.subplots(1, 3, figsize=(16.5, 5.4), gridspec_kw={"width_ratios": [1.5, 1, 1]})
ax = axs[0]; t = np.arange(1, 361) * 10 / 60
ends = []
for a in ("TF", "PUSH", "FLUX", "NOISE"):
    c = np.mean([r["arms"][a]["curve_mean"] for r in F], 0) / 0.0254; ax.plot(t, c, color=cols[a], lw=2); ends.append((a, c[-1]))
for (a, v), fy in zip(sorted(ends, key=lambda e: -e[1]), (0.97, 0.83, 0.69, 0.55)):
    ax.plot([1.03, 1.07], [fy, fy], color=cols[a], lw=3, transform=ax.transAxes, clip_on=False)
    ax.text(1.09, fy, f"{names[a].splitlines()[0]}: {v:.1f} in at 1 h\nerror {'feeds on itself' if laws['F_' + a]['law'] == 'feedback' else 'levels off'} (compressor)", transform=ax.transAxes, color=INK, fontsize=9.5, va="center")
ax.axhline(np.mean([r["mean_peak_depth"] for r in F]) / 0.0254, color="#999999", lw=1, ls=(0, (4, 3))); ax.text(1, np.mean([r["mean_peak_depth"] for r in F]) / 0.0254 * 1.12, "typical peak water depth in the toy (1.7 in)", fontsize=9, color=MUTE)
ax.set_yscale("log"); ax.set_xlim(0, 60); ax.set_xlabel("Minutes of emulated storm (one emulator step = 10 s)"); ax.set_ylabel("Depth error of the emulator, inches (log scale)")
ax.set_title("Flood-like toy: error through a 1-hour rollout", loc="left", fontsize=12, fontweight="bold"); ax.yaxis.grid(True, color=GRID)
ax = axs[1]; arms = ("TF", "NOISE", "PUSH")
vals = [np.mean([r["arms"][a]["blowup_share"] for r in W]) * 100 for a in arms]
ax.bar(range(3), vals, width=0.55, color=[cols[a] for a in arms], zorder=3)
for i, v in enumerate(vals): ax.text(i, v + 1.5, f"{v:.0f} %", ha="center", fontsize=11)
ax.set_xticks(range(3)); ax.set_xticklabels(["Teacher\nforcing", "Noise-\ntrained", "Trained on\nown outputs"], fontsize=10); ax.set_ylim(0, 75); ax.yaxis.grid(True, color=GRID, zorder=0)
ax.set_ylabel("Share of long runs that blow up, %"); ax.set_title("Weather-like toy: stability", loc="left", fontsize=12, fontweight="bold")
ax = axs[2]; vals = [np.mean([r["arms"][a]["valid_time_median"] for r in W]) / 0.05 * 6 for a in arms]
ax.bar(range(3), vals, width=0.55, color=[cols[a] for a in arms], zorder=3)
for i, v in enumerate(vals): ax.text(i, v + 1.5, f"{v:.0f} h", ha="center", fontsize=11)
ax.set_xticks(range(3)); ax.set_xticklabels(["Teacher\nforcing", "Noise-\ntrained", "Trained on\nown outputs"], fontsize=10); ax.set_ylim(0, 120); ax.yaxis.grid(True, color=GRID, zorder=0)
ax.set_ylabel("Hours before the forecast is half-lost\n(toy clock: 1 step = 6 h)"); ax.set_title("Weather-like toy: useful lead", loc="left", fontsize=12, fontweight="bold")
fig.suptitle("Sandbox 1: three training recipes on two toy worlds (5 seeds each; small ridge emulators, so read the ranking, not the sizes)", x=0.01, ha="left", fontsize=13.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 0.99, 0.95)); save(fig, "gen-02-recipes-sandbox.png")

# ---------------------------------------------------------------- 3. hurricane, real table
H = json.load(open(R / "s2_hurricane.json")); m = H["mean_by_lead_km"]; leads = [24, 48, 72, 96, 120]; KM = 0.621371
fig, ax = plt.subplots(figsize=(9.5, 5.6))
for who, lab, c in (("F", "SPARC r8 model", BLUE), ("OFCL", "NHC official forecast", ORANGE), ("TVCN", "NHC consensus aid", AQUA)):
    v = [m[who][str(h)] * KM for h in leads]; ax.plot(leads, v, color=c, lw=2, marker="o", ms=7, markeredgecolor="white", markeredgewidth=1.5, label=lab)
v = [m["excess"][str(h)] * KM for h in leads]; ax.bar(leads, v, width=9, color="#c9c9c9", zorder=2, label="SPARC minus NHC official (the gap)")
for h, x in zip(leads, v): ax.text(h, x + 6, f"+{x:.0f}", ha="center", fontsize=10, color=INK)
ax.set_xticks(leads); ax.set_xlabel("Forecast lead, hours"); ax.set_ylabel("Mean track miss, miles"); ax.yaxis.grid(True, color=GRID, zorder=0); ax.legend(frameon=False, loc="upper left")
ax.set_title("Hurricane track miss by lead time, Atlantic 2023-25 (same forecasts for all three)", loc="left", fontsize=12.5, fontweight="bold")
fig.text(0.12, -0.04, f"{H['n_used']:,} forecast-leads, already-spent data. Compressor: all three grow by the same speeding-up law;\nthe gap has no growth term (constant about {H['excess_F_minus_OFCL']['coef']['level'] * KM:.0f} mi), so it is a start problem, not a rollout problem.", ha="left", va="top", fontsize=9.5, color=MUTE)
save(fig, "gen-03-hurricane-growth.png")

# ---------------------------------------------------------------- 4. S3 inputs
files = [f for f in sorted(glob.glob(str(R / "s3_*.json"))) if "summary" not in f]
if any("s3_base_0" in f for f in files):
    D = {}; 
    for f in files: j = json.load(open(f)); D.setdefault(j["arm"], []).append(np.array(j["ring"]))
    base = D["base"][0]
    order = [("cover", "Ground cover wrong on 15 % of patches\n(paved vs yard)", "picture"), ("roof", "House outlines off by 1 m", "picture"), ("leaders", "Roof water to sewer instead of yard", "hidden"),
             ("elev_lidar", "Ground height off by 4 in\n(lidar-grade error)", "lidar"), ("elev_smooth", "Ground smoothed to 10 m\n(no lidar, national map)", "coarse"), ("elev_image", "Ground height off by 20 in\n(kind guess at picture-derived height)", "pictureh")]
    order = [o for o in order if o[0] in D]
    cc = {"picture": AQUA, "hidden": YELLOW, "lidar": BLUE, "coarse": ORANGE, "pictureh": ORANGE}
    fig, ax = plt.subplots(figsize=(11, 5.6)); res = {}
    for i, (a, lab, k) in enumerate(order[::-1]):
        rms = [float(np.sqrt(((r - base) ** 2).mean())) / 0.0254 for r in D[a]]; mx = max(float(np.abs(r - base).max()) for r in D[a]) / 0.0254; res[a] = {"rms_in": rms, "max_in": mx}
        ax.barh(i, np.mean(rms), height=0.5, color=cc[k], zorder=3)
        if len(rms) > 1: ax.plot(rms, [i] * len(rms), "o", color="white", mec=INK, ms=5, zorder=4)
        ax.text(max(rms) + 0.08, i, f"{np.mean(rms):.1f} in typical, {mx:.1f} in worst lot", va="center", fontsize=10)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([o[1] for o in order[::-1]], fontsize=10, color=INK); ax.axvline(1, color=INK, lw=1, ls=(0, (4, 3))); ax.text(1.05, 1.5, "1 in: the 'matters' line\nset before the runs", fontsize=9, color=MUTE, va="center")
    ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_xlabel("Change in water depth at the house walls across 16 lots, inches (10-year 1-hour storm; baseline 1.3 to 6.1 in)")
    ax.set_title("Sandbox 3: how far each wrong input moves the flood answer (FloodSim, 16-lot test street)", loc="left", fontsize=12.5, fontweight="bold", x=-0.38)
    fig.text(0.1, -0.03, "Green: a picture can set it. Blue: needs lidar. Orange: what you get without lidar. Yellow: not visible from above. Dots are the three random seeds.", ha="left", va="top", fontsize=9.5, color=MUTE)
    save(fig, "gen-04-flood-inputs.png"); json.dump({"baseline_ring_in": (base / 0.0254).tolist(), "arms": res}, open(R / "s3_summary.json", "w"), indent=1)

# ---------------------------------------------------------------- 5. who can set which input
M = [("FLOOD", None), ("Ground height (the big one)", "0210"), ("Curbs, gutters, low walls", "0100"), ("House outlines", "1220"), ("Paved vs soil vs plants", "2110"), ("Soil soak-in rate", "0020"),
     ("Storm drains and pipes", "0012"), ("Where roof water goes", "0002"), ("Riverbed depth", "0012"),
     ("HEAT", None), ("Tree cover and shade", "2210"), ("Building heights", "0210"), ("Roof and pavement brightness", "1000"), ("Watered lawns", "1002"),
     ("WIND", None), ("Building shapes and heights", "0210"), ("Trees as wind breaks", "1200"),
     ("FIRE", None), ("Plants within 100 ft of the house", "2100"), ("Shrubs vs grass vs trees", "0200"), ("How dry the fuel is", "0012")]
heads = ["Picture + our\nown network", "Open lidar\n(where flown)", "Open records\n(maps, soil surveys)", "Not visible\nfrom above"]
fig, ax = plt.subplots(figsize=(10, 9.2)); n = len(M)
for i, (lab, code) in enumerate(M):
    yy = n - 1 - i
    if code is None: ax.text(-0.15, yy, lab, fontsize=11.5, fontweight="bold", va="center", ha="right"); ax.axhline(yy + 0.5, color="#bbbbbb", lw=0.8); continue
    ax.text(-0.15, yy, lab, fontsize=10.5, va="center", ha="right")
    for j, ch in enumerate(code):
        if j < 3:
            if ch == "2": ax.scatter(j, yy, s=260, color=AQUA, zorder=3)
            elif ch == "1": ax.scatter(j, yy, s=260, facecolor="white", edgecolor=AQUA, lw=2.5, zorder=3); ax.scatter(j, yy, s=60, color=AQUA, zorder=4)
            else: ax.scatter(j, yy, s=30, color="#d5d5d5", zorder=3)
        elif ch == "2": ax.scatter(j, yy, s=260, color=ORANGE, marker="s", zorder=3)
for j, h in enumerate(heads): ax.text(j, n - 0.2, h, ha="center", va="bottom", fontsize=10.5, fontweight="bold")
ax.set_xlim(-0.6, 3.6); ax.set_ylim(-1.6, n + 0.3); ax.axis("off")
ax.scatter(0.0, -1.1, s=200, color=AQUA); ax.text(0.12, -1.1, "works today", va="center", fontsize=10)
ax.scatter(1.0, -1.1, s=200, facecolor="white", edgecolor=AQUA, lw=2.5); ax.scatter(1.0, -1.1, s=45, color=AQUA); ax.text(1.12, -1.1, "partly / weak", va="center", fontsize=10)
ax.scatter(2.0, -1.1, s=200, color=ORANGE, marker="s"); ax.text(2.12, -1.1, "hidden: no overhead source can see it", va="center", fontsize=10)
ax.set_title("What each model needs, and who can supply it", loc="left", fontsize=14, fontweight="bold", x=-0.42, y=1.04)
save(fig, "gen-05-input-sources.png")
