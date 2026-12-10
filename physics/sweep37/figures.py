"""Protocol 37 charts: one page per model table plus one dashboard, from results/physics/sweep37/*.json.
    python -m physics.sweep37.figures [out dir]
Plain titles, US units, gaps written on the chart. Written fresh for SPARC / gridzip-lab."""
from __future__ import annotations

import json
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/physics/sweep37"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "physics/figures"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, BLUE_L, ORANGE, GREY = "#257de0", "#9dc8f7", "#f47230", "#c2c2c2"
DIV = LinearSegmentedColormap.from_list("div", [BLUE, "#efefef", ORANGE])
US = {"ln ratio": (100.0, "%"), "m": (3.281, "ft"), "K": (1.8, "°F"), "km": (0.6214, "mi"), "mm/yr": (0.03937, "in/yr")}
ORDER = ["flood_river", "flood_river_g3", "flood_walls", "flood_tidal", "flood_surge", "flood_sealevel", "wind_street", "heat_air",
         "fire_spread", "fire_houses", "ground", "hurricane_along", "hurricane_cross"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold",
                     "axes.titlesize": 11, "axes.titlelocation": "left", "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white"})


def nice(k): return k.replace("_", " ")
def load(k): return json.loads((RES / f"{k}.json").read_text())
def unit(r): return US.get(r["unit"], (1.0, r["unit"]))
def wrap(s, w): return "\n".join(textwrap.wrap(s, w))


def strength(v):
    """strong = survives testing every input (q < 0.05 and family p < 0.05); weak = p < 0.05 alone; none otherwise."""
    if v["q"] < 0.05 and v["fam_p"] < 0.05: return "strong"
    if v["p"] < 0.05 or v["q"] < 0.10: return "weak"
    return "none"


RK = {"strong": 0, "weak": 1, "none": 2}


def findings(r):
    """Plain-word lines for the text panel and the findings file."""
    f, u = unit(r); L = []; lv = r["level"]
    p = lv.get("p_group_sign_flip", lv.get("p_sign_flip"))
    if r["key"] == "fire_spread":
        yy = np.array(r["points"]["y"]); L.append(f"At {100 * (yy < 0).mean():.0f} % of sampled points the model missed fire that happened; at {100 * (yy > 0).mean():.0f} % it burned ground the fire never reached")
    elif lv["median_abs"] == 0:
        yy = np.abs(np.array(r["points"]["y"])); L.append(f"Average miss {yy.mean() * f:.2g} {u} (more than half the readings are exact); average lean {lv['mean'] * f:+.2g} {u}")
    else: L.append(f"Typical miss {lv['median_abs'] * f:.2g} {u}; average {lv['mean'] * f:+.2g} {u} " + ("(a real lean, p %.3f)" % p if p < 0.05 else "(lean not distinguishable from zero, p %.2f)" % p))
    sig = r["screen"]["signals"]; s = [k for k, v in sig.items() if strength(v) == "strong"]; w = [k for k, v in sig.items() if strength(v) == "weak"]
    if sig: L.append(f"{len(s)} strong and {len(w)} weak signals out of {len(sig)} inputs tested")
    ct = r.get("contrast")
    if ct and ct["p"] < 0.05: L.append("Contrast: the model reads " + ("too high where levels are high and too low where they are low (too stretched)" if ct["rho"] > 0 else "too low where levels are high and too high where they are low (too flat)") + f" (rho {ct['rho']:+.2f}, p {ct['p']:.3f}; scatter in the measurements causes part of this)")
    e = r.get("engine", {})
    if e.get("winner"):
        ok = e["null_p_clustered"] < 0.05
        L.append(f"Formula search names: {', '.join(nice(x) for x in e['winner'])} (error spread {e['sd_before'] * f:.2g} to {e['sd_after'] * f:.2g} {u}; "
                 f"chance check p {e['null_p_clustered']:.2f}{'' if ok else ', NOT sure'}; old check said {e['null_p_row_shuffle']:.2f})")
    elif "winner" in e: L.append("Formula search names nothing")
    it = r.get("interactions", {}).get("found")
    if it: L.append(f"Two inputs acting together: {nice(it['term'])} ({'weak, ' if it['fam_p'] > 0.01 else ''}p {it['fam_p']:.3f}, adds {100 * it['oof_gain']:.1f} % on left-out groups)")
    sy = r.get("symbolic", {}).get("found")
    if sy: L.append(f"Best single expression: {nice(sy['expr'])} (p {sy['fam_p']:.3f}, explains {100 * sy['oof_gain']:.1f} % on left-out groups)")
    c = r.get("ceiling")
    if c:
        t, l = max(c["trees_oof_r2"], 0), max(c["linear_oof_r2"], 0)
        L.append(f"Inputs explain {100 * l:.0f} % as straight lines, {100 * t:.0f} % with any shape" + (": a curved or combined effect is unnamed" if c["gap"] >= 0.05 else ""))
    st = r.get("structure_after") or r.get("structure_raw", {})
    gs = r.get("structure_raw", {}).get("group_share")
    if gs and gs["p"] < 0.05: L.append(f"{100 * gs['icc']:.0f} % of the error is a fixed offset per {r['group_name']} (p {gs['p']:.3f})")
    nb = st.get("neighbour"); lg = st.get("lag")
    if nb and nb["p"] < 0.05: L.append(f"Leftover errors of neighbours agree (Moran {nb['moran_I']:.2f}, p {nb['p']:.3f}): a mapped cause is missing")
    if lg and lg["p"] < 0.05: L.append(f"Leftover errors persist in time (lag correlation {lg['r1']:.2f}, p {lg['p']:.3f})")
    return L


def page(r, path):
    f, u = unit(r); P = r["points"]; y = np.array(P["y"]) * f; sig = r["screen"]["signals"]
    fig = plt.figure(figsize=(16, 10.8)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.3], left=0.105, right=0.955, top=0.86, bottom=0.085, hspace=0.36, wspace=0.5, width_ratios=[1, 1.3, 1.02])
    fig.text(0.02, 0.955, f"{r['model']}: {r['title']}", fontsize=17, weight="bold")
    fig.text(0.02, 0.918, wrap(f"Error = {r['what']}. {r['n']:,} readings" + (f" in {r['n_groups']} {r['group_name']}s" if r['n_groups'] else "") + ". Spent test data only; signals are leads, not results.", 190), fontsize=10.5, color=INK2, va="top")
    # A: where the errors sit
    ax = fig.add_subplot(gs[0, 0]); rng = np.random.default_rng(0)
    off = (r.get("structure_raw", {}).get("group_share") or {}).get("offsets")
    if P["group"] and off and len(off) > 30:
        m = np.array(list(off.values())) * f; ax.hist(m, bins=40, color=BLUE, alpha=0.85, edgecolor="white"); ax.set_ylabel(f"number of {r['group_name']}s")
        ax.set_title(f"Each {r['group_name']}'s average error ({len(m):,} {r['group_name']}s)", fontsize=10.5)
        y_lim = np.quantile(m, [0.005, 0.995])
    elif P["group"]:
        g = np.array(P["group"]); names, cnt = np.unique(g, return_counts=True); mean = np.array([y[g == k].mean() for k in names])
        show = names[np.argsort(-cnt)][:14]; show = sorted(show, key=lambda k: y[g == k].mean())
        for i, k in enumerate(show):
            v = y[g == k]; v = v if len(v) <= 400 else rng.choice(v, 400, replace=False)
            ax.scatter(v, i + rng.uniform(-0.28, 0.28, len(v)), s=7, color=BLUE, alpha=0.35, linewidths=0)
            ax.plot([np.mean(y[g == k])] * 2, [i - 0.38, i + 0.38], color=INK, lw=2)
        ax.set_yticks(range(len(show))); ax.set_yticklabels([str(k)[:22] for k in show], fontsize=8.5)
        more = f" ({len(names)} in all; the {len(show)} with most readings shown)" if len(names) > len(show) else ""
        ax.set_title(f"Where the errors sit, by {r['group_name']}", fontsize=10.5); ax.text(0.0, 1.005, more.strip(), transform=ax.transAxes, fontsize=7.8, color=INK2) if False else None; ax.text(0.99, 0.02, "black bar = that group's average", transform=ax.transAxes, ha="right", fontsize=8, color=INK2)
    else:
        ax.hist(y, bins=min(30, max(6, len(y) // 2)), color=BLUE, alpha=0.85, edgecolor="white"); ax.set_ylabel("readings"); ax.set_title("Where the errors sit")
    ax.axvline(0, color=INK2, lw=1, ls=(0, (3, 3))); ax.set_xlabel(f"error ({u});  right of the dashed line = model too high"); ax.grid(axis="x", color=GRID, lw=0.6)
    lo, hi = np.quantile(y, [0.005, 0.995]); pad = 0.08 * (hi - lo + 1e-9)
    if not (P["group"] and off and len(off) > 30): ax.set_xlim(lo - pad, hi + pad)
    # B: every signal
    ax = fig.add_subplot(gs[:, 1]); items = sorted(sig.items(), key=lambda kv: (RK[strength(kv[1])], -abs(kv[1]["rho"])))[:22][::-1]
    if items:
        col = {"strong": BLUE, "weak": BLUE_L, "none": GREY}
        for i, (k, v) in enumerate(items):
            s = strength(v); ax.barh(i, v["rho"], color=col[s], height=0.62)
            tag = f"p {v['p']:.3f}" + (f", q {v['q']:.2f}" if s != "none" else "") + ("  " + {"between": "between groups", "within": "inside groups", "row": ""}[v["level"]] if s != "none" else "")
            ax.text(1.05, i, tag, va="center", fontsize=8.3, color=INK if s == "strong" else INK2)
        ax.set_yticks(range(len(items))); ax.set_yticklabels([nice(k)[:30] for k, _ in items], fontsize=9); ax.set_xlim(-1, 2.05); ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.axvline(0, color=AXIS, lw=1); ax.axvline(1, color=GRID, lw=1)
        ax.set_xlabel("rank correlation with the error (left of 0: error falls as the input rises)", loc="left", fontsize=9)
        ax.grid(axis="x", color=GRID, lw=0.6)
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(color=BLUE, label="strong: survives testing every input"), Patch(color=BLUE_L, label="weak: could be chance"), Patch(color=GREY, label="nothing")],
                  loc="upper left", bbox_to_anchor=(-0.02, -0.075), ncol=3, frameon=False, fontsize=8.5, handlelength=1.2, columnspacing=1.2)
        ax.set_title(f"Every signal, strongest first ({len(sig)} inputs tested)")
    else:
        ax.axis("off"); ax.text(0.5, 0.5, "No inputs were stored with these readings,\nso no signal can be tested.\nThat is the gap.", ha="center", va="center", fontsize=12, color=INK2)
    # C: strongest signal as data points
    ax = fig.add_subplot(gs[0, 2]); xs = list(P["x"].items())
    if xs:
        k, x = xs[0]; x = np.array(x); ax.scatter(x, y, s=9, color=BLUE, alpha=0.35 if len(x) > 300 else 0.75, linewidths=0)
        if len(np.unique(x)) > 6:
            q = np.unique(np.quantile(x, np.linspace(0, 1, 9)))
            if len(q) > 3:
                mid = [(np.median(x[(x >= a) & (x <= b)]), np.median(y[(x >= a) & (x <= b)])) for a, b in zip(q[:-1], q[1:]) if ((x >= a) & (x <= b)).sum() > 2]
                ax.plot(*zip(*mid), color=INK, lw=2, marker="o", ms=4); ax.text(0.99, 0.02, "black line = middle error in each eighth of the data", transform=ax.transAxes, ha="right", fontsize=8, color=INK2)
        ax.axhline(0, color=INK2, lw=1, ls=(0, (3, 3))); ax.set_xlabel(nice(k)); ax.set_ylabel(f"error ({u})"); ax.grid(color=GRID, lw=0.6)
        v = sig[k]; ax.set_title(f"Strongest signal: {nice(k)[:22]} ({strength(v)})", fontsize=10.5)
        ax.set_ylim(lo - pad, hi + pad)
        if len(np.unique(x)) > 20: ax.set_xlim(*np.quantile(x, [0.005, 0.995]))
    else: ax.axis("off")
    # D: map, or the second signal
    ax = fig.add_subplot(gs[1, 0])
    if P["coords"] and r["key"] not in ("wind_street", "fire_spread"):
        c = np.array(P["coords"]); m = np.quantile(np.abs(y), 0.95) or 1
        sc = ax.scatter(c[:, 0], c[:, 1], c=y, cmap=DIV, vmin=-m, vmax=m, s=26 if len(y) < 200 else 10, edgecolors=AXIS, linewidths=0.3)
        cb = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.02); cb.outline.set_visible(False)
        ax.set_xlabel("longitude"); ax.set_ylabel("latitude"); ax.set_title(f"Where on the map ({u}; blue = model low, orange = high)", fontsize=10.5); ax.grid(color=GRID, lw=0.6)
    elif len(xs) > 1:
        k, x = xs[1]; x = np.array(x); ax.scatter(x, y, s=9, color=BLUE, alpha=0.35 if len(x) > 300 else 0.75, linewidths=0)
        ax.axhline(0, color=INK2, lw=1, ls=(0, (3, 3))); ax.set_xlabel(nice(k)); ax.set_ylabel(f"error ({u})"); ax.grid(color=GRID, lw=0.6)
        v = sig[k]; ax.set_title(f"Second signal: {nice(k)[:28]} ({strength(v)})", fontsize=10.5); ax.set_ylim(lo - pad, hi + pad)
        if len(np.unique(x)) > 20: ax.set_xlim(*np.quantile(x, [0.005, 0.995]))
    else: ax.axis("off")
    # E: text
    ax = fig.add_subplot(gs[1, 2]); ax.axis("off"); ax.text(-0.1, 1.03, "What the compressor says may be missing", fontsize=11, weight="bold"); yy = 0.97
    F = findings(r); tot = sum(len(textwrap.wrap("•  " + l, 52)) + 0.35 for l in F) + sum(len(textwrap.wrap("•  " + g, 54)) + 0.3 for g in r["gaps"]) + (1.5 if r["gaps"] else 0)
    sc_ = min(1.0, 25.0 / max(tot, 1)); W = int(52 / max(sc_, 0.8))
    for line in F:
        t = wrap("•  " + line, W); ax.text(-0.1, yy, t, va="top", fontsize=8.9 * max(sc_, 0.8), linespacing=1.3); yy -= (0.041 * (t.count("\n") + 1) + 0.014) * max(sc_, 0.8)
    if r["gaps"]:
        yy -= 0.01; ax.text(-0.1, yy, "Gaps in this data", va="top", fontsize=9.6, weight="bold", color=ORANGE); yy -= 0.05
        for gp in r["gaps"]:
            t = wrap("•  " + gp, W + 2); ax.text(-0.1, yy, t, va="top", fontsize=8.6 * max(sc_, 0.8), color=INK2, linespacing=1.3); yy -= (0.039 * (t.count("\n") + 1) + 0.012) * max(sc_, 0.8)
    fig.text(0.02, 0.008, f"Protocol 37 · {r['source']}"[:170], ha="left", fontsize=7.5, color=INK2)
    fig.savefig(path, dpi=130); plt.close(fig)


SHORT = {"flood_river": "Flood: river gauges (before fix)", "flood_river_g3": "Flood: river gauges (after fix G3)", "flood_walls": "Flood: street depth at house walls",
         "flood_tidal": "Flood: tidal street sensors", "flood_surge": "Flood: storm surge (Sandy marks)", "flood_sealevel": "Flood: sea-level rise (tide gauges)",
         "wind_street": "Wind: street speed (tunnel cases)", "heat_air": "Heat: street air temperature", "fire_spread": "Fire: where the fire reached",
         "fire_houses": "Fire: houses lost per block", "ground": "Ground: InSAR vs GPS stations", "hurricane_along": "Hurricane track: ahead or behind",
         "hurricane_cross": "Hurricane track: left or right"}


def dashboard(R, path):
    rows = [r for r in R]; n = len(rows); fig, ax = plt.subplots(figsize=(16, 1.6 + 0.62 * n)); ax.axis("off")
    cols = [("Model and test", 0.0), ("Readings", 0.215), ("Typical miss", 0.285), ("Average lean", 0.365), ("Signals\nstrong / weak", 0.45), ("Top signal (what the error follows)", 0.53),
            ("Formula found?\n(chance check)", 0.735), ("Fixed offset\nper group", 0.83), ("Unnamed\nstructure left", 0.9)]
    for c, x in cols: ax.text(x, 1.0, c, fontsize=10, weight="bold", va="bottom", transform=ax.transAxes)
    ax.plot([0, 1], [0.985, 0.985], color=AXIS, lw=1, transform=ax.transAxes, clip_on=False)
    for i, r in enumerate(rows):
        yy = 0.94 - i * (0.94 / n); f, u = unit(r); lv = r["level"]; sig = r["screen"]["signals"]
        s = [k for k, v in sig.items() if strength(v) == "strong"]; w = [k for k, v in sig.items() if strength(v) == "weak"]
        top = min(sig.items(), key=lambda kv: (RK[strength(kv[1])], -abs(kv[1]["rho"]))) if sig else None; e = r.get("engine", {})
        p = lv.get("p_group_sign_flip", lv.get("p_sign_flip")); gs = r.get("structure_raw", {}).get("group_share")
        st = r.get("structure_after") or r.get("structure_raw", {}); c = r.get("ceiling") or {}
        left = [nm for nm, key in (("neighbours", "neighbour"), ("time", "lag")) if st.get(key) and st[key]["p"] < 0.05] + (["curved shape"] if c.get("gap", 0) >= 0.05 else [])
        T = lambda x, s_, **k: ax.text(x, yy, s_, fontsize=9.6, va="center", transform=ax.transAxes, **k)
        yv = np.array(r["points"]["y"])
        miss = f"{100 * (yv < 0).mean():.0f} % missed" if r["key"] == "fire_spread" else (f"{np.abs(yv).mean() * f:.2g} {u}" if lv["median_abs"] == 0 else f"{lv['median_abs'] * f:.2g} {u}")
        lean = f"{100 * (yv > 0).mean():.0f} % over-burned" if r["key"] == "fire_spread" else f"{lv['mean'] * f:+.2g} {u}" + (" *" if p < 0.05 else "")
        T(0.0, SHORT.get(r["key"], r["title"]), weight="bold"); T(0.215, f"{r['n']:,}"); T(0.285, miss); T(0.365, lean, color=INK if p < 0.05 else INK2)
        for j in range(min(len(s), 8)): ax.add_patch(plt.Circle((0.452 + j * 0.0085, yy + 0.012), 0.0032, color=BLUE, transform=ax.transAxes, clip_on=False))
        for j in range(min(len(w), 8)): ax.add_patch(plt.Circle((0.452 + j * 0.0085, yy - 0.016), 0.0032, color=BLUE_L, transform=ax.transAxes, clip_on=False))
        if not sig: T(0.45, "no inputs", color=INK2)
        if top: T(0.53, (f"{nice(top[0])[:27]}  ({top[1]['rho']:+.2f})" if strength(top[1]) != "none" else "nothing stands out"), color=INK if strength(top[1]) == "strong" else INK2)
        if e.get("winner"): ok = e["null_p_clustered"] < 0.05; T(0.735, ("yes" if ok else "not sure") + f"  (p {e['null_p_clustered']:.2f})", color=INK if ok else INK2)
        else: T(0.735, "none", color=INK2)
        T(0.83, f"{100 * gs['icc']:.0f} %" if gs and gs["p"] < 0.05 else ("n/a" if not gs else "no"), color=INK if gs and gs["p"] < 0.05 else INK2)
        T(0.9, ",\n".join(left) if left else "none found", color=INK if left else INK2)
        ax.plot([0, 1], [yy - 0.47 / n, yy - 0.47 / n], color=GRID, lw=0.7, transform=ax.transAxes, clip_on=False)
    fig.suptitle("The compressor across every model: where each model's errors have structure", x=0.03, y=0.995, ha="left", fontsize=16, weight="bold")
    fig.text(0.03, 0.012, "Dots: one per signal (dark = strong, survives testing every input; light = weak, could be chance).  * = the lean is real when groups, not rows, are counted.  "
             "Top signal shows the rank correlation.\nAll spent test data; every entry is a lead for that model's fast loop, not a result.  Formula 'not sure' = the old chance check passed it, the clustered one does not.", fontsize=8.8, color=INK2)
    fig.subplots_adjust(left=0.03, right=0.985, top=0.86 - 0.012 * (13 - n), bottom=0.07); fig.savefig(path, dpi=130); plt.close(fig)


def upgrades(path):
    P = {}
    for f in sorted(RES.glob("planted_U*.json")):
        d = json.loads(f.read_text()); P.update(d if "keep" not in d else {f.stem.replace("planted_", ""): d})
    spec = [("U1", "Two-level chance check (groups, then inside groups)", "power_two_level_at_row_strength", "false_two_level", 0.8, "false_row"),
            ("U1b", "Rotation check for hourly series", None, "false_rotate", 0.6, "false_shuffle"),
            ("U1c", "Clustered chance check inside the formula search", "power_clustered", "false_clustered", 0.7, "false_row"),
            ("U2", "Family-wide p and q over all inputs", "power_family", "false_family_any", 0.8, None),
            ("U3", "Two inputs acting together (products, gates)", ("power_product", "power_gate"), ("false_main_only", "false_noise"), 0.7, None),
            ("U4", "Leftover structure in space and time", ("power_spatial", "power_lag"), ("false_neighbour", "false_lag", "false_group"), 0.8, None),
            ("U5", "Small symbolic regression (ratios, powers, steps)", ("power_ratio", "power_power", "power_step"), "false_noise", 0.7, None),
            ("U6", "Any-shape ceiling (boosted trees, left-group-out)", "power_gap", "false_ceiling", 0.8, None),
            ("U7", "Same role pooled across models", "power_pooled", "false_pooled", 0.8, None)]
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.6), sharey=True, gridspec_kw=dict(left=0.36, right=0.985, top=0.8, bottom=0.12, wspace=0.08))
    g = lambda d, k: None if k is None else (min(d[x] for x in k) if isinstance(k, tuple) and k[0].startswith("power") else (max(d[x] for x in k) if isinstance(k, tuple) else d[k]))
    labs = []
    for i, (u, name, pk, fk, bar, old) in enumerate(spec[::-1]):
        d = P.get(u)
        if not d: continue
        pw = g(d, pk) if pk else next((t[2] for t in d["power_table_b_shuffle_rotate"] if t[1] >= 0.8), None); fa = g(d, fk)
        axs[0].barh(i, pw, color=BLUE if pw >= bar else GREY, height=0.6); axs[0].plot([bar, bar], [i - 0.4, i + 0.4], color=INK, lw=1.5)
        axs[0].text(pw + 0.015, i, f"{100 * pw:.0f} %", va="center", fontsize=9)
        axs[1].barh(i, fa, color=BLUE if fa <= 0.10 else GREY, height=0.6); axs[1].text(max(fa, 0.10) + 0.01, i, f"{100 * fa:.1f} %", va="center", fontsize=9)
        if old: axs[1].plot(d[old], i, marker="x", color=ORANGE, ms=9, mew=2.5); axs[1].text(d[old] + 0.02, i + 0.02, f"old check: {100 * d[old]:.0f} %", va="center", ha="left", fontsize=8.5, color=INK2)
        labs.append(f"{u}  {name}   {'KEPT' if d['keep'] else 'missed its bar'}")
    axs[0].set_yticks(range(len(labs))); axs[0].set_yticklabels(labs, fontsize=9.5); axs[0].set_xlim(0, 1.12); axs[1].set_xlim(0, 1.0)
    axs[1].axvline(0.10, color=INK, lw=1.5); axs[1].text(0.105, len(labs) - 0.45, "limit 10 %", fontsize=8.5, color=INK2)
    axs[0].set_title("Finds a planted law (black tick = the bar it had to reach)"); axs[1].set_title("False finds on pure noise (must stay under 10 %)")
    for a in axs: a.grid(axis="x", color=GRID, lw=0.6); a.xaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f} %")
    fig.suptitle("Compressor upgrades, each tested on planted data before use", x=0.02, ha="left", fontsize=15, weight="bold", y=0.97)
    fig.text(0.02, 0.895, "Orange x = how often the old chance check (a plain row shuffle) cried wolf on the same clustered noise. Worst case of each upgrade's planted laws is shown.", fontsize=9.5, color=INK2)
    fig.savefig(path, dpi=130); plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); R = [load(k) for k in ORDER if (RES / f"{k}.json").exists()]
    for r in R: page(r, OUT / f"p37_{r['key']}.png")
    dashboard(R, OUT / "p37_dashboard.png"); upgrades(OUT / "p37_upgrades.png")
    (RES / "findings_lines.json").write_text(json.dumps({r["key"]: findings(r) for r in R}, indent=1)); print("wrote", len(R) + 2, "charts to", OUT)
