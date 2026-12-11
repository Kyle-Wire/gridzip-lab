"""Protocol 38 charts from results/physics/sweep38/*.json.   python -m physics.sweep38.figures [out dir]
Plain titles, US units, caveats on the chart. Written fresh for SPARC / gridzip-lab."""
import json, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from physics.sweep37.figures import INK, INK2, GRID, AXIS, BLUE, BLUE_L, ORANGE, GREY, US, ORDER, nice, wrap

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/physics/sweep38"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "physics/figures"
NAMES = {"flood_river": "Flood: river gauges (before fix)", "flood_river_g3": "Flood: river gauges (after fix G3)", "flood_walls": "Flood: street depth at house walls",
         "flood_tidal": "Flood: tidal street sensors", "flood_surge": "Flood: storm surge (Sandy marks)", "flood_sealevel": "Flood: sea-level rise (tide gauges)",
         "wind_street": "Wind: street speed (tunnel cases)", "heat_air": "Heat: street air temperature", "fire_spread": "Fire: where the fire reached",
         "fire_houses": "Fire: houses lost per block", "ground": "Ground: InSAR vs GPS stations", "hurricane_along": "Hurricane track: ahead or behind",
         "hurricane_cross": "Hurricane track: left or right"}
GC = {"A": BLUE, "B": BLUE_L, "C": GREY}


def load(k): return json.loads((RES / f"{k}.json").read_text())
def U(r): return US.get(r["unit"], (1.0, r["unit"]))
def fmt(v): return f"{v:.2g}" if abs(v) < 10 else f"{v:.0f}"


def page(r, path):
    f, u = U(r); fig = plt.figure(figsize=(16, 9)); gs = fig.add_gridspec(2, 3, left=0.15, right=0.97, top=0.84, bottom=0.09, hspace=0.5, wspace=0.55, width_ratios=[1, 1, 1])
    fig.text(0.02, 0.95, f"{NAMES[r['key']]}: is the lead a cause, and what would fixing it buy?", fontsize=16, weight="bold")
    m = r["mde"]; mb = m.get("between"); mw = m.get("within")
    fig.text(0.02, 0.905, wrap(f"{r['n']:,} readings" + (f" in {r['n_groups']} {r['group_name']}s" if r["n_groups"] else "") + f". Typical miss {fmt(r['typical'] * f)} {u}. "
             + "Smallest link this table can find: " + (f"rank correlation {mb:.2f} between {r['group_name']}s" if mb else "") + (" and " if mb and mw else "") + (f"{mw:.2f} inside them" if mw else "")
             + ". Anything weaker is invisible here, not absent. Spent test data; leads, not results.", 185), fontsize=10, color=INK2, va="top")
    L = r.get("lead"); B = r.get("bma", {}); G = r.get("graph", {}).get("inputs", {})
    # A: grade card
    ax = fig.add_subplot(gs[0, 0]); ax.axis("off")
    if L:
        ax.text(-0.45, 1.0, f"Top lead: {nice(L['input'])}", fontsize=11.5, weight="bold", va="top")
        ax.text(-0.45, 0.78, L["grade"], fontsize=54, weight="bold", color=INK if L["grade"] != "C" else INK2, va="top")
        ax.text(-0.12, 0.68, f"grade\n{L['score']} of 5 checks", fontsize=10, color=INK2, va="top"); yy = 0.36
        for name, ok in L["checks"].items():
            ax.text(-0.45, yy, ("yes  " if ok else "no    "), fontsize=9.5, weight="bold", color=BLUE if ok else ORANGE, va="top"); ax.text(-0.28, yy, name, fontsize=9.5, va="top"); yy -= 0.105
        if L["input"] in r["uses_obs"]: ax.text(-0.45, yy - 0.02, wrap("Built from the measurement: " + r["uses_obs"][L["input"]], 60), fontsize=8.5, color=INK2, va="top")
    else: ax.text(0.2, 0.5, "No inputs stored with these readings.\nNothing can be graded: that is the gap.", fontsize=11, color=INK2, ha="center")
    # B: probability each input belongs
    ax = fig.add_subplot(gs[0, 1]); pip = B.get("pip", {})
    if pip:
        it = sorted(pip.items(), key=lambda kv: -kv[1])[:10][::-1]
        ax.barh(range(len(it)), [v for _, v in it], color=[BLUE if v >= 0.8 else BLUE_L if v >= 0.5 else GREY for _, v in it], height=0.62)
        ax.set_yticks(range(len(it))); ax.set_yticklabels([nice(k)[:26] for k, _ in it], fontsize=8.8); ax.set_xlim(0, 1.0); ax.axvline(0.8, color=INK, lw=1, ls=(0, (3, 3)))
        ax.text(0.79, -0.45, "0.8 = likely real ", fontsize=8, color=INK2, va="bottom", ha="right"); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel("probability the input belongs in the error model"); ax.set_title("How sure: Bayesian inclusion probability")
    else:
        ax.axis("off"); ax.text(0.5, 0.5, wrap("Too few independent readings for a probability (" + B.get("skipped", "no inputs") + ").", 40), ha="center", va="center", color=INK2)
    # C: cause or marker
    ax = fig.add_subplot(gs[0, 2]); ax.axis("off"); ax.text(-0.25, 1.08, "Cause or marker?", fontsize=11, weight="bold", transform=ax.transAxes); ax.text(-0.25, 1.01, "what survives when the other inputs are held fixed", fontsize=8.8, color=INK2, transform=ax.transAxes)
    rows = sorted(G.items(), key=lambda kv: kv[1]["p"])[:8]; yy = 0.9
    for k, v in rows:
        if v["direct"]: tag, col = "stays", BLUE
        elif v.get("screened_by"): tag, col = "explained by " + ", ".join(nice(s) for s in v["screened_by"]), ORANGE
        else: tag, col = "no link found", INK2
        ax.text(-0.25, yy, nice(k)[:28], fontsize=9.3, va="top", transform=ax.transAxes); ax.text(0.42, yy, wrap(tag, 30), fontsize=9.3, va="top", color=col, weight="bold" if v["direct"] else "normal", transform=ax.transAxes)
        yy -= 0.105 * (1 + wrap(tag, 30).count("\n") * 0.7)
    if not rows: ax.text(0.3, 0.5, "No inputs.", color=INK2)
    ax.text(-0.25, -0.05, wrap("'Stays' means no other listed input explains it away. It can still be a marker for something not in the table.", 75), fontsize=8, color=INK2, va="top", transform=ax.transAxes)
    # D: what a fix would buy
    ax = fig.add_subplot(gs[1, 0]); gn = r.get("gain", {})
    if gn:
        it = list(gn.items())[::-1]; bar10 = 0.1 * r["typical"] * f
        for i, (k, v) in enumerate(it):
            ax.plot([v["lo"] * f, v["hi"] * f], [i, i], color=BLUE, lw=3, solid_capstyle="round"); ax.plot(v["gain"] * f, i, "o", color=INK, ms=6)
        ax.axvline(0, color=AXIS, lw=1); ax.axvline(bar10, color=INK, lw=1, ls=(0, (3, 3))); ax.text(bar10, len(it) - 0.45, " 10 % of typical miss", fontsize=8, color=INK2)
        ax.set_yticks(range(len(it))); ax.set_yticklabels([nice(k)[:26] for k, _ in it], fontsize=8.8); ax.set_ylim(-0.6, len(it) - 0.2); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel(f"drop in typical miss ({u}) if this term were fixed; bar = 80 % range"); ax.set_title("What a perfect fix would buy")
    else: ax.axis("off")
    # E: what this table can and cannot see
    ax = fig.add_subplot(gs[1, 1]); sc = r.get("screen", {})
    if sc:
        it = sorted(sc.items(), key=lambda kv: -abs(kv[1]["rho"]))[:10][::-1]; lim = [(mb if v["level"] == "between" and mb else mw or mb or 1.0) for _, v in it]
        ax.barh(range(len(it)), [abs(v["rho"]) for _, v in it], color=[BLUE if abs(v["rho"]) >= l else GREY for (_, v), l in zip(it, lim)], height=0.62)
        for i, l in enumerate(lim): ax.plot([l, l], [i - 0.42, i + 0.42], color=INK, lw=1.6)
        ax.set_yticks(range(len(it))); ax.set_yticklabels([nice(k)[:26] for k, _ in it], fontsize=8.8); ax.set_xlim(0, 1); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel("strength of the link (rank correlation, sign dropped)"); ax.set_title("Can this table see it?  (tick = weakest findable link)")
    else: ax.axis("off")
    # F: words
    ax = fig.add_subplot(gs[1, 2]); ax.axis("off"); ax.text(-0.25, 1.08, "In plain words", fontsize=11, weight="bold", transform=ax.transAxes); yy = 0.95
    for line in words(r):
        t = wrap("•  " + line, 64); ax.text(-0.25, yy, t, fontsize=9, va="top", linespacing=1.3, transform=ax.transAxes); yy -= 0.075 * (t.count("\n") + 1) + 0.03
    fig.text(0.02, 0.012, "Protocol 38 · gridzip-lab results/physics/sweep38", fontsize=7.5, color=INK2); fig.savefig(path, dpi=130); plt.close(fig)


def words(r):
    f, u = U(r); out = []; L = r.get("lead"); B = r.get("bma", {}); G = r.get("graph", {})
    if not L: return ["Nothing to grade without inputs."]
    k = L["input"]; g = r["gain"][k]
    if g["gain"] > 0: out.append(f"Top lead {nice(k)} gets grade {L['grade']}. A perfect fix is forecast to cut the typical miss by {fmt(g['gain'] * f)} {u} "
                                 f"({100 * g['share']:.0f} %; 80 % range {fmt(g['lo'] * f)} to {fmt(g['hi'] * f)}).")
    else: out.append(f"Top lead {nice(k)} gets grade {L['grade']}. The link is real in rank but a straight-line fix is forecast to buy nothing on left-out groups.")
    sure = [nice(a) for a, b in B.get("pip", {}).items() if b >= 0.8]; poss = [nice(a) for a, b in B.get("pip", {}).items() if 0.5 <= b < 0.8]
    if B.get("pip"): out.append("Likely real (probability 0.8 or more): " + (", ".join(sure) if sure else "none") + ("; possible: " + ", ".join(poss) if poss else "") + ".")
    sc = [(nice(a), [nice(s) for s in b["screened_by"]]) for a, b in G.get("inputs", {}).items() if b.get("screened_by")]
    if sc: out.append("Explained away by another input (markers, not separate causes): " + "; ".join(f"{a} by {', '.join(s)}" for a, s in sc[:4]) + ".")
    lk = [nice(a) for a, b in r.get("leak", {}).items() if b["leak"]] + [nice(a) for a in r["uses_obs"]]
    if lk: out.append("Built from the measurement, so not clean evidence: " + ", ".join(dict.fromkeys(lk)) + ".")
    c = r.get("contrast")
    if c: out.append({"flat": "The model is too flat (highs too low, lows too high)", "stretched": "The model is too stretched", "none": "No flat or stretched pattern survives"}[c["call"]]
                     + (" once measurement scatter is allowed for." if c["corrected"] else " on the check measurement scatter cannot fake."))
    return out


def dashboard(R, path):
    n = len(R); fig, ax = plt.subplots(figsize=(16, 1.9 + 0.6 * n)); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(-n - 0.6, 1.5)
    cols = [("Model and test", 0.0), ("Top lead", 0.215), ("Grade", 0.35), ("A perfect fix would cut\nthe typical miss by", 0.685), ("Weakest link the table can\nfind (rank correlation)", 0.86)]
    for t, x in cols: ax.text(x, 0.55, t, fontsize=9.6, weight="bold", va="bottom")
    for j, t in enumerate(("Real?", "Direct?", "Clean?", "Worth\nit?", "6+\ngroups?")): ax.text(0.425 + j * 0.05, 0.55, t, fontsize=9.2, weight="bold", va="bottom")
    ax.plot([0, 1], [0.4, 0.4], color=AXIS, lw=1)
    for i, r in enumerate(R):
        y = -i - 0.1; f, u = U(r); L = r.get("lead"); ax.plot([0, 1], [y - 0.5, y - 0.5], color=GRID, lw=0.7)
        ax.text(0, y, NAMES[r["key"]], fontsize=9.6, weight="bold", va="center")
        m = r["mde"]; b_, w_ = m.get("between"), m.get("within"); mm = min(v for v in (b_, w_) if v)
        ax.text(0.86, y, (f"between {b_:.2f}, inside {w_:.2f}" if b_ and w_ else f"{mm:.2f}") + ("  (too few)" if mm > 0.7 else ""), fontsize=9.2, va="center", color=INK if mm <= 0.7 else ORANGE)
        if not L: ax.text(0.215, y, "no inputs stored", fontsize=9.4, color=INK2, va="center"); continue
        ax.text(0.215, y, nice(L["input"])[:22], fontsize=9.4, va="center"); ax.text(0.365, y, L["grade"], fontsize=15, weight="bold", va="center", color=INK if L["grade"] != "C" else INK2)
        for j, (nm, ok) in enumerate(L["checks"].items()):
            ax.text(0.425 + j * 0.05, y, "yes" if ok else "no", fontsize=9.2, va="center", color=BLUE if ok else ORANGE, weight="bold")
        g = r["gain"][L["input"]]; ax.text(0.685, y, f"{fmt(g['gain'] * f)} {u}  ({100 * g['share']:.0f} %;  {fmt(g['lo'] * f)} to {fmt(g['hi'] * f)})", fontsize=9.4, va="center", color=INK if g["lo"] > 0 else INK2)
    fig.text(0.03, 0.965, "Every model's top lead, graded: is it real, is it a cause, and what would fixing it buy?", fontsize=15, weight="bold", va="top")
    fig.text(0.03, 0.02, "The five checks, left to right: survives a group-aware test · stays when other inputs are held fixed · not built from the measurement · a fix buys 10 % or more · 6 or more groups.\n"
             "A = all five. Grades rank leads on spent test data; only a fix scored in that model's fast loop is a result. Range = 80 % of resampled groups.", fontsize=8.6, color=INK2, va="bottom")
    fig.subplots_adjust(left=0.03, right=0.985, top=0.9, bottom=0.1); fig.savefig(path, dpi=130); plt.close(fig)


def track(path):
    Ls = json.loads((ROOT / "physics/sweep38/leads.json").read_text()); order = {"hit": 0, "miss": 1, "null agreed": 2, "pending": 3}
    Ls = sorted(Ls, key=lambda l: (order[l["outcome"]], l["date"])); col = {"hit": BLUE, "miss": ORANGE, "null agreed": INK2, "pending": GREY}
    lab = {"hit": "fix worked", "miss": "fix did not work", "null agreed": "said 'nothing here', held up", "pending": "not scored yet"}
    fig, ax = plt.subplots(figsize=(16, 0.42 * len(Ls) + 2.2)); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(-len(Ls) - 0.5, 1.2)
    for t, x in (("Outcome", 0), ("Model", 0.15), ("What the compressor named", 0.225), ("Fix built from it", 0.5), ("What happened", 0.68)): ax.text(x, 0.4, t, weight="bold", fontsize=9.8)
    ax.plot([0, 1], [0.2, 0.2], color=AXIS, lw=1)
    for i, l in enumerate(Ls):
        y = -i - 0.3; ax.plot(0.008, y, "s", color=col[l["outcome"]], ms=9); ax.text(0.022, y, lab[l["outcome"]], fontsize=9, va="center", color=INK)
        ax.text(0.15, y, l["model"], fontsize=9, va="center"); ax.text(0.225, y, l["lead"][:58], fontsize=9, va="center"); ax.text(0.5, y, l["fix"][:38], fontsize=9, va="center"); ax.text(0.68, y, l["note"][:75], fontsize=8, va="center", color=INK2)
    c = {k: sum(l["outcome"] == k for l in Ls) for k in order}
    fig.text(0.03, 0.97, f"The compressor's track record: {c['hit']} fixes worked, {c['miss']} did not, {c['null agreed']} 'nothing here' calls held up, {c['pending']} not scored yet", fontsize=14.5, weight="bold", va="top")
    fig.text(0.03, 0.02, "Compiled 10 Dec from each model thread's own records. The fixes that worked had one clear mechanism and a large effect. The ones that did not were markers, small effects, or inputs built from the measurement.", fontsize=8.8, color=INK2)
    fig.subplots_adjust(left=0.03, right=0.985, top=0.9, bottom=0.07); fig.savefig(path, dpi=130); plt.close(fig)


def experiments(path):
    E = json.loads((RES / "experiments.json").read_text()); f = 3.281; fig, axs = plt.subplots(1, 3, figsize=(16, 5.4), gridspec_kw=dict(left=0.09, right=0.98, top=0.78, bottom=0.2, wspace=0.36))
    ax = axs[0]; R = E["retro_G1"]
    for i, (k, lab) in enumerate((("capped", "with the physical limit\n(a carve lowers water by at\nmost the depth it adds)"), ("fitted", "straight-line fit only"))):
        v = R[k]; ax.plot([v["lo"] * f, v["hi"] * f], [i, i], color=BLUE, lw=4, solid_capstyle="round"); ax.plot(v["gain"] * f, i, "o", color=INK, ms=7); ax.text(v["lo"] * f, i - 0.2, f"chance of reaching the bar: {100 * v['p_bar']:.0f} %", fontsize=8.6, va="top", color=INK2)
    ax.axvline(R["measured_gain"] * f, color=ORANGE, lw=2); ax.text(R["measured_gain"] * f - 0.05, 1.45, "measured: 0.20 ft ", color=INK, fontsize=9, va="bottom", ha="right")
    ax.axvline(R["bar"] * f, color=INK, lw=1, ls=(0, (3, 3))); ax.text(R["bar"] * f, -0.62, " pass bar 0.33 ft", fontsize=8.6, color=INK2)
    ax.set_yticks([0, 1]); ax.set_yticklabels(["with physical\nlimit", "line fit\nonly"]); ax.set_ylim(-0.75, 1.7); ax.set_xlim(-3.0, 2.6); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_xlabel("drop in typical miss at the 4 probe gauges (ft)"); ax.set_title("Looking back: the bed-carve fix (G1)\nforecast from the pre-fix table vs what was measured")
    ax = axs[1]; F = E["forecast_G36"]; ks = sorted(F["by_cap"], key=float); ax.plot([float(k) for k in ks], [F["by_cap"][k] * f for k in ks], color=BLUE, lw=2, marker="o", ms=5)
    ax.axhline(F["bar"] * f, color=INK, lw=1, ls=(0, (3, 3))); ax.text(0.1, F["bar"] * f, "pass bar", fontsize=8.6, color=INK2, va="bottom"); b = F["best_cap"]
    ax.annotate(f"best near {b['k']}: {b['gain'] * f:.1f} ft\n(80 % range {b['lo'] * f:.1f} to {b['hi'] * f:.1f})", (float(b["k"]), b["gain"] * f), (0.52, b["gain"] * f * 0.98), fontsize=9, color=INK, arrowprops=dict(arrowstyle="-", color=AXIS))
    ax.set_xlabel("share of the surveyed bed deficit the carve removes (knob SURVEY_K)"); ax.set_ylabel("forecast drop in typical miss (ft)"); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.set_ylim(0, None)
    ax.set_title("Looking forward: the bed-survey probe (G36)\nforecast written down before the result is in")
    ax = axs[2]; A = E["A_to_G3"]; d = (np.abs(A["before"]) - np.abs(A["after"])) * f
    S = json.loads((RES / "experiments_sites.json").read_text()) if (RES / "experiments_sites.json").exists() else None
    x = np.array(S["A_to_G3_surveyed"]) * f if S else np.arange(len(d)); ax.scatter(x, d, s=46, color=BLUE, zorder=3, edgecolor="white", linewidth=1.5); ax.axhline(0, color=AXIS, lw=1)
    v = A["inputs"]["surveyed_bed_deficit"]; ax.set_xlabel("surveyed bed deficit at the gauge (ft)"); ax.set_ylabel("how much the kept fix G3 helped (ft)"); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_title("Reading a finished experiment: the roughness\nfix helped most where the bed is most wrong"); ax.text(0.03, 0.93, f"rank correlation {v['rho']:+.2f}, p {v['p']:.3f}, 10 gauges", transform=ax.transAxes, fontsize=9, color=INK2)
    fig.text(0.03, 0.965, "Feeding fast-loop results back in: forecasts checked against a finished probe, and one on record for a running probe", fontsize=14.5, weight="bold", va="top")
    fig.text(0.03, 0.03, "River gauges, FloodSim cycle 2, spent DEV sites. 10 gauges at most: a pattern needs rho of about 0.75 to count, so read the right panel as a lead. It hints the roughness fix is partly standing in for missing riverbed.", fontsize=8.8, color=INK2)
    fig.savefig(path, dpi=130); plt.close(fig)


def upgrades(path):
    P = lambda k: json.loads((RES / f"planted_{k}.json").read_text()); v1, v2, v2c, v3, v4, v5, v7 = P("V1"), P("V2"), P("V2_confirm"), P("V3"), P("V4"), P("V5"), P("V7")
    rows = [("V1  What a fix would buy (expected gain)", v1["coverage"], 0.70, None, None, v1["keep"], "range covers the true gain"),
            ("V2  Bayesian probability an input is real (at 0.8)", v2c["power"], 0.70, v2c["false"], None, v2c["keep"], "missed twice at 0.5 (false 14.5 %); 0.8 confirmed on new seeds"),
            ("V3  Cause graph: keeps the cause, drops its copy", v3["Z_direct"], 0.80, v3["false_direct"], None, v3["keep_graph"], f"noisy copy wrongly kept {100 * v3['X_direct']:.1f} %"),
            ("V3  Leak guard: inputs built from the measurement", min(v3["leak_obs"], v3["leak_err"]), 0.95, v3["clean_flagged"], None, v3["keep_leak"], f"but flags a copy of the model output {100 * v3['model_out_flagged']:.0f} % of the time"),
            ("V4  Which input, what shape (tree importance)", v4["top_right"], 0.90, v4["false"], None, v4["keep"], "first try 90 % false; chance guard cut power to 55 %: dropped"),
            ("V4b Which input carries a bent effect (binned read)", min(P("V4b")["step"], P("V4b")["u"]), 0.80, P("V4b")["false"], None, P("V4b")["keep"], f"replaces V4; weak for causes that differ only between groups ({100 * P('V4b')['group_step']:.0f} % at 20 groups)"),
            ("V8b Chance check for neighbors in space (36 rotated tiles)", P("V8b")["power_tiles"], 0.70, P("V8b")["false_tiles"], P("V8b")["false_rows"], P("V8b")["keep"], "at 16 tiles it missed twice (false 14 %, then power 62 %); 36 tiles confirmed on new seeds"),
            ("V5  Too flat / too stretched, measurement scatter allowed", v5["power"], 0.80, v5["false"], v5["old_bland_altman_false"], v5["keep"], "first try 14 % false; widened range, new seeds"),
            ("V6  Smallest link a table can find", 1.0 if P("V6")["keep"] else 0.0, 1.0, None, None, P("V6")["keep"], "formula within 0.02 of simulation"),
            ("V7  Reading finished experiments (before/after)", v7["power"], 0.60, v7["false"], None, v7["keep"], "")][::-1]
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.8), sharey=True, gridspec_kw=dict(left=0.33, right=0.985, top=0.8, bottom=0.1, wspace=0.06))
    for i, (name, pw, bar, fa, old, keep, note) in enumerate(rows):
        axs[0].barh(i, pw, color=BLUE if keep else GREY, height=0.6); axs[0].plot([bar, bar], [i - 0.4, i + 0.4], color=INK, lw=1.5); axs[0].text(pw + 0.015, i, f"{100 * pw:.0f} %", va="center", fontsize=9)
        if fa is not None: axs[1].barh(i, fa, color=BLUE if fa <= 0.10 else GREY, height=0.6); axs[1].text(max(fa, 0.10) + 0.008, i + 0.18, f"{100 * fa:.1f} %", va="center", fontsize=9)
        else: axs[1].text(0.11, i + 0.18, "n/a", va="center", fontsize=9, color=INK2)
        if old: old = min(old, 0.5); axs[1].plot(old, i + 0.18, marker="x", color=ORANGE, ms=8, mew=2.5); axs[1].text(old + 0.012, i + 0.18, f"old check: {100 * (P('V8b')['false_rows'] if name.startswith('V8b') else old):.0f} %", va="center", fontsize=8.5, color=INK2)
        if note: axs[1].text(0.11, i - 0.2, note, va="center", fontsize=8.2, color=INK2)
    axs[0].set_yticks(range(len(rows))); axs[0].set_yticklabels([r[0] + ("   KEPT" if r[5] else "   missed") for r in rows], fontsize=9.5); axs[0].set_xlim(0, 1.15); axs[1].set_xlim(0, 0.62)
    axs[1].axvline(0.10, color=INK, lw=1.5); axs[1].text(0.102, len(rows) - 0.45, "limit 10 %", fontsize=8.5, color=INK2)
    for a in axs: a.grid(axis="x", color=GRID, lw=0.6); a.set_axisbelow(True); a.xaxis.set_major_formatter(lambda v, _: f"{100 * v:.0f} %")
    axs[0].set_title("Finds what was planted (black tick = the bar it had to reach)"); axs[1].set_title("False finds on pure noise (must stay under 10 %)")
    fig.text(0.02, 0.94, "Round two of compressor upgrades, each tested on planted data before use", fontsize=15, weight="bold"); fig.savefig(path, dpi=130); plt.close(fig)


BENT = [("wind_street", "cells_to_wall", "Wind: grid cells to the nearest wall", 1, "cells", "the miss sits in the first ~3 cells, flat beyond:\na step, not a slope"),
        ("wind_street", "side_wall", "Wind: how much a wall runs beside the flow", 1, "0 = none, 1 = full", "too slow at both ends, too fast between"),
        ("flood_river", "bed_deficit", "River: model bed above the lowest measured stage", 3.281, "ft", "only the two ends are off; middle gauges flat.\nBuilt from the measurement: a marker, not proof"),
        ("flood_river", "flow_vs_q2", "River: flow as a share of the 2-year flood", 1, "x 2-year flood", "a hump the straight-line check missed;\na fix would not lower the typical miss"),
        ("fire_spread", "wind_10m", "Fire: wind at 33 ft", 2.237, "mph", "FAILS the neighbor-aware check (cycle 2, p 0.15):\ntreat as not shown. 4 fires, old A32 tables"),
        ("fire_spread", "path_upslope", "Fire: slope along the path from the start", 100, "% grade", "FAILS the neighbor-aware check (cycle 2, p 1.0):\ntreat as not shown. 4 fires, old A32 tables"),
        ("hurricane_cross", "northwest_drift", "Hurricane: left/right miss vs northwest drift", 1, "share of motion toward NW", "U shape, about 15 to 20 mi each way; small"),
        ("heat_air", "mixing_depth_m", "Heat: depth of the mixed air layer", 3.281, "ft", "warm when shallow, cool when deep;\na fix buys nothing city-wide")]


def bent(path):
    """A6: the inputs whose effect is bent, drawn as the mean signed error in equal-count bins."""
    fig, axs = plt.subplots(2, 4, figsize=(16, 8.6), gridspec_kw=dict(left=0.055, right=0.985, top=0.8, bottom=0.12, wspace=0.34, hspace=0.95))
    for ax, (key, a, title, fx, xu, note) in zip(axs.ravel(), BENT):
        r = load(key); v = r["shape"]["inputs"][a]; f, u = U(r); f = 1.0 if r["unit"] == "reach" else f; u = "share of points" if r["unit"] == "reach" else u
        ys = [f * c["y"] for c in v["curve"]]; xs = range(len(ys)); lin = r.get("screen", {}).get(a, {}).get("q", 1) <= 0.05
        ax.bar(xs, ys, color=[BLUE if y >= 0 else ORANGE for y in ys], width=0.72); ax.axhline(0, color=INK, lw=0.8)
        for x, y, c in zip(xs, ys, v["curve"]): ax.text(x, y + (0.04 if y >= 0 else -0.04) * (max(map(abs, ys)) or 1), fmt(y), ha="center", va="bottom" if y >= 0 else "top", fontsize=8.5)
        ax.set_xticks(list(xs)); ax.set_xticklabels([fmt(fx * c["x"]) for c in v["curve"]], fontsize=8.5); ax.set_xlabel(f"{xu}  (each bar = an equal share of the readings)", fontsize=8.2)
        ax.set_ylabel(f"mean error, {u}", fontsize=8.5); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.margins(y=0.22)
        gb = r.get("gain_bins", {}).get(a); gl = r.get("gain", {}).get(a)
        buy = "" if not gb else f"bent fix buys {max(0, 100 * gb['share']):.0f} % of the typical miss" + (f" (straight line: {max(0, 100 * gl['share']):.0f} %)" if gl else "")
        ax.set_title(wrap(title, 38), fontsize=10.5, pad=32)
        ax.text(0, 1.02, ("straight-line check also saw it" if lin else "straight-line check MISSED it") + (f"\n{buy}" if buy else ""), transform=ax.transAxes, fontsize=8.3, color=INK2, va="bottom")
        ax.text(0, -0.36, note, transform=ax.transAxes, fontsize=8.3, color=INK2, va="top")
    fig.text(0.02, 0.955, "Where the errors bend: what the new curved-effect read found", fontsize=15, weight="bold")
    fig.text(0.02, 0.915, "Blue = model too high, orange = too low, by level of one input. Chance-checked with whole groups kept together (all shown pass at 5 % across every input). "
             "The two fire panels did not survive the stricter neighbor-aware check added in cycle 2; the wind panels did.", fontsize=9.2, color=INK2)
    fig.savefig(path, dpi=130); plt.close(fig)


def tiled(path):
    """A9: which inputs survive when neighboring rows are kept together (36 rotated tiles per group)."""
    T = json.loads((RES / "tiled.json").read_text()); keys = [k for k in ("fire_spread", "wind_street") if "inputs" in T.get(k, {})]
    fig, axs = plt.subplots(1, 2, figsize=(16, 7.2), gridspec_kw=dict(left=0.13, right=0.985, top=0.78, bottom=0.12, wspace=0.42, width_ratios=[1.25, 1]))
    for ax, k in zip(axs, keys):
        I = T[k]["inputs"]; names = sorted(I, key=lambda a: abs(I[a]["rho"])); old = sum(1 for a in names if (I[a]["row_q"] is not None and I[a]["row_q"] <= 0.05) or (I[a]["row_bent_fam_p"] or 1) <= 0.05)
        ok = lambda v: v["fam_p"] <= 0.05 or (v["bent_fam_p"] or 1) <= 0.05; new = sum(ok(I[a]) for a in names)
        for i, a in enumerate(names):
            v = I[a]; ax.barh(i, abs(v["rho"]), color=BLUE if ok(v) else GREY, height=0.62)
            was = (v["row_q"] is not None and v["row_q"] <= 0.05) or (v["row_bent_fam_p"] or 1) <= 0.05
            ax.text(abs(v["rho"]) + 0.008, i, ("survives" + (" (bent only)" if v["fam_p"] > 0.05 else "") if ok(v) else "passed the old check, fails the new one" if was else "passed neither"), va="center", fontsize=8.6, color=INK if ok(v) else INK2)
        ax.set_yticks(range(len(names))); ax.set_yticklabels([nice(a) for a in names], fontsize=9.2); ax.set_xlim(0, 0.75); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_xlabel("strength of the link between the input and the error (rank correlation, tile level)", fontsize=8.8)
        ax.set_title(f"{NAMES[k]}\n{old} of {len(names)} inputs passed the old check; {new} survive", fontsize=11)
        ax.text(0, -0.105, f"{T[k]['tiles']} tiles in {T[k]['groups']} {'fires' if k == 'fire_spread' else 'tunnel cases'}, about {T[k]['rows_per_tile']:.0f} points per tile" + ("; tables are from the old A32 run" if k == "fire_spread" else ""), transform=ax.transAxes, fontsize=8.5, color=INK2)
    fig.text(0.02, 0.945, "Keeping neighbors together: which leads survive a stricter chance check", fontsize=15, weight="bold")
    fig.text(0.02, 0.9, "Points next to each other on a map look alike, so the old check counted the same evidence many times (on smooth pure noise it cried wolf 100 % of the time). "
             "The new check averages points into map tiles and rotates the tiles. Blue = survives. Storm-surge marks: too few per storm to tile, not checked.", fontsize=9.2, color=INK2, wrap=True)
    fig.savefig(path, dpi=130); plt.close(fig)


def calibration(path):
    """Cycle 3: forecast of what a fix would buy (range) against what it bought, as a share of the miss before the fix."""
    P = [q for q in json.loads((RES / "calibration.json").read_text()) if q["kind"] != "void"][::-1]; fig, ax = plt.subplots(figsize=(16, 1.6 + 0.62 * len(P)))
    for i, q in enumerate(P):
        b = q["before"]; lo, hi, f = (100 * q[k] / b for k in ("lo", "hi", "forecast")); done = q["measured"] is not None
        ax.plot([lo, min(hi, 110)], [i, i], color=BLUE_L if done else GREY, lw=9, solid_capstyle="round", zorder=2); ax.plot(min(f, 110), i, "o", color=BLUE if done else INK2, ms=9, zorder=3, mfc=BLUE if done else "white", mew=2)
        if done:
            m = 100 * q["measured"] / b; ax.plot(min(m, 110), i, marker="D", color=ORANGE, ms=10, zorder=4, mec="white", mew=1.5)
            ax.text(118, i, ("inside the range" if q["inside"] else ("worse than the range" if m < lo else "better than the range" if m > hi else "MISSED: outside the range")) + f"   forecast {f:.0f} %, got {m:.0f} %", va="center", fontsize=9.5, color=INK if q["inside"] else ORANGE, weight="normal" if q["inside"] else "bold")
        else: ax.text(118, i, f"waiting for the run   forecast {f:.0f} % ({lo:.0f} to {hi:.0f} %)", va="center", fontsize=9.5, color=INK2)
    ax.set_yticks(range(len(P))); ax.set_yticklabels([f"{q['model']}: {q['what']}" + ("" if q["kind"] == "retro" else "  [written before the run]") for q in P], fontsize=9.5)
    ax.axvline(0, color=INK, lw=0.8); ax.set_xlim(-60, 250); ax.set_xticks(range(-50, 101, 25)); ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.set_ylim(-0.7, len(P) - 0.3)
    ax.set_xlabel("drop in the typical miss, as a share of the miss before the fix (%)                                                                                    ", fontsize=9.5)
    n = sum(q["measured"] is not None for q in P); k = sum(bool(q["inside"]) for q in P)
    fig.text(0.02, 0.95, f"Do the compressor's forecasts match what fixes bought?  {k} of {n} scored so far landed inside the range", fontsize=15, weight="bold")
    fig.text(0.02, 0.905, "Bar = forecast range (10th to 90th percentile), circle = forecast, orange diamond = what the fix really bought. Rows without the [written before the run] tag were computed after the fact from the table as it stood "
             "before each fix. Misses so far: an input built from the measurement, a tuner pushing a setting to its limit, and two heat forecasts made on the wrong yardstick.", fontsize=9.2, color=INK2, wrap=True)
    fig.subplots_adjust(left=0.36, right=0.985, top=0.83, bottom=0.12); fig.savefig(path, dpi=130); plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); R = [load(k) for k in ORDER if (RES / f"{k}.json").exists()]
    for r in R: page(r, OUT / f"p38_{r['key']}.png")
    dashboard(R, OUT / "p38_dashboard.png"); track(OUT / "p38_track_record.png"); experiments(OUT / "p38_experiments.png"); upgrades(OUT / "p38_upgrades.png"); bent(OUT / "p38_bent_effects.png"); tiled(OUT / "p38_neighbors.png"); calibration(OUT / "p38_forecast_record.png")
    print("wrote", len(R) + 7, "charts to", OUT)
