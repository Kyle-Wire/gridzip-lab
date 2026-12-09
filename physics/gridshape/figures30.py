"""Protocol 30 figures. python physics/gridshape/figures30.py <outdir>"""
import json, math, os, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, RegularPolygon
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results" / "physics"; OUT = Path([a for a in sys.argv[1:] if not a.startswith("--")][0]); OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path(__file__).parent)); import g1_fire as G
C = {"square CA, 8 directions": "#f47230", "square CA, 16 directions": "#ec4647", "hex CA, 6 directions": "#00b894",
     "hex CA, 12 directions": "#008a17", "FireSim level set (square)": "#257de0"}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666",
                     "axes.labelcolor": "#191919", "xtick.color": "#666", "ytick.color": "#666", "figure.facecolor": "white"})

def fig_shapes():
    G.H = 30.0; lb = 3.0; hd = 15.0; th = math.radians(hd); n = int(G.H * 1.15) + 6
    fig, axs = plt.subplots(1, 5, figsize=(17, 3.3))
    sys.path.insert(0, os.environ.get("FIRESIM", "/home/user/firesim"))
    from firesim.levelset import arrival
    lats = [("square CA, 8 directions", G.square_lattice(n, 1)), ("hex CA, 6 directions", G.hex_lattice(n, False)),
            ("square CA, 16 directions", G.square_lattice(n, 2)), ("hex CA, 12 directions", G.hex_lattice(n, True)), ("FireSim level set (square)", None)]
    e = G.ecc(lb); a = G.H / (1 + e); c = a * e; b = a / lb
    for ax, (name, lat) in zip(axs, lats):
        if lat:
            pos, nb, src, _, k = lat; t = G.dijkstra(pos, nb, src, th, lb)
        else:
            ny = nx = 2 * n + 1; A, _ = arrival(np.full((ny, nx), 1.0), th, lb, 1.0, [(n, n, 0, 0)], G.H)
            ys, xs = np.mgrid[0:ny, 0:nx]; pos = np.c_[(xs - n).ravel(), (ys - n).ravel()].astype(float); t = np.where(np.isfinite(A), A, np.inf).ravel()
        burned = t <= G.H; truth = G.inside(pos[:, 0], pos[:, 1], th, lb)
        hexy = name.startswith("hex"); s = math.sqrt(2 / math.sqrt(3))
        for (x, y), bb, tr in zip(pos, burned, truth):
            if not (bb or tr): continue
            col = C[name] if bb else "#e8e8e8"
            if hexy: ax.add_patch(RegularPolygon((x, y), 6, radius=s / math.sqrt(3), orientation=0, fc=col, ec="white", lw=0.2))
            else: ax.add_patch(plt.Rectangle((x - .5, y - .5), 1, 1, fc=col, ec="white", lw=0.2))
        ax.add_patch(Ellipse((c * math.cos(th), c * math.sin(th)), 2 * a, 2 * b, angle=hd, fill=False, ec="#191919", lw=1.6))
        ar = burned.sum() / truth.sum()
        ax.set_title(f"{name}\nburned area {ar:.0%} of exact", fontsize=10.5); ax.set_xlim(-14, 34); ax.set_ylim(-12, 20); ax.set_aspect("equal"); ax.axis("off")
        ax.plot(0, 0, marker="*", color="#191919", ms=9)
    fig.suptitle("Fire from one point, wind 15° off the grid, length-to-breadth 3 (black outline = exact answer; grey = missed)", x=0.01, ha="left", fontsize=13)
    fig.tight_layout(); fig.savefig(OUT / "g1-fire-shapes.png", dpi=150, bbox_inches="tight"); plt.close(fig)

def fig_heading():
    d = json.load(open(R / "gridshape_g1.json"))
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=False)
    for ax, lb in zip(axs, (3.0, 6.0)):
        for m, col in C.items():
            rr = sorted([r for r in d if r["method"] == m and r["lb"] == lb], key=lambda r: r["heading"])
            ax.plot([r["heading"] for r in rr], [r["area_ratio"] for r in rr], "-o", color=col, lw=2, ms=5)
            ax.annotate(m, (rr[-1]["heading"], rr[-1]["area_ratio"]), xytext=(6, -7 if (m.startswith("hex CA, 6") and lb == 3.0) else (5 if (m.startswith("square CA, 8") and lb == 3.0) else 0)), textcoords="offset points", va="center", fontsize=9, color="#191919")
        ax.axhline(1, color="#191919", lw=1, ls="--"); ax.text(0.5, 1.02, "exact", fontsize=9, color="#666")
        ax.set_xlabel("wind direction relative to the grid (degrees)"); ax.set_ylabel("burned area / exact area")
        ax.set_title(f"length-to-breadth {lb:.0f} ({'moderate' if lb == 3 else 'strong'} wind), head 60 cells", loc="left")
        ax.set_xlim(-2, 95); ax.set_xticks(range(0, 61, 15)); ax.grid(axis="y", color="#eee")
    fig.suptitle("Hex cells don't rescue a cellular fire model; FireSim's level set on squares beats every automaton", x=0.01, ha="left", fontsize=13)
    fig.tight_layout(); fig.savefig(OUT / "g1-fire-by-direction.png", dpi=150); plt.close(fig)

def fig_resolution():
    d = json.load(open(R / "gridshape_g1_refine.json"))
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    for hd, col in ((0.0, "#257de0"), (15.0, "#f47230"), (45.0, "#00b894")):
        for lb, mk in ((3.0, "o"), (6.0, "s")):
            rr = sorted([r for r in d if r["heading"] == hd and r["lb"] == lb], key=lambda r: r["head_cells"])
            ax.plot([r["head_cells"] for r in rr], [r["area_ratio"] - 1 for r in rr], "-" + mk, color=col, lw=2, label=f"{hd:.0f}° off grid, LB {lb:.0f}")
    ax.set_xscale("log", base=2); ax.set_xticks([30, 60, 120]); ax.set_xticklabels(["30", "60", "120"])
    ax.set_xlabel("cells from ignition to head (finer cells to the right)"); ax.set_ylabel("area too big (share)")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0)); ax.legend(frameon=False, fontsize=9); ax.grid(axis="y", color="#eee")
    ax.set_title("FireSim level set: error halves when cells halve, at every angle\n(the compressor names 'resolution', not grid shape)", loc="left", fontsize=11.5)
    fig.tight_layout(); fig.savefig(OUT / "g1-fire-resolution.png", dpi=150); plt.close(fig)

def fig_heat():
    d = json.load(open(R / "gridshape_g3.json")); o = json.load(open(R / "gridshape_g3_order.json"))
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    hs = [0, 15, 30, 45]
    ax.plot(hs, [r["peak"] for r in o if r["order"] == 1], "-o", color="#f47230", lw=2, label="linear interpolation (HeatSim today)")
    ax.plot(hs, [r["peak"] for r in o if r["order"] == 3], "-o", color="#257de0", lw=2, label="cubic interpolation (one-word change)")
    ax.axhline(1, color="#191919", ls="--", lw=1); ax.set_ylim(0, 1.08); ax.set_xticks(hs)
    ax.set_xlabel("wind direction relative to the grid (degrees)"); ax.set_ylabel("puff peak after 30 steps (exact = 1)")
    ax.legend(frameon=False, fontsize=9, loc="lower left"); ax.grid(axis="y", color="#eee")
    ax.set_title("HeatSim-style transport of a 3-cell warm puff:\nlinear smearing depends on direction; cubic removes it", loc="left", fontsize=11.5)
    fig.tight_layout(); fig.savefig(OUT / "g3-heat-transport.png", dpi=150); plt.close(fig)

if "--only-flood" not in sys.argv:
    for f in (fig_shapes, fig_heading, fig_resolution, fig_heat): f(); print(f.__name__)

def fig_flood():
    rs = [json.loads(l) for l in open(R / "gridshape_g2.jsonl")]
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.9), sharey=True)
    cols = {2: "#ec4647", 4: "#f47230", 8: "#257de0", 16: "#00b894"}
    for ax, mode, title in zip(axs, ("wall", "bank"), ("street between buildings (walls)", "creek cut into ground (sloped banks)")):
        for w, col in cols.items():
            rr = sorted([r for r in rs if r["mode"] == mode and r["width_cells"] == w], key=lambda r: r["theta"])
            x = [r["theta"] for r in rr]; y = [100 * r["err"] for r in rr]
            ax.plot(x, y, "-o", color=col, lw=2)
            for r, yy in zip(rr, y):
                if abs(r["h"] / r["h_prev"] - 1) >= 0.01: ax.plot(r["theta"], yy, "o", mfc="white", mec=col, ms=9, mew=2)
            ax.annotate(f"{w} cells wide", (x[-1], y[-1]), xytext=(6, 7 if (mode == "bank" and w == 2) else (-5 if (mode == "bank" and w == 4) else 0)), textcoords="offset points", va="center", fontsize=9)
        ax.axhspan(-5, 5, color="#eef5ee"); ax.text(40, 1.2, "within 5 %", fontsize=8.5, color="#666")
        ax.set_yscale("symlog", linthresh=10); ax.set_yticks([0, 5, 10, 20, 50, 100, 200, 500]); ax.set_yticklabels(["0", "5", "10", "20", "50", "100", "200", "500"])
        ax.set_xticks([0, 15, 30, 45]); ax.set_xlim(-2, 56); ax.set_xlabel("channel angle to the grid (degrees)")
        ax.set_title(title, loc="left"); ax.grid(axis="y", color="#eee")
    axs[0].set_ylabel("water depth too high (%)")
    fig.suptitle("FloodSim on square cells: a street or creek at an angle runs too deep unless it is ~16+ cells wide\n"
                 "(open circles: still rising when the run ended, so the true error is larger)", x=0.01, ha="left", fontsize=12.5)
    fig.tight_layout(); fig.savefig(OUT / "g2-flood-angle.png", dpi=150); plt.close(fig)

fig_flood(); print("flood")


def fig_verdict():
    rows = [("Flood (FloodSim)", "square 1 m finite volume;\nbuildings = wall cells", "angled streets 8 cells wide read\n18-38 % too deep; 16 cells: 8-12 %",
             "rotate grid to the street grid,\nor cut-cell / porosity faces", "test on fast loop"),
            ("Fire (FireSim)", "square level set", "hex automaton worse than square;\nlevel set error = resolution",
             "finer cells near the head\n(already shrinking with cell size)", "keep square"),
            ("Wind (WindSim)", "LBM D3Q19 cubes;\nRANS: snappyHexMesh", "D3Q19 already isotropic enough\nfor Navier-Stokes (literature)",
             "none needed for shape", "keep"),
            ("Heat (HeatSim)", "square 300 m grid,\nsemi-Lagrangian wind", "linear interpolation smears\n25 % more at 15/45 deg",
             "cubic interpolation\n(one argument)", "lead (heat frozen)"),
            ("Ground / reports", "radar geometry to\nsquare rasters", "no shape test needed", "H3 hexes only for\nsummaries / Field Station", "later, optional")]
    fig, ax = plt.subplots(figsize=(15, 5.2)); ax.axis("off")
    hdr = ["Engine", "Grid today", "What the tests found", "Cheapest fix", "Call"]
    xs = [0.0, 0.15, 0.36, 0.62, 0.85]
    for x, h in zip(xs, hdr): ax.text(x, 0.97, h, fontsize=12, weight="bold", va="top", transform=ax.transAxes)
    call_col = {"test on fast loop": "#f47230", "keep square": "#0aac23", "keep": "#0aac23", "lead (heat frozen)": "#f2a600", "later, optional": "#9c9c9c"}
    for i, r in enumerate(rows):
        y = 0.83 - i * 0.17
        ax.axhline  # noqa
        ax.plot([0, 1], [y + 0.075, y + 0.075], color="#e5e5e5", lw=1, transform=ax.transAxes)
        for j, (x, t) in enumerate(zip(xs, r)):
            if j == 4:
                ax.text(x, y, "\u25cf " + t, fontsize=11, va="center", color="#191919", transform=ax.transAxes)
                ax.text(x, y, "\u25cf", fontsize=11, va="center", color=call_col[t], transform=ax.transAxes)
            else:
                ax.text(x, y, t, fontsize=10.5 if j else 11.5, weight="bold" if j == 0 else None, va="center", transform=ax.transAxes)
    ax.set_title("Square vs hex vs triangle cells: what each SPARC engine would gain", loc="left", fontsize=14)
    fig.tight_layout(); fig.savefig(OUT / "verdict.png", dpi=150); plt.close(fig)

fig_verdict(); print("verdict")
