"""San Francisco BR3 run A: water-split pieces, stations, scorecard (one look, protocol fixed 1 Dec)."""
import json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from physics.figures13 import INK, INK2, GRID_C, BLUE, ORANGE

PIECES = {0: ("Marin piece (holds the reference)", "#7a9e7e"), 1: ("San Francisco piece", "#c9a36b"),
          2: ("East Bay piece", "#8aa2c8"), 3: ("other small pieces", "#bdbcb7"), 4: ("other small pieces", "#bdbcb7"),
          5: ("other small pieces", "#bdbcb7")}


def main(out):
    d = np.load("data/insar_sf/br3_a_points.npz"); g = json.load(open("data/insar_sf/br3_a_grades.json"))
    lat0, lon0 = float(np.nanmean(d["lat"])), float(np.nanmean(d["lon"]))
    e = (d["lon"] - lon0) * 111.32 * np.cos(np.radians(lat0)); n = (d["lat"] - lat0) * 110.57
    reg = d["bridged_region"]
    fig = plt.figure(figsize=(15, 8.6), facecolor="#fcfcfb")
    fig.suptitle("San Francisco: no verdict. The bay split the land into pieces, and our rule set aside every piece but the reference's",
                 fontsize=13.5, color=INK, x=0.02, ha="left", y=0.975)
    ax = fig.add_axes([0.03, 0.10, 0.42, 0.78])
    seen = set()
    for k, (lab, col) in PIECES.items():
        m = reg == k
        ax.scatter(e[m], n[m], s=0.4, color=col, rasterized=True, label=None if lab in seen else lab); seen.add(lab)
    m = reg < 0; ax.scatter(e[m], n[m], s=0.4, color="#dddcd8", rasterized=True)
    for i, s in enumerate(d["stations"]):
        sx = (d["station_lon"][i] - lon0) * 111.32 * np.cos(np.radians(lat0)); sy = (d["station_lat"][i] - lat0) * 110.57
        ax.plot(sx, sy, "^", ms=10, mfc="white", mec=INK, mew=1.5); ax.text(sx + 0.4, sy + 0.4, s, fontsize=9, color=INK, weight="bold")
    rx = (d["reference_lat_lon"][1] - lon0) * 111.32 * np.cos(np.radians(lat0)); ry = (d["reference_lat_lon"][0] - lat0) * 110.57
    ax.plot(rx, ry, "*", ms=16, color=ORANGE, mec="white"); ax.annotate("reference point", (rx, ry), (rx + 2, ry + 2.5), color=ORANGE, fontsize=9, weight="bold")
    lg = ax.legend(loc="lower left", markerscale=25, fontsize=8.5, frameon=True); lg.get_frame().set_alpha(0.9)
    ax.set_aspect("equal"); ax.set_facecolor("#eef2f5"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("Land the radar measured, coloured by unwrapped piece (blank = bay)", loc="left", fontsize=10.5, color=INK)

    ax = fig.add_axes([0.50, 0.30, 0.48, 0.58]); ax.axis("off")
    ev = {k: v["every_cell_counted"]["metrics"] for k, v in g["rows"].items()}
    rows = [("Check", "Graded (reference\npiece only)", "All pieces counted\n(not graded)"),
            ("Station pairs (OPERA rule)", "not testable: 0 pairs", f"{ev['opera_va1']['n']} of {ev['opera_va1']['n']} pass"),
            ("Pair rate error", "not testable", f"{ev['rate_rmse_dd']['rmse']:.1f} mm/yr  pass"),
            ("Bias", "not testable", f"{ev['rate_bias_loo']['bias']:+.2f} mm/yr  pass"),
            ("Error bars hold the truth", "not testable", "5 of 6  marginal"),
            ("Noise (OPERA rule, 8 ranges)", f"8 of 8  PASS (worst {g['rows']['noise_benchmark']['metrics']['worst_p68_mm_yr']:.1f})", "8 of 8 pass"),
            ("Two-station GPS check", "not testable", f"{ev['chi_a12_pair']['difference_mm_yr']:+.1f} vs {ev['chi_a12_pair']['tolerance_mm_yr']:.1f}  pass"),
            ("Fake 'perfect' cells (bug guard)", "0.000 %  fixed", "")]
    for i, row in enumerate(rows):
        y = 1 - i * 0.115
        for j, (txt, x) in enumerate(zip(row, (0.0, 0.36, 0.72))):
            col = INK if i == 0 or j == 0 else (BLUE if ("PASS" in txt or "pass" in txt or "fixed" in txt) else (INK2 if j == 2 else ORANGE))
            ax.text(x, y, txt, fontsize=10, color=col, weight="bold" if i == 0 or "PASS" in txt else "normal", va="top", transform=ax.transAxes)
        ax.plot([0, 1], [y - 0.085, y - 0.085], color=GRID_C, lw=0.8, transform=ax.transAxes)
    fig.text(0.50, 0.25, "What happened: the bay cuts the land into pieces that are unwrapped separately and then joined ('bridged').\n"
             "Our rule (from Pawnee) sets bridged land aside unless it is tied. The reference landed in the Marin piece,\n"
             "so 5 of 6 GPS stations sat on set-aside land, and no GPS check could be graded. This is not a pass.\n"
             "The noise check passed, and the bug fix worked (0 fake cells).\n"
             "Others' practice (OPERA, MintPy): put the reference in the LARGEST piece; we did not.\n"
             "Next, by the fix loop: research done, then a sandbox bay test of the rule change, then one more real site.",
             fontsize=9.2, color=INK, va="top")
    fig.text(0.02, 0.01, "Method 2 = insar_pipeline's own processing, Sentinel-1 ascending track 35, 144 dates, 6 public NGL GPS stations; moving ground masked from Govorcin et al. 2025 "
             "(Zenodo 10.5281/zenodo.11154177, CC-BY 4.0) before the run. Protocol BR3 sha256 85c95f9b.", fontsize=7.6, color=INK2)
    fig.savefig(out, dpi=150); print(out)


if __name__ == "__main__":
    import sys; main(sys.argv[1])
