"""Long Beach BR2 run A: map, station check, scorecard (one look, protocol fixed 30 Nov)."""
import json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from physics.figures13 import cmap, INK, INK2, GRID_C, BLUE, ORANGE
from physics.insar_m2 import design


def main(out):
    d = np.load("data/insar_lb/br2_a_points.npz"); g = json.load(open("data/insar_lb/br2_a_grades.json"))
    t = np.array([(np.datetime64(f"{s[:4]}-{s[4:6]}-{s[6:]}") - np.datetime64("2021-10-01")).astype(int) / 365.25 for s in d["dates"]])
    st = list(d["stations"]); R, G = [], []
    for i in range(len(st)):
        r, gg = d["station_harness_radar_mm"][i], d["station_gnss_los_mm"][i]; m = np.isfinite(r) & np.isfinite(gg)
        R.append(np.linalg.lstsq(design(t[m]), r[m], rcond=None)[0][1]); G.append(np.linalg.lstsq(design(t[m]), gg[m], rcond=None)[0][1])
    R, G = np.array(R) - np.median(R), np.array(G) - np.median(G)
    lat0, lon0 = float(np.nanmean(d["lat"])), float(np.nanmean(d["lon"]))
    e = (d["lon"] - lon0) * 111.32 * np.cos(np.radians(lat0)); n = (d["lat"] - lat0) * 110.57; r = d["rate_mm_yr"]
    fig = plt.figure(figsize=(15, 8.6), facecolor="#fcfcfb")
    fig.suptitle("Long Beach: our own processing passes 4 of 6 graded checks. Both misses trace to fixable causes outside the ground signal",
                 fontsize=13.5, color=INK, x=0.02, ha="left", y=0.975)
    ax = fig.add_axes([0.03, 0.12, 0.30, 0.76]); ok = np.isfinite(r)
    sc = ax.scatter(e[ok], n[ok], c=r[ok] - np.nanmedian(r), s=0.3, cmap=cmap, vmin=-8, vmax=8, rasterized=True)
    for i, s in enumerate(st):
        sx = (d["station_lon"][i] - lon0) * 111.32 * np.cos(np.radians(lat0)); sy = (d["station_lat"][i] - lat0) * 110.57
        ax.plot(sx, sy, "^", ms=9, mfc="white", mec=INK, mew=1.4); ax.text(sx + 0.5, sy + 0.4, s, fontsize=8.5, color=INK, weight="bold")
    one = ok & (d["temporal_coherence"] >= 0.999)
    ax.annotate("ARTIFACT: striped edge.\nCells marked 'perfect quality'\nbut full of jumps (a bug).\nThey leak into the noise check.", xy=(np.percentile(e[one], 95), np.percentile(n[one], 60)),
                xytext=(0.03, 0.97), textcoords="axes fraction", ha="left", va="top", fontsize=8.5, color=ORANGE, weight="bold",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=ORANGE, alpha=0.9), arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.5))
    ax.set_aspect("equal"); ax.set_facecolor("#bdbcb7"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("Ground movement it measured, mm/yr (oil fields and harbour show up)", loc="left", fontsize=10.5, color=INK)
    cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.04, pad=0.03); cb.set_label("blue = away from satellite (sinking), red = toward (rising)", fontsize=8.5)
    ax = fig.add_axes([0.39, 0.16, 0.25, 0.66]); lim = 5
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=1, ls="--"); ax.fill_between([-lim, lim], [-lim - 2.5, lim - 2.5], [-lim + 2.5, lim + 2.5], color=GRID_C, alpha=0.6, lw=0)
    for i, s in enumerate(st):
        ax.scatter(G[i], R[i], s=70, color=BLUE, edgecolor="white", linewidth=1.5, zorder=3); ax.text(G[i] + 0.15, R[i] + 0.15, s, fontsize=8.5, color=INK)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel("GPS says, mm/yr (relative to the 8-station middle)"); ax.set_ylabel("satellite says, mm/yr (same)")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title("All 8 stations: satellite against GPS\n(grey band = within 2.5 mm/yr)", loc="left", fontsize=10.5, color=INK)
    ax = fig.add_axes([0.68, 0.30, 0.30, 0.58]); ax.axis("off")
    rw = g["rows"]
    rows = [("Check", "Long Beach"),
            ("Station pairs (OPERA rule)", "28 of 28  PASS"),
            ("Pair rate error", f"{rw['rate_rmse_dd']['metrics']['rmse']:.1f} mm/yr  PASS"),
            ("Bias", f"+{rw['rate_bias_loo']['metrics']['bias']:.2f} mm/yr  PASS"),
            ("Error bars hold the truth", "8 of 8  PASS"),
            ("Noise (OPERA rule, 8 ranges)", "7 of 8 pass;\n20-50 km 5.045 vs 5.0  FAIL"),
            ("Two-station GPS check\n(LBCH vs HBCO)", "4.1 vs 1.7 allowed  FAIL\nGPS rates from another period"),
            ("Stitched ground", "38,128 points, none at a station")]
    for i, row in enumerate(rows):
        y = 1 - i * 0.12
        for j, (txt, x) in enumerate(zip(row, (0.0, 0.52))):
            col = INK if i == 0 or j == 0 else (ORANGE if "FAIL" in txt else (INK2 if "not" in txt or "none" in txt else BLUE))
            ax.text(x, y, txt, fontsize=10.2, color=col, weight="bold" if i == 0 or "PASS" in txt or "FAIL" in txt else "normal", va="top", transform=ax.transAxes)
        ax.plot([0, 1], [y - 0.09, y - 0.09], color=GRID_C, lw=0.8, transform=ax.transAxes)
    fig.text(0.68, 0.24, "One look, rules fixed beforehand: a fail on the record.\n"
             "Checked after the fact (not a regrade):\n"
             "- Noise: 4 % of cells had a fake 'perfect' score (bug,\n  fixed in insar_pipeline PR 24). Without them the\n  20-50 km figure is 3.96, under 5.0 in every range.\n"
             "- Two-station check: it used GPS rates over the\n  stations' whole records. Over the radar's own dates\n  (2021-25) the gap is about 0.6, inside the 1.7 allowed.",
             fontsize=9.2, color=INK, va="top")
    fig.text(0.02, 0.01, "Method 2 = insar_pipeline's own processing, Sentinel-1 ascending track 137, 148 dates, 8 public NGL GPS stations; moving ground masked from Govorcin et al. 2025 "
             "(Zenodo 10.5281/zenodo.11154177, CC-BY 4.0) before the run. Protocol BR2 sha256 5685d94b.", fontsize=7.6, color=INK2)
    fig.savefig(out, dpi=150); print(out)


if __name__ == "__main__":
    import sys; main(sys.argv[1])
