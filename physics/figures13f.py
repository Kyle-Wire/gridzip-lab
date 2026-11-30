"""Houston BR1 run A: radar against GPS at the 8 stations (relative to the station median), and the scorecard."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from physics.figures13 import cmap, INK, INK2, GRID_C, BLUE, ORANGE
from physics.insar_m2 import design


def main(out):
    d = np.load("data/insar_hou/br1_a_points.npz")
    t = np.array([(np.datetime64(f"{s[:4]}-{s[4:6]}-{s[6:]}") - np.datetime64("2021-10-02")).astype(int) / 365.25 for s in d["dates"]])
    st = list(d["stations"]); R, G = [], []
    for i in range(len(st)):
        r, g = d["station_harness_radar_mm"][i], d["station_gnss_los_mm"][i]; m = np.isfinite(r) & np.isfinite(g)
        R.append(np.linalg.lstsq(design(t[m]), r[m], rcond=None)[0][1]); G.append(np.linalg.lstsq(design(t[m]), g[m], rcond=None)[0][1])
    R, G = np.array(R) - np.median(R), np.array(G) - np.median(G)
    lat0, lon0 = float(np.nanmean(d["lat"])), float(np.nanmean(d["lon"]))
    e = (d["lon"] - lon0) * 111.32 * np.cos(np.radians(lat0)); n = (d["lat"] - lat0) * 110.57; r = d["rate_mm_yr"]
    fig = plt.figure(figsize=(15, 8.6), facecolor="#fcfcfb")
    fig.suptitle("Houston: our own processing fails, mostly at one GPS station (NETP). No stitched ground here to test the fix",
                 fontsize=14, color=INK, x=0.02, ha="left", y=0.975)
    ax = fig.add_axes([0.03, 0.12, 0.25, 0.76]); ok = np.isfinite(r)
    sc = ax.scatter(e[ok], n[ok], c=r[ok] - np.nanmedian(r), s=0.4, cmap=cmap, vmin=-8, vmax=8, rasterized=True)
    for i, s in enumerate(st):
        sx = (d["station_lon"][i] - lon0) * 111.32 * np.cos(np.radians(lat0)); sy = (d["station_lat"][i] - lat0) * 110.57
        ax.plot(sx, sy, "^", ms=9, mfc=ORANGE if s == "NETP" else "white", mec=INK, mew=1.4)
        ax.text(sx + 0.7, sy + 0.4, s, fontsize=8.5, color=INK, weight="bold")
    ax.set_aspect("equal"); ax.set_facecolor("#bdbcb7"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("Ground movement it measured, mm/yr", loc="left", fontsize=10.5, color=INK)
    cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.04, pad=0.04); cb.set_label("blue = away from satellite (sinking), red = toward", fontsize=8.5)
    ax = fig.add_axes([0.36, 0.14, 0.27, 0.70]); lim = 9
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=1, ls="--"); ax.fill_between([-lim, lim], [-lim - 2.5, lim - 2.5], [-lim + 2.5, lim + 2.5], color=GRID_C, alpha=0.6, lw=0)
    for i, s in enumerate(st):
        ax.scatter(G[i], R[i], s=70, color=ORANGE if s == "NETP" else BLUE, edgecolor="white", linewidth=1.5, zorder=3)
        ax.text(G[i] + 0.35, R[i] + 0.3, s, fontsize=8.5, color=INK)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel("GPS says, mm/yr (relative to the 8-station middle)"); ax.set_ylabel("satellite says, mm/yr (same)")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title("Each station: satellite against GPS\n(grey band = within 2.5 mm/yr)", loc="left", fontsize=10.5, color=INK)
    ax = fig.add_axes([0.67, 0.30, 0.31, 0.58]); ax.axis("off")
    rows = [("Check", "Houston"), ("Station pairs agreeing", "17 of 28  FAIL"), ("Pair rate error", "5.6 mm/yr  caveat"),
            ("Noise benchmark", "9.86 mm/yr  FAIL"), ("Bias", "-0.97 mm/yr  PASS"), ("Error bars hold the truth", "6 of 8  FAIL"),
            ("Our two-station GPS check", "1.15 vs 2.75  PASS"), ("Stitched ground", "901 points, none at a station")]
    for i, row in enumerate(rows):
        y = 1 - i * 0.115
        for j, (txt, x) in enumerate(zip(row, (0.0, 0.55))):
            col = INK if i == 0 or j == 0 else (ORANGE if "FAIL" in txt else (INK2 if "caveat" in txt or "none" in txt else BLUE))
            ax.text(x, y, txt, fontsize=10.5, color=col, weight="bold" if i == 0 or "PASS" in txt or "FAIL" in txt else "normal", va="top", transform=ax.transAxes)
        ax.plot([0, 1], [y - 0.08, y - 0.08], color=GRID_C, lw=0.8, transform=ax.transAxes)
    fig.text(0.67, 0.25, "Where the satellite and GPS disagree: at NETP the GPS says the\n"
             "ground sinks about 6 mm/yr LESS than at the other stations; the\n"
             "satellite says the area around NETP sinks a little MORE. Next: check\n"
             "how NETP's antenna is mounted, and its record, before blaming the radar.", fontsize=9.5, color=INK, va="top")
    fig.text(0.02, 0.01, "Method 2 = insar_pipeline's own processing (MiaplPy, snaphu, MintPy), Sentinel-1 descending track 143, 132 dates, 8 public NGL GPS stations, "
             "box from public facts only. Rates relative to the station median because the radar is not tied to GPS (the shared offset cancels in pairs).",
             fontsize=7.8, color=INK2)
    fig.savefig(out, dpi=150); print(out)


if __name__ == "__main__":
    import sys; main(sys.argv[1])
