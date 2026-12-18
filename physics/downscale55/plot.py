"""Protocol 55D charts. Usage: python physics/downscale55/plot.py <out_dir>"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

OUT = Path(sys.argv[1])
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)
BOXN = {"ne": "Northeast coast\n(PHL-Camden-NYC)", "app": "PA ridges\n(central PA)", "co": "Colorado\nFront Range"}
VARN = {"T": "Air temperature (2 m)", "Td": "Dew point (2 m)", "WS": "Wind speed (10 m)", "R": "Rain, 1 h (all hours)",
        "R_wet": "Rain, 1 h (raining hours)"}
METH = [("P1", "Physics only\n(lapse rate / roughness)", "#9aa5b1"),
        ("L1", "Linear fit on the map", "#7fb3d5"),
        ("G1", "Learned decoder\n(same places, new days)", "#1f5f99"),
        ("G1_tiles", "Learned decoder\n(unseen places)", "#e08a2e"),
        ("G1_transfer", "Learned decoder\n(trained in other regions)", "#c0392b"),
        ("O1", "Ceiling: fixed map pattern\n(cheats: uses test days)", "#2e8b57")]
FOOT = ("Perfect-model test. Truth = HRRR 3 km analysis (NOAA; Univ. of Utah Zarr), 45 days of 2025 at 00/06/12/18 UTC "
        "(rain: 00Z forecast hours 1-24); scored on the 23 test days, trained on the other 22. Coarse input = 27 km block "
        "means (ERA5 scale).\nModelled, not observed. Bars: 90 % range from resampling whole days. gridzip-lab Protocol 55D, "
        "18 Dec 2026.")


def fig1():
    r = pd.read_csv(OUT / "recovered.csv")
    vars_ = ["T", "Td", "WS", "R", "R_wet"]
    fig, axes = plt.subplots(1, len(vars_), figsize=(19, 6.2), sharey=True)
    for ax, v in zip(axes, vars_):
        d = r[r["var"] == v]
        meths = [m for m in METH if m[0] in set(d.method)]
        w = 0.8 / len(meths)
        for k, (m, lab, col) in enumerate(meths):
            for b, bx in enumerate(BOXN):
                row = d[(d.method == m) & (d.box == bx)]
                if row.empty:
                    continue
                y = 100 * row.recovered.iloc[0]
                lo, hi = 100 * row.lo90.iloc[0], 100 * row.hi90.iloc[0]
                x = b + (k - (len(meths) - 1) / 2) * w
                ax.bar(x, y, w * 0.95, color=col, label=lab if (b == 0 and v == "T") or (v == "R_wet" and b == 0 and m == "G1") and False else None)
                ax.errorbar(x, y, [[y - lo], [hi - y]], color="k", lw=0.8, capsize=1.5)
                if y < -20:
                    ax.text(x, -18.5, f"{y:.0f}", ha="center", fontsize=7, color="w")
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xticks(range(3))
        ax.set_xticklabels([BOXN[b] for b in BOXN], fontsize=8.5)
        ax.set_title(VARN[v], fontsize=11)
        ax.grid(axis="y", alpha=0.3)
        ax.set_ylim(-20, 100)
    axes[0].set_ylabel("Share of the lost fine detail put back (%)\n1 - error² / error² of plain smoothing", fontsize=10)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in METH]
    fig.legend(handles, [l for _, l, _ in METH], loc="upper center", ncol=6, fontsize=9, frameon=False)
    fig.text(0.01, 0.005, FOOT, fontsize=7.5, color="#444")
    fig.tight_layout(rect=(0, 0.07, 1, 0.9))
    fig.savefig(FIG / "01-recovered.png", dpi=110)


def fig2():
    b = pd.read_csv(OUT / "bits.csv")
    fig, axes = plt.subplots(1, 4, figsize=(17, 5), sharey=False)
    for ax, v in zip(axes, ["T", "Td", "WS", "R"]):
        d = b[b["var"] == v]
        for k, bx in enumerate(BOXN):
            row = d[d.box == bx].set_index("method")
            b0 = row.bits_b0.iloc[0]
            vals = [b0, row.loc["P1", "bits"], row.loc["G1", "bits"], row.loc["O1", "bits"]]
            cols = ["#cccccc", "#9aa5b1", "#1f5f99", "#2e8b57"]
            for j, (val, c) in enumerate(zip(vals, cols)):
                ax.bar(k + (j - 1.5) * 0.2, val, 0.19, color=c)
            ax.text(k, b0 + 0.08, f"map costs\n{row.map_bits_per_px_hour_1yr.iloc[0]:.4f}", ha="center", fontsize=7)
        ax.set_xticks(range(3))
        ax.set_xticklabels([BOXN[x] for x in BOXN], fontsize=8)
        ax.set_title(VARN[v] + f"\nstep {0.1} " + {"T": "K", "Td": "K", "WS": "m/s", "R": "mm"}[v], fontsize=10)
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("Bits per 3 km pixel per hour to send\nthe fine detail, given the 27 km field")
    labs = ["no map (plain smoothing)", "physics only", "learned decoder", "ceiling (fixed map pattern)"]
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in ["#cccccc", "#9aa5b1", "#1f5f99", "#2e8b57"]], labs,
               loc="upper center", ncol=4, frameon=False, fontsize=9)
    fig.text(0.01, 0.005, "Compressor reading: Gaussian code length (gridzip-lab codelen bins). 'map costs' = lzma size "
             "of the fine map (height, land/water, roughness, vegetation) spread over one year of hourly fields, bits "
             "per pixel per hour.\nModelled (HRRR perfect-model test), test days. gridzip-lab Protocol 55D.",
             fontsize=7.5, color="#444")
    fig.tight_layout(rect=(0, 0.06, 1, 0.92))
    fig.savefig(FIG / "02-bits.png", dpi=110)


def fig3(box="co", v="T", t=None):
    z = np.load(OUT / f"pred_{box}_{v}.npz")
    fine, b0, g1 = (z[k].astype(np.float32) for k in ("fine", "b0", "G1"))
    if t is None:  # the test hour with the most sub-grid detail
        t = int(np.argmax(np.nanvar(fine - b0, axis=(1, 2))))
    sub = (lambda a: a - 273.15) if v in ("T", "Td") else (lambda a: a)
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.6))
    lo, hi = np.nanpercentile(sub(fine[t]), [1, 99])
    for ax, (a, name) in zip(axes[:3], [(fine[t], "Truth: HRRR 3 km"), (b0[t], "Input: 27 km, smoothed"),
                                        (g1[t], "Rebuilt: 27 km + fine map")]):
        im = ax.imshow(sub(a), cmap="RdYlBu_r", vmin=lo, vmax=hi, origin="lower")
        ax.set_title(name)
        ax.set_xticks([]); ax.set_yticks([])
    plt.colorbar(im, ax=axes[:3], fraction=0.015, label="°C" if v in ("T", "Td") else "m/s")
    e = g1[t] - fine[t]
    m = np.nanpercentile(np.abs(fine[t] - b0[t]), 99)
    im2 = axes[3].imshow(e, cmap="PuOr", vmin=-m, vmax=m, origin="lower")
    axes[3].set_title(f"Still missing (rebuilt minus truth)\nRMS {np.sqrt(np.nanmean(e**2)):.2f} vs smoothed "
                      f"{np.sqrt(np.nanmean((b0[t]-fine[t])**2)):.2f}")
    axes[3].set_xticks([]); axes[3].set_yticks([])
    plt.colorbar(im2, ax=axes[3], fraction=0.046, label="K" if v in ("T", "Td") else "m/s")
    when = f"test hour {t}"
    if len(sys.argv) > 2:  # cache dir given: name the hour
        h = np.load(Path(sys.argv[2]) / "hrrr" / f"{box}.npz")
        tt = pd.to_datetime(h["rain_times" if v == "R" else "times"], utc=True)
        day = (tt - pd.Timedelta("1h")) if v == "R" else tt
        when = tt[~(day.dayofyear % 16 == 0)][t].strftime("%d %b %Y %H UTC")
    fig.suptitle(f"{VARN[v]}, {BOXN[box].replace(chr(10), ' ')}, {when}, modelled")
    fig.text(0.01, 0.01, "HRRR analysis (NOAA), 2025 test day. Learned decoder never saw this day. gridzip-lab "
             "Protocol 55D.", fontsize=8, color="#444")
    fig.savefig(FIG / f"03-map-{box}-{v}.png", dpi=110, bbox_inches="tight")


def fig4():
    p = OUT / "stations_zone.csv"
    if not p.exists():
        return
    z = pd.read_csv(p)
    srcs = ["ERA5 bilinear (31 km)", "ERA5 27 km blocks, bilinear", "ERA5 + physics", "ERA5 + learned",
            "blurred HRRR + learned", "HRRR raw (3 km)"]
    cols = ["#cccccc", "#a9a9a9", "#9aa5b1", "#1f5f99", "#7fb3d5", "#222222"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    for ax, v in zip(axes, ["T", "Td", "WS"]):
        d = z[z["var"] == v].set_index("box")
        for k, bx in enumerate(BOXN):
            if bx not in d.index:
                continue
            for j, (s, c) in enumerate(zip(srcs, cols)):
                ax.bar(k + (j - 2.5) * 0.13, d.loc[bx, s], 0.12, color=c)
        ax.set_xticks(range(3))
        ax.set_xticklabels([BOXN[x] for x in BOXN], fontsize=8)
        ax.set_title(VARN[v] + " at airports", fontsize=10)
        ax.set_ylabel("Mean hourly error, " + ("K" if v != "WS" else "m/s"))
        ax.grid(axis="y", alpha=0.3)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in cols], srcs, loc="upper center", ncol=6, frameon=False,
               fontsize=9)
    fig.text(0.01, 0.005, "Observed: NOAA ISD/ASOS hourly reports (FM-15), 23 test days of 2025 at 00/06/12/18 UTC, "
             "DEV only (wind pin A TEST stations left out). ERA5: Contains modified Copernicus Climate Change Service "
             "information (NSF NCAR copy).\nHRRR assimilates these stations, so raw HRRR is a hard bar. gridzip-lab "
             "Protocol 55D.", fontsize=7.5, color="#444")
    fig.tight_layout(rect=(0, 0.07, 1, 0.92))
    fig.savefig(FIG / "04-stations.png", dpi=110)


if __name__ == "__main__":
    fig1(); fig2()
    for bx, v in (("co", "T"), ("ne", "WS"), ("app", "T"), ("ne", "R")):
        fig3(bx, v)
    fig4()


def fig5():
    """Error budget at airports: what the map can fix vs what only better weather data or stations can fix."""
    p = OUT / "stations_zone.csv"
    if not p.exists():
        return
    z = pd.read_csv(p).set_index(["var", "box"])
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    parts = [("floor", "Left even with HRRR 3 km\n(sensor, siting, HRRR's own error)", "#444444"),
             ("left", "Fine detail the map did NOT put back", "#e08a2e"),
             ("fixed", "Fine detail the map put back\n(learned decoder)", "#1f5f99"),
             ("weather", "ERA5's weather itself is off\n(map can't fix; stations/HRRR can)", "#c0392b")]
    for ax, v in zip(axes, ["T", "Td", "WS"]):
        for k, bx in enumerate(BOXN):
            r = z.loc[(v, bx)]
            vals = dict(floor=r["HRRR raw (3 km)"],
                        left=max(r["blurred HRRR + learned"] - r["HRRR raw (3 km)"], 0),
                        fixed=max(r["blurred HRRR, bilinear"] - r["blurred HRRR + learned"], 0),
                        weather=max(r["ERA5 27 km blocks, bilinear"] - r["blurred HRRR, bilinear"], 0))
            bottom = 0
            for key, lab, col in parts:
                ax.bar(k, vals[key], 0.6, bottom=bottom, color=col)
                if vals[key] > 0.08:
                    ax.text(k, bottom + vals[key] / 2, f"{vals[key]:.2f}", ha="center", va="center", color="w",
                            fontsize=8)
                bottom += vals[key]
        ax.set_xticks(range(3))
        ax.set_xticklabels([BOXN[x] for x in BOXN], fontsize=8)
        ax.set_title(VARN[v] + " at airports: where the error comes from", fontsize=10)
        ax.set_ylabel("Mean hourly error, " + ("K" if v != "WS" else "m/s"))
        ax.grid(axis="y", alpha=0.3)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in parts][::-1], [l for _, l, _ in parts][::-1],
               loc="upper center", ncol=4, frameon=False, fontsize=9)
    fig.text(0.01, 0.005, "Stack top = ERA5 at 27 km, smoothed. Differences of mean errors at the same airports, so the "
             "split is approximate (errors don't add exactly). Observed: NOAA ISD/ASOS, 23 test days of 2025, DEV.\n"
             "ERA5: Contains modified Copernicus Climate Change Service information. HRRR: NOAA. gridzip-lab Protocol 55D.",
             fontsize=7.5, color="#444")
    fig.tight_layout(rect=(0, 0.07, 1, 0.9))
    fig.savefig(FIG / "05-error-budget.png", dpi=110)


if __name__ == "__main__":
    fig5()
