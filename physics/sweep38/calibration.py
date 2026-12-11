"""Loop cycle 3: the record of gain forecasts against what fixes really bought.
python -m physics.sweep38.calibration -> results/physics/sweep38/calibration.json
Retro pairs are computed from the table as it stood BEFORE the fix (they were not written down in advance, and say
so). Forward forecasts are written here before the result exists and scored later by adding `measured`."""
import json, pathlib, subprocess
import numpy as np
from physlib import causal as C

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38"
def wget(p): return json.loads(subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"origin/claude/project-thread-fnbdyl:docs/validation/wind_c2/{p}"], capture_output=True, text=True, check=True).stdout)
def pick(f): return dict(forecast=f["gain"], lo=f["lo"], hi=f["hi"])


if __name__ == "__main__":
    E = json.loads((OUT / "experiments.json").read_text()); S = json.loads((OUT / "experiments_sites.json").read_text()) if (OUT / "experiments_sites.json").exists() else {}
    P = []
    # wind, T21 at 8 cells/H, same 105 points, seeds averaged
    av = lambda ps: np.mean([wget(p)["residual"] for p in ps], 0); ctx = wget("t6/w0/score.json")["ctx"]; X = {k: np.asarray(v, float) for k, v in ctx.items()}
    y0, y3, y8 = av(["t6/w0/score.json", "t6/seed1_w0/score.json"]), av(["t6/w3/score.json", "t6/seed1_w3/score.json"]), av(["t8/blocks_s1.303_seed0/score.json", "t8/blocks_s1.303_seed1/score.json"])
    P.append(dict(id="wind slip walls", model="Wind", unit="ln", kind="retro", what="slip walls (aimed at the near-wall miss)", term="near_wall", before=C._typ(y0), measured=C._typ(y0) - C._typ(y3),
                  **pick(C.gain_forecast(y0, X["near_wall"], None, n_boot=1000, seed=38))))
    P.append(dict(id="wind inflow turbulence", model="Wind", unit="ln", kind="retro", what="inflow turbulence fix (aimed at the lee side)", term="lee_wall (bent)", before=C._typ(y3), measured=C._typ(y3) - C._typ(y8),
                  **pick(C.gain_forecast(y3, X["lee_wall"], None, n_boot=1000, seed=38, bins=5))))
    # river
    r = E["retro_G1"]; P.append(dict(id="river bed carve G1", model="Flood", unit="m", kind="retro", what="bed carve G1 (4 gauges)", term="bed_deficit (capped)", before=r["measured_before"], measured=r["measured_gain"], **pick(r["capped"])))
    g = E["G3_to_G13"]; from physics.sweep38.run import _git
    S0 = {q["id"]: q for q in json.loads(_git("origin/claude/project-thread-luostt", "benchmarks/cycles/c2/triage/c2-sites.json"))}
    eb, ea = np.array(g["before"]), np.array(g["after"]); d = np.array([S0[i]["deficit"] for i in g["sites"]])
    P.append(dict(id="river carve on top of G3 (G13)", model="Flood", unit="m", kind="retro", what="bed carve on top of the roughness fix (8 gauges)", term="bed_deficit (capped)", before=C._typ(eb), measured=C._typ(eb) - C._typ(ea),
                  **pick(C.gain_forecast(eb, d, np.arange(len(eb)), cap=1.0, n_boot=1000, seed=38))))
    # forward, on record before the result
    f = E["forecast_G36"]; P.append(dict(id="river survey carve G36, K 1", model="Flood", unit="m", kind="forward", made="2026-12-10", what="surveyed-bed carve, full (4 gauges)", term="surveyed deficit (cap 1.0)", before=f["before"], measured=0.607 - 0.44, scored="2026-12-10", note="first scored at 0.194; NY rescored on always-wet cells (-0.51 -> about -0.66 m) puts the 4-site median at about 0.44", **pick(f["capped"])))
    b = f["best_cap"]; P.append(dict(id="river survey carve G36, K 0.4", model="Flood", unit="m", kind="forward", made="2026-12-10", what="surveyed-bed carve, partial K 0.4", term="surveyed deficit (cap 0.4)", before=f["before"], measured=0.477 - 0.381, scored="2026-12-10", forecast=b["gain"], lo=b["lo"], hi=b["hi"],
                  note="scored on 3 sites (MN, NH, PA: median 0.477 -> 0.381); NY had no valid score (run not steady on its 1.8 % slope). The forecast leaned on NY landing near zero"))
    P.append(dict(id="wind lee fix T9", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="lee-side fix T9 (best case)", term="lee_wall (bent)", before=C._typ(y8), measured=None,
                  **pick(C.gain_forecast(y8, X["lee_wall"], None, n_boot=1000, seed=38, bins=5))))
    P.append(dict(id="wind side-wall switch", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="side-wall switch, not built yet (best case)", term="side_wall (bent)", before=C._typ(y8), measured=None,
                  **pick(C.gain_forecast(y8, X["side_wall"], None, n_boot=1000, seed=38, bins=5))))
    # scored 10 Dec 12:44 PM ET from the wind thread's T9 tables (seed 0; before = t8 seed 0, 0.309): the forecast was written at 12:25 PM ET
    t9 = next(q for q in P if q["id"] == "wind lee fix T9"); s0 = C._typ(wget("t8/blocks_s1.303_seed0/score.json")["residual"])
    t9.update(id="wind lee fix T9, Cs 0.076", what="lee-side fix T9, Cs 0.076", measured=s0 - C._typ(wget("t9/cs0.076/score.json")["residual"]), scored="2026-12-10")
    P.insert(P.index(t9) + 1, dict(t9, id="wind lee fix T9, Cs 0.05", what="lee-side fix T9, Cs 0.05 (tuner's pick)", measured=s0 - C._typ(wget("t9/cs0.05/score.json")["residual"])))
    sw = next(q for q in P if q["id"] == "wind side-wall switch")           # scored 10 Dec 2:25 PM ET: T10 (Spalding B tuned 3.2 to 8.0), best B 8.0, seed 0
    sw.update(what="wall-side fix T10 (wall-law constant tuned)", measured=s0 - C._typ(wget("t10/B8.0/score.json")["residual"]), scored="2026-12-10")
    W = json.loads((OUT / "wind_t11_open.json").read_text()); cc = W["class_ceilings"]; ko = next(k for k in cc if k.startswith("remove open")); ks = next(k for k in cc if k.startswith("remove side"))
    P.append(dict(id="wind open-point fix T11", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="open-point fix T11 (best case)", term="open class mean", before=s0, measured=None, forecast=cc[ko][0], lo=cc[ko][1], hi=cc[ko][2]))
    P.append(dict(id="wind wall-side level fix", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="wall-side points 26 % too fast: level fix (best case, not built)", term="side class mean", before=s0, measured=None, forecast=cc[ks][0], lo=cc[ks][1], hi=cc[ks][2]))
    y9 = np.asarray(wget("t9/cs0.076/score.json")["residual"], float)
    P.append(dict(id="wind side-wall switch on Cs 0.076", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="side-wall switch on the Cs 0.076 run (best case)", term="side_wall (bent)", before=C._typ(y9), measured=None,
                  **pick(C.gain_forecast(y9, X["side_wall"], None, n_boot=1000, seed=38, bins=5))))
    # street ponding probe RS (roofs drain to the sewer), forecast written 10 Dec ~1:00 PM ET before the 7 runs. Physical-limit forecast,
    # nothing fitted: taking the roof share of the rain off the street lowers the model's ponded depth by at most that share
    # (depth ~ volume^1) and by about half of it if pools widen as they fill (depth ~ volume^0.5). Judged on the 7 rows with never_wet = 0.
    import csv, io
    rows = [r for r in csv.DictReader(io.StringIO(subprocess.run(["git", "-C", str(OUT.parents[2]), "show", "origin/claude/project-thread-0nuguk:physics/pluvial_round2/rows.csv"], capture_output=True, text=True, check=True).stdout)) if r["never_wet"] == "0"]
    m, o, rs = (np.array([float(r[k]) for r in rows]) for k in ("model_in", "sensor_in", "roof_share_pct")); med = lambda v: float(np.median(np.abs(v))); rng = np.random.default_rng(38)
    def rsf(expo):
        new = m * (1 - rs / 100) ** expo - o; g = med(m - o) - med(new); bs = []
        for _ in range(4000):
            i = rng.integers(0, len(m), len(m)); bs.append(med((m - o)[i]) - med(new[i]))
        return dict(forecast=g, lo=float(np.quantile(bs, 0.1)), hi=float(np.quantile(bs, 0.9)), p_bar=float((np.array(bs) >= 1.0).mean()), mean_abs_gain=float(np.mean(np.abs(m - o)) - np.mean(np.abs(new))))
    a, b = rsf(1.0), rsf(0.5); print("pluvial RS: full", a, "half", b)
    P.append(dict(id="street ponding roofs to sewer (RS)", model="Flood", unit="in", kind="forward", made="2026-12-10", what="street ponding: roofs drain to the sewer", term="roof_share_pct (physical limit)", before=med(m - o), measured=3.90 - 4.13, scored="2026-12-10",
                  forecast=a["forecast"], lo=min(a["lo"], b["lo"]), hi=max(a["hi"], b["hi"]), p_bar=a["p_bar"], half_power=b, full=a, bar=1.0))
    # RS scored 10 Dec 6:23 PM ET by the street ponding thread (probe3-rows.csv, b831b24): median |miss| 3.90 -> 4.13 in (no drop, as forecast),
    # mean 5.49 -> 5.10, bias +4.57 -> +2.95; surcharge fell everywhere, backflow 0. Dropped as a fix, kept as the New York setup.
    # street ponding probe CB (RS baseline rebuilt with New York's real catch basins; rule FloodSim benchmarks/pluvial/FASTLOOP.md A6.1), forecast
    # written 10 Dec 6:50 PM ET before any CB run. Hand-built from the thread's per-sensor heights (FINDINGS-38C "Loop cycle 7"): sensor depth =
    # pool level - sensor ground above the low point; a lower basin lowers the pool by up to the height change only where the grate, not the pipe,
    # is the limit. Sites: Linden, W 125th, Wallabout, Bell, Utica. Cut to Linden, Utica, Bell by the thread at 6:43 PM ET (before any run); median over those 3 is the same 6.2 -> 5.5.
    P.append(dict(id="street ponding real catch basins (CB)", model="Flood", unit="in", kind="forward", made="2026-12-10", what="street ponding: real catch basin map (3 sensors)", term="grate height above the dip's low point",
                  before=6.18, measured=None, forecast=0.1, lo=-0.5, hi=1.2, bar=1.0, p_pass=0.10,
                  note="RESTATED 10 Dec 7:10 PM ET before any run, after the thread corrected its inputs (basin only 2.0 in lower at Linden on the solver grid, grates up 8 to 20 %, not 1.8x). First version: gain 0.7 (0..2.2), 35 % pass, Linden 11.5 -> 5. Now per site: Linden 11.5 -> 9.5 (6..11.5), Utica 11.2 -> 10.5 (9..11.5), Bell 6.9 -> 5.0 (2.5..6.9, worse)"))
    # fire AG1 green-farmland switch (FireSim FL9) on Almeda, forecast written 10 Dec 8:50 PM ET before its 4-seed runs, from the fire thread's
    # numbers only (no table yet): 31 km2 of green farmland under the 20 % curing cutoff, escaped seeds burn 566-700 km2 against ~13 km2 real,
    # over-burn mostly forest 272 + grass 162 km2 in the hills. Direct removal <= 31 km2 (5 %); shadowing behind fields adds some. Low confidence.
    P.append(dict(id="fire green farmland switch (AG1), Almeda", model="Fire", unit="% of burned area", kind="forward", made="2026-12-10", what="fire: green farmland does not carry fire (Almeda, escaped seeds)", term="green farmland area (physical limit + shadow)",
                  before=100.0, measured=None, forecast=8.0, lo=3.0, hi=25.0, note="burned area of escaped seeds falls 8 % (3..25); still more than 30x the real fire; under 5 % chance it changes Almeda's verdict"))
    # fire shape (length-to-breadth) arms on Almeda, forecast written 10 Dec 9:00 PM ET before sandbox LB-S1 or any run. From FireSim 7448443
    # results/fl8_almeda_runaway/BANDS.md (628 km2 over-burn, mean of 4 seeds; corridor frame flank 325, head 277). Pure ellipse geometry: width
    # scales as 1 / LB, so the hard bound is -50 % for arm b (LB 4 -> 8) and -31 % for arm c (LB 4 -> ~5.8 at 9-12 m/s). I take about 60 % of the
    # bound because over 72 h the wind turns flanks into heads and embers restart the fan.
    P.append(dict(id="fire shape arm b (Anderson, U as mph), Almeda", model="Fire", unit="% of over-burned area", kind="forward", made="2026-12-10", what="fire: narrower ellipse, arm b (Almeda over-burn)", term="1 / LB (geometry bound x 0.6)",
                  before=100.0, measured=None, forecast=30.0, lo=12.0, hi=48.0, p_pass=0.25, note="flank 325 -> 210 km2 (-35 %, range -15..-50), head -25 %; area ratio about 48x -> 34x; pass chance 25 % if the x1.25 area clause covers controls only, 10 % if it covers Almeda. NOT SCORED: sandbox LB-S1 failed every arm (FireSim 4482770, far-burn ratio 0.81 = -19 %, a proxy inside the range), so the arm never ran on Almeda"))
    P.append(dict(id="fire shape arm c (FBP grass), Almeda", model="Fire", unit="% of over-burned area", kind="forward", made="2026-12-10", what="fire: narrower ellipse, arm c (Almeda over-burn)", term="1 / LB (geometry bound x 0.6)",
                  before=100.0, measured=None, forecast=16.0, lo=5.0, hi=30.0, p_pass=0.15, note="flank -20 % (range -8..-31). NOT SCORED: sandbox LB-S1 failed (far-burn ratio 0.85 = -15 %, a proxy inside the range); never ran on Almeda"))
    # fire ember scatter sig_theta 0.2 -> 0.1 rad (FireSim embers.py), forecast written 10 Dec 9:05 PM ET before any run. Fan half-angle today is
    # about 14 deg from the ellipse (LB 4) plus 11.5 deg of ember scatter, about 18 deg in quadrature; halving the scatter gives about 15 deg: width -17 %.
    # HRRR direction changes and house-to-house spread are untouched, so I take about 70 % of that.
    P.append(dict(id="fire ember scatter halved, Almeda at 17 h", model="Fire", unit="% of over-burned area", kind="forward", made="2026-12-10", what="fire: ember sideways scatter halved (Almeda over-burn at 17 h)", term="fan half-angle (ellipse + scatter in quadrature)",
                  before=100.0, measured=None, forecast=12.0, lo=3.0, hi=30.0, p_pass=0.08, note="298 -> 262 km2 at 17.25 h (FEDS 23); AUC 0.482 -> +0.01 (-0.02..+0.05); ET area -5 % (-15..+3), i.e. slightly worse where the model already under-spreads"))
    # wind street cross-profile (T12 table, physics/sweep38/wind_t12.py), written 11 Dec 1:55 AM ET, no fix built. Ceiling 0.084 = every x-station
    # given the measured cross-street profile at the model's own street flux (touches the 70 street points at y 0.06-0.14 only). A real switch
    # (more sideways mixing in the street, or the leading-corner separation) will get a fraction of it.
    P.append(dict(id="wind street cross-profile fix (T12)", model="Wind", unit="ln", kind="forward", made="2026-12-11", what="wind: sideways distribution of speed across the street (T12 grid)", term="rel_pred (model speed over its own street mean)",
                  before=0.185, measured=None, forecast=0.03, lo=0.0, hi=0.084, note="ceiling 0.084 all-point median |ln|; entry twin-jet rows alone 0.026; lateral tilt alone 0.006"))
    # CB at Linden scored 11 Dec 6:08 AM ET (FloodSim 4ec22d3 FASTLOOP A6.4; the only valid run of the three, so the 3-site median above stays
    # unscored): sensor depth RS 11.5 -> CB 5.0 in. Restated forecast 9.5 (6..11.5): MISS. The first version (5, range 0..9) was right; the
    # restatement over-weighted the corrected basin height and ignored the pipe and outfall changes in the same build.
    P.append(dict(id="street ponding real catch basins (CB), Linden depth fall", model="Flood", unit="in", kind="forward", made="2026-12-10", scored="2026-12-11", what="street ponding: real catch basins at Linden (depth fall at the sensor)", term="grate height + basin count (restated)",
                  before=11.5, measured=6.5, forecast=2.0, lo=0.0, hi=5.5, note="one real outfall 124 m away carried nearly all the dip's water with no bay level applied, so the thread calls the result unsettled"))
    # the two split runs at Linden, written 11 Dec 6:20 AM ET before either is built. From the thread's books: RS = one assumed grate, full (1,582 m3),
    # pipe never within 4.5 ft of full; CB = seven basins share the dip, real outfall O87 carried 2,535 m3 freely. Sensor depth, in (sensor read 0).
    P.append(dict(id="street ponding split 1: real basins on assumed pipes, Linden", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: real basins, assumed pipes and outfalls (Linden depth fall vs RS)", term="grate limit lifted, pipe room unchanged",
                  before=11.5, measured=11.5 - 5.2, scored="2026-12-11", forecast=5.0, lo=1.5, hi=7.5, note="came in 5.2 in. sensor depth 6.5 in (4..10): most of the CB fall stays, because the assumed pipe had room and the single grate was the limit"))
    P.append(dict(id="street ponding split 2: CB with bay level on real outfalls, Linden", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: real basins and pipes, bay level on the outfalls (Linden depth fall vs RS)", term="outfall tailwater",
                  before=11.5, measured=11.5 - 5.0, scored="2026-12-11", forecast=6.2, lo=4.5, hi=7.0, note="came in 5.0 in; the outfall does nothing, basin positions carry 6.3 of the 6.5 in fall. RESTATED 11 Dec 6:50 AM ET before the run because the run itself changed: O87 discharges to a pond that peaked at 0.22 m, not to the bay, so the run is CB with the pond's own level at the outfall. Sensor depth 5.3 in (4.5..7). First version, for a bay-level run that will not happen: 7.5 in (5..11)"))
    # real basin positions at the other New York sensors (same storm, roofs-to-sewer baseline), written 11 Dec 7:50 AM ET before any run.
    # Rule taken from Linden: a site moves a lot when its grate is full and its pipe is not surcharged (intake-limited), little when the pipe
    # backs up. Per sensor, depth RS -> real basins (sensor): Gun Hill 5.1 -> 3.0 (1..4.8; 0), E 108th 2.5 -> 1.5 (0.3..2.5; 0),
    # 51st 4.0 -> 3.2 (2..4; 1.1), Utica 11.2 -> 10.5 (9..11.5; 5.0), Bell 6.9 -> 6.0 (4..7.2; 11.1, worse), Ocean 1.1 -> 0.5 (0..1.1; 4.5, worse).
    P.append(dict(id="street ponding real basins, Gun Hill depth fall", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: real basin positions at Gun Hill (depth fall at the sensor)", term="intake-limited site (grate full, pipe not surcharged)",
                  before=5.12, measured=None, forecast=2.1, lo=0.3, hi=4.1))
    P.append(dict(id="street ponding real basins, 7-sensor median", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: real basin positions at all 7 sensors (median miss)", term="intake-limited vs pipe-limited split",
                  before=4.13, measured=None, forecast=0.2, lo=-0.5, hi=1.2, bar=1.0, p_pass=0.15, note="with Linden at its scored 5.0 in; mean |miss| 5.1 -> about 3.7; bias +2.95 -> about +1; Bell and Ocean get worse"))
    # 11 Dec 9:50 AM ET, before the Ocean Pkwy August rerun: the ponding thread's low-point read A5.3 (deepest street cell within 15 m minus the
    # FloodNet height, 5.98 in at Ocean). October there: M 13.0 in -> score 7.0 (sensor 4.5). August rain is 72 % of October's, and the model's depth
    # barely moves between storms at 7 of 9 sensors, so M about 10.5 in (8.0..13.0) -> score 4.5 in (2.0..7.0): reads wet where the sensor read 0.
    # Chance M < 8.0 in (dry, right) about 15 %. So A5.3 lands at 6 of 10 on wet/dry and fails its 7-of-10 clause; its median miss about 3.2 in.
    P.append(dict(id="street ponding low-point read, Ocean August score fall", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: low-point read at Ocean Pkwy, August storm (fall of the score from October's 7.0 in)", term="ground-set depth, rain 72 % of October",
                  before=7.0, measured=None, forecast=2.5, lo=0.0, hi=5.0, bar=5.0, p_pass=0.15, note="pass = score under 2 in (dry); A5.3 then 7 of 10, else 6 of 10 and not official"))
    # 11 Dec 10:00 AM ET, before any run: Wallabout St, August storm, grate open area x0.5. Books from the ponding thread: 3 grates took 881 m3, peak
    # 154 L/s, none full; the same grates ran full at 554 L/s in October (base setup). Half capacity is about 277 L/s, still above the August peak, so
    # the pool barely grows: A4 depth 1.4 -> 1.8 in (1.4..3.5), sensor 9.6. Matching the sensor needs capacity under the August peak (about x0.25) or a
    # tailwater in the pipe. Zeros without a logged FloodNet event within 90 days are unconfirmed (their A5.4); Wallabout's readings are wet, so unaffected.
    P.append(dict(id="street ponding Wallabout grates x0.5, August", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: grate open area halved at Wallabout St, August storm (fall in the miss at the sensor)", term="inlet capacity vs peak supply",
                  before=8.2, measured=None, forecast=0.4, lo=0.0, hi=2.1, bar=1.0, p_pass=0.15, note="x0.5 leaves capacity above the August peak supply; x0.25 forecast 4 in (1..8)"))
    # 11 Dec 10:20 AM ET, before any run (ponding FASTLOOP A9), August storm, A4 depth in, B = synthetic drains as run (Ocean B not in yet, taken as 0.9):
    #   sensor      obs   B     A drains off        C city basin positions
    #   Linden      2.7  12.2  13.5 (12.2..16)      5.5 (4..8)
    #   Gun Hill    2.4   5.2   7.5 (5.5..10)       3.1 (1..4.9)
    #   E 108th     0     2.4   3.0 (2.4..4.5)      1.5 (0.3..2.4)
    #   51st        0     3.5   3.6 (3.5..4.5)      3.2 (2.5..3.6)
    #   Utica       0    10.4  16.5 (13..20)        9.8 (8..10.6)
    #   Bell        4.1   3.5   9.0 (6..13)         3.5 (2..5.5)
    #   Ocean       0     0.9   5.0 (2..9)          0.6 (0..1.5)
    #   Wallabout   9.6   1.4  10.0 (6..14)         1.2 (0.5..2.5)
    #   W 125th     0     3.2   4.5 (3.2..7)        3.0 (1.5..3.5)
    #   133rd      13.0   1.6   5.0 (2.5..9)        1.2 (0.5..3)
    # Wet/dry at 2 in, 10 sensors (5 observed wet): B hit rate 0.6, false alarm ratio 0.57, CSI 0.33; C hit rate 0.6 (0.4..0.6), false alarm ratio 0.5,
    # CSI 0.38 (0.25..0.5); A hit rate 1.0, false alarm ratio 0.5, CSI 0.5. Confirmed rows only (5 wet + 51st): B and C both CSI 0.5.
    # 1 m solver, B: Linden 12.2 -> 11.0 (8..14), Utica 10.4 -> 9.5 (7..12.5), E 108th 2.4 -> 2.0 (0.5..4); direction down with 60 % confidence only.
    P.append(dict(id="street ponding drains off, August, 10-sensor median depth rise", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: drains off against drains as run, August storm (rise in the median modelled depth)", term="how much the drains hold down",
                  before=3.35, measured=None, forecast=2.9, lo=1.5, hi=5.0))
    P.append(dict(id="street ponding city basin positions, August, 10-sensor median miss", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: city basin positions on synthetic pipes, August storm (fall in the median miss)", term="intake-limited vs pipe-limited split",
                  before=3.35, measured=None, forecast=0.45, lo=-0.3, hi=1.5, bar=1.0, p_pass=0.2))
    P.append(dict(id="street ponding 1 m solver, Linden August depth fall", model="Flood", unit="in", kind="forward", made="2026-12-11", what="street ponding: 1 m solver instead of 2 m at Linden, August storm (fall in modelled depth at the sensor)", term="kerb and gutter kept at 1 m",
                  before=12.2, measured=None, forecast=1.2, lo=-1.8, hi=4.2, note="low confidence; no paired grid run to lean on"))
    # 11 Dec 3:15 PM ET, before any run: river, constant carve of 0.9 m along the lidar-snapped stem +-600 m, against G3 (signed m, 8 fast-loop sites with
    # a G3 number). Stage response from P9 (surveyed carve): MN -0.58, NH -0.61, PA -0.76 m per m of carve -> 0.62 (0.45..0.80), so every site drops
    # 0.56 m (0.40..0.72): AL -0.12 -> -0.68, MN +0.48 -> -0.08, WV +0.61 -> +0.05, PA -0.04 -> -0.60, NY +1.12 -> +0.56 (unstable site, -0.7..+0.8),
    # NH +0.74 -> +0.18, TN +0.54 -> -0.02, CA -0.46 -> -1.02. Median |error| 0.51 -> 0.37; 3 of 8 get worse (AL, PA, CA) by about the full 0.56 m;
    # CO and SD (lidar at or below the surveyed bed) would too if they are in the set.
    P.append(dict(id="river constant carve 0.9 m, 8-site median", model="Flood", unit="m", kind="forward", made="2026-12-11", what="river: constant 0.9 m carve along the lidar-snapped stem (fall in the median error, 8 fast-loop sites, against G3)", term="median measured bed deficit as a default",
                  before=0.5075, measured=None, forecast=0.14, lo=-0.05, hi=0.30, note="mean |error| 0.51 -> about 0.40; three sites worsen by about 0.56 m each"))
    P.append(dict(id="river constant carve 0.9 m, California error growth", model="Flood", unit="m", kind="forward", made="2026-12-11", what="river: constant 0.9 m carve, growth of the error at the California gauge (already too low)", term="worst-site cost of a constant default",
                  before=0.464, measured=None, forecast=-0.56, lo=-0.72, hi=-0.40, note="negative = the error grows; new error about -1.02 m"))
    # heat cycle 3 (cold nights), forecasts written 10 Dec ~1:10 PM ET from physics/sweep38/heat_p43.py (city-hour RMSE basis, all hours pooled, K).
    # Ceilings: a fix that removes the whole night mean buys 0.077; one that zeroes only stable-shallow-clear nights 0.047. Point forecast = ceiling x 0.55
    # (the median share of their ceiling that the four scored clean fixes delivered).
    H = json.loads((OUT / "heat_p43.json").read_text()); w = H["what_if"]; hb = H["pooled_rmse_all_hours"]
    for nm, what in (("heat c3a blending height", "heat nights: background at blending height (c3a)"), ("heat c3c station node", "night fix: stability-aware station node (c3c)")):
        P.append(dict(id=nm, model="Heat", unit="K", kind="forward", made="2026-12-10", what=what, term="night mean (ceiling)", before=hb, measured=None, forecast=0.55 * w["remove whole night mean"]["pooled_gain"], lo=0.0, hi=w["remove whole night mean"]["pooled_gain"], bar=0.05))
    P.append(dict(id="heat stable-night slab knob", model="Heat", unit="K", kind="forward", made="2026-12-10", what="heat nights: weaker slab pull on calm, clear, shallow nights (not built)", term="stable-shallow-clear class", before=hb, measured=None,
                  forecast=w["50 % of that"]["pooled_gain"], lo=w["25 % of that"]["pooled_gain"], hi=w["zero the stable-shallow-clear class"]["pooled_gain"], bar=0.05))
    # heat cycle 3 scored 10 Dec 3:15 PM ET, on the basis the forecasts were made on (city-hour pooled RMSE, recomputed from the heat
    # thread's p43_<label>_sensorhour tables): k050 1.1397, c3c 1.1472, c3f 1.0040. c3a was not run and the slab knob was never built: void.
    for q in P:
        if q["id"] == "heat c3c station node": q.update(measured=1.1397 - 1.1472, scored="2026-12-10")
        if q["id"] in ("heat c3a blending height", "heat stable-night slab knob"): q.update(kind="void", note="not run; table changed after c3f landed")
    P.append(dict(id="heat c3f canyon-top exchange, dark hours", model="Heat", unit="K", kind="forward", made="2026-12-10", scored="2026-12-10", what="night canyon-top exchange x0.4 (c3f)", term="night mean (ceiling)",
                  before=hb, measured=1.1397 - 1.0040, forecast=0.55 * w["remove whole night mean"]["pooled_gain"], lo=0.0, hi=w["remove whole night mean"]["pooled_gain"],
                  note="not a named forecast: the night-only ceiling written before the run, applied to a fix that also lifted the evening window"))
    GT = json.loads((OUT / "heat_gtop.json").read_text()); gf = GT["forecast"]      # written ~3:20 PM ET before the sweep; basis = heat thread's sensor-hour RMSE
    P.append(dict(id="heat GTOP_SCALE_NIGHT sweep", model="Heat", unit="K", kind="forward", made="2026-12-10", what="tuning the night canyon-top scale 0.2 to 0.7 (over c3f)", term="linear response between scale 1.0 and 0.4",
                  before=GT["rmse_c3f"], measured=None, forecast=gf["gain_vs_c3f"], lo=min(0.0, gf["lo"]), hi=gf["hi"], bar=0.05))
    # sweep scored 10 Dec 3:50 PM ET: the only point run below 0.4 (scale 0.25) came in at 1.749 (my response line said 1.733: wrong on the worse
    # side, night bias overshot to +0.18 K); the heat thread keeps 0.4, so the gain of tuning over c3f is 0. The gain range held; the line below 0.4 did not.
    P[-1].update(measured=0.0, scored="2026-12-10", note="range held (0.4 kept), but the predicted curve was wrong at 0.25: 1.733 forecast vs 1.749 measured")
    # heat cycle 3 held-out exam (Melbourne street sensors, halfpair vs night04), written ~3:55 PM ET before any Melbourne score: physics/sweep38/heat_exam.py
    HX = json.loads((OUT / "heat_exam.json").read_text())
    P.append(dict(id="heat cycle 3 exam, Melbourne", model="Heat", unit="K", kind="forward", made="2026-12-10", what="held-out exam: night canyon-top fix on Melbourne street sensors", term="DEV line: gain vs night bias, read at Sydney's night bias",
                  before=2.01 / 1.8, note="share-of-miss uses the Sydney exam level (2.01 F) until the Melbourne halfpair RMSE is known", measured=None, forecast=-HX["point"], lo=-HX["hi"], hi=-HX["lo"], bar=0.05, p_pass=HX["p_pass"]))
    # 10 Dec 3 PM ET: the wind thread showed the 8 cells/H sandbox table is dominated by a grid effect (canyon rows) and discounted it;
    # T11 was stopped at 3 of 8 runs. Ceilings written on that table for fixes that will not be run are void (no outcome existed when voided).
    for q in P:
        if q["id"] in ("wind open-point fix T11", "wind wall-side level fix", "wind side-wall switch on Cs 0.076"): q.update(kind="void", note="8-cell sandbox only; that table was discounted by the wind thread before any run")
    # Melbourne exam scored once by the heat thread, 10 Dec 4:23 PM ET: pooled change -0.060 K (PASS), halfpair night bias -0.84 K, 9 sensors.
    P[-1].update(measured=0.060, scored="2026-12-10")
    # wind roof shear layer (wind thread ask, ~4:10 PM ET, physics/sweep38/wind_roof.py): what a shear-aware eddy viscosity (WALE/Vreman) can buy
    # on the pedestrian plane of the refined grid (RB_A16, a table from before the force fix: re-forecast on t12). It may touch the 30 points
    # inside cross-flow canyons: a uniform slow-down there buys about 0 (mid-canyon too fast, wall-side too slow), all 30 made exact buys 0.058.
    WR = json.loads((OUT / "wind_roof.json").read_text())["f3_step15/RB_A16"]
    P.append(dict(id="wind shear-aware SGS, pedestrian plane", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="wind: eddy viscosity that switches off in pure shear (roof layer)", term="canyon points only (30 of 107)",
                  before=WR["hp_typ"], measured=None, forecast=0.02, lo=WR["hp_gain_lo"], hi=WR["hp_gain_bound"], note="profile contrast is the right target (0.56, range 0.46..0.67 on this grid); pedestrian median barely moves"))
    # heat afternoons, forecasts written ~5:05 PM ET before the heat thread's rescoring (rule A13; physics/sweep38/heat_anchor.py, heat_contrast.py).
    # Anchor: Melbourne afternoons alone go 1.742 -> 1.243 K (a fit). All-hours pooled gain if the other windows do not move: about 0.13 K.
    P.append(dict(id="heat distance-weighted anchor, Melbourne all hours", model="Heat", unit="K", kind="forward", made="2026-12-10", what="heat: anchor weighted by distance to the station (Melbourne, all hours)", term="weighted median, exp(-d / 5 km)",
                  before=1.40, measured=None, forecast=0.13, lo=0.03, hi=0.25, bar=0.05, note="before = my guess of Melbourne's pooled RMSE; DEV side forecast: pooled change 0.00 (-0.03..+0.03), about 45 % chance some city gets worse by more than 0.02 K"))
    # A13 scored by the heat thread (its Protocol 45), 10 Dec ~5:30 PM ET: Melbourne 1.296 -> 1.238 (0.058, inside, low end); DEV pooled 1.732 -> 1.687
    # (0.046 better; my DEV forecast in the note above was 0.00 +- 0.03: outside, better). The rule itself FAILS: Ghent 0.175 worse.
    P[-1].update(before=1.296, measured=0.058, scored="2026-12-10")
    P.append(dict(id="heat distance-weighted anchor, 7 DEV cities", model="Heat", unit="K", kind="forward", made="2026-12-10", scored="2026-12-10", what="heat: anchor weighted by distance to the station (7 DEV cities pooled)", term="weighted median, exp(-d / 5 km)",
                  before=1.732, measured=0.046, forecast=0.0, lo=-0.03, hi=0.03, note="better than the range, but one city (Basel) carries it and Ghent got 0.175 worse: rule failed"))
    # A14 station QC, written ~5:40 PM ET before the heat thread scores it
    P.append(dict(id="heat station QC, Melbourne", model="Heat", unit="K", kind="forward", made="2026-12-10", what="heat: drop stations far from their neighbors before the anchor median (Melbourne)", term="window-mean departure > 1.5 K", before=1.296, measured=None, forecast=0.04, lo=0.01, hi=0.08))
    P.append(dict(id="heat station QC, 7 DEV cities", model="Heat", unit="K", kind="forward", made="2026-12-10", what="heat: drop stations far from their neighbors before the anchor median (7 DEV cities)", term="window-mean departure > 1.5 K", before=1.732, measured=None, forecast=0.0, lo=-0.01, hi=0.02, p_pass=0.8))
    # A14 scored by the heat thread (its Protocol 46), 10 Dec ~5:45 PM ET: PASS. Both of my ranges were too low and too narrow.
    for q in P:
        if q["id"] == "heat station QC, Melbourne": q.update(measured=0.150, scored="2026-12-10")
        if q["id"] == "heat station QC, 7 DEV cities": q.update(measured=0.032, scored="2026-12-10", note="Zurich 0.063 better: dropping one of five stations moved the median more than I allowed")
    # A15 station-only cross-check, forecasts in the protocol before any data; scored ~6:10 PM ET (physics/sweep38/anchor_xcheck.py, 37 clusters).
    # R2 (distance) "fails the 65 % clause" and R4 (nearest) "worse in most clusters" both came true (43 % and 22 % of clusters better); two numeric ones below.
    P.append(dict(id="station check: height-corrected median", model="Heat", unit="K", kind="forward", made="2026-12-10", scored="2026-12-10", what="station check: height-corrected median vs plain median (37 station clusters)", term="0.0065 K/m to the target's height",
                  before=2.453, measured=0.691, forecast=0.06, lo=0.02, hi=0.10, note="median cluster gain 0.029 is inside; the mean is carried by mountain clusters I did not expect to dominate the sample"))
    P.append(dict(id="station check: obs-only QC", model="Heat", unit="K", kind="forward", made="2026-12-10", scored="2026-12-10", what="station check: obs-only station QC vs plain median (37 station clusters)", term="window departure > 1.5 K", before=2.453, measured=-0.014, forecast=0.0, lo=-0.03, hi=0.03))
    # Contrast: removing the model's within-network afternoon spread (k = 0, fitted in the other city) buys 0.098 K (Basel) and 0.116 K (Zurich) on afternoon RMSE;
    # as a pooled all-hours gain on the 7 DEV cities, afternoons only: about 0.03 K.
    P.append(dict(id="heat daytime contrast spread scaled down", model="Heat", unit="K", kind="forward", made="2026-12-10", what="heat: model's afternoon street-to-street spread scaled toward 0", term="contrast_model minus its network-hour mean",
                  before=GT["rmse_c3f"], measured=None, forecast=0.03, lo=0.01, hi=0.06, bar=0.05))
    for p in P:
        p["inside"] = None if p["measured"] is None else bool(p["lo"] <= p["measured"] <= p["hi"])
        print(f"{p['id']:32s} {p['kind']:7s} before {p['before']:.3f} forecast {p['forecast']:+.3f} ({p['lo']:+.3f}..{p['hi']:+.3f}) measured {p['measured'] if p['measured'] is None else round(p['measured'], 3)} inside {p['inside']}")
    (OUT / "calibration.json").write_text(json.dumps(P, indent=1, default=float))
