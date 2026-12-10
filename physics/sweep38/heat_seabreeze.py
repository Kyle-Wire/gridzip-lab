"""Sea-breeze test on Melbourne afternoons (night04 model; exam set already scored once, so spent). Rule: PROTOCOL-38C A12,
written before this table was opened: afternoon error on onshore-wind days (ERA5 wind from 135 to 270 degrees) minus
offshore days, days as units, named if p <= 0.05 (rotation null in date order) and the difference is at least 0.3 K.
python -m physics.sweep38.heat_seabreeze -> results/physics/sweep38/heat_seabreeze.json"""
import json, pathlib
import numpy as np, pandas as pd
from physlib import scan as S

T = "/mnt/user-data/uploads/heatsim_rescore/test_h3/work/afternoon_night04.parquet"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_seabreeze.json"

if __name__ == "__main__":
    d = pd.read_parquet(T).dropna(subset=["e"]); d["day"] = d.time.dt.floor("D"); d["on"] = ((d.wdir >= 135) & (d.wdir <= 270)).astype(float)
    g = d.groupby("day").agg(e=("e", "mean"), on=("on", "mean"), U=("U", "mean"), S=("S", "mean"), cloud=("cloud", "mean"), level=("level", "mean"), contrast=("contrast_model", "mean")).sort_index(); g["onday"] = (g.on >= 0.5).astype(float)
    y = g.e.values; on = g.onday.values.astype(bool); diff = float(y[on].mean() - y[~on].mean()); rng = np.random.default_rng(38)
    null = np.array([np.roll(y, k)[on].mean() - np.roll(y, k)[~on].mean() for k in range(1, len(y))]); p = float((1 + (np.abs(null) >= abs(diff)).sum()) / (1 + len(null)))
    X = {k: g[k].values for k in ("onday", "U", "S", "cloud", "level", "contrast")}; wk = ((g.index - g.index[0]).days // 7).values; sc = S.screen(y, X, wk, n_perm=999, seed=38, order=np.arange(len(g)), shift=True)["signals"]
    R = dict(days=len(g), onshore_days=int(on.sum()), offshore_days=int((~on).sum()), mean=float(d.e.mean()), onshore_mean=float(y[on].mean()), offshore_mean=float(y[~on].mean()), diff=diff, p=p, named=bool(p <= 0.05 and abs(diff) >= 0.3), level_mean=float(g.level.mean()),
             level_on=float(g.level[on].mean()), level_off=float(g.level[~on].mean()), by_hour=d.groupby(d.time.dt.hour).e.mean().round(2).to_dict(), screen={k: dict(rho=v["rho"], fam_p=v["fam_p"]) for k, v in sc.items()},
             by_sensor={s: dict(on=float(x.e[x.on == 1].mean()), off=float(x.e[x.on == 0].mean())) for s, x in d.groupby("site")})
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in R.items() if k not in ("screen", "by_sensor")}); print({k: (round(v["rho"], 2), round(v["fam_p"], 3)) for k, v in R["screen"].items()})
    for s, v in R["by_sensor"].items(): print(f"   {s:28s} onshore {v['on']:+.2f} offshore {v['off']:+.2f}")
    print("time span", d.time.min(), d.time.max(), "wdir quartiles", d.wdir.quantile([.1, .25, .5, .75, .9]).round(0).tolist()); OUT.write_text(json.dumps(R, indent=1, default=float))
