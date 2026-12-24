import sys, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R
F="/home/user/firesim"
r=pd.read_csv(f"{F}/results/exp106/rows.csv"); r=r[r.ran&(r.real=="STOP")]
E=pd.read_csv(f"{F}/fires/ownset/practice_events.csv.gz",low_memory=False).set_index("event_id"); I=pd.read_csv(f"{F}/results/exp107/inputs_fires.csv").set_index("event_id")
d=r.join(E[["lat0","lon0","fuel_group","northeast","t0"]],on="event_id").join(I,on="event_id")
assert (E.loc[d.event_id,"bucket"]=="PRACTICE").all()
d["ln_growth"]=np.log(d.growth)   # real STOP fires grew ~0 after day 1 (stopped_1d), so model growth day1->day2 is the miss
d["ln_first"]=np.log(d.A_first.clip(1e-3)); d["month_sin"]=np.sin(2*np.pi*d.month/12); d["month_cos"]=np.cos(2*np.pi*d.month/12); d["ne"]=d.northeast.astype(float)
for fg in d.fuel_group.dropna().unique():
    if (d.fuel_group==fg).sum()>=6: d[f"fuel_{fg}"]=(d.fuel_group==fg).astype(float)
ins=["ln_first","month_sin","month_cos","share_humidity_proof","hours_rh90","grew_in_rh90_hours","max_share_stopped","hours_half_stopped","station_rain_48h_mm","rain_hours"]+[c for c in d.columns if c.startswith("fuel_") and c!="fuel_group"]
d=d.dropna(subset=ins+["ln_growth"]); ins=[c for c in ins if d[c].std()>0]; d["x"]=d.lon0; d["y"]=d.lat0
print(len(d),"stopped fires,",d.state.nunique(),"states; model day1->2 growth median x",round(np.exp(d.ln_growth.median()),2))
R.write(d[["event_id","state","x","y","ln_growth"]+ins],dict(engine="FireSim",commit="main 6ced851 results/exp106+107",run="EXP-106 STOP fires (practice)",bucket="DEV",
 y="ln_growth",y_def="ln(model area 48 h / model area 24 h) on fires that really stopped within a day: log ratio, + = model kept growing",unit="ln",groups="state",coords=["x","y"],
 inputs={k:{"unit":"","meaning":k,"uses_obs":False,"cap":None} for k in ins}),"/tmp/cz/out/fire106_stops.csv")
