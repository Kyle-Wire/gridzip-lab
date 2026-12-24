import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R, scan as S, causal as C
F="/home/user/firesim"
r=pd.read_csv(f"{F}/results/exp106/rows.csv"); r=r[r.ran]
E=pd.read_csv(f"{F}/fires/ownset/practice_events.csv.gz",low_memory=False).set_index("event_id")
I=pd.read_csv(f"{F}/results/exp107/inputs_fires.csv").set_index("event_id")
assert (E.loc[r.event_id,"bucket"]=="PRACTICE").all()
d=r.join(E[["lat0","lon0","area_final_km2","fuel_group","last_burn_1km","last_rx_2km","frp_sum","n_det","days_detected","northeast"]],on="event_id").join(I,on="event_id")
d["pred_km2"]=d.A48; d["obs_km2"]=d.area_final_km2
d["ln_miss"]=np.log(d.A48.clip(1e-3)/d.area_final_km2.clip(1e-3))
d["ln_first"]=np.log(d.A_first.clip(1e-3)); d["month_sin"]=np.sin(2*np.pi*d.month/12); d["month_cos"]=np.cos(2*np.pi*d.month/12)
t0=pd.to_datetime(E.loc[d.event_id,"t0"].values)
lb=pd.to_datetime(d.last_burn_1km,errors="coerce"); d["yrs_since_burn_1km"]=((t0-lb.values).days/365.25); d["yrs_since_burn_1km"]=d.yrs_since_burn_1km.fillna(10).clip(0,10)
d["rx_2km"]=d.last_rx_2km.notna().astype(float)
for fg in d.fuel_group.dropna().unique():
    if (d.fuel_group==fg).sum()>=6: d[f"fuel_{fg}"]=(d.fuel_group==fg).astype(float)
d["ne"]=d.northeast.astype(float); d["x"]=d.lon0; d["y"]=d.lat0
ins={"ln_first":False,"month_sin":False,"month_cos":False,"yrs_since_burn_1km":False,"rx_2km":False,"ne":False,
     "share_humidity_proof":False,"hours_rh90":False,"station_rain_48h_mm":False,"rain_hours":False,
     "frp_sum":True,"n_det":True,"days_detected":True}
ins.update({c:False for c in d.columns if c.startswith("fuel_") and c!="fuel_group"})
d=d.dropna(subset=list(ins)+["ln_miss"])
print(len(d),"fires",d.state.nunique(),"states; ln miss median",d.ln_miss.median().round(2),"IQR",d.ln_miss.quantile([.25,.75]).round(2).tolist())
meta=dict(engine="FireSim",commit="results/exp106 (main 6ced851)",run="EXP-2026-106 practice fires, 48 h runs",bucket="DEV",y="ln_miss",
  y_def="ln(model burned area at 48 h / real final area): log ratio, + = model too big",unit="ln",groups="state",coords=["x","y"],
  inputs={k:{"unit":"","meaning":k,"uses_obs":v,"cap":None} for k,v in ins.items()})
R.write(d[["event_id","state","x","y","ln_miss"]+list(ins)],meta,"/tmp/cz/out/fire106_size.csv")
t=R.load("/tmp/cz/out/fire106_size.csv"); g=R.gate(t,n_perm=1999)
print("G",g["groups"],"typ",round(g["typical"],2),"power",g["planted_power"],"leads",g["leads"])
for k,v in sorted(g["inputs"].items(),key=lambda kv:kv[1]["fam_p"]): print(f"  {k:24s} {v['rho']:+.2f} {v['fam_p']:.3f} {v['status'][:40]} {v.get('gain','')}")
json.dump(g,open("/tmp/cz/out/fire106_gate.json","w"),indent=1,default=float)
