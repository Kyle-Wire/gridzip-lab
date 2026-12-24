import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R, scan as S, causal as C
p=pd.read_csv("/mnt/project-files/heat-house-overlooks/exp164_poles.csv"); f=pd.read_csv("pole_inputs.csv")
d=p.merge(f,on="SID"); IN=[c for c in f.columns if c not in("SID",)]
meaning={"x_km":"east position (marker)","y_km":"north position (marker)","dist_downtown_km":"distance to Capitol (marker)"}
out={}
for w in ("night","afternoon"):
    t=d[d.window==w].copy()
    # tile-demean inputs like the anomalies
    for c in IN: t[c+"_dm"]=t[c]-t.groupby("tile")[c].transform("mean")
    t["miss_K"]=t.local_K-t.measured_K
    b=float((t.local_K*t.measured_K).sum()/(t.local_K**2).sum())  # best single scale for the model pattern
    t["scaled_K"]=b*t.local_K; t["shape_miss_K"]=t.scaled_K-t.measured_K
    t["blk"]=t.tile+"_"+(t.x_km//4).astype(int).astype(str)+"_"+(t.y_km//4).astype(int).astype(str)
    cols=[c+"_dm" for c in IN]+["local_K"]
    meta=dict(engine="HeatSim",commit="1c0f105 (EXP-164 off runs)",run="EXP-2026-164 per-pole table, Madison WSC 2016",bucket="DEV",
      y="miss_K",y_def="model minus measured, per-pole anomaly about the tile mean (K)",unit="K",obs="measured_K",pred="local_K",groups="tile",
      coords=["x_km","y_km"],inputs={c:{"unit":"share or m","meaning":meaning.get(c[:-3],c[:-3]+" (tile-demeaned)"),"uses_obs":False,"cap":None} for c in cols})
    meta["inputs"]["local_K"]["meaning"]="model's own per-pole anomaly"
    for yname in ("miss_K","shape_miss_K"):
      for gname in ("tile","blk"):
        m=dict(meta,y=yname,groups=gname,pred=("local_K" if yname=="miss_K" else "scaled_K"),y_def=("model minus measured, per-pole anomaly about the tile mean (K)" if yname=="miss_K" else "model x best single scale (fitted once per window) minus measured, per-pole anomaly (K)")); pth=f"/tmp/cz/out/madison_{w}_{yname}_{gname}.csv"
        R.write(t[["SID","tile","blk","x_km","y_km","measured_K","local_K","scaled_K","miss_K","shape_miss_K"]+cols],m,pth)
        tb=R.load(pth); g=R.gate(tb,n_perm=1999)
        key=f"{w}/{yname}/{gname}"; out[key]=dict(scale=b,n=g["n"],groups=g["groups"],typical=g["typical"],bar=g["bar"],power=g["planted_power"],
          leads=g["leads"],top=sorted([(k,round(v["rho"],2),round(v["fam_p"],3),v["status"][:20],round(v.get("gain",0),3)) for k,v in g["inputs"].items()],key=lambda r:r[2])[:7])
        print(key,"scale",round(b,2),"n",g["n"],"G",g["groups"],"typ",round(g["typical"],3),"power",g["planted_power"],"leads",g["leads"])
        for r in out[key]["top"]: print("   ",r)
json.dump(out,open("/tmp/cz/out/madison_gate.json","w"),indent=1)
