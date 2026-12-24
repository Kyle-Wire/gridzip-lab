import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import size as Z
p=pd.read_csv("/mnt/project-files/heat-house-overlooks/exp164_poles.csv"); f=pd.read_csv("pole_inputs.csv"); d=p.merge(f,on="SID")
out={}
for w in ("night","afternoon"):
    t=d[d.window==w]; ss=Z.size_split(t.measured_K,t.local_K,t.tile,n_boot=2000); ss.pop("shape_miss")
    print(w,"size",{k:round(v,2) if isinstance(v,float) else v for k,v in ss.items()})
    o={"size":ss}
    for R_ in (100,300,1000):
        X={k:t[f"{k}_{R_}"].values for k in ("built","tree","water")}
        rr=Z.response_ratio(t.measured_K,t.local_K,X,t.tile,hold="all",n_boot=2000)
        o[f"ratio_{R_}m"]=rr["inputs"]; print("   warn",rr["warning"])
        print(f"  {R_} m (others held):", {k:(None if v['ratio'] is None else round(v['ratio'],2), None if v['lo'] is None else (round(v['lo'],2),round(v['hi'],2)), v['verdict'], round(v['model_slope'],3), round(v['obs_slope'],3)) for k,v in rr["inputs"].items()})
    X={"water_3000":t.water_3000.values,"dist_lake":t.dist_lake_m.values,"tpi_1000":t.tpi_1000.values,"elev":t.elev_m.values}
    rr=Z.response_ratio(t.measured_K,t.local_K,X,t.tile,hold=None,n_boot=2000); o["ratio_other"]=rr["inputs"]
    print("  alone:",{k:(None if v['ratio'] is None else round(v['ratio'],2), None if v['lo'] is None else (round(v['lo'],2),round(v['hi'],2)), v['verdict'], round(v['model_slope'],3), round(v['obs_slope'],3)) for k,v in rr["inputs"].items()})
    out[w]=o
json.dump(out,open("/tmp/cz/out/madison_size.json","w"),indent=1,default=float)
