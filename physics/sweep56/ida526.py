import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R
d=json.load(open("/home/user/FloodSim/benchmarks/house/result526.json"))
r=pd.DataFrame([x for x in d["rows"] if not x["skip"]])
s={x["site"]:x for x in json.load(open("/home/user/FloodSim/benchmarks/house/ida_sites.json"))["sites"]}
assert all(s[k]["bucket"]=="DEV" for k in r.site)
r["miss"]=r.model_m-r.obs_m; r["qual"]=r.quality.str.extract(r"([\d.]+) ft").astype(float)
ins={"ground_err_m":False,"model_depth_m":False,"qual":False}
print(r[["site","miss","ground_err_m","model_depth_m","qual"]].round(2).to_string())
R.write(r[["site","mark","obs_m","model_m","miss"]+list(ins)],dict(engine="FloodSim",commit="benchmarks/house/result526.json",run="EXP-526 Ida marks NYC",bucket="DEV",
  y="miss",y_def="model minus measured water level (m)",unit="m",obs="obs_m",pred="model_m",groups="site",inputs={k:{"unit":"m","meaning":k,"uses_obs":v,"cap":None} for k,v in ins.items()}),"/tmp/cz/out/ida526.csv")
g=R.gate(R.load("/tmp/cz/out/ida526.csv"),n_perm=1999); print({k:(round(v["rho"],2),round(v["fam_p"],3),v["status"]) for k,v in g["inputs"].items()}, "power",g["planted_power"], g.get("note"))
json.dump(g,open("/tmp/cz/out/ida526_gate.json","w"),indent=1,default=float)
