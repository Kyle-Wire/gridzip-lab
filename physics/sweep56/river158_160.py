import sys, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R
C="/home/user/FloodSim/benchmarks/cycles/c8/"
F={"01464500":"exp158/score158-01464500.csv","01465850":"exp158/score158-01465850.csv","01403570":"exp160/score160-01403570.csv",
   "01403600":"exp160/score160-01403600.csv","01407290":"exp160/score160-01407290.csv","01480675":"exp160/score160-01480675.csv"}
rows=[]
for g,f in F.items():
    d=pd.read_csv(C+f); d=d[(d.kind=="peak")&d.e.notna()].copy(); d["gauge"]=g; rows.append(d)
d=pd.concat(rows,ignore_index=True); t=pd.to_datetime(d.time)
d["ln_q_rel"]=np.log(d.q)-d.groupby("gauge").q.transform(lambda v:np.log(v).median())
d["year"]=t.dt.year+t.dt.dayofyear/366; d["month_sin"]=np.sin(2*np.pi*t.dt.month/12); d["month_cos"]=np.cos(2*np.pi*t.dt.month/12)
print(len(d),"peaks", d.groupby("gauge").size().to_dict())
R.write(d[["gauge","time","q","obs","model","e","ln_q_rel","year","month_sin","month_cos"]],dict(engine="FloodSim",commit="main benchmarks/cycles/c8 exp158+exp160",run="EXP-158/160 river peaks, 6 creeks",bucket="DEV",
  y="e",y_def="model minus USGS peak level (m)",unit="m",obs="obs",pred="model",groups="gauge",order="year",
  inputs={"ln_q_rel":{"unit":"ln","meaning":"peak flow vs the creek's median peak flow (USGS flow: measured input, not the level)","uses_obs":False,"cap":None},
          "year":{"unit":"yr","meaning":"date (channel or datum change over time)","uses_obs":False,"cap":None},
          "month_sin":{"unit":"","meaning":"season","uses_obs":False,"cap":None},"month_cos":{"unit":"","meaning":"season","uses_obs":False,"cap":None}}),"/tmp/cz/out/river158_160.csv")
