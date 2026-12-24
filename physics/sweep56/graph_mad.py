import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R, scan as S, causal as C
res={}
for w in ("night","afternoon"):
  tb=R.load(f"/tmp/cz/out/madison_{w}_shape_miss_K_tile.csv")
  X={k:v for k,v in tb.X.items() if not k.startswith(("x_km","y_km","dist_downtown"))}
  sc=S.screen(tb.y,X,tb.groups,n_perm=999)["signals"]
  print(w, "all inputs rho/fam_p:"); 
  for k,v in sorted(sc.items(),key=lambda kv:kv[1]["fam_p"]): print(f"   {k:24s} {v['rho']:+.2f} {v['fam_p']:.3f}")
  g=C.graph(tb.y,X,tb.groups,max_cond=2,top=8,n_perm=499)
  print(" graph:",json.dumps({k:g[k] for k in g if k in("direct","explained_away","table")},default=str)[:1500])
  b=C.bma(tb.y,X,tb.groups,max_size=3)
  print(" bma:",json.dumps(b,default=str)[:800])
  res[w]=dict(screen=sc,graph=g,bma=b)
json.dump(res,open("/tmp/cz/out/madison_graph.json","w"),indent=1,default=str)
