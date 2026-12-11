import sys; sys.path.insert(0,'/home/user/gridzip-lab')
import pandas as pd, numpy as np
from physlib import scan
G=pd.read_parquet('/tmp/G2.parquet')
N=G[G.win.isin(['night','evening'])].dropna(subset=['cloud','U','hbl','Sprev','e','level','uhi_model','rain']).copy()
N['clear']=1-N.cloud; N['calm']=1/np.maximum(N.U,0.5); N['clear_calm']=N.clear*N.calm
N['loghbl']=np.log(N.hbl.clip(10)); N['neg_uhi_model']=-N.uhi_model; N['level']=N.level
X=N[['clear','calm','clear_calm','loghbl','Sprev','rain','neg_uhi_model','level']]
r=scan.screen(N.e.values, X, groups=N.city.values, order=N.time.values.astype('int64'), shift=True, n_perm=499)
import json
for k,v in r["signals"].items(): print(k, {a:(round(b,3) if isinstance(b,float) else b) for a,b in v.items() if a in ("rho","rho_between","rho_within","p","q","level")})
print(r["levels"])
