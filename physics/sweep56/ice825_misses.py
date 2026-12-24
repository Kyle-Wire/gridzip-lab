import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
d=pd.read_csv(sys.argv[1]); rng=np.random.default_rng(825)
X=["wind10_ms","cloud_used","sky_lw_wm2","era5_tcc","air_min_c","rain_24h_mm","airport_km"]
X=[x for x in X if d[x].std()>0]
r=d[d.obs_refreeze==1].copy(); print("refreeze nights",len(r),"stations",r.station.nunique(),"misses",r.miss_refreeze.sum(),"stations with a miss",r.groupby('station').miss_refreeze.max().sum())
print(r.groupby('station').agg(n=('miss_refreeze','size'),miss=('miss_refreeze','sum'),y=('y_min_c','median')).query('miss>0'))
mm=r[r.miss_refreeze==1]; print("missed nights: obs min",mm.obs_min_c.describe()[['min','50%','max']].round(2).tolist(),"model min",mm.model_min_c.describe()[['min','50%','max']].round(2).tolist())
print("obs min == 0.0 exactly in misses:",(mm.obs_min_c.abs()<0.05).mean().round(2))
# within-station: missed vs caught refreeze nights, per input; station = unit (sign test across stations w/ both)
def within(df,flag):
    out={}
    for x in X:
        diffs=[]
        for s,g in df.groupby('station'):
            a=g[g[flag]==1][x]; b=g[g[flag]==0][x]
            if len(a) and len(b): diffs.append((a.median()-b.median())/ (d[x].std()))
        diffs=np.array(diffs)
        if len(diffs)<3: out[x]=(len(diffs),None,None); continue
        obs=np.mean(diffs); null=[np.mean(diffs*rng.choice([-1,1],len(diffs))) for _ in range(4999)]
        p=(1+np.sum(np.abs(null)>=abs(obs)))/5000; out[x]=(len(diffs),round(obs,2),round(p,3))
    return out
print("MISSED vs CAUGHT refreeze, within station (SD units, station sign-flip p):")
for k,v in within(r,'miss_refreeze').items(): print(" ",k,v)
f=d[d.obs_refreeze==0].copy(); f['false']=(f.model_likely==1).astype(int)
print("non-refreeze nights",len(f),"false likely",f['false'].sum(),"possible-only",((f.model_possible==1)&(f.model_likely==0)).sum())
print("FALSE vs correct-quiet, within station:")
for k,v in within(f,'false').items(): print(" ",k,v)
