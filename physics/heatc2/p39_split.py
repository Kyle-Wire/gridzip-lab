"""Protocol 39 diagnostic (after the fast-loop fail, not a pass rule): what part of per-sensor spread is the sun term
and what part is a constant day/night offset per sensor. Fit odd days, score even days.
    python physics/heatc2/p39_split.py <rescore dir> <forcing dir> <out json>"""
import sys, json; from pathlib import Path; OUTJ = sys.argv[3]; sys.argv = sys.argv[:3] + ["/tmp/p39_scratch"]
import numpy as np, pandas as pd
P=str(Path(__file__).parent)+"/"; sys.path.insert(0,P); from p39_shield import drivers
src=open(P+"p31_research_terms.py").read().split("rows, days = [], []")[0]; ns={"__name__":"d","__file__":P+"p31_research_terms.py"}; exec(src,ns)
RES = {}
rms=lambda A: float(np.sqrt(np.nanmean(np.square(A))))
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    f=ns["forcing"](la,lo,yr); idx=M.index; off=(io-om).median(axis=1); E=M.add(off,axis=0).sub(O.reindex(idx)); dep=E.sub(E.mean(axis=1),axis=0)
    S,U,T=(f[k].reindex(idx).values for k in ("S","U","T")); X,L=drivers(S,U,T); S=np.nan_to_num(S)/1000; day=S>0.001
    odd=(idx.dayofyear%2==1); ev=~odd; out={}
    for name,cols in (("S_only",[S]),("offsets_only",[]),("offsets+S",[S]),("X_only",[X])):
        C=dep.copy()
        for s in dep.columns:
            d=dep[s].values; ok=np.isfinite(d)&odd
            if ok.sum()<100: continue
            A=np.column_stack([day,~day]+cols).astype(float); b=np.linalg.lstsq(A[ok],d[ok],rcond=None)[0]
            use=b.copy()
            if name in ("S_only","X_only"): use[:2]=0
            C[s]=d-A@use
        C=C.sub(C.mean(axis=1),axis=0); out[name]=round(1-rms(C.values[ev])/rms(dep.values[ev]),3)
    RES[city] = out; print(city, out, flush=True)
json.dump(RES, open(OUTJ, 'w'), indent=1)
