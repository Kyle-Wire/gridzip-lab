"""Protocol 55D EXPLORATORY (not pre-registered): station-error spreading, L and lambda tuned on the first half of
test hours, scored on the second half. Usage: python physics/downscale55/geo_sweep_exploratory.py <cache> <out>"""
import sys; from pathlib import Path as _P; sys.path.insert(0,str(_P(__file__).resolve().parent)); sys.path.insert(0,str(_P(__file__).resolve().parents[2]))
import numpy as np, pandas as pd, analyze as A, fetch as F
from pathlib import Path
cache=Path(sys.argv[1]); out=Path(sys.argv[2])
st=pd.read_csv(cache/'stations.csv'); rows=[]
for n in F.BOXES:
    bx=A.Box(cache,n); s=st[st.box==n]
    fi,fj=F.ij(s.LAT.values,s.LON.values); pi=np.rint(fi-bx.win[0]).astype(int); pj=np.rint(fj-bx.win[2]).astype(int)
    ins=(pi>=0)&(pi<bx.shape[0])&(pj>=0)&(pj<bx.shape[1]); pi,pj=pi[ins],pj[ins]
    lat,lon=bx.lat,bx.lon
    dkm=np.stack([np.hypot((lat-lat[a,b])*111.2,(lon-lon[a,b])*111.2*np.cos(np.radians(lat))) for a,b in zip(pi,pj)])
    h=bx.st['HGT']; land=bx.S['land']>0.5; lz0=bx.S['lz0']
    sim=np.stack([np.exp(-((h-h[a,b])/150)**2)*np.where(land==land[a,b],1,0.3)*np.exp(-0.5*(lz0-lz0[a,b])**2) for a,b in zip(pi,pj)])
    mask=np.ones(bx.shape,bool); mask[pi,pj]=False
    for v in ('T','Td','WS'):
        z=np.load(out/f'pred_{n}_{v}.npz')
        for base in ('b0','G1'):
            e=z['fine'].astype(np.float32)-z[base].astype(np.float32); es=e[:,pi,pj]
            nt=len(e); half=np.arange(nt)<nt//2  # tune on first half of test hours, score on the second
            for L in (6,12,20,40):
                wd=np.exp(-(dkm/L)**2)
                for kind,w in (('W-d',wd),('W-s',wd*sim)):
                    for lam in (0.2,1,5):
                        c=np.einsum('ts,syx->tyx',es,w)/(w.sum(0)[None]+lam); ee=e-c
                        for part,hm in (('tune',half),('score',~half)):
                            rows.append(dict(box=n,var=v,base=base,kind=kind,L=L,lam=lam,part=part,
                              gain=1-np.mean(ee[hm][:,mask]**2)/np.mean(e[hm][:,mask]**2)))
df=pd.DataFrame(rows); df.to_csv(out/'geoweight_sweep_exploratory.csv',index=False)
t=df[df.part=='tune']; best=t.loc[t.groupby(['box','var','base','kind']).gain.idxmax()]
sc=df[df.part=='score'].merge(best[['box','var','base','kind','L','lam']])
print(sc.pivot_table(index=['base','var','kind'],columns='box',values='gain')[['ne','app','co']].round(3).to_string())
print(best[['box','var','base','kind','L','lam']].to_string())
