import json, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F=1.8; L={'k050':'Half-pair (Sydney-tested)','c3f':'+ night street exchange 0.4'}
S={l:json.load(open(f'{l}/score.json')) for l in ['k050','c3b','c3c','c3d','c3e','c3f']}
B={l:pd.read_parquet(f'{l}/errors.parquet').groupby('win',observed=True).e.mean() for l in ['k050','c3f']}
W=['night','morning','afternoon','evening']; WL=['Night\n0-5 h','Morning\n6-11 h','Afternoon\n12-17 h','Evening\n18-23 h']
fig,ax=plt.subplots(1,3,figsize=(15,4.8),dpi=150,gridspec_kw=dict(width_ratios=[1.15,1,1.1]))
names={'c3b':'Sky longwave\n(ERA5)','c3c':'Station node\nstability','c3d':'Slab memory\n6 h','c3e':'Street exchange\n0.5, all hours','c3f':'Street exchange\n0.4, night only'}
d=[(S[l]['raw']['rmse']-S['k050']['raw']['rmse'])*F for l in names]
cols=['#9aa0a6' if v>-0.09 else '#2f6fde' for v in d]
a=ax[0]; a.barh(range(5),d,color=cols); a.set_yticks(range(5)); a.set_yticklabels(list(names.values()),fontsize=8.5); a.invert_yaxis()
a.axvline(0,color='#555',lw=.8); a.axvline(-0.09,color='#c0392b',lw=1,ls='--'); a.text(-0.093,-0.45,'pass line -0.09 °F',color='#c0392b',fontsize=7.5,ha='right',va='center')
for i,v in enumerate(d): a.text(v+(0.005 if v>=0 else -0.005),i,f'{v:+.2f}',va='center',ha='left' if v>=0 else 'right',fontsize=8)
a.set_xlim(-0.16,0.08); a.set_title('Change in pooled street error (°F), 7 cities',fontsize=10,loc='left')
for k,(key,t) in enumerate([('rmse','Typical error by time of day (RMSE, °F)'),('bias','Average bias (°F, below 0 = too cold)')]):
    a=ax[k+1]; x=np.arange(4); w=.38
    for j,(l,c) in enumerate([('k050','#9aa0a6'),('c3f','#2f6fde')]):
        v=np.array([S[l]['raw']['windows'][x_] for x_ in W])*F if key=='rmse' else B[l][W].values*F
        a.bar(x+(j-.5)*(w+.02),v,w,color=c,label=L[l])
        for xx,vv in zip(x+(j-.5)*(w+.02),v): a.text(xx,vv+(.04 if vv>=0 else -.04),f'{vv:.2f}',ha='center',va='bottom' if vv>=0 else 'top',fontsize=7.5)
    a.set_xticks(x); a.set_xticklabels(WL,fontsize=8.5); a.axhline(0,color='#555',lw=.8); a.set_title(t,fontsize=10,loc='left')
    a.spines[['top','right']].set_visible(False); a.grid(axis='y',color='#eee'); a.set_axisbelow(True)
ax[0].spines[['top','right']].set_visible(False)
ax[1].set_ylim(0,4.2); ax[2].set_ylim(-1.75,0.25); ax[1].legend(frameon=False,fontsize=8,loc='upper left')
fig.suptitle('Heat cycle 3 fast loop (7 already-used cities): night street exchange passes, 3.22 -> 3.12 °F, 6 of 7 cities better',fontsize=11,x=.01,ha='left')
fig.text(.01,.01,'Practice (DEV) data only, no held-out read. Raw error, no per-sensor offsets removed. Pass: 0.09 °F better pooled, no window >0.09 °F worse, 5 of 7 cities. Zurich +0.04 °F.',fontsize=7.5,color='#444')
fig.tight_layout(rect=(0,.04,1,.93)); fig.savefig('/mnt/project-files/heat-error-research/charts/12-cycle3-night.png')
