import pandas as pd, numpy as np, glob, xarray as xr
G=pd.read_parquet('/tmp/G_k050.parquet')
L=[]
for nc in glob.glob('p41/runs/k050/*_*.nc'):
    ds=xr.open_dataset(nc); c=ds.attrs['city']; m=ds.air_temperature.to_pandas(); mo=ds.open_site_temperature_unanchored.to_pandas()
    isd=pd.read_parquet(nc.replace('.nc','_isd.parquet')); io=isd.pivot_table(index='time',columns='sid',values='T').reindex(m.index)
    io=io[[s for s in io.columns if 'ISD_'+s in mo.columns]]
    lv=(io-mo[['ISD_'+s for s in io.columns]].set_axis(io.columns,axis=1)).median(axis=1)
    sens=[s for s in m.columns if not str(s).startswith('ISD_')]
    nodemean=mo[['ISD_'+s for s in io.columns]].mean(axis=1)
    L.append(pd.DataFrame(dict(city=c,level=lv,uhi_model=m[sens].mean(axis=1)-nodemean),index=m.index))
L=pd.concat(L).reset_index().rename(columns={'index':'time'})
G=G.reset_index().merge(L,on=['city','time'])
G['uhi_obs']=G.uhi_model-G.e  # e = uhi_model - uhi_obs approx
N=G[G.win=='night'].copy()
N['clear']=pd.cut(N.cloud,[-.01,.2,.6,1.01],labels=['clear','part','cloudy']); N['calm']=N.U<2
for k in ['level','uhi_model','uhi_obs','e']:
    print(k); print(N.pivot_table(index='clear',columns='calm',values=k,aggfunc='mean',observed=True).round(2))
print(G.groupby('win',observed=True)[['level','uhi_model','uhi_obs','e']].mean().round(2))
G.to_parquet('/tmp/G2.parquet')
