import pandas as pd, numpy as np, glob, xarray as xr
G=pd.read_parquet('/tmp/G2.parquet')[['city','time','win','cloud','U','hbl']]
R=[]
OBC='/mnt/user-data/uploads/heatsim_rescore/obs_centered'
fs=sorted(glob.glob('hcache/forcing/cds_[0-9-]*.parquet'))
for nc in glob.glob('p41/runs/k050/*_*.nc'):
    ds=xr.open_dataset(nc); c=ds.attrs['city']; m=ds.air_temperature.to_pandas(); mo=ds.open_site_temperature_unanchored.to_pandas()
    isd=pd.read_parquet(nc.replace('.nc','_isd.parquet')); io=isd.pivot_table(index='time',columns='sid',values='T').reindex(m.index)
    io=io[[s for s in io.columns if 'ISD_'+s in mo.columns]]
    oc=pd.read_csv(f'{OBC}/{c}.csv',parse_dates=['time'],dtype={'site':str}); O=oc[oc.time.isin(m.index)].pivot_table(index='time',columns='site',values='T')
    cols=[s for s in O.columns if s in m.columns]
    la,lo=ds.attrs['lat'],ds.attrs['lon']; y=str(m.index[0].year)
    cand=[p for p in fs if y in p]; best=min(cand,key=lambda p:(float(p.split('_')[1])-la)**2+(float(p.split('_')[2])-lo)**2)
    f=pd.read_parquet(best).reindex(m.index)
    T=f['T']; T = T-273.15 if T.mean()>200 else T
    # sensor means over the same sensors/hours
    R.append(pd.DataFrame(dict(city=c,time=m.index,isd=io.mean(axis=1).values,st_model=mo[['ISD_'+s for s in io.columns]].mean(axis=1).values,
        street_model=m[cols].mean(axis=1).values, street_obs=O[cols].reindex(m.index).mean(axis=1).values, era5=T.values)))
R=pd.concat(R).merge(G,on=['city','time'])
for k in ['isd','st_model','street_model','street_obs']: R[k+'-era5']=R[k]-R.era5
N=R[R.win=='night'].copy(); N['clear']=pd.cut(N.cloud,[-.01,.2,.6,1.01],labels=['clear','part','cloudy']); N['calm']=N.U<2
print(N.groupby(['clear','calm'],observed=True)[[k for k in R if k.endswith('-era5')]].mean().round(2))
print(R.groupby('win',observed=True)[[k for k in R if k.endswith('-era5')]].mean().round(2))
