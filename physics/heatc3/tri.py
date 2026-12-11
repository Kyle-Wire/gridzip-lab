import pandas as pd, numpy as np, glob, xarray as xr
e=pd.read_parquet('p41/runs/k050/errors.parquet')
FC={'Bern':'46.945_7.439_2019','Biel':'47.150_7.318_2023','Amsterdam':None,'Ghent':'51.035_3.759_2019','Rennes':'48.137_-1.649_2018','Zurich':'47.415_8.599_2020','Basel':'47.534_7.619_2022'}
fs=sorted(glob.glob('hcache/forcing/cds_[0-9-]*.parquet'))
rows=[]
for c in e.city.unique():
    ds=xr.open_dataset(glob.glob(f'p41/runs/k050/{c}_*.nc')[0]); la,lo=ds.attrs['lat'],ds.attrs['lon']
    best=min(fs,key=lambda p:(float(p.split('_')[1])-la)**2+(float(p.split('_')[2])-lo)**2+ (0 if str(pd.Timestamp(e[e.city==c].time.iloc[0]).year) in p else 99))
    f=pd.read_parquet(best); g=e[e.city==c].groupby('time').agg(e=('e','mean'),win=('win','first'),hl=('hl','first'))
    g=g.join(f[['cloud','U','hbl','rain','S']]); g['city']=c
    # previous day's sun total
    d=f.S.resample('D').sum().shift(1); g['Sprev']=d.reindex(g.index.floor('D')).values/1000
    rows.append(g)
G=pd.concat(rows); N=G[G.win=='night'].copy()
print('night bias by city (K):'); print(N.groupby('city').e.mean().round(2).to_dict())
print('all windows bias:',G.groupby('win',observed=True).e.mean().round(2).to_dict())
N['clear']=pd.cut(N.cloud,[-.01,.2,.6,1.01],labels=['clear','part','cloudy']); N['calm']=pd.cut(N.U,[0,2,4,99],labels=['<2','2-4','>4'])
print(N.pivot_table(index='clear',columns='calm',values='e',aggfunc='mean',observed=True).round(2))
print(N.pivot_table(index='clear',columns='calm',values='e',aggfunc='size',observed=True))
print('corr night e with: ',{k:round(N.e.corr(N[k]),2) for k in ['cloud','U','hbl','Sprev','rain']})
N['hl2']=N.hl; print(N.groupby('hl').e.mean().round(2).to_dict())
G.to_parquet('/tmp/G_k050.parquet')
