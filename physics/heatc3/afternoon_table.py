import pandas as pd, numpy as np, glob, xarray as xr
e=pd.read_parquet('p41/runs/c3f/errors.parquet'); f=pd.read_parquet('gridzip-lab/results/physics/p40_site_features.parquet')
fs=sorted(glob.glob('hcache/forcing/cds_[0-9-]*.parquet')); out=[]
for c in ['Zurich','Basel']:
    nc=glob.glob(f'p41/runs/c3f/{c}_*.nc')[0]; ds=xr.open_dataset(nc); la,lo=ds.attrs['lat'],ds.attrs['lon']
    m=ds.air_temperature.to_pandas(); mo=ds.open_site_temperature_unanchored.to_pandas()
    isd=pd.read_parquet(nc.replace('.nc','_isd.parquet')); io=isd.pivot_table(index='time',columns='sid',values='T').reindex(m.index)
    io=io[[s for s in io.columns if 'ISD_'+s in mo.columns]]
    st=mo[['ISD_'+s for s in io.columns]].set_axis(io.columns,axis=1); lvl=(io-st).median(axis=1)
    y=str(m.index[0].year); fp=min([p for p in fs if y in p],key=lambda p:(float(p.split('_')[1])-la)**2+(float(p.split('_')[2])-lo)**2)
    F=pd.read_parquet(fp).reindex(m.index)
    stations=pd.read_csv(nc.replace('.nc','_isd_stations.csv'),dtype={'sid':str})
    E=e[(e.city==c)&(e.win=='afternoon')].copy()
    E=E.merge(pd.DataFrame(dict(time=m.index,level=lvl.values,U=F.U.values,wdir=F.wdir.values,S=F.S.values,cloud=F.cloud.values,station_model_mean=st.mean(axis=1).values)),on='time')
    con=(m.sub(st.mean(axis=1),axis=0)).stack().rename('contrast_model').reset_index(); con.columns=['time','site','contrast_model']
    E=E.merge(con,on=['time','site'],how='left').merge(f[['city','site','built250','tree250','water_dist','built50','tree50']],on=['city','site'],how='left')
    E['anchors']=';'.join(f"{r.sid}:{r['name']}" for _,r in stations.iterrows() if str(r.sid) in io.columns)
    out.append(E)
A=pd.concat(out); A.to_parquet('/mnt/project-files/heat-error-research/tables/p43_c3f_afternoon_zurich_basel.parquet')
print(A.shape, A.columns.tolist()); print(A.groupby('city').e.mean().round(2).to_dict(), A.groupby('city').anchors.first().to_dict())
