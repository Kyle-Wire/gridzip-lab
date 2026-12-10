import sys; sys.path.insert(0,'/home/user/gridzip-lab')
import pandas as pd, numpy as np
from physlib import scan
e=pd.read_parquet('/home/user/p41/runs/k050/errors.parquet')
f=pd.read_parquet('results/physics/p40_site_features.parquet')
s=e.groupby(['city','site','win'],observed=True).e.mean().unstack('win').reset_index()
s['night_minus_aft']=s.night-s.afternoon
s=s.merge(f,on=['city','site'])
print(len(s), s.groupby('city').size().to_dict())
X=s[['built50','built250','tree50','tree250','water_dist','elev_rel','low250']]
for y in ['night','evening','night_minus_aft']:
    r=scan.screen(s[y].values,X,groups=s.city.values,n_perm=999)
    print(y,{k:(round(v['rho_within'],2) if v.get('rho_within') is not None else None, round(v['p'],3)) for k,v in r['signals'].items()})
# binned
s['bq']=s.groupby('city').built250.transform(lambda v: pd.qcut(v.rank(method='first'),3,labels=['low','mid','high']))
print(s.groupby('bq').night.mean().round(2).to_dict(), s.groupby('bq').afternoon.mean().round(2).to_dict())
