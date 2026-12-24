import os, numpy as np, rasterio, pickle
from rasterio.merge import merge
os.environ["GDAL_DISABLE_READDIR_ON_OPEN"]="EMPTY_DIR"
u="/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/{0}/USGS_13_{0}.tif"
srcs=[rasterio.open(u.format(t)) for t in ("n44w090","n43w090")]
twc,_=pickle.load(open("tf.pkl","rb")); wc=np.load("wc.npy")
lon0=twc.c; lat1=twc.f; lon1=lon0+wc.shape[1]*twc.a; lat0=lat1+wc.shape[0]*twc.e
a,t=merge(srcs,bounds=(lon0,lat0,lon1,lat1)); np.save("dem.npy",a[0]); pickle.dump((twc,t),open("tf.pkl","wb")); print(a.shape,t)
