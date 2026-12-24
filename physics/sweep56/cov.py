import os, numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
os.environ["AWS_NO_SIGN_REQUEST"]="YES"; os.environ["GDAL_DISABLE_READDIR_ON_OPEN"]="EMPTY_DIR"
s=pd.read_csv("sites_tiles.csv")
lat0,lat1=s.LATITUDE.min()-0.03,s.LATITUDE.max()+0.03; lon0,lon1=s.LONGITUDE.min()-0.04,s.LONGITUDE.max()+0.04
def cut(url):
    with rasterio.open(url) as r:
        w=from_bounds(lon0,lat0,lon1,lat1,r.transform); a=r.read(1,window=w); t=r.window_transform(w)
    return a,t
wc,twc=cut("/vsis3/esa-worldcover/v200/2021/map/ESA_WorldCover_10m_2021_v200_N42W090_Map.tif")
np.save("wc.npy",wc); print("wc",wc.shape,twc)
dem,tdem=cut("/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/n44w090/USGS_13_n44w090.tif")
np.save("dem.npy",dem); print("dem",dem.shape,tdem)
import pickle; pickle.dump((twc,tdem),open("tf.pkl","wb"))
