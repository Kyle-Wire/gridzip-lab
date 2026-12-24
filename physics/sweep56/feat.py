import numpy as np, pandas as pd, pickle
from scipy import ndimage
s=pd.read_csv("sites_tiles.csv"); wc=np.load("wc.npy"); dem=np.load("dem.npy").astype(float); twc,tdem=pickle.load(open("tf.pkl","rb"))
lat=s.LATITUDE.values; lon=s.LONGITUDE.values
mlat=111320.; mlon=111320*np.cos(np.radians(43.07))
def rc(t,la,lo): c,r=~t*(lo,la); return int(r),int(c)
# pixel sizes in m
pxw=twc.a*mlon; pyw=-twc.e*mlat; pxd=tdem.a*mlon; pyd=-tdem.e*mlat
print("px m",pxw,pyw,pxd,pyd)
def share(mask,t,px,py,R):
    out=[]
    ry=int(R/py)+1; rx=int(R/px)+1
    yy,xx=np.mgrid[-ry:ry+1,-rx:rx+1]; disk=(yy*py)**2+(xx*px)**2<=R*R
    for la,lo in zip(lat,lon):
        r,c=rc(t,la,lo); sub=mask[r-ry:r+ry+1,c-rx:c+rx+1]
        out.append(sub[disk].mean())
    return np.array(out)
F={}
for R in (100,300,1000):
    F[f"built_{R}"]=share(wc==50,twc,pxw,pyw,R); F[f"tree_{R}"]=share(wc==10,twc,pxw,pyw,R)
    F[f"grass_{R}"]=share(np.isin(wc,[30,40]),twc,pxw,pyw,R); F[f"water_{R}"]=share(wc==80,twc,pxw,pyw,R)
F["water_3000"]=share(wc==80,twc,pxw,pyw,3000)
# distance to large water (lakes): label water bodies, keep > 1 km2
lab,n=ndimage.label(wc==80); sizes=ndimage.sum(np.ones_like(lab),lab,range(1,n+1))*pxw*pyw
big=np.isin(lab,1+np.where(sizes>1e6)[0])
dist=ndimage.distance_transform_edt(~big,sampling=(pyw,pxw))
F["dist_lake_m"]=np.array([dist[rc(twc,la,lo)] for la,lo in zip(lat,lon)])
e=np.array([dem[rc(tdem,la,lo)] for la,lo in zip(lat,lon)]); F["elev_m"]=e
for R in (300,1000,2000):
    k=int(R/pxd); m=ndimage.uniform_filter(dem,size=2*k+1,mode="nearest")
    F[f"tpi_{R}"]=e-np.array([m[rc(tdem,la,lo)] for la,lo in zip(lat,lon)])
F["height_above_lake_m"]=e-259.5
gy,gx=np.gradient(dem,pyd,pxd); sl=np.hypot(gx,gy); F["slope"]=np.array([ndimage.uniform_filter(sl,9)[rc(tdem,la,lo)] for la,lo in zip(lat,lon)])
F["dist_downtown_km"]=np.hypot((lat-43.0747)*mlat,(lon+89.3841)*mlon)/1000
F["x_km"]=(lon-lon.mean())*mlon/1000; F["y_km"]=(lat-lat.mean())*mlat/1000
d=pd.DataFrame(F); d.insert(0,"SID",s.SID); d.to_csv("pole_inputs.csv",index=False); print(d.describe().T[["mean","std","min","max"]])
