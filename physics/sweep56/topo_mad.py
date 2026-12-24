import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/user/gridzip-lab")
from physlib import residuals as R, topo as T, scan as S
out={}
for w in ("night","afternoon"):
    t=pd.read_csv(f"/tmp/cz/out/madison_{w}_shape_miss_K_tile.csv"); xy=t[["x_km","y_km"]].values; g=t.tile.values; e=t.shape_miss_K.values
    # residual after the named terms (water 1 km + grass 1 km at night; built/tree 100 m afternoon), within tile
    cols=["water_1000_dm","grass_1000_dm"] if w=="night" else ["built_100_dm","tree_100_dm"]
    A=np.column_stack([t[c] for c in cols]); e2=e-A@np.linalg.lstsq(A,e,rcond=None)[0]
    for nm,v in (("shape miss",e),("after named terms",e2)):
        b=T.blobs(v,xy,g,k=6,n_perm=999); l=T.local_scan(v,xy,g,k=6,n_perm=999); m=S.structure(v,xy,groups=g,k=8,n_perm=999)["neighbour"]
        out[f"{w}/{nm}"]=dict(topology_p=b["fam_p"],local_scan_p=l["fam_p"],moran_p=m["p"],moran_I=m["moran_I"],top=b["top"][:2])
        print(w,nm,"topo p",b["fam_p"],"scan p",l["fam_p"],"moran p",m["p"],round(m["moran_I"],3),[ (d["side"],round(d["persistence"],2),[round(x,1) for x in d["peak_xy"]]) for d in b["top"][:2]])
json.dump(out,open("/tmp/cz/out/madison_topo.json","w"),indent=1)
