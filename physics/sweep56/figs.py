import json, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
O="/mnt/project-files/compressor-56/"; INK,MUTE="#1d232b","#5b6573"; CM=plt.get_cmap("RdBu_r")
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":12,"axes.titleweight":"bold"})
p=pd.read_csv("/mnt/project-files/heat-house-overlooks/exp164_poles.csv"); s=pd.read_csv("sites_tiles.csv"); d=p.merge(s,on="SID")
wc=np.load("wc.npy"); twc,_=pickle.load(open("tf.pkl","rb")); ext=[twc.c,twc.c+wc.shape[1]*twc.a,twc.f+wc.shape[0]*twc.e,twc.f]
st=6; w=wc[::st,::st]; base=np.full(w.shape+(3,),0.97); base[w==50]=(0.80,0.80,0.80); base[w==10]=(0.80,0.90,0.80); base[np.isin(w,[30,40])]=(0.95,0.95,0.86); base[w==80]=(0.62,0.78,0.92)
fig,axs=plt.subplots(1,2,figsize=(14,5.4))
for ax,win,title in ((axs[0],"night","Night, 1-5 AM"),(axs[1],"afternoon","Afternoon, noon-5 PM")):
    t=d[d.window==win]; miss=(t.local_K-t.measured_K)*1.8
    ax.imshow(base,extent=ext,interpolation="nearest"); v=1.5
    sc=ax.scatter(t.LONGITUDE,t.LATITUDE,c=miss,cmap=CM,norm=TwoSlopeNorm(0,-v,v),s=46,ec=INK,lw=0.5,zorder=4)
    ax.set_xlim(-89.62,-89.2); ax.set_ylim(42.93,43.25); ax.set_aspect(1/np.cos(np.radians(43.1))); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title)
    cb=fig.colorbar(sc,ax=ax,shrink=0.75,pad=0.01); cb.set_label("Miss vs the area's average, °F (red = model too warm)"); cb.outline.set_visible(False)
axs[0].text(0.01,0.01,"Lakes blue, built grey, trees green, lawns/fields cream (ESA WorldCover 2021)",transform=axs[0].transAxes,fontsize=8.5,color=MUTE,va="bottom")
fig.suptitle("Madison 2016 street poles (116, practice data): where HeatSim's local differences are wrong",fontweight="bold",fontsize=13)
fig.text(0.01,0.01,"Each dot = one pole, its July-Aug 2016 average difference from its 10 km tile, model (HeatSim local physics, EXP-164) minus measured. Practice data (spent). Model = modelled; measured = UW-Madison WSC loggers, CC BY 4.0.",fontsize=8.5,color=MUTE)
fig.savefig(O+"01-madison-miss-map.png",dpi=110,bbox_inches="tight"); plt.close(fig)
# response ratios
z=json.load(open("/tmp/cz/out/madison_size.json"))
fig,axs=plt.subplots(1,2,figsize=(13,5.2))
lab={"built":"Buildings and pavement","tree":"Trees","water":"Lakes"}
for ax,win,title in ((axs[0],"night","Night"),(axs[1],"afternoon","Afternoon")):
    r=z[win]["ratio_300m"]; ks=["built","tree","water"]; y=np.arange(len(ks))
    mo=[r[k]["model_slope"]*1.8 for k in ks]; ob=[r[k]["obs_slope"]*1.8 for k in ks]
    ax.barh(y+0.18,ob,0.34,color="#3b3f46",label="Measured"); ax.barh(y-0.18,mo,0.34,color="#e07b39",label="HeatSim")
    ax.axvline(0,color=MUTE,lw=0.8); ax.set_yticks(y,[lab[k] for k in ks]); ax.set_title(title)
    ax.set_xlabel("°F warmer than open lawn/field, per typical step up in that cover (within 300 m)")
    for s_ in ("top","right"): ax.spines[s_].set_visible(False)
axs[0].legend(frameon=False,loc="lower right")
fig.suptitle("How much each surface changes street air temperature: model vs measured (Madison 2016 practice)",fontweight="bold")
fig.text(0.01,-0.02,"Within-tile slopes with the other two covers held fixed; lawns/fields are the baseline. Step = one standard deviation of that cover's share across poles. 90 % ranges in the write-up.",fontsize=8.5,color=MUTE)
fig.tight_layout(); fig.savefig(O+"02-madison-surface-effects.png",dpi=110,bbox_inches="tight"); plt.close(fig)
# planted scoreboard
pt=json.load(open("/home/user/gridzip-lab/results/physics/sweep56/planted_topo.json"))["rates"]
pats=["N noise","P1 hot spot","P2 hot + cold spot","P3 gradient","P4 ring"]; tools=["topology","local scan","Moran (structure)","screen x,y","shape_screen x,y"]
nice={"topology":"Topology (new, tested)","local scan":"Hot-spot scan (new, simple)","Moran (structure)":"Neighbour check (existing)","screen x,y":"Position screen (existing)","shape_screen x,y":"Any-shape position screen (existing)"}
M=np.array([[pt[p][t] for p in pats] for t in tools])*100
fig,ax=plt.subplots(figsize=(11,4.6)); im=ax.imshow(M,cmap="Greens",vmin=0,vmax=100,aspect="auto")
for i in range(len(tools)):
    for j in range(len(pats)): ax.text(j,i,f"{M[i,j]:.0f}%",ha="center",va="center",color="white" if M[i,j]>55 else INK,fontsize=11,fontweight="bold" if (i==1 and j==2) else None)
ax.set_xticks(range(len(pats)),["Pure noise\n(should be ~5 %)","One hot patch","A hot and a cold patch","Smooth gradient","Ring"]); ax.set_yticks(range(len(tools)),[nice[t] for t in tools])
ax.set_title("How often each check finds a pattern we planted in made-up misses (200 tries each)")
fig.text(0.01,-0.04,"Made-up data: 300 points in 6 places, unit noise, pattern size as written in Protocol 56 before the run. Topology was kept only if it beat every existing check by 20 points somewhere: it did not.",fontsize=8.5,color=MUTE)
fig.savefig(O+"03-planted-pattern-scoreboard.png",dpi=110,bbox_inches="tight"); plt.close(fig)
print("ok")
