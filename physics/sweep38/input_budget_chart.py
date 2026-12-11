import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R=json.load(open("results/physics/sweep38/input_budget.json"))["results"]
names={"Street ponding (7 sensors)":"Street ponding\n7 sensors","River gauges (23)":"River levels\n23 gauges","Tidal street sensors (23)":"Tidal flooding\n23 sensors","Storm surge marks (855, baseline)":"Storm surge marks\n(tide gauge only)","Street flooding at house walls (16)":"Flooding at house walls\n16 marks","Street wind, tunnel case (105 points)":"Street wind\n104 tunnel points","Fire spread, Almeda (1 fire)":"Fire spread\nAlmeda only","Heat, street sensors (7 cities)":"Street heat\n7 cities","Hurricane track, 24 h":"Hurricane track\n24 h ahead","Hurricane track, 72 h":"Hurricane track\n72 h ahead","Ground movement vs GPS (34 stations)":"Ground movement\n34 GPS stations"}
R=[r for r in R if r["model"] in names][::-1]
BLUE,GREY,INK,SEC="#257de0","#c2c2c2","#191919","#666666"
fig,ax=plt.subplots(figsize=(10,8.2),dpi=160); fig.patch.set_facecolor("white")
for i,r in enumerate(R):
    a=100*r["share"]; b=100*min(1-r["share"],r["obs_share"])
    ax.barh(i,a,color=BLUE,height=0.55,edgecolor="white",linewidth=2); ax.barh(i,b,left=a,color=GREY,height=0.55,edgecolor="white",linewidth=2)
    v="INPUTS FIRST" if r["verdict"]=="inputs first" else "not the inputs"
    ax.text(103,i,f"{a:.0f} %  {v}",va="center",ha="left",fontsize=10.5,color=INK,fontweight="bold" if r["verdict"]=="inputs first" else "normal")
ax.axvline(50,color=INK,lw=1,ls=(0,(4,3))); ax.text(51.5,len(R)-0.42,"above 50 %: fix inputs before physics",ha="left",va="bottom",fontsize=9.5,color=INK)
ax.set_yticks(range(len(R))); ax.set_yticklabels([names[r["model"]] for r in R],fontsize=10.5,color=INK); ax.set_xlim(0,100); ax.set_ylim(-0.6,len(R)-0.1)
ax.set_xticks([0,25,50,75,100]); ax.set_xticklabels(["0","25","50","75","100 %"],color=SEC); ax.xaxis.grid(True,color="#e7e7e7"); ax.set_axisbelow(True)
for s in ("top","right","left"): ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color("#e7e7e7"); ax.tick_params(length=0)
ax.set_xlabel("Share of each model's squared miss",color=SEC,fontsize=10.5)
fig.suptitle("How much of each model's miss could its inputs alone produce?",x=0.02,ha="left",fontsize=15,fontweight="bold",color=INK,y=0.985)
fig.text(0.02,0.938,"Blue: known uncertainty in the inputs (ground height, rain, flow, roughness, datum, start position ...), 2,000 random draws.\nGrey: the measurement's own error. Everything left over needs a change to the model itself.",fontsize=10,color=SEC,ha="left",va="top")
fig.text(0.02,0.012,"First-order check from sensitivities measured in paired engine runs, not full engine reruns. Several spreads are assumed (roughness 25 %, wind tunnel probe 2 mm,\nfire fuel moisture 2 points). Fire is one fire. Sea-level rise and compound flooding have no run to test. Ground: stated radar noise (7 mm/yr) is 3x the actual scatter.",fontsize=8.5,color=SEC,ha="left",va="bottom")
h=[plt.Rectangle((0,0),1,1,color=BLUE),plt.Rectangle((0,0),1,1,color=GREY)]; ax.legend(h,["input uncertainty","measurement error"],loc="lower right",bbox_to_anchor=(1.0,0.14),frameon=False,fontsize=10)
fig.subplots_adjust(left=0.2,right=0.72,top=0.86,bottom=0.13)
fig.savefig("physics/figures/p38_input_budget.png",facecolor="white")
