import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C=pd.read_csv('results/physics/heatc3/exp008_cities.csv'); F=1.8
fig,ax=plt.subplots(1,2,figsize=(13,5.6),dpi=150)
a=ax[0]; a.scatter(C.dB*100,C.obs*F,s=60,color='#3b6fb6')
for r in C.itertuples(): a.annotate(r.city,(r.dB*100,r.obs*F),xytext=(5,4),textcoords='offset points',fontsize=9)
a.set_xlabel('Built cover within 50 m: sensors minus airport anchor (percentage points)'); a.set_ylabel('Observed night contrast, streets minus anchor (°F)')
a.set_title('Pre-registered test: FAIL\nSpearman rho 0.26 (needed 0.6); Birmingham not among the 3 greenest',fontsize=11)
a.axhline(0,color='#999',lw=.8); a.grid(alpha=.25)
a.text(0.98,0.03,'Amsterdam: positions given to ~1 km in the source,\nso its 50 m cover is unreliable',transform=a.transAxes,fontsize=8,color='#a33',ha='right')
b=ax[1]; x=C.sensor_built50*100
b.scatter(x,C.obs*F,s=60,color='#222',label='observed'); b.scatter(x,C.model*F,s=60,facecolor='none',edgecolor='#d9682b',lw=1.6,label='model (c3f)')
for r in C.itertuples(): b.plot([r.sensor_built50*100]*2,[r.obs*F,r.model*F],color='#bbb',lw=.8,zorder=0); b.annotate(r.city,(r.sensor_built50*100,r.obs*F),xytext=(5,4),textcoords='offset points',fontsize=9)
xx=np.linspace(15,75,10)
for col,c,lab in (('obs','#222','observed'),('model','#d9682b','model')):
    p=np.polyfit(C.sensor_built50*100,C[col]*F,1); b.plot(xx,np.polyval(p,xx),color=c,lw=1.2,ls='--'); 
    b.text(xx[-1],np.polyval(p,xx[-1]),f' {p[0]*10:.2f} °F per 10 pts',color=c,fontsize=9,va='center')
b.set_xlabel('Built cover within 50 m of the street sensors, city mean (%)'); b.set_ylabel('Night contrast (°F)')
b.set_title('After the test (not pre-registered): sensor surroundings alone\nobserved rises about twice as steeply as the model',fontsize=11)
b.axhline(0,color='#999',lw=.8); b.grid(alpha=.25); b.legend(loc='upper left',fontsize=9); b.set_xlim(12,85)
fig.text(0.01,0.005,'HeatSim/EXP-2026-008, gridzip-lab Protocol 49H. 11 FAIRUrbTemp networks (spent DEV data), nights 0-5 h local. ESA WorldCover 2021 10 m.',fontsize=8,color='#555')
fig.tight_layout(rect=(0,0.03,1,1)); fig.savefig('/mnt/project-files/heat-model-cycle2/07-exp008-sensor-settings.png')
