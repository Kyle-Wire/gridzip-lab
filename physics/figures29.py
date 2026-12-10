"""Protocol 29 chart: error vs bed deficit at the 23 DEV gauges. python physics/figures29.py /tmp/c2/c2-sites.json out.png"""
import json, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = json.load(open(sys.argv[1]))
fig, ax = plt.subplots(figsize=(8, 5.4), dpi=150)
for s in S:
    c = '#d97706' if s['bridge'] else '#2b6cb0'
    ax.scatter(s['deficit'], s['error'], s=36 + 60 * s['D3_10'], color=c, edgecolor='k', lw=0.5, zorder=3)
    ab = {'Rhode Island': 'RI', 'New Hampshire': 'NH', 'Virginia': 'VA', 'Kentucky': 'KY', 'New York': 'NY', 'Colorado': 'CO', 'Missouri': 'MO', 'Idaho': 'ID', 'West Virginia': 'WV'}
    if s['state'] in ab: ax.annotate(ab[s['state']], (s['deficit'], s['error']), xytext=(4, 3), textcoords='offset points', fontsize=7)
ax.axhline(0, color='k', lw=0.7); ax.axvline(0, color='#666', lw=0.7, ls='--')
ax.axhspan(-0.3, 0.3, color='#16a34a', alpha=0.08)
ax.set_xlabel("bed deficit (m): model's lowest bed at the gauge − lowest level USGS measured there\n(> 0: the measured river ran below the model's bed)")
ax.set_ylabel('model − measured level at high flows (m), RT-3 A')
ax.set_title('Flood cycle 2 triage (Protocol 29): where the bed is too high, the model reads high\nSpearman ρ 0.74 (p 5e-5), 23 DEV gauges', fontsize=10)
ax.scatter([], [], color='#d97706', edgecolor='k', label='road bridge just above the gauge'); ax.scatter([], [], color='#2b6cb0', edgecolor='k', label='no bridge')
ax.legend(fontsize=8, loc='upper left')
fig.text(0.01, 0.005, 'Dot size = BED-3 flight-day depth (0.1 Q2). Green band ±0.30 m. RI (+3.7 m) likely a structure. DEV data only.', fontsize=7, color='#555')
fig.tight_layout(); fig.savefig(sys.argv[2])
