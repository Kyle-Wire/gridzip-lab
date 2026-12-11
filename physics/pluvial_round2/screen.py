"""Protocol-style screen of the pluvial round-2 baseline (FloodSim benchmarks/pluvial FASTLOOP A3): 10 FloodNet
sensors, storm 2025-10-30, today's model. One row per sensor, one storm: no groups, so this is the row test and
only very large rank correlations can show (n = 10; n = 7 once the three sensors on never-wet cells are set aside).
Run from the repo root: python physics/pluvial_round2/screen.py"""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from physlib import scan, causal
here = os.path.dirname(__file__)
R = list(csv.DictReader(open(os.path.join(here, 'rows.csv'))))
f = lambda r, k: float(r[k]) if r[k] != '' else np.nan
out = {}
for label, rows in [('all10', R), ('valid7', [r for r in R if r['never_wet'] == '0'])]:
    y = np.array([f(r, 'model_in') - f(r, 'sensor_in') for r in rows])
    X = {
        'rain_peak_1h': [f(r, 'rain1h_in') for r in rows], 'rain_peak_10min': [f(r, 'rain10_inhr') for r in rows], 'rain_total': [f(r, 'rain_in') for r in rows],
        'nearest_inlet_dist': [f(r, 'near_dist_m') for r in rows], 'nearest_pipe_D': [f(r, 'near_D_m') for r in rows], 'outlet_pipe_D': [f(r, 'out_D_m') for r in rows],
        'inlets_within_100m': [f(r, 'inlets100') for r in rows], 'nodes_surcharged': [f(r, 'nodes_surch') for r in rows], 'nearest_surcharge_s': [f(r, 'near_surch_s') for r in rows],
        'street_grade': [f(r, 'grade_pct') for r in rows], 'street_angle': [f(r, 'angle_deg') for r in rows], 'sensor_above_low_point': [f(r, 'lowpt_in') for r in rows],
        'share_to_network': [f(r, 'to_net_m3') / f(r, 'rain_m3') for r in rows], 'share_out_edges': [f(r, 'edge_out_m3') / f(r, 'rain_m3') for r in rows],
        'sensor_measured': [f(r, 'sensor_in') for r in rows],
    }
    if label == 'valid7':
        X.update({'terrain_hold': [f(r, 'hold_in') for r in rows], 'above_spill': [f(r, 'above_spill_in') for r in rows], 'contrib_area': [f(r, 'contrib_m2') for r in rows],
                  'contrib_per_inlet100': [f(r, 'contrib_m2') / f(r, 'inlets100') for r in rows], 'pool_area': [f(r, 'pool_m2') for r in rows]})
    X = {k: np.array(v) for k, v in X.items()}
    t = scan.screen(y, X, n_perm=4999, seed=31)
    out[label] = {'n': len(y), 'median_abs_miss_in': float(np.median(np.abs(y))), 'bias_in': float(np.mean(y)), 'table': t}
    print(label, 'n', len(y), 'median |miss|', round(float(np.median(np.abs(y))), 2), 'bias', round(float(np.mean(y)), 2))
    print(t if isinstance(t, str) else json.dumps(t, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))[:3000])
json.dump(out, open(os.path.join(here, 'screen.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
