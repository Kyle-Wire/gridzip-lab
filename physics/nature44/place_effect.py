"""Protocol 44N: what the place effect (recall left after the crown size x height mix) travels with. 14 places, so
only a rank correlation near 0.74 or above can be told from chance (causal.mde); everything is printed anyway.
Usage: python -m physics.nature44.place_effect <table.json> <sizeclass.json> <out.json>"""
import json, sys
import numpy as np
from scipy.stats import spearmanr
from physlib import scan

T = json.load(open(sys.argv[1])); S = json.load(open(sys.argv[2])); tags = T["tags"]
places = sorted(S); resid = np.array([S[p]["recall"] - S[p]["recall_from_mix"] for p in places])
names = [k for k in tags if k in T["rows"][0]]
X = {k: np.array([np.median([r[k] for r in T["rows"] if r["place"] == p and r["tree_share"] > 0.02]) for p in places]) for k in names}
s = scan.screen(resid, X, None, n_perm=4999, seed=0)["signals"]
out = {"places": places, "resid": resid.tolist(), "X": {k: v.tolist() for k, v in X.items()}, "screen": s}
json.dump(out, open(sys.argv[3], "w"), indent=1)
for k, v in sorted(s.items(), key=lambda kv: kv[1]["p"])[:12]: print("%-22s %-6s rho %+.2f p %.3f fam_p %.3f" % (k, tags[k]["tag"], v["rho"], v["p"], v["fam_p"]))
print({p: round(float(r), 2) for p, r in zip(places, resid)})
for k in ["ndvi_gap", "bright_gap", "tex_gap", "nir_texture", "bright", "ndvi_plant", "sun_el", "colour_dist", "train_dist_km", "gap_years", "doy_from_solstice"]:
    print(k, {p[:6]: round(float(x), 2) for p, x in zip(places, X[k])})
