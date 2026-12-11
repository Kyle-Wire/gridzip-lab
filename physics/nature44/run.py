"""Protocol 44N: run the compressor passes on the nature error table.
Usage: python -m physics.nature44.run results/physics/nature44/table.json results/physics/nature44/result.json"""
import json, sys
import numpy as np
from physlib import scan, causal

T = json.load(open(sys.argv[1])); rows = T["rows"]; tags = {k: v["tag"] for k, v in T["tags"].items()}
names = [k for k in tags if k in rows[0]]
out = {"n_rows": len(rows), "places": sorted({r["place"] for r in rows}), "outcomes": {}}


def table(yk):
    rr = [r for r in rows if r[yk] is not None]
    return np.array([r[yk] for r in rr]), {k: np.array([r[k] for r in rr], float) for k in names}, np.array([r["place"] for r in rr])


for yk in ["miss", "omit", "commit", "signed"]:
    y, X, g = table(yk); s = scan.screen(y, X, g, n_perm=999, seed=0)
    o = {"n": len(y), "typical": float(np.median(np.abs(y))), "screen": s["signals"]}
    if yk == "miss":
        o["graph"] = causal.graph(y, X, g, top=10, n_perm=199)
        o["gain"] = {k: causal.gain_forecast(y, X[k], g) for k in names}
        o["bma"] = causal.bma(y, X, g, top=12)
        nl = {k: X[k] for k in names if tags[k] != "SCENE"}; o["ceiling_no_lidar"] = scan.ceiling(y, nl, g)
        o["ceiling_all"] = scan.ceiling(y, X, g); o["ceiling_photo"] = scan.ceiling(y, {k: X[k] for k in names if tags[k] == "PHOTO"}, g)
        o["structure"] = scan.structure(y - y.mean(), groups=g)
        o["mde_between"] = causal.mde(len(set(g)), 0); o["mde_within"] = causal.mde(len(y), len(set(g)))
    out["outcomes"][yk] = o
    print("\n==", yk, "n", len(y), "typical", round(o["typical"], 3))
    for k, v in sorted(s["signals"].items(), key=lambda kv: kv[1]["fam_p"])[:12]:
        print("  %-20s %-6s rho_b %s rho_w %s fam_p %.3f" % (k, tags[k], None if v.get("rho_between") is None else round(v["rho_between"], 2), None if v.get("rho_within") is None else round(v["rho_within"], 2), v["fam_p"]))
json.dump(out, open(sys.argv[2], "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))
m = out["outcomes"]["miss"]
print("\ngraph:", json.dumps(m["graph"], default=str)[:1500])
print("\ngain:", {k: (round(v["share"], 3), round(v["lo"], 3), round(v["hi"], 3)) for k, v in sorted(m["gain"].items(), key=lambda kv: -kv[1]["share"])[:10]})
print("\nbma:", json.dumps(m["bma"], default=str)[:1200])
print("\nceilings:", m["ceiling_photo"], m["ceiling_no_lidar"], m["ceiling_all"]); print("structure", json.dumps(m["structure"], default=str)[:600]); print("mde", m["mde_between"], m["mde_within"])
