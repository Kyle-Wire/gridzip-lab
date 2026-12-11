"""Nature (land-cover map) terms for the physics compressor. Protocol 44N. Written fresh for SPARC / gridzip-lab.

Each term is a number per block of a 0.6 m map. Tags say what a term may be used for:
  PHOTO  knowable from the aerial photo alone (a fix may use it)
  SCENE  built from the lidar reference (diagnosis only: never a fix input, never where lidar is missing)
  GEOM   sun geometry, estimated from the photo's own cast shadows
  PLACE  one value per place (testable only between places)
Classes: 0 water, 1 roof, 2 paved/bare, 3 tree (>= 4 m), 4 shrub (1-4 m), 5 low plants.
"""
from __future__ import annotations

import math

import numpy as np

TAGS = {}


def _tag(name, tag, what):
    TAGS[name] = {"tag": tag, "what": what}


# ------------------------------------------------------------------------------------------------ sun
def cast_shadow(h, az_deg, el_deg, cell, reach_m=40.0, lift=0.5):
    """Boolean map of cells in cast shadow of the height field h (m) for a sun at azimuth az (clockwise from
    north) and elevation el. A cell is shadowed when some cell toward the sun stands more than d tan(el) above it.
    Rows run south (image convention), columns east."""
    t = math.tan(math.radians(el_deg)); dr = -math.cos(math.radians(az_deg)); dc = math.sin(math.radians(az_deg))
    out = np.zeros(h.shape, bool); n = max(1, int(reach_m / cell)); H, W = h.shape
    for d in range(1, n + 1):
        r = int(round(d * dr)); c = int(round(d * dc))
        if r == 0 and c == 0: continue
        src = np.full(h.shape, -1e9, np.float32)
        r0, r1 = max(0, -r), min(H, H - r); c0, c1 = max(0, -c), min(W, W - c)
        src[r0:r1, c0:c1] = h[r0 + r:r1 + r, c0 + c:c1 + c]
        out |= src - d * cell * t > h + lift
    return out


def sun_from_shadows(bright, h, cell, azs=range(70, 291, 10), els=range(25, 76, 5), open_max=1.0):
    """Sun azimuth and elevation that best explain where the photo is dark, given lidar heights. Score = point
    correlation between the cast-shadow map and darkness over open cells (height < open_max). Returns
    (az, el, score, score of the runner-up direction >= 40 degrees away). NAIP has a date but no clock time;
    this recovers the sun from the picture."""
    openc = h < open_max; b = bright[openc].astype(np.float32); b = (b - b.mean()) / (b.std() + 1e-9)
    best = (None, None, -1.0); grid = {}
    for az in azs:
        for el in els:
            s = cast_shadow(h, az, el, cell)[openc]
            m = s.mean()
            sc = 0.0 if m < 1e-4 or m > 0.9 else float(-(b[s].mean()) * math.sqrt(m / (1 - m)))
            grid[(az, el)] = sc
            if sc > best[2]: best = (az, el, sc)
    far = max((v for (a, e), v in grid.items() if abs(a - best[0]) >= 40), default=0.0)
    return best[0], best[1], best[2], far


_tag("sun_el", "PLACE", "sun elevation at photo time, estimated from cast shadows (degrees)")
_tag("sun_az", "PLACE", "sun azimuth at photo time, estimated from cast shadows (degrees)")
_tag("shadow_fit", "PLACE", "how well cast shadows of the lidar heights explain the photo's dark cells")


# ------------------------------------------------------------------------------------------------ blocks
def _edge(m):
    e = np.zeros_like(m); e[1:] |= m[1:] & ~m[:-1]; e[:-1] |= m[:-1] & ~m[1:]; e[:, 1:] |= m[:, 1:] & ~m[:, :-1]; e[:, :-1] |= m[:, :-1] & ~m[:, 1:]
    return e


def _nb(m):
    n = np.zeros_like(m); n[1:] |= m[:-1]; n[:-1] |= m[1:]; n[:, 1:] |= m[:, :-1]; n[:, :-1] |= m[:, 1:]
    return n


def block_terms(naip, ndvi, lab, h, shadow, sun_el, tex):
    """Terms for one block. naip (4, n, n) uint8 RGBN, ndvi, lab (reference classes), h (m), shadow (cast-shadow
    map), tex (local near-infrared standard deviation). Returns a dict."""
    ok = lab < 6; n = max(int(ok.sum()), 1); bright = naip[:3].astype(np.float32).mean(0); nir = naip[3].astype(np.float32)
    plant = (ndvi > 0.12) & ok; tree = (lab == 3); low = (lab == 5); shrub = (lab == 4)
    o = {}
    # PHOTO
    o["bright"] = float(bright[ok].mean()) if ok.any() else 0.0
    o["dark_share"] = float((bright[ok] < 55).mean()) if ok.any() else 0.0
    o["plant_share"] = float(plant.sum() / n)
    o["ndvi_plant"] = float(ndvi[plant].mean()) if plant.sum() > 50 else 0.12
    o["ndvi_spread"] = float(ndvi[plant].std()) if plant.sum() > 50 else 0.0
    o["nir_texture"] = float(tex[plant].mean()) if plant.sum() > 50 else 0.0
    o["bright_plant_spread"] = float(bright[plant].std()) if plant.sum() > 50 else 0.0
    # SCENE
    o["tree_share"] = float(tree.sum() / n); o["low_share"] = float(low.sum() / n); o["shrub_share"] = float(shrub.sum() / n)
    o["roof_share"] = float((lab == 1).sum() / n)
    ht = h[tree].astype(np.float32) if tree.sum() > 20 else np.array([4.0], np.float32)
    o["tree_h"] = float(ht.mean()); o["tree_h_p90"] = float(np.quantile(ht, 0.9)); o["short_tree"] = float((ht < 8).mean())
    e = _edge(tree); o["crown_edge"] = float(e.sum() / max(tree.sum(), 1))
    o["edge_on_grass"] = float((e & _nb(low)).sum() / max(e.sum(), 1))
    both = tree.sum() > 50 and low.sum() > 50
    o["ndvi_gap"] = float(ndvi[tree].mean() - ndvi[low].mean()) if both else 0.0
    o["bright_gap"] = float(bright[low].mean() - bright[tree].mean()) if both else 0.0
    o["tex_gap"] = float(tex[tree].mean() - tex[low].mean()) if both else 0.0
    # GEOM
    openc = ok & (h < 1.0)
    o["cast_share"] = float(shadow[openc].mean()) if openc.sum() > 50 else 0.0
    o["shadow_len"] = float(o["tree_h"] / math.tan(math.radians(sun_el)))
    o["tree_shadow_on_open"] = float((shadow & openc & ~plant).sum() / max(tree.sum(), 1)) if tree.sum() > 20 else 0.0
    return o


for k, t, w in [
    ("bright", "PHOTO", "mean brightness"), ("dark_share", "PHOTO", "share of cells darker than 55 of 255"),
    ("plant_share", "PHOTO", "share of cells with NDVI above 0.12"), ("ndvi_plant", "PHOTO", "mean NDVI of plant cells"),
    ("ndvi_spread", "PHOTO", "spread of NDVI among plant cells"), ("nir_texture", "PHOTO", "local near-infrared roughness of plant cells"),
    ("bright_plant_spread", "PHOTO", "spread of brightness among plant cells"),
    ("tree_share", "SCENE", "reference tree cover"), ("low_share", "SCENE", "reference low-plant cover"),
    ("shrub_share", "SCENE", "reference shrub cover"), ("roof_share", "SCENE", "reference roof cover"),
    ("tree_h", "SCENE", "mean tree height (m)"), ("tree_h_p90", "SCENE", "90th percentile tree height (m)"),
    ("short_tree", "SCENE", "share of tree cells under 8 m"), ("crown_edge", "SCENE", "crown edge cells per tree cell (small crowns score high)"),
    ("edge_on_grass", "SCENE", "share of crown edge that borders low plants"),
    ("ndvi_gap", "SCENE", "tree NDVI minus low-plant NDVI"), ("bright_gap", "SCENE", "low-plant brightness minus tree brightness"),
    ("tex_gap", "SCENE", "tree roughness minus low-plant roughness"),
    ("cast_share", "GEOM", "share of open ground in cast shadow"), ("shadow_len", "GEOM", "expected tree shadow length h / tan(sun elevation) (m)"),
    ("tree_shadow_on_open", "GEOM", "cast shadow on bare open ground per tree cell (the height cue the photo offers)"),
    ("lat", "PLACE", "latitude"), ("doy_from_solstice", "PLACE", "days between photo date and 21 June"),
    ("lidar_leafoff", "PLACE", "lidar flown November to April"), ("gap_years", "PLACE", "years between lidar and photo"),
    ("lidar_density", "PLACE", "lidar points per square metre"), ("train_dist_km", "PLACE", "distance to the nearest training place"),
    ("colour_dist", "PLACE", "distance of photo band statistics from the training photos'"),
]: _tag(k, t, w)


def colour_dist(stats, train_stats):
    """Distance of one place's 8 band statistics (4 means, 4 SDs) from the cloud of training places, in units of the
    training spread per statistic (root mean square)."""
    T = np.asarray(train_stats, float); z = (np.asarray(stats, float) - T.mean(0)) / (T.std(0) + 1e-9)
    return float(np.sqrt((z ** 2).mean()))


def km(a, b):
    """Great-circle distance between (lon, lat) pairs, km."""
    la1, la2 = math.radians(a[1]), math.radians(b[1]); dl = math.radians(b[0] - a[0])
    x = math.sin((la2 - la1) / 2) ** 2 + math.cos(la1) * math.cos(la2) * math.sin(dl / 2) ** 2
    return 6371.0 * 2 * math.asin(math.sqrt(x))
