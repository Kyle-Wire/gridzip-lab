"""Protocol 30 case G1: fire spread shape on square vs hex lattices vs FireSim's level set (square).

Usage: FIRESIM=<firesim checkout> python physics/gridshape/g1_fire.py <out.json>
Exact answer: ellipse with the ignition at its rear focus, head reach H cells (cell area 1 on every lattice).
"""
import heapq, json, math, os, sys
import numpy as np

H = 60.0                       # head reach in cells (square cell = 1)
HEADS = [i * 7.5 for i in range(9)]   # 0..60 deg
LBS = [1.0, 3.0, 6.0]

def ecc(lb): return math.sqrt(lb * lb - 1) / lb

def inside(x, y, th, lb):
    """points (x, y) relative to the ignition inside the exact ellipse"""
    e = ecc(lb); a = H / (1 + e); c = a * e; b = a / lb
    ct, st = math.cos(th), math.sin(th)
    u = x * ct + y * st - c; v = -x * st + y * ct
    return (u / a) ** 2 + (v / b) ** 2 <= 1.0

def dijkstra(pos, nbrs, src, th, lb, R=1.0):
    """pos: (N,2); nbrs: list of arrays of (j, dx, dy); arrival time with ellipse rates per direction"""
    e = ecc(lb); N = len(pos); t = np.full(N, np.inf); t[src] = 0.0; pq = [(0.0, src)]
    while pq:
        d, i = heapq.heappop(pq)
        if d > t[i]: continue
        if d > 1.6 * H: break
        for j, dx, dy in nbrs[i]:
            L = math.hypot(dx, dy); ang = math.atan2(dy, dx) - th
            rate = R * (1 - e) / (1 - e * math.cos(ang))
            nd = d + L / rate
            if nd < t[j]: t[j] = nd; heapq.heappush(pq, (nd, j))
    return t

def square_lattice(n, reach):
    offs = [(dx, dy) for dx in range(-reach, reach + 1) for dy in range(-reach, reach + 1)
            if (dx or dy) and math.gcd(abs(dx), abs(dy)) == 1]
    xs, ys = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1)); pos = np.c_[xs.ravel(), ys.ravel()].astype(float)
    W = 2 * n + 1; idx = lambda x, y: (y + n) * W + (x + n)
    nb = []
    for x, y in pos.astype(int):
        nb.append([(idx(x + dx, y + dy), dx, dy) for dx, dy in offs if abs(x + dx) <= n and abs(y + dy) <= n])
    return pos, nb, idx(0, 0), 1.0, len(offs)

def hex_lattice(n, ring2):
    s = math.sqrt(2 / math.sqrt(3))          # spacing so a hex cell has area 1
    ax = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    if ring2: ax += [(1, 1), (2, -1), (1, -2), (-1, -1), (-2, 1), (-1, 2)]
    m = int(n / s * 1.2) + 2
    keys = {}; pos = []
    for q in range(-2 * m, 2 * m + 1):
        for r in range(-m, m + 1):
            x = s * (q + r / 2); y = s * r * math.sqrt(3) / 2
            if abs(x) <= n and abs(y) <= n: keys[(q, r)] = len(pos); pos.append((x, y))
    pos = np.array(pos); nb = []
    for (q, r), i in keys.items():
        lst = []
        for dq, dr in ax:
            j = keys.get((q + dq, r + dr))
            if j is not None: lst.append((j, s * (dq + dr / 2), s * dr * math.sqrt(3) / 2))
        nb.append(lst)
    return pos, nb, keys[(0, 0)], 1.0, len(ax)

def score(pos, t, th, lb):
    burned = t <= H                    # time at which head reaches H with R = 1
    truth = inside(pos[:, 0], pos[:, 1], th, lb)
    inter = (burned & truth).sum(); union = (burned | truth).sum()
    return dict(area_ratio=float(burned.sum() / truth.sum()), iou=float(inter / union))

def levelset_runs(out):
    sys.path.insert(0, os.environ.get("FIRESIM", "../firesim"))
    from firesim.levelset import arrival
    n = int(H * 1.15) + 6; ny = nx = 2 * n + 1; cell = 1.0
    for lb in LBS:
        for hd in HEADS:
            th = math.radians(hd)
            a, _ = arrival(np.full((ny, nx), 1.0), th, lb, cell, [(n, n, 0, 0)], H)
            ys, xs = np.mgrid[0:ny, 0:nx]; pos = np.c_[(xs - n).ravel(), (ys - n).ravel()].astype(float)
            t = np.where(np.isfinite(a), a, np.inf).ravel()
            out.append(dict(method="FireSim level set (square)", dirs=0, lb=lb, heading=hd, **score(pos, t, th, lb)))

def main():
    out = []
    n = int(H * 1.15) + 6
    lats = {"square CA, 8 directions": square_lattice(n, 1), "square CA, 16 directions": square_lattice(n, 2),
            "hex CA, 6 directions": hex_lattice(n, False), "hex CA, 12 directions": hex_lattice(n, True)}
    for name, (pos, nb, src, _, k) in lats.items():
        for lb in LBS:
            for hd in HEADS:
                th = math.radians(hd); t = dijkstra(pos, nb, src, th, lb)
                out.append(dict(method=name, dirs=k, lb=lb, heading=hd, **score(pos, t, th, lb)))
                print(name, lb, hd, out[-1], flush=True)
    levelset_runs(out)
    json.dump(out, open(sys.argv[1], "w"), indent=1)

if __name__ == "__main__":
    main()
