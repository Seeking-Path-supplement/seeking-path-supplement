"""
The barrier as a chain of natural features joined by the shortest digging.
=========================================================================

The cut models minimise a cost integral cell by cell. They have no notion of
following anything, so a line can step from one cell that happens to score well
to another that has nothing to do with it, and on the ground the result runs
across farmland and along ridge roads through villages instead of along a
ravine. Inspected in Google Earth it is obviously not how anyone would lay out
a barrier.

A commander works the other way round. He stands on one coast, sees that the
land is cut by ravines, rivers and scarps, asks locals, sends scouts, and looks
for a way across that uses what is already there. So the unit is not the cell.
It is the *feature*: a continuous stretch of ground that already stops
north-south movement. The line meanders along local lows — a river bed, a dry
ravine, the foot of a scarp, a pass — and the only real decision is which
features to string together and where the unavoidable digging goes.

Estimator
---------
    barrier features   connected runs of ground whose local obstruction to
                       northward movement exceeds a threshold
    gap                the shortest distance between two features
    the line           the chain from the Tyrrhenian to the Ionian that
                       minimises the TOTAL LENGTH OF GAPS

That last line is the whole model. The cost is metres of digging, not a
weighted sum of surrogates, and it is the quantity a commander would actually
have been counting.

Directional obstruction
-----------------------
What makes ground a barrier is not relief but relief *across the direction of
travel*. A valley running east-west must be descended and climbed; the same
valley running north-south is a road. The earlier surface measured depth
omnidirectionally and could not tell them apart, which is why it credited broad
rolling farmland with stopping an army.

So obstruction is measured over eight crossing directions and weighted by
|cos(theta)| from north, and the maximum is taken. A feature bending round a
mountain still counts, at the cosine of its obliquity. Narrowness is enforced
by requiring the form to close at a near baseline as well as a far one, so a
wide valley does not qualify.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

OBSTRUCTION_MIN_M = 12.0     # a feature must stop this much to count
FEATURE_MIN_CELLS = 40       # drop specks
L_NEAR_M = 150.0
L_FAR_M = 400.0
N_DIRS = 8
WINDOWS = {
    # Named windows for the conditional runs. A chain that ends up hugging a
    # window edge is cut off by it, not answering the question, so each window
    # must be wide enough to contain its own optimum.
    "isthmus": (16.00, 38.60, 16.85, 39.05),
    "catanzaro": (16.15, 38.75, 16.72, 39.02),
    "serre": (16.10, 38.62, 16.65, 38.90),
}


def _shift(a, dr, dc):
    return np.roll(np.roll(a, dr, axis=0), dc, axis=1)


def directional_obstruction(z, res, l_near=L_NEAR_M, l_far=L_FAR_M,
                            n_dirs=N_DIRS):
    """Deepest local trench in any direction, weighted by how much that
    direction blocks travel to the north. Returns metres."""
    best = np.zeros_like(z)
    kn = max(1, int(round(l_near / res)))
    kf = max(1, int(round(l_far / res)))
    for i in range(n_dirs):
        th = np.pi * i / n_dirs
        w = abs(np.cos(th))
        if w < 1e-6:
            continue
        un, ue = np.cos(th), np.sin(th)
        near = far = None
        for k in (kn, kf):
            dr, dc = int(round(-k * un)), int(round(k * ue))
            plus = _shift(z, dr, dc) - z
            minus = _shift(z, -dr, -dc) - z
            tr = np.maximum(np.minimum(plus, minus), 0.0)
            if k == kn:
                near = tr
            else:
                far = tr
        narrow = np.clip(near / np.maximum(far, 1e-3), 0.0, 1.0)
        best = np.maximum(best, far * narrow * w)
    return best.astype(np.float32)


def features(obstruction, land, min_m=OBSTRUCTION_MIN_M,
             min_cells=FEATURE_MIN_CELLS):
    """Connected stretches of ground that already stop northward movement."""
    mask = land & (obstruction >= min_m)
    lab, n = ndimage.label(mask, structure=np.ones((3, 3), bool))
    sizes = np.bincount(lab.ravel())
    keep = np.flatnonzero(sizes >= min_cells)
    keep = keep[keep > 0]
    remap = np.zeros(n + 1, dtype=np.int32)
    remap[keep] = np.arange(1, keep.size + 1, dtype=np.int32)
    return remap[lab], keep.size


def gap_graph(lab, n_features, land, res):
    """Shortest gap between every pair of neighbouring features.

    Each land cell is assigned to its nearest feature, which partitions the
    ground into territories. Where two territories meet, the sum of the two
    distances is the width of the gap between those features at that point, and
    the minimum over the shared boundary is the shortest way to join them.
    """
    dist, idx = ndimage.distance_transform_edt(lab == 0, sampling=res,
                                               return_indices=True)
    owner = lab[idx[0], idx[1]]
    owner[~land] = 0

    edges = {}
    for dr, dc in ((0, 1), (1, 0), (1, 1), (1, -1)):
        a = owner[max(0, -dr):owner.shape[0] - max(0, dr),
                  max(0, -dc):owner.shape[1] - max(0, dc)]
        b = owner[max(0, dr):owner.shape[0] - max(0, -dr),
                  max(0, dc):owner.shape[1] - max(0, -dc)]
        da = dist[max(0, -dr):dist.shape[0] - max(0, dr),
                  max(0, -dc):dist.shape[1] - max(0, dc)]
        db = dist[max(0, dr):dist.shape[0] - max(0, -dr),
                  max(0, dc):dist.shape[1] - max(0, -dc)]
        m = (a > 0) & (b > 0) & (a != b)
        if not m.any():
            continue
        ka, kb, w = a[m], b[m], (da[m] + db[m])
        lo = np.minimum(ka, kb)
        hi = np.maximum(ka, kb)
        key = lo.astype(np.int64) * (n_features + 1) + hi
        order = np.argsort(w)
        key, w = key[order], w[order]
        uniq, first = np.unique(key, return_index=True)
        for k, ww in zip(uniq, w[first]):
            if k not in edges or ww < edges[k]:
                edges[k] = float(ww)
    return edges, owner, dist


def coastal_gaps(lab, coast_west, coast_east, n_features, res):
    """How far each feature is from each sea.

    No natural barrier reaches either coast: both ends of the isthmus are flat
    coastal plain, where there is nothing to obstruct anyone. So the sea is not
    reached by contact but by digging, and that coastal stretch is part of the
    cost like any other gap. Requiring features to touch the water, as the first
    version did, simply declared no chain to exist.
    """
    out = {}
    for name, mask in (("west", coast_west), ("east", coast_east)):
        d = ndimage.distance_transform_edt(~mask, sampling=res)
        best = {}
        rr, cc = np.nonzero(lab > 0)
        vals = d[rr, cc]
        labs = lab[rr, cc]
        order = np.argsort(vals)
        for i in order:
            f = int(labs[i])
            if f not in best:
                best[f] = float(vals[i])
        out[name] = best
    return out["west"], out["east"]


def restrict(lab, land, origin, res, wgs84):
    """Keep only features inside a geographic window.

    Used to ask the conditional question -- given that the barrier is at the
    isthmus, which features chain and where must one dig -- separately from the
    unconstrained one.
    """
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    lo, la, hi, ha = wgs84
    xs, ys = tf.transform([lo, hi, lo, hi], [la, la, ha, ha])
    e0, n0 = origin
    c0 = max(0, int((min(xs) - e0) / res))
    c1 = min(land.shape[1], int((max(xs) - e0) / res))
    r0 = max(0, int((n0 - max(ys)) / res))
    r1 = min(land.shape[0], int((n0 - min(ys)) / res))
    win = np.zeros_like(land)
    win[r0:r1, c0:c1] = True
    out = np.where(win, lab, 0).astype(np.int32)
    keep = np.unique(out)
    keep = keep[keep > 0]
    remap = np.zeros(lab.max() + 1, dtype=np.int32)
    remap[keep] = np.arange(1, keep.size + 1, dtype=np.int32)
    return remap[out], keep.size, win


def main():
    assert_sealed("barrier chain")
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    land = t["land"]
    sea = t["sea"]
    z = np.nan_to_num(t["elev"], nan=0.0).astype(np.float32)

    print("  measuring directional obstruction ...")
    obs = directional_obstruction(z, res)
    print(f"    ground obstructing northward travel by >= "
          f"{OBSTRUCTION_MIN_M:g} m: {np.mean(obs[land] >= OBSTRUCTION_MIN_M) * 100:.1f}% "
          f"of land")

    lab, n = features(obs, land)
    print(f"  natural barrier features: {n:,}")

    window = None
    name = sys.argv[1] if len(sys.argv) > 1 else None
    if name in WINDOWS:
        window = WINDOWS[name]
        lab, n, win = restrict(lab, land, (e0, n0), res, window)
        land = land & win
        print(f"  restricted to '{name}' {window}: {n:,} features")

    print("  measuring gaps between them ...")
    edges, owner, dist = gap_graph(lab, n, land, res)
    print(f"    adjacent pairs: {len(edges):,}")

    cw, ce = t["coast_west"], t["coast_east"]
    if window is not None:
        cw, ce = cw & land, ce & land
    west, east = coastal_gaps(lab, cw, ce, n, res)
    nearest_w = min(west.values()) if west else float("inf")
    nearest_e = min(east.values()) if east else float("inf")
    print(f"    nearest feature to the Tyrrhenian {nearest_w / 1000:.2f} km, "
          f"to the Ionian {nearest_e / 1000:.2f} km")

    # Nodes 1..n are features; n+1 is the west sea, n+2 the east sea.
    W, E = n + 1, n + 2
    rows, cols, data = [], [], []
    for key, wgt in edges.items():
        a, b = divmod(int(key), n + 1)
        rows.append(a)
        cols.append(b)
        data.append(max(wgt, 1e-6))
    for f, w in west.items():
        rows.append(W)
        cols.append(f)
        data.append(max(w, 1e-6))
    for f, w in east.items():
        rows.append(f)
        cols.append(E)
        data.append(max(w, 1e-6))

    g = sparse.coo_matrix((data, (rows, cols)),
                          shape=(n + 3, n + 3)).tocsr()
    d, pred = csgraph.dijkstra(g, directed=False, indices=W,
                               return_predecessors=True)
    if not np.isfinite(d[E]):
        print("  no chain of natural features spans the peninsula")
        return

    chain = []
    cur = E
    while cur != W and cur >= 0:
        chain.append(int(cur))
        cur = int(pred[cur])
    chain.append(W)
    chain.reverse()
    feats = [c for c in chain if 1 <= c <= n]

    print(f"\n  cheapest chain: {len(feats)} natural features, "
          f"total digging {d[E] / 1000:.2f} km\n")

    from pyproj import Transformer
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)

    def centre(f):
        rr, cc = np.nonzero(lab == f)
        r, c = rr.mean(), cc.mean()
        lon, lat = tb.transform(e0 + (c + 0.5) * res, n0 - (r + 0.5) * res)
        return lat, lon, rr.size * res * res / 1e6

    print(f"  {'#':>2} {'feature area':>13} {'centre':>26}   gap to next")
    out = []
    for i, f in enumerate(feats):
        lat, lon, km2 = centre(f)
        gap = None
        if i + 1 < len(feats):
            a, b = min(f, feats[i + 1]), max(f, feats[i + 1])
            gap = edges.get(a * (n + 1) + b)
        elif f in east:
            gap = east[f]
        if i == 0 and f in west:
            print(f"     (from the Tyrrhenian to the first feature: "
                  f"{west[f] / 1000:.2f} km of digging)")
        rec = {"feature": f, "lat": lat, "lon": lon, "area_km2": km2,
               "gap_to_next_km": (gap / 1000.0) if gap else None}
        out.append(rec)
        gs = f"{gap / 1000:.2f} km" if gap else "-"
        print(f"  {i + 1:2d} {km2:10.2f} km2 {lat:11.4f} N {lon:9.4f} E   {gs}")

    tag = name if window else "regional"
    path = os.path.join(cfg.RESULTS_DIR, f"barrier_chain_{tag}.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"obstruction_min_m": OBSTRUCTION_MIN_M,
                   "total_digging_km": d[E] / 1000.0,
                   "chain": out}, fh, indent=1)
    print(f"\n  wrote {path}")


if __name__ == "__main__":
    main()
