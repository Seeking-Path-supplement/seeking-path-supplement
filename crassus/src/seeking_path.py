"""
How a commander with scouts would actually have found the line.
===============================================================

Every earlier model here optimised globally: see the whole province at once,
find the minimum. Crassus could not do that. He had scouts reporting a sector at
a time, locals describing one valley at a time, and no way to evaluate the whole
alignment against alternatives he had never seen.

So this does not optimise. It walks.

    stand somewhere plausible on one coast
    look as far as a scout sees
    take the best natural continuation from there
    hold a general heading toward the far sea
    accept a dug link when the ground gives out
    do not go back and redo it
    stop at the water

That is a different class of algorithm, and it has a property least-cost paths
lack: it *cannot* produce a line that steps between unrelated cells which happen
to score well, because it never sees them at the same time. The wandering that
made the earlier output indefensible on the ground is structurally impossible
here.

Iteration
---------
A commander does not survey once. He makes a rough reconnaissance, finds where
it is awkward, and sends the scouts back to look closer at those sectors. So the
walk runs several passes with a shrinking scout radius, each confined near the
previous line. That is refinement with memory of the difficult parts — still
local, still without global knowledge.

Ensemble
--------
One walk is one commander's judgement. Run it many times with the weights
jittered and the start point free along the coast, and the spread of the results
is the hypothesis: not "the line ran here" but "a procedure like this puts the
line here, this often, with this much scatter". The density is the deliverable.

Parameters, all three of them
-----------------------------
    scout radius        how far ahead a report reaches
    barrier threshold   what counts as ground that already stops movement
    heading weight      how hard progress toward the far sea is pressed

Fewer than any model it replaces.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import barrier_chain as bc
import config as cfg
from guard import assert_sealed

SCOUT_PASSES_M = (5000.0, 2500.0, 1200.0)   # coarse recon, then closer looks
CONFINE_M = (None, 4000.0, 2000.0)          # each pass stays near the last
BARRIER_M = 12.0                            # provisional; swept in the ensemble
HEADING_W = 1.6                             # metres of digging per metre gained
N_BEARINGS = 25
BEARING_SPAN = np.radians(150.0)            # cannot march backwards
MAX_STEPS = 200


def segment(p, q, res):
    """Cells along the straight line from p to q, as row/col arrays."""
    n = max(2, int(round(np.hypot(q[0] - p[0], q[1] - p[1]))))
    rr = np.linspace(p[0], q[0], n).round().astype(int)
    cc = np.linspace(p[1], q[1], n).round().astype(int)
    return rr, cc


def scout(pos, obs, land, res, scout_m, barrier_m, confine=None):
    """What a scout sent out from here can report.

    The first version scored straight legs between chosen points, and that made
    following a barrier impossible: a ravine is a curve, a five kilometre chord
    is not, and the chord crosses ravines instead of running along them. The dug
    fraction then sat near three quarters whatever the weights were, because the
    walk was measuring the background rate of obstructed ground rather than any
    ability to use it.

    So the scout works the way a scout works: from where he stands he finds, for
    every point on the rim of his range, the way there that needs least digging.
    That is a Dijkstra over a small window, not over the province — local
    knowledge, bounded by how far a report reaches.

    Returns the accumulated digging to each reachable cell in the window, and
    the predecessor array needed to walk the chosen route back.
    """
    from scipy import sparse
    from scipy.sparse import csgraph

    h, w = land.shape
    k = int(round(scout_m / res))
    r0, r1 = max(0, pos[0] - k), min(h, pos[0] + k + 1)
    c0, c1 = max(0, pos[1] - k), min(w, pos[1] + k + 1)

    sub_land = land[r0:r1, c0:c1].copy()
    if confine is not None:
        sub_land &= confine[r0:r1, c0:c1]
    sub_obs = obs[r0:r1, c0:c1]
    if not sub_land.any():
        return None

    # A metre along ground that already stops movement costs almost nothing.
    # A metre across open ground has to be dug.
    per_m = np.where(sub_obs >= barrier_m, 0.05, 1.0).astype(np.float32)
    per_m[~sub_land] = np.inf

    hh, ww = sub_land.shape
    node = np.full((hh, ww), -1, dtype=np.int64)
    idx = np.flatnonzero(sub_land.ravel())
    node.ravel()[idx] = np.arange(idx.size)
    rows, cols, data = [], [], []
    for dr, dc in ((0, 1), (1, 0), (1, 1), (1, -1)):
        step_len = res * float(np.hypot(dr, dc))
        a = node[max(0, -dr):hh - max(0, dr), max(0, -dc):ww - max(0, dc)]
        b = node[max(0, dr):hh - max(0, -dr), max(0, dc):ww - max(0, -dc)]
        pa = per_m[max(0, -dr):hh - max(0, dr), max(0, -dc):ww - max(0, dc)]
        pb = per_m[max(0, dr):hh - max(0, -dr), max(0, dc):ww - max(0, -dc)]
        ok = (a >= 0) & (b >= 0) & np.isfinite(pa) & np.isfinite(pb)
        if not ok.any():
            continue
        rows.append(a[ok])
        cols.append(b[ok])
        data.append(0.5 * (pa[ok] + pb[ok]) * step_len)
    if not rows:
        return None
    g = sparse.coo_matrix(
        (np.concatenate(data),
         (np.concatenate(rows), np.concatenate(cols))),
        shape=(idx.size, idx.size)).tocsr()

    src = node[pos[0] - r0, pos[1] - c0]
    if src < 0:
        return None
    dist, pred = csgraph.dijkstra(g, directed=False, indices=int(src),
                                 return_predecessors=True)
    return {"dist": dist, "pred": pred, "node": node, "idx": idx,
            "off": (r0, c0), "shape": (hh, ww)}


def walk(start, obs, land, east_coast, res, rng, scout_m, barrier_m,
         heading_w, confine=None, to_east=None):
    """One commander's traverse, coast to coast.

    Progress is measured against the far SEA, not against a point on it. The
    first version aimed every walk at the centroid of the eastern coastline, so
    they all landed within a kilometre of each other and the agreement was
    manufactured rather than found. Where the line reaches the water has to be
    an output, so the heading term uses the distance to the nearest eastern
    coast cell instead.
    """
    h, w = land.shape
    step = max(2, int(round(scout_m / res)))
    pos = np.array(start, dtype=float)
    if to_east is None:
        to_east = ndimage.distance_transform_edt(~east_coast, sampling=res)

    tr, tc = np.nonzero(east_coast)
    heading = np.arctan2(tc.mean() - pos[1], -(tr.mean() - pos[0]))
    path = [tuple(np.round(pos).astype(int))]
    dug = []

    for _ in range(MAX_STEPS):
        cur = np.round(pos).astype(int)
        if east_coast[np.clip(cur[0], 0, h - 1), np.clip(cur[1], 0, w - 1)]:
            break
        d_now = float(to_east[cur[0], cur[1]])
        if d_now < 0.5 * scout_m:
            break

        rep = scout(cur, obs, land, res, scout_m, barrier_m, confine)
        if rep is None:
            break
        r0, c0 = rep["off"]
        hh, ww = rep["shape"]
        rr, cc = np.divmod(rep["idx"], ww)
        reach = np.isfinite(rep["dist"])
        # Only the rim of the scout's range, and only forward.
        rad = np.hypot(rr + r0 - cur[0], cc + c0 - cur[1]) * res
        bear = np.arctan2((cc + c0) - cur[1], -((rr + r0) - cur[0]))
        db = np.abs(np.arctan2(np.sin(bear - heading), np.cos(bear - heading)))
        cand = reach & (rad > 0.6 * scout_m) & (db <= BEARING_SPAN / 2)
        if not cand.any():
            break
        d_new = to_east[rr + r0, cc + c0]
        gain = d_now - d_new
        score = rep["dist"] - heading_w * gain
        score = np.where(cand, score, np.inf)
        score = score + rng.normal(0.0, 0.10 * scout_m, size=score.shape)
        j = int(np.argmin(score))

        # Walk the scout's actual route, which follows the ground.
        leg = []
        cur_n = j
        while cur_n >= 0:
            leg.append(int(rep["idx"][cur_n]))
            cur_n = int(rep["pred"][cur_n])
        leg.reverse()
        lr, lc = np.divmod(np.array(leg), ww)
        for a, b in zip(lr + r0, lc + c0):
            path.append((int(a), int(b)))
        dug.append(float(rep["dist"][j]))
        pos = np.array([lr[-1] + r0, lc[-1] + c0], dtype=float)
        heading = np.arctan2(pos[1] - cur[1], -(pos[0] - cur[0]))

    return np.array(path), float(np.sum(dug))


def iterated(start, obs, land, east_coast, res, rng, barrier_m, heading_w,
             to_east=None):
    """Rough reconnaissance, then closer looks at what was awkward."""
    confine = None
    path, dug = None, None
    for scout, near in zip(SCOUT_PASSES_M, CONFINE_M):
        if near is not None and path is not None:
            seed = np.zeros(land.shape, dtype=bool)
            rr, cc = [], []
            for i in range(len(path) - 1):
                a, b = segment(path[i], path[i + 1], res)
                rr.append(a)
                cc.append(b)
            seed[np.concatenate(rr), np.concatenate(cc)] = True
            confine = ndimage.binary_dilation(
                seed, structure=np.ones((3, 3), bool),
                iterations=int(round(near / res)))
        path, dug = walk(start, obs, land, east_coast, res, rng, scout,
                         barrier_m, heading_w, confine=confine,
                         to_east=to_east)
        if path.shape[0] < 3:
            break
    return path, dug


def main():
    assert_sealed("seeking path")
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    land = t["land"]
    z = np.nan_to_num(t["elev"], nan=0.0).astype(np.float32)

    print("  measuring directional obstruction ...")
    obs = bc.directional_obstruction(z, res)

    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)

    # Start free along the Tyrrhenian near Vibo; the endpoint is an indication,
    # not a claim, so the walk may begin anywhere within a stretch of coast.
    ve, vn = tf.transform(16.100, 38.676)
    vr = int(round((n0 - vn) / res))
    vc = int(round((ve - e0) / res))
    west = t["coast_west"].copy()
    band = np.zeros_like(west)
    span = int(round(12000.0 / res))
    band[max(0, vr - span):vr + span] = True
    starts = np.argwhere(west & band)
    print(f"  {len(starts)} possible starting points on the Tyrrhenian, "
          f"within 12 km of Vibo")

    east = t["coast_east"].copy()
    east_band = np.zeros_like(east)
    east_band[max(0, vr - 40 * span // 12):vr + 40 * span // 12] = True
    east = east & east_band

    rng = np.random.default_rng(cfg.NULL_SEED)
    density = np.zeros(land.shape, dtype=np.int32)
    results = []
    n_runs = 120
    print(f"  running {n_runs} traverses ...")
    for i in range(n_runs):
        s = starts[rng.integers(len(starts))]
        bm = BARRIER_M * rng.uniform(0.7, 1.4)
        hw = HEADING_W * rng.uniform(0.7, 1.4)
        path, dug = iterated(tuple(s), obs, land, east, res, rng, bm, hw)
        if path.shape[0] < 4:
            continue
        rr, cc = [], []
        for k in range(len(path) - 1):
            a, b = segment(path[k], path[k + 1], res)
            rr.append(a)
            cc.append(b)
        rr = np.concatenate(rr)
        cc = np.concatenate(cc)
        density[rr, cc] += 1
        lon, lat = tb.transform(e0 + (cc + 0.5) * res, n0 - (rr + 0.5) * res)
        length = float(np.sum(np.hypot(np.diff(cc), np.diff(rr)))) * res / 1000
        results.append({"digging_km": dug / 1000.0, "length_km": length,
                        "end_lat": float(lat[-1]), "end_lon": float(lon[-1]),
                        "start_lat": float(lat[0]), "start_lon": float(lon[0])})

    if not results:
        print("  no traverse reached the far coast")
        return

    dig = np.array([r["digging_km"] for r in results])
    ln = np.array([r["length_km"] for r in results])
    endlat = np.array([r["end_lat"] for r in results])
    endlon = np.array([r["end_lon"] for r in results])

    print(f"\n  {len(results)} of {n_runs} traverses reached the Ionian\n")
    print(f"  line length     median {np.median(ln):5.1f} km   "
          f"range {ln.min():.1f} - {ln.max():.1f}")
    print(f"  digging         median {np.median(dig):5.1f} km   "
          f"range {dig.min():.1f} - {dig.max():.1f}")
    print(f"  eastern landfall  {np.median(endlat):.4f} N "
          f"{np.median(endlon):.4f} E   "
          f"spread {endlat.std() * 111:.1f} km north-south")

    np.savez_compressed(
        os.path.join(cfg.DERIVED_DIR, "seeking_density.npz"),
        density=density, res=np.float32(res), origin=np.array([e0, n0]))
    with open(os.path.join(cfg.RESULTS_DIR, "seeking_path.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"n": len(results), "runs": results,
                   "params": {"scout_passes_m": list(SCOUT_PASSES_M),
                              "barrier_m": BARRIER_M,
                              "heading_w": HEADING_W}}, fh, indent=1)
    print(f"\n  wrote {cfg.RESULTS_DIR}/seeking_path.json")


if __name__ == "__main__":
    main()
