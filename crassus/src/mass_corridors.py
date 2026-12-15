"""
Where can a mass army actually go north? Map that first.
========================================================

Every model so far has asked where a barrier is cheapest and then checked what
it happened to close. That is backwards. A commander does not survey the whole
peninsula for economical ditch alignments; he learns — by observation, from
locals, from scouts, and in this case from an enemy who had marched the length
of the province in the other direction — which ways a large force can move. Then
he blocks those.

So this module computes only the first half of the problem, and deliberately
knows nothing about any barrier: given a force of tens of thousands with
baggage, animals and a daily water requirement, which corridors lead from the
southern toe to the north?

Think of it as water. Spartacus is water trying to run north. Before you can
place a dam you have to know where the streams are.

What constrains a mass army, as opposed to a column of soldiers
--------------------------------------------------------------
    gradient        baggage and animals turn steep ground into a halt long
                    before infantry would be stopped
    roughness       broken ground disperses a column and destroys its rate
    altitude        height costs forage, water and time, and in winter more
    wetland         a marsh will take wagons and not give them back
    water           a force this size must drink daily, so routes far from
                    water are not routes at all

Nothing here is calibrated against a barrier, a length, or a hypothesis about
where the line ran. The output is a set of corridors and, more usefully, the
places where they converge — because a corridor that can be avoided is not
worth blocking, and one that every route must use is worth almost any price.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adversarial as adv
import config as cfg
import costs
from guard import assert_sealed

# A mass army with baggage, not a marching column of regulars.
SLOPE_HALT_DEG = 22.0        # baggage and animals stop well below infantry
ALTITUDE_FREE_M = 400.0      # below this, height costs nothing extra
ALTITUDE_HARD_M = 1200.0     # above this, forage and water fail in winter
WATER_NEED_M = 4000.0        # a force this size must reach water daily
N_CORRIDORS = 16
DIVERSIFY_M = 4000.0         # corridors must be genuinely distinct routes

SOUTH_LAT_MAX = 38.30        # the containment area: the toe around Rhegium


def movement_cost(terrain, hydro, scenario=None, season="winter"):
    """Cost for a mass army with baggage to cross each cell."""
    scenario = cfg.PALEO_DEFAULT if scenario is None else scenario
    elev = terrain["elev"]
    slope = terrain["slope"]
    rugged = terrain["ruggedness"]
    res = float(terrain["res"])

    sea, land, wetland = costs.apply_scenario(elev, terrain["sea"],
                                              terrain["land"], scenario)
    channel, _ = costs.seasonal_discharge(hydro["catchment"], land, season)

    z = np.nan_to_num(elev, nan=0.0)

    f_slope = np.clip(slope / SLOPE_HALT_DEG, 0.0, 1.0) ** 1.5
    f_rough = np.clip(rugged / cfg.RUGGEDNESS_FULL_M, 0.0, 1.0)
    f_alt = np.clip((z - ALTITUDE_FREE_M)
                    / (ALTITUDE_HARD_M - ALTITUDE_FREE_M), 0.0, 1.0)

    # Water is a requirement, not a preference: distance to the nearest
    # watercourse, saturating at the point where a daily march cannot reach it.
    d_water = ndimage.distance_transform_edt(~channel, sampling=res)
    f_water = np.clip(d_water / WATER_NEED_M, 0.0, 1.0)

    cost = (1.0
            + 6.0 * f_slope
            + 2.0 * f_rough
            + 2.0 * f_alt
            + 2.0 * f_water)
    # Marsh will take wagons and not give them back.
    cost = np.where(wetland, cost + 8.0, cost)
    cost = cost.astype(np.float32)
    cost[~land] = np.inf
    return cost, land, wetland, channel


def main():
    assert_sealed("mass-army corridor mapping")
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    h = dict(np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])

    cost, land, wetland, channel = movement_cost(t, h)
    print(f"  land {land.sum():,}  wetland {wetland.sum():,}  "
          f"median movement cost {np.nanmedian(cost[land]):.2f}")

    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    _, n_south = tf.transform(15.90, SOUTH_LAT_MAX)
    row_south = int(round((n0 - n_south) / res))
    south = np.zeros_like(land)
    south[row_south:, :] = land[row_south:, :]
    north = np.zeros_like(land)
    north[0, :] = land[0, :]
    print(f"  origin: the toe south of {SOUTH_LAT_MAX} N "
          f"({south.sum():,} cells); target: the northern edge")

    density, traced = convergence(cost, land, res, (e0, n0))

    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)

    # Per band of latitude, how wide is the total passable frontage the
    # corridors occupy? The narrowest bands are where a barrier is cheapest and
    # least avoidable.
    print("\n  northbound corridor traffic by latitude band")
    print(f"  {'lat':>7} {'corridors':>10} {'total front':>12} "
          f"{'widest single':>14}")
    bands = []
    for row0 in range(0, land.shape[0], int(round(5000.0 / res))):
        row1 = min(row0 + int(round(5000.0 / res)), land.shape[0])
        sl = density[row0:row1]
        if not (sl > 0).any():
            continue
        cols_used = (sl > 0).any(axis=0)
        n_used = int(cols_used.sum())
        lab, nseg = ndimage.label(cols_used)
        widest = max((int((lab == i).sum()) for i in range(1, nseg + 1)),
                     default=0)
        n_routes_here = int(sl.max())
        conc = float(np.percentile(sl[sl > 0], 99)) if (sl > 0).any() else 0.0
        _, lat = tb.transform(e0 + land.shape[1] * res / 2,
                              n0 - (row0 + row1) / 2 * res)
        bands.append({"lat": lat, "corridors": n_routes_here,
                      "concentration": conc,
                      "front_km": n_used * res / 1000.0,
                      "widest_km": widest * res / 1000.0,
                      "row0": row0, "row1": row1})
        print(f"  {lat:7.3f} {n_routes_here:10d} "
              f"{n_used * res / 1000.0:9.1f} km {widest * res / 1000.0:11.1f} km")

    live = [b for b in bands if b["corridors"] >= max(3, traced // 20)]
    live.sort(key=lambda b: b["front_km"])
    print("\n  narrowest bands that still carry most of the traffic")
    print("  (these are where a barrier is cheapest and hardest to avoid)")
    for b in live[:6]:
        print(f"    {b['lat']:.3f} N  total frontage {b['front_km']:.1f} km  "
              f"in {b['corridors']} corridors")

    out = {"n_traced": traced, "bands": bands,
           "narrowest": live[:6],
           "assumptions": {"slope_halt_deg": SLOPE_HALT_DEG,
                           "altitude_hard_m": ALTITUDE_HARD_M,
                           "water_need_m": WATER_NEED_M,
                           "paleo_scenario": cfg.PALEO_DEFAULT,
                           "season": "winter"}}
    path = os.path.join(cfg.RESULTS_DIR, "mass_corridors.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    np.savez_compressed(
        os.path.join(cfg.DERIVED_DIR, "mass_corridor_density.npz"),
        density=density, res=np.float32(res), origin=np.array([e0, n0]))
    print(f"\n  wrote {path}")



# ── Genuine convergence, without artificial diversification ──────

def convergence(cost, land, res, origin, n_sources=600):
    """Where do northbound routes actually merge?

    The k-diverse-paths approach was the wrong tool. Pushing routes apart with
    penalties guarantees they do not share ground, so it can measure how wide a
    band the traffic occupies but never where the traffic concentrates — and
    concentration is the whole question, because a passage that can be walked
    round is not worth blocking.

    So: one Dijkstra from the northern edge over the whole surface, then trace
    the optimal route north from many separate starting points in the south by
    following predecessors. Every trace is a true least-cost route for the force
    that starts there, no penalty is applied to anything, and where the terrain
    forces routes together they merge on their own.
    """
    import mincut
    from scipy import sparse
    from scipy.sparse import csgraph

    rows, cols, data, node, idx, n = mincut.build_graph(
        cost.astype(np.float32), land, res,
        connectivity=cfg.ATTACKER_CONNECTIVITY)

    north = np.zeros_like(land)
    north[0, :] = land[0, :]
    dst = node[north & land]
    dst = dst[dst >= 0].astype(np.int32)

    rows = np.concatenate([rows, np.full(dst.size, n, dtype=np.int32)])
    cols = np.concatenate([cols, dst])
    data = np.concatenate([data, np.full(dst.size, 1e-12)])
    g = sparse.coo_matrix((data, (rows, cols)),
                          shape=(n + 1, n + 1)).tocsr()
    del rows, cols, data

    print("  one Dijkstra from the northern edge ...")
    dist, pred = csgraph.dijkstra(g, directed=False, indices=n,
                                 return_predecessors=True)

    e0, n0 = origin
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    _, n_south = tf.transform(15.90, SOUTH_LAT_MAX)
    row_south = int(round((n0 - n_south) / res))

    south_cells = np.flatnonzero(land[row_south:].ravel())
    if south_cells.size == 0:
        raise RuntimeError("no land in the southern origin region")
    rng = np.random.default_rng(cfg.NULL_SEED)
    pick = rng.choice(south_cells, size=min(n_sources, south_cells.size),
                      replace=False)
    w = land.shape[1]
    density = np.zeros(land.shape, dtype=np.int32)
    traced = 0
    for flat in pick:
        r = row_south + flat // w
        c = flat % w
        nd = node[r, c]
        if nd < 0 or not np.isfinite(dist[nd]):
            continue
        cur = int(nd)
        while cur != n and cur >= 0:
            fr = idx[cur]
            density.ravel()[fr] += 1
            cur = int(pred[cur])
        traced += 1
    print(f"  traced {traced} routes from separate southern starting points")
    return density, traced

if __name__ == "__main__":
    main()
