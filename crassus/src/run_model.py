"""
Run a model and record its cut.
===============================

Model 1 is terrain only: ``--logistic 0``.
Model 2 adds the logistic terms: ``--logistic 1``.
Model 3 lives in ``adversarial.py`` and builds on the cut produced here.

Every run writes its parameters alongside its result, so a result can never be
separated from the configuration that produced it.
"""

import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs
import mincut
import terrain as terr
from guard import assert_sealed


def load_grids(scale="regional"):
    if scale == "regional":
        tpath = os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz")
        hpath = os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz")
    else:
        tpath = os.path.join(cfg.DERIVED_DIR, "terrain_isthmus_10m.npz")
        hpath = os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz")
    t = dict(np.load(tpath, allow_pickle=False))
    h = dict(np.load(hpath, allow_pickle=False))
    return t, h


def grid_origin(t):
    tr = t["transform"]
    return float(tr[2]), float(tr[5])


def to_wgs84(rows, cols, res, origin):
    from pyproj import Transformer
    e0, n0 = origin
    east = e0 + (cols + 0.5) * res
    north = n0 - (rows + 0.5) * res
    tf = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    lon, lat = tf.transform(east, north)
    return np.asarray(lon), np.asarray(lat), east, north


def write_geojson(path, lon, lat, props):
    feature = {
        "type": "Feature",
        "properties": props,
        "geometry": {
            "type": "LineString",
            "coordinates": [[round(float(a), 6), round(float(b), 6)]
                            for a, b in zip(lon, lat)],
        },
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"type": "FeatureCollection", "features": [feature]}, fh,
                  indent=1)


def run(scale="regional", scenario=None, logistic_weight=0.0,
        a_impassable=None, connectivity=8, tag=None, quiet=False,
        anchor_northing=None, season=None, shaping_weight=0.0,
        cost_model=None, hold_days=None):
    assert_sealed("model run")

    t0 = time.time()
    t, h = load_grids(scale)
    res = float(t["res"])
    origin = grid_origin(t)

    surf = costs.build_surfaces(t, h, scenario=scenario,
                                logistic_weight=logistic_weight,
                                a_impassable=a_impassable,
                                season=season,
                                shaping_weight=shaping_weight,
                                cost_model=cost_model, hold_days=hold_days)
    land = surf["land"]
    sea = surf["sea"]

    anchor_rc = mincut.anchor_cell(t, res, origin, northing=anchor_northing)
    anchor_row = anchor_rc[0]
    coast, west, east = terr.coastal_terminals(sea, land, anchor_row)

    if not quiet:
        print(f"  scenario={surf['scenario']}  season={surf['season']}  "
              f"logistic={logistic_weight}  shaping={shaping_weight}  "
              f"A_imp={a_impassable or cfg.A_IMPASSABLE}  conn={connectivity}")
        print(f"  cost model={surf['cost_model']}  "
              f"hold={surf['hold_days']} days")
        print(f"  land {land.sum():,}  wetland {surf['wetland'].sum():,}  "
              f"terminals W{west.sum()} E{east.sum()}  anchor row {anchor_row}")
        print(f"  A: median {np.nanmedian(surf['A'][land]):.2f}  "
              f"free cells {np.mean(surf['sufficiency'][land] >= 0.99) * 100:.1f}%")

    result = mincut.solve_cut(surf["B"], land, west, east, res,
                              connectivity=connectivity)
    ok, _ = mincut.separates(result["rows"], result["cols"], land,
                             anchor_rc, land.shape,
                             connectivity=connectivity)
    m = mincut.measure(result, surf)
    m["separates_anchor"] = bool(ok)
    m["runtime_s"] = round(time.time() - t0, 1)

    lon, lat, east_m, north_m = to_wgs84(result["rows"], result["cols"], res,
                                         origin)
    m["west_terminus"] = [round(float(lon[0]), 5), round(float(lat[0]), 5)]
    m["east_terminus"] = [round(float(lon[-1]), 5), round(float(lat[-1]), 5)]

    params = {
        "scale": scale, "resolution_m": res,
        "scenario": surf["scenario"], "logistic_weight": logistic_weight,
        "a_impassable": a_impassable or cfg.A_IMPASSABLE,
        "connectivity": connectivity,
        "season": surf["season"], "shaping_weight": shaping_weight,
        "cost_model": surf["cost_model"], "hold_days": surf["hold_days"],
        "a_weights": cfg.A_WEIGHTS, "l_weights": cfg.L_WEIGHTS,
        "a_free": cfg.A_FREE, "a_scale": cfg.A_SCALE,
        "b_garrison": cfg.B_GARRISON,
    }

    tag = tag or f"{scale}_{surf['scenario']}_L{logistic_weight:g}"
    outdir = os.path.join(cfg.RESULTS_DIR, tag)
    os.makedirs(outdir, exist_ok=True)

    write_geojson(os.path.join(outdir, "cut.geojson"), lon, lat,
                  {"tag": tag, **{k: v for k, v in m.items()
                                  if k != "smoothed"}})
    np.savez_compressed(
        os.path.join(outdir, "cut.npz"),
        rows=result["rows"], cols=result["cols"],
        east=east_m, north=north_m, lon=lon, lat=lat,
        sufficiency=surf["sufficiency"][result["rows"], result["cols"]],
        A=surf["A"][result["rows"], result["cols"]],
        B=surf["B"][result["rows"], result["cols"]],
    )
    summary = {k: v for k, v in m.items() if k != "smoothed"}
    with open(os.path.join(outdir, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump({"params": params, "result": summary}, fh, indent=1)

    if not quiet:
        print(f"  cost {m['cost']:,.0f}   "
              f"L1 {m['L1_km']:.1f} km (raw {m['L1_raw_km']:.1f})   "
              f"L2 {m['L2_km']:.1f} km   L2_hard {m['L2_hard_km']:.1f} km")
        print(f"  mean sufficiency {m['mean_sufficiency']:.2f}   "
              f"free fraction {m['frac_free'] * 100:.0f}%   "
              f"separates anchor: {ok}")
        print(f"  W {m['west_terminus']}  ->  E {m['east_terminus']}   "
              f"[{m['runtime_s']}s]")
        print(f"  wrote {outdir}")

    return {"result": result, "surfaces": surf, "measure": m,
            "params": params, "outdir": outdir, "terrain": t,
            "origin": origin, "anchor_rc": anchor_rc}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scale", default="regional",
                    choices=["regional", "isthmus"])
    ap.add_argument("--scenario", default=None)
    ap.add_argument("--logistic", type=float, default=0.0)
    ap.add_argument("--a-impassable", type=float, default=None)
    ap.add_argument("--connectivity", type=int, default=8, choices=[4, 8])
    ap.add_argument("--tag", default=None)
    ap.add_argument("--cost-model", default=None,
                    choices=["notional", "mandays"])
    ap.add_argument("--hold-days", type=int, default=None)
    ap.add_argument("--season", default=None,
                    choices=list(cfg.SEASON_PROFILES.keys()))
    ap.add_argument("--shaping", type=float, default=0.0,
                    help="Weight on the consequence-of-breach field. 0 is the "
                         "symmetric blocking model.")
    ap.add_argument("--anchor-lat", type=float, default=None,
                    help="Assert a containment area reaching this latitude, "
                         "forcing the cut north of it. Used for the "
                         "conditional analyses; omit for the unconstrained "
                         "model. NOTE: the constraint is a constant-NORTHING "
                         "grid row, not a constant-latitude line. Calabria "
                         "lies far east of the UTM 32N central meridian, so a "
                         "row spans about 12 km of northing across the AOI "
                         "and the same row is roughly 0.03 degrees further "
                         "south at the isthmus than at the given longitude. "
                         "The constraint is well defined and monotone; only "
                         "the label is approximate.")
    args = ap.parse_args()

    anchor_northing = None
    if args.anchor_lat is not None:
        from pyproj import Transformer
        tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
        _, anchor_northing = tf.transform(cfg.CONTAINMENT_ANCHOR_WGS84[0],
                                          args.anchor_lat)

    run(scale=args.scale, scenario=args.scenario,
        logistic_weight=args.logistic, a_impassable=args.a_impassable,
        connectivity=args.connectivity, tag=args.tag,
        anchor_northing=anchor_northing, season=args.season,
        shaping_weight=args.shaping, cost_model=args.cost_model,
        hold_days=args.hold_days)


if __name__ == "__main__":
    main()
