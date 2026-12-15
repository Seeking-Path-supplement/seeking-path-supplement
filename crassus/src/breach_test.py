"""
Where does the line actually get forced?
========================================

The narrative supplies an outcome: the line was broken, and the war moved up
the Ionian side afterwards. Three things follow, none of which requires the
length of the works to be known.

  1. The barrier was not extreme. It could be forced at all.
  2. Its length and placement did not let Crassus mass immediately at the
     breach, though he could eventually.
  3. It was weaker in the east than in the west.

Point 3 is a prediction the model can be tested against, and the test is
independent of every hold-out variable. For each candidate, the attacker's
cheapest routes are recomputed with the barrier in place at the strength the
model says it was built to, and the crossing point is located as a fraction of
the way from the Tyrrhenian to the Ionian terminus.

A model that reproduces an eastern breach without having been told about one
is making a real out-of-sample prediction. A model whose breach falls in the
west is contradicted by the outcome, however cheap its line.

Circularity check
-----------------
The shaping surface *derives* an east-west asymmetry from terrain, so a shaped
run predicting an eastern breach is only weak evidence. The informative runs are
the unshaped ones: if a symmetric blocking model also puts the weak point in
the east, that asymmetry is in the landscape rather than in the assumption.
Both are reported.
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
import mincut
from guard import assert_sealed

N_ROUTES = 6


def regions(rows, cols, land, anchor_rc):
    """Containment region south of the line, and the northern edge."""
    struct = ndimage.generate_binary_structure(2, 1)
    blocked = land.copy()
    blocked[rows, cols] = False
    lab, _ = ndimage.label(blocked, structure=struct)
    south = lab == lab[anchor_rc[0], anchor_rc[1]]

    north = np.zeros_like(land)
    north[0, :] = land[0, :]
    if not north.any():
        north[:20, :] = land[:20, :]
    return south, north


def breach_position(routes, rows, cols, east, north_m, res):
    """Where each route crosses the line, as a fraction west to east."""
    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(east),
                                                  np.diff(north_m)))])
    total = max(d[-1], 1e-9)
    line = np.column_stack([rows, cols]).astype(np.float64)

    out = []
    for route in routes:
        pts = np.column_stack([route["rows"], route["cols"]]).astype(np.float64)
        step = max(1, pts.shape[0] // 600)
        pts = pts[::step]
        dist = np.sqrt(((pts[:, None, :] - line[None, ::max(1, line.shape[0] // 600), :]) ** 2).sum(-1))
        j = int(np.argmin(dist.min(axis=0)))
        idx = min(int(j * max(1, line.shape[0] // 600)), d.size - 1)
        out.append({"fraction": float(d[idx] / total),
                    "km_along": float(d[idx] / 1000.0),
                    "cost": route["cost"]})
    return out


def run(tag, shaping_weight, season, cost_model, hold_days):
    assert_sealed("breach test")
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    h = dict(np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    origin = (float(tr[2]), float(tr[5]))

    surf = costs.build_surfaces(t, h, logistic_weight=1.0, season=season,
                               shaping_weight=shaping_weight,
                               cost_model=cost_model, hold_days=hold_days)
    land = surf["land"]

    cut = np.load(os.path.join(cfg.RESULTS_DIR, tag, "cut.npz"))
    rows, cols = cut["rows"], cut["cols"]
    anchor_rc = mincut.anchor_cell(t, res, origin)
    south, north = regions(rows, cols, land, anchor_rc)

    # The barrier resists in proportion to what was invested in it: a cell the
    # model says was heavily worked is hard to force, a cell left to the terrain
    # is only as hard as the terrain.
    b_line = surf["B"][rows, cols]
    finite = b_line[np.isfinite(b_line)]
    scale = np.percentile(finite, 90) if finite.size else 1.0
    barrier = np.zeros_like(surf["A"])
    barrier[rows, cols] = cfg.A_IMPASSABLE * np.clip(b_line / max(scale, 1e-9),
                                                     0.0, 3.0)

    routes = adv.attacker_routes(surf["A"], land, south, north, res,
                                 barrier_cost=barrier, n_routes=N_ROUTES)
    if not routes:
        print(f"  {tag}: no attacker route found")
        return None

    pos = breach_position(routes, rows, cols, cut["east"], cut["north"], res)
    fr = np.array([p["fraction"] for p in pos])
    return {"tag": tag, "shaping": shaping_weight, "season": season,
            "n_routes": len(routes),
            "mean_fraction": float(fr.mean()),
            "median_fraction": float(np.median(fr)),
            "cheapest_fraction": float(pos[int(np.argmin([p["cost"]
                                                          for p in pos]))]["fraction"]),
            "east_of_midpoint": int(np.sum(fr > 0.5)),
            "positions": pos}


def main():
    jobs = [
        ("m2_unconstrained", 0.0, "annual", "notional", None),
        ("md90_unconstrained", 0.0, "winter", "mandays", 90),
        ("m4_shaping_catanzaro", 1.0, "annual", "notional", None),
        ("m2_anchor38.83", 0.0, "annual", "notional", None),
        ("m1_unconstrained", 0.0, "annual", "notional", None),
    ]
    out = []
    print(f"{'candidate':26s} {'shape':>6s} {'routes':>7s} "
          f"{'mean pos':>9s} {'cheapest':>9s} {'east of mid':>12s}")
    for tag, shp, season, cm, hd in jobs:
        r = run(tag, shp, season, cm, hd)
        if r is None:
            continue
        out.append(r)
        print(f"{tag:26s} {shp:6.1f} {r['n_routes']:7d} "
              f"{r['mean_fraction']:9.2f} {r['cheapest_fraction']:9.2f} "
              f"{r['east_of_midpoint']:>7d}/{r['n_routes']}")
    print("\nposition 0.00 = Tyrrhenian terminus, 1.00 = Ionian terminus")
    path = os.path.join(cfg.RESULTS_DIR, "breach_test.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
