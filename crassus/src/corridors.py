"""
Ways out, and which of them Crassus could not hold.
===================================================

The cut models ask where a barrier is cheapest. That is our question, not his.
His question was: which ways out of this peninsula exist, what can each of them
carry, and what does each cost me to close?

So the analysis runs the other way round here. Routes north are enumerated from
the containment area first, each is measured for what it could actually carry,
and only then is a candidate line asked how well it controls each crossing.

Capacity
--------
A route is not usable because a man can walk it. A force of tens of thousands
with baggage needs width, and the narrowest point on a route fixes what the
route can carry. Bottleneck width therefore separates the roads a commander
must hold in strength from the tracks he can merely watch — and it separates
the routes Spartacus would have avoided, because they were held, from the ones
he would have taken.

The specifying criterion
------------------------
The sources record no battle at the passage. Either the coastal ends were held
in such strength that they were not attempted, or the ground there did not
allow it. Either way the breach was interior, and it was eastern, and it
happened in winter.

That is a criterion, not a description. The line we are looking for is the one
that leaves a usable but minor eastern route weakly controlled, while its major
routes are held. A line whose weak points are all western, or whose only weak
route could not carry an army, is contradicted by the outcome.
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

# Where the breach can plausibly have been, as a fraction of the line from the
# Tyrrhenian terminus. The coastal ends are excluded because no battle at the
# passage is recorded, which argues they were held or impassable; the far
# interior is excluded because the recorded reaction was fear of a march on
# Rome, which requires the breach to open onto a route that goes somewhere.
WINDOW = (0.40, 0.60)


def corridor_width(a, land, res, max_a=None):
    """Width of traversable ground around each cell, in metres.

    Twice the distance to the nearest impassable cell: the local width of the
    corridor a column could move along without leaving usable ground.
    """
    max_a = cfg.MASS_ARMY_MAX_A if max_a is None else max_a
    passable = land & np.isfinite(a) & (a <= max_a)
    return (2.0 * ndimage.distance_transform_edt(passable, sampling=res)
            ).astype(np.float32)


def route_bottleneck(width, route, crossing_idx_in_route, res,
                     exclude_m=1000.0):
    """What the route can carry, away from the point where it forces the line.

    The strict minimum along a route is always zero: any route must cross the
    barrier, and the barrier is impassable ground by construction. It also
    passes through the odd single pinched cell, which a column steps over
    rather than being stopped by.

    So the bottleneck is the fifth percentile of width along the approach, with
    a window around the crossing removed and the coastal ends trimmed. That
    measures the sustained width of the way in, which is what fixes how large a
    force can use it.
    """
    w = width[route["rows"], route["cols"]]
    n = w.size
    keep = np.ones(n, dtype=bool)

    trim = max(1, n // 20)
    keep[:trim] = False
    keep[-trim:] = False

    if crossing_idx_in_route is not None:
        half = max(1, int(round(exclude_m / res)))
        lo = max(0, crossing_idx_in_route - half)
        hi = min(n, crossing_idx_in_route + half)
        keep[lo:hi] = False

    ww = w[keep]
    if ww.size == 0:
        ww = w
    return float(np.percentile(ww, 5)), float(np.median(ww)), float(ww.min())


def onward_bearing(route, crossing_idx_in_route, east, north, res,
                   reach_km=12.0):
    """Where the corridor beyond the line actually leads.

    Not every valley runs north. Some lead north-west onto the Tyrrhenian side
    and the road toward Campania; others lead north-east up the Ionian
    seaboard. A breach is not merely a hole in a line — it is a hole that opens
    onto one of those, and the sources say Crassus's first reaction was to fear
    a march on Rome. That reaction is evidence about the bearing of the corridor
    the breach opened, and it can be measured.

    Returns the compass bearing from the crossing to the point ``reach_km``
    further along the route on the northern side, in degrees clockwise from
    north, plus the straight-line displacement achieved.
    """
    n = route["rows"].size
    re, rn = east, north          # projected coordinates of the route itself
    i0 = int(np.clip(crossing_idx_in_route, 0, n - 1))
    # Walk northwards along the route from the crossing until the reach is met.
    target = reach_km * 1000.0
    j = i0
    while j + 1 < n and np.hypot(re[j] - re[i0], rn[j] - rn[i0]) < target:
        j += 1
    k = i0
    while k > 0 and np.hypot(re[k] - re[i0], rn[k] - rn[i0]) < target:
        k -= 1

    # Whichever end is further north is the onward direction.
    cand = j if rn[j] > rn[k] else k
    de = re[cand] - re[i0]
    dn = rn[cand] - rn[i0]
    if np.hypot(de, dn) < 1.0:
        return None, 0.0
    bearing = float((np.degrees(np.arctan2(de, dn)) + 360.0) % 360.0)
    return bearing, float(np.hypot(de, dn) / 1000.0)


def bearing_class(bearing):
    """Which way out the corridor beyond the breach actually leads.

    NW is the direction that justifies Crassus's recorded first reaction, a
    march on Rome. NE leads up the Ionian seaboard, which is where Spartacus is
    next attested. N is compatible with either.
    """
    if bearing is None:
        return "none"
    b = bearing % 360.0
    if 280.0 <= b < 340.0:
        return "NW"
    if b >= 340.0 or b < 20.0:
        return "N"
    if 20.0 <= b < 80.0:
        return "NE"
    return "lateral"


def containment(rows, cols, land, anchor_rc):
    struct = ndimage.generate_binary_structure(2, 1)
    blocked = land.copy()
    blocked[rows, cols] = False
    lab, _ = ndimage.label(blocked, structure=struct)
    return lab == lab[anchor_rc[0], anchor_rc[1]]


def northern_edge(land):
    north = np.zeros_like(land)
    north[0, :] = land[0, :]
    if not north.any():
        north[:20, :] = land[:20, :]
    return north


def crossing_of(route, rows, cols, d_along):
    """Where a route meets the line.

    Returns the index into the line, the distance along it, and the index into
    the route itself, which is what lets the bottleneck ignore the crossing.
    """
    line = np.column_stack([rows, cols]).astype(np.float64)
    pts = np.column_stack([route["rows"], route["cols"]]).astype(np.float64)
    ls = max(1, line.shape[0] // 800)
    ps = max(1, pts.shape[0] // 800)
    sub_line = line[::ls]
    sub_pts = pts[::ps]
    dist = np.sqrt(((sub_pts[:, None, :] - sub_line[None, :, :]) ** 2).sum(-1))
    i, j = np.unravel_index(int(np.argmin(dist)), dist.shape)
    idx = min(int(j) * ls, rows.size - 1)
    ridx = min(int(i) * ps, route["rows"].size - 1)
    return idx, float(d_along[idx]), ridx


def analyse(tag, season="winter", cost_model="mandays", hold_days=90,
            shaping_weight=0.0, n_routes=None):
    assert_sealed("corridor analysis")
    n_routes = cfg.CORRIDOR_N_ROUTES if n_routes is None else n_routes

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
    a = surf["A"]

    cut = np.load(os.path.join(cfg.RESULTS_DIR, tag, "cut.npz"))
    rows, cols = cut["rows"], cut["cols"]
    east_m, north_m = cut["east"], cut["north"]
    b_line = cut["B"] if "B" in cut else surf["B"][rows, cols]
    suff_line = cut["sufficiency"]

    d_along = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(east_m),
                                                        np.diff(north_m)))])
    total = max(d_along[-1], 1e-9)

    # Width is measured on the natural surface. Including the barrier would
    # make every route zero-width at the point it crosses, which is true and
    # useless.
    width = corridor_width(a, land, res)
    south = containment(rows, cols, land, mincut.anchor_cell(t, res, origin))
    north = northern_edge(land)

    # The barrier resists in proportion to what the model says was invested.
    finite = b_line[np.isfinite(b_line)]
    scale = np.percentile(finite, 90) if finite.size else 1.0
    barrier = np.zeros_like(a)
    barrier[rows, cols] = cfg.A_IMPASSABLE * np.clip(
        b_line / max(scale, 1e-9), 0.0, 3.0)

    routes = adv.attacker_routes(a, land, south, north, res,
                                 barrier_cost=barrier, n_routes=n_routes)

    e0, n0 = origin
    elev = t["elev"]

    out = []
    for k, route in enumerate(routes, 1):
        idx, d_cross, ridx = crossing_of(route, rows, cols, d_along)
        bottleneck, med_w, min_w = route_bottleneck(width, route, ridx, res)

        r_east = e0 + (route["cols"] + 0.5) * res
        r_north = n0 - (route["rows"] + 0.5) * res
        bearing, reach = onward_bearing(route, ridx, r_east, r_north, res)
        bclass = bearing_class(bearing)
        z_cross = float(np.nan_to_num(elev[rows[idx], cols[idx]], nan=0.0))
        frac = d_cross / total
        control = float(b_line[idx])
        control_pct = float((b_line < control).mean())

        if bottleneck >= cfg.CORRIDOR_MAJOR_WIDTH_M:
            klass = "major"
        elif bottleneck >= cfg.CORRIDOR_MIN_WIDTH_M:
            klass = "minor"
        else:
            klass = "impassable in bulk"

        out.append({
            "route": k, "cost": route["cost"], "class": klass,
            "bottleneck_m": bottleneck,
            "median_width_m": med_w,
            "min_width_m": min_w,
            "crossing_fraction": frac,
            "crossing_km": d_cross / 1000.0,
            "crossing_lat": float(cut["lat"][idx]),
            "crossing_lon": float(cut["lon"][idx]),
            "control_B": control,
            "control_percentile": control_pct,
            "sufficiency_at_crossing": float(suff_line[idx]),
            "onward_bearing": bearing,
            "onward_class": bclass,
            "onward_reach_km": reach,
            "crossing_elev_m": z_cross,
        })

    out.sort(key=lambda r: r["cost"])
    return {"tag": tag, "season": season, "shaping": shaping_weight,
            "routes": out}


def report(res):
    print(f"\n=== {res['tag']}  (season {res['season']}, "
          f"shaping {res['shaping']}) ===")
    print(f"{'#':>2} {'class':>18} {'neck':>7} {'at':>6} {'ctrl':>6} "
          f"{'suff':>6} {'elev':>7} {'out':>5} {'win':>4}")
    for r in res["routes"]:
        win = "*" if WINDOW[0] <= r["crossing_fraction"] <= WINDOW[1] else ""
        print(f"{r['route']:2d} {r['class']:>18} "
              f"{r['bottleneck_m']:5.0f} m {r['crossing_fraction']:6.2f} "
              f"{r['control_percentile']:6.0%} "
              f"{r['sufficiency_at_crossing']:6.2f} "
              f"{r['crossing_elev_m']:5.0f} m {r['onward_class']:>5} "
              f"{win:>4}")

    usable = [r for r in res["routes"] if r["class"] != "impassable in bulk"]
    in_window = [r for r in res["routes"]
                 if WINDOW[0] <= r["crossing_fraction"] <= WINDOW[1]]
    # The sharpened criterion: inside the central window, a corridor that can
    # carry a column, weakly held, through a section that actually had works,
    # opening onto a bearing that would explain the recorded reaction.
    match = [r for r in in_window
             if r["class"] != "impassable in bulk"
             and r["control_percentile"] < 0.5
             and r["sufficiency_at_crossing"] < 0.9
             and r["onward_class"] in ("N", "NW", "NE")]
    print(f"   usable {len(usable)}/{len(res['routes'])};  "
          f"in window {WINDOW[0]:.2f}-{WINDOW[1]:.2f}: {len(in_window)};  "
          f"matching the sharpened criterion: {len(match)}")
    for r in match:
        print(f"     -> route {r['route']} at {r['crossing_fraction']:.2f}, "
              f"{r['crossing_lat']:.4f}N {r['crossing_lon']:.4f}E, "
              f"{r['crossing_elev_m']:.0f} m, neck {r['bottleneck_m']:.0f} m, "
              f"control {r['control_percentile']:.0%}, "
              f"suff {r['sufficiency_at_crossing']:.2f}, out {r['onward_class']}")
    return len(match), len(in_window), len(usable)


def main():
    tags = sys.argv[1:] or ["md90_catanzaro", "md90_unconstrained",
                            "m1_unconstrained"]
    results = []
    summary = []
    for tag in tags:
        r = analyse(tag)
        results.append(r)
        e, w, u = report(r)
        summary.append((tag, e, w, u))

    print("\n" + "=" * 64)
    print(f"{'candidate':26s} {'usable':>7s} {'weak east':>10s} "
          f"{'weak west':>10s}")
    for tag, e, w, u in summary:
        print(f"{tag:26s} {u:7d} {e:10d} {w:10d}")
    print("\nThe outcome to match: an interior eastern breach, in winter, with "
          "no battle recorded at the passage.")

    path = os.path.join(cfg.RESULTS_DIR, "corridors.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=1)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
