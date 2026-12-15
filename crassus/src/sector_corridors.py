"""
The sector test: corridors at 10 m, in two weather states, plus a re-solve.
==========================================================================

Three questions, kept apart.

  routes       Enumerate every northbound corridor across the whole sector, at
               10 m, without aiming at the predicted breach. Measure what each
               could carry and where it meets the line.
  weather      Rank the corridors by breakout value under normal conditions and
               under snow at night. The test is not whether snow moves the
               ranking but WHICH corridor gains most, and whether it is the one
               the coarse model already named.
  robustness   Re-solve the cut inside the sector on the 10 m surface. If the
               line moves, the corridor measurements were taken against the
               wrong line.

Run as:
    python src/sector_corridors.py routes
    python src/sector_corridors.py resolve

separately, because holding two graphs of this size at once exhausts memory.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adversarial as adv
import config as cfg
import corridors as cor
import mincut
from guard import assert_sealed

N_ROUTES = 14
BAND_KM = 3.0   # search band either side of the line
N_ROUTES_MEM = 10
RESOLVE_BAND_KM = 4.0
LINE_TAG = "md90_catanzaro"


def load(keys=None):
    """Load the sector, optionally only the fields one weather state needs.

    The full file is fifteen arrays of nine megacells. Holding all of them
    alongside a graph of the same window is what the operating system kills.
    """
    p = os.path.join(cfg.DERIVED_DIR, "sector10m", "sector.npz")
    z = np.load(p, allow_pickle=False)
    if keys is None:
        return dict(z)
    base = ["res", "origin", "land", "sea", "elev", "slope"]
    return {k: z[k] for k in base + list(keys)}


def line_on_sector(sec):
    """Map the 50 m line onto the 10 m sector grid, clipped to the window."""
    cut = np.load(os.path.join(cfg.RESULTS_DIR, LINE_TAG, "cut.npz"))
    e0, n0 = float(sec["origin"][0]), float(sec["origin"][1])
    res = float(sec["res"])
    h, w = sec["land"].shape

    cols = np.round((cut["east"] - e0) / res - 0.5).astype(int)
    rows = np.round((n0 - cut["north"]) / res - 0.5).astype(int)
    inside = (rows >= 0) & (rows < h) & (cols >= 0) & (cols < w)
    rows, cols = rows[inside], cols[inside]
    keep = np.concatenate([[True], (np.diff(rows) != 0) | (np.diff(cols) != 0)])
    return rows[keep], cols[keep], cut, inside


def densify(rows, cols):
    """Fill gaps left by the coarse-to-fine mapping so the line is connected."""
    out_r, out_c = [rows[0]], [cols[0]]
    for i in range(1, rows.size):
        dr = rows[i] - out_r[-1]
        dc = cols[i] - out_c[-1]
        n = int(max(abs(dr), abs(dc)))
        for k in range(1, n + 1):
            out_r.append(int(out_r[-1] + np.sign(dr) * (1 if k <= abs(dr) else 0)))
            out_c.append(int(out_c[-1] + np.sign(dc) * (1 if k <= abs(dc) else 0)))
    return np.array(out_r), np.array(out_c)


def extend_to_water(rows, cols, land):
    """Run the line's ends out to water on the fine grid.

    The coastline is not in the same place at 10 m as at 50 m, so a line solved
    on the coarse grid stops short of the fine grid's water and the flood fill
    simply walks around its ends. Both ends are extended along their own row
    until they reach sea or the window edge. This is closure, not a result: the
    extension is a straight run over ground the coarse solver had already
    decided was coastal.
    """
    h, w = land.shape
    r0, c0 = int(rows[0]), int(cols[0])
    west = []
    c = c0 - 1
    while c >= 0 and land[r0, c]:
        west.append((r0, c))
        c -= 1
    r1, c1 = int(rows[-1]), int(cols[-1])
    east = []
    c = c1 + 1
    while c < w and land[r1, c]:
        east.append((r1, c))
        c += 1

    if west:
        rows = np.concatenate([np.array([p[0] for p in west])[::-1], rows])
        cols = np.concatenate([np.array([p[1] for p in west])[::-1], cols])
    if east:
        rows = np.concatenate([rows, np.array([p[0] for p in east])])
        cols = np.concatenate([cols, np.array([p[1] for p in east])])
    return rows, cols, len(west), len(east)


def run_routes():
    assert_sealed("sector corridor search")
    weather_only = sys.argv[2] if len(sys.argv) > 2 else None
    suf = "normal" if (weather_only or "normal") == "normal" else "snow"
    need = [f"A_{suf}", f"width_{suf}", f"breakout_{suf}", f"suff_{suf}"]
    sec = load(need if weather_only else None)
    res = float(sec["res"])
    land = sec["land"]
    e0, n0 = float(sec["origin"][0]), float(sec["origin"][1])

    rows, cols, cut, inside = line_on_sector(sec)
    rows, cols = densify(rows, cols)
    rows, cols, nw, ne = extend_to_water(rows, cols, land)
    print(f"  line inside the sector: {rows.size:,} cells "
          f"({inside.sum()} of {inside.size} original vertices); "
          f"extended {nw * res / 1000:.2f} km west and "
          f"{ne * res / 1000:.2f} km east to reach fine-grid water")

    line_east = e0 + (cols + 0.5) * res
    line_north = n0 - (rows + 0.5) * res
    d_along = np.concatenate([[0.0],
                              np.cumsum(np.hypot(np.diff(line_east),
                                                 np.diff(line_north)))])
    total = max(d_along[-1], 1e-9)

    # South and north of the line, inside the window.
    struct = ndimage.generate_binary_structure(2, 1)
    blocked = land.copy()
    blocked[rows, cols] = False
    lab, _ = ndimage.label(blocked, structure=struct)
    south_lab = np.bincount(lab[-1, :][lab[-1, :] > 0]).argmax() if (lab[-1, :] > 0).any() else 0
    north_lab = np.bincount(lab[0, :][lab[0, :] > 0]).argmax() if (lab[0, :] > 0).any() else 0
    south = lab == south_lab
    north = lab == north_lab
    if south_lab == north_lab or not south.any() or not north.any():
        raise RuntimeError(
            "the line does not separate the sector; check that the sector and "
            "the line were built under the same paleo scenario")

    # Restrict the search to a band either side of the line. The question is
    # local -- where does a corridor meet the barrier -- and a graph over the
    # whole nine-megacell window does not fit in memory.
    on_line = np.zeros_like(land)
    on_line[rows, cols] = True
    band_cells = int(round(BAND_KM * 1000.0 / res))
    band = ndimage.binary_dilation(on_line, structure=np.ones((3, 3), bool),
                                   iterations=band_cells)
    land = land & band
    south = south & band
    north = north & band
    print(f"  south of the line {south.sum():,} cells, north {north.sum():,}, "
          f"band {BAND_KM:g} km either side")

    states = (weather_only,) if weather_only else ("normal", "snow_night")
    results = {}
    for weather in states:
        suffix = "normal" if weather == "normal" else "snow"
        a = sec[f"A_{suffix}"]
        width = sec[f"width_{suffix}"]
        bvalue = sec[f"breakout_{suffix}"]
        suff = sec[f"suff_{suffix}"]

        # Barrier resistance from what the terrain does NOT do at 10 m.
        barrier = np.zeros_like(a)
        barrier[rows, cols] = cfg.A_IMPASSABLE * (1.0 + 2.0 * (1.0 - suff[rows, cols]))

        print(f"  [{weather}] searching {N_ROUTES_MEM} corridors ...")
        routes = adv.attacker_routes(a, land, south, north, res,
                                     barrier_cost=barrier,
                                     n_routes=N_ROUTES_MEM,
                                     diversify_radius_m=800.0)
        del barrier

        rec = []
        for k, route in enumerate(routes, 1):
            idx, d_cross, ridx = cor.crossing_of(route, rows, cols, d_along)
            neck, med_w, min_w = cor.route_bottleneck(width, route, ridx, res,
                                                      exclude_m=600.0)
            r_east = e0 + (route["cols"] + 0.5) * res
            r_north = n0 - (route["rows"] + 0.5) * res
            bearing, reach = cor.onward_bearing(route, ridx, r_east, r_north,
                                                res, reach_km=5.0)
            # Breakout value in the neighbourhood of the crossing, not at a
            # single cell, since the assault has width.
            lo = max(0, idx - 40)
            hi = min(rows.size, idx + 40)
            bv = float(np.max(bvalue[rows[lo:hi], cols[lo:hi]]))

            rec.append({
                "route": k, "cost": route["cost"],
                "bottleneck_m": neck, "median_width_m": med_w,
                "crossing_fraction": d_cross / total,
                "crossing_km": d_cross / 1000.0,
                "crossing_lat": None, "crossing_lon": None,
                "crossing_east": float(line_east[idx]),
                "crossing_north": float(line_north[idx]),
                "crossing_elev_m": float(np.nan_to_num(sec["elev"][rows[idx],
                                                                   cols[idx]])),
                "sufficiency": float(suff[rows[idx], cols[idx]]),
                "onward_bearing": bearing,
                "onward_class": cor.bearing_class(bearing),
                "breakout_value": bv,
            })
        results[weather] = rec

    _add_lonlat(results)
    path = os.path.join(cfg.RESULTS_DIR, "sector_corridors.json")
    if weather_only is not None and os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            prev = json.load(fh)
        prev.update(results)
        results = prev
    results["_line_km"] = total / 1000.0
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=1)
    print(f"\nwrote {path}")
    if "normal" in results and "snow_night" in results:
        _report({k: v for k, v in results.items() if not k.startswith("_")},
                total)


def _add_lonlat(results):
    from pyproj import Transformer
    tf = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    for rec in results.values():
        for r in rec:
            lon, lat = tf.transform(r["crossing_east"], r["crossing_north"])
            r["crossing_lon"] = float(lon)
            r["crossing_lat"] = float(lat)


def _report(results, total):
    print(f"\n  line length inside the sector: {total / 1000:.1f} km")
    for weather, rec in results.items():
        rank = {r["route"]: i + 1 for i, r in
                enumerate(sorted(rec, key=lambda x: -x["breakout_value"]))}
        for r in rec:
            r["rank"] = rank[r["route"]]

    normal = {r["route"]: r for r in results["normal"]}
    snow = {r["route"]: r for r in results["snow_night"]}

    print(f"\n{'#':>2} {'neck':>8} {'at':>6} {'elev':>7} {'suff':>6} "
          f"{'out':>5} {'bv nor':>7} {'bv snow':>8} {'rank n':>7} "
          f"{'rank s':>7} {'gain':>6}")
    rows_out = []
    for k in sorted(normal):
        n, s = normal[k], snow.get(k)
        if s is None:
            continue
        gain = n["rank"] - s["rank"]
        rows_out.append((gain, k, n, s))
        print(f"{k:2d} {n['bottleneck_m']:6.0f} m {n['crossing_fraction']:6.2f} "
              f"{n['crossing_elev_m']:5.0f} m {n['sufficiency']:6.2f} "
              f"{n['onward_class']:>5} {n['breakout_value']:7.3f} "
              f"{s['breakout_value']:8.3f} {n['rank']:7d} {s['rank']:7d} "
              f"{gain:+6d}")

    rows_out.sort(reverse=True)
    print("\n  corridors gaining most in relative rank from normal to "
          "snow at night:")
    for gain, k, n, s in rows_out[:4]:
        print(f"    route {k}: {gain:+d} places, at "
              f"{n['crossing_lat']:.4f}N {n['crossing_lon']:.4f}E, "
              f"{n['crossing_elev_m']:.0f} m, neck {n['bottleneck_m']:.0f} m, "
              f"suff {n['sufficiency']:.2f}, out {n['onward_class']}")


def run_resolve():
    """Re-solve the cut inside the sector on the 10 m surface."""
    assert_sealed("sector re-solve")
    import costs
    import terrain as terr

    sec = load(["A_normal", "suff_normal"])
    res = float(sec["res"])
    land = sec["land"]
    sea = sec["sea"]
    e0, n0 = float(sec["origin"][0]), float(sec["origin"][1])

    # The re-solve is confined to a corridor around the coarse line. That is a
    # memory constraint with a consequence: the test can only detect movement
    # up to the corridor half-width, so it can confirm the line stays put but
    # cannot measure how far it would go if it did not.
    rows0, cols0, _, _ = line_on_sector(sec)
    rows0, cols0 = densify(rows0, cols0)
    on_line = np.zeros_like(land)
    on_line[rows0, cols0] = True
    halo = int(round(RESOLVE_BAND_KM * 1000.0 / res))
    band = ndimage.binary_dilation(on_line, structure=np.ones((3, 3), bool),
                                   iterations=halo)
    land = land & band
    print(f"  re-solve confined to {RESOLVE_BAND_KM:g} km either side "
          f"({land.sum():,} cells)")

    suff = sec["suff_normal"]
    a = sec["A_normal"]
    slope = sec["slope"]
    zeros = np.zeros_like(a)
    b = costs.defender_cost_mandays(a, slope, zeros, np.zeros_like(land),
                                    land, suff=suff, hold_days=cfg.HOLD_DAYS)

    # Terminals are split by easting against the sector midpoint, not per row.
    # Taking the westernmost and easternmost coastal cell of each row fails
    # inside a narrow corridor: rows that meet only one coast then supply both
    # terminals a few cells apart, and the solver returns a line of zero length.
    coast = terr.coastal_land(sea, land)
    mid = coast.shape[1] // 2
    west = coast.copy()
    west[:, mid:] = False
    east = coast.copy()
    east[:, :mid] = False
    print(f"  terminals: west {west.sum()}, east {east.sum()} "
          f"(split at column {mid})")
    if west.sum() == 0 or east.sum() == 0:
        raise RuntimeError("the corridor does not reach both coasts")

    cut = mincut.solve_cut(b, land, west, east, res,
                           connectivity=cfg.BARRIER_CONNECTIVITY)
    l1, _ = mincut.smoothed_length(cut["rows"], cut["cols"], res)
    print(f"  10 m line: {l1 / 1000:.1f} km, cost {cut['cost']:,.0f}")

    a50 = np.column_stack([rows0, cols0]).astype(np.float64)
    b10 = np.column_stack([cut["rows"], cut["cols"]]).astype(np.float64)
    step_a = max(1, a50.shape[0] // 500)
    step_b = max(1, b10.shape[0] // 500)
    d = np.sqrt(((b10[::step_b, None, :] - a50[None, ::step_a, :]) ** 2
                 ).sum(-1)).min(axis=1) * res
    print(f"  offset from the 50 m line: mean {d.mean() / 1000:.2f} km, "
          f"median {np.median(d) / 1000:.2f} km, max {d.max() / 1000:.2f} km")
    print(f"  fraction within 1 km: {np.mean(d <= 1000):.0%}, "
          f"within 2 km: {np.mean(d <= 2000):.0%}")

    from pyproj import Transformer
    tf = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    ce = e0 + (cut["cols"] + 0.5) * res
    cn = n0 - (cut["rows"] + 0.5) * res
    lon, lat = tf.transform(ce, cn)
    np.savez_compressed(
        os.path.join(cfg.RESULTS_DIR, "sector_resolve_line.npz"),
        rows=cut["rows"], cols=cut["cols"], east=ce, north=cn,
        lon=np.asarray(lon), lat=np.asarray(lat),
        sufficiency=sec["suff_normal"][cut["rows"], cut["cols"]])
    out = {"L1_km": l1 / 1000.0, "cost": cut["cost"],
           "mean_offset_km": float(d.mean() / 1000),
           "median_offset_km": float(np.median(d) / 1000),
           "max_offset_km": float(d.max() / 1000),
           "frac_within_1km": float(np.mean(d <= 1000)),
           "frac_within_2km": float(np.mean(d <= 2000)),
           "west_terminus": [float(lon[0]), float(lat[0])],
           "east_terminus": [float(lon[-1]), float(lat[-1])]}
    path = os.path.join(cfg.RESULTS_DIR, "sector_resolve.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(f"  wrote {path}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "routes"
    if mode == "resolve":
        run_resolve()
    else:
        run_routes()
