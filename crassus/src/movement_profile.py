"""
Movement cost read from the terrain profile along each step.
=============================================================

The corridor model of 12 August priced a cell, not a step. A cell on a slope
cost the same whichever way the army crossed it, so a valley running east-west,
which must be descended and climbed, cost the same as one running north-south,
which is a road. Its slope term also stopped rising at 22 degrees, so a cliff
cost no more than a steep field.

Here the unit is the step between two 50 m cells, and its cost is read from the
ground the step passes over, at 10 m. A ravine is paid for by the route that
goes down into it and climbs out. It gets no separate penalty on top, because
the slope along the step already is the obstacle, and a ravine measure as well
would charge the same ground twice.

Why 10 m under a 50 m network
-----------------------------
A Calabrian fiumara is one or two 50 m cells wide. At 50 m its walls are
averaged into the cells on either side and the crossing looks gentle. Read at
10 m, the descent and the climb are there. The network stays at 50 m because
the questions it answers, where an army can go and what it must cross, are
kilometre-scale, and because a 10 m graph of the isthmus does not fit in memory.

Cost of one step
----------------
    terrain     sum over the 10 m sub-steps of  d * (1 + 6 (theta / 22)^1.5),
                theta the gradient along the sub-step in degrees. No ceiling:
                a cliff costs more than a steep field.
    logistics   altitude and distance to water, per metre, as in
                mass_corridors.py
    river       winter discharge in channel cells, per metre. A flooded
                fiumara is crossed in a few metres and is not a road.
    marsh       the paleo wetland, per metre, with its own uncertain cost

Roughness is dropped: at 10 m it is the profile itself. The cost is symmetric,
so moving up a step costs the same as moving down it; what depends on direction
is which way the ground falls across the step.

The directional obstruction measure of barrier_chain.py is not a term. It says
where ravines run, and it is used here to check the cost: where it finds a
valley across an axis, a step along that axis should be dear and a step along
the valley cheap.

    python src/movement_profile.py check
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import barrier_chain as bc
import config as cfg
import costs
import mass_corridors as mc
import terrain as terr
from guard import assert_sealed

SLOPE_WEIGHT = 6.0                     # as mass_corridors.movement_cost
SLOPE_POWER = 1.5
SLOPE_REF_DEG = mc.SLOPE_HALT_DEG      # 22: where the August term stopped rising
SLOPE_REF_SENSITIVITY = (18.0, 22.0, 28.0)
LOGISTIC_WEIGHT = 2.0                  # altitude and water, as mass_corridors
RIVER_WEIGHT = cfg.A_SCALE * cfg.A_WEIGHTS["channel"]
MARSH_COST = cfg.WETLAND_TRAVERSAL_COST
SEASON = "winter"

RES10 = 10.0
SUB = 5                                # 10 m cells per 50 m cell

# (name, d_row, d_col) for one step; north is row - 1
AXES = (("E", 0, 1), ("N", -1, 0), ("NE", -1, 1), ("NW", -1, -1))
PERPENDICULAR = {"E": "N", "N": "E", "NE": "NW", "NW": "NE"}

# The check: the Angitola mouth, the southern edge of the Sant'Eufemia plain,
# the Angitola valley and the foot of the Serre towards Curinga.
CHECK_WINDOW = (16.13, 38.68, 16.33, 38.86)   # lon0, lat0, lon1, lat1
N_PATHS = 12
# A ravine at fiumara scale: closes within 30 m and is still a trench at 80 m.
NARROW_NEAR_M = 30.0
NARROW_FAR_M = 80.0
NARROW_MIN_M = 5.0


def slope_factor(theta_deg, ref=SLOPE_REF_DEG):
    """Relative cost per metre on ground sloping theta along the step."""
    return 1.0 + SLOPE_WEIGHT * (np.asarray(theta_deg) / ref) ** SLOPE_POWER


# ── Loading ──────────────────────────────────────────────────────

def _window_rc(box, e0, n0, res):
    """Rows and columns of the 50 m grid covering a lon/lat box."""
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    es, ns = zip(*(tf.transform(lon, lat)
                   for lon in (box[0], box[2]) for lat in (box[1], box[3])))
    c0 = int(np.floor((min(es) - e0) / res))
    c1 = int(np.ceil((max(es) - e0) / res))
    r0 = int(np.floor((n0 - max(ns)) / res))
    r1 = int(np.ceil((n0 - min(ns)) / res))
    return r0, r1, c0, c1


def load_window(box, scenario=None, season=SEASON):
    """The 50 m surfaces and the aligned 10 m elevation for one window.

    Everything regional (shoreline, wetland, channels, distance to water) is
    computed on the whole 50 m grid and then cut, so the window edge does not
    clip a basin or a marsh.
    """
    import rasterio
    from rasterio.windows import Window

    scenario = cfg.PALEO_DEFAULT if scenario is None else scenario
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"),
                     allow_pickle=False))
    h = dict(np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])

    sea, land, wet = costs.apply_scenario(t["elev"], t["sea"], t["land"],
                                          scenario)
    channel, discharge = costs.seasonal_discharge(h["catchment"], land, season)
    d_water = ndimage.distance_transform_edt(~channel, sampling=res)
    z = np.nan_to_num(t["elev"], nan=0.0)
    f_alt = np.clip((z - mc.ALTITUDE_FREE_M)
                    / (mc.ALTITUDE_HARD_M - mc.ALTITUDE_FREE_M), 0.0, 1.0)
    f_water = np.clip(d_water / mc.WATER_NEED_M, 0.0, 1.0)
    august, _, _, _ = mc.movement_cost(t, h, scenario=scenario, season=season)

    r0, r1, c0, c1 = _window_rc(box, e0, n0, res)
    sl = (slice(r0, r1), slice(c0, c1))

    path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
    with rasterio.open(path) as src:
        col = int(round((e0 + c0 * res - src.transform.c) / RES10))
        row = int(round((src.transform.f - (n0 - r0 * res)) / RES10))
        hh, ww = (r1 - r0) * SUB, (c1 - c0) * SUB
        if row < 0 or col < 0 or row + hh > src.height or col + ww > src.width:
            raise ValueError("window reaches outside the 10 m model")
        elev10 = src.read(1, window=Window(col, row, ww, hh)).astype(np.float32)
        nodata = src.nodata if src.nodata is not None else -9999.0
    missing = (elev10 == nodata) | ~np.isfinite(elev10)
    elev10[missing] = np.nan
    sea10, land10, gaps = terr.sea_and_land(missing)
    sea10, land10 = terr.extend_sea_to_zero(elev10, sea10, land10)
    work = terr.fill_gaps(elev10, gaps)
    work = np.where(np.isfinite(work), work, 0.0).astype(np.float32)

    return {
        "res": res, "origin": (e0 + c0 * res, n0 - r0 * res),
        "rc": (r0, r1, c0, c1), "scenario": scenario, "season": season,
        "elev50": z[sl].astype(np.float32), "land": land[sl], "wet": wet[sl],
        "discharge": discharge[sl], "f_alt": f_alt[sl], "f_water": f_water[sl],
        "august": august[sl], "z10": work, "land10": land10,
    }


# ── The cost ─────────────────────────────────────────────────────

def substep_costs(z10, ref=SLOPE_REF_DEG):
    """Cost and gradient of every 10 m sub-step, per axis.

    sub[a][r, c] prices the move from (r, c) to (r + dr, c + dc). The cost is
    symmetric, so the reverse move costs the same.
    """
    hh, ww = z10.shape
    zp = np.pad(z10, 1, constant_values=np.nan)
    sub, theta = {}, {}
    for name, dr, dc in AXES:
        d = RES10 * np.hypot(dr, dc)
        nb = zp[1 + dr:1 + dr + hh, 1 + dc:1 + dc + ww]
        th = np.degrees(np.arctan(np.abs(nb - z10) / d)).astype(np.float32)
        theta[name] = th
        sub[name] = (d * slope_factor(th, ref)).astype(np.float32)
    return sub, theta


def step_costs(sub, theta, shape50, offset=(0, 0)):
    """Terrain cost of each 50 m step, summed over its five 10 m sub-steps.

    steps[a][i, j] is the cost from cell (i, j) to (i + dr, j + dc), from
    centre to centre. Also returns the steepest sub-step on each step.
    offset is where 50 m cell (0, 0) starts in the 10 m arrays, for a tile
    read with a halo.
    """
    hh, ww = shape50
    ii, jj = np.mgrid[0:hh, 0:ww]
    steps, steep = {}, {}
    for name, dr, dc in AXES:
        s = np.zeros((hh, ww), np.float32)
        m = np.zeros((hh, ww), np.float32)
        for k in range(SUB):
            rr = offset[0] + SUB * ii + SUB // 2 + k * dr
            cc = offset[1] + SUB * jj + SUB // 2 + k * dc
            ok = ((rr >= 0) & (rr < sub[name].shape[0])
                  & (cc >= 0) & (cc < sub[name].shape[1]))
            v = np.full((hh, ww), np.nan, np.float32)
            v[ok] = sub[name][rr[ok], cc[ok]]
            g = np.full((hh, ww), np.nan, np.float32)
            g[ok] = theta[name][rr[ok], cc[ok]]
            s += v
            m = np.fmax(m, g)
        steps[name] = s
        steep[name] = m
    return steps, steep


def naive_steps(elev50, res, ref=SLOPE_REF_DEG):
    """The same slope function applied to the 50 m elevation difference alone:
    what a 50 m network sees of the same step."""
    hh, ww = elev50.shape
    zp = np.pad(elev50, 1, constant_values=np.nan)
    out = {}
    for name, dr, dc in AXES:
        d = res * np.hypot(dr, dc)
        nb = zp[1 + dr:1 + dr + hh, 1 + dc:1 + dc + ww]
        th = np.degrees(np.arctan(np.abs(nb - elev50) / d))
        out[name] = (d * slope_factor(th, ref)).astype(np.float32)
    return out


def per_metre_extra(w):
    """Logistics, river and marsh, per metre, on the 50 m grid."""
    return (LOGISTIC_WEIGHT * (w["f_alt"] + w["f_water"])
            + RIVER_WEIGHT * w["discharge"]
            + MARSH_COST * w["wet"].astype(np.float32)).astype(np.float32)


def build_graph(w, steps, extra=None, per_cell=None):
    """Undirected 50 m graph over land.

    Either profile steps plus a per-metre extra, or (for the August
    reference) a per-cell cost times step length.
    """
    land = w["land"]
    hh, ww = land.shape
    idx = -np.ones((hh, ww), np.int64)
    idx[land] = np.arange(land.sum())
    rows, cols, vals = [], [], []
    for name, dr, dc in AXES:
        d = w["res"] * np.hypot(dr, dc)
        i0 = slice(max(0, -dr), hh - max(0, dr))
        j0 = slice(max(0, -dc), ww - max(0, dc))
        i1 = slice(max(0, dr), hh - max(0, -dr))
        j1 = slice(max(0, dc), ww - max(0, -dc))
        a, b = idx[i0, j0], idx[i1, j1]
        if per_cell is None:
            v = steps[name][i0, j0] + d * 0.5 * (extra[i0, j0] + extra[i1, j1])
        else:
            v = d * 0.5 * (per_cell[i0, j0] + per_cell[i1, j1])
        ok = (a >= 0) & (b >= 0) & np.isfinite(v)
        rows.append(a[ok])
        cols.append(b[ok])
        vals.append(v[ok])
    n = int(land.sum())
    g = sparse.coo_matrix((np.concatenate(vals),
                           (np.concatenate(rows), np.concatenate(cols))),
                          shape=(n, n)).tocsr()
    return g, idx


# ── The check ────────────────────────────────────────────────────

def axis_trench(z, res, name, near=bc.L_NEAR_M, far=bc.L_FAR_M):
    """barrier_chain's trench form along one axis, without the cosine weight:
    how deep and narrow a valley the profile along this axis crosses."""
    unit = {"E": (0.0, 1.0), "N": (-1.0, 0.0),
            "NE": (-0.7071, 0.7071), "NW": (-0.7071, -0.7071)}[name]
    out = {}
    for key, length in (("near", near), ("far", far)):
        k = max(1, int(round(length / res)))
        dr, dc = int(round(k * unit[0])), int(round(k * unit[1]))
        plus = bc._shift(z, dr, dc) - z
        minus = bc._shift(z, -dr, -dc) - z
        out[key] = np.maximum(np.minimum(plus, minus), 0.0)
    narrow = np.clip(out["near"] / np.maximum(out["far"], 1e-3), 0.0, 1.0)
    return (out["far"] * narrow).astype(np.float32)


def through_cost(steps, name, dr, dc):
    """Per-metre cost of passing through each cell along an axis: the step in
    plus the step out, over the two step lengths."""
    s = steps[name]
    hh, ww = s.shape
    into = np.full((hh, ww), np.nan, np.float32)
    i0 = slice(max(0, dr), hh + min(0, dr))
    j0 = slice(max(0, dc), ww + min(0, dc))
    i1 = slice(max(0, -dr), hh + min(0, -dr))
    j1 = slice(max(0, -dc), ww + min(0, -dc))
    into[i0, j0] = s[i1, j1]
    return (into + s) / (2.0 * np.hypot(dr, dc))


def trace(pred, start):
    path = [start]
    while pred[path[-1]] >= 0:
        path.append(pred[path[-1]])
    return path


def to_lonlat(w, cells):
    from pyproj import Transformer
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    e0, n0 = w["origin"]
    r, c = np.asarray(cells).T
    lon, lat = tb.transform(e0 + (c + 0.5) * w["res"], n0 - (r + 0.5) * w["res"])
    return np.asarray(lon), np.asarray(lat)


def paths_south_to_north(w, g, idx):
    """Cheapest paths from points spread along the south edge to anywhere on
    the north edge, one Dijkstra from the north edge."""
    land = w["land"]
    cells = np.argwhere(land)
    north = idx[0][idx[0] >= 0]
    south = idx[-1][idx[-1] >= 0]
    dist, pred, _ = csgraph.dijkstra(g, directed=False, indices=north,
                                     min_only=True, return_predecessors=True)
    reach = south[np.isfinite(dist[south])]
    picks = reach[np.linspace(0, reach.size - 1, N_PATHS).round().astype(int)]
    best = reach[np.argmin(dist[reach])]
    out = []
    for s in list(dict.fromkeys(list(picks) + [best])):
        p = trace(pred, s)
        rc = cells[p]
        steps = np.hypot(*np.diff(rc, axis=0).T) * w["res"]
        out.append({"start": int(s), "cells": rc, "cost": float(dist[s]),
                    "length_m": float(steps.sum()), "cheapest": bool(s == best)})
    return out


def flat_water(w, min_km2=0.2):
    """Flat surfaces above the sea in the 10 m model: lakes and reservoirs whose
    water level the elevation model records in place of the valley floor."""
    z = w["z10"]
    lo = ndimage.minimum_filter(z, size=5)
    hi = ndimage.maximum_filter(z, size=5)
    flat = w["land10"] & (hi - lo < 0.02) & (z > 3.0)
    lab, n = ndimage.label(flat)
    if n == 0:
        return []
    sizes = np.bincount(lab.ravel()) * (RES10 * RES10) / 1e6
    out = []
    for k in np.flatnonzero(sizes >= min_km2):
        if k == 0:
            continue
        rr, cc = np.nonzero(lab == k)
        r50, c50 = rr.mean() / SUB, cc.mean() / SUB
        lon, lat = to_lonlat(w, [(r50 - 0.5, c50 - 0.5)])
        out.append({"lon": float(lon[0]), "lat": float(lat[0]),
                    "area_km2": float(sizes[k]),
                    "elev_m": float(np.median(z[rr, cc]))})
    return out


def write_kmz(w, profile_paths, august_paths, water, path):
    import zipfile

    def line(name, p, style, desc):
        lon, lat = to_lonlat(w, p["cells"])
        coords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(lon, lat))
        return (f"<Placemark><name>{name}</name><description><![CDATA[{desc}]]>"
                f"</description><styleUrl>#{style}</styleUrl><LineString>"
                f"<tessellate>1</tessellate><coordinates>{coords}</coordinates>"
                f"</LineString></Placemark>")

    def folder(name, paths, style, visible):
        items = []
        for k, p in enumerate(paths):
            st = style + ("_best" if p["cheapest"] else "")
            items.append(line(
                f"{'cheapest' if p['cheapest'] else f'P{k + 1:02d}'}"
                f"  {p['length_m'] / 1000:.1f} km", p, st,
                f"cost {p['cost'] / 1000:.1f} km-equivalent over "
                f"{p['length_m'] / 1000:.1f} km"))
        return (f"<Folder><name>{name}</name><visibility>{int(visible)}"
                f"</visibility>{''.join(items)}</Folder>")

    lon0, lat0, lon1, lat1 = CHECK_WINDOW
    box = (f"{lon0},{lat0},0 {lon1},{lat0},0 {lon1},{lat1},0 "
           f"{lon0},{lat1},0 {lon0},{lat0},0")
    pts = "".join(
        f"<Placemark><name>flat {f['area_km2']:.2f} km2 at {f['elev_m']:.0f} m"
        f"</name><Point><coordinates>{f['lon']:.6f},{f['lat']:.6f},0"
        f"</coordinates></Point></Placemark>" for f in water)
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Movement cost check, Angitola window</name>
<description><![CDATA[Sanity check of the movement cost, not an analysis.
Cheapest paths from points along the south edge of the window to its north
edge. The window edges constrain them. Paleo scenario '{w['scenario']}',
season '{w['season']}'.]]></description>
<Style id="prof"><LineStyle><color>ffffff00</color><width>3</width></LineStyle></Style>
<Style id="prof_best"><LineStyle><color>ffffff00</color><width>6</width></LineStyle></Style>
<Style id="aug"><LineStyle><color>ff0080ff</color><width>2</width></LineStyle></Style>
<Style id="aug_best"><LineStyle><color>ff0080ff</color><width>5</width></LineStyle></Style>
<Style id="win"><LineStyle><color>ffffffff</color><width>1</width></LineStyle></Style>
<Placemark><name>window</name><styleUrl>#win</styleUrl><LineString>
<coordinates>{box}</coordinates></LineString></Placemark>
{folder("01 Profile cost: 10 m profile under a 50 m network", profile_paths, "prof", True)}
{folder("02 August cost: 50 m, per cell, for comparison", august_paths, "aug", True)}
<Folder><name>03 Flat water surfaces in the elevation model</name>{pts}</Folder>
</Document></kml>"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", doc)


def check():
    assert_sealed("movement profile check")
    print("  loading the Angitola window ...")
    w = load_window(CHECK_WINDOW)
    hh, ww = w["land"].shape
    land = w["land"]
    print(f"  50 m window {hh} x {ww}, 10 m {w['z10'].shape}, "
          f"land {land.sum():,} cells, wetland {w['wet'].sum():,}")

    report = {"window_lonlat": CHECK_WINDOW, "scenario": w["scenario"],
              "season": w["season"]}

    # 1. The slope function, with no ceiling.
    angles = (0, 5, 10, 15, 22, 30, 45, 60)
    report["slope_factor"] = {
        str(ref): {str(a): round(float(slope_factor(a, ref)), 2) for a in angles}
        for ref in SLOPE_REF_SENSITIVITY}

    sub, theta = substep_costs(w["z10"])
    steps, steep = step_costs(sub, theta, (hh, ww))
    naive = naive_steps(w["elev50"], w["res"])

    # 2. Flat ground costs what flat ground should.
    flat_cost = []
    for name, dr, dc in AXES:
        d = w["res"] * np.hypot(dr, dc)
        ok = land & np.isfinite(steps[name]) & (steep[name] < 2.0)
        flat_cost.append(steps[name][ok] / d)
    flat_cost = np.concatenate(flat_cost)
    report["flat_ground"] = {"steps": int(flat_cost.size),
                             "median_cost_per_m": float(np.median(flat_cost))}

    # 3. Orientation: across a valley dear, along it cheap.
    margin = 10
    r0, r1, c0, c1 = w["rc"]
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    zbig = np.nan_to_num(t["elev"][r0 - margin:r1 + margin,
                                   c0 - margin:c1 + margin], nan=0.0)
    trench = {name: axis_trench(zbig, w["res"], name)[margin:-margin,
                                                      margin:-margin]
              for name, _, _ in AXES}
    stack = np.stack([trench[a[0]] for a in AXES])
    across_axis = np.argmax(stack, axis=0)
    depth = stack.max(axis=0)
    through = {name: through_cost(steps, name, dr, dc) for name, dr, dc in AXES}
    through_naive = {name: through_cost(naive, name, dr, dc)
                     for name, dr, dc in AXES}
    valley = land & (depth >= bc.OBSTRUCTION_MIN_M)
    valley[:2, :] = valley[-2:, :] = valley[:, :2] = valley[:, -2:] = False
    across, along, across_naive = [], [], []
    names = [a[0] for a in AXES]
    for k, name in enumerate(names):
        m = valley & (across_axis == k)
        across.append(through[name][m])
        along.append(through[PERPENDICULAR[name]][m])
        across_naive.append(through_naive[name][m])
    across = np.concatenate(across)
    along = np.concatenate(along)
    across_naive = np.concatenate(across_naive)
    dep = np.concatenate([depth[valley & (across_axis == k)]
                          for k in range(len(names))])
    ok = np.isfinite(across) & np.isfinite(along) & np.isfinite(across_naive)
    across, along, across_naive, dep = (across[ok], along[ok],
                                        across_naive[ok], dep[ok])
    ratio = across / along
    res_ratio = across / across_naive
    classes = {}
    for lo, hi in ((12, 25), (25, 50), (50, 1e9)):
        m = (dep >= lo) & (dep < hi)
        if m.sum() == 0:
            continue
        classes[f"{lo}-{'' if hi > 1e8 else hi} m"] = {
            "cells": int(m.sum()),
            "median_across_over_along": float(np.median(ratio[m])),
            "share_across_dearer": float(np.mean(ratio[m] > 1.0)),
            "median_10m_over_50m_across": float(np.median(res_ratio[m]))}
    report["orientation"] = {
        "valley_cells": int(ratio.size),
        "median_across_over_along": float(np.median(ratio)),
        "share_across_dearer": float(np.mean(ratio > 1.0)),
        "median_10m_over_50m_across": float(np.median(res_ratio)),
        "by_depth": classes}

    # 3b. Narrow ravines, the reason for reading at 10 m: incised at fiumara
    # scale and invisible to the 50 m trench. Steps that cross one should cost
    # clearly more read at 10 m than at 50 m; steps that cross nothing should
    # not.
    narrow = {}
    for name, dr, dc in AXES:
        tr10 = axis_trench(w["z10"], RES10, name, NARROW_NEAR_M, NARROW_FAR_M)
        crossed = np.zeros((hh, ww), np.float32)
        ii, jj = np.mgrid[0:hh, 0:ww]
        for k in range(SUB + 1):
            rr = np.clip(SUB * ii + SUB // 2 + k * dr, 0, tr10.shape[0] - 1)
            cc = np.clip(SUB * jj + SUB // 2 + k * dc, 0, tr10.shape[1] - 1)
            crossed = np.maximum(crossed, tr10[rr, cc])
        ratio_step = steps[name] / naive[name]
        hidden = (land & np.isfinite(ratio_step) & (trench[name] < bc.OBSTRUCTION_MIN_M))
        narrow.setdefault("ravine", []).append(
            ratio_step[hidden & (crossed >= NARROW_MIN_M)])
        narrow.setdefault("none", []).append(ratio_step[hidden & (crossed < 1.0)])
    rv = np.concatenate(narrow["ravine"])
    nn = np.concatenate(narrow["none"])
    report["narrow_ravines"] = {
        "trench_scale_m": [NARROW_NEAR_M, NARROW_FAR_M],
        "min_depth_m": NARROW_MIN_M,
        "steps_crossing": int(rv.size),
        "median_10m_over_50m": float(np.median(rv)),
        "p90_10m_over_50m": float(np.percentile(rv, 90)),
        "steps_crossing_nothing": int(nn.size),
        "median_10m_over_50m_nothing": float(np.median(nn))}

    # 4. Flat water surfaces the elevation model records as ground.
    water = flat_water(w)
    report["flat_water"] = water

    # 5. Cheapest paths across the window, new cost and August cost.
    extra = per_metre_extra(w)
    g, idx = build_graph(w, steps, extra=extra)
    prof = paths_south_to_north(w, g, idx)
    ga, idx_a = build_graph(w, None, per_cell=w["august"])
    aug = paths_south_to_north(w, ga, idx_a)
    report["paths"] = {
        "profile": [{k: v for k, v in p.items() if k != "cells"} for p in prof],
        "august": [{k: v for k, v in p.items() if k != "cells"} for p in aug]}

    kmz = os.path.join(cfg.RESULTS_DIR, "google_earth",
                       "movement_profile_check.kmz")
    write_kmz(w, prof, aug, water, kmz)
    with open(os.path.join(cfg.RESULTS_DIR, "movement_profile_check.json"),
              "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
    write_md(report, os.path.join(cfg.RESULTS_DIR, "movement_profile_check.md"))
    print(f"  wrote {kmz}")
    return report


def write_md(r, path):
    o = r["orientation"]
    lines = [
        "# Movement cost check, Angitola window",
        "",
        f"Window {r['window_lonlat']}, paleo scenario `{r['scenario']}`, "
        f"season `{r['season']}`. Produced by `movement_profile.py check`.",
        "",
        "## Slope factor, per metre, relative to flat ground",
        "",
        "| reference | " + " | ".join(f"{a} deg" for a in
                                     r["slope_factor"]["22.0"]) + " |",
        "|---|" + "---|" * len(r["slope_factor"]["22.0"]),
    ]
    for ref, row in r["slope_factor"].items():
        lines.append(f"| {ref} | " + " | ".join(f"{v:g}" for v in row.values())
                     + " |")
    lines += [
        "",
        "## Flat ground",
        "",
        f"{r['flat_ground']['steps']:,} steps with no 10 m sub-step steeper "
        f"than 2 deg cost a median {r['flat_ground']['median_cost_per_m']:.3f} "
        "per metre (flat ground is 1).",
        "",
        "## Orientation: across a valley against along it",
        "",
        f"{o['valley_cells']:,} valley cells (trench at least "
        f"{bc.OBSTRUCTION_MIN_M:g} m on some axis). Passing through across the "
        f"valley costs a median {o['median_across_over_along']:.2f} times "
        f"passing along it, and is dearer in "
        f"{o['share_across_dearer'] * 100:.0f} % of cells. The 10 m profile "
        f"prices the crossing at a median {o['median_10m_over_50m_across']:.2f} "
        "times what the 50 m elevation alone gives.",
        "",
        "| trench depth | cells | across / along | across dearer | "
        "10 m / 50 m across |",
        "|---|---|---|---|---|",
    ]
    for k, c in o["by_depth"].items():
        lines.append(f"| {k} | {c['cells']:,} | "
                     f"{c['median_across_over_along']:.2f} | "
                     f"{c['share_across_dearer'] * 100:.0f} % | "
                     f"{c['median_10m_over_50m_across']:.2f} |")
    nr = r["narrow_ravines"]
    lines += [
        "",
        "## Narrow ravines: what 10 m sees that 50 m does not",
        "",
        f"Steps that cross a ravine at fiumara scale (trench of at least "
        f"{nr['min_depth_m']:g} m at {nr['trench_scale_m'][0]:g}/"
        f"{nr['trench_scale_m'][1]:g} m) where the 50 m trench sees less than "
        f"{bc.OBSTRUCTION_MIN_M:g} m: {nr['steps_crossing']:,}. Read at 10 m they "
        f"cost a median {nr['median_10m_over_50m']:.2f} times the 50 m reading "
        f"(90th percentile {nr['p90_10m_over_50m']:.2f}). Steps that cross no "
        f"ravine: {nr['steps_crossing_nothing']:,}, median "
        f"{nr['median_10m_over_50m_nothing']:.2f}.",
    ]
    lines += ["", "## Flat water surfaces in the elevation model", ""]
    if r["flat_water"]:
        for f in r["flat_water"]:
            lines.append(f"- {f['area_km2']:.2f} km2 at {f['elev_m']:.1f} m, "
                         f"{f['lat']:.4f} N {f['lon']:.4f} E")
    else:
        lines.append("None above 0.2 km2.")
    lines += ["", "## Cheapest paths across the window", "",
              "| cost model | start | length km | cost, km-equivalent | "
              "cost per metre | cheapest |",
              "|---|---|---|---|---|---|"]
    for kind in ("profile", "august"):
        for p in r["paths"][kind]:
            lines.append(f"| {kind} | {p['start']} | {p['length_m'] / 1000:.1f} "
                         f"| {p['cost'] / 1000:.1f} | "
                         f"{p['cost'] / max(p['length_m'], 1):.2f} | "
                         f"{'yes' if p['cheapest'] else ''} |")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        check()
    else:
        print(__doc__)
