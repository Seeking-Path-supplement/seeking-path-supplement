"""
Chains of natural obstacles through the Serre
=============================================

The landscape scan settles where a strong barrier must close the low ground,
in the Tyrrhenian and the Ionian opening. It also shows that between them, in
the Serre, no army crosses for any effect up to 40 km-equivalent. It cannot
say where in the Serre the line should run, because any course there costs no
works against the army's route. What decides it there is how strong the line
is where it runs: what an attacker from the south must overcome to reach it.
This module finds chains of such ground between the two escarpments, and marks
where they must be joined by works. It draws no line in the openings.

The local measure
-----------------
For a point on the line and the line's direction there, the attacker comes
from the front. For a line walked from west to east that is the right-hand
side, the side the army starts on, whichever way the line bends. Approaches
are tried along straight profiles from 200 m out, about missile range, from
seven directions within 67.5 degrees of straight-on, on the 10 m DEM. The
obstacle is the easiest of them, so a scarp that can be taken from the side
scores low.

Along an approach, what counts is height that must be gained on steep
ground: nothing below 12 degrees, in full from 22 degrees, where the cost
model has baggage stop, and in proportion between. Climbing towards the line
counts in full and descending at half. So:
- a long gentle rise counts nothing, however high;
- a short steep scarp counts its height;
- a ravine in front, which must be descended and climbed out of, counts both;
- a line on a valley floor, approached only from above, is not a wall.

A 50 m cell takes the best 10 m point in it, since a line can be set on the
rim. A cell is a natural wall when its obstacle is at least 12 m, the
threshold used in August. The profile decides, not the height difference.
Banks lower than about 2 m in a 10 m cell are below what the DEM resolves.

The chains
----------
A least-cost path for the line, not for the army, on the 50 m grid inside
the ground the scan closes for E = 40:
- a step along a wall costs its length;
- a step across open ground costs W times its length, because it needs works;
- in between, the cost falls off linearly with the obstacle.

W is 3, so a kilometre of works is worth a three-kilometre detour along walls;
W = 6 is also run. The west end lies on the Tyrrhenian escarpment and the
east end on the Ionian, each tried in three latitude bands, plus a free run.
Of these, the chains that differ most on the ground are shown, with the walls
and the gaps marked separately.

For comparison, measured with the same measure and not used as input:
- the eastern third of line 2;
- a few of the August traverses, inside the Serre.

    python src/serre_chains.py
"""

import json
import os
import re
import sys
import time

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs

WINDOW = (16.26, 38.63, 16.58, 38.83)      # lon, lat, lon, lat
EFFECT = 40.0
R_M = 200.0
RES10 = 10.0
N_PHI = 16
FRONT_DEG = 67.5
STEEP_FROM_DEG, STEEP_FULL_DEG = 12.0, 22.0
STEEPNESS = "ground"                         # or "path"; see approach()
DESCENT_WEIGHT = 0.5
WALL_M = 12.0
W_GAP = 3.0
W_SENSITIVITY = 6.0
WEST_BANDS = ((38.69, 38.71), (38.73, 38.75), (38.77, 38.79))
EAST_BANDS = ((38.67, 38.69), (38.71, 38.73), (38.75, 38.77))
FREE_WEST, FREE_EAST = (38.68, 38.80), (38.66, 38.80)
MID_LON = 16.42                              # splits the escarpments
DISTINCT_M = 500.0
MAX_SHOWN = 5
N_TRAVERSES = 4
DIRS = ((0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1))
DIR_NAMES = ("E", "NE", "N", "NW", "W", "SW", "S", "SE")
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "serre_chains.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "serre_chains.md")
OUT_PNG = os.path.join(cfg.RESULTS_DIR, "figures", "serre_chains.png")
OBS_NPZ = os.path.join(cfg.DERIVED_DIR, "serre_obstacle.npz")


def transformers():
    from pyproj import Transformer
    return (Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True),
            Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True))


# ── The ground ───────────────────────────────────────────────────

def load(to_utm):
    z = np.load(os.path.join(cfg.DERIVED_DIR, "corridor_excess_base.npz"))
    d = {"excess": z["excess"], "e0": float(z["e0"]), "n0": float(z["n0"]),
         "res": float(z["res"])}
    lo, la, hi, ha = WINDOW
    e, n = to_utm.transform([lo, hi, hi, lo], [la, la, ha, ha])
    res = d["res"]
    d["win"] = (int(np.floor((d["n0"] - max(n)) / res)),
                int(np.ceil((d["n0"] - min(n)) / res)),
                int(np.floor((min(e) - d["e0"]) / res)),
                int(np.ceil((max(e) - d["e0"]) / res)))
    return d


def dem10(d):
    """The 10 m DEM over the window, with a margin of one approach length."""
    import rasterio
    from rasterio.windows import Window
    r0, r1, c0, c1 = d["win"]
    k = int(round(d["res"] / RES10))
    m = int(R_M / RES10) + 1
    path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
    with rasterio.open(path) as src:
        roff = int(round((d["n0"] - src.transform.f) / d["res"]))
        coff = int(round((src.transform.c - d["e0"]) / d["res"]))
        a0, a1 = (r0 - roff) * k - m, (r1 - roff) * k + m
        b0, b1 = (c0 - coff) * k - m, (c1 - coff) * k + m
        z = np.full((a1 - a0, b1 - b0), np.nan, np.float32)
        lr, lc = max(0, a0), max(0, b0)
        hr, hc = min(src.height, a1), min(src.width, b1)
        part = src.read(1, window=Window(lc, lr, hc - lc, hr - lr)).astype(np.float32)
        part[(part == src.nodata) | ~np.isfinite(part)] = np.nan
        z[lr - a0:hr - a0, lc - b0:hc - b0] = part
    return z, k, m


def approach(z, steepness=None):
    """Steep height on the straight approach from 200 m out, for each of the
    16 directions the attacker can come from.

    Steepness is the ground's own slope where the height is gained
    (`ground`), not the gradient along the approach (`path`). Measured along
    the path, a slanting climb up a straight scarp looks gentle, and since
    the easiest approach is taken, any straight scarp would look open."""
    steepness = steepness or STEEPNESS
    hh, ww = z.shape
    n = int(R_M / RES10)
    p = n + 1
    zp = np.pad(z, p, mode="constant", constant_values=np.nan)
    gy, gx = np.gradient(z, RES10)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype(np.float32)
    sp = np.pad(slope, p, mode="constant", constant_values=np.nan)
    out = np.empty((N_PHI, hh, ww), np.float16)
    for j in range(N_PHI):
        a = 2 * np.pi * j / N_PHI
        acc = np.zeros((hh, ww), np.float32)
        prev, prev_s, pr, pc = z, slope, 0, 0
        for k in range(1, n + 1):
            dr = int(round(-k * np.sin(a)))
            dc = int(round(k * np.cos(a)))
            if (dr, dc) == (pr, pc):
                continue
            cur = zp[p + dr:p + dr + hh, p + dc:p + dc + ww]
            cur_s = sp[p + dr:p + dr + hh, p + dc:p + dc + ww]
            dz = prev - cur                      # > 0: climbing towards the line
            if steepness == "ground":
                theta = 0.5 * (prev_s + cur_s)
            else:
                hd = RES10 * np.hypot(dr - pr, dc - pc)
                theta = np.degrees(np.arctan(np.abs(dz) / hd))
            wt = np.clip((theta - STEEP_FROM_DEG)
                         / (STEEP_FULL_DEG - STEEP_FROM_DEG), 0.0, 1.0)
            acc += wt * np.abs(dz) * np.where(dz > 0, 1.0, DESCENT_WEIGHT)
            prev, prev_s, pr, pc = cur, cur_s, dr, dc
        out[j] = acc
    return out


def front_sets():
    """For each step direction, the approach directions on its front."""
    out = []
    for dr, dc in DIRS:
        x, y = dc, -dr
        nx, ny = y, -x                           # right-hand normal
        nn = np.hypot(nx, ny)
        sel = []
        for j in range(N_PHI):
            a = 2 * np.pi * j / N_PHI
            cosang = (np.cos(a) * nx + np.sin(a) * ny) / nn
            if cosang >= np.cos(np.radians(FRONT_DEG)) - 1e-9:
                sel.append(j)
        out.append(sel)
    return out


def obstacle50(v_phi, k, m):
    """The obstacle for each step direction on the 50 m grid: the easiest
    approach from the front, at the best 10 m point in the cell."""
    fronts = front_sets()
    hh, ww = v_phi.shape[1] - 2 * m, v_phi.shape[2] - 2 * m
    out = np.empty((len(DIRS), hh // k, ww // k), np.float32)
    for i, sel in enumerate(fronts):
        v = np.fmin.reduce(v_phi[sel].astype(np.float32), axis=0)
        v = v[m:m + hh, m:m + ww]
        v = np.where(np.isfinite(v), v, -1.0)
        v = v.reshape(hh // k, k, ww // k, k).max(axis=(1, 3))
        out[i] = np.where(v < 0, np.nan, v)
    return out


# ── The chains ───────────────────────────────────────────────────

def serre_mask(d):
    r0, r1, c0, c1 = d["win"]
    ex = d["excess"][r0:r1, c0:c1]
    closed = np.isfinite(ex) & (ex >= EFFECT)
    lab, n = ndimage.label(closed, np.ones((3, 3), bool))
    sizes = ndimage.sum(closed, lab, range(1, n + 1))
    serre = lab == 1 + int(np.argmax(sizes))
    open_ = np.isfinite(ex) & (ex < EFFECT)
    edge = serre & ndimage.binary_dilation(open_, np.ones((3, 3), bool))
    return serre, edge


def weight(v, w_gap):
    v = np.where(np.isfinite(v), v, 0.0)
    return 1.0 + (w_gap - 1.0) * np.clip(1.0 - v / WALL_M, 0.0, 1.0)


def graph(serre, obs, res, w_gap):
    hh, ww = serre.shape
    idx = -np.ones(serre.shape, np.int64)
    idx[serre] = np.arange(serre.sum())
    rows, cols, vals = [], [], []
    for i, (dr, dc) in enumerate(DIRS):
        a = idx[max(0, -dr):hh - max(0, dr), max(0, -dc):ww - max(0, dc)]
        b = idx[max(0, dr):hh - max(0, -dr), max(0, dc):ww - max(0, -dc)]
        va = obs[i][max(0, -dr):hh - max(0, dr), max(0, -dc):ww - max(0, dc)]
        vb = obs[i][max(0, dr):hh - max(0, -dr), max(0, dc):ww - max(0, -dc)]
        cost = res * np.hypot(dr, dc) * 0.5 * (weight(va, w_gap) + weight(vb, w_gap))
        ok = (a >= 0) & (b >= 0)
        rows.append(a[ok])
        cols.append(b[ok])
        vals.append(cost[ok])
    n = int(serre.sum())
    g = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows),
                                                   np.concatenate(cols))),
                          shape=(n, n)).tocsr()
    return g, idx


def band_cells(edge, lat, lon, band, west):
    side = lon < MID_LON if west else lon >= MID_LON
    return edge & side & (lat >= band[0]) & (lat <= band[1])


def path(pred, target):
    out = [target]
    while pred[out[-1]] >= 0:
        out.append(pred[out[-1]])
    return out[::-1]


def describe(cells, obs, res):
    """Walls and gaps along a chain of 50 m cells, west to east."""
    steps = []
    for (ra, ca), (rb, cb) in zip(cells[:-1], cells[1:]):
        i = DIRS.index((rb - ra, cb - ca))
        va, vb = obs[i][ra, ca], obs[i][rb, cb]
        wall = (np.nan_to_num(va) >= WALL_M) and (np.nan_to_num(vb) >= WALL_M)
        steps.append((res * np.hypot(rb - ra, cb - ca), wall))
    return steps


def summary(steps, cells, d, to_ll):
    length = sum(s for s, _ in steps)
    wall = sum(s for s, w in steps if w)
    gaps, cur, start = [], 0.0, None
    for k, (s, w) in enumerate(steps + [(0.0, True)]):
        if not w:
            cur += s
            start = k if start is None else start
        elif start is not None:
            mid = cells[(start + k) // 2]
            lon, lat = cell_lonlat(d, [mid[0]], [mid[1]], to_ll)
            gaps.append({"length_km": cur / 1000, "lon": round(float(lon[0]), 4),
                         "lat": round(float(lat[0]), 4)})
            cur, start = 0.0, None
    big = [g for g in gaps if g["length_km"] >= 0.1]
    return {"length_km": length / 1000, "wall_km": wall / 1000,
            "gap_km": (length - wall) / 1000, "n_gaps_100m": len(big),
            "longest_gap_km": max((g["length_km"] for g in gaps), default=0.0),
            "gaps": sorted(big, key=lambda g: -g["length_km"])}


def cell_lonlat(d, rr, cc, to_ll):
    r0, _, c0, _ = d["win"]
    x = d["e0"] + (c0 + np.asarray(cc) + 0.5) * d["res"]
    y = d["n0"] - (r0 + np.asarray(rr) + 0.5) * d["res"]
    lon, lat = to_ll.transform(x, y)
    return np.asarray(lon), np.asarray(lat)


def chains(d, serre, edge, obs, to_ll, w_gap):
    g, idx = graph(serre, obs, d["res"], w_gap)
    rr, cc = np.nonzero(serre)
    lon, lat = cell_lonlat(d, rr, cc, to_ll)
    lon_g = np.full(serre.shape, np.nan)
    lat_g = np.full(serre.shape, np.nan)
    lon_g[rr, cc], lat_g[rr, cc] = lon, lat
    cells_of = np.argwhere(serre)
    runs = [("free", FREE_WEST, FREE_EAST)]
    runs += [(f"W{w[0]:.2f}-E{e[0]:.2f}", w, e)
             for w in WEST_BANDS for e in EAST_BANDS]
    out = []
    cache = {}
    for name, wb, eb in runs:
        if wb not in cache:
            src = idx[band_cells(edge, lat_g, lon_g, wb, True)]
            dist, pred = csgraph.dijkstra(g, directed=True, indices=src,
                                          min_only=True,
                                          return_predecessors=True)[:2]
            cache[wb] = (dist, pred)
        dist, pred = cache[wb]
        tgt = idx[band_cells(edge, lat_g, lon_g, eb, False)]
        tgt = tgt[np.isfinite(dist[tgt])]
        if tgt.size == 0:
            continue
        t = tgt[np.argmin(dist[tgt])]
        nodes = path(pred, t)
        cells = [tuple(cells_of[q]) for q in nodes]
        rec = {"name": name, "west_band": wb, "east_band": eb,
               "cost_km": float(dist[t] / 1000), "cells": cells}
        rec.update(summary(describe(cells, obs, d["res"]), cells, d, to_ll))
        out.append(rec)
    return out


def distinct(recs, shape, res):
    """The chains that differ most on the ground, fewest gaps first."""
    order = sorted(recs, key=lambda r: (r["gap_km"], r["length_km"]))
    chosen = []
    for r in order:
        ok = True
        for c in chosen:
            m = np.ones(shape, bool)
            for q in c["cells"]:
                m[q] = False
            dt = ndimage.distance_transform_edt(m) * res
            near = np.mean([dt[q] <= DISTINCT_M for q in r["cells"]])
            if near > 0.5:
                ok = False
                break
        if ok:
            chosen.append(r)
        if len(chosen) == MAX_SHOWN:
            break
    return chosen


# ── Drawn lines measured the same way ────────────────────────────

def measure_line(ll, d, serre, obs, to_utm, to_ll):
    """Walls and gaps along a drawn line, inside the Serre only."""
    r0, r1, c0, c1 = d["win"]
    en = np.array([to_utm.transform(*c) for c in ll])
    pts, seg_len, seg_dir = [], [], []
    for a, b in zip(en[:-1], en[1:]):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / 10.0)))
        ang = np.arctan2(b[1] - a[1], b[0] - a[0])
        i = int(np.round(ang / (np.pi / 4))) % 8      # nearest of the 8
        for j in range(n):
            pts.append(a + (b - a) * (j + 0.5) / n)
            seg_len.append(np.hypot(*(b - a)) / n)
            seg_dir.append(i)
    pts = np.array(pts)
    rr = np.floor((d["n0"] - pts[:, 1]) / d["res"]).astype(int) - r0
    cc = np.floor((pts[:, 0] - d["e0"]) / d["res"]).astype(int) - c0
    ok = (rr >= 0) & (rr < r1 - r0) & (cc >= 0) & (cc < c1 - c0)
    rr, cc = np.where(ok, rr, 0), np.where(ok, cc, 0)
    inside = ok & serre[rr, cc]
    v = np.array([obs[i][r, c] for i, r, c in zip(seg_dir, rr, cc)])
    wall = inside & (np.nan_to_num(v) >= WALL_M)
    seg_len = np.array(seg_len)
    lon, lat = to_ll.transform(pts[:, 0], pts[:, 1])
    return {"inside_km": float(seg_len[inside].sum() / 1000),
            "wall_km": float(seg_len[wall].sum() / 1000),
            "gap_km": float(seg_len[inside & ~wall].sum() / 1000),
            "trace": [[round(float(a), 5), round(float(b), 5), bool(i), bool(w)]
                      for a, b, i, w in zip(lon[::5], lat[::5], inside[::5],
                                            wall[::5])]}


def old_traverses(d, serre, obs, to_utm, to_ll):
    import compare_lines as cl
    with open(cl.OUT_JSON, encoding="utf-8") as fh:
        L = json.load(fh)["lines"]
    trav = {sid: ll for sid, ll in cl.traverses()}
    cand = [k for k in L if re.match(r"S\d\d$", k)
            and cl.group(L[k]) == "inside the 10 m model"]
    meas = {k: measure_line(trav[k], d, serre, obs, to_utm, to_ll) for k in cand}

    def mean_lat(k):
        t = [p for p in meas[k]["trace"] if p[2]]
        return np.mean([p[1] for p in t]) if t else np.nan

    first = min(cand, key=lambda k: L[k]["works_km"]["40.0"])
    chosen = [first]
    while len(chosen) < N_TRAVERSES:
        rest = [k for k in cand if k not in chosen and np.isfinite(mean_lat(k))]
        if not rest:
            break
        chosen.append(max(rest, key=lambda k: min(abs(mean_lat(k) - mean_lat(c))
                                                  for c in chosen)))
    return {k: dict(meas[k], mean_lat=float(mean_lat(k)),
                    works40_km=L[k]["works_km"]["40.0"]) for k in chosen}


def line2_east(with_index=False):
    """The eastern third of line 2, and the index of its first vertex in the
    whole line."""
    hold = os.path.join(cfg.PROJECT_ROOT, "holdout")
    with open(os.path.join(hold, "L0_line2.geojson"), encoding="utf-8") as fh:
        l2 = [c[:2] for c in json.load(fh)["features"][0]["geometry"]["coordinates"]]
    split = (16.3869, 38.6453)
    i = min(range(len(l2)), key=lambda k: (l2[k][0] - split[0]) ** 2
            + (l2[k][1] - split[1]) ** 2)
    return (l2[i:], i) if with_index else l2[i:]


# ── Output ───────────────────────────────────────────────────────

def write_md(rep):
    out = ["# Chains of natural obstacles through the Serre", "",
           "Produced by `serre_chains.py`; method in its docstring. A wall is "
           f"ground where an attacker from the front must gain at least "
           f"{WALL_M:.0f} m on steep ground within {R_M:.0f} m of the line, "
           "by the easiest approach. Gaps need works. Lengths in km.", "",
           f"## Chains shown (W = {W_GAP:g})", "",
           "| chain | west end | east end | length | walls | gaps | gaps over "
           "100 m | longest gap |", "|---|---|---|---|---|---|---|---|"]
    for r in rep["shown"]:
        out.append(f"| {r['name']} | {r['west_lat']:.3f} N | {r['east_lat']:.3f} N "
                   f"| {r['length_km']:.1f} | {r['wall_km']:.1f} | "
                   f"{r['gap_km']:.1f} | {r['n_gaps_100m']} | "
                   f"{r['longest_gap_km']:.2f} |")
    out += ["", "Largest gaps on each chain:", ""]
    for r in rep["shown"]:
        g = ", ".join(f"{x['length_km']:.2f} km at {x['lat']:.3f} N "
                      f"{x['lon']:.3f} E" for x in r["gaps"][:4])
        out.append(f"- **{r['name']}**: {g or 'none over 100 m'}.")
    out += ["", f"## All runs (W = {W_GAP:g}, and W = {W_SENSITIVITY:g} for the "
            "free run)", "", "| run | length | walls | gaps | longest gap |",
            "|---|---|---|---|---|"]
    for r in rep["all"] + [rep["free_w_sensitivity"]]:
        out.append(f"| {r['name']} | {r['length_km']:.1f} | {r['wall_km']:.1f} | "
                   f"{r['gap_km']:.1f} | {r['longest_gap_km']:.2f} |")
    out += ["", "## Drawn lines, inside the Serre, same measure", "",
            "| line | inside the Serre | walls | gaps |", "|---|---|---|---|"]
    rows = [("line 2, eastern third", rep["line2_east"])]
    rows += [(f"{k} (works at E = 40: {v['works40_km']:.1f} km; mean lat "
              f"{v['mean_lat']:.3f})", v) for k, v in rep["traverses"].items()]
    for nm, v in rows:
        out.append(f"| {nm} | {v['inside_km']:.1f} | {v['wall_km']:.1f} | "
                   f"{v['gap_km']:.1f} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_png(rep, d, serre, wallmap, to_utm):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    SURFACE, TEXT, TEXT_2 = "#fcfcfb", "#0b0b0b", "#52514e"
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    r0, r1, c0, c1 = d["win"]
    z = np.nan_to_num(t["elev"][r0:r1, c0:c1])
    hs = LightSource(315, 35).hillshade(z, vert_exag=2, dx=d["res"], dy=d["res"])
    fig, ax = plt.subplots(figsize=(10, 9.5), facecolor=SURFACE)
    ax.imshow(np.where(serre, 0.45 + 0.5 * hs, 0.9), cmap="gray", vmin=0, vmax=1)
    wm = np.zeros(serre.shape + (4,), np.uint8)
    wm[wallmap & serre] = (110, 40, 160, 90)
    ax.imshow(wm)
    cols = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4")
    for r, col in zip(rep["shown"], cols):
        cells = np.array(r["cells"])
        ax.plot(cells[:, 1], cells[:, 0], color=col, lw=2.2, label=r["name"])
        steps = describe([tuple(c) for c in cells], rep["_obs"], d["res"])
        for (s, w), a, b in zip(steps, cells[:-1], cells[1:]):
            if not w:
                ax.plot([a[1], b[1]], [a[0], b[0]], color="#c81e1e", lw=4,
                        solid_capstyle="butt")
    tr = rep["line2_east"]["trace"]
    e, n = to_utm.transform([p[0] for p in tr], [p[1] for p in tr])
    ax.plot((np.array(e) - d["e0"]) / d["res"] - c0 - 0.5,
            (d["n0"] - np.array(n)) / d["res"] - r0 - 0.5, color="#00b8b8",
            lw=1.6, ls="--", label="line 2, eastern third")
    ax.plot([], [], color="#c81e1e", lw=4, label="gap: needs works")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.9, labelcolor=TEXT_2)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("Chains of natural walls through the Serre (purple: wall "
                 "ground for some direction)", color=TEXT, fontsize=11,
                 loc="left")
    fig.savefig(OUT_PNG, dpi=130, facecolor=SURFACE, bbox_inches="tight")


def main():
    t0 = time.time()
    to_utm, to_ll = transformers()
    d = load(to_utm)
    z, k, m = dem10(d)
    print(f"  10 m window {z.shape}, {time.time() - t0:.0f} s", flush=True)
    v_phi = approach(z)
    print(f"  approaches done, {time.time() - t0:.0f} s", flush=True)
    obs = obstacle50(v_phi, k, m)
    del v_phi
    serre, edge = serre_mask(d)
    obs = obs[:, :serre.shape[0], :serre.shape[1]]
    recs = chains(d, serre, edge, obs, to_ll, W_GAP)
    sens = chains(d, serre, edge, obs, to_ll, W_SENSITIVITY)[0]
    sens["name"] = f"free, W = {W_SENSITIVITY:g}"
    shown = distinct(recs, serre.shape, d["res"])
    for r in recs + [sens]:
        lon, lat = cell_lonlat(d, [r["cells"][0][0], r["cells"][-1][0]],
                               [r["cells"][0][1], r["cells"][-1][1]], to_ll)
        r["west_lat"], r["east_lat"] = float(lat[0]), float(lat[1])
        r["coords"] = [[round(float(a), 5), round(float(b), 5)] for a, b in
                       zip(*cell_lonlat(d, [c[0] for c in r["cells"]],
                                        [c[1] for c in r["cells"]], to_ll))]
        r["walls"] = [bool(w) for _, w in describe(r["cells"], obs, d["res"])]
    l2 = measure_line(line2_east(), d, serre, obs, to_utm, to_ll)
    trav = old_traverses(d, serre, obs, to_utm, to_ll)
    wallmap = np.nanmax(np.where(np.isfinite(obs), obs, 0), axis=0) >= WALL_M
    rep = {"parameters": {"R_m": R_M, "front_deg": FRONT_DEG,
                          "steep_from_deg": STEEP_FROM_DEG,
                          "steep_full_deg": STEEP_FULL_DEG,
                          "descent_weight": DESCENT_WEIGHT, "wall_m": WALL_M,
                          "w_gap": W_GAP, "effect": EFFECT},
           "all": recs, "shown": shown, "free_w_sensitivity": sens,
           "line2_east": l2, "traverses": trav,
           "wall_share_in_serre": float(wallmap[serre].mean())}
    np.savez_compressed(OBS_NPZ, obs=obs, serre=serre, win=np.array(d["win"]),
                        e0=d["e0"], n0=d["n0"], res=d["res"])
    rep["_obs"] = obs
    write_png(rep, d, serre, wallmap, to_utm)
    del rep["_obs"]
    for r in recs + [sens]:
        r.pop("cells", None)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_md(rep)
    for r in rep["shown"]:
        print(f"  {r['name']:16s} {r['length_km']:5.1f} km  walls "
              f"{r['wall_km']:5.1f}  gaps {r['gap_km']:4.1f}  longest "
              f"{r['longest_gap_km']:.2f}")
    print(f"  line 2 east, in Serre: {l2['inside_km']:.1f} km, walls "
          f"{l2['wall_km']:.1f}, gaps {l2['gap_km']:.1f}")
    print(f"  wall share of the Serre: {rep['wall_share_in_serre']:.0%}")
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_PNG}\n"
          f"  {time.time() - t0:.0f} s")


# ── Conditional: connections to the eastern third of line 2 ──────

CONNECT_JSON = os.path.join(cfg.RESULTS_DIR, "serre_connections.json")
CONNECT_MD = os.path.join(cfg.RESULTS_DIR, "serre_connections.md")
CONNECT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth",
                           "serre_connections.kmz")


def line_cells(ll, d, serre, to_utm):
    """The window cells a polyline passes through inside the Serre, in order,
    with the index of the vertex each was reached from."""
    r0, r1, c0, c1 = d["win"]
    out, seen = [], set()
    en = np.array([to_utm.transform(*c) for c in ll])
    for v, (a, b) in enumerate(zip(en[:-1], en[1:])):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / 10.0)))
        for j in range(n):
            p = a + (b - a) * j / n
            r = int(np.floor((d["n0"] - p[1]) / d["res"])) - r0
            c = int(np.floor((p[0] - d["e0"]) / d["res"])) - c0
            if (0 <= r < r1 - r0 and 0 <= c < c1 - c0 and serre[r, c]
                    and (r, c) not in seen):
                seen.add((r, c))
                out.append((r, c, v))
    return out


def gap_details(cells, steps, d, elev, water_km, to_ll):
    """Each run of gap steps: length, where, highest ground, farthest from
    water. Height and water bear on whether it could be manned in winter."""
    out, start, length = [], None, 0.0
    for k, (s, w) in enumerate(steps + [(0.0, True)]):
        if not w:
            start = k if start is None else start
            length += s
        elif start is not None:
            run = cells[start:k + 1]
            rr = [q[0] for q in run]
            cc = [q[1] for q in run]
            mid = run[len(run) // 2]
            lon, lat = cell_lonlat(d, [mid[0]], [mid[1]], to_ll)
            out.append({"length_km": length / 1000,
                        "lon": round(float(lon[0]), 4),
                        "lat": round(float(lat[0]), 4),
                        "max_elev_m": float(elev[rr, cc].max()),
                        "max_water_km": float(water_km[rr, cc].max())})
            start, length = None, 0.0
    return out


def connect():
    t0 = time.time()
    to_utm, to_ll = transformers()
    d = load(to_utm)
    z = np.load(OBS_NPZ)
    obs, serre = z["obs"], z["serre"]
    _, edge = serre_mask(d)
    r0, r1, c0, c1 = d["win"]
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    h = np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"))
    elev = np.nan_to_num(t["elev"][r0:r1, c0:c1])
    channel, _ = costs.seasonal_discharge(h["catchment"], t["land"], "winter")
    water_km = ndimage.distance_transform_edt(~channel[r0:r1, c0:c1]) * d["res"] / 1000

    l2e, i0 = line2_east(with_index=True)
    tq = line_cells(l2e, d, serre, to_utm)
    g, idx = graph(serre, obs, d["res"], W_GAP)
    rr, cc = np.nonzero(serre)
    lon, lat = cell_lonlat(d, rr, cc, to_ll)
    lon_g = np.full(serre.shape, np.nan)
    lat_g = np.full(serre.shape, np.nan)
    lon_g[rr, cc], lat_g[rr, cc] = lon, lat
    cells_of = np.argwhere(serre)
    tq_nodes = np.array([idx[r, c] for r, c, _ in tq])
    tq_vertex = {idx[r, c]: v for r, c, v in tq}

    runs_ = [("free", FREE_WEST)] + [(f"W{b[0]:.2f}", b) for b in WEST_BANDS]
    recs = []
    for name, band in runs_:
        src = idx[band_cells(edge, lat_g, lon_g, band, True)]
        dist, pred = csgraph.dijkstra(g, directed=True, indices=src,
                                      min_only=True,
                                      return_predecessors=True)[:2]
        ok = tq_nodes[np.isfinite(dist[tq_nodes])]
        tgt = ok[np.argmin(dist[ok])]
        nodes = path(pred, tgt)
        cells = [tuple(cells_of[q]) for q in nodes]
        steps = describe(cells, obs, d["res"])
        rec = {"name": name, "west_band": band, "cells": cells,
               "joins_line2_vertex": int(tq_vertex[tgt]) + i0}
        rec.update(summary(steps, cells, d, to_ll))
        rec["gaps"] = sorted(gap_details(cells, steps, d, elev, water_km, to_ll),
                             key=lambda x: -x["length_km"])
        jl, jt = cell_lonlat(d, [cells[-1][0]], [cells[-1][1]], to_ll)
        wl, wt = cell_lonlat(d, [cells[0][0]], [cells[0][1]], to_ll)
        rec["west_end"] = [round(float(wl[0]), 4), round(float(wt[0]), 4)]
        rec["join"] = [round(float(jl[0]), 4), round(float(jt[0]), 4)]
        # The rest of the Serre crossing: line 2 from the join to the Ionian
        # escarpment.
        rest = measure_line(l2e[rec["joins_line2_vertex"] - i0:], d, serre, obs,
                            to_utm, to_ll)
        rec["with_line2_rest"] = {
            "inside_km": rec["length_km"] + rest["inside_km"],
            "wall_km": rec["wall_km"] + rest["wall_km"],
            "gap_km": rec["gap_km"] + rest["gap_km"]}
        rec["coords"] = [[round(float(a), 5), round(float(b), 5)] for a, b in
                         zip(*cell_lonlat(d, [c[0] for c in cells],
                                          [c[1] for c in cells], to_ll))]
        rec["walls"] = [bool(w) for _, w in steps]
        recs.append(rec)
    shown = distinct(recs, serre.shape, d["res"])

    # For comparison: the yellow middle of candidate A, and line 2 from
    # vertex 80, measured the same way.
    y = json.load(open(os.path.join(cfg.PROJECT_ROOT, "holdout",
                                    "L0_yellow_line.geojson"), encoding="utf-8"))
    y = [c[:2] for c in y["features"][0]["geometry"]["coordinates"]]
    ref = {"yellow middle (A)": measure_line(y, d, serre, obs, to_utm, to_ll),
           "line 2 from vertex 80": measure_line(l2e[80 - i0:], d, serre, obs,
                                                 to_utm, to_ll)}
    for r in recs:
        r.pop("cells")
    rep = {"premise": "conditional on the eastern third of line 2",
           "w_gap": W_GAP, "wall_m": WALL_M, "all": recs,
           "shown": [r["name"] for r in shown],
           "reference": {k: {kk: v[kk] for kk in ("inside_km", "wall_km",
                                                  "gap_km")}
                         for k, v in ref.items()}}
    with open(CONNECT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_connect_md(rep)
    write_connect_kmz(rep, ref, l2e)
    for r in recs:
        print(f"  {r['name']:8s} {r['length_km']:5.1f} km  walls "
              f"{r['wall_km']:4.1f} ({r['wall_km'] / r['length_km']:.0%})  gaps "
              f"{r['gap_km']:4.1f}  longest {r['longest_gap_km']:.2f}  joins "
              f"line 2 at vertex {r['joins_line2_vertex']}")
    print(f"  wrote {CONNECT_JSON}\n  wrote {CONNECT_MD}\n  wrote {CONNECT_KMZ}"
          f"\n  {time.time() - t0:.0f} s")


def write_connect_md(rep):
    out = ["# Connections through the Serre to the eastern third of line 2", "",
           "Produced by `serre_chains.py connect`. **Conditional on the eastern "
           "third of line 2**: it is the premise, not under test. Chains for "
           "the line from the Tyrrhenian escarpment to any point of the third "
           "inside the Serre, with the measure and gap cost of the "
           f"unconditional chains (wall: {rep['wall_m']:.0f} m of steep "
           f"ground within {R_M:.0f} m; gap cost W = {rep['w_gap']:g}).", "",
           "| connection | west end | joins line 2 at | length | walls | wall "
           "share | gaps | longest gap | whole Serre crossing with line 2: "
           "walls / length |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rep["all"]:
        w = r["with_line2_rest"]
        out.append(
            f"| {r['name']}{' (shown)' if r['name'] in rep['shown'] else ''} | "
            f"{r['west_end'][1]:.3f} N {r['west_end'][0]:.3f} E | vertex "
            f"{r['joins_line2_vertex']} ({r['join'][1]:.3f} N "
            f"{r['join'][0]:.3f} E) | {r['length_km']:.1f} | {r['wall_km']:.1f} "
            f"| {r['wall_km'] / r['length_km']:.0%} | {r['gap_km']:.1f} | "
            f"{r['longest_gap_km']:.2f} | {w['wall_km']:.1f} / "
            f"{w['inside_km']:.1f} ({w['wall_km'] / w['inside_km']:.0%}) |")
    out += ["", "For comparison, the same measure:", ""]
    for k, v in rep["reference"].items():
        share = v["wall_km"] / v["inside_km"] if v["inside_km"] else 0
        out.append(f"- {k}: {v['inside_km']:.1f} km inside the Serre, walls "
                   f"{v['wall_km']:.1f} ({share:.0%}), gaps {v['gap_km']:.1f}.")
    out += ["", "## Gaps over 100 m on the connections shown", "",
            "Highest ground and farthest distance from a winter watercourse "
            "along each gap: whether it could be manned in winter.", "",
            "| connection | gap | at | highest | farthest from water |",
            "|---|---|---|---|---|"]
    for r in rep["all"]:
        if r["name"] not in rep["shown"]:
            continue
        for gp in r["gaps"]:
            if gp["length_km"] < 0.1:
                continue
            out.append(f"| {r['name']} | {gp['length_km']:.2f} km | "
                       f"{gp['lat']:.3f} N {gp['lon']:.3f} E | "
                       f"{gp['max_elev_m']:.0f} m | {gp['max_water_km']:.1f} km |")
    with open(CONNECT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_connect_kmz(rep, ref, l2e):
    import zipfile
    green, red, cyan, grey = "ff32cd32", "ff1e1ec8", "ffffff00", "ffdcdcdc"

    def runs(coords, flags, colour_of, width):
        items, start = [], 0
        for i in range(1, len(flags) + 1):
            if i == len(flags) or flags[i] != flags[start]:
                col = colour_of(flags[start])
                if col:
                    seg = coords[start:min(i + 1, len(coords))]
                    items.append(
                        f"<Placemark><Style><LineStyle><color>{col}</color>"
                        f"<width>{width}</width></LineStyle></Style><LineString>"
                        f"<tessellate>1</tessellate><coordinates>"
                        + " ".join(f"{a:.5f},{b:.5f},0" for a, b in seg)
                        + "</coordinates></LineString></Placemark>")
                start = i
        return "".join(items)

    folders = []
    for r in rep["all"]:
        vis = int(r["name"] in rep["shown"])
        gaps = "".join(
            f"<Placemark><name>{gp['length_km']:.2f} km</name><description>"
            f"<![CDATA[Gap: needs works. Highest ground {gp['max_elev_m']:.0f} m, "
            f"farthest from a winter watercourse {gp['max_water_km']:.1f} km."
            f"]]></description><Point><coordinates>{gp['lon']},{gp['lat']},0"
            f"</coordinates></Point></Placemark>"
            for gp in r["gaps"] if gp["length_km"] >= 0.3)
        folders.append(
            f"<Folder><name>{r['name']}: {r['length_km']:.1f} km, walls "
            f"{r['wall_km']:.1f}, gaps {r['gap_km']:.1f}</name><visibility>{vis}"
            f"</visibility>"
            + runs(r["coords"], r["walls"] + [r["walls"][-1]],
                   lambda w: green if w else red, 5)
            + f"<Folder><name>gaps of 0.3 km or more</name>{gaps}</Folder>"
            + "</Folder>")
    for k, v in ref.items():
        tr = v["trace"]
        flags = [("w" if p[3] else "g") if p[2] else None for p in tr]
        folders.append(f"<Folder><name>{k}, same measure</name><visibility>0"
                       f"</visibility>" + runs(
                           [(p[0], p[1]) for p in tr], flags,
                           lambda f: {"w": green, "g": red}.get(f), 3)
                       + "</Folder>")
    folders.append(
        f"<Placemark><name>Line 2, eastern third (the premise)</name><Style>"
        f"<LineStyle><color>{cyan}</color><width>3</width></LineStyle></Style>"
        f"<LineString><tessellate>1</tessellate><coordinates>"
        + " ".join(f"{a:.6f},{b:.6f},0" for a, b in l2e)
        + "</coordinates></LineString></Placemark>")
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Connections through the Serre to line 2 (conditional)</name>
<description><![CDATA[Conditional on the eastern third of line 2. Chains for
the line from the Tyrrhenian escarpment to any point of the third inside the
Serre. Green: natural wall (an attacker from the front must gain at least
{WALL_M:.0f} m on steep ground within {R_M:.0f} m by the easiest approach).
Red: gap, needs works.]]></description>
{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(CONNECT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if len(sys.argv) > 1 and sys.argv[1] == "connect":
        connect()
    else:
        main()
