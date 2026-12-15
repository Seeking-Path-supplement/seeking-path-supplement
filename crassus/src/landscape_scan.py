"""
Where can the army go north, and what would it take to close the way?
=====================================================================

Steps 2 and 3 of the landscape analysis. No drawn line is an input.

A barrier is tried as a straight line of constant northing from sea to sea, at
every kilometre from the toe to north of the isthmus. For each line the army
chooses where to cross. The cheapest route that crosses at cell c costs

    P(c) = D_south(c) + D_north(c)

D_south is the movement cost from the toe to c without going north of the line,
D_north the cost from c to the northern edge without coming back south of it.
Every alternative is in the profile: the army takes the minimum, and if that is
closed, the next.

What Rome must close is everything that would be cheaper than the target:

    works(E) = length of the line where P(c) < min P + E

Close those stretches and the cheapest remaining crossing costs E more than the
best one did. That is the barrier effect, and works(E) is the artificial work
that buys it. A line where works(E) stays short as E grows is one where the
terrain closes most of the frontage and leaves a few narrow openings. The
stretches themselves are the openings, and the places to look.

E is in kilometre-equivalents: the effort of walking that far on flat, low,
watered ground. Twenty is about a day's march for an army with baggage.

What this does not do
---------------------
A straight line is a simplification. A real barrier follows the ground, so the
scan ranks zones and finds openings; it does not draw the line. Because D_south
and D_north run through the ground on either side, obstacles a few kilometres
in front of or behind the line count, which is most of what following the
ground would buy. Observation, holding cost and the Roman side's logistics are
not in it.

Outside the 10 m model, which ends at about 38.62 N in the east and 16.05 E in
the west, steps are priced from the 50 m elevation alone. Those steps are
cheaper in broken ground, so lines south of the 10 m model are not compared
with lines inside it except in the 50 m-only variant.

    python src/landscape_scan.py            all variants not yet saved
    python src/landscape_scan.py <variant>  one variant, e.g. base
    python src/landscape_scan.py openings   openings KMZ from the saved scan
"""

import json
import os
import sys
import time

import numpy as np
from scipy import ndimage
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs
import mass_corridors as mc
import movement_profile as mp
from guard import assert_sealed

EFFECTS_KM = (5.0, 10.0, 20.0, 40.0)
LAT_FROM, LAT_TO = 38.40, 39.10
LAT_REF_LON = 16.35          # rows are labelled by their latitude here
SPACING_BASE_KM = 1.0
SPACING_VARIANT_KM = 2.0
TILE = 200                   # 50 m cells per tile side for the 10 m pass
FLAT_RANGE_M = 0.02          # a 50 m window this flat is a water surface
FLAT_MIN_KM2 = 0.2

BASE = {"ref": mp.SLOPE_REF_DEG, "scenario": cfg.PALEO_DEFAULT,
        "marsh": mp.MARSH_COST, "use_10m": True, "reservoir": "flat"}
VARIANTS = {
    "base": {},
    "reservoir_impassable": {"reservoir": "impassable"},
    "slope_ref_18": {"ref": 18.0},
    "slope_ref_28": {"ref": 28.0},
    "paleo_conservative": {"scenario": "conservative"},
    "paleo_maximal": {"scenario": "maximal"},
    "marsh_half": {"marsh": mp.MARSH_COST * 0.5},
    "marsh_double": {"marsh": mp.MARSH_COST * 2.0},
    "only_50m": {"use_10m": False},
}


# ── The surfaces ─────────────────────────────────────────────────

def regional():
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"),
                     allow_pickle=False))
    h = dict(np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                     allow_pickle=False))
    return t, h


def profile_steps(elev50, e0, n0, res, ref):
    """Step costs on the whole 50 m grid: from the 10 m profile inside the 10 m
    model, from the 50 m elevation outside it. Also the 10 m footprint and the
    flat water surfaces, both on the 50 m grid."""
    import rasterio
    from rasterio.windows import Window

    steps = mp.naive_steps(elev50, res, ref)
    footprint = np.zeros(elev50.shape, bool)
    flat_count = np.zeros(elev50.shape, np.uint8)
    path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
    with rasterio.open(path) as src:
        hh10, ww10 = src.height, src.width
        roff = int(round((n0 - src.transform.f) / res))
        coff = int(round((src.transform.c - e0) / res))
        h50, w50 = hh10 // mp.SUB, ww10 // mp.SUB
        nodata = src.nodata if src.nodata is not None else -9999.0
        footprint[roff:roff + h50, coff:coff + w50] = True
        for r0 in range(0, h50, TILE):
            for c0 in range(0, w50, TILE):
                r1, c1 = min(r0 + TILE, h50), min(c0 + TILE, w50)
                lo_r = max(0, mp.SUB * r0 - mp.SUB)
                hi_r = min(hh10, mp.SUB * r1 + mp.SUB)
                lo_c = max(0, mp.SUB * c0 - mp.SUB)
                hi_c = min(ww10, mp.SUB * c1 + mp.SUB)
                z = src.read(1, window=Window(lo_c, lo_r, hi_c - lo_c,
                                              hi_r - lo_r)).astype(np.float32)
                miss = (z == nodata) | ~np.isfinite(z)
                z[miss] = 0.0
                sub, theta = mp.substep_costs(z, ref)
                off = (mp.SUB * r0 - lo_r, mp.SUB * c0 - lo_c)
                st, _ = mp.step_costs(sub, theta, (r1 - r0, c1 - c0), off)
                for name, _, _ in mp.AXES:
                    tgt = steps[name][roff + r0:roff + r1, coff + c0:coff + c1]
                    ok = np.isfinite(st[name])
                    tgt[ok] = st[name][ok]
                lo = ndimage.minimum_filter(z, size=5)
                hi = ndimage.maximum_filter(z, size=5)
                flat = ~miss & (hi - lo < FLAT_RANGE_M) & (z > 3.0)
                core = flat[off[0]:off[0] + mp.SUB * (r1 - r0),
                            off[1]:off[1] + mp.SUB * (c1 - c0)]
                cnt = core.reshape(r1 - r0, mp.SUB, c1 - c0, mp.SUB).sum((1, 3))
                flat_count[roff + r0:roff + r1, coff + c0:coff + c1] = cnt
    flat = flat_count >= (mp.SUB * mp.SUB + 1) // 2
    lab, n = ndimage.label(flat)
    sizes = np.bincount(lab.ravel()) * res * res / 1e6
    keep = np.flatnonzero(sizes >= FLAT_MIN_KM2)
    keep = keep[keep > 0]
    water = np.isin(lab, keep)
    return steps, footprint, water, lab, keep, sizes


def surfaces(p, t, h):
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    sea, land, wet = costs.apply_scenario(t["elev"], t["sea"], t["land"],
                                          p["scenario"])
    channel, discharge = costs.seasonal_discharge(h["catchment"], land,
                                                  mp.SEASON)
    d_water = ndimage.distance_transform_edt(~channel, sampling=res)
    z = np.nan_to_num(t["elev"], nan=0.0).astype(np.float32)
    f_alt = np.clip((z - mc.ALTITUDE_FREE_M)
                    / (mc.ALTITUDE_HARD_M - mc.ALTITUDE_FREE_M), 0.0, 1.0)
    f_water = np.clip(d_water / mc.WATER_NEED_M, 0.0, 1.0)
    extra = (mp.LOGISTIC_WEIGHT * (f_alt + f_water)
             + mp.RIVER_WEIGHT * discharge
             + p["marsh"] * wet.astype(np.float32)).astype(np.float32)
    if p["use_10m"]:
        steps, footprint, water, lab, keep, sizes = profile_steps(
            z, e0, n0, res, p["ref"])
    else:
        steps = mp.naive_steps(z, res, p["ref"])
        footprint = water = None
        lab, keep, sizes = None, [], None
    if p["reservoir"] == "impassable" and water is not None:
        land = land & ~water
    return {"res": res, "e0": e0, "n0": n0, "land": land, "wet": wet,
            "steps": steps, "extra": extra, "footprint": footprint,
            "water": water, "water_lab": lab, "water_keep": keep,
            "water_sizes": sizes}


# ── The scan ─────────────────────────────────────────────────────

def scan_rows(spacing_km, t):
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    tr = t["transform"]
    n0, res = float(tr[5]), float(t["res"])
    out = []
    k = 0
    while LAT_FROM + k * spacing_km / 111.2 <= LAT_TO + 1e-9:
        lat = LAT_FROM + k * spacing_km / 111.2
        _, n = tf.transform(LAT_REF_LON, lat)
        out.append((round(lat, 3), int(round((n0 - n) / res))))
        k += 1
    return out


def runs(cols):
    """Contiguous stretches of a sorted column list, as (first, last)."""
    if cols.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(cols) > 1)
    starts = np.concatenate([[0], breaks + 1])
    ends = np.concatenate([breaks, [cols.size - 1]])
    return [(int(cols[a]), int(cols[b])) for a, b in zip(starts, ends)]


def scan(s, rows, row_south, keep_profiles=False):
    land, res = s["land"], s["res"]
    g, idx = mp.build_graph({"land": land, "res": res}, s["steps"],
                            extra=s["extra"])
    g = g.tocsr()
    counts = land.sum(axis=1)
    first = np.concatenate([[0], np.cumsum(counts)])
    cells = np.argwhere(land)
    src_s = np.arange(first[row_south], first[-1])
    src_n = np.arange(first[0], first[1])
    results, profiles = [], {}
    for lat, r in rows:
        a, b = first[r], first[r + 1]
        if b == a:
            continue
        south = g[a:, a:]
        ds = csgraph.dijkstra(south, directed=False, indices=src_s - a,
                              min_only=True)[:b - a]
        north = g[:b, :b]
        dn = csgraph.dijkstra(north, directed=False, indices=src_n,
                              min_only=True)[a:b]
        p = (ds + dn) / 1000.0
        cols = cells[a:b, 1]
        ok = np.isfinite(p)
        if not ok.any():
            continue
        pstar = float(p[ok].min())
        rec = {"lat": lat, "row": int(r), "land_km": float(ok.sum() * res / 1000),
               "pstar_km": pstar, "works_km": {}, "openings": {}}
        if s["footprint"] is not None:
            rec["in_10m"] = float(s["footprint"][r, cols[ok]].mean())
        for e in EFFECTS_KM:
            m = ok & (p < pstar + e)
            rec["works_km"][str(e)] = float(m.sum() * res / 1000)
            ops = []
            for c_a, c_b in runs(np.sort(cols[m])):
                seg = (cols >= c_a) & (cols <= c_b) & ok
                ops.append({"col_from": c_a, "col_to": c_b,
                            "width_km": float((c_b - c_a + 1) * res / 1000),
                            "excess_km": float(p[seg].min() - pstar)})
            rec["openings"][str(e)] = ops
        results.append(rec)
        if keep_profiles:
            profiles[r] = (cols, p)
        print(f"    {lat:.3f} N  P* {pstar:6.1f}  works "
              + "  ".join(f"{rec['works_km'][str(e)]:5.2f}" for e in EFFECTS_KM),
              flush=True)
    return results, profiles, g, idx


# ── The corridor map and the cheapest route ──────────────────────

def corridor(s, g, row_south):
    land = s["land"]
    counts = land.sum(axis=1)
    first = np.concatenate([[0], np.cumsum(counts)])
    src_s = np.arange(first[row_south], first[-1])
    src_n = np.arange(first[0], first[1])
    ds, pred = csgraph.dijkstra(g, directed=False, indices=src_s,
                                min_only=True, return_predecessors=True)[:2]
    dn = csgraph.dijkstra(g, directed=False, indices=src_n, min_only=True)
    total = (ds + dn) / 1000.0
    tstar = float(np.nanmin(total[np.isfinite(total)]))
    best = src_n[np.argmin(ds[src_n])]
    route = [best]
    while pred[route[-1]] >= 0:
        route.append(pred[route[-1]])
    excess = np.full(land.shape, np.nan, np.float32)
    excess[land] = total - tstar
    return excess, tstar, np.argwhere(land)[route]


# ── Output ───────────────────────────────────────────────────────

def lonlat(s, r, c):
    from pyproj import Transformer
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    lon, lat = tb.transform(s["e0"] + (np.asarray(c) + 0.5) * s["res"],
                            s["n0"] - (np.asarray(r) + 0.5) * s["res"])
    return np.asarray(lon), np.asarray(lat)


def overlay_png(excess, path, rows):
    from PIL import Image
    r0, r1 = rows
    ex = excess[r0:r1]
    rgba = np.zeros(ex.shape + (4,), np.uint8)
    classes = ((2.0, (200, 30, 30, 170)), (5.0, (240, 120, 20, 150)),
               (10.0, (250, 200, 40, 120)), (20.0, (250, 240, 150, 80)))
    done = np.zeros(ex.shape, bool)
    for lim, col in classes:
        m = ~done & np.isfinite(ex) & (ex <= lim)
        rgba[m] = col
        done |= m
    Image.fromarray(rgba, "RGBA").save(path, optimize=True)


def write_kmz(s, base, excess, route, tstar, best_rows, path):
    import zipfile
    land = s["land"]
    rows_any = np.flatnonzero(land.any(axis=1))
    r0 = max(0, min(r for _, r in [(x["lat"], x["row"]) for x in base]) - 200)
    r1 = min(land.shape[0], rows_any.max() + 1)
    png = os.path.join(cfg.RESULTS_DIR, "google_earth", "_corridor.png")
    overlay_png(excess, png, (r0, r1))
    w = land.shape[1]
    lon, lat = lonlat(s, [r1 - 0.5, r1 - 0.5, r0 - 0.5, r0 - 0.5],
                      [-0.5, w - 0.5, w - 0.5, -0.5])
    quad = " ".join(f"{a:.6f},{b:.6f}" for a, b in zip(lon, lat))

    def colour(excess_km):
        if excess_km < 2.0:
            return "ff1e1ec8"
        if excess_km < 5.0:
            return "ff1478f0"
        if excess_km < 10.0:
            return "ff28c8fa"
        return "ff96f0fa"

    def row_folder(rec, visible, eff="20.0"):
        items = []
        for op in rec["openings"][eff]:
            lo, la = lonlat(s, [rec["row"], rec["row"]],
                            [op["col_from"] - 0.5, op["col_to"] + 0.5])
            items.append(
                f"<Placemark><name>{op['width_km']:.2f} km, +"
                f"{op['excess_km']:.1f}</name><description><![CDATA["
                f"Opening {op['width_km']:.2f} km wide. Crossing here costs "
                f"{op['excess_km']:.1f} km-equivalent more than the best "
                f"crossing of this line.]]></description><Style><LineStyle>"
                f"<color>{colour(op['excess_km'])}</color><width>5</width>"
                f"</LineStyle></Style><LineString><tessellate>1</tessellate>"
                f"<coordinates>{lo[0]:.6f},{la[0]:.6f},0 {lo[1]:.6f},"
                f"{la[1]:.6f},0</coordinates></LineString></Placemark>")
        wk = rec["works_km"]
        return (f"<Folder><name>{rec['lat']:.2f} N  works {wk['10.0']:.1f} / "
                f"{wk['20.0']:.1f} km</name><visibility>{int(visible)}"
                f"</visibility>{''.join(items)}</Folder>")

    every2 = [rec for k, rec in enumerate(base) if k % 2 == 0]
    rlon, rlat = lonlat(s, route[:, 0], route[:, 1])
    rcoords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(rlon, rlat))
    water = ""
    if s["water"] is not None:
        for k in s["water_keep"]:
            rr, cc = np.nonzero(s["water_lab"] == k)
            wl, wa = lonlat(s, [rr.mean()], [cc.mean()])
            water += (f"<Placemark><name>flat water {s['water_sizes'][k]:.2f} "
                      f"km2</name><Point><coordinates>{wl[0]:.6f},{wa[0]:.6f},0"
                      f"</coordinates></Point></Placemark>")
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2"><Document>
<name>Landscape scan: corridors and openings</name>
<description><![CDATA[No drawn line is an input. Movement cost from the 10 m
profile under a 50 m network, paleo scenario '{BASE['scenario']}', winter.
Corridor: how much dearer than the best route from the toe to the north
(best {tstar:.0f} km-equivalent) a route through each cell is: red up to 2,
orange 5, yellow 10, pale 20 km-equivalent. Openings: for straight lines of
constant northing, the stretches Rome would have to close for a barrier effect
of 20 km-equivalent; colour by how much dearer crossing there is than the best
crossing of the same line.]]></description>
<GroundOverlay><name>Corridor: excess over the best route</name>
<Icon><href>corridor.png</href></Icon><gx:LatLonQuad><coordinates>{quad}</coordinates></gx:LatLonQuad></GroundOverlay>
<Placemark><name>Cheapest route, toe to north</name><Style><LineStyle><color>ffffffff</color><width>3</width></LineStyle></Style>
<LineString><tessellate>1</tessellate><coordinates>{rcoords}</coordinates></LineString></Placemark>
<Folder><name>Lines with least works for 10 km-equivalent</name>{''.join(row_folder(r, True) for r in best_rows)}</Folder>
<Folder><name>Openings on every second line (2 km)</name><visibility>0</visibility>{''.join(row_folder(r, False) for r in every2)}</Folder>
<Folder><name>Flat water surfaces in the 10 m model</name>{water}</Folder>
</Document></kml>"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", doc)
        z.write(png, "corridor.png")
    os.remove(png)


def write_openings_kmz(report, path, n_best=3):
    """Openings for each barrier effect, from the saved scan alone: the lines
    with least works at that effect, and every second line, hidden."""
    import zipfile
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    tr = t["transform"]
    s = {"e0": float(tr[2]), "n0": float(tr[5]), "res": float(t["res"])}
    base = report["variants"]["base"]
    classes = ((2.0, "ff1e1ec8", "under 2"), (5.0, "ff1478f0", "2-5"),
               (10.0, "ff28c8fa", "5-10"), (20.0, "ff96f0fa", "10-20"),
               (1e9, "ffd2c8b4", "20-40"))

    def placemarks(rec, eff):
        items = []
        for op in rec["openings"][eff]:
            col = next(c for lim, c, _ in classes if op["excess_km"] < lim)
            lo, la = lonlat(s, [rec["row"], rec["row"]],
                            [op["col_from"] - 0.5, op["col_to"] + 0.5])
            items.append(
                f"<Placemark><name>{op['width_km']:.2f} km, +"
                f"{op['excess_km']:.1f}</name><description><![CDATA["
                f"Opening {op['width_km']:.2f} km wide, from {lo[0]:.4f} E to "
                f"{lo[1]:.4f} E. Crossing here costs {op['excess_km']:.1f} "
                f"km-equivalent more than the best crossing of this line."
                f"]]></description><Style><LineStyle><color>{col}</color>"
                f"<width>6</width></LineStyle></Style><LineString><tessellate>1"
                f"</tessellate><coordinates>{lo[0]:.6f},{la[0]:.6f},0 "
                f"{lo[1]:.6f},{la[1]:.6f},0</coordinates></LineString>"
                f"</Placemark>")
        return "".join(items)

    folders = []
    for eff in ("10.0", "20.0", "40.0"):
        best = best_lines(base, n=n_best, key=eff)
        inner = "".join(
            f"<Folder><name>{r['lat']:.3f} N: works {r['works_km'][eff]:.1f} km"
            f"</name>{placemarks(r, eff)}</Folder>" for r in best)
        every2 = "".join(
            f"<Folder><name>{r['lat']:.3f} N: works {r['works_km'][eff]:.1f} km"
            f"</name><visibility>0</visibility>{placemarks(r, eff)}</Folder>"
            for k, r in enumerate(base) if k % 2 == 0)
        folders.append(
            f"<Folder><name>Barrier effect {float(eff):g} km-equivalent</name>"
            f"<visibility>{int(eff == '40.0')}</visibility>"
            f"<Folder><name>{n_best} lines with least works</name>{inner}"
            f"</Folder><Folder><name>every second line</name><visibility>0"
            f"</visibility>{every2}</Folder></Folder>")
    legend = ", ".join(f"{name}" for _, _, name in classes)
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Landscape scan: openings by barrier effect</name>
<description><![CDATA[For straight lines of constant northing, the stretches
Rome would have to close so that the cheapest remaining crossing costs E
km-equivalent more than the best one. Colour by how much dearer crossing there
is than the best crossing of the same line, in km-equivalent: {legend}. No drawn
line is an input.]]></description>
{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", doc)


def best_lines(base, n=5, min_gap_km=4.0, key="10.0"):
    cand = [r for r in base if r.get("in_10m", 0) > 0.9]
    cand.sort(key=lambda r: r["works_km"][key])
    out = []
    for r in cand:
        if all(abs(r["lat"] - o["lat"]) * 111.2 >= min_gap_km for o in out):
            out.append(r)
        if len(out) == n:
            break
    return sorted(out, key=lambda r: r["lat"])


def write_md(report, path):
    b = report["variants"]["base"]
    lines = [
        "# Landscape scan: corridors and openings",
        "",
        "Produced by `landscape_scan.py`. No drawn line is an input. Method in "
        "the module docstring. E and works in km; E is km-equivalent of flat, "
        "low, watered ground.",
        "",
        f"Cheapest route from the toe to the northern edge: "
        f"{report['tstar_km']:.0f} km-equivalent.",
        "",
        "## Base case, every second line",
        "",
        "`works E` is the length of the line Rome must close so that the "
        "cheapest remaining crossing costs E more than the best one. "
        "`openings` counts the separate stretches at E = 10. `in 10 m` is the "
        "share of the line inside the 10 m model.",
        "",
        "| lat (at 16.35 E) | P* | works 5 | works 10 | works 20 | works 40 "
        "| openings at 10 | in 10 m |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for k, r in enumerate(b):
        if k % 2:
            continue
        w = r["works_km"]
        lines.append(
            f"| {r['lat']:.3f} | {r['pstar_km']:.0f} | {w['5.0']:.2f} | "
            f"{w['10.0']:.2f} | {w['20.0']:.2f} | {w['40.0']:.2f} | "
            f"{len(r['openings']['10.0'])} | {r.get('in_10m', 0):.2f} |")
    lines += ["", "## Least works for E = 10, inside the 10 m model", ""]
    for r in report["best_lines"]:
        ops = ", ".join(f"{o['width_km']:.2f} km (+{o['excess_km']:.1f})"
                        for o in r["openings"]["10.0"])
        lines.append(f"- **{r['lat']:.3f} N**: works {r['works_km']['10.0']:.2f}"
                     f" km at E = 10, {r['works_km']['20.0']:.2f} km at E = 20. "
                     f"Openings at E = 10: {ops}.")
    lines += ["", "## Variants: works at E = 10, every fourth kilometre", ""]
    names = list(report["variants"])
    lats = [r["lat"] for r in report["variants"]["slope_ref_18"]] \
        if "slope_ref_18" in report["variants"] else []
    lines.append("| lat | " + " | ".join(names) + " |")
    lines.append("|---|" + "---|" * len(names))
    for lat in lats[::2]:
        row = []
        for nm in names:
            hit = [r for r in report["variants"][nm]
                   if abs(r["lat"] - lat) < 6e-4]
            row.append(f"{hit[0]['works_km']['10.0']:.2f}" if hit else "")
        lines.append(f"| {lat:.3f} | " + " | ".join(row) + " |")
    lines += ["", "## Flat water surfaces in the 10 m model", ""]
    for f in report.get("flat_water", []):
        lines.append(f"- {f['area_km2']:.2f} km2 at {f['lat']:.4f} N "
                     f"{f['lon']:.4f} E")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def main(which):
    assert_sealed("landscape scan")
    t, h = regional()
    tr = t["transform"]
    n0, res = float(tr[5]), float(t["res"])
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    _, n_south = tf.transform(15.90, mc.SOUTH_LAT_MAX)
    row_south = int(round((n0 - n_south) / res))

    out_json = os.path.join(cfg.RESULTS_DIR, "landscape_scan.json")
    report = {"effects_km": EFFECTS_KM, "base_parameters": BASE,
              "variants": {}, "variant_parameters": VARIANTS}
    if os.path.exists(out_json):
        with open(out_json, encoding="utf-8") as fh:
            report.update({k: v for k, v in json.load(fh).items()
                           if k in ("variants", "tstar_km", "best_lines",
                                    "flat_water")})
    names = list(VARIANTS) if which == "all" else [which]
    for name in names:
        if which == "all" and name != "base" and name in report["variants"]:
            print(f"  {name}: already in {out_json}; delete it to redo")
            continue
        p = dict(BASE, **VARIANTS[name])
        t0 = time.time()
        print(f"  {name}: building surfaces {p}", flush=True)
        s = surfaces(p, t, h)
        spacing = SPACING_BASE_KM if name == "base" else SPACING_VARIANT_KM
        rows = scan_rows(spacing, t)
        res_rows, _, g, idx = scan(s, rows, row_south)
        report["variants"][name] = res_rows
        if name == "base":
            excess, tstar, route = corridor(s, g, row_south)
            report["tstar_km"] = tstar
            report["best_lines"] = best_lines(res_rows)
            water = []
            if s["water"] is not None:
                for k in s["water_keep"]:
                    rr, cc = np.nonzero(s["water_lab"] == k)
                    wl, wa = lonlat(s, [rr.mean()], [cc.mean()])
                    water.append({"lon": float(wl[0]), "lat": float(wa[0]),
                                  "area_km2": float(s["water_sizes"][k])})
            report["flat_water"] = water
            kmz = os.path.join(cfg.RESULTS_DIR, "google_earth",
                               "landscape_scan.kmz")
            write_kmz(s, res_rows, excess, route, tstar,
                      report["best_lines"], kmz)
            print(f"  wrote {kmz}")
        del s, g
        print(f"  {name}: {time.time() - t0:.0f} s", flush=True)
        with open(out_json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=1)
        write_md(report, os.path.join(cfg.RESULTS_DIR, "landscape_scan.md"))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "openings":
        with open(os.path.join(cfg.RESULTS_DIR, "landscape_scan.json"),
                  encoding="utf-8") as fh:
            write_openings_kmz(json.load(fh), os.path.join(
                cfg.RESULTS_DIR, "google_earth", "landscape_openings.kmz"))
    else:
        main(sys.argv[1] if len(sys.argv) > 1 else "all")
