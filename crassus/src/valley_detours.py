"""Crossing a valley or building round its head: an exploratory comparison.

STATUS. Exploratory. This records the geometric alternatives at the places
where the traced line drops into a valley and climbs out again. It is not a
decision rule for the alignment and not evidence for any historical choice.
The band model gives it its place: it generates local
alternatives at level 2; it does not discriminate between them.

INPUT. The path "Crassus terrain path lenth" in Google Earth My Places, traced
by the author on 10 Dec 2026 along the pinned line (folder "Forsvarstrase v2"),
with the gate drawn from R5 to just before T60 and both ends taken to the
sea. Each drawn state is saved to holdout/L2_terrain_path_<stamp>.geojson.

WHAT IS COMPUTED, AND THE ASSUMPTIONS IN EACH STEP
1. Places. A 10 m point on the path is a valley floor when the path, smoothed
   over 30 m, rises at least DIP_MIN_M on both sides within DIP_WINDOW_M.
   This also catches small dips in the drawing that are not valleys (k10 b).
2. Level. The lower of the two highest points within DIP_WINDOW_M on each
   side, less TOL_M for elevation noise.
3. Crossing. The path as drawn between the last point at or above the level
   before the floor and the first after it.
4. Detour. The shortest way between the same two points that never goes below
   the level, on the 10 m DEM, 8-connected, smoothed over 5 cells, searched
   within BOX_M of the floor. It is the shortest full detour: a geometric
   bound, not a line a Roman engineer would necessarily have laid. "None"
   means none inside the search box; that is a limit of the search, not of
   the terrain.
5. Measure. Both are measured with the article's route measure
   (route_obstacle.measure: wall = 12 m of steep height, zone behind 100 m).
   The ground in front is the right-hand side in the walking direction, so a
   detour walked west to east has the valley in front. A straight relief
   share (ground 12 m or more lower within 150 m to the right) is given
   beside it as a check. The route measure lets the attacker climb a valley
   side obliquely where it is gentlest, so it gives detours less wall.
6. Cost. Per km: open ground 1 + H, natural wall F + H, with F = works on a
   natural edge relative to ditch and rampart on open ground, and H = holding
   cost per km of line. Defaults F = H = 0.25; also (0.1, 0) and (0.5, 0.5).
   These are stated assumptions, not Roman cost ratios.

NOT REPRESENTED. Building across a stream bed or a steep, unstable valley side
is costed like open ground. Flooding in winter is not represented. A third
solution, closing the valley at a narrowing between the drawn crossing and
the head (P in the pin vocabulary, moved along the valley), is not computed.
The column "detour wins if crossing costs" gives the factor by which crossing
works would have to be dearer per km for the detour to be cheaper.

Usage: python src/valley_detours.py
"""
import json
import os
import shutil
import sys
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from pyproj import Geod
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_lines as cl
import config as cfg
import defence_pins as dp
import line_obstacle as lo
import route_obstacle as ro
import serre_chains as sc

PATH_NAME = "Crassus terrain path lenth"
DIP_WINDOW_M = 1000.0
DIP_MIN_M = 15.0
TOL_M = 5.0
BOX_M = 5000.0
F, H = 0.25, 0.25
SENS = ((0.10, 0.0), (0.25, 0.25), (0.50, 0.50))
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "valley_detours.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "valley_detours.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "valley_detours.kmz")
KML = dp.KML
GEOD = Geod(ellps="WGS84")


# ── Input ────────────────────────────────────────────────────────

def read_path():
    root = ET.parse(dp.MYPLACES).getroot()
    for pm in root.iter(KML + "Placemark"):
        if (pm.findtext(KML + "name") or "").strip() == PATH_NAME:
            text = pm.find(f".//{KML}LineString/{KML}coordinates").text
            return [tuple(float(v) for v in t.split(",")[:2]) for t in text.split()]
    raise SystemExit(f"No path named '{PATH_NAME}' in My Places.")


def save_holdout(co):
    """Save the path as drawn, once per drawn state; earlier states are kept."""
    import glob
    for f in sorted(glob.glob(os.path.join(cl.HOLDOUT, "L2_terrain_path*.geojson"))):
        with open(f, encoding="utf-8") as fh:
            if json.load(fh)["features"][0]["geometry"]["coordinates"] == [list(c) for c in co]:
                return f
    stamp = time.strftime("%Y-%m-%dT%H%M", time.localtime(os.path.getmtime(dp.MYPLACES)))
    path = os.path.join(cl.HOLDOUT, f"L2_terrain_path_{stamp}.geojson")
    feat = {"type": "Feature",
            "properties": {"name": PATH_NAME,
                           "source": "Google Earth, traced by the author; read from My "
                                     f"Places (myplaces.kml, saved {stamp})",
                           "note": "Terrain-following path from sea to sea along the "
                                   "pinned line, gate R5 to T60, both ends to the "
                                   "modern coast.",
                           "points": len(co)},
            "geometry": {"type": "LineString", "coordinates": [list(c) for c in co]}}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"type": "FeatureCollection", "features": [feat]}, fh, indent=1,
                  ensure_ascii=False)
    return path


def geod_km(ll):
    lon, lat = np.asarray(ll, float).T
    return float(GEOD.line_length(lon, lat) / 1000)


# ── Steps ────────────────────────────────────────────────────────

def profile(D):
    dem = lo.Dem([D], margin=300)
    z = dem.sample(dem.z, D[:, 0], D[:, 1])
    c = np.r_[0, np.cumsum(np.hypot(*np.diff(D, axis=0).T))]
    ok = ~np.isnan(z)
    z = np.interp(c, c[ok], z[ok])
    return np.convolve(z, np.ones(3) / 3, mode="same")


def floors(zs):
    w = int(DIP_WINDOW_M / lo.STEP_M)
    out = []
    for i in range(1, len(zs) - 1):
        if not (zs[i] <= zs[i - 1] and zs[i] <= zs[i + 1]):
            continue
        a, b = max(0, i - w), min(len(zs), i + w + 1)
        if zs[i] > zs[a:b].min():
            continue
        if min(zs[a:i].max(), zs[i:b].max()) - zs[i] >= DIP_MIN_M:
            out.append(i)
    return out


def detour(D, zs, i):
    w = int(DIP_WINDOW_M / lo.STEP_M)
    a0, b0 = max(0, i - w), min(len(zs), i + w + 1)
    h = min(zs[a0:i].max(), zs[i:b0].max()) - TOL_M
    a = i - 1
    while a > 0 and zs[a] < h:
        a -= 1
    b = i + 1
    while b < len(zs) - 1 and zs[b] < h:
        b += 1
    rec = {"a": a, "b": b, "level_m": float(h), "floor_m": float(zs[i]),
           "depth_m": float(h + TOL_M - zs[i])}
    dem = lo.Dem([D[i:i + 1]], margin=BOX_M)
    allowed = np.isfinite(dem.z) & (dem.z >= h)
    nr, nc = allowed.shape
    ids = -np.ones(allowed.shape, int)
    ids[allowed] = np.arange(allowed.sum())
    rows, cols, wts = [], [], []
    for dr, dc in ((0, 1), (1, 0), (1, 1), (1, -1)):
        src = (slice(0, nr - dr), slice(max(0, -dc), nc - max(0, dc)))
        dst = (slice(dr, nr), slice(max(0, dc), nc - max(0, -dc)))
        m = allowed[src] & allowed[dst]
        rows.append(ids[src][m]); cols.append(ids[dst][m])
        wts.append(np.full(m.sum(), dem.res * np.hypot(dr, dc)))
    n = int(allowed.sum())
    G = sparse.coo_matrix((np.concatenate(wts), (np.concatenate(rows),
                                                 np.concatenate(cols))), shape=(n, n)).tocsr()
    rr, cc = np.nonzero(allowed)
    xy = np.c_[dem.x0 + (cc + 0.5) * dem.res, dem.y0 - (rr + 0.5) * dem.res]
    sa = int(np.argmin(np.hypot(*(xy - D[a]).T)))
    sb = int(np.argmin(np.hypot(*(xy - D[b]).T)))
    dist, pred = dijkstra(G, directed=False, indices=sa, return_predecessors=True)
    if not np.isfinite(dist[sb]):
        rec["detour"] = None
        return rec
    path = [sb]
    while path[-1] != sa:
        path.append(pred[path[-1]])
    pts = np.vstack([D[b], xy[path], D[a]])[::-1]
    sm = pts.copy()
    for k in range(2, len(pts) - 2):
        sm[k] = pts[k - 2:k + 3].mean(0)
    chord = D[b] - D[a]
    nrm = np.array([-chord[1], chord[0]]) / np.hypot(*chord)
    off = (sm - D[a]) @ nrm               # positive: left of the walking direction
    rec["detour"] = {"en": sm.tolist(),
                     "side": "behind (north)" if off.mean() > 0 else "in front (south)",
                     "reach_km": float(np.abs(off).max() / 1000)}
    return rec


def relief_share(en):
    """Share with ground 12 m or more lower within 150 m to the right."""
    p = lo.densify(np.asarray(en))
    t = lo.tangents(p)
    nrm = np.c_[t[:, 1], -t[:, 0]]
    dem = lo.Dem([p], margin=400)
    z0 = dem.sample(dem.z, p[:, 0], p[:, 1])
    zr = np.stack([dem.sample(dem.z, *(p + d * nrm).T) for d in (50.0, 100.0, 150.0)])
    return float(np.mean(z0 - np.nanmin(zr, 0) >= sc.WALL_M))


def measured(en, to_ll, to_utm):
    ll = [to_ll.transform(*q) for q in en]
    dem = lo.Dem([np.asarray(en)], margin=ro.R_DOM_M + 400)
    m = ro.measure(ll, dem, to_utm)
    s = dp.stats(m, np.ones(len(m["p"]), bool))
    rb = f"{lo.PRIMARY_BACK:g}"
    L = geod_km(ll)
    return {"km": L, "wall": s[f"wall_{rb}"], "hinder": s[f"hinder_{rb}"],
            "climb_m": s["climb_median_m"], "straight_relief": relief_share(en),
            "ll": ll}


def cost(r, f=F, h=H):
    return r["km"] * (1 - r["wall"]) * (1 + h) + r["km"] * r["wall"] * (f + h)


# ── Output ───────────────────────────────────────────────────────

def write_md(rep):
    out = [
        "# Crossing a valley or building round its head",
        "",
        "Exploratory. Generates local alternatives; does not decide between them. "
        "Assumptions in the docstring of "
        "`src/valley_detours.py`.",
        "",
        f"- Path: '{PATH_NAME}', {rep['points']} points, {rep['path_km']:.2f} km "
        f"(geodesic, WGS84), as drawn in "
        f"`{rep['holdout']}`.",
        f"- Valleys: the path rises at least {DIP_MIN_M:g} m on both sides within "
        f"{DIP_WINDOW_M:g} m. Level: the lower rim less {TOL_M:g} m.",
        f"- Detour: shortest way never below the level, searched within "
        f"{BOX_M / 1000:g} km. 'None within' is a search limit.",
        "- Measure: route measure, wall 12 m, zone behind 100 m. 'Straight' is the "
        "share with 12 m relief within 150 m in front, as a check.",
        f"- Cost per km: open {1 + H:g}, natural wall {F + H:g} "
        f"(works {F:g} + holding {H:g} against works 1 + holding {H:g}).",
        "",
        "| valley at | depth | crossing km | wall (straight) | climb | detour km | "
        "ratio | side, reach | wall (straight) | climb | choice | detour wins if "
        "crossing costs |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rep["valleys"]:
        x = r["crossing"]
        head = (f"| {r['near']} ({r['path_km']:.2f} km) | {r['depth_m']:.0f} m | "
                f"{x['km']:.2f} | {x['wall']:.0%} ({x['straight_relief']:.0%}) | "
                f"{x['climb_m']:.0f} m | ")
        if r["detour"] is None:
            out.append(head + f"none within {BOX_M / 1000:g} km | | | | | cross | |")
            continue
        d = r["detour"]
        out.append(head + f"{d['km']:.2f} | {d['km'] / x['km']:.1f} | {d['side']}, "
                   f"{d['reach_km']:.2f} km | {d['wall']:.0%} ({d['straight_relief']:.0%}) | "
                   f"{d['climb_m']:.0f} m | {r['choice']} | "
                   f"{r['break_even']:.1f} times |")
    out += ["", "## Length of the path under each choice", "",
            "| rates F / H | detours taken | length km |", "|---|---|---|"]
    for k, v in rep["lengths"].items():
        out.append(f"| {k} | {', '.join(v['taken']) or 'none'} | {v['km']:.2f} |")
    out += ["", f"All detours that exist inside the search box: "
            f"{rep['all_detours_km']:.2f} km.", "",
            "## Reading", "",
            "- The detours are geometric bounds. A line that would actually have "
            "been laid round a valley head, or a closure at a narrowing further up "
            "the valley, lies between the crossing and the detour.",
            "- The dip at k10 b is a small hollow in the drawing, not a valley.",
            "- The rates are assumptions. The last column of the table is the "
            "quantity to judge: how much dearer per km crossing works would have to "
            "be, for stream beds and steep valley sides, before the detour pays.", ""]
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))


def write_kmz(rep):
    def ls(ll, col, name, desc):
        return (f"<Placemark><name>{name}</name><description><![CDATA[{desc}]]>"
                f"</description><Style><LineStyle><color>{col}</color><width>4</width>"
                "</LineStyle></Style><LineString><tessellate>1</tessellate><coordinates>"
                + " ".join(f"{a:.6f},{b:.6f},0" for a, b in ll)
                + "</coordinates></LineString></Placemark>")
    folders = []
    for r in rep["valleys"]:
        x, d = r["crossing"], r["detour"]
        dtxt = (f"Detour {d['km']:.2f} km ({d['km'] / x['km']:.1f} times the crossing), "
                f"reaching {d['reach_km']:.2f} km "
                f"{'backwards' if 'behind' in d['side'] else 'forwards'}; wall {d['wall']:.0%}, "
                f"least climb {d['climb_m']:.0f} m. The detour wins if the crossing "
                f"costs {r['break_even']:.1f} times more per km."
                if d else f"No way round at rim height within the search limit of "
                f"{BOX_M / 1000:g} km.")
        desc = (f"Valley at {r['near']}, {r['depth_m']:.0f} m deep, rim height "
                f"{r['level_m']:.0f} m a.s.l. Crossing {x['km']:.2f} km, wall {x['wall']:.0%}, "
                f"least climb {x['climb_m']:.0f} m. {dtxt} Exploratory; not a "
                "decision.")
        body = ls(x["ll"], "ff0000ff", "Crossing as the path runs", desc)
        if d:
            body += ls(d["ll"], "ff00ff00" if r["choice"] == "round" else "ff00a5ff",
                       "Detour round the valley head at rim height", desc)
        folders.append(f"<Folder><name>{r['near']} ({r['depth_m']:.0f} m deep)</name>"
                       f"{body}</Folder>")
    kml = ('<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/'
           'kml/2.2"><Document><name>Crossing or detour round the valley head (exploratory)'
           '</name><description><![CDATA[Red: the path as drawn. Orange: the shortest '
           'detour that never drops below the rim height. Green: the detour that is cheapest '
           'at the standard rates. The detours are geometric extremes, not '
           'reconstructed lines.]]></description>' + "".join(folders)
           + "</Document></kml>")
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", kml)


# ── The run ──────────────────────────────────────────────────────

def main():
    t0 = time.time()
    co = read_path()
    holdout = save_holdout(co)
    to_utm, to_ll = cl.transformers()
    pins = dp.read_pins()
    Q = np.array([to_utm.transform(p["lon"], p["lat"]) for p in pins])
    D = lo.densify(np.array([to_utm.transform(*c) for c in co]))
    zs = profile(D)
    c = np.r_[0, np.cumsum(np.hypot(*np.diff(D, axis=0).T))]
    total = geod_km(co)
    scale = total * 1000 / c[-1]
    rep = {"path": PATH_NAME, "points": len(co), "path_km": total,
           "holdout": "holdout/" + os.path.basename(holdout),
           "valleys": []}
    for i in floors(zs):
        r = detour(D, zs, i)
        k = int(np.argmin(np.hypot(*(Q - D[i]).T)))
        r["near"] = " ".join(pins[k]["name"].split()[:2])
        r["path_km"] = float(c[i] * scale / 1000)
        r["crossing"] = measured(D[r["a"]:r["b"] + 1], to_ll, to_utm)
        if r["detour"] is not None:
            d = measured(np.array(r["detour"]["en"]), to_ll, to_utm)
            d.update({k2: r["detour"][k2] for k2 in ("side", "reach_km")})
            r["detour"] = d
            r["choice"] = "round" if cost(d) < cost(r["crossing"]) else "cross"
            r["break_even"] = cost(d) / cost(r["crossing"])
            r["by_rates"] = {f"{f:g}/{h:g}": ("round" if cost(d, f, h) <
                                               cost(r["crossing"], f, h) else "cross")
                             for f, h in SENS}
        else:
            r["choice"] = "cross"
        rep["valleys"].append(r)
        print(f"  valley at {r['path_km']:.2f} km near {r['near']}: {r['choice']} "
              f"({time.time() - t0:.0f} s)", flush=True)
    rep["lengths"] = {}
    for f, h in SENS:
        key = f"{f:g}/{h:g}"
        taken = [r for r in rep["valleys"] if r["detour"] and r["by_rates"][key] == "round"]
        rep["lengths"][key] = {"taken": [r["near"] for r in taken],
                               "km": total + sum(r["detour"]["km"] - r["crossing"]["km"]
                                                 for r in taken)}
    rep["all_detours_km"] = total + sum(r["detour"]["km"] - r["crossing"]["km"]
                                        for r in rep["valleys"] if r["detour"])
    for r in rep["valleys"]:
        r.pop("a"); r.pop("b")
        if r["detour"]:
            r["detour"].pop("en", None)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, ensure_ascii=False)
    write_md(rep)
    write_kmz(rep)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n"
          f"  {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
