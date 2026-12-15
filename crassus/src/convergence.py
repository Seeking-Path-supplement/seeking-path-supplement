"""
Where other lines meet the pinned line
======================================

The end product is a candidate zone sea to sea with a handful of field
targets, each where lines not chosen also converge on the same natural
passage, with a stated expectation of what to find there (the author, 2 Nov).
This marks the convergences as the tracing goes. It decides nothing about the
line itself.

Other lines, by family:
- drawn: the author's earlier lines (line 2, the yellow sketch, the two yellow
  lines, the best path). The schematic lines and the illustrative
  Vibo-Scolacium line are left out, their position being uncertain by
  kilometres.
- chains: the DEM wall chains and connections (west chains, Serre chains,
  conditional connections).
- traverses: the 35 barrier traverses of the August scan, also from the DEM.
All three rest on the same DEM, or on maps drawn from it, so their meeting
shows a robust bottleneck in the ground, not independent confirmation.

Historical anchors are independent of the DEM: the conjectured Roman road
courses of `data/ancient_roads.json`, where the pinned line crosses one within
500 m, and its placed points, where one with an uncertainty of 1 km or less
covers the place.

A point of the pinned line converges where lines of at least two families
pass within 200 m of it. A site is a stretch of such points of 100 m or
more, stretches less than 300 m apart joined. Each site carries its pins,
the lines met, its anchor, and the ground as measured: wall and least climb
(`route_obstacle.py`) and the winter round trip to water behind the line
(`water_access.py`).

    python src/convergence.py
"""

import json
import os
import shutil
import sys
import zipfile

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import defence_pins as dp
import line_obstacle as lo
import route_obstacle as ro
import serre_chains as sc

NEAR_M = 200.0
ROAD_M = 500.0
POINT_MAX_KM = 1.0
MIN_SITE_M = 100.0
JOIN_M = 300.0
DRAWN = {"line 2": "L0_line2.geojson", "yellow sketch": "L0_yellow_sketch.geojson",
         "yellow line": "L0_yellow_line.geojson",
         "yellow line 2": "L0_yellow_line_2.geojson", "best path": "L1_best_path.geojson"}
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "convergence.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "convergence.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "convergence.kmz")


def other_lines():
    fam = {"drawn": {k: cl.geojson_line(f) for k, f in DRAWN.items()},
           "chains": {}, "traverses": {}}
    with open(os.path.join(cfg.RESULTS_DIR, "west_chains.json"), encoding="utf-8") as fh:
        for x in json.load(fh)["chains"]:
            fam["chains"][f"west chain, {x['name']}"] = [tuple(c) for c in x["coords"]]
    with open(os.path.join(cfg.RESULTS_DIR, "serre_chains.json"), encoding="utf-8") as fh:
        for x in json.load(fh)["all"]:
            fam["chains"][f"Serre chain {x['name']}"] = [tuple(c) for c in x["coords"]]
    with open(sc.CONNECT_JSON, encoding="utf-8") as fh:
        for x in json.load(fh)["all"]:
            fam["chains"][f"connection {x['name']}"] = [tuple(c) for c in x["coords"]]
    for sid, coords in cl.traverses():
        fam["traverses"][sid] = coords
    return fam


def nearest(en_line, pts):
    return cKDTree(lo.densify(en_line)).query(pts)[0]


def main():
    pins = dp.read_pins()
    to_utm, to_ll = cl.transformers()
    ll = [(p["lon"], p["lat"]) for p in pins]
    en = np.array([to_utm.transform(*c) for c in ll])
    seg_all = dp.segment_of_points(en)
    p = lo.densify(en)
    w = np.r_[np.hypot(*np.diff(p, axis=0).T), 0.0]
    w = 0.5 * (w + np.r_[0.0, w[:-1]])

    fam = other_lines()
    near = {f: {} for f in fam}
    for f, lines in fam.items():
        for name, coords in lines.items():
            e = np.array([to_utm.transform(*c) for c in coords])
            near[f][name] = nearest(e, p) <= NEAR_M
    counts = {f: np.sum([v for v in near[f].values()], axis=0) for f in fam}
    families = np.sum([counts[f] > 0 for f in fam], axis=0)

    with open(os.path.join(cfg.DATA_DIR, "ancient_roads.json"), encoding="utf-8") as fh:
        roads = json.load(fh)
    road_near = {}
    for r in roads["lines"]:
        e = np.array([to_utm.transform(*c) for c in r["coords"]])
        road_near[r["name"]] = nearest(e, p)
    point_near = {}
    for q in roads["points"]:
        if q["uncertainty_km"] <= POINT_MAX_KM:
            x, y = to_utm.transform(q["lon"], q["lat"])
            d = np.hypot(p[:, 0] - x, p[:, 1] - y)
            point_near[q["name"]] = (d, q["uncertainty_km"] * 1000)

    # The ground, as measured.
    dem = lo.Dem([en], margin=ro.R_DOM_M + 400)
    m = ro.measure(ll, dem, to_utm)
    wall = m["v"][lo.PRIMARY_BACK] >= sc.WALL_M
    climb = m["climb"]
    water = {}
    wpath = os.path.join(cfg.RESULTS_DIR, "water_access.json")
    if os.path.exists(wpath):
        with open(wpath, encoding="utf-8") as fh:
            water = {x["name"]: x["behind_min"] for x in json.load(fh)["pins_winter"]}

    conv = families >= 2
    runs, s0 = [], None
    for i in range(len(p) + 1):
        if i < len(p) and conv[i]:
            s0 = i if s0 is None else s0
        elif s0 is not None:
            runs.append([s0, i])
            s0 = None
    joined = []
    for a, b in runs:
        if joined and w[joined[-1][1]:a].sum() < JOIN_M:
            joined[-1][1] = b
        else:
            joined.append([a, b])
    sites = []
    zone, lon, lat = lo.zones(p, to_ll)
    for a, b in joined:
        L = w[a:b].sum()
        if L < MIN_SITE_M:
            continue
        k = slice(a, b)
        j = a + int(np.argmax(sum(counts[f][k] for f in fam)))
        first, last = seg_all[a], min(seg_all[b - 1] + 1, len(pins) - 1)
        met = {f: sorted(n for n, v in near[f].items() if v[k].any()) for f in fam}
        anchors = [f"crosses {n} (nearest {d[k].min():.0f} m)"
                   for n, d in road_near.items() if d[k].min() <= ROAD_M]
        anchors += [f"within the placed area of {n} ({d[k].min():.0f} m, "
                    f"radius {rad:.0f} m)" for n, (d, rad) in point_near.items()
                    if d[k].min() <= rad]
        types = sorted({pins[s]["type"] for s in range(first, last)})
        sites.append({
            "lat": round(float(lat[j]), 4), "lon": round(float(lon[j]), 4),
            "length_km": float(L / 1000), "zone": str(zone[j]),
            "pins": [pins[first]["name"], pins[last]["name"]],
            "types": types,
            "lines_met": {f: len(v) for f, v in met.items()},
            "lines": met, "anchors": anchors,
            "max_lines_at_once": int(sum(counts[f][j] for f in fam)),
            "wall": float(w[k][wall[k]].sum() / L),
            "least_climb_median_m": float(np.median(climb[k])),
            "water_behind_min": [water.get(pins[s]["name"]) for s in (first, last)]})
    sites.sort(key=lambda s: (not s["anchors"], -s["max_lines_at_once"]))

    L = w.sum()
    rep = {"near_m": NEAR_M, "road_m": ROAD_M,
           "lines": {f: list(v) for f, v in fam.items()},
           "share_converging": float(w[conv].sum() / L),
           "share_by_families": {str(n): float(w[families == n].sum() / L)
                                 for n in range(4)},
           "sites": sites}
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, ensure_ascii=False)
    write_md(rep)
    write_kmz(rep, lon, lat, families)
    print(f"  {len(sites)} sites; converging on {rep['share_converging']:.0%} of the "
          f"line\n  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}")


def write_md(rep):
    fams = list(rep["lines"])
    out = ["# Where other lines meet the pinned line", "",
           "Produced by `convergence.py`; method in its docstring. Lines within "
           f"{rep['near_m']:.0f} m, by family: "
           + "; ".join(f"{f} ({len(rep['lines'][f])} lines)" for f in fams)
           + ". The families rest on the same DEM, so a meeting marks a robust "
           "bottleneck, not independent confirmation. Historical anchors are "
           "independent of it.", "",
           "Share of the line by the number of families within "
           f"{rep['near_m']:.0f} m: "
           + ", ".join(f"{n}: {s:.0%}" for n, s in rep["share_by_families"].items())
           + f". Converging (two families or more): {rep['share_converging']:.0%}.",
           "", "## Sites, anchored first", "",
           "| # | at | length | pins | types | lines met: "
           + " / ".join(fams) + " | most at once | historical anchor | wall | "
           "least climb | water behind, winter |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, s in enumerate(rep["sites"], 1):
        wb = " / ".join(f"{x:.0f}" if x is not None else "-"
                        for x in s["water_behind_min"])
        out.append(f"| {i} | {s['lat']:.4f} N {s['lon']:.4f} E ({s['zone']}) | "
                   f"{s['length_km']:.2f} km | {s['pins'][0]} → {s['pins'][1]} | "
                   f"{', '.join(s['types'])} | "
                   + " / ".join(str(s["lines_met"][f]) for f in fams)
                   + f" | {s['max_lines_at_once']} | "
                   + ("; ".join(s["anchors"]) if s["anchors"] else "-")
                   + f" | {s['wall']:.0%} | {s['least_climb_median_m']:.0f} m | "
                   f"{wb} min |")
    out += ["", "## Lines met at each site", ""]
    for i, s in enumerate(rep["sites"], 1):
        out.append(f"{i}. " + "; ".join(f"{f}: {', '.join(v)}" for f, v in
                                        s["lines"].items() if v))
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep, lon, lat, families):
    colours = {0: "ff9e9e9e", 1: "ff00d7ff", 2: "ff008cff", 3: "ff1e1ec8"}
    items, s = [], 0
    for j in range(1, len(families) + 1):
        if j == len(families) or families[j] != families[s]:
            coords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in
                              zip(lon[s:j + 1], lat[s:j + 1]))
            items.append(f"<Placemark><Style><LineStyle><color>"
                         f"{colours[int(families[s])]}</color><width>5</width>"
                         f"</LineStyle></Style><LineString><tessellate>1"
                         f"</tessellate><coordinates>{coords}</coordinates>"
                         f"</LineString></Placemark>")
            s = j
    pins = []
    for i, x in enumerate(rep["sites"], 1):
        desc = (f"{x['length_km']:.2f} km, {x['pins'][0]} → {x['pins'][1]}<br>"
                + "<br>".join(f"{f}: {', '.join(v)}" for f, v in x["lines"].items() if v)
                + "<br>Anchor: " + ("; ".join(x["anchors"]) or "none")
                + f"<br>Wall {x['wall']:.0%}, least climb "
                f"{x['least_climb_median_m']:.0f} m")
        pins.append(f"<Placemark><name>K{i}{' (anchor)' if x['anchors'] else ''}</name>"
                    f"<description><![CDATA[{desc}]]></description><Point>"
                    f"<coordinates>{x['lon']},{x['lat']},0</coordinates></Point>"
                    f"</Placemark>")
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Convergence along the pinned line</name>
<description><![CDATA[Number of line families within {rep['near_m']:.0f} m of the line
(drawn, chains, traverses): grey 0, yellow 1, orange 2, red 3. The K marks are
convergence sites; "anchor" means a historical anchor point (road or located point).]]></description>
<Folder><name>The line by number of families</name>{''.join(items)}</Folder>
<Folder><name>Convergence sites</name>{''.join(pins)}</Folder>
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
