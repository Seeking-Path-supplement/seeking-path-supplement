"""
The western part: from the Serre escarpment to the Tyrrhenian coast
===================================================================

The third link of the candidate line, after line 2's eastern third and the
connection through the Serre (`serre_chains.py connect`). It is qualified with
the same measure: steep height an attacker from the front must gain within
200 m, by the easiest approach. In the Tyrrhenian opening the whole width
needs works for E = 40 whatever the course. Walls here therefore do not
shorten the closure. They mark where a ditch and rampart can lean on the
ground, and so where a trace should run.

Crassus is read as having worked from nodes: places where movement converged
and had to be controlled, joined by whatever the ground offered. On this side
the known node is where the Republican road crossed the Angitola: below Monte
Marello, then up to Rocca Angitola (Taliano Grasso 1994). So two kinds of
chain are run:
- free, from the coast anywhere between 38.70 and 38.82 N to the escarpment;
- forced through the road node, within 400 m of Rocca Angitola.

If the free chain passes the node anyway, node and ground agree. If not, the
node chain shows what controlling the road costs. The free chain is also run
from three stretches of coast: south of the Angitola mouth, at it, and north
of it.

The chains start where the connection through the Serre meets the
escarpment (38.743 N 16.348 E), so that the line runs on.

Lago dell'Angitola is masked. It was dammed in 1964-68, so its flat surface
and the 29 m dam are not ground of 71 BC. A chain may cross the masked ground,
but nothing there counts as wall, and the length so crossed is reported.

The barrier effect is measured on the line as a whole:
- west chain;
- connection through the Serre;
- line 2 from vertex 80 to Soverato.
Results are reported by part. Length is left for the fine-tuned line.

    python src/west_chains.py
"""

import json
import os
import sys
import time

import numpy as np
from scipy import ndimage
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import costs
import serre_chains as sc

WINDOW = (16.14, 38.69, 16.38, 38.83)
ANCHOR = (16.348, 38.743)                    # west end of the Serre connection
ANCHOR_M = 150.0
NODE = (16.2225, 38.746)                     # Rocca Angitola
NODE_M = 400.0
COAST = (38.70, 38.82)
COAST_BANDS = (("south of the mouth", 38.70, 38.765),
               ("at the mouth", 38.765, 38.785),
               ("north of the mouth", 38.785, 38.82))
FLAT_RANGE_M = 0.02
FLAT_MIN_KM2 = 0.2
RESERVOIR_BUFFER_M = 200.0                   # takes in the dam
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "west_chains.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "west_chains.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "west_chains.kmz")


def setup(to_utm):
    d = sc.load(to_utm)
    lo, la, hi, ha = WINDOW
    e, n = to_utm.transform([lo, hi, hi, lo], [la, la, ha, ha])
    res = d["res"]
    d["win"] = (int(np.floor((d["n0"] - max(n)) / res)),
                int(np.ceil((d["n0"] - min(n)) / res)),
                int(np.floor((min(e) - d["e0"]) / res)),
                int(np.ceil((max(e) - d["e0"]) / res)))
    return d


def reservoir(z, k, m, shape, res):
    """Flat water on the 10 m DEM, on the 50 m grid, with a buffer for the dam."""
    hh, ww = shape[0] * k, shape[1] * k
    zc = z[m:m + hh, m:m + ww]
    lo = ndimage.minimum_filter(np.nan_to_num(zc, nan=-999), size=5)
    hi = ndimage.maximum_filter(np.nan_to_num(zc, nan=-999), size=5)
    flat = (hi - lo < FLAT_RANGE_M) & (zc > 3.0)
    cnt = flat.reshape(shape[0], k, shape[1], k).sum(axis=(1, 3))
    flat50 = cnt >= (k * k + 1) // 2
    lab, n = ndimage.label(flat50)
    sizes = ndimage.sum(flat50, lab, range(1, n + 1)) * res * res / 1e6
    water = np.isin(lab, 1 + np.flatnonzero(sizes >= FLAT_MIN_KM2))
    buf = int(round(RESERVOIR_BUFFER_M / res))
    return water, ndimage.binary_dilation(water, iterations=buf)


def cells_near(d, mask, lonlat, radius_m, to_utm):
    r0, _, c0, _ = d["win"]
    e, n = to_utm.transform(*lonlat)
    rr, cc = np.nonzero(mask)
    x = d["e0"] + (c0 + cc + 0.5) * d["res"]
    y = d["n0"] - (r0 + rr + 0.5) * d["res"]
    near = np.hypot(x - e, y - n) <= radius_m
    if not near.any():
        k = int(np.argmin(np.hypot(x - e, y - n)))
        near = np.zeros_like(near)
        near[k] = True
    return rr[near], cc[near]


def main():
    t0 = time.time()
    to_utm, to_ll = sc.transformers()
    d = setup(to_utm)
    r0, r1, c0, c1 = d["win"]
    shape = (r1 - r0, c1 - c0)
    z, k, m = sc.dem10(d)
    obs = sc.obstacle50(sc.approach(z), k, m)[:, :shape[0], :shape[1]]
    water, masked = reservoir(z, k, m, shape, d["res"])
    obs[:, masked] = np.nan
    print(f"  obstacles done, {time.time() - t0:.0f} s; reservoir "
          f"{water.sum() * 0.0025:.2f} km2", flush=True)

    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    h = np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"))
    _, paleo_land, wet = costs.apply_scenario(t["elev"], t["sea"], t["land"],
                                              cfg.PALEO_DEFAULT)
    land = paleo_land[r0:r1, c0:c1]
    ex = d["excess"][r0:r1, c0:c1]
    open_ = land & np.isfinite(ex) & (ex < sc.EFFECT)
    closed = land & np.isfinite(ex) & (ex >= sc.EFFECT)
    escarp = closed & ndimage.binary_dilation(open_, np.ones((3, 3), bool))
    domain = open_ | escarp
    # touching the sea along a side, not only at a corner, so that no
    # diagonal step slips past the end of the line
    coast_cells = domain & ndimage.binary_dilation(
        ~land, ndimage.generate_binary_structure(2, 1))
    elev = np.nan_to_num(t["elev"][r0:r1, c0:c1])
    channel, _ = costs.seasonal_discharge(h["catchment"], t["land"], "winter")
    water_km = (ndimage.distance_transform_edt(~channel[r0:r1, c0:c1])
                * d["res"] / 1000)

    g, idx = sc.graph(domain, obs, d["res"], sc.W_GAP)
    gt = g.T.tocsr()
    cells_of = np.argwhere(domain)
    rr, cc = np.nonzero(domain)
    lon, lat = sc.cell_lonlat(d, rr, cc, to_ll)
    lat_g = np.full(shape, np.nan)
    lat_g[rr, cc] = lat

    ar, ac = cells_near(d, escarp, ANCHOR, ANCHOR_M, to_utm)
    anchor = idx[ar, ac]
    nr, nc = cells_near(d, domain, NODE, NODE_M, to_utm)
    node = idx[nr, nc]
    # cost from every cell to the anchor, along the graph
    to_anchor, pred_back = csgraph.dijkstra(gt, directed=True, indices=anchor,
                                            min_only=True,
                                            return_predecessors=True)[:2]

    def forward_path(pred_back, start):
        out = [start]
        while pred_back[out[-1]] >= 0:
            out.append(pred_back[out[-1]])
        return out

    def from_coast(band):
        sel = coast_cells & (lat_g >= band[0]) & (lat_g <= band[1])
        return idx[sel]

    runs = []
    for name, lo_, hi_ in (("free", *COAST),) + COAST_BANDS:
        src = from_coast((lo_, hi_))
        src = src[np.isfinite(to_anchor[src])]
        if src.size == 0:
            continue
        s = src[np.argmin(to_anchor[src])]
        runs.append((name, forward_path(pred_back, s)))
    # through the road node: coast -> node -> anchor
    src = from_coast(COAST)
    d1, pred1 = csgraph.dijkstra(g, directed=True, indices=src, min_only=True,
                                 return_predecessors=True)[:2]
    tot = d1[node] + to_anchor[node]
    n_star = node[np.argmin(tot)]
    first = sc.path(pred1, n_star)
    runs.append(("through the road node", first + forward_path(pred_back, n_star)[1:]))

    with open(os.path.join(cfg.DATA_DIR, "ancient_roads.json"),
              encoding="utf-8") as fh:
        via = next(x for x in json.load(fh)["lines"] if x["key"] == "via")
    from shapely.geometry import LineString, Point
    via_en = LineString([to_utm.transform(*c) for c in via["coords"]])
    node_en = Point(*to_utm.transform(*NODE))

    recs = []
    for name, nodes in runs:
        cells = [tuple(cells_of[q]) for q in nodes]
        steps = sc.describe(cells, obs, d["res"])
        rec = {"name": name}
        rec.update(sc.summary(steps, cells, d, to_ll))
        rec["gaps"] = sorted(sc.gap_details(cells, steps, d, elev, water_km,
                                            to_ll),
                             key=lambda x: -x["length_km"])
        rec["masked_km"] = float(sum(
            s for (s, _), q in zip(steps, cells[1:]) if masked[q]) / 1000)
        rec["in_marsh_km"] = float(sum(
            s for (s, _), q in zip(steps, cells[1:])
            if wet[r0 + q[0], c0 + q[1]]) / 1000)
        lo2, la2 = sc.cell_lonlat(d, [c[0] for c in cells], [c[1] for c in cells],
                                  to_ll)
        rec["coords"] = [[round(float(a), 5), round(float(b), 5)]
                         for a, b in zip(lo2, la2)]
        rec["walls"] = [bool(w) for _, w in steps]
        rec["coast_end"] = rec["coords"][0]
        en = LineString([to_utm.transform(*c) for c in rec["coords"]])
        x = en.intersection(via_en)
        pts = cl._points(x)
        rec["road_crossings"] = [[round(v, 4) for v in to_ll.transform(*p)]
                                 for p in pts]
        rec["node_distance_km"] = float(en.distance(node_en) / 1000)
        recs.append(rec)
        print(f"  {name:22s} {rec['length_km']:5.1f} km  walls "
              f"{rec['wall_km']:4.1f} ({rec['wall_km'] / rec['length_km']:.0%})"
              f"  gaps {rec['gap_km']:4.1f}  coast {rec['coast_end'][1]:.3f} N  "
              f"node {rec['node_distance_km']:.1f} km", flush=True)

    # The barrier effect of the line as a whole, by part.
    with open(sc.CONNECT_JSON, encoding="utf-8") as fh:
        conn = next(x for x in json.load(fh)["all"] if x["name"] == "W38.73")
    l2 = cl.geojson_line("L0_line2.geojson")
    tail = l2[conn["joins_line2_vertex"]:]
    net, grid, _ = cl.network()
    print(f"  network ready, {time.time() - t0:.0f} s", flush=True)
    for rec in recs:
        ll = ([tuple(c) for c in rec["coords"]]
              + [tuple(c) for c in conn["coords"]] + [tuple(c) for c in tail])
        part = (["west"] * len(rec["coords"]) + ["serre"] * len(conn["coords"])
                + ["line2_east"] * len(tail))
        en = np.array([to_utm.transform(*c) for c in ll])
        br, _ = cl.measure(net, grid, en, rec["name"], to_ll, np.array(part))
        if not br["complete"]:
            rec["barrier"] = {"complete": False,
                              "way_round_excess_km": br["way_round_excess_km"]}
            print(f"  {rec['name']}: leaves a way round, "
                  f"+{br['way_round_excess_km']:.1f}", flush=True)
            continue
        rec["barrier"] = {k_: br[k_] for k_ in ("works_km", "cheapest_crossing",
                                                "by_part", "openings")}
        rec["barrier"]["complete"] = True

    rep = {"anchor": ANCHOR, "node": NODE, "w_gap": sc.W_GAP,
           "wall_m": sc.WALL_M, "chains": recs,
           "reservoir_km2": float(water.sum() * d["res"] ** 2 / 1e6)}
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_md(rep)
    write_kmz(rep)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n"
          f"  {time.time() - t0:.0f} s")


def write_md(rep):
    out = ["# The western part: from the Serre escarpment to the coast", "",
           "Produced by `west_chains.py`; method in its docstring. Same wall "
           f"measure and gap cost as in the Serre. The chains start at "
           f"{rep['anchor'][1]:.3f} N {rep['anchor'][0]:.3f} E, where the "
           "connection through the Serre meets the escarpment. The road node "
           f"is Rocca Angitola, {rep['node'][1]:.3f} N {rep['node'][0]:.3f} E. "
           "In the opening the whole width needs works for E = 40 whatever "
           "the course; walls mark where works can lean on the ground.", "",
           "| chain | coast end | length | walls | gaps | longest gap | "
           "over the reservoir | in the marsh | crosses the road at | "
           "from the road node |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rep["chains"]:
        rc = "; ".join(f"{p[1]:.3f} N {p[0]:.3f} E" for p in r["road_crossings"])
        out.append(
            f"| {r['name']} | {r['coast_end'][1]:.3f} N {r['coast_end'][0]:.3f} "
            f"E | {r['length_km']:.1f} | {r['wall_km']:.1f} "
            f"({r['wall_km'] / r['length_km']:.0%}) | {r['gap_km']:.1f} | "
            f"{r['longest_gap_km']:.2f} | {r['masked_km']:.1f} | "
            f"{r['in_marsh_km']:.1f} | {rc or 'no crossing'} | "
            f"{r['node_distance_km']:.1f} km |")
    out += ["", "## Barrier effect of the whole line, by part", "",
            "West chain + connection through the Serre + line 2 from vertex 80 "
            "to Soverato. Works in km.", "",
            "| chain | whole: E = 10 / 20 / 40 | west part at E = 40 | Serre part "
            "at E = 40 | line 2 part at E = 40 | cheapest crossing |",
            "|---|---|---|---|---|---|"]
    for r in rep["chains"]:
        b = r["barrier"]
        if not b.get("complete"):
            out.append(f"| {r['name']} | leaves a way round, "
                       f"+{b['way_round_excess_km']:.1f} | | | | |")
            continue
        w = b["works_km"]
        bp = b["by_part"]
        out.append(
            f"| {r['name']} | {w['10.0']:.1f} / {w['20.0']:.1f} / "
            f"{w['40.0']:.1f} | {bp['west']['works_km']['40.0']:.1f} | "
            f"{bp['serre']['works_km']['40.0']:.1f} | "
            f"{bp['line2_east']['works_km']['40.0']:.1f} | "
            f"{b['cheapest_crossing'][1]:.3f} N {b['cheapest_crossing'][0]:.3f} E |")
    out += ["", "For reference at E = 40: the scan's best straight line 18.4 km; "
            "the best August traverses 22.3-23.0; candidate A as drawn 28.6.", "",
            "## Gaps over 200 m", "", "| chain | gap | at | highest | farthest "
            "from water |", "|---|---|---|---|---|"]
    for r in rep["chains"]:
        for gp in r["gaps"]:
            if gp["length_km"] >= 0.2:
                out.append(f"| {r['name']} | {gp['length_km']:.2f} km | "
                           f"{gp['lat']:.3f} N {gp['lon']:.3f} E | "
                           f"{gp['max_elev_m']:.0f} m | "
                           f"{gp['max_water_km']:.1f} km |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep):
    import zipfile
    green, red = "ff32cd32", "ff1e1ec8"
    folders = []
    for i, r in enumerate(rep["chains"]):
        flags = r["walls"] + [r["walls"][-1]]
        coords = r["coords"]
        items, start = [], 0
        for j in range(1, len(flags) + 1):
            if j == len(flags) or flags[j] != flags[start]:
                seg = coords[start:min(j + 1, len(coords))]
                items.append(
                    f"<Placemark><Style><LineStyle><color>"
                    f"{green if flags[start] else red}</color><width>5</width>"
                    f"</LineStyle></Style><LineString><tessellate>1</tessellate>"
                    f"<coordinates>" + " ".join(f"{a:.5f},{b:.5f},0"
                                                for a, b in seg)
                    + "</coordinates></LineString></Placemark>")
                start = j
        vis = int(r["name"] in ("free", "through the road node"))
        folders.append(
            f"<Folder><name>{r['name']}: {r['length_km']:.1f} km, walls "
            f"{r['wall_km']:.1f}, gaps {r['gap_km']:.1f}, coast "
            f"{r['coast_end'][1]:.3f} N</name><visibility>{vis}</visibility>"
            f"{''.join(items)}</Folder>")
    pins = (f"<Placemark><name>Road node: Rocca Angitola</name><Point><coordinates>"
            f"{rep['node'][0]},{rep['node'][1]},0</coordinates></Point></Placemark>"
            f"<Placemark><name>Start: escarpment</name><Point><coordinates>"
            f"{rep['anchor'][0]},{rep['anchor'][1]},0</coordinates></Point>"
            f"</Placemark>")
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Western part: escarpment to coast</name>
<description><![CDATA[Chains from the Serre escarpment (where the connection
through the Serre starts) to the Tyrrhenian coast. Green: natural wall, where a
ditch and rampart can lean on the ground. Red: open ground. In the opening the
whole width needs works for E = 40 whatever the course. Lago dell'Angitola
(dammed 1964-68) is masked.]]></description>
{pins}{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
