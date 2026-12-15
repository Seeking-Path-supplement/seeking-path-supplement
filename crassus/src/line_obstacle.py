"""
The obstacle across a traced barrier line
=========================================

The author traces the barrier line: the ditch, the foot of a scarp, the bottom
of a ravine, and along a ridge where the obstacle continues as one. The
defenders stood in a zone behind it whose exact place depends on ground,
slope and vegetation not known for 71 BC. So the obstacle is measured across
the line, not only in front of it:

- **In front**, from 200 m out to the line: steep height gained, climbing in
  full and descending at half, as in `serre_chains.py`.
- **Behind**, from the line up to the highest point within the defenders'
  zone, where they would stand: steep height gained climbing only. Where the
  line runs on a ridge, the highest point is the line itself, and the dip
  behind it adds nothing. At the foot of a scarp, the scarp counts. The zone
  is tried at 100 m, the working assumption, and at 150 and 250 m for long
  slopes up to a ridge. 0 m is the front-only measure.

Steepness is the ground's own slope: nothing below 12 degrees, in full from
22, in proportion between. The obstacle at a point is the easiest of seven
straight approaches within 67.5 degrees of straight-on from the front. The
front is the right-hand side of the line walked west to east. The best point
within 20 m to either side counts, as the grid measure takes the best 10 m
point in a 50 m cell. A point is wall when the obstacle is at least 12 m.

Defensibility is reported separately, not as a filter: whether the ground
behind the line, within the zone, reaches at least as high as anything in
front within 150 m, so that defenders could overlook the approach.

This is evaluated point by point along a line, every 10 m, on the 10 m DEM.
It needs no grid and runs in seconds.

    python src/line_obstacle.py
"""

import json
import os
import sys
import time

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import serre_chains as sc

R_FRONT_M = 200.0
R_BACK_M = (0.0, 100.0, 150.0, 250.0)
PRIMARY_BACK = 100.0
STEP_M = 10.0
LATERAL_M = (-20.0, -10.0, 0.0, 10.0, 20.0)
FRONT_DEG = sc.FRONT_DEG
N_DIRS = 7
DOMINANCE_FRONT_M = 150.0
TANGENT_M = 50.0                     # the line's direction, smoothed over this
MID_LON = 16.42
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "best_path.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "best_path.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "best_path.kmz")


# ── Ground ───────────────────────────────────────────────────────

class Dem:
    def __init__(self, lines_en, margin=500.0):
        import rasterio
        from rasterio.windows import Window
        allp = np.vstack(lines_en)
        x_lo, y_lo = allp.min(0) - margin
        x_hi, y_hi = allp.max(0) + margin
        path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
        with rasterio.open(path) as src:
            tr = src.transform
            c0 = max(0, int((x_lo - tr.c) / tr.a))
            c1 = min(src.width, int((x_hi - tr.c) / tr.a) + 1)
            r0 = max(0, int((tr.f - y_hi) / -tr.e))
            r1 = min(src.height, int((tr.f - y_lo) / -tr.e) + 1)
            z = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0)).astype(np.float32)
            z[(z == src.nodata) | ~np.isfinite(z)] = np.nan
            self.res = tr.a
            self.x0 = tr.c + c0 * tr.a
            self.y0 = tr.f + r0 * tr.e
        self.z = z
        gy, gx = np.gradient(z, self.res)
        self.slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype(np.float32)

    def sample(self, arr, x, y):
        r = (self.y0 - y) / self.res - 0.5
        c = (x - self.x0) / self.res - 0.5
        return ndimage.map_coordinates(arr, [r.ravel(), c.ravel()], order=1,
                                       cval=np.nan).reshape(np.shape(x))


def densify(en, step=STEP_M):
    pts = [en[0]]
    for a, b in zip(en[:-1], en[1:]):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / step)))
        pts.extend(a + (b - a) * (j / n) for j in range(1, n + 1))
    p = np.array(pts)
    keep = np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1e-6]
    return p[keep]


def tangents(p):
    k = max(1, int(TANGENT_M / STEP_M / 2))
    a = np.r_[np.repeat(p[:1], k, 0), p, np.repeat(p[-1:], k, 0)]
    t = a[2 * k:] - a[:-2 * k]
    return t / np.maximum(np.hypot(*t.T), 1e-9)[:, None]


# ── The measure ──────────────────────────────────────────────────

def ramp(theta):
    return np.clip((theta - sc.STEEP_FROM_DEG)
                   / (sc.STEEP_FULL_DEG - sc.STEEP_FROM_DEG), 0.0, 1.0)


def measure(ll, dem, to_utm):
    """Obstacle across the line at each 10 m point, for each zone depth."""
    en = np.array([to_utm.transform(*c) for c in ll])
    p = densify(en)
    t = tangents(p)
    nrm = np.c_[t[:, 1], -t[:, 0]]                 # right-hand side: the front
    angles = np.radians(np.linspace(-FRONT_DEG, FRONT_DEG, N_DIRS))
    nf = int(R_FRONT_M / STEP_M)
    nb = int(max(R_BACK_M) / STEP_M)
    dist = np.r_[np.arange(nf, -1, -1) * STEP_M, -np.arange(1, nb + 1) * STEP_M]
    best = {rb: np.full(len(p), -np.inf) for rb in R_BACK_M}
    for o in LATERAL_M:
        base = p + o * nrm
        vmin = {rb: np.full(len(p), np.inf) for rb in R_BACK_M}
        for a in angles:
            u = np.c_[nrm[:, 0] * np.cos(a) - nrm[:, 1] * np.sin(a),
                      nrm[:, 0] * np.sin(a) + nrm[:, 1] * np.cos(a)]
            x = base[:, :1] + dist[None, :] * u[:, :1]
            y = base[:, 1:] + dist[None, :] * u[:, 1:]
            z = dem.sample(dem.z, x, y)
            s = dem.sample(dem.slope, x, y)
            dz = np.diff(z, axis=1)                # walking order: front to back
            wt = ramp(0.5 * (s[:, 1:] + s[:, :-1]))
            front = (wt[:, :nf] * np.abs(dz[:, :nf])
                     * np.where(dz[:, :nf] > 0, 1.0, sc.DESCENT_WEIGHT)).sum(1)
            back = np.cumsum(wt[:, nf:] * np.clip(dz[:, nf:], 0, None), axis=1)
            back = np.c_[np.zeros(len(p)), back]  # index j: climbed by j steps back
            zb = np.where(np.isnan(z[:, nf:]), -np.inf, z[:, nf:])
            for rb in R_BACK_M:
                k = int(rb / STEP_M)
                # climbing behind counts only up to the highest point within
                # the zone, where the defenders would stand: on a ridge line
                # that is the line itself, and the dip behind it adds nothing
                top = np.argmax(zb[:, :k + 1], axis=1)
                v = front + np.take_along_axis(back, top[:, None], 1)[:, 0]
                vmin[rb] = np.fmin(vmin[rb], v)
        for rb in R_BACK_M:
            best[rb] = np.fmax(best[rb], vmin[rb])
    # Defensibility, straight across at the traced point.
    df = np.arange(1, int(DOMINANCE_FRONT_M / STEP_M) + 1) * STEP_M
    zf = dem.sample(dem.z, p[:, :1] + df[None, :] * nrm[:, :1],
                    p[:, 1:] + df[None, :] * nrm[:, 1:])
    front_max = np.nanmax(np.c_[zf, dem.sample(dem.z, p[:, 0], p[:, 1])], axis=1)
    dom = {}
    for rb in R_BACK_M[1:]:
        db = np.arange(0, int(rb / STEP_M) + 1) * STEP_M
        zb = dem.sample(dem.z, p[:, :1] - db[None, :] * nrm[:, :1],
                        p[:, 1:] - db[None, :] * nrm[:, 1:])
        dom[rb] = np.nanmax(zb, axis=1) >= front_max - 1.0
    w = np.r_[np.hypot(*np.diff(p, axis=0).T), 0.0]
    w = 0.5 * (w + np.r_[0.0, w[:-1]])
    return {"p": p, "w": w, "v": best, "dom": dom}


def zones(p, to_ll):
    """Serre (closed ground for E = 40), or the opening west or east of it."""
    z = np.load(os.path.join(cfg.DERIVED_DIR, "corridor_excess_base.npz"))
    r = np.floor((float(z["n0"]) - p[:, 1]) / float(z["res"])).astype(int)
    c = np.floor((p[:, 0] - float(z["e0"])) / float(z["res"])).astype(int)
    ex = z["excess"][r, c]
    lon, lat = to_ll.transform(p[:, 0], p[:, 1])
    lon = np.asarray(lon)
    out = np.where(np.isfinite(ex) & (ex >= sc.EFFECT), "serre",
                   np.where(lon < MID_LON, "west", "east"))
    out[~np.isfinite(ex)] = "sea"
    return out, lon, np.asarray(lat)


def summarise(m, zone):
    out = {}
    for zn in ("all", "west", "serre", "east"):
        sel = np.ones(len(zone), bool) if zn == "all" else zone == zn
        if not sel.any():
            continue
        L = m["w"][sel].sum()
        rec = {"length_km": float(L / 1000)}
        for rb in R_BACK_M:
            wall = sel & (m["v"][rb] >= sc.WALL_M)
            rec[f"wall_{rb:g}"] = float(m["w"][wall].sum() / L)
        for rb, d in m["dom"].items():
            rec[f"dom_{rb:g}"] = float(m["w"][sel & d].sum() / L)
        out[zn] = rec
    return out


def gaps(m, lon, lat, zone, rb=PRIMARY_BACK, min_m=100.0):
    wall = m["v"][rb] >= sc.WALL_M
    out, start = [], None
    for i in range(len(wall) + 1):
        if i < len(wall) and not wall[i]:
            start = i if start is None else start
        elif start is not None:
            L = m["w"][start:i].sum()
            if L >= min_m:
                j = (start + i) // 2
                out.append({"length_km": float(L / 1000), "lon": round(float(lon[j]), 4),
                            "lat": round(float(lat[j]), 4), "zone": str(zone[j])})
            start = None
    return sorted(out, key=lambda g: -g["length_km"])


# ── The run ──────────────────────────────────────────────────────

def lines_to_measure():
    l2 = cl.geojson_line("L0_line2.geojson")
    best = cl.geojson_line("L1_best_path.geojson")
    with open(os.path.join(cfg.RESULTS_DIR, "west_chains.json"),
              encoding="utf-8") as fh:
        west = {r["name"]: r for r in json.load(fh)["chains"]}
    with open(sc.CONNECT_JSON, encoding="utf-8") as fh:
        conn = next(x for x in json.load(fh)["all"] if x["name"] == "W38.73")
    tail = [tuple(c) for c in l2[conn["joins_line2_vertex"]:]]
    assembled = ([tuple(c) for c in west["through the road node"]["coords"]]
                 + [tuple(c) for c in conn["coords"]] + tail)
    return {"best path": best, "model line (node)": assembled,
            "line 2 from vertex 80": tail}


def main():
    t0 = time.time()
    to_utm, to_ll = cl.transformers()
    lines = lines_to_measure()
    shifts = (-2.0, -1.0, 1.0, 2.0)
    best_en = np.array([to_utm.transform(*c) for c in lines["best path"]])
    shifted = {f"best path {dk:+.0f} km": [to_ll.transform(*q) for q in
                                           best_en + [0.0, dk * 1000]]
               for dk in shifts}
    all_lines = dict(lines, **shifted)
    dem = Dem([np.array([to_utm.transform(*c) for c in ll])
               for ll in all_lines.values()])
    print(f"  DEM {dem.z.shape}, {time.time() - t0:.0f} s", flush=True)
    rep = {"parameters": {"r_front_m": R_FRONT_M, "r_back_m": R_BACK_M,
                          "primary_back_m": PRIMARY_BACK, "wall_m": sc.WALL_M,
                          "lateral_m": LATERAL_M, "front_deg": FRONT_DEG},
           "lines": {}}
    traces = {}
    for name, ll in all_lines.items():
        m = measure(ll, dem, to_utm)
        zone, lon, lat = zones(m["p"], to_ll)
        rep["lines"][name] = {"obstacle": summarise(m, zone),
                              "gaps": gaps(m, lon, lat, zone)}
        traces[name] = (lon, lat, m["v"][PRIMARY_BACK], zone)
        s = rep["lines"][name]["obstacle"]["all"]
        print(f"  {name:24s} {s['length_km']:5.1f} km  wall share at back "
              + " / ".join(f"{s[f'wall_{rb:g}']:.0%}" for rb in R_BACK_M)
              + f"  ({time.time() - t0:.0f} s)", flush=True)

    # Geometry: how close the best path runs to the model line, by zone.
    from scipy.spatial import cKDTree
    m_best = measure(lines["best path"], dem, to_utm)
    zone, _, _ = zones(m_best["p"], to_ll)
    model = densify(np.array([to_utm.transform(*c)
                              for c in lines["model line (node)"]]))
    d_model, _ = cKDTree(model).query(m_best["p"])
    l2p = densify(np.array([to_utm.transform(*c)
                            for c in lines["line 2 from vertex 80"]]))
    d_l2, _ = cKDTree(l2p).query(m_best["p"])
    geo = {}
    for zn in ("west", "serre", "east"):
        sel = zone == zn
        if sel.any():
            geo[zn] = {"median_to_model_m": float(np.median(d_model[sel])),
                       "within_200m_of_model": float(np.mean(d_model[sel] <= 200)),
                       "median_to_line2_m": float(np.median(d_l2[sel])),
                       "within_200m_of_line2": float(np.mean(d_l2[sel] <= 200))}
    rep["geometry"] = geo

    # Barrier effect, as drawn and displaced.
    net, grid, _ = cl.network()
    print(f"  network ready, {time.time() - t0:.0f} s", flush=True)
    rep["barrier"] = {}
    for name in ["best path"] + list(shifted):
        en = np.array([to_utm.transform(*c) for c in all_lines[name]])
        br, tr = cl.measure(net, grid, en, name, to_ll)
        rep["barrier"][name] = ({"works_km": br["works_km"],
                                 "cheapest_crossing": br["cheapest_crossing"],
                                 "openings_40": br["openings"]["40.0"]}
                                if br["complete"] else
                                {"way_round_excess_km": br["way_round_excess_km"]})
        if name == "best path":
            traces["barrier"] = tr
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_md(rep)
    write_kmz(rep, traces)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n"
          f"  {time.time() - t0:.0f} s")


def write_md(rep):
    out = ["# The best path, measured as drawn", "",
           "Produced by `line_obstacle.py`; method in its docstring. Wall: "
           f"at least {sc.WALL_M:.0f} m of steep height gained across the "
           f"line, from {R_FRONT_M:.0f} m in front into the defenders' zone "
           "behind, by the easiest approach. Back 0 m is the front-only "
           "measure. Defensibility: ground behind reaches as high as anything "
           f"in front within {DOMINANCE_FRONT_M:.0f} m.", "",
           "## Wall share by zone", "",
           "| line | zone | length | wall, back 0 / 100 / 150 / 250 m | "
           "defensible, 100 / 150 / 250 m |", "|---|---|---|---|---|"]
    for name, r in rep["lines"].items():
        for zn, s in r["obstacle"].items():
            out.append(f"| {name} | {zn} | {s['length_km']:.1f} km | "
                       + " / ".join(f"{s[f'wall_{rb:g}']:.0%}" for rb in R_BACK_M)
                       + " | " + " / ".join(f"{s[f'dom_{rb:g}']:.0%}"
                                            for rb in R_BACK_M[1:]) + " |")
    out += ["", "## How close the best path runs to the model line and line 2",
            "", "| zone | median distance to the model line | within 200 m | "
            "median distance to line 2 | within 200 m |", "|---|---|---|---|---|"]
    for zn, g in rep["geometry"].items():
        out.append(f"| {zn} | {g['median_to_model_m']:.0f} m | "
                   f"{g['within_200m_of_model']:.0%} | {g['median_to_line2_m']:.0f} m"
                   f" | {g['within_200m_of_line2']:.0%} |")
    out += ["", "## Barrier effect (works in km)", "",
            "| line | E = 10 | E = 20 | E = 40 | cheapest crossing |",
            "|---|---|---|---|---|"]
    for name, b in rep["barrier"].items():
        if "works_km" not in b:
            out.append(f"| {name} | leaves a way round, "
                       f"+{b['way_round_excess_km']:.1f} | | | |")
            continue
        w = b["works_km"]
        out.append(f"| {name} | {w['10.0']:.1f} | {w['20.0']:.1f} | "
                   f"{w['40.0']:.1f} | {b['cheapest_crossing'][1]:.3f} N "
                   f"{b['cheapest_crossing'][0]:.3f} E |")
    out += ["", f"## Gaps over 100 m on the best path (back {PRIMARY_BACK:g} m)",
            "", "| gap | at | zone |", "|---|---|---|"]
    for g in rep["lines"]["best path"]["gaps"]:
        out.append(f"| {g['length_km']:.2f} km | {g['lat']:.3f} N "
                   f"{g['lon']:.3f} E | {g['zone']} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep, traces):
    import zipfile
    green, red = "ff32cd32", "ff1e1ec8"

    def layer(name, lon, lat, wall, vis):
        items, s = [], 0
        for j in range(1, len(wall) + 1):
            if j == len(wall) or wall[j] != wall[s]:
                seg = slice(s, min(j + 1, len(wall)))
                coords = " ".join(f"{a:.5f},{b:.5f},0" for a, b in
                                  zip(lon[seg][::3], lat[seg][::3]))
                items.append(f"<Placemark><Style><LineStyle><color>"
                             f"{green if wall[s] else red}</color><width>5</width>"
                             f"</LineStyle></Style><LineString><tessellate>1"
                             f"</tessellate><coordinates>{coords}</coordinates>"
                             f"</LineString></Placemark>")
                s = j
        return (f"<Folder><name>{name}</name><visibility>{vis}</visibility>"
                f"{''.join(items)}</Folder>")

    folders = []
    for name in ("best path", "model line (node)", "line 2 from vertex 80"):
        lon, lat, v, _ = traces[name]
        folders.append(layer(f"{name}: wall (green) and gap (red), back "
                             f"{PRIMARY_BACK:g} m", lon, lat, v >= sc.WALL_M,
                             int(name == "best path")))
    pins = "".join(
        f"<Placemark><name>{g['length_km']:.2f} km gap</name><Point>"
        f"<coordinates>{g['lon']},{g['lat']},0</coordinates></Point></Placemark>"
        for g in rep["lines"]["best path"]["gaps"] if g["length_km"] >= 0.3)
    folders.append(f"<Folder><name>Gaps of 0.3 km or more on the best path"
                   f"</name>{pins}</Folder>")
    if traces.get("barrier") is not None:
        folders.append(cl.kml_trace("best path: barrier effect", traces["barrier"],
                                    False))
    styles = "".join(f"<Style id=\"x{k}\"><LineStyle><color>{c}</color><width>5"
                     f"</width></LineStyle></Style>"
                     for k, (_, c, _) in enumerate(cl.CLASSES))
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Best path, measured as drawn</name>
<description><![CDATA[Obstacle across the traced line, from {R_FRONT_M:.0f} m in
front to {PRIMARY_BACK:g} m behind. Green: wall (at least {sc.WALL_M:.0f} m of steep
height gained). Red: gap.]]></description>
{styles}{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
