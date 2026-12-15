"""
Water within reach of the line
==============================

The soldiers who built and held the line needed water, and preferably behind
it (the author, 2 Nov). Water in front is not a hard stop: where the line has a
good view over the approach, occasional fetching from in front can still be
done (the author).

Water is the DEM-derived drainage of `hydrology.py`, which leaves modern
mapped rivers out because they are canalised (see there). A cell holds water
when its upstream catchment reaches the season's threshold in
`config.SEASON_PROFILES`: 0.5 km2 in winter, when the line stood; 2 km2 on
average over the year; 8 km2 in summer. The 50 m drainage grid is read into
the 10 m DEM by position. The sea does not count, and springs are not in it.

For each 10 m point of the pinned line:
- behind: the round trip on foot to the nearest water behind the line, by
  any route that does not cross it, within 3 km of the line;
- in front: the same within 1 km in front, and whether that water can be
  seen from the line, with the eye 3 m above the ground on the line and
  1.7 m above it at the water.
Walking time is Tobler's hiking function, out and back, so the climb back
with the water counts. The round trip is reported in bands of up to 30, 30 to 60 and over 60
minutes; the bands are for reading, not criteria.

    python src/water_access.py
"""

import json
import os
import shutil
import sys
import time
import zipfile

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import defence_pins as dp
import line_obstacle as lo
import route_obstacle as ro

BEHIND_M = 3000.0
FRONT_M = 1000.0
SEASONS = ("winter", "annual", "summer")
EYE_LINE_M = 3.0
EYE_WATER_M = 1.7
BANDS_MIN = (30.0, 60.0)
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "water_access.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "water_access.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "water_access.kmz")


def catchment(dem):
    """Upstream catchment (km2) from the 50 m drainage grid, on the 10 m DEM."""
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    h = np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"))
    tr = t["transform"]
    x0, y0, res = float(tr[2]), float(tr[5]), float(tr[0])
    cat = h["catchment"]
    H, W = dem.z.shape
    xc = dem.x0 + (np.arange(W) + 0.5) * dem.res
    yc = dem.y0 - (np.arange(H) + 0.5) * dem.res
    c = np.clip(np.floor((xc - x0) / res).astype(int), 0, cat.shape[1] - 1)
    r = np.clip(np.floor((y0 - yc) / res).astype(int), 0, cat.shape[0] - 1)
    return cat[r[:, None], c[None, :]]


def tobler_min(za, zb, d):
    v = 6.0 * np.exp(-3.5 * np.abs((zb - za) / d + 0.05))      # km/h
    return d / 1000.0 / v * 60.0


def access(dem, line, side, dist, r_max, water):
    """Round trip (min) from each line cell to the nearest water on one side,
    and which water cell it is."""
    H, W = dem.z.shape
    land = np.isfinite(dem.z) & (dem.z > 0)
    dom = side & (dist <= r_max) & land
    idx = -np.ones((H, W), int)
    rr, cc = np.nonzero(dom)
    idx[rr, cc] = np.arange(len(rr))
    a, b = ro.edges(idx, rr, cc)
    d = dem.res * np.hypot(rr[b] - rr[a], cc[b] - cc[a])
    za, zb = dem.z[rr[a], cc[a]], dem.z[rr[b], cc[b]]
    g = sparse.csr_matrix((tobler_min(za, zb, d) + tobler_min(zb, za, d),
                           (a, b)), shape=(len(rr), len(rr)))
    src = np.nonzero(water[rr, cc])[0]
    lr, lc = np.nonzero(line)
    best = np.full(len(lr), np.inf)
    at = np.full(len(lr), -1)
    if len(src):
        dd, _, srcs = csgraph.dijkstra(g, indices=src, min_only=True,
                                       return_predecessors=True)
        for dr, dc in ro.NBRS:
            r2, c2 = lr + dr, lc + dc
            ok = (r2 >= 0) & (r2 < H) & (c2 >= 0) & (c2 < W)
            j = np.full(len(lr), -1)
            j[ok] = idx[r2[ok], c2[ok]]
            has = j >= 0
            jj = j[has]
            step = dem.res * np.hypot(dr, dc)
            z0, z1 = dem.z[lr[has], lc[has]], dem.z[rr[jj], cc[jj]]
            v = dd[jj] + tobler_min(z0, z1, step) + tobler_min(z1, z0, step)
            better = v < best[has]
            hi = np.nonzero(has)[0][better]
            best[hi] = v[better]
            at[hi] = srcs[jj[better]]
    on = water[lr, lc]                      # water at the line itself
    best[on] = 0.0
    out = np.full((H, W), np.inf)
    out[lr, lc] = best
    # Where the line folds sharply a cell may touch no ground on this side:
    # it takes the best of the line cells around it.
    hole = line & ~np.isfinite(out)
    if hole.any():
        from scipy import ndimage
        near = ndimage.minimum_filter(np.where(line, out, np.inf), size=3)
        out[hole] = near[hole]
    wr = np.full((H, W), -1)
    wc = np.full((H, W), -1)
    k = at >= 0
    wr[lr[k], lc[k]] = rr[at[k]]
    wc[lr[k], lc[k]] = cc[at[k]]
    wr[lr[on], lc[on]] = lr[on]
    wc[lr[on], lc[on]] = lc[on]
    return out, wr, wc


def visible(dem, p, wr, wc):
    """Whether the water cell can be seen from the line point."""
    out = np.zeros(len(p), bool)
    for i, (r, c) in enumerate(zip(wr, wc)):
        if r < 0:
            continue
        x1 = dem.x0 + (c + 0.5) * dem.res
        y1 = dem.y0 - (r + 0.5) * dem.res
        z0 = dem.sample(dem.z, p[i, 0], p[i, 1]) + EYE_LINE_M
        z1 = dem.z[r, c] + EYE_WATER_M
        n = max(2, int(np.hypot(x1 - p[i, 0], y1 - p[i, 1]) / dem.res))
        f = np.linspace(0, 1, n + 1)[1:-1]
        if not len(f):
            out[i] = True
            continue
        zg = dem.sample(dem.z, p[i, 0] + f * (x1 - p[i, 0]), p[i, 1] + f * (y1 - p[i, 1]))
        out[i] = bool(np.all(zg <= z0 + f * (z1 - z0)))
    return out


def bands(t, w, sel):
    L = w[sel].sum()
    return [float(w[sel & (t <= BANDS_MIN[0])].sum() / L),
            float(w[sel & (t > BANDS_MIN[0]) & (t <= BANDS_MIN[1])].sum() / L),
            float(w[sel & (t > BANDS_MIN[1])].sum() / L)]


def main():
    t0 = time.time()
    pins = dp.read_pins()
    to_utm, to_ll = cl.transformers()
    en = np.array([to_utm.transform(p["lon"], p["lat"]) for p in pins])
    seg_all = dp.segment_of_points(en)
    p = lo.densify(en)
    w = np.r_[np.hypot(*np.diff(p, axis=0).T), 0.0]
    w = 0.5 * (w + np.r_[0.0, w[:-1]])
    dem = lo.Dem([en], margin=BEHIND_M + 400)
    print(f"  DEM {dem.z.shape}, {time.time() - t0:.0f} s", flush=True)
    cat = catchment(dem)
    line, _, dist, front, back = ro.sides(dem, p, r_dom=BEHIND_M)
    r, c = ro.cells(dem, p)
    zone, lon, lat = lo.zones(p, to_ll)
    rep = {"pins": len(pins), "seasons": {}}
    per = {}
    for season in SEASONS:
        thr = cfg.SEASON_PROFILES[season]["channel_min_catchment_km2"]
        water = (cat >= thr) & np.isfinite(dem.z) & (dem.z > 0)
        tb, _, _ = access(dem, line, back, dist, BEHIND_M, water)
        tf, fr, fc = access(dem, line, front, dist, FRONT_M, water)
        b_t, f_t = tb[r, c], tf[r, c]
        seen = visible(dem, p, fr[r, c], fc[r, c])
        per[season] = (b_t, f_t, seen, water)
        rec = {"threshold_km2": thr}
        for zn in ("all", "west", "serre"):
            sel = (zone != "sea") if zn == "all" else (zone == zn)
            if not sel.any():
                continue
            fb = np.isfinite(b_t) & sel
            rec[zn] = {
                "length_km": float(w[sel].sum() / 1000),
                "behind_median_min": float(np.median(b_t[fb])) if fb.any() else None,
                "behind_bands": bands(np.where(np.isfinite(b_t), b_t, 1e9), w, sel),
                "front_bands": bands(np.where(np.isfinite(f_t), f_t, 1e9), w, sel),
                "front_seen_within_60": float(
                    w[sel & (f_t <= BANDS_MIN[1]) & seen].sum() / w[sel].sum()),
                "only_front_seen_within_60": float(
                    w[sel & ~(b_t <= BANDS_MIN[1]) & (f_t <= BANDS_MIN[1]) & seen].sum()
                    / w[sel].sum()),
                "none_within_60": float(
                    w[sel & ~(b_t <= BANDS_MIN[1])
                      & ~((f_t <= BANDS_MIN[1]) & seen)].sum() / w[sel].sum())}
        # Stretches of 300 m or more without water behind within 60 minutes.
        dry = ~(b_t <= BANDS_MIN[1])
        runs, s0 = [], None
        for i in range(len(p) + 1):
            if i < len(p) and dry[i]:
                s0 = i if s0 is None else s0
            elif s0 is not None:
                L = w[s0:i].sum()
                if L >= 300:
                    k = slice(s0, i)
                    runs.append({
                        "length_km": float(L / 1000),
                        "from": pins[seg_all[s0]]["name"],
                        "to": pins[min(seg_all[i - 1] + 1, len(pins) - 1)]["name"],
                        "zone": str(zone[(s0 + i) // 2]),
                        "front_seen_within_60": float(
                            w[k][(f_t[k] <= BANDS_MIN[1]) & seen[k]].sum() / L)})
                s0 = None
        rec["dry_behind"] = sorted(runs, key=lambda x: -x["length_km"])
        rep["seasons"][season] = rec
        s = rec.get("west", {})
        print(f"  {season:6s} (>= {thr} km2): west behind <=30 / 30-60 / >60 min "
              + " / ".join(f"{x:.0%}" for x in s.get("behind_bands", []))
              + f"; none within 60: {s.get('none_within_60', 0):.0%}"
              + f"  ({time.time() - t0:.0f} s)", flush=True)
    # Per pin, winter.
    b_t, f_t, seen, _ = per["winter"]
    rep["pins_winter"] = []
    for i, pin in enumerate(pins):
        j = int(np.argmin(np.hypot(*(p - en[i]).T)))
        rep["pins_winter"].append({
            "name": pin["name"], "behind_min": float(b_t[j]) if np.isfinite(b_t[j]) else None,
            "front_min": float(f_t[j]) if np.isfinite(f_t[j]) else None,
            "front_seen": bool(seen[j])})
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, ensure_ascii=False)
    write_md(rep)
    write_kmz(dem, to_ll, lon, lat, per)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n"
          f"  {time.time() - t0:.0f} s")


def write_md(rep):
    def pct(x):
        return " / ".join(f"{v:.0%}" for v in x)

    out = ["# Water within reach of the pinned line", "",
           "Produced by `water_access.py`; method in its docstring. Water: the "
           "DEM-derived drainage, a cell counting as water when its catchment "
           "reaches the season's threshold. Round trip on foot, Tobler's hiking "
           "function out and back; behind within 3 km of the line without "
           "crossing it, in front within 1 km. Seen: the water is visible from "
           "the line. Bands: up to 30, 30-60 and over 60 minutes.", "",
           "| season | zone | length | behind: median | behind: bands | "
           "in front: bands | in front, seen, within 60 | only in front, seen | "
           "none within 60 |", "|---|---|---|---|---|---|---|---|---|"]
    for season, rec in rep["seasons"].items():
        for zn in ("all", "west", "serre"):
            if zn not in rec:
                continue
            s = rec[zn]
            med = (f"{s['behind_median_min']:.0f} min"
                   if s["behind_median_min"] is not None else "-")
            out.append(f"| {season} ({rec['threshold_km2']} km²) | {zn} | "
                       f"{s['length_km']:.1f} km | {med} | {pct(s['behind_bands'])} | "
                       f"{pct(s['front_bands'])} | {s['front_seen_within_60']:.0%} | "
                       f"{s['only_front_seen_within_60']:.0%} | "
                       f"{s['none_within_60']:.0%} |")
    for season, rec in rep["seasons"].items():
        out += ["", f"## Stretches of 300 m or more without water behind within "
                f"60 minutes, {season}", "",
                "| length | from | to | zone | of it with seen water in front "
                "within 60 |", "|---|---|---|---|---|"]
        out += [f"| {d['length_km']:.2f} km | {d['from']} | {d['to']} | {d['zone']} | "
                f"{d['front_seen_within_60']:.0%} |" for d in rec["dry_behind"]]
    out += ["", "## By pin, winter", "",
            "| pin | behind | in front | seen |", "|---|---|---|---|"]
    for x in rep["pins_winter"]:
        out.append(f"| {x['name']} | "
                   + (f"{x['behind_min']:.0f} min" if x["behind_min"] is not None else "-")
                   + " | "
                   + (f"{x['front_min']:.0f} min" if x["front_min"] is not None else "-")
                   + f" | {'yes' if x['front_seen'] else 'no'} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(dem, to_ll, lon, lat, per):
    from PIL import Image
    H, W = dem.z.shape
    rgba = np.zeros((H, W, 4), np.uint8)
    for season, colour in (("winter", (120, 200, 255, 200)),
                           ("annual", (40, 120, 255, 230)),
                           ("summer", (10, 40, 200, 255))):
        rgba[per[season][3]] = colour
    tmp = os.path.join(cfg.RESULTS_DIR, "google_earth", "_water.png")
    Image.fromarray(rgba, "RGBA").save(tmp, optimize=True)
    xs = [dem.x0, dem.x0 + W * dem.res, dem.x0 + W * dem.res, dem.x0]
    ys = [dem.y0 - H * dem.res, dem.y0 - H * dem.res, dem.y0, dem.y0]
    qlon, qlat = to_ll.transform(xs, ys)
    quad = " ".join(f"{a:.6f},{b:.6f}" for a, b in zip(qlon, qlat))
    b_t = per["winter"][0]
    colours = {0: "ff32cd32", 1: "ff00d7ff", 2: "ff1e1ec8"}   # green, yellow, red
    cls = np.where(b_t <= BANDS_MIN[0], 0, np.where(b_t <= BANDS_MIN[1], 1, 2))
    items, s = [], 0
    for j in range(1, len(cls) + 1):
        if j == len(cls) or cls[j] != cls[s]:
            coords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in
                              zip(lon[s:j + 1], lat[s:j + 1]))
            items.append(f"<Placemark><Style><LineStyle><color>{colours[cls[s]]}"
                         f"</color><width>5</width></LineStyle></Style><LineString>"
                         f"<tessellate>1</tessellate><coordinates>{coords}"
                         f"</coordinates></LineString></Placemark>")
            s = j
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2"><Document>
<name>Water within reach of the line</name>
<description><![CDATA[Watercourses from the terrain model's runoff: light blue in winter
(catchment 0.5 km² or more), blue as annual mean (2 km²), dark blue in summer
(8 km²). The line is coloured by return walking time to the nearest water behind it in
winter: green up to 30 min, yellow 30-60 min, red over 60 min.]]></description>
<GroundOverlay><name>Watercourses (winter, year, summer)</name><Icon><href>water.png</href></Icon>
<gx:LatLonQuad><coordinates>{quad}</coordinates></gx:LatLonQuad></GroundOverlay>
<Folder><name>The line: water behind, winter</name>{''.join(items)}</Folder>
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)
        zf.write(tmp, "water.png")
    os.remove(tmp)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
