"""
Working map for tracing: where a strong barrier needs works, and where the
ground takes over
=========================================================================

A map for a human terrain reader, not a result map. It shows no model line and
proposes none. For barrier effect E = 40 km-equivalent (about two days' march)
it shows four things:

- **Ground that must be closed.** Every cell through which a route from the
  toe to the north costs less than the best route plus 40, from the corridor
  map (`compare_lines.py`). Any barrier that achieves E = 40 must close this
  ground where it crosses it. Shaded by how much dearer than the best route a
  route through the cell is: under 10, 10-20, 20-40.
- **Where the ground takes over.** The edge of that region, the 40 contour.
  Beyond it, no route cheaper than the best plus 40 exists, so a barrier there
  needs no works for this effect. On the Serre side these are the abutments.
  The other abutment is the sea, shown as the paleo shoreline.
- **Short natural walls inside the openings.** Slopes of 22 degrees or more on
  the 10 m DEM that fall north or south rather than east or west, in patches
  of at least 0.1 km2, inside the ground that must be closed. The 22 degrees is
  where the cost model has baggage stop. These are where works could lean on
  the ground.
- **Opening width by latitude.** On straight lines of constant northing, from
  the landscape scan. The Tyrrhenian and Ionian openings narrow in opposite
  directions, and the Serre between them close the ground for any effect up to
  40, so the two crossings need not lie on the same latitude.

For reference: the eastern third of line 2 and the road from Regium to Capua.

What the model cannot settle, and the map leaves to the reader:
- inside the openings, where the works run and which scarps or river banks can
  carry them, below the scale of the cost model;
- inside the Serre, where the line runs; any course there needs no works for
  E = 40, and choosing one is about watching and holding, which is not
  modelled;
- where the shore lay at the two ends.

    python src/work_map.py
"""

import json
import os
import sys
import zipfile

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs

WINDOW = (16.10, 38.64, 16.62, 38.84)       # lon, lat, lon, lat
EFFECT = 40.0
CLASSES = ((10.0, (190, 70, 10)), (20.0, (232, 130, 30)), (40.0, (250, 200, 90)))
ALPHA = (150, 115, 85)
STEEP_DEG = 22.0
WALL_MIN_KM2 = 0.1
MIN_CONTOUR_KM = 2.0
RIVER_KM2 = 20.0
BAND = (38.69, 38.81)                       # latitudes for the width chart
SECTIONS = (38.733, 38.751, 38.769)
LABELS = (("Tyrrhenian opening", 16.26, 38.77),
          ("Ionian opening", 16.525, 38.73),
          ("Serre: closed by the ground for E up to 40", 16.41, 38.75))
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "work_map.kmz")
OUT_PNG = os.path.join(cfg.RESULTS_DIR, "figures", "work_map.png")


def transformers():
    from pyproj import Transformer
    return (Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True),
            Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True))


def load():
    z = np.load(os.path.join(cfg.DERIVED_DIR, "corridor_excess_base.npz"))
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    h = np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"))
    _, paleo_land, _ = costs.apply_scenario(t["elev"], t["sea"], t["land"],
                                            cfg.PALEO_DEFAULT)
    return {"excess": z["excess"], "e0": float(z["e0"]), "n0": float(z["n0"]),
            "res": float(z["res"]), "elev": np.nan_to_num(t["elev"]),
            "paleo_land": paleo_land, "catchment": h["catchment"],
            "land": t["land"]}


def window_cells(d, to_utm):
    lo, la, hi, ha = WINDOW
    e, n = to_utm.transform([lo, hi, hi, lo], [la, la, ha, ha])
    res = d["res"]
    c0 = int(np.floor((min(e) - d["e0"]) / res))
    c1 = int(np.ceil((max(e) - d["e0"]) / res))
    r0 = int(np.floor((d["n0"] - max(n)) / res))
    r1 = int(np.ceil((d["n0"] - min(n)) / res))
    return r0, r1, c0, c1


def steep_inside(d, win, must):
    """Slope of 22 degrees or more on the 10 m DEM, inside the ground that must
    be closed, on the 10 m grid of the window."""
    import rasterio
    from rasterio.windows import Window
    r0, r1, c0, c1 = win
    path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
    with rasterio.open(path) as src:
        roff = int(round((d["n0"] - src.transform.f) / d["res"]))
        coff = int(round((src.transform.c - d["e0"]) / d["res"]))
        k = int(round(d["res"] / src.res[0]))
        a0, a1 = (r0 - roff) * k, (r1 - roff) * k
        b0, b1 = (c0 - coff) * k, (c1 - coff) * k
        lo_r, lo_c = max(0, a0), max(0, b0)
        hi_r, hi_c = min(src.height, a1), min(src.width, b1)
        z = src.read(1, window=Window(lo_c, lo_r, hi_c - lo_c, hi_r - lo_r)
                     ).astype(np.float32)
        nod = src.nodata
    out = np.zeros(((r1 - r0) * k, (c1 - c0) * k), bool)
    bad = (z == nod) | ~np.isfinite(z)
    gy, gx = np.gradient(np.where(bad, 0, z), 10.0)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    # A wall against northward movement: steep, falling north or south rather
    # than east or west, and big enough to matter.
    steep = ((slope >= STEEP_DEG) & (np.abs(gy) > np.abs(gx))
             & ~ndimage.binary_dilation(bad, iterations=2))
    out[lo_r - a0:lo_r - a0 + z.shape[0], lo_c - b0:lo_c - b0 + z.shape[1]] = steep
    up = np.repeat(np.repeat(must[r0:r1, c0:c1], k, 0), k, 1)
    out &= up
    lab, n = ndimage.label(out, np.ones((3, 3), bool))
    size = ndimage.sum(out, lab, range(1, n + 1)) * 100.0 / 1e6
    out = np.isin(lab, 1 + np.flatnonzero(size >= WALL_MIN_KM2))
    return out, k


def contours(arr, level, d, win, to_ll, min_km=MIN_CONTOUR_KM):
    import contourpy
    r0, r1, c0, c1 = win
    gen = contourpy.contour_generator(z=np.ma.masked_invalid(arr[r0:r1, c0:c1]))
    out = []
    for ln in gen.lines(level):
        if len(ln) < 2:
            continue
        x = d["e0"] + (c0 + ln[:, 0] + 0.5) * d["res"]
        y = d["n0"] - (r0 + ln[:, 1] + 0.5) * d["res"]
        if np.hypot(np.diff(x), np.diff(y)).sum() < min_km * 1000:
            continue
        lon, lat = to_ll.transform(x, y)
        out.append((np.asarray(lon), np.asarray(lat), x, y))
    return out


def fill_rgba(ex):
    rgba = np.zeros(ex.shape + (4,), np.uint8)
    done = np.zeros(ex.shape, bool)
    for (lim, col), a in zip(CLASSES, ALPHA):
        m = ~done & np.isfinite(ex) & (ex < lim)
        rgba[m] = col + (a,)
        done |= m
    return rgba


def widths():
    with open(os.path.join(cfg.RESULTS_DIR, "landscape_scan.json"),
              encoding="utf-8") as fh:
        base = json.load(fh)["variants"]["base"]
    out = []
    for r in base:
        if not BAND[0] <= r["lat"] <= BAND[1]:
            continue
        ops = [o for o in r["openings"][f"{EFFECT:.1f}"] if o["width_km"] >= 0.5]
        tyr = [o for o in ops if o["excess_km"] < 1.0]
        ion = [o for o in ops if o["excess_km"] >= 1.0]
        out.append({"lat": r["lat"],
                    "tyrrhenian_km": sum(o["width_km"] for o in tyr),
                    "ionian_km": sum(o["width_km"] for o in ion),
                    "ionian_excess_km": min((o["excess_km"] for o in ion),
                                            default=None)})
    return out


def quad(d, win, to_ll):
    r0, r1, c0, c1 = win
    res = d["res"]
    xs = [d["e0"] + c0 * res, d["e0"] + c1 * res, d["e0"] + c1 * res,
          d["e0"] + c0 * res]
    ys = [d["n0"] - r1 * res, d["n0"] - r1 * res, d["n0"] - r0 * res,
          d["n0"] - r0 * res]
    lon, lat = to_ll.transform(xs, ys)
    return " ".join(f"{a:.6f},{b:.6f}" for a, b in zip(lon, lat))


def reference_lines():
    hold = os.path.join(cfg.PROJECT_ROOT, "holdout")
    with open(os.path.join(hold, "L0_line2.geojson"), encoding="utf-8") as fh:
        l2 = [c[:2] for c in json.load(fh)["features"][0]["geometry"]["coordinates"]]
    split = (16.3869, 38.6453)
    i = min(range(len(l2)), key=lambda k: (l2[k][0] - split[0]) ** 2
            + (l2[k][1] - split[1]) ** 2)
    with open(os.path.join(cfg.DATA_DIR, "ancient_roads.json"),
              encoding="utf-8") as fh:
        roads = json.load(fh)
    via = next(x for x in roads["lines"] if x.get("key") == "via")
    pts = [p for p in roads["points"] if p["lat"] < 38.90]
    return l2[i:], via["coords"], pts


def serre_layers(to_ll, tmp):
    """Folders from serre_chains.py, if it has been run: the chains with walls
    and gaps, the wall ground, line 2's eastern third on the same measure, and
    a few August traverses inside the Serre."""
    import serre_chains as sc
    from PIL import Image
    if not (os.path.exists(sc.OUT_JSON) and os.path.exists(sc.OBS_NPZ)):
        return ""
    with open(sc.OUT_JSON, encoding="utf-8") as fh:
        rep = json.load(fh)
    z = np.load(sc.OBS_NPZ)
    obs, serre = z["obs"], z["serre"]
    wall_any = (np.nanmax(np.where(np.isfinite(obs), obs, 0), axis=0)
                >= sc.WALL_M) & serre
    rgba = np.zeros(wall_any.shape + (4,), np.uint8)
    rgba[wall_any] = (200, 160, 255, 120)
    tmp["serre_walls.png"] = os.path.join(cfg.RESULTS_DIR, "google_earth",
                                          "_serre_walls.png")
    Image.fromarray(rgba, "RGBA").save(tmp["serre_walls.png"], optimize=True)
    d = {"e0": float(z["e0"]), "n0": float(z["n0"]), "res": float(z["res"])}
    q = quad(d, tuple(int(x) for x in z["win"]), to_ll)
    green, red, grey = "ff32cd32", "ff1e1ec8", "ffdcdcdc"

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

    chains = "".join(
        f"<Folder><name>{r['name']}: {r['length_km']:.1f} km, walls "
        f"{r['wall_km']:.1f}, gaps {r['gap_km']:.1f}</name>"
        + runs(r["coords"], r["walls"] + [r["walls"][-1]],
               lambda w: green if w else red, 4) + "</Folder>"
        for r in rep["shown"])
    l2 = rep["line2_east"]
    l2c = [(p[0], p[1]) for p in l2["trace"]]
    l2f = [("wall" if p[3] else "gap") if p[2] else None for p in l2["trace"]]
    l2_layer = runs(l2c, l2f, lambda f: {"wall": green, "gap": red}.get(f), 3)
    trav = "".join(
        f"<Folder><name>{k} (inside the Serre: walls {v['wall_km']:.1f} of "
        f"{v['inside_km']:.1f} km)</name>"
        + runs([(p[0], p[1]) for p in v["trace"]], [p[2] for p in v["trace"]],
               lambda f: grey if f else None, 2) + "</Folder>"
        for k, v in rep["traverses"].items())
    return f"""<Folder><name>Serre: chains of natural walls</name>
<description><![CDATA[Least-cost chains for the line, not for the army,
between the Tyrrhenian and the Ionian escarpment, from serre_chains.py. Green:
natural wall, where an attacker from the front must gain at least
{sc.WALL_M:.0f} m on steep ground within {sc.R_M:.0f} m by the easiest approach.
Red: gap, needs works. The chains are geographically different alternatives,
not proposals. Line 2 was not an input.]]></description>{chains}</Folder>
<GroundOverlay><name>Serre: wall ground (for some direction)</name><visibility>0</visibility>
<Icon><href>serre_walls.png</href></Icon><gx:LatLonQuad><coordinates>{q}</coordinates></gx:LatLonQuad></GroundOverlay>
<Folder><name>Line 2, eastern third, on the same measure (walls {l2['wall_km']:.1f} of {l2['inside_km']:.1f} km in the Serre)</name>
<visibility>0</visibility>{l2_layer}</Folder>
<Folder><name>August traverses inside the Serre (selection)</name><visibility>0</visibility>{trav}</Folder>
"""


def write_kmz(d, win, must_fill, steep, k, abut, shore, wid, to_ll, l2e, via,
              pts):
    from PIL import Image
    tmp = {}
    for name, arr in (("fill.png", must_fill), ("steep.png", steep)):
        tmp[name] = os.path.join(cfg.RESULTS_DIR, "google_earth", "_" + name)
        Image.fromarray(arr, "RGBA").save(tmp[name], optimize=True)
    q = quad(d, win, to_ll)
    serre = serre_layers(to_ll, tmp)

    def poly(lines, colour, width, name):
        return "".join(
            f"<Placemark><name>{name}</name><Style><LineStyle><color>{colour}"
            f"</color><width>{width}</width></LineStyle></Style><LineString>"
            f"<tessellate>1</tessellate><coordinates>"
            + " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(lo[::2], la[::2]))
            + "</coordinates></LineString></Placemark>"
            for lo, la, _, _ in lines)

    def coords(ll):
        return " ".join(f"{a:.6f},{b:.6f},0" for a, b in ll)

    table = "<br>".join(
        f"{w['lat']:.3f} N: Tyrrhenian {w['tyrrhenian_km']:.1f} km, Ionian "
        f"{w['ionian_km']:.1f} km" for w in wid)
    notes = {
        "Tyrrhenian opening": "Low ground between the sea and the Serre "
        "escarpment. All of it must be closed for E = 40; the lighter the "
        "shade, the dearer it is to cross there. Width on straight lines:<br>"
        + table,
        "Ionian opening": "Low ground between the Serre's eastern escarpment "
        "and the Ionian sea. Crossing here costs about 23 km-equivalent more "
        "than on the Tyrrhenian side, so it needs works only for effects above "
        "23. Narrowest towards 38.72 N. Width on straight lines:<br>" + table,
        "Serre: closed by the ground for E up to 40": "No route through here "
        "costs less than the best route plus 40, so a line here needs no works "
        "for this effect. Where it runs is a question of watching and holding, "
        "which the model does not price. The eastern third of line 2 lies here "
        "until about 16.47 E."}
    labels = "".join(
        f"<Placemark><name>{nm}</name><description><![CDATA[{notes[nm]}]]>"
        f"</description><Style><IconStyle><scale>0</scale></IconStyle>"
        f"<LabelStyle><scale>1.1</scale></LabelStyle></Style><Point>"
        f"<coordinates>{lo:.4f},{la:.4f},0</coordinates></Point></Placemark>"
        for nm, lo, la in LABELS)
    points = "".join(
        f"<Placemark><name>{p['name']}</name><description><![CDATA["
        f"{p.get('basis', '')}<br>{p.get('source', '')}]]></description>"
        f"<Point><coordinates>{p['lon']:.5f},{p['lat']:.5f},0</coordinates>"
        f"</Point></Placemark>" for p in pts)
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2"><Document>
<name>Working map: where a strong barrier needs works</name>
<description><![CDATA[Barrier effect E = 40 km-equivalent, about two days'
march. Shaded ground: every route through it costs less than the best route
plus 40, so a barrier must close it where it crosses it (dark under 10, middle
10-20, light 20-40). Blue line: where the ground takes over, the abutments.
Light blue line: the paleo shoreline, the other abutment. Purple: slopes of
22 degrees or more inside the shaded ground, where works could lean on the
ground. No model line is drawn. Not settled by the model: where the works run
inside the openings; where the line runs in the Serre; where the shore lay at
the ends.]]></description>
<GroundOverlay><name>Ground that must be closed for E = 40</name><Icon><href>fill.png</href></Icon>
<gx:LatLonQuad><coordinates>{q}</coordinates></gx:LatLonQuad></GroundOverlay>
<GroundOverlay><name>Slopes of 22 degrees or more, inside it</name><Icon><href>steep.png</href></Icon>
<gx:LatLonQuad><coordinates>{q}</coordinates></gx:LatLonQuad></GroundOverlay>
<Folder><name>Where the ground takes over (40 contour)</name>{poly(abut, "ffd27814", 4, "ground takes over")}</Folder>
<Folder><name>Paleo shoreline ({cfg.PALEO_DEFAULT})</name>{poly(shore, "ffffc878", 3, "paleo shoreline")}</Folder>
<Folder><name>Labels</name>{labels}</Folder>
{serre}
<Folder><name>For reference</name>
<Placemark><name>Line 2, eastern third (as traced)</name><Style><LineStyle><color>ffffff00</color><width>4</width></LineStyle></Style>
<LineString><tessellate>1</tessellate><coordinates>{coords(l2e)}</coordinates></LineString></Placemark>
<Placemark><name>Road Regium-Capua (Barrington course, conjectured)</name><Style><LineStyle><color>ffffffff</color><width>2</width></LineStyle></Style>
<LineString><tessellate>1</tessellate><coordinates>{coords(via)}</coordinates></LineString></Placemark>
{points}
</Folder>
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)
        for name, p in tmp.items():
            zf.write(p, name)
            os.remove(p)


def write_png(d, win, must, steep, k, abut, shore, wid, to_utm, to_ll, l2e,
              via, pts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    SURFACE, TEXT, TEXT_2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3de"
    r0, r1, c0, c1 = win
    res = d["res"]
    ext = [d["e0"] + c0 * res, d["e0"] + c1 * res,
           d["n0"] - r1 * res, d["n0"] - r0 * res]
    fig = plt.figure(figsize=(12, 11.5), facecolor=SURFACE)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[2.2, 1],
                          hspace=0.28, wspace=0.12)
    ax = fig.add_subplot(gs[0, :])
    z = d["elev"][r0:r1, c0:c1]
    hs = LightSource(315, 35).hillshade(z, vert_exag=2, dx=res, dy=res)
    sea = ~d["paleo_land"][r0:r1, c0:c1]
    ax.imshow(np.where(sea, 0.93, 0.35 + 0.6 * hs), cmap="gray", vmin=0, vmax=1,
              extent=ext, interpolation="bilinear")
    ax.imshow(fill_rgba(must), extent=ext, interpolation="nearest")
    if steep.any():
        st = np.zeros(steep.shape + (4,), np.uint8)
        st[steep] = (110, 40, 160, 220)
        ax.imshow(st, extent=ext, interpolation="nearest")
    riv = (d["catchment"][r0:r1, c0:c1] >= RIVER_KM2) & d["land"][r0:r1, c0:c1]
    rv = np.zeros(riv.shape + (4,), np.uint8)
    rv[riv] = (40, 110, 200, 200)
    ax.imshow(rv, extent=ext, interpolation="nearest")
    for _, _, x, y in shore:
        ax.plot(x, y, color="#4aa3df", lw=1.0)
    for _, _, x, y in abut:
        ax.plot(x, y, color="#1450a0", lw=2.2)
    e, n = to_utm.transform([p[0] for p in l2e], [p[1] for p in l2e])
    ax.plot(e, n, color="#00b8b8", lw=2.4)
    e, n = to_utm.transform([p[0] for p in via], [p[1] for p in via])
    ax.plot(e, n, color=TEXT, lw=1.2, ls=(0, (4, 2)))
    for p in pts:
        e, n = to_utm.transform(p["lon"], p["lat"])
        if ext[0] < e < ext[1] and ext[2] < n < ext[3]:
            ax.plot(e, n, "o", ms=4, color=TEXT)
    for nm, lo, la in LABELS:
        e, n = to_utm.transform(lo, la)
        ax.text(e, n, nm.split(":")[0], fontsize=10, color=TEXT, ha="center",
                bbox=dict(boxstyle="round,pad=0.2", fc=SURFACE, ec="none",
                          alpha=0.8))
    for la in SECTIONS:
        e, n = to_utm.transform([16.12, 16.60], [la, la])
        ax.plot(e, n, color=TEXT_2, lw=0.6, ls=":")
    for lo in np.arange(16.1, 16.61, 0.1):
        e, n = to_utm.transform([lo, lo], [WINDOW[1], WINDOW[3]])
        ax.plot(e, n, color="white", lw=0.4, alpha=0.6)
        ax.text(e[0], ext[2], f"{lo:.1f} E", fontsize=8, color=TEXT_2,
                ha="center", va="top")
    for la in np.arange(38.65, 38.84, 0.05):
        e, n = to_utm.transform([WINDOW[0], WINDOW[2]], [la, la])
        ax.plot(e, n, color="white", lw=0.4, alpha=0.6)
        ax.text(ext[0], n[0], f"{la:.2f} N ", fontsize=8, color=TEXT_2,
                ha="right", va="center")
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(GRID)
    handles = [
        plt.Rectangle((0, 0), 1, 1, fc=np.array(CLASSES[0][1]) / 255),
        plt.Rectangle((0, 0), 1, 1, fc=np.array(CLASSES[1][1]) / 255),
        plt.Rectangle((0, 0), 1, 1, fc=np.array(CLASSES[2][1]) / 255),
        plt.Line2D([], [], color="#1450a0", lw=2.2),
        plt.Line2D([], [], color="#4aa3df", lw=1.0),
        plt.Rectangle((0, 0), 1, 1, fc="#6e28a0"),
        plt.Line2D([], [], color="#00b8b8", lw=2.4),
        plt.Line2D([], [], color=TEXT, lw=1.2, ls=(0, (4, 2)))]
    ax.legend(handles, ["must be closed: dearer by under 10",
                        "10-20", "20-40",
                        "where the ground takes over",
                        f"paleo shoreline ({cfg.PALEO_DEFAULT})",
                        f"slopes {STEEP_DEG:.0f} degrees or more, inside",
                        "line 2, eastern third",
                        "road Regium-Capua (conjectured course)"],
              loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=4,
              fontsize=8, frameon=False, labelcolor=TEXT_2)
    ax.set_title("Where a barrier of two days' march needs works, and where "
                 "the ground takes over", color=TEXT, fontsize=13, loc="left")

    # Cross-sections along straight lines of constant northing.
    sub = gs[1, 0].subgridspec(len(SECTIONS), 1, hspace=0.25)
    for i, la in enumerate(SECTIONS):
        a = fig.add_subplot(sub[i])
        a.set_facecolor(SURFACE)
        e, n = to_utm.transform(16.35, la)
        r = int(np.floor((d["n0"] - n) / res))
        cols = np.arange(c0, c1)
        lon, _ = to_ll.transform(d["e0"] + (cols + 0.5) * res,
                                 np.full(len(cols), d["n0"] - (r + 0.5) * res))
        lon = np.asarray(lon)
        zz = d["elev"][r, cols]
        ex = d["excess"][r, cols]
        land = d["paleo_land"][r, cols]
        for (lim, col), lo_lim in zip(CLASSES, (-1, 10, 20)):
            m = land & np.isfinite(ex) & (ex >= max(lo_lim, 0)) & (ex < lim)
            a.fill_between(lon, 0, 1, where=m, color=np.array(col) / 255,
                           alpha=0.55, transform=a.get_xaxis_transform(),
                           lw=0, step="mid")
        a.fill_between(lon, 0, np.where(land, zz, 0), color="#8a8986", lw=0,
                       step="mid")
        a.set_xlim(16.12, 16.60)
        a.set_ylim(0, 1300)
        a.text(16.125, 1150, f"{la:.3f} N", fontsize=9, color=TEXT)
        a.tick_params(colors=TEXT_2, labelsize=8)
        a.set_yticks([0, 500, 1000])
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            a.spines[s].set_color(GRID)
        if i < len(SECTIONS) - 1:
            a.set_xticklabels([])
        else:
            a.set_xlabel("longitude (degrees east)", color=TEXT_2, fontsize=9)
        if i == 1:
            a.set_ylabel("elevation (m)", color=TEXT_2, fontsize=9)
        if i == 0:
            a.set_title("Cross-sections: shaded where the ground must be closed",
                        color=TEXT, fontsize=10, loc="left")

    b = fig.add_subplot(gs[1, 1])
    b.set_facecolor(SURFACE)
    lat = [w["lat"] for w in wid]
    b.plot([w["tyrrhenian_km"] for w in wid], lat, color="#2a78d6", lw=2,
           marker="o", ms=4)
    b.plot([w["ionian_km"] for w in wid], lat, color="#eb6834", lw=2,
           marker="o", ms=4)
    b.text(15.2, 38.765, "Tyrrhenian", color=TEXT_2, fontsize=9)
    b.text(0.4, 38.755, "Ionian", color=TEXT_2, fontsize=9)
    b.set_xlim(0, 22)
    b.set_ylim(BAND[0] - 0.005, BAND[1] + 0.005)
    b.grid(axis="x", color=GRID, lw=0.8)
    b.tick_params(colors=TEXT_2, labelsize=8)
    for s in ("top", "right"):
        b.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        b.spines[s].set_color(GRID)
    b.set_xlabel("width to close on a straight line (km)", color=TEXT_2,
                 fontsize=9)
    b.set_ylabel("latitude (N)", color=TEXT_2, fontsize=9)
    b.set_title("The openings narrow in\nopposite directions", color=TEXT,
                fontsize=10, loc="left")
    fig.savefig(OUT_PNG, dpi=140, facecolor=SURFACE, bbox_inches="tight")


def main():
    to_utm, to_ll = transformers()
    d = load()
    win = window_cells(d, to_utm)
    r0, r1, c0, c1 = win
    ex = d["excess"].astype(float)
    ex[~d["paleo_land"]] = np.nan
    must = ex < EFFECT
    must_win = np.where(must[r0:r1, c0:c1], ex[r0:r1, c0:c1], np.nan)
    steep, k = steep_inside(d, win, must)
    abut = contours(ex, EFFECT, d, win, to_ll)
    shore = contours(d["paleo_land"].astype(float), 0.5, d, win, to_ll, 1.0)
    wid = widths()
    l2e, via, pts = reference_lines()
    fill = fill_rgba(must_win)
    # Google Earth may shrink overlays wider than 4096 px and lose thin walls,
    # so the KMZ gets a 20 m version: a cell is steep if any 10 m cell in it is.
    h2, w2 = steep.shape[0] // 2 * 2, steep.shape[1] // 2 * 2
    s20 = steep[:h2, :w2].reshape(h2 // 2, 2, w2 // 2, 2).any(axis=(1, 3))
    st = np.zeros(s20.shape + (4,), np.uint8)
    st[s20] = (160, 40, 110, 210)
    write_kmz(d, win, fill, st, k, abut, shore, wid, to_ll, l2e, via, pts)
    write_png(d, win, must_win, steep, k, abut, shore, wid, to_utm, to_ll, l2e,
              via, pts)
    for w in wid:
        print(f"  {w['lat']:.3f} N  Tyrrhenian {w['tyrrhenian_km']:5.2f} km  "
              f"Ionian {w['ionian_km']:5.2f} km")
    print(f"  steep cells inside: {steep.sum() * (10 * 10) / 1e6:.2f} km2")
    print(f"  wrote {OUT_KMZ}\n  wrote {OUT_PNG}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
