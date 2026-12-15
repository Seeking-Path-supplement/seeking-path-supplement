"""
Figure 2 of the article: the three levels of the Crassus reconstruction.
=============================================================================

(a) Regional position: the shortest coast-to-coast chord in each of the three
    necks, with the works each needs at a barrier effect of 20 km-equivalent
    (results/regional_chords.json), and the army's origin at the strait.
(b) Corridor and search sites: the traced line coast to coast, classed by
    stretch (results/corridor_chain.json); the ten convergence sites
    (results/convergence.json); the branches at the gate
    (results/google_earth/gate_variants.kmz) and at the east end
    (holdout/L2_east_end_alternative_2026-12-12T1132.geojson); the five search
    sites of the article's section 5.6; the conjectured Roman roads
    (data/ancient_roads.json) and the moderate palaeo shoreline of the work map.

Basemap: hillshade of data/dem_regional_50m.tif, reprojected to WGS84 and
drawn with the aspect of the mean latitude.

Output: docs/fig/fig2_corridor.png (119 mm wide, 600 dpi) and .pdf.
"""

import json
import math
import os
import re
import sys
import zipfile

import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
import matplotlib.patheffects as pe

HALO = [pe.withStroke(linewidth=1.6, foreground="white")]

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT_DIR = os.path.join(ROOT, "docs", "fig")
DEM50 = os.path.join(ROOT, "data", "dem_regional_50m.tif")

# Colours: categorical slots 1-3 for the three classes (validated, light
# surface); everything else in ink or muted basemap tones.
C_NATURAL = "#257de0"
C_CLOSURE = "#f47230"
C_END = "#00b894"
INK = "#191919"
INK2 = "#4a4a4a"
SEA = "#e9eff5"
COAST = "#8a9aab"
ROAD = "#6f5230"
PALAEO = "#2f5577"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8,
    "axes.edgecolor": "#c2c2c2",
    "axes.linewidth": 0.6,
    "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.major.size": 2, "ytick.major.size": 2,
})


# ---------------------------------------------------------------- basemap
def dem_lonlat(bounds, step):
    """Reproject the 50 m DEM to a lon/lat grid; returns elev, extent, step."""
    w, s, e, n = bounds
    nx = int(round((e - w) / step))
    ny = int(round((n - s) / step))
    dst = np.full((ny, nx), np.nan, dtype="float32")
    with rasterio.open(DEM50) as src:
        reproject(source=rasterio.band(src, 1), destination=dst,
                  src_transform=src.transform, src_crs=src.crs,
                  src_nodata=src.nodata,
                  dst_transform=from_origin(w, n, step, step),
                  dst_crs="EPSG:4326", dst_nodata=np.nan,
                  resampling=Resampling.bilinear)
    return dst, (w, e, s, n)


def hillshade(z, step, lat0, az=315.0, alt=45.0, exag=2.0):
    dx_m = step * 111320.0 * math.cos(math.radians(lat0))
    dy_m = step * 110574.0
    zz = np.nan_to_num(z, nan=0.0) * exag
    gy, gx = np.gradient(zz, dy_m, dx_m)
    gy = -gy  # rows run north to south
    slope = np.pi / 2.0 - np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    azr = np.radians(360.0 - az + 90.0)
    altr = np.radians(alt)
    sh = (np.sin(altr) * np.sin(slope)
          + np.cos(altr) * np.cos(slope) * np.cos(azr - aspect))
    return np.clip(sh, 0, 1)


def draw_base(ax, bounds, step):
    z, ext = dem_lonlat(bounds, step)
    lat0 = 0.5 * (bounds[1] + bounds[3])
    sea = ~np.isfinite(z) | (z <= 0.5)
    hs = hillshade(z, step, lat0)
    # light grey relief: map shade 0..1 to grey 0.62..0.97
    grey = 0.62 + 0.35 * hs
    rgb = np.dstack([grey, grey, grey])
    sea_rgb = np.array(matplotlib.colors.to_rgb(SEA))
    rgb[sea] = sea_rgb
    ax.imshow(rgb, extent=ext, origin="upper", interpolation="bilinear",
              zorder=0)
    land = np.where(sea, 0.0, 1.0)
    lon = np.linspace(ext[0] + step / 2, ext[1] - step / 2, z.shape[1])
    lat = np.linspace(ext[3] - step / 2, ext[2] + step / 2, z.shape[0])
    ax.contour(lon, lat, land, levels=[0.5], colors=COAST, linewidths=0.5,
               zorder=1)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect(1.0 / math.cos(math.radians(lat0)))
    return z, ext


def deg_ticks(ax, xs, ys):
    ax.set_xticks(xs)
    ax.set_yticks(ys)
    ax.set_xticklabels([f"{x:.1f}°E" if abs(x * 10 - round(x * 10)) < 1e-6
                        else f"{x:.2f}°E" for x in xs])
    ax.set_yticklabels([f"{y:.1f}°N" if abs(y * 10 - round(y * 10)) < 1e-6
                        else f"{y:.2f}°N" for y in ys])


def scalebar(ax, lon0, lat0, km, lat_ref):
    dlon = km / (111.320 * math.cos(math.radians(lat_ref)))
    ax.plot([lon0, lon0 + dlon], [lat0, lat0], color=INK, lw=1.2,
            solid_capstyle="butt", zorder=8)
    ax.text(lon0 + dlon / 2, lat0 + 0.004, f"{km:g} km", ha="center",
            va="bottom", fontsize=8, color=INK, zorder=8)


# ---------------------------------------------------------------- data
def kml_lines(path, name_pat=None):
    with zipfile.ZipFile(path) as z:
        text = z.read("doc.kml").decode("utf-8")
    out = []
    for pm in re.findall(r"<Placemark>.*?</Placemark>", text, re.S):
        n = re.search(r"<name>(.*?)</name>", pm, re.S)
        name = n.group(1).strip() if n else ""
        if name_pat and not re.search(name_pat, name):
            continue
        for c in re.findall(r"<coordinates>(.*?)</coordinates>", pm, re.S):
            pts = [tuple(map(float, p.split(",")[:2])) for p in c.split()]
            if len(pts) >= 2:
                out.append((name, np.array(pts)))
    return out


def geod_km(a, b):
    lat = math.radians(0.5 * (a[1] + b[1]))
    dx = (b[0] - a[0]) * 111.320 * math.cos(lat)
    dy = (b[1] - a[1]) * 110.574
    return math.hypot(dx, dy)


def along(pts):
    d = [0.0]
    for i in range(1, len(pts)):
        d.append(d[-1] + geod_km(pts[i - 1], pts[i]))
    return np.array(d)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    chain = json.load(open(os.path.join(RES, "corridor_chain.json"),
                           encoding="utf-8"))
    conv = json.load(open(os.path.join(RES, "convergence.json"),
                          encoding="utf-8"))
    chords = json.load(open(os.path.join(RES, "regional_chords.json"),
                            encoding="utf-8"))
    roads = json.load(open(os.path.join(ROOT, "data", "ancient_roads.json"),
                           encoding="utf-8"))
    gate = kml_lines(os.path.join(RES, "google_earth", "gate_variants.kmz"))
    palaeo = kml_lines(os.path.join(RES, "google_earth", "work_map.kmz"),
                       r"paleo shoreline")
    east_alt = json.load(open(os.path.join(
        ROOT, "holdout", "L2_east_end_alternative_2026-12-12T1132.geojson"),
        encoding="utf-8"))

    runs = chain["runs"]
    line = np.vstack([np.array(r["coords"]) for r in runs])
    s_line = along(line)

    # P 5 is the middle pin of the K 9 - K10 closure run
    p5 = None
    for r in runs:
        if r["from"].startswith("K 9") and r["to"].startswith("K10"):
            p5 = r["coords"][len(r["coords"]) // 2]
    # the forward height and the gate (section 5.6)
    fwd_height = (16.54786, 38.67863)
    gate_mid = None
    for r in runs:
        if r["from"].startswith("R6") and r["to"].startswith("Å3"):
            c = np.array(r["coords"])
            gate_mid = c.mean(axis=0)
    west_end = runs[0]["coords"]
    angitola = np.array(west_end).mean(axis=0)

    # two rows, 119 mm wide: (a) with its labels beside it, (b) full width
    W_MM, H_MM = 119.0, 137.0
    fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4), dpi=300)
    ax_a = fig.add_axes([14 / W_MM, 72.5 / H_MM, 50 / W_MM, 64 / H_MM])
    ax_b = fig.add_axes([14 / W_MM, 21.5 / H_MM, 104 / W_MM, 45 / H_MM])
    ax_a.set_anchor("NW")
    ax_b.set_anchor("NW")

    # ------------------------------------------------------ (a) regional
    b_a = (15.60, 37.90, 16.75, 39.05)
    draw_base(ax_a, b_a, 0.004)
    deg_ticks(ax_a, [15.8, 16.2, 16.6], [38.0, 38.4, 38.8])
    order = {"Catanzaro isthmus": (2, 1.0), "Angitola–Serre": (1, 2.2),
             "Aspromonte neck": (3, 1.0)}
    for ch in chords:
        name = ch["zone"]
        res = ch["result"]
        w, e = ch["west"], ch["east"]
        _, lw = order.get(name, (9, 1.0))
        ax_a.plot([w[0], e[0]], [w[1], e[1]], color=INK, lw=lw,
                  solid_capstyle="round", zorder=5)
        works20 = res["works_km"]["20.0"]
        label = {"Catanzaro isthmus": "Catanzaro",
                 "Angitola–Serre": "Angitola–Serre",
                 "Aspromonte neck": "Aspromonte"}[name]
        txt = f"{label}\n{res['length_km']:.1f} km; works {works20:.1f} km"
        ty = {"Catanzaro": 38.93, "Angitola–Serre": 38.66,
              "Aspromonte": 38.18}[label]
        ax_a.plot([e[0] + 0.015, 16.80], [e[1], ty], color=INK, lw=0.5,
                  clip_on=False, zorder=6)
        ax_a.text(16.83, ty, txt, fontsize=8, color=INK, ha="left",
                  va="center", zorder=7,
                  fontweight="bold" if label == "Angitola–Serre" else None)
    # the army's origin: south of 38.15 N
    # regional_scan.py fixes the origin as a UTM row through (15.90, 38.15)
    from pyproj import Transformer
    to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32632", always_xy=True)
    to_ll = Transformer.from_crs("EPSG:32632", "EPSG:4326", always_xy=True)
    _, n_south = to_utm.transform(15.90, 38.15)
    x0, _ = to_utm.transform(15.60, 38.15)
    x1, _ = to_utm.transform(16.10, 38.15)
    olon, olat = to_ll.transform(np.linspace(x0, x1, 20), np.full(20, n_south))
    ax_a.plot(olon, olat, color=INK2, lw=0.7, ls=(0, (2, 1.5)), zorder=4)
    ax_a.plot([16.12, 16.80], [olat[-1], 38.02], color=INK2, lw=0.5,
              clip_on=False, zorder=6)
    ax_a.text(16.83, 38.02, "army’s origin\n(south of 38.15°N)", fontsize=8,
              color=INK2, ha="left", va="center", zorder=7)
    b_b = (16.08, 38.635, 16.63, 38.815)
    ax_a.add_patch(Rectangle((b_b[0], b_b[1]), b_b[2] - b_b[0],
                             b_b[3] - b_b[1], fill=False, ec=INK2, lw=0.6,
                             ls="-", zorder=6))
    ax_a.text(15.63, 39.03, "a", fontsize=10, fontweight="bold", va="top",
              color=INK)
    scalebar(ax_a, 15.66, 37.96, 20, 38.5)

    # ------------------------------------------------------ (b) corridor
    draw_base(ax_b, b_b, 0.0005)
    deg_ticks(ax_b, [16.1, 16.2, 16.3, 16.4, 16.5, 16.6],
              [38.65, 38.70, 38.75, 38.80])
    ax_b.set_yticklabels([f"{y:.2f}°N" for y in (38.65, 38.70, 38.75, 38.80)])

    # palaeo shoreline (moderate, work map): only parts inside the panel
    for _, pts in palaeo:
        inside = ((pts[:, 0] > b_b[0]) & (pts[:, 0] < b_b[2])
                  & (pts[:, 1] > b_b[1]) & (pts[:, 1] < b_b[3]))
        if inside.sum() >= 2:
            ax_b.plot(pts[:, 0], pts[:, 1], color=PALAEO, lw=0.6,
                      ls=(0, (1, 1.2)), zorder=2)

    # conjectured Roman roads
    for l in roads["lines"]:
        if l["key"] not in ("via", "hipponion_scolacium"):
            continue
        c = np.array(l["coords"])
        ax_b.plot(c[:, 0], c[:, 1], color=ROAD, lw=0.7, zorder=2)

    # convergence sites: a halo along the traced line
    for st in conv["sites"]:
        ctr = (st["lon"], st["lat"])
        k = int(np.argmin([geod_km(ctr, p) for p in line]))
        half = 0.5 * st["length_km"]
        sel = (s_line >= s_line[k] - half) & (s_line <= s_line[k] + half)
        seg = line[sel]
        if len(seg) < 2:
            seg = line[max(0, k - 1):k + 2]
        ax_b.plot(seg[:, 0], seg[:, 1], color=INK, alpha=0.20, lw=7,
                  solid_capstyle="round", zorder=3)

    # branches: gate variants and the east-end ridge alternative
    for name, pts in gate:
        ax_b.plot(pts[:, 0], pts[:, 1], color=INK, lw=0.7,
                  ls=(0, (3, 1.5)), zorder=4)
    for f in east_alt.get("features", [east_alt]):
        g = f.get("geometry", f)
        if g["type"] == "LineString":
            c = np.array(g["coordinates"])[:, :2]
            ax_b.plot(c[:, 0], c[:, 1], color=INK, lw=0.7,
                      ls=(0, (3, 1.5)), zorder=4)

    # the traced line by class
    col = {"natural": C_NATURAL, "closure": C_CLOSURE, "end sector": C_END}
    lw = {"natural": 1.5, "closure": 2.6, "end sector": 2.2}
    for r in runs:
        c = np.array(r["coords"])
        if r["class"] == "closure":
            ax_b.plot(c[:, 0], c[:, 1], color=INK, lw=3.8,
                      solid_capstyle="butt", zorder=4.9)
        ax_b.plot(c[:, 0], c[:, 1], color=col[r["class"]], lw=lw[r["class"]],
                  solid_capstyle="butt", zorder=5)
        if r["class"] == "end sector":
            ax_b.plot(c[:, 0], c[:, 1], color="white", lw=0.7, zorder=5.1)

    # places
    vibo = [p for p in roads["points"] if p["name"].startswith("Vibona")][0]
    ax_b.plot(vibo["lon"], vibo["lat"], marker="s", ms=3.5, color=INK,
              zorder=6)
    ax_b.text(vibo["lon"] + 0.006, vibo["lat"] - 0.004,
              "Vibo Valentia", fontsize=8, color=INK,
              ha="left", va="top", zorder=7)
    ax_b.plot(*fwd_height, marker="^", ms=3.5, color=INK, zorder=7)

    # the five search sites of section 5.6
    sites = [
        (1, angitola, (-0.020, 0.017), "Angitola mouth"),
        (2, gate_mid, (0.020, 0.024), "gate"),
        (3, fwd_height, (0.0, -0.020), "Soverato, forward height"),
        (4, (16.563, 38.705), (0.022, 0.010), "coastal hills 38.69–38.72°N"),
        (5, p5, (-0.006, -0.026), "river pass P 5"),
    ]
    # site 4 is a stretch of coast: draw it as a bracket
    ax_b.plot([16.563, 16.563], [38.69, 38.72], color=INK, lw=1.2,
              solid_capstyle="butt", zorder=6)
    for yy in (38.69, 38.72):
        ax_b.plot([16.560, 16.563], [yy, yy], color=INK, lw=1.0, zorder=6)
    for n, pt, off, lab in sites:
        x, y = pt[0], pt[1]
        tx, ty = x + off[0], y + off[1]
        if n == 4:
            x = 16.563
        ax_b.plot([x, tx], [y, ty], color=INK, lw=0.5, zorder=7)
        ax_b.plot(tx, ty, marker="o", ms=10, mfc=INK, mec="white", mew=0.8,
                  zorder=8)
        ax_b.text(tx, ty, str(n), color="white", fontsize=8,
                  fontweight="bold", ha="center", va="center", zorder=9)

    # area names
    ax_b.text(16.092, 38.765, "Gulf of\nSant’Eufemia", fontsize=8,
              color=PALAEO, style="italic", ha="left", va="center")
    ax_b.text(16.625, 38.657, "Gulf of\nSquillace", fontsize=8, color=PALAEO,
              style="italic", ha="right", va="center")
    ax_b.text(16.31, 38.690, "S E R R E", fontsize=8, color=INK2,
              ha="center", va="center")
    ax_b.text(16.566, 38.680, "Soverato", fontsize=8, color=INK,
              ha="left", va="center")
    ax_b.text(16.142, 38.6985, "Regium–Capua", fontsize=8, color=ROAD,
              style="italic", ha="left", va="bottom", rotation=37,
              rotation_mode="anchor")
    ax_b.text(16.47, 38.783, "Hipponion–Scolacium", fontsize=8, color=ROAD,
              style="italic", ha="center", va="bottom", rotation=12)
    ax_b.text(b_b[0] + 0.004, b_b[3] - 0.004, "b", fontsize=10,
              fontweight="bold", va="top", color=INK)
    scalebar(ax_b, 16.335, 38.643, 5, 38.73)

    # white halo on map text, except the numbers inside the site markers
    for ax in (ax_a, ax_b):
        for t in ax.texts:
            if t.get_color() != "white":
                t.set_path_effects(HALO)

    # legend
    end = (Line2D([], [], color=C_END, lw=2.2), Line2D([], [], color="white", lw=0.7))
    clo = (Line2D([], [], color=INK, lw=3.8, solid_capstyle="butt"),
           Line2D([], [], color=C_CLOSURE, lw=2.6, solid_capstyle="butt"))
    handles = [
        Line2D([], [], color=C_NATURAL, lw=1.5), clo, end,
        Line2D([], [], color=INK, alpha=0.2, lw=7, solid_capstyle="butt"),
        Line2D([], [], color=INK, lw=0.7, ls=(0, (3, 1.5))),
        Line2D([], [], marker="o", ms=7, mfc=INK, mec="white", ls=""),
        Line2D([], [], color=ROAD, lw=0.7),
        Line2D([], [], color=PALAEO, lw=0.6, ls=(0, (1, 1.2))),
    ]
    labels = ["Natural obstacle", "Closure", "End sector", "Convergence site",
              "Branch", "Search site (1–5)", "Roman road (conjectured)",
              "Palaeoshoreline (estimated)"]
    from matplotlib.legend_handler import HandlerTuple
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
               fontsize=8, bbox_to_anchor=(0.5, 0.0), handlelength=2.4,
               columnspacing=1.2, handletextpad=0.6, labelcolor=INK,
               handler_map={tuple: HandlerTuple(ndivide=1, pad=0)})

    png = os.path.join(OUT_DIR, "fig2_corridor.png")
    pdf = os.path.join(OUT_DIR, "fig2_corridor.pdf")
    fig.savefig(png, dpi=600, facecolor="white")
    fig.savefig(pdf)
    print("wrote", png)
    print("wrote", pdf)
    print("P5", p5, "gate", gate_mid, "angitola", angitola)
    print("palaeo placemarks", [(n, len(p), p[:, 0].min().round(3),
                                 p[:, 0].max().round(3), p[:, 1].min().round(3),
                                 p[:, 1].max().round(3)) for n, p in palaeo])


if __name__ == "__main__":
    main()
