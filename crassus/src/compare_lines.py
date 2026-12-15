"""
The landscape result against the lines drawn before it
======================================================

Compares the landscape scan (`landscape_scan.py`) with:

- line 2, hand traced in August (`holdout/L0_line2.geojson`);
- the quick yellow sketch of 1 Nov, read back from a screenshot
  (`holdout/L0_yellow_sketch.geojson`, `digitise_sketch.py`), joined to the
  eastern third of line 2, which it continues;
- the 35 seeking-path traverses (`results/google_earth/seeking_ensemble.kml`);
- the road from Regium to Capua (`data/ancient_roads.json`), when present.

Each drawn line is measured as a barrier in the same currency as the scan. The
line is laid on the 50 m grid as an unbroken chain of cells, extended to the
sea at either end where it stops short. It splits the land into a south side,
where the army starts, and a north side, where it is going. For each cell c on
the line

    P(c) = D_south(c) + D_north(c)

D_south is the cost from the toe to c on the south side, D_north the cost from
c to the northern edge on the north side. That is the scan's profile with a
drawn line in place of a straight one. `works(E)` is the length of the line,
measured along the line as drawn, where P(c) < min P + E. Those stretches are
the openings, where the line needs works for that effect; the ground closes
the rest.

Line 2 is also measured displaced 1 and 2 km north and south. If the ground
along the line as traced does the work, the displaced copies need more works.

The road is a route, not a barrier. For it the question is whether the
cheapest corridor runs where the road ran: the excess over the best route is
read along the road, and the road's crossings of the lines are listed.

Lengths are in grid kilometres, as in the scan; here they exceed ground
distance by about half a per cent.

    python src/compare_lines.py            everything
    python src/compare_lines.py line2      line 2 and its displaced copies only
    python src/compare_lines.py roads      the road, from the saved corridor map
    python src/compare_lines.py outputs    md and KMZ from the saved results
"""

import json
import os
import re
import sys
import time

import numpy as np
from scipy import ndimage
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import landscape_scan as ls
import mass_corridors as mc
import movement_profile as mp
from guard import assert_sealed

EFFECTS_KM = ls.EFFECTS_KM
SAMPLE_M = 5.0
DISPLACEMENTS_KM = (-2.0, -1.0, 1.0, 2.0)     # northing; positive is north
SPLIT = (16.3869, 38.6453)                    # start of line 2's eastern third
FOLLOW_M = 200.0                              # "follows a traverse" within this
CLASSES = ((2.0, "ff1e1ec8", "under 2"), (5.0, "ff1478f0", "2-5"),
           (10.0, "ff28c8fa", "5-10"), (20.0, "ff96f0fa", "10-20"),
           (40.0, "ffd2c8b4", "20-40"), (np.inf, "ffb46414", "40 or more"))
HOLDOUT = os.path.join(cfg.PROJECT_ROOT, "holdout")
ROADS = os.path.join(cfg.DATA_DIR, "ancient_roads.json")


# ── Inputs ───────────────────────────────────────────────────────

def transformers():
    from pyproj import Transformer
    return (Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True),
            Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True))


def geojson_line(name):
    with open(os.path.join(HOLDOUT, name), encoding="utf-8") as fh:
        return [tuple(c[:2]) for c in
                json.load(fh)["features"][0]["geometry"]["coordinates"]]


def traverses():
    path = os.path.join(cfg.RESULTS_DIR, "google_earth", "seeking_ensemble.kml")
    with open(path, encoding="utf-8") as fh:
        kml = fh.read()
    folder = kml.split("<name>02 ")[0]
    out = []
    for sid, blk in re.findall(
            r"<name>(S\d\d)  [^<]*</name>.*?<coordinates>(.*?)</coordinates>",
            folder, flags=re.S):
        out.append((sid, [tuple(float(x) for x in c.split(",")[:2])
                          for c in blk.split()]))
    return out


def ensemble_table():
    """The seeking path's own numbers per traverse, from seeking_ensemble.md."""
    out = {}
    path = os.path.join(cfg.RESULTS_DIR, "seeking_ensemble.md")
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"\| (S\d\d) \| ([\d.]+) km \| ([\d.]+) km \|", line)
            if m:
                out[m.group(1)] = {"length_km": float(m.group(2)),
                                   "dug_km": float(m.group(3))}
    return out


def split_index(line):
    return min(range(len(line)), key=lambda k: (line[k][0] - SPLIT[0]) ** 2
               + (line[k][1] - SPLIT[1]) ** 2)


# ── Laying a line on the grid ────────────────────────────────────

class Grid:
    def __init__(self, s):
        self.res, self.e0, self.n0 = s["res"], s["e0"], s["n0"]
        self.land = s["land"]
        self.shape = self.land.shape
        # nearest cell that is not land, for extending lines to the sea
        _, ind = ndimage.distance_transform_edt(self.land, return_indices=True)
        self.nearest_off = ind

    def cell(self, en):
        en = np.atleast_2d(en)
        c = np.floor((en[:, 0] - self.e0) / self.res).astype(int)
        r = np.floor((self.n0 - en[:, 1]) / self.res).astype(int)
        return r, c

    def centre(self, r, c):
        return np.c_[self.e0 + (np.asarray(c) + 0.5) * self.res,
                     self.n0 - (np.asarray(r) + 0.5) * self.res]

    def inside(self, r, c):
        return (r >= 0) & (r < self.shape[0]) & (c >= 0) & (c < self.shape[1])

    def to_sea(self, en_end):
        """Straight extension from a line end to the nearest cell off land, if
        the end is on land and not next to it."""
        r, c = self.cell(en_end)
        r, c = int(r[0]), int(c[0])
        if not self.inside(np.array([r]), np.array([c]))[0]:
            return None
        if not self.land[r, c]:
            return None
        win = self.land[max(0, r - 1):r + 2, max(0, c - 1):c + 2]
        if not win.all():
            return None
        rr, cc = self.nearest_off[0][r, c], self.nearest_off[1][r, c]
        return self.centre(rr, cc)[0]


def densify(en, step=SAMPLE_M):
    """Samples along a polyline, with the length each sample stands for and the
    index of the vertex its segment starts at."""
    pts, seg_of = [en[0]], [0]
    for k, (a, b) in enumerate(zip(en[:-1], en[1:])):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / step)))
        for j in range(1, n + 1):
            pts.append(a + (b - a) * (j / n))
            seg_of.append(k)
    pts = np.array(pts)
    d = np.hypot(*np.diff(pts, axis=0).T)
    w = np.zeros(len(pts))
    w[:-1] += d / 2
    w[1:] += d / 2
    return pts, w, np.array(seg_of)


def lay(grid, en):
    """The line as an unbroken 4-connected chain of cells (which no 8-connected
    step can cross), plus each sample's cell."""
    pts, w, seg = densify(en)
    r, c = grid.cell(pts)
    chain = [(r[0], c[0])]
    for rr, cc in zip(r[1:], c[1:]):
        pr, pc = chain[-1]
        if (rr, cc) == (pr, pc):
            continue
        if abs(rr - pr) == 1 and abs(cc - pc) == 1:
            chain.append((pr, cc))     # either corner closes the diagonal
        elif abs(rr - pr) > 1 or abs(cc - pc) > 1:
            raise ValueError("sampling too coarse for the grid")
        chain.append((rr, cc))
    chain = np.array(chain)
    ok = grid.inside(chain[:, 0], chain[:, 1])
    mask = np.zeros(grid.shape, bool)
    mask[chain[ok, 0], chain[ok, 1]] = True
    return mask & grid.land, pts, w, seg, (r, c)


# ── The measure ──────────────────────────────────────────────────

class Network:
    def __init__(self, s, g, idx, row_south):
        self.s, self.g, self.idx = s, g, idx
        land = s["land"]
        self.land = land
        rows_any = np.flatnonzero(land.any(axis=1))
        self.deep = np.zeros(land.shape, bool)
        self.deep[rows_any.max() - 5:] = True
        self.deep &= land
        self.source = np.zeros(land.shape, bool)
        self.source[row_south:] = True
        self.source &= land
        self.target = np.zeros(land.shape, bool)
        self.target[0] = land[0]
        src = idx[self.source]
        tgt = idx[self.target]
        ds = csgraph.dijkstra(g, directed=False, indices=src, min_only=True)
        dn = csgraph.dijkstra(g, directed=False, indices=tgt, min_only=True)
        total = (ds + dn) / 1000.0
        self.tstar = float(np.nanmin(total[np.isfinite(total)]))
        self.excess = np.full(land.shape, np.nan, np.float32)
        self.excess[land] = total - self.tstar

    def half(self, keep_mask, start_mask):
        keep = self.idx[keep_mask]
        sub = self.g[keep][:, keep]
        pos = np.searchsorted(keep, self.idx[start_mask & keep_mask])
        return keep, csgraph.dijkstra(sub, directed=False, indices=pos,
                                      min_only=True)

    def profile(self, line_mask):
        """P on the line's cells, or None if the line leaves a way round."""
        free = self.land & ~line_mask
        lab, _ = ndimage.label(free, np.ones((3, 3), bool))
        north = np.setdiff1d(np.unique(lab[self.target & free]), [0])
        deep = np.setdiff1d(np.unique(lab[self.deep & free]), [0])
        if np.intersect1d(north, deep).size:
            return None, {}
        src_ok = self.source & free & ~np.isin(lab, north)
        south = np.setdiff1d(np.unique(lab[src_ok]), [0])
        s_mask = np.isin(lab, south) | line_mask
        n_mask = np.isin(lab, north) | line_mask
        p = np.full(self.land.shape, np.nan)
        ks, ds = self.half(s_mask, src_ok)
        kn, dn = self.half(n_mask, self.target & ~line_mask)
        on = self.idx[line_mask]
        d_s = ds[np.searchsorted(ks, on)]
        d_n = dn[np.searchsorted(kn, on)]
        p[line_mask] = (d_s + d_n) / 1000.0
        info = {"sources_north_of_line": int((self.source & free).sum()
                                             - src_ok.sum())}
        return p, info

    def way_round(self, line_mask):
        free = self.land & ~line_mask
        keep = self.idx[free]
        sub = self.g[keep][:, keep]
        pos_s = np.searchsorted(keep, self.idx[self.source & free])
        pos_t = np.searchsorted(keep, self.idx[self.target & free])
        d = csgraph.dijkstra(sub, directed=False, indices=pos_s, min_only=True)
        return float(d[pos_t].min() / 1000.0)


def measure(net, grid, en, name, to_ll, part=None, keep_profile=False):
    """Lay the line, extend it to the sea, and measure it."""
    en = np.asarray(en, float)
    ext = []
    a = grid.to_sea(en[0])
    if a is not None:
        en = np.vstack([a, en])
        ext.append(float(np.hypot(*(en[1] - a))))
        part = None if part is None else np.concatenate([part[:1], part])
    b = grid.to_sea(en[-1])
    if b is not None:
        en = np.vstack([en, b])
        ext.append(float(np.hypot(*(en[-2] - b))))
        part = None if part is None else np.concatenate([part, part[-1:]])
    mask, pts, w, seg, (r, c) = lay(grid, en)
    rec = {"name": name, "length_km": float(w.sum() / 1000),
           "extended_km": [round(x / 1000, 3) for x in ext]}
    lon, lat = to_ll.transform(pts[:, 0], pts[:, 1])
    rec["lat_range"] = [float(np.min(lat)), float(np.max(lat))]
    inside = grid.inside(r, c)
    rr, cc = np.where(inside, r, 0), np.where(inside, c, 0)
    on_land = inside & grid.land[rr, cc]
    fp = net.s["footprint"]
    rec["in_10m"] = float(fp[rr[on_land], cc[on_land]].mean()) if fp is not None else 0.0
    p, info = net.profile(mask)
    rec.update(info)
    if p is None:
        rec["complete"] = False
        rec["way_round_excess_km"] = net.way_round(mask) - net.tstar
        return rec, None
    rec["complete"] = True
    ps = np.where(on_land, p[rr, cc], np.nan)
    ok = np.isfinite(ps)
    pstar = float(ps[ok].min())
    k = int(np.flatnonzero(ok)[np.argmin(ps[ok])])
    rec["pstar_km"] = pstar
    rec["pstar_minus_tstar_km"] = pstar - net.tstar
    rec["cheapest_crossing"] = [round(float(lon[k]), 4), round(float(lat[k]), 4)]
    rec["works_km"], rec["openings"] = {}, {}
    for e in EFFECTS_KM:
        m = ok & (ps < pstar + e)
        rec["works_km"][str(e)] = float(w[m].sum() / 1000)
        ops = []
        for i0, i1 in runs(m):
            ops.append({"from": [round(float(lon[i0]), 4), round(float(lat[i0]), 4)],
                        "to": [round(float(lon[i1]), 4), round(float(lat[i1]), 4)],
                        "length_km": float(w[i0:i1 + 1].sum() / 1000),
                        "excess_km": float(np.nanmin(ps[i0:i1 + 1]) - pstar)})
        rec["openings"][str(e)] = ops
    if part is not None:
        rec["by_part"] = {}
        lab = np.asarray(part)[seg]
        for nm in np.unique(lab):
            sel = lab == nm
            rec["by_part"][str(nm)] = {
                "length_km": float(w[sel].sum() / 1000),
                "works_km": {str(e): float(w[sel & ok & (ps < pstar + e)].sum()
                                           / 1000) for e in EFFECTS_KM}}
    trace = {"lon": lon, "lat": lat, "excess": ps - pstar}
    if keep_profile:
        cum = np.cumsum(w) / 1000
        at = np.searchsorted(cum, np.arange(0, cum[-1], 0.25))
        rec["profile"] = [[round(float(cum[k]), 3), round(float(lon[k]), 5),
                           round(float(lat[k]), 5),
                           None if np.isnan(ps[k]) else
                           round(float(min(ps[k] - pstar, 999.0)), 2)]
                          for k in at]
        for nm, v in rec.get("by_part", {}).items():
            sel = np.asarray(part)[seg] == nm
            fin = sel & ok
            v["min_excess_km"] = float((ps[fin] - pstar).min()) if fin.any() else None
    return rec, trace


def runs(m):
    if not m.any():
        return []
    d = np.diff(np.r_[0, m.astype(np.int8), 0])
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))


# ── Following ────────────────────────────────────────────────────

def follows(en_line, others, step=50.0):
    """Share of a line's length within FOLLOW_M of each other line."""
    from scipy.spatial import cKDTree
    pts, w, _ = densify(np.asarray(en_line, float), step)
    out = {}
    for name, en in others:
        q, _, _ = densify(np.asarray(en, float), step)
        d, _ = cKDTree(q).query(pts)
        out[name] = float(w[d <= FOLLOW_M].sum() / w.sum())
    return out


# ── The road ─────────────────────────────────────────────────────

EXCESS_NPZ = os.path.join(cfg.DERIVED_DIR, "corridor_excess_base.npz")
TRACES_NPZ = os.path.join(cfg.DERIVED_DIR, "line_comparison_traces.npz")
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "line_comparison.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "line_comparison.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "line_comparison.kmz")
MAX_EXTENSION_KM = 3.0      # a line that needs more does not reach the sea


CROSSED = ("line2", "sketch_plus_line2_east", "S06", "S01", "S15")
ISTHMUS_LAT_MAX = 38.95     # Terina; north of it the road heads for Consentia
                            # over the hills, the model's army along the coast


def roads(to_utm):
    """The road against the corridor map and the measured lines.

    Points: the corridor excess at each, and the least within its stated
    uncertainty. Courses: the excess along each, the share of it in the paleo
    marsh or sea, and where it crosses the measured lines and the scan's best
    line for E = 40, with how much dearer crossing that line is there than at
    its cheapest crossing."""
    import costs
    from shapely.geometry import LineString
    if not os.path.exists(ROADS) or not os.path.exists(EXCESS_NPZ):
        return None
    _, to_ll = transformers()
    with open(ROADS, encoding="utf-8") as fh:
        spec = json.load(fh)
    z = np.load(EXCESS_NPZ)
    excess, e0, n0, res = z["excess"], float(z["e0"]), float(z["n0"]), float(z["res"])
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    _, _, wet = costs.apply_scenario(t["elev"], t["sea"], t["land"],
                                     cfg.PALEO_DEFAULT)

    def cells(en):
        r = np.floor((n0 - en[:, 1]) / res).astype(int)
        c = np.floor((en[:, 0] - e0) / res).astype(int)
        ok = (r >= 0) & (r < excess.shape[0]) & (c >= 0) & (c < excess.shape[1])
        return np.where(ok, r, 0), np.where(ok, c, 0), ok

    points = []
    for p in spec.get("points", []):
        e, n = to_utm.transform(p["lon"], p["lat"])
        r, c, _ = cells(np.array([[e, n]]))
        r, c = int(r[0]), int(c[0])
        rad = int(round(p.get("uncertainty_km", 0.0) * 1000 / res))
        win = excess[max(0, r - rad):r + rad + 1, max(0, c - rad):c + rad + 1]
        points.append(dict(p, excess_at_km=float(excess[r, c]),
                           excess_min_within_km=float(np.nanmin(win))
                           if np.isfinite(win).any() else None))

    # What the courses may cross: the measured lines and the scan's best line.
    targets = {}
    if os.path.exists(TRACES_NPZ):
        tr = load_traces()
        for k in CROSSED:
            if k in tr:
                e, n = to_utm.transform(tr[k]["lon"], tr[k]["lat"])
                targets[k] = (np.c_[e, n], tr[k]["excess"])
    base, best = scan_reference()
    row = next(r for r in base if r["lat"] == best["40.0"]["lat"])
    n_row = n0 - (row["row"] + 0.5) * res
    ops = row["openings"]["40.0"]
    span = np.array([[e0, n_row], [e0 + excess.shape[1] * res, n_row]])

    lines = []
    for ln in spec.get("lines", []):
        en = np.array([to_utm.transform(*c) for c in ln["coords"]])
        pts, w, _ = densify(en, 50.0)
        r, c, ok = cells(pts)
        ex = np.where(ok, excess[r, c], np.nan)
        fin = np.isfinite(ex)
        total = w.sum()
        _, lat_all = to_ll.transform(pts[:, 0], pts[:, 1])
        south = np.asarray(lat_all) < ISTHMUS_LAT_MAX
        rec = {"name": ln["name"], "key": ln.get("key"),
               "status": ln.get("status"), "length_km": float(total / 1000)}
        for tag, sel in (("", np.ones_like(south)), ("isthmus_", south)):
            tot = w[sel].sum()
            if tot == 0:
                continue
            rec[tag + "length_km"] = float(tot / 1000)
            rec[tag + "share_off_land"] = float(w[sel & ~fin].sum() / tot)
            rec[tag + "share_in_marsh"] = float(w[sel & ok & wet[r, c]].sum() / tot)
            rec[tag + "share_excess_below"] = {
                str(x): float(w[sel & fin & (ex < x)].sum() / w[sel & fin].sum())
                for x in (2.0, 5.0, 10.0, 20.0)}
        cum = np.cumsum(w) / 1000
        at = np.searchsorted(cum, np.arange(0, cum[-1], 0.1))
        lon, lat = to_ll.transform(pts[at, 0], pts[at, 1])
        rec["profile"] = [[round(float(cum[k]), 2), round(float(a), 5),
                           round(float(b), 5),
                           None if not fin[k] else round(float(ex[k]), 2)]
                          for k, a, b in zip(at, lon, lat)]
        road = LineString(en)
        cross = []
        for k, (ten, tex) in targets.items():
            for q in _points(road.intersection(LineString(ten))):
                j = int(np.argmin(np.hypot(*(ten - q).T)))
                cl, ca = to_ll.transform(*q)
                cross.append({"line": k, "lon": round(cl, 4), "lat": round(ca, 4),
                              "line_excess_km": None if np.isnan(tex[j])
                              else round(float(tex[j]), 1)})
        for q in _points(road.intersection(LineString(span))):
            col = int(np.floor((q[0] - e0) / res))
            hit = [o for o in ops if o["col_from"] <= col <= o["col_to"]]
            cl, ca = to_ll.transform(*q)
            rec_x = {"line": f"scan {row['lat']:.3f} N", "lon": round(cl, 4),
                     "lat": round(ca, 4), "in_opening_at_40": bool(hit)}
            if hit:
                a, _ = to_ll.transform(e0 + hit[0]["col_from"] * res, n_row)
                b, _ = to_ll.transform(e0 + (hit[0]["col_to"] + 1) * res, n_row)
                rec_x["opening_lon"] = [round(a, 3), round(b, 3)]
            cross.append(rec_x)
        rec["crossings"] = cross
        lines.append(rec)
    return {"spec": {k: v for k, v in spec.items() if k != "lines"},
            "points": points, "lines": lines}


def _points(geom):
    if geom.is_empty:
        return []
    if geom.geom_type == "Point":
        return [np.array(geom.coords[0])]
    return [np.array(g.coords[0]) for g in getattr(geom, "geoms", [])
            if g.geom_type == "Point"]


# ── Output ───────────────────────────────────────────────────────

def colour_of(x):
    return next(c for lim, c, _ in CLASSES if x < lim)


def kml_trace(name, trace, visible=True, width=4, desc=""):
    """A line split into runs of the same excess class."""
    ex = trace["excess"]
    cls = np.array([next((k for k, (lim, _, _) in enumerate(CLASSES)
                          if v < lim), len(CLASSES) - 1) if not np.isnan(v)
                    else -1 for v in ex])
    items = []
    start = 0
    for i in range(1, len(cls) + 1):
        if i == len(cls) or cls[i] != cls[start]:
            if cls[start] >= 0:
                sl = slice(start, min(i + 1, len(cls)))
                step = max(1, (sl.stop - sl.start) // 400)
                lo = trace["lon"][sl][::step]
                la = trace["lat"][sl][::step]
                coords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(lo, la))
                items.append(
                    f"<Placemark><styleUrl>#x{cls[start]}</styleUrl>"
                    f"<LineString><tessellate>1</tessellate><coordinates>"
                    f"{coords}</coordinates></LineString></Placemark>")
            start = i
    return (f"<Folder><name>{name}</name><visibility>{int(visible)}"
            f"</visibility><description><![CDATA[{desc}]]></description>"
            f"{''.join(items)}</Folder>")


def write_kmz(path, folders):
    import zipfile
    styles = "".join(
        f"<Style id=\"x{k}\"><LineStyle><color>{c}</color><width>5</width>"
        f"</LineStyle></Style>" for k, (_, c, _) in enumerate(CLASSES))
    legend = ", ".join(f"{nm}" for _, _, nm in CLASSES)
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Drawn lines measured as barriers</name>
<description><![CDATA[Each line is coloured by how much dearer it is to cross
there than at the line's cheapest crossing, in km-equivalent: {legend}. A
stretch in class X needs works for any barrier effect above X; the ground
closes it for effects below. Same cost model as the landscape scan.]]></description>
{styles}
{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", doc)


def network():
    """The base-case movement network, its best route, and the grid."""
    to_utm, _ = transformers()
    t, h = ls.regional()
    tr = t["transform"]
    n0, res = float(tr[5]), float(t["res"])
    _, n_south = to_utm.transform(15.90, mc.SOUTH_LAT_MAX)
    row_south = int(round((n0 - n_south) / res))
    s = ls.surfaces(dict(ls.BASE), t, h)
    g, idx = mp.build_graph({"land": s["land"], "res": s["res"]}, s["steps"],
                            extra=s["extra"])
    return Network(s, g.tocsr(), idx, row_south), Grid(s), s


def main(which="all"):
    assert_sealed("line comparison")
    if which in ("roads", "outputs"):
        with open(OUT_JSON, encoding="utf-8") as fh:
            report = json.load(fh)
        if which == "roads":
            to_utm, _ = transformers()
            report["roads"] = roads(to_utm)
            with open(OUT_JSON, "w", encoding="utf-8") as fh:
                json.dump(report, fh, indent=1)
        write_outputs(report)
        return
    t0 = time.time()
    to_utm, to_ll = transformers()
    net, grid, s = network()
    print(f"  network ready, T* {net.tstar:.1f} km-eq, "
          f"{time.time() - t0:.0f} s", flush=True)

    out_json = OUT_JSON
    report = {"tstar_km": net.tstar, "effects_km": EFFECTS_KM, "lines": {}}
    if os.path.exists(out_json):
        with open(out_json, encoding="utf-8") as fh:
            report["lines"] = json.load(fh).get("lines", {})
    traces = {}

    def run(key, ll, part=None, keep_profile=False):
        en = np.array([to_utm.transform(*c) for c in ll])
        t1 = time.time()
        rec, trace = measure(net, grid, en, key, to_ll, part, keep_profile)
        report["lines"][key] = rec
        traces[key] = trace
        wk = rec.get("works_km", {})
        print(f"  {key:28s} {rec['length_km']:6.1f} km  "
              + ("works " + " ".join(f"{wk[str(e)]:5.2f}" for e in EFFECTS_KM)
                 if rec["complete"] else
                 f"INCOMPLETE, way round +{rec['way_round_excess_km']:.1f}")
              + f"  ({time.time() - t1:.0f} s)", flush=True)

    line2 = geojson_line("L0_line2.geojson")
    i = split_index(line2)
    part2 = np.array(["west_and_middle"] * i + ["east"] * (len(line2) - i))
    run("line2", line2, part2, True)
    for dk in DISPLACEMENTS_KM:
        en = np.array([to_utm.transform(*c) for c in line2])
        en[:, 1] += dk * 1000
        ll = [to_ll.transform(e, n) for e, n in en]
        run(f"line2_shift_{dk:+.0f}km", ll, part2)

    if which == "all":
        sketch = geojson_line("L0_yellow_sketch.geojson")
        east = line2[i:]
        en_east = np.array([to_utm.transform(*c) for c in east])
        end = np.array(to_utm.transform(*sketch[-1]))
        j = int(np.argmin(np.hypot(*(en_east - end).T)))
        joined = sketch + east[j:]
        report["sketch_join"] = {
            "vertex_on_line2_east": j,
            "gap_km": float(np.hypot(*(en_east[j] - end)) / 1000),
            "east_skipped_km": float(np.hypot(*np.diff(en_east[:j + 1], axis=0)
                                              .T).sum() / 1000)}
        partk = np.array(["sketch"] * len(sketch) + ["line2_east"]
                         * (len(east) - j))
        run("sketch_plus_line2_east", joined, partk, True)

        trav = traverses()
        table = ensemble_table()
        for sid, ll in trav:
            run(sid, ll)
            report["lines"][sid]["seeking"] = table.get(sid)
        en_tr = [(sid, [to_utm.transform(*c) for c in ll]) for sid, ll in trav]
        en_sk = [to_utm.transform(*c) for c in sketch]
        fol = follows(en_sk, en_tr)
        report["sketch_follows"] = dict(sorted(fol.items(),
                                               key=lambda kv: -kv[1]))
        en_l2 = [to_utm.transform(*c) for c in line2]
        report["line2_follows"] = dict(sorted(
            follows(en_l2, en_tr).items(), key=lambda kv: -kv[1]))
        np.savez_compressed(EXCESS_NPZ, excess=net.excess, e0=s["e0"],
                            n0=s["n0"], res=s["res"])

    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    saved = dict(np.load(TRACES_NPZ)) if os.path.exists(TRACES_NPZ) else {}
    for k, tr_ in traces.items():
        if tr_ is None:
            continue
        for f in ("lon", "lat", "excess"):
            saved[f"{k}__{f}"] = np.asarray(tr_[f])[::4].astype(np.float32)
    np.savez_compressed(TRACES_NPZ, **saved)
    write_outputs(report)
    print(f"  {time.time() - t0:.0f} s")


def load_traces():
    z = np.load(TRACES_NPZ)
    keys = sorted({k.rsplit("__", 1)[0] for k in z.files})
    return {k: {f: z[f"{k}__{f}"].astype(float) for f in ("lon", "lat", "excess")}
            for k in keys}


def group(rec):
    """Where a measured line belongs in the comparison."""
    if rec["name"].startswith(("line2", "sketch")):
        return "drawn"
    if not rec["complete"] or max(rec["extended_km"] or [0]) > MAX_EXTENSION_KM:
        return "not coast to coast"
    return "inside the 10 m model" if rec["in_10m"] > 0.9 else "south, 50 m only"


def scan_reference():
    with open(os.path.join(cfg.RESULTS_DIR, "landscape_scan.json"),
              encoding="utf-8") as fh:
        base = json.load(fh)["variants"]["base"]
    cand = [r for r in base if r.get("in_10m", 0) > 0.9]
    best = {}
    for e in EFFECTS_KM:
        r = min(cand, key=lambda r: r["works_km"][str(e)])
        best[str(e)] = {"lat": r["lat"], "works_km": r["works_km"][str(e)]}
    return base, best


def same_row(base, lonlat):
    """The scan line through the same grid row as a point."""
    to_utm, _ = transformers()
    t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
    n0, res = float(t["transform"][5]), float(t["res"])
    _, n = to_utm.transform(*lonlat)
    row = (n0 - n) / res
    return min(base, key=lambda r: abs(r["row"] - row))


def write_outputs(report):
    write_md(report)
    print(f"  wrote {OUT_MD}")
    if os.path.exists(TRACES_NPZ):
        write_kmz_saved(report, load_traces())
        print(f"  wrote {OUT_KMZ}")


def write_kmz_saved(report, traces):
    L = report["lines"]
    folders = []
    if "line2" in traces:
        folders.append(kml_trace("Line 2 as drawn", traces["line2"]))
        shifted = sorted(k for k in traces if k.startswith("line2_shift"))
        folders.append("<Folder><name>Line 2 displaced (control)</name>"
                       "<visibility>0</visibility>" + "".join(
                           kml_trace(k[len("line2_shift_"):-2] + " km north",
                                     traces[k], False) for k in shifted)
                       + "</Folder>")
    if "sketch_plus_line2_east" in traces:
        folders.append(kml_trace(
            "Yellow sketch + eastern third of line 2",
            traces["sketch_plus_line2_east"],
            desc="The sketch is read back from a screenshot, to within about "
                 "100-250 m. It is joined to the eastern third of line 2 by a "
                 "straight segment from its last vertex to the nearest vertex "
                 "of the third."))
    for gname in ("inside the 10 m model", "south, 50 m only",
                  "not coast to coast"):
        ks = [k for k in sorted(traces) if re.match(r"S\d\d$", k)
              and k in L and group(L[k]) == gname]
        if ks:
            folders.append(f"<Folder><name>Traverses, {gname}</name>"
                           f"<visibility>0</visibility>"
                           + "".join(kml_trace(k, traces[k], False, 3)
                                     for k in ks) + "</Folder>")
    rd = report.get("roads")
    if rd:
        items = []
        for p in rd["points"]:
            items.append(
                f"<Placemark><name>{p['name']}</name><description><![CDATA["
                f"{p.get('basis', '')}<br>{p.get('source', '')}<br>"
                f"uncertainty {p.get('uncertainty_km', 0)} km<br>corridor "
                f"excess here {p['excess_at_km']:.1f} km-equivalent"
                f"]]></description><Point><coordinates>{p['lon']:.5f},"
                f"{p['lat']:.5f},0</coordinates></Point></Placemark>")
        for ln in rd.get("lines", []):
            pr = np.array([[x[1], x[2], np.nan if x[3] is None else x[3]]
                           for x in ln["profile"]])
            items.append(kml_trace(
                ln["name"], {"lon": pr[:, 0], "lat": pr[:, 1],
                             "excess": pr[:, 2]},
                desc=f"{ln['status']}<br>Coloured by corridor excess: how "
                     f"much dearer than the best route from the toe to the "
                     f"north a route through the point is."))
        folders.append(f"<Folder><name>{rd['spec'].get('name', 'Road')}"
                       f"</name><description><![CDATA[{rd['spec'].get('note', '')}"
                       f"]]></description>{''.join(items)}</Folder>")
    write_kmz(OUT_KMZ, folders)


def write_md(report):
    L = report["lines"]
    base, best = scan_reference()
    E = [str(e) for e in EFFECTS_KM]

    def wk(r):
        return " | ".join(f"{r['works_km'][e]:.1f}" for e in E)

    def openings40(r):
        ops = sorted(r["openings"]["40.0"], key=lambda o: o["from"][0])
        return ", ".join(f"{o['from'][0]:.2f}-{o['to'][0]:.2f} E "
                         f"({o['length_km']:.1f} km, +{o['excess_km']:.0f})"
                         for o in ops if o["length_km"] >= 0.1)

    out = ["# Drawn lines measured as barriers", "",
           "Produced by `compare_lines.py`; method in its docstring. Same cost "
           "model as the landscape scan, base case. Works in km along the line "
           "as drawn, for barrier effect E in km-equivalent; 20 is about a "
           "day's march.", "",
           f"Cheapest route from the toe to the northern edge: "
           f"{report['tstar_km']:.1f} km-equivalent.", "",
           "## The scan's best straight lines, for reference", "",
           "| E | least works | at |", "|---|---|---|"]
    for e in E:
        out.append(f"| {float(e):g} | {best[e]['works_km']:.1f} km | "
                   f"{best[e]['lat']:.3f} N |")
    out += ["", "## Drawn lines", "",
            "`same row` is the scan's straight line through the grid row of "
            "the drawn line's cheapest crossing. Openings at E = 40 are given "
            "by longitude, with their length along the line and how much "
            "dearer crossing there is than at the line's cheapest crossing.", "",
            "| line | length | cheapest crossing | works 5 | works 10 | works 20 "
            "| works 40 | same row: works 10 / 20 / 40 | openings at E = 40 |",
            "|---|---|---|---|---|---|---|---|---|"]
    order = [k for k in ["line2", "sketch_plus_line2_east"] + sorted(
        k for k in L if k.startswith("line2_shift")) if k in L]
    for k in order:
        r = L[k]
        row = same_row(base, r["cheapest_crossing"])
        w = row["works_km"]
        out.append(
            f"| {k} | {r['length_km']:.1f} km | {r['cheapest_crossing'][1]:.3f} "
            f"N {r['cheapest_crossing'][0]:.3f} E | {wk(r)} | {row['lat']:.3f} N: "
            f"{w['10.0']:.1f} / {w['20.0']:.1f} / {w['40.0']:.1f} | "
            f"{openings40(r)} |")
    out += ["", "### By part", "",
            "`least excess` is how much dearer the cheapest crossing of the "
            "part is than the line's cheapest crossing.", "",
            "| line | part | length | works 5 | works 10 | works 20 | works 40 "
            "| least excess |", "|---|---|---|---|---|---|---|---|"]
    for k in order:
        for nm, v in L[k].get("by_part", {}).items():
            me = v.get("min_excess_km")
            out.append(f"| {k} | {nm} | {v['length_km']:.1f} km | " + " | ".join(
                f"{v['works_km'][e]:.1f}" for e in E)
                + " | " + ("" if me is None else f"+{me:.1f}") + " |")
    if "sketch_join" in report:
        j = report["sketch_join"]
        fol = ", ".join(f"{k} {v:.0%}" for k, v in
                        report["sketch_follows"].items() if v >= 0.05)
        fol2 = ", ".join(f"{k} {v:.0%}" for k, v in
                         report["line2_follows"].items() if v >= 0.05)
        out += ["", f"The sketch's last vertex is {j['gap_km']:.2f} km from the "
                f"nearest vertex of the eastern third; the join skips the first "
                f"{j['east_skipped_km']:.1f} km of the third. Share of the "
                f"sketch within {FOLLOW_M:.0f} m of a traverse: {fol}. Of line "
                f"2: {fol2 or 'none above 5 %'}."]
    notes = {
        "inside the 10 m model": "",
        "south, 50 m only": "Outside the 10 m model, priced from 50 m elevation "
                            "alone; comparable with the lines above only "
                            "roughly.",
        "not coast to coast": f"These do not reach the sea at both ends within "
                              f"{MAX_EXTENSION_KM:.0f} km, so their numbers "
                              f"measure the extension rather than the "
                              f"traverse."}
    for gname, note in notes.items():
        ks = [k for k in sorted(L) if re.match(r"S\d\d$", k)
              and group(L[k]) == gname]
        if not ks:
            continue
        out += ["", f"## Traverses, {gname}", ""]
        if note:
            out += [note, ""]
        out += ["| id | length | dug (own measure) | extended | cheapest "
                "crossing | works 5 | works 10 | works 20 | works 40 | openings "
                "at E = 40 |", "|---|---|---|---|---|---|---|---|---|---|"]
        for k in ks:
            r = L[k]
            dug = (r.get("seeking") or {}).get("dug_km", float("nan"))
            ext = f"{max(r['extended_km'] or [0]):.1f} km"
            if not r["complete"]:
                out.append(f"| {k} | {r['length_km']:.1f} km | {dug:.1f} km | "
                           f"{ext} | leaves a way round, "
                           f"+{r['way_round_excess_km']:.1f} | | | | | |")
                continue
            out.append(
                f"| {k} | {r['length_km']:.1f} km | {dug:.1f} km | {ext} | "
                f"{r['cheapest_crossing'][1]:.3f} N {r['cheapest_crossing'][0]:.3f}"
                f" E | {wk(r)} | {openings40(r)} |")
    rd = report.get("roads")
    if rd:
        out += ["", f"## {rd['spec'].get('name', 'Road')}", ""]
        if rd["spec"].get("note"):
            out += [rd["spec"]["note"], ""]
        out += ["Corridor excess: how much dearer than the best route a route "
                "through the point is, in km-equivalent. `within` is the least "
                "excess inside the point's stated uncertainty.", "",
                "| point | lat | lon | basis | uncertainty | excess | within |",
                "|---|---|---|---|---|---|---|"]
        for p in rd["points"]:
            w = p["excess_min_within_km"]
            out.append(f"| {p['name']} | {p['lat']:.4f} | {p['lon']:.4f} | "
                       f"{p.get('basis', '')} | {p.get('uncertainty_km', 0)} km "
                       f"| {p['excess_at_km']:.1f} | "
                       + ("" if w is None else f"{w:.1f}") + " |")
        out += ["", "### Courses", "",
                "Share of each course, by length, where the corridor excess is "
                "below a level, and the share in the paleo marsh or sea "
                f"(scenario '{cfg.PALEO_DEFAULT}'). `isthmus` is the part south "
                f"of {ISTHMUS_LAT_MAX} N (Terina): north of it the road climbs "
                "towards Consentia, while the model's army goes on along the "
                "coast to the northern edge, so the two have different goals.",
                "", "| course | part | length | below 2 | below 5 | below 10 | "
                "below 20 | in marsh | in sea |",
                "|---|---|---|---|---|---|---|---|---|"]
        for ln in rd.get("lines", []):
            for tag, label in (("", "all"), ("isthmus_", "isthmus")):
                if tag + "length_km" not in ln:
                    continue
                sh = ln[tag + "share_excess_below"]
                out.append(f"| {ln['name']} | {label} | "
                           f"{ln[tag + 'length_km']:.1f} km | "
                           + " | ".join(f"{sh[x]:.0%}" for x in
                                        ("2.0", "5.0", "10.0", "20.0"))
                           + f" | {ln[tag + 'share_in_marsh']:.0%} | "
                           f"{ln[tag + 'share_off_land']:.0%} |")
        out += ["", "### Where the courses cross the measured lines", "",
                "For a drawn line: how much dearer crossing that line is where "
                "the road crosses it than at its cheapest crossing. Below 40, "
                "the road passes through an opening that needs works for "
                "E = 40. For the scan's line: whether the road passes through "
                "one of its openings at E = 40. A course that runs along a "
                "line crosses it many times; the range is given.", "",
                "| course | line | crossings | first at | dearer than cheapest "
                "crossing |", "|---|---|---|---|---|"]
        for ln in rd.get("lines", []):
            seen = {}
            for x in ln["crossings"]:
                seen.setdefault(x["line"], []).append(x)
            for k, xs in seen.items():
                x = xs[0]
                if "line_excess_km" in x:
                    v = [y["line_excess_km"] for y in xs
                         if y["line_excess_km"] is not None]
                    v = ("in the sea" if not v else f"+{min(v):.1f}"
                         if len(v) == 1 else f"+{min(v):.1f} to +{max(v):.1f}")
                else:
                    v = (f"in the opening {x['opening_lon'][0]:.2f}-"
                         f"{x['opening_lon'][1]:.2f} E"
                         if x["in_opening_at_40"] else "closed by the ground")
                out.append(f"| {ln['name']} | {k} | {len(xs)} | "
                           f"{x['lat']:.4f} N {x['lon']:.4f} E | {v} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
