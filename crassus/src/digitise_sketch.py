"""
The quick yellow sketch of 1 Nov 2026, read back from a screenshot
==================================================================

The sketch was drawn in Google Earth as a continuation of the eastern third of
line 2 and was lost when the program closed. Only a screenshot survives,
`holdout/sketch_screenshot_2026-11-01.jpeg`. It is read back here by fitting a
camera to lines of known geometry that are visible in the same screenshot:

- the eastern third of line 2, cyan;
- the illustrative Vibo-Scolacium sketch of August, magenta;
- the modern coastline on both seas.

The view is oblique, so the camera is a full projective camera on (E, N, z),
with z from the 50 m DEM. That takes out the displacement of high ground. The
red dots on the yellow line are its vertices and the blue dot is its last
vertex. Each is put back on the ground by intersecting its ray with the DEM.

The accuracy is measured by holding out one control line at a time: fit to the
other line and the coasts, and see how far the held-out line lands from where
the screenshot shows it.

The sketch was a quick illustration, not a trace. It is used for its position.

    python src/digitise_sketch.py
"""

import json
import os
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg

HOLDOUT = os.path.join(cfg.PROJECT_ROOT, "holdout")
SHOT = os.path.join(HOLDOUT, "sketch_screenshot_2026-11-01.jpeg")
OUT = os.path.join(HOLDOUT, "L0_yellow_sketch.geojson")
CHECK_PNG = os.path.join(cfg.RESULTS_DIR, "figures", "sketch_digitising_check.png")

# Four points read by eye from the screenshot, only to start the fit:
# (lon, lat) -> (x, y) in pixels.
START = (
    ((16.556066, 38.674501), (1915, 447)),   # line 2, Ionian end
    (None, (1222, 535)),                     # line 2, start of the eastern third
    ((16.294862, 38.578906), (765, 845)),    # magenta, southernmost vertex
    ((16.2384, 38.7395), (625, 237)),        # Lago dell'Angitola, centre
)
SPLIT = (16.3869, 38.6453)                   # as in add_line2: the eastern third
# The sketch's vertices, read by eye on 4x enlargements, west to east, and
# snapped below to the centre of the red dot. The last one is the blue dot.
# Detecting them automatically fails: the dug stretches of the traverses break
# into red fragments of the same size where other lines cross them.
VERTICES_PX = (
    (294, 276), (304, 281), (340, 281), (357.5, 312.5), (367.5, 317),
    (434, 349.5), (462.5, 357.5), (529, 368), (547.5, 384), (577, 386),
    (674, 446), (697, 450), (709.5, 446), (732, 451), (799, 459.5),
    (859, 472), (885, 482), (920, 479), (1022, 454), (1045.5, 449),
    (1067.5, 447.5), (1099.5, 424), (1140.5, 410), (1168, 404.5),
    (1230.5, 412), (1270, 410),
)
SNAP_PX = 5
STEP_M = 25.0


# ── Geometry ─────────────────────────────────────────────────────

def transformers():
    from pyproj import Transformer
    return (Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True),
            Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True))


def load_line(name):
    with open(os.path.join(HOLDOUT, name), encoding="utf-8") as fh:
        return [tuple(c[:2]) for c in
                json.load(fh)["features"][0]["geometry"]["coordinates"]]


def densify(en, step=STEP_M):
    en = np.asarray(en, float)
    out = [en[0]]
    for a, b in zip(en[:-1], en[1:]):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / step)))
        out.extend(a + (b - a) * (k / n) for k in range(1, n + 1))
    return np.array(out)


class Terrain:
    def __init__(self):
        t = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"))
        self.res = float(t["res"])
        self.e0, self.n0 = float(t["transform"][2]), float(t["transform"][5])
        self.z = np.nan_to_num(t["elev"], nan=0.0).astype(float)
        self.sea = t["sea"].astype(bool)

    def height(self, e, n):
        c = (np.atleast_1d(e) - self.e0) / self.res - 0.5
        r = (self.n0 - np.atleast_1d(n)) / self.res - 0.5
        z = ndimage.map_coordinates(self.z, [r, c], order=1, mode="nearest")
        return z if np.ndim(e) else float(z[0])

    def coast(self, box_lonlat, to_utm, every=3):
        land = ~self.sea
        edge = land & ndimage.binary_dilation(self.sea, np.ones((3, 3), bool))
        rr, cc = np.nonzero(edge)
        e = self.e0 + (cc + 0.5) * self.res
        n = self.n0 - (rr + 0.5) * self.res
        (e_lo, n_lo), (e_hi, n_hi) = (to_utm.transform(*box_lonlat[:2]),
                                      to_utm.transform(*box_lonlat[2:]))
        m = (e >= e_lo) & (e <= e_hi) & (n >= n_lo) & (n <= n_hi)
        return np.c_[e[m], n[m]][::every]


# ── The screenshot ───────────────────────────────────────────────

def masks(rgb):
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    cyan = (r < 90) & (g > 200) & (b > 200)
    magenta = (r > 190) & (g < 90) & (b > 190)
    sea = (b > 60) & (b > r + 25) & (b > g + 15)
    sea = ndimage.binary_opening(sea, np.ones((5, 5), bool))
    lab, n = ndimage.label(sea)
    sizes = ndimage.sum(sea, lab, range(1, n + 1))
    sea = np.isin(lab, 1 + np.flatnonzero(sizes > 20000))
    sea = ndimage.binary_closing(np.pad(sea, 20, mode="edge"),
                                 np.ones((31, 31), bool))[20:-20, 20:-20]
    sea = ndimage.binary_fill_holes(sea)
    edge = sea & ~ndimage.binary_erosion(sea, np.ones((3, 3), bool))
    edge[:4], edge[-4:], edge[:, :4], edge[:, -4:] = False, False, False, False
    red = (r > 200) & (g < 70) & (b < 70)
    return {"cyan": cyan, "magenta": magenta, "coast": edge, "red": red,
            "sea": sea}


def distance_maps(m):
    return {k: ndimage.distance_transform_edt(~m[k])
            for k in ("cyan", "magenta", "coast")}


def snap(rgb, red, px):
    """Centre of the dot near a pixel read by eye: red pixels, or for the last
    vertex blue ones, within SNAP_PX."""
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    blue = (b > 150) & (r < 80) & (g < 80)
    out = []
    for k, (x, y) in enumerate(px):
        m = blue if k == len(px) - 1 else red
        y0, y1 = int(y) - SNAP_PX, int(y) + SNAP_PX + 1
        x0, x1 = int(x) - SNAP_PX, int(x) + SNAP_PX + 1
        yy, xx = np.nonzero(m[y0:y1, x0:x1])
        out.append((x0 + xx.mean(), y0 + yy.mean()) if yy.size else (x, y))
    return out


# ── The camera ───────────────────────────────────────────────────

def project(p, enz):
    P = np.append(p, 1.0).reshape(3, 4)
    h = np.c_[enz, np.ones(len(enz))] @ P.T
    return h[:, :2] / h[:, 2:3]


def normalise(enz, ref):
    """Centre and scale ground coordinates so the camera is well conditioned."""
    return (enz - ref[0]) / ref[1]


def homography(src, dst):
    a = []
    for (x, y), (u, v) in zip(src, dst):
        a.append([-x, -y, -1, 0, 0, 0, u * x, u * y, u])
        a.append([0, 0, 0, -x, -y, -1, v * x, v * y, v])
    h = np.linalg.svd(np.asarray(a))[2][-1].reshape(3, 3)
    return h / h[2, 2]


def fit(p0, groups, dmaps, shape):
    hh, ww = shape

    def sample(dm, uv):
        u = np.clip(uv[:, 0], 0, ww - 1)
        v = np.clip(uv[:, 1], 0, hh - 1)
        d = ndimage.map_coordinates(dm, [v, u], order=1, mode="nearest")
        return d + np.abs(uv[:, 0] - u) + np.abs(uv[:, 1] - v)

    def resid(p):
        return np.concatenate([w * sample(dmaps[k], project(p, pts))
                               for k, pts, w in groups])

    r = least_squares(resid, p0, loss="soft_l1", f_scale=3.0, x_scale="jac",
                      max_nfev=4000)
    return r.x


def to_ground(p, uv, terrain, ref, iters=30):
    """Intersect the ray through pixel uv with the DEM."""
    P = np.append(p, 1.0).reshape(3, 4)
    out = []
    for u, v in uv:
        z = 0.0
        en = None
        for _ in range(iters):
            zn = (z - ref[0][2]) / ref[1]
            a = np.array([[P[0, 0] - u * P[2, 0], P[0, 1] - u * P[2, 1]],
                          [P[1, 0] - v * P[2, 0], P[1, 1] - v * P[2, 1]]])
            b = -np.array([P[0, 2] * zn + P[0, 3] - u * (P[2, 2] * zn + P[2, 3]),
                           P[1, 2] * zn + P[1, 3] - v * (P[2, 2] * zn + P[2, 3])])
            xy = np.linalg.solve(a, b)
            en_new = xy * ref[1] + ref[0][:2]
            z_new = float(terrain.height(en_new[0], en_new[1]))
            if en is not None and np.hypot(*(en_new - en)) < 1.0:
                en = en_new
                break
            en, z = en_new, 0.5 * z + 0.5 * z_new
        out.append(en)
    return np.array(out)


def main():
    to_utm, to_ll = transformers()
    terrain = Terrain()
    rgb = np.array(Image.open(SHOT).convert("RGB"))
    m = masks(rgb)
    dm = distance_maps(m)

    line2 = load_line("L0_line2.geojson")
    i = min(range(len(line2)),
            key=lambda k: (line2[k][0] - SPLIT[0]) ** 2
            + (line2[k][1] - SPLIT[1]) ** 2)
    east = np.array([to_utm.transform(*c) for c in line2[i:]])
    mag = np.array([to_utm.transform(*c)
                    for c in load_line("L0_vibo_scolacium.geojson")])
    coast = terrain.coast((15.95, 38.55, 16.75, 39.15), to_utm)

    def with_z(en):
        en = densify(en) if len(en) < 5000 else en
        return np.c_[en, terrain.height(en[:, 0], en[:, 1])]

    pts = {"cyan": with_z(east), "magenta": with_z(mag),
           "coast": np.c_[coast, np.zeros(len(coast))]}
    ref = (np.r_[pts["cyan"][:, :2].mean(0), 0.0], 10000.0)
    npts = {k: normalise(v, ref) for k, v in pts.items()}

    start_src = []
    for ll, _ in START:
        ll = ll or line2[i]
        e, n = to_utm.transform(*ll)
        start_src.append(normalise(np.array([e, n, 0.0]), ref)[:2])
    H = homography(start_src, [px for _, px in START])
    p0 = np.array([H[0, 0], H[0, 1], 0.0, H[0, 2],
                   H[1, 0], H[1, 1], 0.0, H[1, 2],
                   H[2, 0], H[2, 1], 0.0]) / H[2, 2]

    hh, ww = rgb.shape[:2]

    def in_frame(p, a, margin=10):
        uv = project(p, a)
        return a[(uv[:, 0] > margin) & (uv[:, 0] < ww - margin)
                 & (uv[:, 1] > margin) & (uv[:, 1] < hh - margin)]

    # Coarse to fine: homography first (z column held at zero), then the camera.
    weights = {"cyan": 1.0, "magenta": 1.0, "coast": 0.5}

    def groups(p, use):
        return [(k, in_frame(p, npts[k]), weights[k]) for k in use]

    p = p0
    for _ in range(3):
        p = fit(p, groups(p, ("cyan", "magenta", "coast")), dm, (hh, ww))

    report = {"control": {}, "holdout": {}}

    def residual_px(p, k):
        uv = project(p, in_frame(p, npts[k]))
        d = ndimage.map_coordinates(dm[k], [uv[:, 1], uv[:, 0]], order=1)
        return d

    def gsd(p, uv_at):
        """Metres per pixel near a pixel, from the camera, on the ground."""
        en = to_ground(p, [uv_at], terrain, ref)[0]
        z = float(terrain.height(*en))
        a = project(p, normalise(np.array([[en[0], en[1], z],
                                           [en[0] + 100, en[1], z],
                                           [en[0], en[1] + 100, z]]), ref))
        return 100.0 / np.hypot(*(a[1] - a[0])), 100.0 / np.hypot(*(a[2] - a[0]))

    for k in ("cyan", "magenta", "coast"):
        d = residual_px(p, k)
        report["control"][k] = {"median_px": float(np.median(d)),
                                "p90_px": float(np.percentile(d, 90))}

    # Hold out one control line at a time.
    held_out = {}
    for held in ("cyan", "magenta"):
        use = [k for k in ("cyan", "magenta", "coast") if k != held]
        q = p0
        for _ in range(3):
            q = fit(q, groups(q, use), dm, (hh, ww))
        held_out[held] = q
        d = residual_px(q, held)
        report["holdout"][held] = {"median_px": float(np.median(d)),
                                   "p90_px": float(np.percentile(d, 90))}

    # The sketch.
    vertices = snap(rgb, m["red"], VERTICES_PX)
    en = to_ground(p, vertices, terrain, ref)
    lonlat = [to_ll.transform(e, n) for e, n in en]

    # How far does the same pixel move under the two hold-out cameras?
    shift = []
    for q in held_out.values():
        en_q = to_ground(q, vertices, terrain, ref)
        shift.append(np.hypot(*(en_q - en).T))
    shift = np.max(shift, axis=0)
    mx, my = gsd(p, (800, 400))
    report["metres_per_px_at_sketch"] = {"x": float(mx), "y": float(my)}
    report["vertex_shift_between_cameras_m"] = {
        "median": float(np.median(shift)), "max": float(shift.max())}
    report["n_vertices"] = len(vertices)

    seg = np.hypot(*np.diff(en, axis=0).T)
    feat = {"type": "Feature",
            "properties": {
                "name": "yellow sketch, 1 Nov 2026",
                "source": "Google Earth, quick sketch by hand; lost; "
                          "read back from holdout/sketch_screenshot_2026-11-01"
                          ".jpeg by src/digitise_sketch.py",
                "note": "Approximate. Use for position only.",
                "length_km": round(float(seg.sum()) / 1000, 2),
                "vertices": len(vertices),
                "accuracy": report},
            "geometry": {"type": "LineString",
                         "coordinates": [[round(a, 6), round(b, 6)]
                                         for a, b in lonlat]}}
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"type": "FeatureCollection", "features": [feat]}, fh,
                  indent=1)

    # Check image: everything known, projected back onto the screenshot.
    img = Image.fromarray(rgb).convert("RGB")
    dr = ImageDraw.Draw(img)
    for k, col in (("cyan", (0, 0, 0)), ("magenta", (0, 0, 0)),
                   ("coast", (255, 255, 255))):
        uv = project(p, npts[k])
        for u, v in uv[::4]:
            dr.point((u, v), fill=col)
    try:
        import re
        kml = open(os.path.join(cfg.RESULTS_DIR, "google_earth",
                                "seeking_ensemble.kml"), encoding="utf-8").read()
        for blk in re.findall(r"<name>S\d\d .*?<coordinates>(.*?)</coordinates>",
                              kml, flags=re.S):
            ll = np.array([[float(x) for x in c.split(",")[:2]]
                           for c in blk.split()])
            e, n = to_utm.transform(ll[:, 0], ll[:, 1])
            e, n = np.asarray(e), np.asarray(n)
            enz = np.c_[e, n, terrain.height(e, n)]
            uv = project(p, normalise(enz, ref))
            dr.line([tuple(x) for x in uv], fill=(255, 255, 255), width=1)
    except OSError:
        pass
    for x, y in vertices:
        dr.ellipse((x - 6, y - 6, x + 6, y + 6), outline=(0, 0, 255), width=2)
    os.makedirs(os.path.dirname(CHECK_PNG), exist_ok=True)
    img.save(CHECK_PNG)

    print(json.dumps(report, indent=1))
    print(f"sketch: {len(vertices)} vertices, {seg.sum() / 1000:.2f} km")
    print("wrote", OUT)
    print("wrote", CHECK_PNG)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
