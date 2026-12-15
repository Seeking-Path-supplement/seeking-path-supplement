"""
View of Moenchgut from a ship, in true perspective from the 5 m terrain model.

Cylindrical projection: azimuth across, elevation angle up, the same scale on
both axes unless `exag` says otherwise. Eye 4 m above the sea, as in the
concealment test. Earth curvature with refraction. Bare ground, today's coast.
"""
import numpy as np
from scipy import ndimage as nd
from mg_mosaic import mosaic, E0, N1, RES

REARTH = 6371000 * 7 / 6
Z = mosaic(); Z = np.nan_to_num(Z, nan=0.0)
WATER = nd.binary_opening(Z <= 0.25, iterations=3)
Z = np.where(WATER, 0.0, np.maximum(Z, 0.0))

def shade(az=150, alt=38, smooth=1.2):
    """Lambert shading; light from the south-south-east, as on a forenoon."""
    g = nd.gaussian_filter(Z, smooth); dy, dx = np.gradient(g, RES); dy = -dy
    a, h = np.radians(az), np.radians(alt)
    l = (np.sin(a) * np.cos(h), np.cos(a) * np.cos(h), np.sin(h))
    n = np.sqrt(1 + dx ** 2 + dy ** 2)
    return np.clip((-dx * l[0] - dy * l[1] + l[2]) / n, 0, 1)

def view(e, n, az0, az1, width=2400, eye=4.0, up=3.0, down=0.5, dmax=14000, sh=None):
    """Returns shade, distance and height images (NaN = sky or open sea)."""
    sh = shade() if sh is None else sh
    ppd = width / (az1 - az0); H = int((up + down) * ppd)
    az = np.radians(az0 + (np.arange(width) + .5) / ppd)
    S = np.full((H, width), np.nan); D = S.copy(); HT = S.copy()
    top = np.full(width, -90.0); d = 60.0; rows = np.arange(H)[:, None]
    ang = up - (rows + .5) / ppd                       # elevation angle of each row
    while d < dmax:
        x, y = e + np.sin(az) * d, n + np.cos(az) * d
        c, r = (x - E0) / RES - .5, (N1 - y) / RES - .5
        ok = (c > 1) & (r > 1) & (c < Z.shape[1] - 2) & (r < Z.shape[0] - 2)
        z = np.where(ok, nd.map_coordinates(Z, [r, c], order=1, mode="nearest"), 0.0)
        a = np.degrees(np.arctan((z - eye - d * d / (2 * REARTH)) / d))
        new = a > top
        if new.any():
            s = nd.map_coordinates(sh, [r, c], order=1, mode="nearest")
            w = WATER[np.clip(r.round().astype(int), 0, Z.shape[0] - 1), np.clip(c.round().astype(int), 0, Z.shape[1] - 1)] | ~ok
            m = new[None, :] & (ang <= a[None, :]) & (ang > top[None, :])
            S = np.where(m, np.where(w, -1.0, s)[None, :], S); D = np.where(m, d, D); HT = np.where(m, z[None, :], HT)
            top = np.where(new, a, top)
        d += max(2.5, d * 0.0012)
    return S, D, HT, ppd

def tone(S, D, HT, sky=1.0, sea=0.86, haze=16000):
    """Grey image: land from shading, lighter with distance, outline where one ridge hides another."""
    land = 0.30 + 0.50 * np.nan_to_num(S, nan=0)
    k = 1 - np.exp(-np.nan_to_num(D, nan=0) / haze)
    img = land * (1 - k) + 0.93 * k
    img = np.where(S == -1.0, sea, img); sky_m = np.isnan(S)
    img = np.where(sky_m, sky, img)
    dd = np.where(sky_m, 1e5, D); up = np.roll(dd, 1, 0); up[0] = dd[0]
    edge = (S != -1.0) & ~sky_m & (up > dd * 1.06 + 40) & (np.nan_to_num(HT, nan=0) > 7)   # hills only, not the flat land
    return np.where(edge, 0.12, img)
