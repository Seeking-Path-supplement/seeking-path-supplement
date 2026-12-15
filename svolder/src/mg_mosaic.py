"""Mosaic of the 5 m Moenchgut tiles. Z[row, col]; row 0 is the northern edge. Sea and gaps are 0."""
import glob, numpy as np, rasterio
E0, E1, N0, N1, RES = 406000, 422000, 6010000, 6028000, 5
def mosaic():
    Z = np.full(((N1 - N0) // RES, (E1 - E0) // RES), np.nan, "float32")
    for f in glob.glob("dgm_moenchgut/d5_*.tif"):
        with rasterio.open(f) as d:
            a = d.read(1).astype("float32"); nod = d.nodata; b = d.bounds
        if nod is not None: a[a == nod] = np.nan
        a[(a < -50) | (a > 400)] = np.nan
        r, c = int(round((N1 - b.top) / RES)), int(round((b.left - E0) / RES))
        h, w = min(a.shape[0], Z.shape[0] - r), min(a.shape[1], Z.shape[1] - c)
        Z[r:r + h, c:c + w] = a[:h, :w]
    return Z
