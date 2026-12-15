"""
Elevation acquisition from TINITALY/1.1 via OGC WCS 2.0.1.
==========================================================

Two products are built:

  dem_regional_50m.tif   whole Calabrian toe, 50 m
  dem_isthmus_10m.tif    Catanzaro isthmus, 10 m native

Both in EPSG:32632, the delivery CRS, so no resampling happens before terrain
derivatives are computed.

The server honours the WCS scaling extension only with grid axis labels, i.e.
``scalesize=i(w),j(h)`` and not ``scalesize=E(w),N(h)``; ``scaleFactor`` is
silently clamped to roughly 1000 px and cannot be used for exact resolution
control. Requests are therefore chunked and each chunk asks for an exact output
size, which pins the resolution and the grid alignment.

Sea is nodata (-9999) in TINITALY. That is used directly as the modern
coastline; see ``coast.py``.

Data: TINITALY/1.1, INGV, CC BY 4.0, doi:10.13127/tinitaly/1.1
"""

import os
import sys
import time

import numpy as np
import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

NODATA = -9999.0


def _chunk_bounds(aoi, chunk_m, res):
    """Split an AOI into chunks whose sides are whole multiples of ``res``."""
    e0, n0, e1, n1 = aoi
    step = int(round(chunk_m / res)) * res
    es = np.arange(e0, e1, step)
    ns = np.arange(n0, n1, step)
    out = []
    for e in es:
        for n in ns:
            out.append((float(e), float(n), float(min(e + step, e1)),
                        float(min(n + step, n1))))
    return out


# GeoServer raises this when the requested window intersects no coverage at
# all, which for this AOI means the chunk is entirely open sea.
_NO_COVERAGE = (
    "Unable to read a coverage for the current request",
    "NoApplicableCode",
)


def _fetch_chunk(bounds, res, dest):
    """Retrieve one chunk as GeoTIFF, cached on disk.

    Returns the path, or ``None`` if the server reports no coverage in the
    window. That happens only over open sea, where the correct value is nodata
    everywhere; the count of such chunks is logged rather than passed over.
    """
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    if os.path.exists(dest + ".nocoverage"):
        return None

    e0, n0, e1, n1 = bounds
    width = int(round((e1 - e0) / res))
    height = int(round((n1 - n0) / res))
    params = {
        "service": "WCS",
        "version": "2.0.1",
        "request": "GetCoverage",
        "coverageId": cfg.TINITALY_COVERAGE,
        "format": "image/tiff",
        "subset": [f"E({e0:.0f},{e1:.0f})", f"N({n0:.0f},{n1:.0f})"],
        "scalesize": f"i({width}),j({height})",
    }

    last = None
    for attempt in range(cfg.WCS_RETRIES):
        try:
            r = requests.get(cfg.TINITALY_WCS, params=params,
                             timeout=cfg.WCS_TIMEOUT_S)
            ctype = r.headers.get("Content-Type", "")
            if r.status_code == 200 and "tiff" in ctype:
                tmp = dest + ".part"
                with open(tmp, "wb") as fh:
                    fh.write(r.content)
                os.replace(tmp, dest)
                return dest
            body = r.text[:600]
            if all(marker in body for marker in _NO_COVERAGE):
                open(dest + ".nocoverage", "w").write(body)
                return None
            last = f"HTTP {r.status_code} {ctype} {body[:200]}"
        except requests.RequestException as exc:
            last = repr(exc)
        time.sleep(2 ** attempt)

    raise RuntimeError(f"WCS chunk {bounds} failed after "
                       f"{cfg.WCS_RETRIES} attempts: {last}")


def build_product(aoi, res, out_name, chunk_m, label):
    """Fetch every chunk of ``aoi`` at ``res`` and mosaic to one GeoTIFF."""
    import rasterio
    from rasterio.transform import from_origin

    out_path = os.path.join(cfg.DATA_DIR, out_name)
    if os.path.exists(out_path):
        print(f"[{label}] {out_name} exists, skipping")
        return out_path

    e0, n0, e1, n1 = aoi
    width = int(round((e1 - e0) / res))
    height = int(round((n1 - n0) / res))
    print(f"[{label}] {width} x {height} at {res:g} m "
          f"({width * height / 1e6:.1f} Mcell)")

    mosaic = np.full((height, width), NODATA, dtype=np.float32)
    chunks = _chunk_bounds(aoi, chunk_m, res)
    cache = os.path.join(cfg.RAW_DIR, label)
    os.makedirs(cache, exist_ok=True)

    n_open_sea = 0
    for i, cb in enumerate(chunks, 1):
        ce0, cn0, ce1, cn1 = cb
        dest = os.path.join(cache, f"{ce0:.0f}_{cn0:.0f}_{res:g}.tif")
        got = _fetch_chunk(cb, res, dest)
        if got is None:
            n_open_sea += 1
            print(f"[{label}] {i}/{len(chunks)} "
                  f"E{ce0:.0f} N{cn0:.0f} -> no coverage, open sea, nodata")
            continue
        with rasterio.open(dest) as src:
            block = src.read(1)
        # Place block. Row 0 of the mosaic is the northern edge.
        col = int(round((ce0 - e0) / res))
        row = int(round((n1 - cn1) / res))
        bh, bw = block.shape
        mosaic[row:row + bh, col:col + bw] = block
        print(f"[{label}] {i}/{len(chunks)} "
              f"E{ce0:.0f} N{cn0:.0f} -> [{row}:{row + bh}, {col}:{col + bw}]")

    transform = from_origin(e0, n1, res, res)
    profile = {
        "driver": "GTiff", "height": height, "width": width, "count": 1,
        "dtype": "float32", "crs": cfg.CRS, "transform": transform,
        "nodata": NODATA, "compress": "deflate", "predictor": 3,
        "tiled": True, "blockxsize": 512, "blockysize": 512,
    }
    with rasterio.open(out_path, "w", **profile) as dst:
        dst.write(mosaic, 1)

    valid = mosaic != NODATA
    print(f"[{label}] wrote {out_path}")
    print(f"[{label}] {len(chunks)} chunks, {n_open_sea} with no coverage "
          f"(open sea, filled with nodata)")
    print(f"[{label}] land {valid.mean() * 100:.1f}%  "
          f"elev {mosaic[valid].min():.0f}-{mosaic[valid].max():.0f} m")
    return out_path


def main():
    assert_sealed("DEM acquisition")
    print(cfg.TINITALY_CITATION)
    print(f"Licence: {cfg.TINITALY_LICENCE}\n")

    build_product(cfg.AOI_REGIONAL, cfg.RES_REGIONAL,
                  "dem_regional_50m.tif", chunk_m=40_000, label="regional")
    build_product(cfg.AOI_ISTHMUS, cfg.RES_FINE,
                  "dem_isthmus_10m.tif", chunk_m=cfg.WCS_CHUNK_M,
                  label="isthmus")


if __name__ == "__main__":
    main()
