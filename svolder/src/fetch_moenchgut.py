"""DGM5 (bare earth, 5 m) for Moenchgut from the open WCS of Mecklenburg-Vorpommern, for the view from the sea."""
import os, urllib.request
E0, E1, N0, N1, S = 406000, 422000, 6010000, 6028000, 4000   # EPSG:25833
BASE = ("https://www.geodaten-mv.de/dienste/dgm_wcs?service=WCS&version=2.0.1&request=GetCoverage"
        "&coverageId=mv_dgm5&format=image/tiff&subset=x({},{})&subset=y({},{})")
os.makedirs("dgm_moenchgut", exist_ok=True)
for e in range(E0, E1, S):
    for n in range(N0, N1, S):
        f = f"dgm_moenchgut/d5_{e}_{n}.tif"
        if os.path.exists(f): continue
        try:
            b = urllib.request.urlopen(BASE.format(e, e + S, n, min(n + S, N1)), timeout=180).read()
        except Exception as x:
            print(e, n, "failed", repr(x)[:120]); continue
        ok = b[:4] in (b"II*\0", b"MM\0*")
        print(e, n, len(b), "tiff" if ok else b[:200])
        if ok: open(f, "wb").write(b)
