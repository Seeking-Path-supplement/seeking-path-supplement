# DGM5 (bare earth, 5 m) from the MV open WCS, in 20 km blocks along the coast; delivered at 10 m
import os, sys, urllib.request, rasterio, numpy as np
os.makedirs("dgm",exist_ok=True)
E0,E1,N0,N1=300000,446000,5972000,6068000   # EPSG:25833, Rostock to Usedom/Oder, whole Ruegen
S=20000
base="https://www.geodaten-mv.de/dienste/dgm_wcs?service=WCS&version=2.0.1&request=GetCoverage&coverageId=mv_dgm5&format=image/tiff&subset=x({},{})&subset=y({},{})&scalesize=x({}),y({})"
tot=0
for e in range(E0,E1,S):
    for n in range(N0,N1,S):
        f=f"dgm/d_{e}_{n}.tif"
        if os.path.exists(f): continue
        e2,n2=min(e+S,E1),min(n+S,N1)
        u=base.format(e,e2,n,n2,(e2-e)//10,(n2-n)//10)
        try:
            d=urllib.request.urlopen(u,timeout=180).read()
        except Exception as ex: print(e,n,"ERR",str(ex)[:100]); continue
        if d[:2] not in (b"II",b"MM"): print(e,n,"not tiff",d[:200]); continue
        open(f,"wb").write(d); tot+=len(d)
        print(e,n,len(d),flush=True)
print("bytes",tot)
