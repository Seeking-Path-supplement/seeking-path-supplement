import numpy as np, rasterio, os, urllib.request
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from pyproj import Transformer
t=Transformer.from_crs(4258,25833,always_xy=True)
def get(x,y,h,k,n=700):
    f=f"nodem/{k}.tif"
    if not os.path.exists(f):
        u=f"https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833?service=WCS&version=1.0.0&request=GetCoverage&coverage=nhm_dtm_topo_25833&crs=EPSG:25833&bbox={x-h:.0f},{y-h:.0f},{x+h:.0f},{y+h:.0f}&width={n}&height={n}&format=GeoTIFF"
        open(f,"wb").write(urllib.request.urlopen(u,timeout=120).read())
    with rasterio.open(f) as d: a=d.read(1).astype(float)
    a[(a<-50)|(a>3000)|~np.isfinite(a)]=0
    return a
def draw(a,z,h,title,st):
    ls=LightSource(315,35); res=2*h/z.shape[0]; im=ls.hillshade(z,vert_exag=1.8,dx=res,dy=res); rgb=np.dstack([im]*3); rgb[z<=.3]=(.72,.82,.9); low=(z>.3)&(z<8); rgb[low]=rgb[low]*np.array([.95,.90,.74])
    a.imshow(rgb,extent=(-h,h,-h,h)); g=np.linspace(-h,h,z.shape[0]); a.contour(g,g[::-1],z,levels=np.arange(10,900,st),colors="#8a4b12",linewidths=.5,alpha=.8); a.set_title(title,fontsize=13); a.set_xticks([]); a.set_yticks([])
fig,ax=plt.subplots(1,3,figsize=(24,8.6))
x,y=t.transform(14.566,68.2355); z=get(x,y,1100,"svolvaer_by"); draw(ax[0],z,1100,"Svolvær, 2,2 km: knausene i været (gult = under 8 m)",5)
src=open("inlet.py",encoding="utf-8").read()
import glob
tg=Transformer.from_crs(4326,25833,always_xy=True); p=open("panels.py",encoding="utf-8").read(); i=p.index("files={}"); j=p.index("fig,ax="); exec(p[i:j])
X,Y=tg.transform(13.685,54.292); z2=crop(X,Y,3300); draw(ax[1],z2,3300,"Mönchgut, 6,6 km: Zickersche Berge og Klein Zicker (gult = under 8 m)",5)
x,y=t.transform(7.2822,60.4726); z=get(x,y,1800,"svolnos_by"); draw(ax[2],z,1800,"Svolnos, 3,6 km",20)
fig.tight_layout(); fig.savefig("svolvaer_monchgut.png",dpi=58)
