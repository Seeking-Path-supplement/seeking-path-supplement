import numpy as np, rasterio, urllib.request, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from pyproj import Transformer
t=Transformer.from_crs(4258,25833,always_xy=True)
P=[("Svolen, Svolvær (Vågan)",68.2482,14.6187,1600),("Svolnos, Eidfjord",60.4726,7.2822,1800),("Svolefjella, Vennesla",58.3496,7.7441,700),("Svolefjellet, Sirdal",58.7853,6.8365,1200),
("Svolefjellet, Voss",60.8303,6.5025,1500),("Svolekvævknuten, Sirdal",58.9168,6.9310,1200),("Svoleberget, Lærdal",61.0270,8.0575,1500),("Svoleberg, Luster",61.2754,7.2887,1200),
("Svolheia, Lindesnes",58.1121,7.4342,900),("Svolbergfjellet, Froland",58.6882,8.1378,1200),("Svolsetfjellet, Sogndal",61.2680,6.8475,1500),("Svoloberget, Øystre Slidre",61.2816,8.9475,1200),
("Svoluberget, Tinn",59.9038,8.9215,1200),("Svuluhøgda, Stor-Elvdal",61.739,10.425,1500),("Svolesteinen, Iveland",58.4379,7.9843,400),("Svoldal, Kvinnherad",60.0735,6.0597,2000)]
def get(x,y,h,k):
    f=f"nodem/{k}.tif"
    if not os.path.exists(f):
        u=f"https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833?service=WCS&version=1.0.0&request=GetCoverage&coverage=nhm_dtm_topo_25833&crs=EPSG:25833&bbox={x-h:.0f},{y-h:.0f},{x+h:.0f},{y+h:.0f}&width=240&height=240&format=GeoTIFF"
        open(f,"wb").write(urllib.request.urlopen(u,timeout=90).read())
    with rasterio.open(f) as d: a=d.read(1).astype(float)
    a[(a<-50)|(a>3000)|~np.isfinite(a)]=0
    return a
fig=plt.figure(figsize=(18,15.5)); ls=LightSource(300,35)
for i,(n,la,lo,h) in enumerate(P):
    x,y=t.transform(lo,la); z=get(x,y,h,i); ax=fig.add_subplot(4,4,i+1,projection="3d")
    m=z.shape[0]; g=np.linspace(-h,h,m); X,Y=np.meshgrid(g,g[::-1]); s=2
    # look from the lowest edge toward the named point, as someone coming from below
    e={"S":z[-25:,:].mean(),"N":z[:25,:].mean(),"W":z[:,:25].mean(),"E":z[:,-25:].mean()}; side=min(e,key=e.get); az={"S":-90,"N":90,"W":180,"E":0}[side]
    sh=ls.shade(z,plt.cm.Greys_r,vert_exag=1.5,blend_mode="overlay",dx=2*h/m,dy=2*h/m,vmin=z.min()-400,vmax=z.max()+200)
    ax.plot_surface(X[::s,::s],Y[::s,::s],z[::s,::s],facecolors=sh[::s,::s],linewidth=0,antialiased=False,shade=False,rcount=200,ccount=200)
    r=m//2; ax.plot([0],[0],[z[r,r]+ (z.max()-z.min())*.04],"v",color="red",ms=7,zorder=9)
    ax.set_box_aspect((1,1,min(1.0,max(.12,(z.max()-z.min())/(2*h))))); ax.view_init(22,az); ax.set_axis_off(); ax.set_title(f"{n}\n{z.min():.0f}–{z.max():.0f} m, {2*h/1000:.1f} km, sett fra {side}",fontsize=10)
fig.subplots_adjust(0,0,1,.97,0,.05); fig.savefig("svol_norge.png",dpi=62)
