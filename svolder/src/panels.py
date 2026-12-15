import numpy as np, rasterio, glob
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from pyproj import Transformer
ti=Transformer.from_crs(4326,25833,always_xy=True)
P=[("Zickersche Berge",13.655,54.297),("Granitz (skog)",13.645,54.393),("Jasmund ved Sassnitz (skog)",13.655,54.540),("Ralswiek, Jasmunder Bodden",13.455,54.473),("Dornbusch, Hiddensee",13.118,54.597),("Göhren / Nordperd",13.742,54.343)]
files={}
for f in glob.glob("dgm/d_*.tif"):
    with rasterio.open(f) as ds: files[f]=ds.bounds
def crop(x,y,h=2000):
    n=int(2*h/10); z=np.zeros((n,n),np.float32)
    for f,b in files.items():
        if b.right<x-h or b.left>x+h or b.top<y-h or b.bottom>y+h: continue
        with rasterio.open(f) as ds:
            a=ds.read(1); t=ds.transform
        rr=((y+h)-(t.f-(np.arange(a.shape[0])+.5)*10))/10; cc=((t.c+(np.arange(a.shape[1])+.5)*10)-(x-h))/10
        ri=np.floor(rr).astype(int); ci=np.floor(cc).astype(int); kr=(ri>=0)&(ri<n); kc=(ci>=0)&(ci<n)
        z[np.ix_(ri[kr],ci[kc])]=a[np.ix_(kr,kc)]
    z[(z<-50)|(z>400)]=0
    return z
fig,ax=plt.subplots(2,3,figsize=(15,10.6)); ls=LightSource(315,35)
for a,(n,lo,la) in zip(ax.ravel(),P):
    x,y=ti.transform(lo,la); z=crop(x,y); im=ls.hillshade(z,vert_exag=2.5,dx=10,dy=10)
    rgb=np.dstack([im]*3); sea=z<=0.3; rgb[sea]=(.72,.82,.90); a.imshow(rgb,extent=(0,4,0,4),interpolation="bilinear")
    g=np.linspace(0.005,3.995,z.shape[0]); a.contour(g,g[::-1],z,levels=np.arange(5,180,5),colors="#8a4b12",linewidths=.35,alpha=.6)
    a.set_title(f"{n}   høyeste {z.max():.0f} m",fontsize=12); a.set_xticks([0,1,2,3,4]); a.set_yticks([]); a.set_xlabel("km",fontsize=9)
fig.suptitle("Bakken uten vegetasjon (DGM5, LAiV M-V), samme målestokk, 5 m koter, 2,5 ganger overhøyet skyggelegging",fontsize=12); fig.tight_layout(rect=(0,0,1,.97)); fig.savefig("svolder_relieff.png",dpi=80)
