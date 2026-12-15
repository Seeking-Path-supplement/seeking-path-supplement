import numpy as np, rasterio, re
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
src=open("svolsheet.py",encoding="utf-8").read(); i=src.index("P=["); j=src.index("def get"); exec(src[i:j])
fig,ax=plt.subplots(3,5,figsize=(20,13)); ls=LightSource(315,38); k=0
for n,(nm,la,lo,h) in enumerate(P[:15]):
    with rasterio.open(f"nodem/{n}.tif") as d: z=d.read(1).astype(float)
    z[(z<-50)|(z>3000)|~np.isfinite(z)]=0
    a=ax.ravel()[k]; k+=1; res=2*h/z.shape[0]; im=ls.hillshade(z,vert_exag=1.3,dx=res,dy=res); rgb=np.dstack([im]*3); rgb[z<=.3]=(.72,.82,.9)
    a.imshow(rgb,extent=(-h,h,-h,h)); g=np.linspace(-h,h,z.shape[0]); st=20 if z.max()-z.min()>250 else 10
    a.contour(g,g[::-1],z,levels=np.arange(0,2000,st),colors="#8a4b12",linewidths=.45,alpha=.75); a.plot(0,0,"v",color="red",ms=9)
    a.set_title(f"{nm}  ({2*h/1000:.1f} km, {st} m koter)",fontsize=11); a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); fig.savefig("svol_norge2.png",dpi=62)
