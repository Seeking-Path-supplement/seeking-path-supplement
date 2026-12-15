import numpy as np, rasterio, os, urllib.request
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from pyproj import Transformer
src=open("svolsheet.py",encoding="utf-8").read(); t=Transformer.from_crs(4258,25833,always_xy=True); exec(src[src.index("def get"):src.index("fig=plt")])
import json
P=[]
for c in json.load(open("clusters.json",encoding="utf-8")):
    for r in c:
        if (r[0],r[2]) in {("Svullen","Sarpsborg"),("Svullhaugen","Salangen"),("Svullen","Gol"),("Svullberget","Hemsedal"),("Svollbakke","Tinn"),("Svollandsneset","Vindafjord")}: P.append((f"{r[0]}, {r[2]}",r[3],r[4],{"Svullen":350,"Svullhaugen":500,"Svullberget":700}.get(r[0],500)))
fig,ax=plt.subplots(2,3,figsize=(15,10.5)); ls=LightSource(315,35)
for i,(n,la,lo,h) in enumerate(P[:6]):
    x,y=t.transform(lo,la); z=get(x,y,h,f"u{i}"); a=ax.ravel()[i]; res=2*h/z.shape[0]; im=ls.hillshade(z,vert_exag=1.8,dx=res,dy=res); rgb=np.dstack([im]*3); rgb[z<=.3]=(.72,.82,.9); a.imshow(rgb,extent=(-h,h,-h,h)); g=np.linspace(-h,h,z.shape[0]); a.contour(g,g[::-1],z,levels=np.arange(0,1500,5),colors="#8a4b12",linewidths=.45,alpha=.75); a.plot(0,0,"v",color="red",ms=9); a.set_title(f"{n} ({2*h} m, 5 m koter)"); a.set_xticks([]); a.set_yticks([])
fig.tight_layout(); fig.savefig("svull_norge.png",dpi=62)
