"""Figure 6 of the article: Svǫlðr, its mouth and the battle area on present coastline and bathymetry. 119 mm wide, 600 dpi."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
MM = 1 / 25.4
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})
import rasterio
from matplotlib.patches import Ellipse
d=rasterio.open("sources/emodnet_bodden.tif"); a=d.read(1).astype(float); T=d.transform
H,W=a.shape; lon=T.c+T.a*(np.arange(W)+.5); lat=T.f+T.e*(np.arange(H)+.5)
w=117.0; h=w*(54.40-54.115)*1.7/(14.01-13.545)
fig=plt.figure(figsize=(119*MM,(h+2)*MM)); q=fig.add_axes([1/119,1/(h+2),w/119,h/(h+2)])
q.imshow(np.where(a>0.3,np.nan,a),extent=(lon[0],lon[-1],lat[-1],lat[0]),cmap="Blues_r",vmin=-16,vmax=1,aspect=1.7,alpha=.62)
q.contourf(lon,lat,np.where(a>0.3,1.,np.nan),colors=["#e0dac4"])
q.contour(lon,lat,a,levels=[-5,-2],colors=["#5a7fa0","#7a6a3a"],linewidths=[.4,.5],linestyles="solid")
B=dict(boxstyle="round,pad=.25",fc="white",ec="none"); C=("#7a1f12","#8a5200","#1f3f7a")
def lead(p0,p1,c): q.plot([p0[0],p1[0]],[p0[1],p1[1]],color=c,lw=0.9,zorder=4)
q.add_patch(Ellipse((13.672,54.2915),.105,.046,angle=12,fill=False,ec=C[0],lw=2)); lead((13.645,54.312),(13.625,54.340),C[0])
q.text(13.563,54.345,"1  Svǫlðr",color=C[0],fontsize=9,weight="bold",bbox=B,va="center",zorder=6)
q.add_patch(Ellipse((13.742,54.236),.062,.062,fill=False,ec=C[1],lw=2,ls=(0,(1,.8)))); lead((13.716,54.222),(13.655,54.187),C[1])
q.text(13.563,54.183,"2  Svǫlðrar mynni",color=C[1],fontsize=9,weight="bold",bbox=B,va="center",zorder=6)
q.add_patch(Ellipse((13.825,54.236),.105,.075,angle=-8,fill=False,ec=C[2],lw=2,ls=(0,(5,3)))); lead((13.835,54.200),(13.86,54.178),C[2])
q.text(13.835,54.174,"3  Battle area",color=C[2],fontsize=9,weight="bold",bbox=B,va="center",ha="left",zorder=6)
def arr(p0,p1,s,tx,ls="-"):
    q.annotate("",p1,p0,arrowprops=dict(arrowstyle="-|>",color="black",lw=1.5,mutation_scale=13,ls=ls,shrinkA=0,shrinkB=0),zorder=5)
    q.text(*tx,s,bbox=B,va="center",zorder=6)
arr((13.565,54.245),(13.645,54.268),"the Danes,\ninner lead",(13.556,54.231))
arr((13.80,54.375),(13.79,54.315),"the Swedes and Eiríkr,\nfrom the north",(13.765,54.387))
arr((14.0,54.262),(13.885,54.248),"Olaf (Oddr):\nfrom the east, at sea",(13.895,54.283))
arr((13.772,54.172),(13.748,54.216),"Olaf (Snorri):\nthrough the island sounds",(13.655,54.138),ls="--")
import matplotlib.patheffects as pe
halo=[pe.withStroke(linewidth=1.8,foreground="white")]
for n,la,lo,ha,dx,dy in (("Zicker See",54.2905,13.692,"left",.005,.001),("anchorage",54.2775,13.677,"right",-.005,0),("Thiessow",54.268,13.722,"left",.005,0),("Ruden",54.203,13.772,"left",.006,0),("Greifswalder Oie",54.247,13.93,"left",-.012,-.0265),("Göhren",54.345,13.74,"left",.005,.0005),("Klein Zicker",54.2838,13.6902,"left",.005,-.001)):
    if n!="Greifswalder Oie": q.plot(lo,la,"o",color="black",ms=3,zorder=6)
    q.text(lo+dx,la+dy,n,ha=ha,va="center",path_effects=halo,zorder=6)
q.set_xlim(13.545,14.01); q.set_ylim(54.115,54.40); q.set_xticks([]); q.set_yticks([])
k=1/(111.32*np.cos(np.radians(54.25))); q.plot([13.56,13.56+5*k],[54.123]*2,"k",lw=1.6); q.text(13.56+2.5*k,54.1255,"5 km",ha="center",va="bottom")
fig.savefig("results/three_levels_en.png",dpi=600,facecolor="white")
