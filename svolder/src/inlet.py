import numpy as np, rasterio, glob
from scipy import ndimage as nd
from pyproj import Transformer
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
ti=Transformer.from_crs(4326,25833,always_xy=True)
x,y=ti.transform(13.685,54.290); h=4000
src=open("panels.py",encoding="utf-8").read(); i=src.index("files={}"); j=src.index("fig,ax="); exec(src[i:j])
z=crop(x,y,h); n=z.shape[0]
sea=z<=0.25; lab,k=nd.label(sea)
# Zicker See: water at 54.288 N 13.693 E
def ix(lo,la): a,b=ti.transform(lo,la); return int((y+h-b)/10),int((a-(x-h))/10)
for nme,lo,la in (("Zicker See",13.690,54.2885),("Bodden",13.64,54.27),("Hagensche Wiek",13.63,54.33),("Østersjøen",13.735,54.30)):
    r,c=ix(lo,la); print(nme,"z",z[r,c],"label",lab[r,c],"area km2",(lab==lab[r,c]).sum()*1e-4)
# width of the passage: erode water until Zicker See separates from the Bodden
d=nd.distance_transform_edt(sea)*10; r,c=ix(13.690,54.2885); rb,cb=ix(13.64,54.27)
for w in range(0,400,10):
    l,_=nd.label(d>w)
    if l[r,c]==0 or l[r,c]!=l[rb,cb]: print("inlet half-width below",w,"m, so width about",2*w,"m"); break
# narrowest land between Zicker See and the Baltic, with its greatest height
ls=LightSource(315,35); im=ls.hillshade(z,vert_exag=2.5,dx=10,dy=10); rgb=np.dstack([im]*3); rgb[sea]=(.72,.82,.90); low=(~sea)&(z<1.5); rgb[low]=rgb[low]*np.array([.86,.80,.60])
fig,a=plt.subplots(figsize=(11,11)); a.imshow(rgb,extent=(0,8,0,8)); g=np.linspace(.005,7.995,n); a.contour(g,g[::-1],z,levels=np.arange(5,70,5),colors="#8a4b12",linewidths=.4,alpha=.6)
for nme,lo,la in (("Zickersche Berge",13.655,54.303),("Klein Zicker",13.685,54.2815),("Zicker See",13.694,54.291),("Thiessow",13.712,54.275),("Hagensche Wiek",13.64,54.323),("Greifswalder Bodden",13.645,54.272),("Østersjøen",13.735,54.292)):
    X,Y=ti.transform(lo,la); a.text((X-(x-h))/1000,(Y-(y-h))/1000,nme,fontsize=12,ha="center",color="#111",weight="bold")
a.set_title("Mönchgut sør: gult = land under 1,5 m (DGM5, LAiV M-V)"); a.set_xticks([]); a.set_yticks([]); fig.tight_layout(); fig.savefig("svolder_monchgut.png",dpi=75)
