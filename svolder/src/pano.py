import numpy as np, rasterio, os, urllib.request, glob
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pyproj import Transformer
tn=Transformer.from_crs(4258,25833,always_xy=True); tg=Transformer.from_crs(4326,25833,always_xy=True)
def no_dem(x0,y0,x1,y1,res,k):
    f=f"nodem/pan_{k}.tif"
    if not os.path.exists(f):
        u=f"https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833?service=WCS&version=1.0.0&request=GetCoverage&coverage=nhm_dtm_topo_25833&crs=EPSG:25833&bbox={x0:.0f},{y0:.0f},{x1:.0f},{y1:.0f}&width={int((x1-x0)/res)}&height={int((y1-y0)/res)}&format=GeoTIFF"
        open(f,"wb").write(urllib.request.urlopen(u,timeout=180).read())
    with rasterio.open(f) as d: a=d.read(1).astype(float); t=d.transform
    a[(a<-50)|(a>3000)|~np.isfinite(a)]=0
    return a,t.c,t.f,t.a
def de_dem():
    src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns); z=ns["mosaic"](); return z,300000.,6068000.,20.
def pano(z,X0,Y0,res,ox,oy,eye,azc,fov,dmax,ax,title,vex=1.0):
    az=np.radians(np.linspace(azc-fov/2,azc+fov/2,1100)); s=np.arange(150,dmax,res*.7); R=6371000*7/6
    gy,gx=np.gradient(z,res); sl=np.arctan(np.hypot(gx,gy)); asp=np.arctan2(-gx,gy); sh=np.clip(np.sin(np.radians(45))*np.cos(sl)+np.cos(np.radians(45))*np.sin(sl)*np.cos(np.radians(230)-asp),0,1)
    r0=(Y0-oy)/res; c0=(ox-X0)/res
    z0=z[int(np.clip(r0,0,z.shape[0]-1)),int(np.clip(c0,0,z.shape[1]-1))]+eye
    top=8.0; bot=-1.2; hpx=420; img=np.ones((hpx,len(az),3))*np.array([.86,.91,.96])
    el=lambda a:(top-a)/(top-bot)*hpx
    for j,a in enumerate(az):
        rr=r0-np.cos(a)*s/res; cc=c0+np.sin(a)*s/res; ok=(rr>=0)&(rr<z.shape[0]-1)&(cc>=0)&(cc<z.shape[1]-1)
        ri=np.clip(rr,0,z.shape[0]-1).astype(int); ci=np.clip(cc,0,z.shape[1]-1).astype(int)
        h=np.where(ok,z[ri,ci],0)-z0-s**2/(2*R); ang=np.degrees(np.arctan2(h*vex,s)); cm=np.maximum.accumulate(ang); prev=np.r_[-9,cm[:-1]]
        for q in np.flatnonzero(ang>prev):
            y1=int(np.clip(el(ang[q]),0,hpx)); y0=int(np.clip(el(prev[q]),0,hpx))
            if y0<=y1: continue
            land=z[ri[q],ci[q]]>.6; f=min(.75,s[q]/dmax*.9); base=np.array([.36,.40,.30])*(.45+.75*sh[ri[q],ci[q]]) if land else np.array([.45,.58,.68])
            img[y1:y0,j]=base*(1-f)+np.array([.80,.86,.92])*f
    ax.imshow(np.clip(img,0,1),aspect="auto"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title,fontsize=11)
fig,ax=plt.subplots(6,1,figsize=(17,24))
# Svolvær from the sea
x,y=tn.transform(14.60,68.24); z,X0,Y0,res=no_dem(x-9000,y-9000,x+9000,y+9000,20,"svolvaer")
ox,oy=tn.transform(14.66,68.205); pano(z,X0,Y0,res,ox,oy,3,325,70,11000,ax[0],"Svolvær fra båt, 4 km sørøst for byen, mot nordvest")
ox,oy=tn.transform(14.575,68.20); pano(z,X0,Y0,res,ox,oy,3,10,70,11000,ax[1],"Svolvær fra båt, 4 km sør for byen, mot nord")
# Svolnos from below
x,y=tn.transform(7.25,60.45); z,X0,Y0,res=no_dem(x-9000,y-9000,x+9000,y+9000,20,"svolnos")
ox,oy=tn.transform(7.115,60.425); pano(z,X0,Y0,res,ox,oy,3,62,60,14000,ax[2],"Svolnos-området fra Øvre Eidfjord, mot øst-nordøst")
z,X0,Y0,res=de_dem()
ox,oy=tg.transform(13.60,54.255); pano(z,X0,Y0,res,ox,oy,3,48,60,9000,ax[3],"Zickersche Berge og Klein Zicker fra båt i Bodden, 5 km sørvest",vex=3)
ox,oy=tg.transform(13.74,54.235); pano(z,X0,Y0,res,ox,oy,3,325,60,11000,ax[4],"Mönchgut fra innløpet ved Ruden, mot nordvest",vex=3)
ox,oy=tg.transform(13.79,54.285); pano(z,X0,Y0,res,ox,oy,3,275,60,11000,ax[5],"Mönchgut fra Østersjøen, 5 km øst for Thiessow, mot vest",vex=3)
fig.tight_layout(); fig.savefig("svol_fra_sjoen.png",dpi=55)
