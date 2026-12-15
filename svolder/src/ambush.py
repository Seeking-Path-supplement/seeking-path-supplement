"""
The concealment test formulated at step 6 of inference_record.md, before Zickersche
Berge was a candidate (step 17): could a fleet lie hidden while lookouts saw ships passing outside?
Ground 40 m, bare earth, curvature with refraction. Lane: open water 3-8 km
from the shore of the place, seaward. Harbour: named water. Hidden: hull 2 m
high with masts down, eye on the passing ship 4 m; also masts up 12 m.
Lookout: the highest ground within 2 km of the harbour, eye 2 m; sees a sail
10 m high.
"""
import numpy as np
from scipy import ndimage as nd
from pyproj import Transformer
src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns); z=ns["mosaic"](); E0,N1=ns["E0"],ns["N1"]
H,W=z.shape; z=z[:H//2*2,:W//2*2].reshape(H//2,2,W//2,2).max(axis=(1,3)); m=np.load("mask40.npz"); sea=m["sea"]; z[sea[:z.shape[0],:z.shape[1]]]=0
ti=Transformer.from_crs(4326,25833,always_xy=True); R=6371000*7/6
def rc(lo,la): x,y=ti.transform(lo,la); return (N1-y)/40,(x-E0)/40
def vis(p,hp,q,hq):
    d=np.hypot(p[0]-q[0],p[1]-q[1])*40
    if d<80: return True
    n=max(3,int(d/40)); t=np.arange(1,n)/n
    r=p[0]+(q[0]-p[0])*t; c=p[1]+(q[1]-p[1])*t; g=z[r.astype(int).clip(0,z.shape[0]-1),c.astype(int).clip(0,z.shape[1]-1)]
    a=z[int(p[0]),int(p[1])]+hp; b=z[int(q[0]),int(q[1])]+hq; s=t*d
    line=a+(b-a)*t; bulge=s*(d-s)/(2*R)
    return bool(np.all(g+bulge<=line))
PL={"Zicker See (Klein/Gross Zicker)":dict(h=(13.692,54.290),hr=700,lane=(13.80,54.28),look=(13.675,54.295)),
    "Hagensche Wiek (nord for Zicker)":dict(h=(13.645,54.325),hr=900,lane=(13.80,54.28),look=(13.675,54.295)),
    "Kloster/Vitter Bodden (bak Dornbusch)":dict(h=(13.125,54.575),hr=700,lane=(13.04,54.60),look=(13.118,54.597)),
    "Barhöft/Grabow":dict(h=(13.02,54.425),hr=700,lane=(12.95,54.50),look=(13.02,54.425)),
    "Bak Greifswalder Oie":dict(h=(13.90,54.236),hr=500,lane=(13.98,54.28),look=(13.915,54.247)),
    "Bak Ruden":dict(h=(13.755,54.195),hr=600,lane=(13.85,54.24),look=(13.77,54.205))}
rng=np.random.default_rng(1)
for n,p in PL.items():
    hr,hc=rc(*p["h"]); yy,xx=np.mgrid[int(hr-p["hr"]/40):int(hr+p["hr"]/40)+1,int(hc-p["hr"]/40):int(hc+p["hr"]/40)+1]
    k=(np.hypot(yy-hr,xx-hc)*40<=p["hr"])&sea[yy,xx]; hw=np.c_[yy[k],xx[k]]
    lr,lc=rc(*p["lane"]); yy,xx=np.mgrid[int(lr-75):int(lr+76),int(lc-75):int(lc+76)]; k=(np.hypot(yy-lr,xx-lc)*40<=3000)&sea[yy.clip(0,sea.shape[0]-1),xx.clip(0,sea.shape[1]-1)]; lw=np.c_[yy[k],xx[k]]
    if len(hw)==0: print(n,"no water at harbour point"); continue
    a=hw[rng.choice(len(hw),min(60,len(hw)),replace=False)]; b=lw[rng.choice(len(lw),60,replace=False)]
    down=np.mean([not vis(y,4,x,2) for x in a for y in b]); up=np.mean([not vis(y,4,x,12) for x in a for y in b])
    r,c=rc(*p["look"]); s=50; w=z[int(r)-s:int(r)+s,int(c)-s:int(c)+s]; i=np.unravel_index(w.argmax(),w.shape); L=(int(r)-s+i[0],int(c)-s+i[1])
    see=np.mean([vis(L,2,y,10) for y in b]); d=np.hypot(hr-lr,hc-lc)*.04
    far=0
    for az in np.radians(np.arange(20,160,5)):
        for dist in (15,20,25):
            q=(L[0]-np.cos(az)*dist*25,L[1]+np.sin(az)*dist*25)
            if 0<=q[0]<z.shape[0] and 0<=q[1]<z.shape[1] and sea[int(q[0]),int(q[1])] and vis(L,2,q,10): far=max(far,dist)
    print(f"{n:38s} lane {d:4.1f} km off | hull hidden {down*100:3.0f}%  masts up hidden {up*100:3.0f}% | lookout {w.max():.0f} m sees the lane {see*100:3.0f}%, sails eastward to {far} km | harbour water {len(hw)*.0016:.2f} km2")
