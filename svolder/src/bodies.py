"""
Boils on flat ground. Definition fixed before the run, from the naming criterion
(relative height, form, distance to the next, at the parting of the route):
a body is a connected piece of ground >= 4 m that rises to >= 20 m, 0.05-10 km2,
within 2 km of the sea. For each body:
  rise      top minus the median ground 100-1000 m outside its foot (sea = 0)
  free      share of the ground 60-400 m outside its foot that is below 4 m
  domes     dome patches (shape index) on it
  next      distance to the nearest other ground >= 20 m
A body is free-standing if free >= 0.80.  Nodes: the openings between open sea
and inner waters, and the corner at Arkona, listed here before the run.
"""
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from pyproj import Transformer
src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns); z=nd.gaussian_filter(ns["mosaic"](),0.75); E0,N1,RES=ns["E0"],ns["N1"],ns["RES"]
ti=Transformer.from_crs(4326,25833,always_xy=True); tr=Transformer.from_crs(25833,4326,always_xy=True)
m=np.load("mask40.npz"); d40=m["d40"]; H,W=z.shape
D=np.load("domes.npz"); dm=D["dm"]
NODES={"Warnow (Warnemünde)":(12.09,54.185),"Gellen/Barhöft":(13.04,54.455),"Libben (Hiddensee-Wittow)":(13.17,54.60),"Arkona (hjørnet)":(13.435,54.68),"Thiessow-Ruden":(13.72,54.25),"Peenemünde":(13.77,54.165),"Swine":(14.28,53.92)}
lab,n=nd.label(z>=4,structure=np.ones((3,3))); sl=nd.find_objects(lab); hi=z>=20; rows=[]
for i,s in enumerate(sl,1):
    if s is None: continue
    sub=lab[s]==i; a=sub.sum()*RES**2/1e6
    if not .05<=a<=10: continue
    t=float(z[s][sub].max())
    if t<20: continue
    p=55; r0,r1=max(0,s[0].start-p),min(H,s[0].stop+p); c0,c1=max(0,s[1].start-p),min(W,s[1].stop+p)
    b=lab[r0:r1,c0:c1]==i; zz=z[r0:r1,c0:c1]; d=nd.distance_transform_edt(~b)*RES
    if d40[(np.argwhere(b)[:,0]+r0)//2%d40.shape[0],(np.argwhere(b)[:,1]+c0)//2%d40.shape[1]].min()>2000: continue
    ring=(d>=100)&(d<=1000); near=(d>=60)&(d<=400)
    rise=t-float(np.median(zz[ring])); free=float((zz[near]<4).mean())
    other=hi[r0:r1,c0:c1]&~b
    yy,xx=np.nonzero(b); cen=(E0+(c0+xx.mean()+.5)*RES,N1-(r0+yy.mean()+.5)*RES)
    nd_=int(sum(1 for q in dm if 0<=int((N1-q[1])/RES)-r0<r1-r0 and 0<=int((q[0]-E0)/RES)-c0<c1-c0 and b[int((N1-q[1])/RES)-r0,int((q[0]-E0)/RES)-c0]))
    rows.append([cen[0],cen[1],a,t,rise,free,nd_,i])
R=np.array(rows); print(len(R),"bodies; free-standing:",(R[:,5]>=.8).sum())
# distance to the next ground >= 20 m
pts20=np.argwhere(hi); X=np.c_[E0+(pts20[:,1]+.5)*RES,N1-(pts20[:,0]+.5)*RES]; L=lab[hi]
for r in R[R[:,5]>=.8]: pass
F=R[R[:,5]>=.8]; F=F[np.argsort(-F[:,4])]
print("free-standing bodies by rise:")
for r in F[:24]:
    me=L==r[7]; t=cKDTree(X[me][::3]); dn=t.query(X[~me][::7])[0].min()/1000 if me.any() else np.nan
    lo,la=tr.transform(r[0],r[1]); print(f"  {la:.3f} N {lo:.3f} E  area {r[2]:.2f} km2  top {r[3]:.0f}  rise {r[4]:.0f} m  free {r[5]*100:.0f}%  domes {int(r[6])}  next >=20 m ground {dn:.1f} km")
k=cKDTree(F[:,:2]); cnt=[len(i) for i in k.query_ball_point(F[:,:2],6000)]
print("largest groups of free-standing bodies within 6 km:")
seen=[]
for j in np.argsort(-np.array(cnt)):
    if any(np.hypot(*(F[j,:2]-F[q,:2]))<8000 for q in seen): continue
    seen.append(j); lo,la=tr.transform(*F[j,:2]); print(f"  {cnt[j]} around {la:.3f} N {lo:.3f} E")
    if len(seen)>=5: break
print("nodes: nearest free-standing body with rise >= 30 m, and its domes")
G=F[F[:,4]>=30]
for nme,(lo,la) in NODES.items():
    x=np.array(ti.transform(lo,la)); d=np.hypot(*(G[:,:2]-x).T); o=np.argsort(d)[:2]
    print("  ",nme,"; ".join(f"{d[q]/1000:.1f} km: top {G[q,3]:.0f}, rise {G[q,4]:.0f}, domes {int(G[q,6])}" for q in o))
