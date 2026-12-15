"""
Measure 2, dome form. Shape index (Koenderink & van Doorn) of the bare-earth
surface smoothed at 40 m: dome where S >= 0.75 (convex to all sides), ridge
where 0.25 <= S < 0.75. Counted where curvedness >= 7e-4 1/m (a cap of 8 m
over a 150 m radius). A dome patch is 0.5-10 ha. Per place: dome patches
within 2 km, per km2, and the dome share of the curved convex ground
(dome / (dome + ridge)).

Measure 3, silhouette from the sea. Observers every 1 km on water 2.5-3.5 km
from land, eye 2 m, rays every 0.2 deg to 12 km, earth curvature with
refraction. A skyline dome is a local maximum of the horizon with angular
prominence >= 0.10 deg and width (at half prominence) 0.4-6 deg. Per observer:
the largest number of skyline domes standing within 2 km of one another.
Both defined before the run.
"""
import json, numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
import importlib.util,sys
src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns)
E0,N1,RES=ns["E0"],ns["N1"],ns["RES"]
z=ns["mosaic"](); H,W=z.shape
m=np.load("mask40.npz"); d40=m["d40"]; sea40=m["sea"]
def up(a): return np.repeat(np.repeat(a,2,0),2,1)[:H,:W]
d=up(d40); sea=up(sea40); band=(d>0)&(d<=2000)
zs=nd.gaussian_filter(z,2.0)
gy,gx=np.gradient(zs,RES)
gyy,_=np.gradient(gy,RES); gxy,gxx=np.gradient(gx,RES)
p,q=gx,gy; w=1+p*p+q*q
Hm=-((1+q*q)*gxx-2*p*q*gxy+(1+p*p)*gyy)/(2*w**1.5); Kg=(gxx*gyy-gxy**2)/w**2
D=np.sqrt(np.maximum(Hm*Hm-Kg,0)); k1,k2=Hm+D,Hm-D   # convex positive
S=2/np.pi*np.arctan2(k1+k2,np.maximum(k1-k2,1e-12)); Cv=np.sqrt((k1**2+k2**2)/2)
del gyy,gxy,gxx,gx,gy,p,q,w,Kg,D,k1,k2,Hm
dome=band&(S>=.75)&(Cv>=7e-4); ridge=band&(S>=.25)&(S<.75)&(Cv>=7e-4)
lab,n=nd.label(dome); area=np.bincount(lab.ravel())*RES**2/1e4; idx=np.flatnonzero((area>=.5)&(area<=10)); idx=idx[idx>0]
com=np.array(nd.center_of_mass(dome,lab,idx)); dm=np.c_[E0+(com[:,1]+.5)*RES,N1-(com[:,0]+.5)*RES]
def agg(a,f=10): return a[:H//f*f,:W//f*f].reshape(H//f,f,W//f,f).mean(axis=(1,3))
Ad,Ar,Ab=agg(dome),agg(ridge),agg(band); k=Ab>0; rr,cc=np.nonzero(k); bp=np.c_[E0+(cc+.5)*RES*10,N1-(rr+.5)*RES*10]
cell=(RES*10/1000)**2
np.savez("domes.npz",dm=dm,bp=bp,ad=Ad[k]*cell,ar=Ar[k]*cell,ab=Ab[k]*cell)
print("dome patches",len(dm),flush=True)
del S,Cv,dome,ridge,lab
# measure 3
z40=z[:H//2*2,:W//2*2].reshape(H//2,2,W//2,2).mean(axis=(1,3)); z40[sea40[:z40.shape[0],:z40.shape[1]]]=0
dl=nd.distance_transform_edt(sea40)*40
r,c=np.nonzero(sea40&(dl>=2500)&(dl<=3500)); sel=(r%25==0)&(c%25==0); r,c=r[sel],c[sel]
print("observers",len(r),flush=True)
az=np.radians(np.arange(0,360,.2)); s=np.arange(400,12000,40.); sn,cs=np.sin(az),np.cos(az); R=6371000*7/6
rows=[]
for a,b in zip(r,c):
    rr=(a-np.outer(cs,s)/40).astype(np.int32); cc=(b+np.outer(sn,s)/40).astype(np.int32)
    ok=(rr>=0)&(rr<z40.shape[0])&(cc>=0)&(cc<z40.shape[1])
    h=np.where(ok,z40[np.clip(rr,0,z40.shape[0]-1),np.clip(cc,0,z40.shape[1]-1)],0)-2-s**2/(2*R)
    ang=np.degrees(np.arctan2(h,s)); j=ang.argmax(1); hor=ang.max(1); hor=np.maximum(hor,-.1)
    from scipy.signal import find_peaks
    ext=np.r_[hor,hor[:300]]; pk,pr=find_peaks(ext,prominence=.10,width=(2,30),rel_height=.5)
    pk=np.unique(pk%len(hor)); pk=pk[hor[pk]>0]
    for q in pk: rows.append((E0+(b+.5)*40,N1-(a+.5)*40,E0+(b+.5)*40+sn[q]*s[j[q]],N1-(a+.5)*40+cs[q]*s[j[q]],hor[q]))
np.save("skyline.npy",np.array(rows)); print("skyline domes",len(rows))
