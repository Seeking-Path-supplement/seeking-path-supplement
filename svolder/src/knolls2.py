"""
Boil-like knolls along the coast, light version: same definition as fixed in
knolls.py (prominence P >= 5 m primary; cap P below the top compact, 40-300 m
across, axis ratio >= 0.5; top within 2 km of the sea), run block by block at
20 m with the sea mask at 40 m. P = 3 and 8 m as sensitivity.
"""
import glob, json, os
import numpy as np, rasterio
from scipy import ndimage as nd
E0,E1,N0,N1=300000,446000,5972000,6068000
RES=20; W,H=(E1-E0)//RES,(N1-N0)//RES
PS=(3.0,5.0,8.0); S8=np.ones((3,3),int)

def mosaic():
    z=np.zeros((H,W),np.float32)
    for f in glob.glob("dgm/d_*.tif"):
        with rasterio.open(f) as ds:
            a=ds.read(1).astype(np.float32); t=ds.transform; nod=ds.nodata
        bad=(a<-50)|(a>400)|~np.isfinite(a)
        if nod is not None: bad|=(a==nod)
        a[bad]=0
        h,w=a.shape; a=a[:h//2*2,:w//2*2]
        a=a.reshape(h//2,2,w//2,2).mean(axis=(1,3))
        c0=int(round((t.c-E0)/RES)); r0=int(round((N1-t.f)/RES))
        hh,ww=min(a.shape[0],H-r0),min(a.shape[1],W-c0)
        z[r0:r0+hh,c0:c0+ww]=a[:hh,:ww]
    return z

def peaks_in(z,P):
    step=0.5; active=[]; done=[]
    for L in np.arange(np.floor(z.max()),0.9,-step):
        lab,n=nd.label(z>=L,structure=S8)
        if n==0: continue
        best={}; has=np.zeros(n+1,bool)
        for p in active:
            k=lab[p[0],p[1]]; has[k]=True; q=best.get(k)
            if q is None: best[k]=p
            elif p[2]>q[2]:
                if q[2]-L>=P-step/2: done.append((q[0],q[1],q[2],q[2]-L))
                best[k]=p
            elif p[2]-L>=P-step/2: done.append((p[0],p[1],p[2],p[2]-L))
        new=np.flatnonzero(~has[1:])+1
        if len(new):
            for (r,c),k in zip(nd.maximum_position(z,lab,new),new): best[k]=[r,c,float(z[r,c])]
        active=list(best.values())
    done+=[(p[0],p[1],p[2],p[2]) for p in active if p[2]>=P]
    return done

def cap(z,r,c,h,P):
    R=30; a,b=max(0,r-R),max(0,c-R); sub=z[a:r+R+1,b:c+R+1]
    lab,_=nd.label(sub>=h-P,structure=S8); m=lab==lab[r-a,c-b]; n=int(m.sum())
    d=2*np.sqrt(n*RES**2/np.pi)
    if n<4: return d,1.0
    yy,xx=np.nonzero(m); cov=np.cov(np.vstack([xx,yy]).astype(float))+np.eye(2)/12
    ev=np.sort(np.linalg.eigvalsh(cov)); return d,float(np.sqrt(ev[0]/ev[1]))

def main():
    z=mosaic(); print("max",z.max(),flush=True)
    c=z[:H//2*2,:W//2*2].reshape(H//2,2,W//2,2).mean(axis=(1,3))
    low=c<=0.25; lab,n=nd.label(low); size=np.bincount(lab.ravel()); size[0]=0
    sea=np.isin(lab,np.flatnonzero(size*1600>2e6)); sea=nd.binary_opening(sea,iterations=2)
    d40=(nd.distance_transform_edt(~sea)*40).astype(np.float32)
    np.savez_compressed("mask40.npz",sea=sea,d40=d40); del lab,low,c
    print("sea km2",sea.sum()*1.6e-3,flush=True)
    z=nd.gaussian_filter(z,0.75)
    T,O=500,75; out={P:[] for P in PS}
    for r0 in range(0,H,T):
        for c0 in range(0,W,T):
            dd=d40[r0//2:(r0+T)//2,c0//2:(c0+T)//2]
            if dd.size==0 or not ((dd>0)&(dd<=2000)).any(): continue
            a,b=max(0,r0-O),max(0,c0-O); sub=z[a:min(H,r0+T+O),b:min(W,c0+T+O)]
            if sub.max()<5: continue
            for P in PS:
                for r,cc,h,pr in peaks_in(sub,P):
                    R,C=r+a,cc+b
                    if not (r0<=R<r0+T and c0<=C<c0+T): continue
                    ds=float(d40[min(R//2,d40.shape[0]-1),min(C//2,d40.shape[1]-1)])
                    if not 0<ds<=2000: continue
                    d,ar=cap(z,R,C,h,P)
                    out[P].append([E0+(C+.5)*RES,N1-(R+.5)*RES,h,pr,d,ar,ds])
        print(r0,{P:len(v) for P,v in out.items()},flush=True)
    json.dump({str(k):v for k,v in out.items()},open("knolls.json","w"))
main()
