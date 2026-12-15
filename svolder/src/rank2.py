import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from pyproj import Transformer
E0,N1=300000,6068000
tr=Transformer.from_crs(25833,4326,always_xy=True); ti=Transformer.from_crs(4326,25833,always_xy=True)
src=open("rank.py",encoding="utf-8").read(); s=src[src.index("names={"):]; exec(s[:s.index("}")+1])
nm=list(names); tn=cKDTree(np.array([ti.transform(*names[k]) for k in nm]))
m=np.load("mask40.npz"); sea=m["sea"]; edge=~sea&nd.binary_dilation(sea); r,c=np.nonzero(edge); pts=np.c_[E0+(c+.5)*40,N1-(r+.5)*40][::5]
lon,lat=tr.transform(pts[:,0],pts[:,1]); inr=~((lon>13.45)&(lat<54.235))
D=np.load("domes.npz"); dm=D["dm"]; tb=cKDTree(D["bp"]); tk=cKDTree(dm)
nb=tb.query_ball_point(pts,2000); A=np.array([D["ab"][i].sum() for i in nb]); ad=np.array([D["ad"][i].sum() for i in nb]); ar=np.array([D["ar"][i].sum() for i in nb])
cnt=np.array([len(i) for i in tk.query_ball_point(pts,2000)])
zx=np.array(ti.transform(13.66,54.298)); zk=np.hypot(*(pts-zx).T)<2500
def show(label,v,extra):
    v=np.where(inr&(A>=1.5),v,-1); print(label); taken=[]
    for i in np.argsort(-v):
        if v[i]<=0 or len(taken)>=9: break
        if any(np.hypot(*(pts[i]-pts[j]))<4000 for j in taken): continue
        taken.append(i); d,j=tn.query(pts[i]); print(f"   {v[i]:6.2f} {lat[i]:.3f} N {lon[i]:.3f} E near {nm[j]} ({d/1000:.1f} km) | domes {cnt[i]}, land {A[i]:.1f} km2, dome share {ad[i]/max(ad[i]+ar[i],1e-9):.2f}")
    print(f"   Zickersche Berge best {v[zk].max():.2f}; rank share {np.mean(v[v>=0]>=v[zk].max()):.4f}")
show("DOME PATCHES within 2 km",cnt.astype(float),None)
show("DOME PATCHES per km2",cnt/np.maximum(A,.1),None)
show("DOME AREA SHARE of land",ad/np.maximum(A,.1),None)
sk=np.load("skyline.npy"); print("\nSKYLINE from 3 km out: best observer per place (domes standing within 2 km of one another)")
best={}
for o in np.unique(sk[:,:2],axis=0):
    q=sk[(sk[:,0]==o[0])&(sk[:,1]==o[1])]; t=cKDTree(q[:,2:4])
    for k,i in enumerate(t.query_ball_point(q[:,2:4],2000)):
        ctr=q[i,2:4].mean(0); best.setdefault((round(ctr[0]/2000),round(ctr[1]/2000)),[]).append((len(i),tuple(ctr),tuple(o),q[i,4].max()))
rows=sorted([max(v) for v in best.values()],reverse=True); taken=[]
for n,ctr,o,h in rows:
    if len(taken)>=12: break
    if any(np.hypot(ctr[0]-a[0],ctr[1]-a[1])<3500 for a in taken): continue
    taken.append(ctr); lo,la=tr.transform(*ctr); ol,oa=tr.transform(*o); d,j=tn.query(ctr); print(f"   {n} domes at {la:.3f} N {lo:.3f} E near {nm[j]} ({d/1000:.1f} km), seen from {oa:.3f} N {ol:.3f} E, highest {h:.2f} deg")
z=[v for n,ctr,o,h in rows for v in [(n,ctr)] if np.hypot(ctr[0]-zx[0],ctr[1]-zx[1])<3000]; print("   Zickersche Berge:",[(n) for n,_ in z][:5])
tot=np.hypot(*(sk[:,2:4]-zx).T)<2500; print("   skyline domes on Zickersche Berge, all observers:",tot.sum(),"from",len(np.unique(sk[tot][:,:2],axis=0)),"observers")
