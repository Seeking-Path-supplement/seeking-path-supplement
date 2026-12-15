import numpy as np, json
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from pyproj import Transformer
E0,N1=300000,6068000
ti=Transformer.from_crs(4326,25833,always_xy=True)
m=np.load("mask40.npz"); sea=m["sea"]; edge=~sea&nd.binary_dilation(sea); r,c=np.nonzero(edge); pts=np.c_[E0+(c+.5)*40,N1-(r+.5)*40][::5]
D=np.load("domes.npz"); dm=D["dm"]; tb=cKDTree(D["bp"]); nb=tb.query_ball_point(pts,2000)
A=np.array([D["ab"][i].sum() for i in nb]); ad=np.array([D["ad"][i].sum() for i in nb]); cnt=np.array([len(i) for i in cKDTree(dm).query_ball_point(pts,2000)])
K=np.array(json.load(open("knolls.json"))["3.0"]); ok=(K[:,4]>=40)&(K[:,4]<=300)&(K[:,5]>=.5); k3=np.array([len(i) for i in cKDTree(K[ok][:,:2]).query_ball_point(pts,2000)])
sk=np.load("skyline.npy")
P={"Zickersche Berge":(13.66,54.298),"Granitz":(13.645,54.395),"Jasmund":(13.67,54.54),"Ralswiek":(13.46,54.473),"Göhren":(13.745,54.342),"Dornbusch":(13.118,54.597),"Reddevitzer Höft":(13.60,54.335),"Barhöft":(13.02,54.43),"Devin":(13.19,54.285)}
good=A>=1.5
print("rank of each place among coast points with >=1.5 km2 land; n =",good.sum())
for n,(lo,la) in P.items():
    x=np.array(ti.transform(lo,la)); z=(np.hypot(*(pts-x).T)<2500)&good
    if not z.any(): print(n,"-"); continue
    v=ad/np.maximum(A,.1); q=sk[np.hypot(*(sk[:,2:4]-x).T)<2000]; best=max([ (q[:,:2]==o).all(1).sum() for o in np.unique(q[:,:2],axis=0)],default=0)
    print(f"{n:18s} domes {cnt[z].max():3d}  per km2 {(cnt/np.maximum(A,.1))[z].max():4.2f}  dome share of land {v[z].max()*100:4.1f}%  (top {np.mean(v[good]>=v[z].max())*100:4.1f}%)  knolls>=3m {k3[z].max():3d}  skyline domes {best}")
west=(pts[:,0]<ti.transform(13.10,54.4)[0])&good&(pts[:,1]>5990000)
v=ad/np.maximum(A,.1); print("mainland and islands west of 13.10 E, best dome share: %.1f%%, domes %d"%(v[west].max()*100,cnt[west].max()))
