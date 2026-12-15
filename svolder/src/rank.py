import json, numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from pyproj import Transformer
E0,E1,N0,N1=300000,446000,5972000,6068000
m=np.load("mask40.npz"); sea=m["sea"]; d40=m["d40"]
K=json.load(open("knolls.json"))
tr=Transformer.from_crs(25833,4326,always_xy=True); ti=Transformer.from_crs(4326,25833,always_xy=True)
H,W=sea.shape
land=~sea
edge=land&nd.binary_dilation(sea,iterations=1)
r,c=np.nonzero(edge); ce=E0+(c+.5)*40; cn=N1-(r+.5)*40
band=land&(d40<=2000)&(d40>0)
# land area (band) within 2 km of each coast point, by a coarse grid
g=200; step=g//40
B=band[:H//step*step,:W//step*step].reshape(H//step,step,W//step,step).mean(axis=(1,3))
br,bc=np.nonzero(B>0); bp=np.c_[E0+(bc+.5)*g,N1-(br+.5)*g]; bw=B[br,bc]*(g/1000)**2
tb=cKDTree(bp); pts=np.c_[ce,cn][::5]   # every ~200 m
lon,lat=tr.transform(pts[:,0],pts[:,1])
A=np.array([bw[i].sum() for i in tb.query_ball_point(pts,2000)])
zx,zy=ti.transform(13.66,54.298)
def region(lon,lat,e,n):
    return np.where(n<5990000,0,1)
names={"Zickersche Berge":(13.66,54.298),"Dornbusch":(13.118,54.597),"Lobber/Nordperd":(13.735,54.342),"Reddevitzer Höft":(13.60,54.335),"Vilm":(13.54,54.327),"Granitz":(13.63,54.38),
"Klein Zicker":(13.675,54.263),"Thiessow":(13.715,54.28),"Jasmund":(13.62,54.55),"Arkona":(13.43,54.68),"Bug/Wittow":(13.28,54.63),"Banzelvitz (Gr. Jasmunder Bodden)":(13.50,54.51),"Putbus/Lauterbach":(13.49,54.335),
"Zudar":(13.36,54.25),"Barhöft":(13.02,54.43),"Devin":(13.14,54.285),"Ummanz":(13.17,54.47),"Fischland":(12.38,54.37),"Rostock/Warnemünde":(12.09,54.16),"Streckelsberg":(14.016,54.052),"Usedomer Schweiz":(14.12,53.96),"Lieper Winkel":(13.95,53.97),"Wolgast":(13.77,54.06),"Lubmin":(13.6,54.13),"Greifswalder Oie":(13.915,54.247),"Ruden":(13.77,54.20),"Ralswiek":(13.45,54.475),"Bergen":(13.43,54.42),"Schaprode":(13.17,54.515),"Stralsund":(13.09,54.31),"Neu Reddevitz":(13.62,54.35),"Gager":(13.67,54.31),"Binz/Prora":(13.58,54.43),"Lietzow/Semper":(13.50,54.48),"Breege":(13.36,54.61),"Glowe":(13.47,54.57),"Barth":(12.73,54.37),"Zingst":(12.69,54.44),"Darss":(12.5,54.47)}
nm=list(names); npxy=np.array([ti.transform(*names[k]) for k in nm]); tn=cKDTree(npxy)
for P in ("5.0","3.0","8.0"):
    a=np.array(K[P]); ok=(a[:,4]>=40)&(a[:,4]<=300)&(a[:,5]>=0.5)
    b=a[ok]; tk=cKDTree(b[:,:2])
    cnt=np.array([len(i) for i in tk.query_ball_point(pts,2000)])
    dens=np.where(A>=1.5,cnt/np.maximum(A,.1),0)
    # range: Rostock to Zickersche Berge, around Rügen: exclude Usedom and mainland south of 54.22 N east of 13.45 E
    inr=~((lon>13.45)&(lat<54.235))&~((lon>13.7)&(lat<54.30)&(lat>54.23)&(lon>13.85))
    print(f"\nP={P}: {ok.sum()} boil-like knolls of {len(a)} tops; in range coast points {inr.sum()}")
    for label,val in (("count within 2 km",cnt.astype(float)),("per km2",dens)):
        used=np.zeros(len(pts),bool); rows=[]
        for scope,mask in (("in range",inr),):
            v=np.where(mask&(A>=1.5),val,-1)
            order=np.argsort(-v); taken=[]
            for i in order:
                if v[i]<=0 or len(taken)>=10: break
                if any(np.hypot(*(pts[i]-pts[j]))<4000 for j in taken): continue
                taken.append(i)
            print(" ",label)
            for i in taken:
                d,j=tn.query(pts[i]); print(f"    {v[i]:5.1f}  {lat[i]:.3f} N {lon[i]:.3f} E  near {nm[j]} ({d/1000:.1f} km)  count {cnt[i]} land {A[i]:.1f} km2")
        zk=np.hypot(pts[:,0]-zx,pts[:,1]-zy)<2500
        if zk.any(): print(f"    Zickersche Berge: best {val[zk].max():.1f}; share of in-range coast points at or above it: {np.mean(val[inr&(A>=1.5)]>=val[zk].max()):.4f}")
