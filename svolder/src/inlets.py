# Two openings to the open sea, and the islet: what the ground says today, and what a fleet in Zicker See
# would have had to row to meet ships on the outer lane under each reading of the coast.
import numpy as np
from scipy import ndimage as nd
from pyproj import Transformer
import heapq
src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns); z=ns["mosaic"](); E0,N1=ns["E0"],ns["N1"]
H,W=z.shape; z=z[:H//2*2,:W//2*2].reshape(H//2,2,W//2,2).mean(axis=(1,3))   # 40 m
ti=Transformer.from_crs(4326,25833,always_xy=True)
def rc(lo,la): x,y=ti.transform(lo,la); return int((N1-y)/40),int((x-E0)/40)
def dist(water,a,b):
    INF=1e18; d=np.full(water.shape,INF); d[a]=0; h=[(0.,a)]
    while h:
        v,(r,c)=heapq.heappop(h)
        if (r,c)==b: return v*.04
        if v>d[r,c]: continue
        for dr in (-1,0,1):
            for dc in (-1,0,1):
                if dr or dc:
                    q=(r+dr,c+dc)
                    if 0<=q[0]<water.shape[0] and 0<=q[1]<water.shape[1] and water[q]:
                        nv=v+np.hypot(dr,dc)
                        if nv<d[q]: d[q]=nv; heapq.heappush(h,(nv,q))
    return None
A=rc(13.692,54.290); B=rc(13.80,54.28)
r0,r1=rc(13.5,54.40)[0],rc(13.5,54.08)[0]; c0,c1=rc(13.52,54.2)[1],rc(14.0,54.2)[1]
sub=z[r0:r1,c0:c1]; a=(A[0]-r0,A[1]-c0); b=(B[0]-r0,B[1]-c0)
w=sub<=0.25
print("today: rowing distance Zicker See to the lane 7 km east of Thiessow: %.1f km"%dist(w,a,b))
# land bridge Thiessow-Ruden (Petzholdt's sketch, approximate polyline), 600 m wide
def line(pts,wd):
    m=np.zeros_like(w)
    for (p,q) in zip(pts[:-1],pts[1:]):
        P,Q=rc(*p),rc(*q); n=200
        for t in np.linspace(0,1,n): m[int(P[0]+(Q[0]-P[0])*t)-r0,int(P[1]+(Q[1]-P[1])*t)-c0]=True
    return nd.binary_dilation(m,iterations=int(wd/80))
br=line([(13.712,54.270),(13.715,54.245),(13.745,54.225),(13.77,54.200)],600)
w2=w&~br; v=dist(w2,a,b); print("with the land bridge Thiessow-Ruden: %s km"%(None if v is None else round(v,1)))
# an opening east of Zickersche Berge through the polder and the barrier
for h in (1.0,1.5,2.0):
    v=dist(sub<=h,a,b); print(f"if ground under {h} m were water: {v if v is None else round(v,1)} km")
# highest ground on the lowest line from Zicker See / Hagensche Wiek across to the Baltic, today
for n,p in (("Zicker See",(13.705,54.291)),("Hagensche Wiek",(13.68,54.325))):
    P=rc(*p); q=(P[0]-r0,P[1]-c0); lo=None
    for h in np.arange(.25,8,.25):
        l,_=nd.label(sub<=h); 
        l2,_=nd.label((sub<=h)&~br)
        # forbid the way round Thiessow
        m=(sub<=h).copy(); m[rc(13.7,54.270)[0]-r0:,:]=False; m[:rc(13.7,54.335)[0]-r0,:]=False; l3,_=nd.label(m)
        bq=rc(13.75,54.295); bq=(bq[0]-r0,bq[1]-c0)
        if l3[q]>0 and l3[q]==l3[bq]: lo=h; break
    print(n,"opens straight east to the Baltic if ground under",lo,"m is water")
