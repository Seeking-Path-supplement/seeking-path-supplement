"""
Cover behind Klein Zicker. Question: ships lying south-west of the highest
point are covered towards east and north-east. Same line-of-sight function as ambush.py
(bare earth, 40 m maxima, curvature with refraction). Observer: eye 4 m above the sea,
5-20 km from the hill, by bearing. Target: hull 2 m with mast down, and mast up 12 m.
"""
src=open("ambush.py",encoding="utf-8").read(); exec(src[src.index("import numpy"):src.index("PL={")])
rng=np.random.default_rng(1)
r0,c0=rc(13.6865,54.2825); w=z[int(r0)-25:int(r0)+25,int(c0)-25:int(c0)+25]; i=np.unravel_index(w.argmax(),w.shape); T=(int(r0)-25+i[0],int(c0)-25+i[1])
x=E0+T[1]*40+20; y=N1-T[0]*40-20
from pyproj import Transformer as TT
lo,la=TT.from_crs(25833,4326,always_xy=True).transform(x,y); print("top",round(la,4),round(lo,4),float(z[T]),"m")
def water(b0,b1,d0,d1):
    out=[]
    for a in np.arange(b0,b1+.1,3):
        for d in np.arange(d0,d1,40):
            p=(T[0]-np.cos(np.radians(a))*d/40,T[1]+np.sin(np.radians(a))*d/40)
            if sea[int(p[0]),int(p[1])]: out.append(p)
    return out
G={"SV for toppen, inntil 400 m fra stranden":[p for p in water(195,255,150,1100) if any(not sea[int(p[0]+dr),int(p[1]+dc)] for dr in range(-10,11,2) for dc in range(-10,11,2) if dr*dr+dc*dc<=100)],
   "Zicker See (NO for toppen)":water(20,70,300,1300)}
print({k:len(v) for k,v in G.items()})
for k,F in G.items():
    F=[F[j] for j in rng.choice(len(F),min(40,len(F)),replace=False)]
    print(k); print("  peiling  sjø  skrog skjult  mast skjult")
    for az in range(0,200,15):
        obs=[]
        for a in np.arange(az-6,az+6.1,3):
            for d in (5000,8000,12000,16000,20000):
                q=(T[0]-np.cos(np.radians(a))*d/40,T[1]+np.sin(np.radians(a))*d/40)
                if 0<=q[0]<z.shape[0] and 0<=q[1]<z.shape[1] and sea[int(q[0]),int(q[1])]: obs.append(q)
        if len(obs)<4: print(f"  {az:4d}     (land)"); continue
        h=np.mean([not vis(q,4,p,2) for q in obs for p in F]); m=np.mean([not vis(q,4,p,12) for q in obs for p in F])
        print(f"  {az:4d}  {len(obs):4d}  {h*100:6.0f} %     {m*100:6.0f} %")
