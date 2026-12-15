src=open("ambush.py",encoding="utf-8").read(); exec(src[src.index("import numpy"):src.index("PL={")])
rng=np.random.default_rng(1)
def top(lo,la,s=20):
    r,c=rc(lo,la); w=z[int(r)-s:int(r)+s,int(c)-s:int(c)+s]; i=np.unravel_index(w.argmax(),w.shape); return (int(r)-s+i[0],int(c)-s+i[1]),float(w.max())
for n,lo,la in (("Klein Zicker",13.6865,54.2825),("Zickersche Berge",13.66,54.298),("Südperd, Thiessow",13.718,54.274)):
    L,h=top(lo,la); out=[]
    for name,lane in (("lane 7 km øst for Thiessow",(13.80,54.28)),("innløpet Thiessow-Ruden",(13.73,54.235)),("Greifswalder Oie-leden",(13.90,54.30))):
        lr,lc=rc(*lane); q=[]
        for _ in range(400):
            a,b=lr+rng.uniform(-60,60),lc+rng.uniform(-60,60)
            if 0<=a<z.shape[0] and 0<=b<z.shape[1] and sea[int(a),int(b)]: q.append(vis(L,2,(a,b),10))
        out.append(f"{name} {np.mean(q)*100:.0f}%")
    far=0
    for az in np.radians(np.arange(30,150,5)):
        for d in (10,15,20,25,30):
            q=(L[0]-np.cos(az)*d*25,L[1]+np.sin(az)*d*25)
            if 0<=q[0]<z.shape[0] and 0<=q[1]<z.shape[1] and sea[int(q[0]),int(q[1])] and vis(L,2,q,10): far=max(far,d)
    print(n,f"{h:.0f} m:", "; ".join(out), f"; sails eastward to {far} km")
