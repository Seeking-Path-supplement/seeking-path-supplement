import json,glob,numpy as np
from pyproj import Transformer
t=Transformer.from_crs(4258,25833,always_xy=True)
rows={}
for f in ["ssr/svol.json","ssr/svold.json","ssr/svoll.json"]+glob.glob("ssr/x_*.json"):
    for n in json.load(open(f,encoding="utf-8")).get("navn",[]):
        s=n["skrivemåte"]; l=s.lower()
        if n["navneobjekttype"] in ("Adressenavn",) or any(b in l for b in ("svolt","svolder","suol","svaltj","geita","lufthavn","kirke","ferjekai")): continue
        if not l.startswith(("svol","svul","svodl","svodd")): continue
        p=n["representasjonspunkt"]; x,y=t.transform(p["øst"],p["nord"]); rows[(s,n["navneobjekttype"],round(x),round(y))]=(s,n["navneobjekttype"],n["kommuner"][0]["kommunenavn"],p["nord"],p["øst"],x,y)
R=list(rows.values()); X=np.array([[r[5],r[6]] for r in R]); lab=-np.ones(len(R),int); k=0
for i in range(len(R)):
    if lab[i]>=0: continue
    st=[i]; lab[i]=k
    while st:
        j=st.pop()
        for q in np.flatnonzero((np.hypot(*(X-X[j]).T)<4000)&(lab<0)): lab[q]=k; st.append(q)
    k+=1
out=[]
for c in range(k):
    m=[R[i] for i in np.flatnonzero(lab==c)]; out.append(m)
out.sort(key=lambda m:m[0][2])
print(len(R),"names in",k,"clusters")
for m in out: print(f"{m[0][2]:14s}",f"{np.mean([r[3] for r in m]):.3f} {np.mean([r[4] for r in m]):.3f} |","; ".join(f"{r[0]} ({r[1]})" for r in m))
json.dump(out,open("clusters.json","w"))
