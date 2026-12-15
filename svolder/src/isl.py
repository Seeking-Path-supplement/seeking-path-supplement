import numpy as np
from scipy import ndimage as nd
from pyproj import Transformer
src=open("knolls2.py").read().replace("\nmain()\n","\n"); ns={}; exec(src,ns); z=ns["mosaic"](); E0,N1,RES=ns["E0"],ns["N1"],ns["RES"]
ti=Transformer.from_crs(4326,25833,always_xy=True)
def ix(lo,la): x,y=ti.transform(lo,la); return int((N1-y)/RES),int((x-E0)/RES)
def top(lo,la,h=40):
    r,c=ix(lo,la); s=z[r-h:r+h,c-h:c+h]; a,b=np.unravel_index(s.argmax(),s.shape); return r-h+a,c-h+b
P={"Zickersche Berge":top(13.66,54.298),"Göhren":top(13.742,54.343),"Granitz":top(13.63,54.38),"Klein Zicker":top(13.693,54.283),"Thiessow":top(13.712,54.285)}
print({k:float(z[v]) for k,v in P.items()})
for L in (0.3,0.5,0.75,1.0,1.25,1.5,2.0,2.5,3.0):
    lab,_=nd.label(z>=L,structure=np.ones((3,3))); k={n:int(lab[v]) for n,v in P.items()}
    a=(lab==k["Zickersche Berge"]).sum()*RES**2/1e6
    print(f"level {L:4.2f} m: Zicker joined to Granitz {k['Zickersche Berge']==k['Granitz']}, to Göhren {k['Zickersche Berge']==k['Göhren']}, to Thiessow {k['Zickersche Berge']==k['Thiessow']}; its block {a:.1f} km2")
