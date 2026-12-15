"""
Figure 5 of the article: Zickersche Berge and Klein Zicker from three viewpoints
at sea along the east coast of Moenchgut. 119 mm wide, 600 dpi.

Usage: python src/fig_zicker_sea.py <output name without extension> <vertical exaggeration>
"""
import sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
MM = 1 / 25.4
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6})
import view_from_sea as v
EXAG = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
W,UP,DOWN,SPAN=3400,2.15,0.28,50.0
VIEWS=[("a",418300,6019600),("b",418000,6017700),("c",417900,6015700)]
KZ,GZ=(414740,6015890),(413700,6017500)
EXTENT=[(414350,6015850),(415050,6015900),(412000,6017400),(412800,6016450),(415450,6017800),(414500,6018350),(413000,6018250)]
sh=v.shade(); brg=lambda e,n,p: np.degrees(np.arctan2(p[0]-e,p[1]-n))%360
WW,X0,SW=119.0,1.0,117.0                       # mm
strip=SW*(UP+DOWN)/SPAN*EXAG; gap=4.2 if EXAG>1 else 6.0; mapw=46.0; maph=mapw*9700/10200
H=3*(strip+gap)+2.5+maph+1.0
fig=plt.figure(figsize=(WW*MM,H*MM)); y=H
for t,e,n in VIEWS:
    q=[brg(e,n,p) for p in EXTENT]; mid=(min(q)+max(q))/2
    S,D,HT,ppd=v.view(e,n,mid-SPAN/2,mid+SPAN/2,width=W,up=UP,down=DOWN,sh=sh); img=v.tone(S,D,HT)
    y-=gap; fig.text(X0/WW,(y+gap-0.8)/H,t,fontsize=10,fontweight="bold",ha="left",va="top"); y-=strip
    ax=fig.add_axes([X0/WW,y/H,SW/WW,strip/H])
    ax.imshow(img,cmap="gray",vmin=0,vmax=1,extent=(-SPAN/2,SPAN/2,-DOWN,UP),aspect="auto",interpolation="antialiased")
    top=np.array([np.argmax(~np.isnan(S[:,k])) for k in range(W)]); xs=(np.arange(W)+.5)/ppd-SPAN/2
    ax.plot(xs,UP-top/ppd,color="k",lw=0.6); ax.set_xlim(-SPAN/2,SPAN/2); ax.set_ylim(-DOWN,UP); ax.axis("off")
    for nm,p in (("Klein Zicker",KZ),("Zickersche Berge",GZ)):
        b=brg(e,n,p)-mid; k=int(np.clip((b+SPAN/2)*ppd,0,W-1)); hw=int(W*0.09); ytop=UP-top[max(0,k-hw):k+hw].min()/ppd
        ax.text(b,ytop+0.10,nm,ha="center",va="bottom",fontsize=8)
m=fig.add_axes([X0/WW,1.0/H,mapw/WW,maph/H]); x0,x1,y0,y1=410500,420700,6013600,6023300
r0,r1=int((v.N1-y1)/5),int((v.N1-y0)/5); c0,c1=int((x0-v.E0)/5),int((x1-v.E0)/5)
z=np.where(v.WATER,np.nan,0.35+0.6*sh)[r0:r1:3,c0:c1:3]
m.imshow(z,cmap="gray",vmin=0,vmax=1,extent=(x0,x1,y0,y1)); m.set_xticks([]); m.set_yticks([])
for t,e,n in VIEWS:
    m.plot(e,n,"o",ms=3.5,color="k"); m.text(e+300,n,t,fontsize=8,va="center")
    for p in (KZ,GZ): m.plot([e,p[0]],[n,p[1]],color="k",lw=0.4)
m.text(418350,6022650,"Göhren",ha="left"); m.text(415750,6013950,"Thiessow",ha="right",va="center")
m.plot([410900,412900],[6014450]*2,color="k",lw=1.2); m.text(411900,6014600,"2 km",ha="center",va="bottom")
for s in m.spines.values(): s.set_linewidth(0.6)
bx=58.0; per=SW/SPAN; by=1.0+maph*0.62
fig.add_artist(plt.Line2D([bx/WW,(bx+10*per)/WW],[by/H]*2,color="k",lw=1.2))
fig.text((bx+5*per)/WW,(by+0.8)/H,"10°",ha="center",va="bottom"); fig.text((bx+5*per)/WW,(by-1.2)/H,"vertical scale doubled" if EXAG>1 else "same scale\nvertically",ha="center",va="top")
for ext in ("png","pdf"): fig.savefig(sys.argv[1]+"."+ext,dpi=600,facecolor="white")
