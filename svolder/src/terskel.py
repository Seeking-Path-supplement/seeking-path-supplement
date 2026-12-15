"""
The sill between Thiessow and Ruden, today's sea bed (EMODnet mean depth, about 60-115 m).
1. Where are the passes into the Bodden, and how deep is the deepest one?
2. What is left open if the sill once stood higher (sea 0.5 m lower, ground 1, 2 or 3 m higher)?
"""
import numpy as np, rasterio, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import ndimage as nd
d = rasterio.open("sources/emodnet_bodden.tif"); a = d.read(1).astype(float); T = d.transform
H, W = a.shape; lon = T.c + T.a * (np.arange(W) + .5); lat = T.f + T.e * (np.arange(H) + .5)
ij = lambda la, lo: (int((la - T.f) / T.e), int((lo - T.c) / T.a))
IN, OUT = ij(54.21, 13.56), ij(54.30, 13.90)
s8 = np.ones((3, 3), int)
lo_, hi = 0., 12.
for lev in np.arange(9, 0, -.1):
    lab, _ = nd.label(a <= -lev, structure=s8)
    if lab[IN] and lab[IN] == lab[OUT]: print("deepest continuous way in, Baltic to Bodden: %.1f m" % lev); break
def through(mask):
    lab, _ = nd.label(mask, structure=s8); return lab[IN] and lab[IN] == lab[OUT]
# successive passes: close the neck of each pass and look for the next
m0 = a.copy()
for k in range(5):
    for lev in np.arange(9, 0, -.1):
        lab, _ = nd.label(m0 <= -lev, structure=s8)
        if lab[IN] and lab[IN] == lab[OUT]: break
    else: break
    la_hi, _ = nd.label(m0 <= -(lev + .1), structure=s8)
    A = la_hi == la_hi[IN]; B = la_hi == la_hi[OUT]
    g = nd.distance_transform_edt(~A) + nd.distance_transform_edt(~B); g[~((m0 <= -lev) & (lab == lab[IN]))] = 1e9
    i = np.unravel_index(g.argmin(), g.shape)
    print("pass %d: %.1f m deep at %.3f N %.3f E" % (k + 1, lev, lat[i[0]], lon[i[1]]))
    yy, xx = np.ogrid[:H, :W]; m0[((yy - i[0]) * .111 * abs(T.e) * 1000) ** 2 + ((xx - i[1]) * .065 * T.a * 1000) ** 2 <= 0.7 ** 2] = 5
sub = lambda la0, la1, lo0, lo1: a[(lat[:, None] > la0) & (lat[:, None] < la1) & (lon[None] > lo0) & (lon[None] < lo1)]
v = sub(54.13, 54.27, 13.48, 13.66); v = v[v < 0]; print("inside (Bodden basin) median %.1f, deepest %.1f m" % (np.median(v), v.min()))
fig, ax = plt.subplots(1, 2, figsize=(19, 9.6))
for q, (dz, t_) in zip(ax.flat, ((0, "I dag"), (2.5, "Illustrasjon: havet 0,5 m lavere og terskelen 2 m høyere"))):
    b = a + dz
    q.imshow(np.where(a > 0, np.nan, b), extent=(lon[0], lon[-1], lat[-1], lat[0]), cmap="Blues_r", vmin=-11, vmax=0, aspect=1.7)
    q.contourf(lon, lat, np.where(a > 0.3, 1., np.nan), colors=["#d9cfa8"])
    if dz: q.contourf(lon, lat, np.where((b > 0) & (a <= .3), 1., np.nan), colors=["#e8b25a"])
    q.contour(lon, lat, b, levels=[-2], colors=["#7a1f12"], linewidths=.9)
    q.set_xlim(13.55, 13.96); q.set_ylim(54.12, 54.33); q.set_title(t_, fontsize=15, loc="left")
    for n, la, lo, ha in (("Klein Zicker", 54.283, 13.684, "right"), ("Thiessow", 54.272, 13.722, "left"), ("Ruden", 54.207, 13.783, "left"), ("Greifswalder Oie", 54.257, 13.945, "right")): q.text(lo, la, n, fontsize=12, weight="bold", ha=ha)
    B = dict(boxstyle="round,pad=.25", fc="white", ec="none", alpha=.85)
    q.annotate("mudret led (Landtief, rett linje)", (13.722, 54.247), (13.78, 54.295), fontsize=11, bbox=B, arrowprops=dict(arrowstyle="->"))
    q.annotate("dyp renne innenfor terskelen", (13.655, 54.262), (13.56, 54.20), fontsize=11, bbox=B, arrowprops=dict(arrowstyle="->"))
    q.annotate("ankerplass", (13.678, 54.2775), (13.60, 54.30), fontsize=11, bbox=B, arrowprops=dict(arrowstyle="->"))
    q.set_xticks([]); q.set_yticks([])
plt.tight_layout(); plt.savefig("figures/terskelen.png", dpi=80)
