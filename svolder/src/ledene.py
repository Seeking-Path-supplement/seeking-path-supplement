"""Two leads between Denmark and Wendland, with the places of the campaigns and the battle."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pyproj import Transformer
t = Transformer.from_crs(4326, 25833, always_xy=True)
E0, E1, N0, N1 = 300000, 446000, 5972000, 6068000
sea = np.load("results/mask40.npz")["sea"][::3, ::3]
XY = lambda la, lo: t.transform(lo, la)
land = np.zeros(sea.shape + (3,)); land[...] = (0.88, 0.86, 0.79); land[sea] = (0.80, 0.88, 0.93)
fig, ax = plt.subplots(figsize=(16, 10.4))
ax.imshow(land, extent=(E0, E1, N0, N1), interpolation="nearest")
inner = [(54.185, 12.085), (54.24, 12.10), (54.36, 12.33), (54.50, 12.50), (54.49, 12.75), (54.462, 13.00), (54.43, 13.05), (54.37, 13.09), (54.315, 13.12),
         (54.245, 13.20), (54.215, 13.32), (54.17, 13.42), (54.215, 13.55), (54.27, 13.655)]
outer = [(54.10, 14.02), (54.20, 13.93), (54.36, 13.84), (54.52, 13.80), (54.64, 13.62), (54.715, 13.42), (54.72, 13.15)]
for p, c, l in ((inner, "#b5472f", "indre led"), (outer, "#1f5f8b", "ytre led")):
    q = np.array([XY(*a) for a in p]); ax.plot(q[:, 0], q[:, 1], color=c, lw=3, ls="-")
    ax.annotate("", q[-1], q[-2], arrowprops=dict(arrowstyle="-|>", color=c, lw=3, mutation_scale=24))
B = dict(boxstyle="round,pad=.25", fc="white", ec="none", alpha=.85)
def lab(la, lo, s, dx, dy, c="black", w="normal", fs=11, ha="left"):
    x, y = XY(la, lo); ax.plot(x, y, "o", color=c, ms=7, mec="white")
    ax.annotate(s, (x, y), (x + dx, y + dy), fontsize=fs, color=c, weight=w, ha=ha, va="center", bbox=B,
                arrowprops=dict(arrowstyle="-", color=c, lw=.8))
lab(54.185, 12.085, "Warnow (Guðakrsá)\n1160: danene ut herfra", 2500, -9000)
lab(54.435, 13.033, "Byr? (Barhöft)\nusikkert", -13500, -9000)
lab(54.515, 13.165, "Valung = Skaparödd\n(Schaprode)", 5500, 7500)
lab(54.585, 13.12, "Heðinsey (Hiddensee)\nDornbusch", -27500, 4500)
lab(54.313, 13.117, "Stræla (Dänholm)", -24500, -3500)
lab(54.095, 12.765, "Tribuzis (Tribsees)", 3000, -5500)
lab(54.277, 13.685, "Tíkarey = Zicker\n(Mönchgut)", 12500, 9500, "#7a1f12", "bold", 12)
lab(54.205, 13.77, "Ruden", 8000, 2500)
lab(54.12, 13.62, "Voztrosa\n(Wusterhusen)", -14500, -8500)
lab(54.055, 13.78, "Valagust\n(Wolgast)", -19500, -6500)
lab(54.46, 12.985, "munning vest\nportus Gellende 1254", -24500, 12500, "#b5472f", "bold")
lab(54.235, 13.72, "munning øst\nportus Ruden 1254", -25500, 13500, "#b5472f", "bold")
x, y = XY(54.30, 12.62); ax.text(x, y, "indre led: danenes vei", color="#b5472f", fontsize=13, weight="bold", bbox=B)
x, y = XY(54.50, 13.86); ax.text(x, y, "ytre led:\nOlav fra øst", color="#1f5f8b", fontsize=13, weight="bold", bbox=B)
x, y = XY(54.05, 14.02); ax.text(x + 1500, y - 1500, "fra Oder", color="#1f5f8b", fontsize=11, bbox=B)
x, y = XY(54.10, 12.02)
ax.plot([E0 + 8000, E0 + 28000], [N0 + 6000] * 2, "k", lw=3); ax.text(E0 + 18000, N0 + 7500, "20 km", ha="center")
ax.set_xlim(E0, E1); ax.set_ylim(N0, N1); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("De to ledene rundt Rügen: den indre, som danenes tokt brukte (rødt), og den ytre (blått). Dagens kystlinje", fontsize=14, loc="left")
plt.tight_layout(); plt.savefig("figures/ledene.png", dpi=95)
