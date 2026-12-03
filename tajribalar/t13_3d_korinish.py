"""3D view (supplementary figure, not included in the article): thick clay aquitard case,
t = 365 d. (a) head surfaces of the three aquifers on one 3D axis, (b) drawdown surface of every aquifer.
Input: natijalar/json/t10_maydonlar_365.npz (run t10_maydonlar_profil.py first).
Run: python tajribalar/t13_3d_korinish.py [en]
Output: natijalar/3D/t13_napor_3d.png, natijalar/3D/t13_pasayish_3d.png"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vositalar import q1_uslub as U
U.qollash()

EN = "en" in sys.argv[1:]
L = (lambda en, uz: en if EN else uz)
manba = "natijalar/json/t10_maydonlar_365.npz"
if not os.path.exists(manba):
    sys.exit(L("Run tajribalar/t10_maydonlar_profil.py first.", "Avval tajribalar/t10_maydonlar_profil.py ni ishga tushiring."))
d = np.load(manba)
x, y, h, s = d["x"], d["y"], d["h"], d["s"]
X, Y = np.meshgrid(x, y)
os.makedirs("natijalar/3D", exist_ok=True)
qo = "_en" if EN else ""
ranglar = ["#d9a441", "#4c8cbf", "#5b9e6b"]

# (a) head surfaces
fig = plt.figure(figsize=(U.W2, 4.6))
ax = fig.add_subplot(projection="3d")
for k in range(3):
    ax.plot_surface(X, Y, h[k], color=ranglar[k], alpha=0.75, linewidth=0, antialiased=True, rstride=1, cstride=1)
ax.set_xlabel(r"$x$, m"); ax.set_ylabel(r"$y$, m"); ax.set_zlabel(r"$h_k$, m")
ax.set_title(L(r"Heads in the three aquifers, $t=365$ d", r"Uch suvli qatlamdagi naporlar, $t=365$ sut"), fontsize=10)
ax.view_init(elev=24, azim=-58)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=ranglar[k], label=L(f"aquifer {k + 1}", f"{k + 1}-qatlam")) for k in range(3)], loc="upper left", fontsize=8)
U.saqlash(fig, f"natijalar/3D/t13_napor_3d{qo}.png")

# (b) drawdown surfaces, one panel per aquifer
fig = plt.figure(figsize=(U.W2, 4.2))
for k in range(3):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    sf = ax.plot_surface(X, Y, s[k], cmap=U.CMAP_KETMA, linewidth=0, antialiased=True)
    ax.set_title(L(f"({'abc'[k]}) aquifer {k + 1}", f"{'abc'[k]}) {k + 1}-qatlam") + L(r", max %.3f m", r", max %.3f m") % s[k].max(), fontsize=9)
    ax.set_xlabel(r"$x$, m", fontsize=8); ax.set_ylabel(r"$y$, m", fontsize=8); ax.set_zlabel(r"$s_%d$, m" % (k + 1), fontsize=8)
    ax.invert_zaxis(); ax.view_init(elev=28, azim=-60); ax.tick_params(labelsize=7)
    ax.set_box_aspect(None, zoom=0.82)
U.saqlash(fig, f"natijalar/3D/t13_pasayish_3d{qo}.png")
print("3D rasmlar: natijalar/3D/")
