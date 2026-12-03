"""Experiment 4: Dalem pumping test (Kruseman, de Ridder 1990, Table 4.2).
Two interpretations: (a) aquitard without storage (Hantush–Jacob): KD, S, c;
(b) aquitard with storage: KD, S, c, S' (constant head in the overlying layer).
Both through the Laplace-domain reference solution, by least squares."""
import json, sys, os
import os as _os
for _p in ['natijalar/grafiklar', 'natijalar/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from masala1 import etalon

EN = "en" in sys.argv[1:]
PLOT_ONLY = "--plot-json" in sys.argv[1:]
d = np.genfromtxt("malumotlar/dalem.csv", delimiter=",", names=True, skip_header=2)
Q = 761.0
BIG = 1e9


def model(p, sig):
    KD, S, c = 10 ** p[0], 10 ** p[1], 10 ** p[2]
    Sp = 10 ** p[3] if sig else 0.0
    bq = 1.0  # b' = 1 is assumed: K' = 1/c, S'_s = S'; the result depends only on c and S'
    out = np.empty(len(d))
    for r in np.unique(d["r_m"]):
        i = d["r_m"] == r
        out[i] = etalon.kop_qatlam(r, d["t_sut"][i], [BIG, KD], [BIG, S],
                                   [bq / c], [bq], [Sp], [0, Q])[:, 1]
    return out


if PLOT_ONLY:
    with open("natijalar/json/t4_dalem.json", encoding="utf-8") as f:
        nat = json.load(f)
else:
    nat = {}
    for nom, sig, p0 in (("sigimsiz", False, [3.2, -3, 2.7]), ("sigimli", True, [3.2, -3, 2.7, -3])):
        f = least_squares(lambda p: model(p, sig) - d["s_m"], p0, method="lm")
        J = f.jac; res = f.fun
        dof = len(res) - len(f.x)
        cov = np.linalg.inv(J.T @ J) * (res @ res) / dof
        sd = np.sqrt(np.diag(cov))
        par = {"KD": 10 ** f.x[0], "S": 10 ** f.x[1], "c": 10 ** f.x[2]}
        if sig:
            par["Sp"] = 10 ** f.x[3]
            par["t_c"] = par["c"] * par["Sp"]
        nat[nom] = {"parametrlar": par, "log10_sd": sd.tolist(),
                    "RMSE_m": float(np.sqrt(np.mean(res ** 2))),
                    "max_abs_m": float(np.max(abs(res))), "x": f.x.tolist()}
    # with the Kruseman–de Ridder parameters (Walton method)
    pK = [np.log10(1731), np.log10(1.9e-3), np.log10(468)]
    rK = model(pK, False) - d["s_m"]
    nat["kruseman_walton"] = {"parametrlar": {"KD": 1731, "S": 1.9e-3, "c": 468},
                              "RMSE_m": float(np.sqrt(np.mean(rK ** 2)))}
    print(json.dumps(nat, indent=1))
    if not EN:
        json.dump(nat, open("natijalar/json/t4_dalem.json", "w"), indent=1)

# ---- figure: common style (vositalar/q1_uslub.py), 600 dpi PNG + vector PDF
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from vositalar import q1_uslub as U
from matplotlib.lines import Line2D
U.qollash()
L = (lambda en, uz: en if EN else uz)
fig, axs = plt.subplots(1, 2, figsize=(U.W2, 3.2))
ax = axs[0]
tt = np.logspace(-2.1, -0.4, 60)
RR = U.ketma(4)
R_MARKERS = "osD^"
for r, mk, cc in zip((30, 60, 90, 120), R_MARKERS, RR):
    i = d["r_m"] == r
    ax.semilogx(d["t_sut"][i], d["s_m"][i], mk, mfc="none", color=cc, ms=4, label="_kuz%d" % r)
    for nom, ls in (("sigimsiz", "--"), ("sigimli", "-")):
        p = nat[nom]["x"]
        KD, S, c = 10 ** p[0], 10 ** p[1], 10 ** p[2]
        Sp = 10 ** p[3] if len(p) > 3 else 0.0
        sm = etalon.kop_qatlam(r, tt, [BIG, KD], [BIG, S], [1 / c], [1.0], [Sp], [0, Q])[:, 1]
        ax.semilogx(tt, sm, ls, color=cc, lw=1, label=(r"$r=%d$ m" % r) if nom == "sigimli" else "_" + nom)
    for nom in ("sigimli", "sigimsiz"):
        face = cc if nom == "sigimli" else "none"
        axs[1].semilogx(d["t_sut"][i], (model(nat[nom]["x"], nom == "sigimli")[i] - d["s_m"][i]) * 1e3,
                        mk, markerfacecolor=face, markeredgecolor=cc, color=cc, ms=4,
                        label="_" + nom)
ax.set_xlabel(L(r"$t$, d", r"$t$, sut")); ax.set_ylabel(r"$s$, m"); ax.set_ylim(bottom=0)
ax.set_title(L("observed (symbols) and computed", "kuzatilgan (belgilar) va hisoblangan"), loc="left", pad=3)
U.harf(ax, "(a)")
legend_handles = [Line2D([], [], color=cc, ls="none", marker=mk, ms=4)
                  for mk, cc in zip(R_MARKERS, RR)]
legend_labels = [r"$r=%d$ m" % r for r in (30, 60, 90, 120)]
legend_handles += [Line2D([], [], color=U.MATN2, ls="-"), Line2D([], [], color=U.MATN2, ls="--")]
legend_labels += [L("aquitard elastic water release accounted for",
                    "ajratuvchining elastik suv berishi hisobga olingan"),
                  L("aquitard elastic water release not accounted for",
                    "ajratuvchining elastik suv berishi hisobga olinmagan")]
fig.legend(legend_handles, legend_labels, loc="outside lower center", fontsize=7,
           ncol=2, handlelength=2, columnspacing=1.2)
U.oxiriga_yorliq(ax)
ax = axs[1]
ax.axhline(0, color=U.KULRANG, lw=.6)
from matplotlib.ticker import NullFormatter
ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel(L(r"$t$, d", r"$t$, sut")); ax.set_ylabel(L("computed minus observed, mm", "hisoblangan minus kuzatilgan, mm"))
ax.set_title(L("residuals", "qoldiqlar"), loc="left", pad=3); U.harf(ax, "(b)")
axs[1].legend(
    handles=[
        Line2D([], [], marker="o", linestyle="none", markerfacecolor=U.MATN2,
               markeredgecolor=U.MATN2,
               label=L("filled: with aquitard storage",
                       "to‘liq: ajratuvchining elastik suv berishi hisobga olingan")),
        Line2D([], [], marker="o", linestyle="none", markerfacecolor="white",
               markeredgecolor=U.MATN2,
               label=L("open: without aquitard storage",
                       "bo‘sh: ajratuvchining elastik suv berishi hisobga olinmagan")),
    ],
    loc="lower center", bbox_to_anchor=(0.5, 1.08), ncol=1,
    fontsize=7, handletextpad=0.4, borderpad=0.3,
)
if not EN:
    U.nuqta_vergul(*axs)
U.saqlash(fig, "natijalar/grafiklar/t4_dalem_en.png" if EN else "natijalar/grafiklar/t4_dalem.png")
