"""Experiment 2: difference between the models with and without elastic storage in the aquitards.
Three homogeneous aquifers, well in the middle aquifer, Laplace-domain reference solution.
The difference depends on two dimensionless parameters: t/t_c and eps = S'/sum(S_k).
Figure in the common style (vositalar/q1_uslub.py): python tajribalar/t2_tc_mezoni.py [en]"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from masala1 import etalon
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from vositalar import q1_uslub as U
EN = "en" in sys.argv[1:]

T = [200.0, 100.0, 300.0]; S0 = np.array([2e-4, 1e-4, 3e-4])
Kv = [1e-3, 1e-3]; bq = [5.0, 5.0]; Q = 500.0; r = 30.0; Ss = 1e-4
tc = bq[0] ** 2 * Ss / Kv[0]
t = tc * np.logspace(-3, 3, 61)
nat = {"tc": tc, "t_tc": (t / tc).tolist(), "holatlar": []}
for m in (10.0, 1.0, 0.1, 0.01):
    S = S0 * m
    eps = Ss * bq[0] / S.sum()
    s1 = etalon.kop_qatlam(r, t, T, S, Kv, bq, [Ss, Ss], [0, Q, 0])
    s0 = etalon.kop_qatlam(r, t, T, S, Kv, bq, [0.0, 0.0], [0, Q, 0])
    e = np.abs(s1 - s0) / np.maximum(np.abs(s1), 1e-30)
    e[s1 < 0.01 * s1[:, [1]]] = np.nan
    nat["holatlar"].append({"eps": eps, "farq": e.tolist()})
os.makedirs("natijalar/grafiklar", exist_ok=True); os.makedirs("natijalar/json", exist_ok=True)
if not EN:
    json.dump(nat, open("natijalar/json/t2_tc_mezoni.json", "w"))

U.qollash()
vg = (lambda v: f"{v:.2g}") if EN else (lambda v: f"{v:.2g}".replace(".", ","))
fig, ax = plt.subplots(1, 2, figsize=(U.W2, 2.6), sharey=True)
R4 = U.ketma(4)
for h, c, mk in zip(nat["holatlar"], R4, ["o", "s", "^", "D"]):
    e = np.array(h["farq"], float)
    for a, k in zip(ax, (1, 0)):
        a.loglog(nat["t_tc"], 100 * e[:, k], color=c, marker=mk, ms=2.5, markevery=6,
                 label=rf"$\varepsilon$ = {vg(h['eps'])}")
sar = ("pumped aquifer 2", "aquifer 1") if EN else ("quduqli 2-qatlam", "1-qatlam")
for a, s, hf in zip(ax, sar, ("(a)", "(b)")):
    a.axhline(5, color=U.KULRANG, lw=.7, ls=":")
    a.text(1.3e-3, 5 * 1.12, "5%", fontsize=7.5, color=U.MATN2, va="bottom")
    a.set_xlim(1e-3, 1e3); a.set_xlabel(r"$t\,/\,t_c$")
    a.set_title(s, loc="left", pad=3); U.harf(a, hf)
    if EN:
        import matplotlib.ticker as mt
        a.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}")); a.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    else:
        U.nuqta_vergul(a)
    U.oxiriga_yorliq(a)
ax[0].set_ylabel(r"$|s-s_0|\,/\,s$, %")
U.saqlash(fig, "natijalar/grafiklar/t2_tc_mezoni_en.png" if EN else "natijalar/grafiklar/t2_tc_mezoni.png")
for h in nat["holatlar"]:
    e = np.array(h["farq"])
    i = np.flatnonzero(np.nan_to_num(e[:, 1]) > 0.05)
    print(f"eps={h['eps']:.3g}: 2-qatlam farqi 5% dan katta oxirgi t/tc =",
          f"{nat['t_tc'][i[-1]]:.3g}" if i.size else "yo'q")
