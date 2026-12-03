"""Experiment 6: thick clay aquitards (t ≲ t_c), heterogeneous domain of experiment 5, constant recharge.
Models with and without aquitard storage: drawdown, inter-aquifer flow and the sources of the pumped water."""
import json
import os as _os
for _p in ['natijalar/grafiklar', 'natijalar/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import masala1 as m1
import importlib.util, sys, os
EN = "en" in sys.argv[1:]

spec = importlib.util.spec_from_file_location("t5", os.path.join(os.path.dirname(__file__), "t5_geterogen.py"))
src = open(spec.origin).read().split("\nnat, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, maydonlar, hd, quduq_joy, nx, ny = t5["g"], t5["maydonlar"], t5["hd"], t5["quduq_joy"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]
tc = [bq[k] ** 2 * Ss[k] / Kv0[k] for k in range(2)]
eps = [Ss[k] * bq[k] / (0.10 if k == 0 else 3e-4) for k in range(2)]


def hisob(sigimli):
    K, Kv = maydonlar(True)
    Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], bosimsiz=True, z_tub=0.0,
                z_yer=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4,  # constant: changes come only from the wells
                Kv=Kv, bq=bq, Ss=Ss if sigimli else [0.0, 0.0], M=[16, 16] if sigimli else [0, 0], hD=hd)
    H = m1.Yechuvchi(m1.Model(g, **base)).statsionar(
        [np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    y = m1.Yechuvchi(m1.Model(g, quduqlar=[m1.Quduq(*q) for q in quduq_joy], **base))
    y._ajratuvchi_boshlang(H)
    kuz = [(1, 20, 30), (1, 20, 40), (0, 20, 40), (2, 28, 40)]
    Hn, tl, o, bals = y.hisob(H, 365.0, 0.02, 1.12, tau_max=2.0, kuzat=kuz)
    return dict(H0=H, H=Hn, t=tl, o=o, bals=bals,
                balans=max(abs(y.balans_xatosi(b)[1]) for b in bals))


R = {k: hisob(k == "sigimli") for k in ("sigimli", "sigimsiz")}
nat = {"t_c_sut": tc, "eps": eps}
for k, r in R.items():
    jam = {q: float(sum(b[q] for b in r["bals"])) for q in ("dV_qatlam", "dV_ajratuvchi", "W", "E", "Q", "chegara")}
    s = [r["H0"][i] - r["H"][i] for i in range(3)]
    nat[k] = {"balans_nisbiy_max": r["balans"], "jamlanma_m3": jam,
              "pasayish_max_m": [float(x.max()) for x in s],
              "ajratuvchi_ulushi": -jam["dV_ajratuvchi"] / jam["Q"]}
o1, o0 = R["sigimli"]["o"], R["sigimsiz"]["o"]
t = R["sigimli"]["t"]
for n, nom in enumerate(["2-qatlam (20,30)", "2-qatlam (20,40)", "1-qatlam (20,40)", "3-qatlam (28,40)"]):
    s1 = o1[0, n] - o1[:, n]
    s0 = np.interp(t, R["sigimsiz"]["t"], o0[0, n] - o0[:, n])
    i = s1 > 0.05 * s1.max()
    nat[nom] = {"s_365_sigimli": float(s1[-1]), "s_365_sigimsiz": float(s0[-1]),
                "max_nisbiy_farq": float(np.max(abs(s1[i] - s0[i]) / s1[i])) if i.any() else None}
print(json.dumps(nat, indent=1))
if not EN:
    json.dump(nat, open("natijalar/json/t6_qalin_ajratuvchi.json", "w"), indent=1)

# ---- figure: common style (vositalar/q1_uslub.py), 600 dpi PNG + vector PDF
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from vositalar import q1_uslub as U
from matplotlib.lines import Line2D
U.qollash()
L = (lambda en, uz: en if EN else uz)
fig, ax = plt.subplots(1, 2, figsize=(U.W2, 2.8))
# four observation points: three categorical colours + dark grey (group 4)
RANG4 = U.KAT + [U.MATN2]
noms = (["aquifer 2, near well", "aquifer 2, centre", "aquifer 1, centre", "aquifer 3, near well"] if EN
        else ["2-qatlam, quduq yonida", "2-qatlam, markaz", "1-qatlam, markaz", "3-qatlam, quduq yonida"])
for n, (nom, c) in enumerate(zip(noms, RANG4)):
    ax[0].plot(t, o1[0, n] - o1[:, n], color=c, ls="-", label=nom)
    ax[0].plot(R["sigimsiz"]["t"], o0[0, n] - o0[:, n], color=c, ls="--", label="_olinmagan")
ax[0].set_xlabel(L(r"$t$, d", r"$t$, sut")); ax[0].set_ylabel(L(r"drawdown $s$, m", "napor pasayishi $s$, m"))
ax[0].set_xlim(0, 365); ax[0].set_ylim(bottom=0)
ax[0].legend([Line2D([], [], color=U.MATN2, ls=q) for q in ("-", "--")],
             [L("with aquitard storage", "hisobga olingan"), L("without aquitard storage", "hisobga olinmagan")], loc="center", bbox_to_anchor=(0.45, 0.55), fontsize=7.5)
U.harf(ax[0], "(a)")
U.oxiriga_yorliq(ax[0], fontsize=7.5)
b = R["sigimli"]["bals"]; tt = np.array([x["t"] for x in b]); dt = np.diff(np.r_[0, tt])
Qr = np.array([x["Q"] for x in b]) / dt
ax[1].plot(tt, -np.array([x["dV_ajratuvchi"] for x in b]) / dt / Qr * 100, color=U.KOK, ls="-",
           label=L("aquitard storage", "ajratuvchilar zaxirasi"))
ax[1].plot(tt, -np.array([x["dV_qatlam"] for x in b]) / dt / Qr * 100, color=U.TOQ_SARIQ, ls="--",
           label=L("aquifer storage", "suvli qatlamlar zaxirasi"))
ax[1].plot(tt, np.array([x["chegara"] + x["W"] - x["E"] for x in b]) / dt / Qr * 100, color=U.YASHIL, ls=":",
           label=L("boundaries and\nreduced evaporation", "chegaralar va\nbug‘lanish kamayishi"))
ax[1].set_xscale("log"); ax[1].set_xlabel(L(r"$t$, d", r"$t$, sut")); ax[1].set_ylabel(L("share of pumping rate, %", "quduqlar sarfiga nisbatan, %"))
ax[1].set_title(L("sources of pumped water", "quduq suvining manbalari"), loc="left", pad=3); U.harf(ax[1], "(b)")
ax[1].legend(loc="center right", fontsize=7.5)
if not EN:
    U.nuqta_vergul(*ax)
U.saqlash(fig, "natijalar/grafiklar/t6_qalin_ajratuvchi_en.png" if EN else "natijalar/grafiklar/t6_qalin_ajratuvchi.png")
