"""Experiment 10 (setting of experiment 6, thick clay aquitards, with elastic storage):
(1) hydraulic conductivity fields; (2) drawdown in every aquifer at t = 365 d;
(3) head profile u(zeta, t) inside aquitard 1 and the fluxes q_top(t), q_bot(t) at its two boundaries;
(4) minimum saturated thickness of the unconfined aquifer (whether the b_min limit was active).
Run: python tajribalar/t10_maydonlar_profil.py [en]"""
import json, sys, os
import os as _os
for _p in ['natijalar/2D', 'natijalar/grafiklar', 'natijalar/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import masala1 as m1

EN = "en" in sys.argv[1:]
src = open(os.path.join(os.path.dirname(__file__), "t5_geterogen.py")).read().split("\nnat, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, maydonlar, hd, quduq_joy, nx, ny = t5["g"], t5["maydonlar"], t5["hd"], t5["quduq_joy"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]; M = 16
K, Kv = maydonlar(True)
Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], bosimsiz=True, z_tub=0.0,
            z_yer=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4, Kv=Kv, bq=bq, Ss=Ss, M=[M, M], hD=hd)
H0 = m1.Yechuvchi(m1.Model(g, **base)).statsionar([np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
y = m1.Yechuvchi(m1.Model(g, quduqlar=[m1.Quduq(*q) for q in quduq_joy], **base))
y._ajratuvchi_boshlang(H0)

j, i = 20, 30                      # column of the well in aquifer 2 (aquitard 1 lies above it)
col = j * nx + i
dl = bq[0] / M
ce = 2 * Kv[0].ravel()[col] / dl
u_init = y.u[0][:, col].copy()
t, tau, H = 0.0, 0.02, [h.copy() for h in H0]
tl, qt, qb, prof = [0.0], [0.0], [0.0], {}
p_t = [5.0, 30.0, 120.0, 365.0]
bmin_min = np.inf
while t < 365.0 - 1e-9:
    tau = min(tau, 365.0 - t)
    p_next = [p for p in p_t if p > t + 1e-9]
    if p_next and t + tau > p_next[0]:
        tau = p_next[0] - t
    H, bal = y.qadam(H, t, tau)
    t += tau
    u = y.u[0][:, col]
    # flux into the aquitard at its top (downward from aquifer 1) and out of its bottom (into aquifer 2)
    qt.append(ce * (H[0][col] - u[0])); qb.append(ce * (u[-1] - H[1][col])); tl.append(t)
    bmin_min = min(bmin_min, float(np.min(H[0] - 0.0)))
    for p in p_t:
        if abs(t - p) < 1e-9:
            prof[p] = u.copy()
    tau = min(tau * 1.12, 2.0)
qt0 = ce * (H0[0][col] - u_init[0]); qb0 = ce * (u_init[-1] - H0[1][col])
qt = np.array(qt); qb = np.array(qb); qt[0], qb[0] = qt0, qb0
tl = np.array(tl)
s = [(H0[k] - H[k]).reshape(ny, nx) for k in range(3)]
tc1 = bq[0] ** 2 * Ss[0] / Kv0[0]
nat = {"ustun": [j, i], "t_c1_sut": tc1, "M": M,
       "q_top_365_m_sut": float(qt[-1]), "q_bot_365_m_sut": float(qb[-1]),
       "q_top_q_bot_farq_365_nisbiy": float((qt[-1] - qb[-1]) / qb[-1]),
       "pasayish_max_365_m": [float(x.max()) for x in s],
       "bosimsiz_qalinlik_min_m": bmin_min, "b_min_m": 1e-3}
print(json.dumps(nat, indent=1))
if not EN:
    json.dump(nat, open("natijalar/json/t10_maydonlar_profil.json", "w"), indent=1)
    # for the 3D figure (t13): head and drawdown fields at t = 365 d
    np.savez("natijalar/json/t10_maydonlar_365.npz", x=g.xc, y=g.yc,
             h=np.array([H[k].reshape(ny, nx) for k in range(3)]), s=np.array(s))

# ---- figures: common style (vositalar/q1_uslub.py), 600 dpi PNG + vector PDF
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from vositalar import q1_uslub as U
U.qollash()
L = (lambda en, uz: en if EN else uz)
H_ = (lambda k: f"({k})")   # as in the article captions: (a), (b)
ext = [0, 2000, 0, 1000]


def quduqlar(a):
    for (k, jj, ii, Q) in quduq_joy:
        a.plot(g.xc[ii], g.yc[jj], "^" if k == 1 else "o", mfc="white", mec=U.MATN, ms=4, mew=.6, label="_q")


# --- figure A: K fields
fig, ax = plt.subplots(3, 2, figsize=(U.W2, 5.3), sharex=True, sharey=True)
pan = [(K[0], r"$K_1$", False), (K[1], r"$K_2$", False), (K[2], r"$K_3$", False),
       (Kv[0], r"$K'_1$", True), (Kv[1], r"$K'_2$", True)]
for n, (a, (F, sym, lg)) in enumerate(zip(ax.ravel(), pan)):
    F = np.broadcast_to(F, (ny, nx))
    im = a.imshow(np.log10(F) if lg else F, origin="lower", extent=ext, cmap="q1_ketma", aspect="equal")
    cb = fig.colorbar(im, ax=a, shrink=.85, pad=.02); cb.outline.set_linewidth(.5)
    cb.set_label((r"$\lg$ " + sym if lg else sym) + L(", m/d", ", m/sut"))
    U.harf(a, H_("abcde"[n]), x=0, y=1.04, ha="left")
    quduqlar(a)
    if not EN:
        U.nuqta_vergul(cb.ax, x=False)
ax[2, 1].axis("off")
ax[2, 1].text(0.02, 0.6, L("wells: triangles, aquifer 2;\ncircles, aquifer 3", "quduqlar: uchburchak, 2-qatlam;\ndoira, 3-qatlam"), fontsize=8, transform=ax[2, 1].transAxes)
for a in ax[:, 0]: a.set_ylabel(r"$y$, m")
for a in ax[-1]: a.set_xlabel(r"$x$, m")
ax[1, 1].set_xlabel(r"$x$, m"); ax[1, 1].xaxis.set_tick_params(labelbottom=True)
U.saqlash(fig, f"natijalar/2D/t10_K_maydonlar{'_en' if EN else ''}.png")
# --- figure B: drawdown maps
fig, ax = plt.subplots(1, 3, figsize=(U.W2, 1.9), sharey=True)
for k, a in enumerate(ax):
    im = a.contourf(g.xc, g.yc, s[k], levels=15, cmap="q1_ketma")
    cl = a.contour(g.xc, g.yc, s[k], levels=6, colors=U.MATN, linewidths=.4)
    cb = fig.colorbar(im, ax=a, shrink=.9, pad=.02, orientation="horizontal", aspect=25)
    cb.set_label(r"$s_%d$, m" % (k + 1)); cb.outline.set_linewidth(.5)
    cb.ax.xaxis.set_major_locator(plt.MaxNLocator(4))
    a.set_title(L(f"aquifer {k + 1}", f"{k + 1}-qatlam"), loc="left", pad=3); U.harf(a, H_("abc"[k]))
    a.set_aspect("equal"); a.set_xlabel(r"$x$, m"); a.set_xticks([0, 1000, 2000])
    if not EN:
        U.nuqta_vergul(cb.ax)
ax[0].set_ylabel(r"$y$, m")
U.saqlash(fig, f"natijalar/2D/t10_pasayish_xarita{'_en' if EN else ''}.png")
# --- figure C: profile and fluxes inside the aquitard
fig, ax = plt.subplots(1, 2, figsize=(U.W2, 2.8))
z = np.r_[0.0, (np.arange(M) + 0.5) / M, 1.0]
for p, c, mk in zip(p_t, U.ketma(4), "os^d"):
    # elastic storage: drawdown inside the aquitard
    ax[0].plot(u_init - prof[p], z[1:-1], color=c, marker=mk, ms=2.5, lw=1,
               label=(r"$t=%g$ d" if EN else r"$t=%g$ sut") % p + "\n" + r"($t/t_{c,1}=%s$)" % (("%.3f" % (p / tc1)) if EN else ("%.3f" % (p / tc1)).replace(".", "{,}")))
ax[0].invert_yaxis(); ax[0].set_xlabel(r"$u_1(\zeta,0)-u_1(\zeta,t)$, m"); ax[0].set_ylabel(r"$\zeta/b'_1$")
ax[0].set_title(L("drawdown inside aquitard 1 above the well", "quduq ustidagi 1-ajratuvchi ichida"), loc="left", pad=3)
U.harf(ax[0], H_("a"))
ax[0].legend(fontsize=7, loc="upper right", handlelength=1.8, labelspacing=.3)
ax[1].plot(tl[1:], qt[1:] * 1e3, color=U.KOK, ls="-", label=L("$q^{+}_1$ (top face)", "$q^{+}_1$ (yuqori chegara)"))
ax[1].plot(tl[1:], qb[1:] * 1e3, color=U.TOQ_SARIQ, ls="--", label=L("$q^{-}_1$ (bottom face)", "$q^{-}_1$ (pastki chegara)"))
ax[1].set_xscale("log"); ax[1].set_xlabel(L(r"$t$, d", r"$t$, sut")); ax[1].set_ylabel(L("downward flux, mm/d", "pastga oqim, mm/sut"))
ax[1].set_title(L("fluxes at the two faces", "ikki chegaradagi oqimlar"), loc="left", pad=3); U.harf(ax[1], H_("b"))
ax[1].legend(fontsize=7.5, loc="upper right")
if not EN:
    U.nuqta_vergul(*ax)
U.saqlash(fig, f"natijalar/grafiklar/t10_ajratuvchi_profil{'_en' if EN else ''}.png")
