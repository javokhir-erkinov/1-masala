"""Experiment 15: sensitivity of the results of experiment 12 to the prescribed-head boundaries.
Variants: (1) base (experiment 12); (2) western and eastern boundaries moved 1 km and (3) 3 km farther away
(additional cells grow from 25 m by factor 1.2, properties are extended with the edge values,
boundary heads are unchanged, i.e. the river and canal stages are the same, only farther away);
(4) all prescribed heads 0.5 m higher, (5) 0.5 m lower (land surface unchanged, so evaporation changes).
Every variant is run with (M=16) and without (M=0) aquitard storage.
Run: python tajribalar/t15_chegara_sezgirlik.py"""
import os as _os
_os.makedirs('natijalar/json', exist_ok=True)
import json, os, time
import numpy as np
import masala1 as m1

src = open(os.path.join(os.path.dirname(__file__), "t5_geterogen.py")).read().split("\nnat, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g5, maydonlar, quduq_joy, nx, ny, Lx = t5["g"], t5["maydonlar"], t5["quduq_joy"], t5["nx"], t5["ny"], t5["Lx"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]
K5, Kv5 = maydonlar(True)
Kv5 = [Kv5[0] / 1e-3 * Kv0[0], Kv5[1] / 5e-4 * Kv0[1]]
P = {"oyna": (26, 56), "quduq_762": (20, 30), "quduq_1262": (20, 50), "chekka": (32, 10)}
# boundary heads of the base variant (west, east) for every aquifer
hL, hR = [18.0, 17.0, 16.5], [16.0, 15.5, 15.0]


def qoshimcha(L):
    d, s = [], 0.0
    while s < L:
        d.append(25.0 * 1.2 ** (len(d) + 1)); s += d[-1]
    return d[::-1]


def variant(L_ext, dh):
    pad = qoshimcha(L_ext) if L_ext > 0 else []
    p = len(pad)
    dx = np.array(pad + list(g5.dx) + pad[::-1])
    g = m1.Tor(dx, g5.dy, x0=-sum(pad))
    ed = lambda a: np.pad(np.broadcast_to(a, (ny, nx)), ((0, 0), (p, p)), mode="edge")
    K = [ed(k) for k in K5]; Kv = [ed(k) for k in Kv5]
    X = np.broadcast_to(g.xc, (ny, g.nx))
    hd = []
    for k in range(3):
        h = np.where(X < Lx / 2, hL[k], hR[k]) + dh
        hd.append(np.where((np.arange(g.nx) == 0) | (np.arange(g.nx) == g.nx - 1), h, np.nan))
    quduqlar = [m1.Quduq(k, j, i + p, Q) for (k, j, i, Q) in quduq_joy]
    return g, K, Kv, hd, quduqlar, p


def hisob(g, K, Kv, hd, quduqlar, p, M):
    """Drawdown = run without wells minus run with wells (both from the same initial state).
    In this way any drift of a not fully steady initial state does not enter the drawdown."""
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], bosimsiz=True, z_tub=0.0,
                z_yer=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4, Kv=Kv, bq=bq, Ss=Ss, M=[M, M], hD=hd)
    # Initial state: starting statsionar() directly from a uniform guess on the extended domain
    # converges to a spurious solution (water table below all boundaries). Therefore first a 100-year transient
    # run without wells, then refinement with statsionar(). The steady state does not depend on aquitard storage.
    ys = m1.Yechuvchi(m1.Model(g, **{**base, "M": [0, 0]}))
    H0 = ys.statsionar([np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    H0 = ys.hisob(H0, 36500.0, 1.0, 1.2, tau_max=200.0)[0]
    H0 = ys.statsionar(H0)
    kuz = [(0, j, i + p) for (j, i) in P.values()]
    natija = []
    for qq in ([], quduqlar):
        y = m1.Yechuvchi(m1.Model(g, quduqlar=qq, **base))
        if M:
            y._ajratuvchi_boshlang(H0)
        H, tl, o, bals = y.hisob([h.copy() for h in H0], 365.0, 0.02, 1.12, tau_max=2.0, kuzat=kuz)
        natija.append((H, np.asarray(tl), np.asarray(o), float(max(abs(y.balans_xatosi(b)[1]) for b in bals))))
    (H_0, tl_0, o_0, b_0), (H_q, tl, o_q, b_q) = natija
    assert len(tl_0) == len(tl) and np.allclose(tl_0, tl)
    s1 = (H_0[0] - H_q[0]).reshape(ny, g.nx)[:, p:p + nx]
    s_t = {k: (o_0[:, n] - o_q[:, n]) for n, k in enumerate(P)}
    dreyf = float(np.abs(o_0[-1] - o_0[0]).max())
    return tl, s_t, s1, max(b_0, b_q), dreyf


def yetish(tl, s, d):
    k = np.argmax(s >= d)
    if s[k] < d:
        return None
    return float(tl[0]) if k == 0 else float(np.interp(d, [s[k - 1], s[k]], [tl[k - 1], tl[k]]))


V = {"asos": (0, 0.0), "uzoq_1km": (1000, 0.0), "uzoq_3km": (3000, 0.0), "napor_+0.5": (0, 0.5), "napor_-0.5": (0, -0.5)}
nat = {}
for nom, (Le, dh) in V.items():
    t0 = time.time()
    a = variant(Le, dh)
    tl1, st1, s1, b1, d1 = hisob(*a, 16)
    tl0, st0, s0, b0, d0 = hisob(*a, 0)
    r = {"qoshimcha_yacheyka_har_tomonda": a[5], "balans_nisbiy_max": max(b1, b0),
         "quduqsiz_sath_dreyfi_kuzatuv_nuqtalarida_max_m": max(d1, d0), "nuqtalar": {}}
    for k in P:
        x, y_ = st1[k], st0[k]
        t1, t0_ = yetish(tl1, x, 0.01), yetish(tl0, y_, 0.01)
        r["nuqtalar"][k] = {"s_365_sigimli_m": float(x[-1]), "s_365_sigimsiz_m": float(y_[-1]),
                            "kamayish_365_nisbiy": float((y_[-1] - x[-1]) / y_[-1]) if y_[-1] > 0 else None,
                            "t_1sm_sigimli": t1, "t_1sm_sigimsiz": t0_,
                            "t_1sm_nisbat": (t1 / t0_) if (t1 and t0_) else None}
    d = s0 - s1
    r["farq_365_max_m"] = float(d.max()); r["s1_365_max_sigimli"] = float(s1.max())
    r["vaqt_s"] = round(time.time() - t0)
    nat[nom] = r
    print(nom, json.dumps(r), flush=True)
json.dump(nat, open("natijalar/json/t15_chegara_sezgirlik.json", "w"), indent=1)
