"""A4 of the criteria stage: the bounds and the rule constant of the bounds stage in a domain with a boundary
(configs/criteria.json, a4_bounded; library experiments/criteria/bounded.py).

Items 1-10 of the plan of this stage. Items 1-4, 7, 9, 10(a) and the self-check run in the main process; the searches and
random tests (items 5, 6, 8, 10(b)) run in a process pool (free cores minus one, OMP_NUM_THREADS = 1). The
self-check of item 5 runs before the search; a relative difference above 1 % stops the script.

Usage: python experiments/criteria/a4_bounded.py [--repro]
  --repro: items 1-4, 7, 9, 10(a) again, and a seed-chosen subset of the stored evaluations of items 5, 6, 8,
           10(b) recomputed (a4_bounded_subset.json -> a4_bounded_repro.json).
"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter

import criteria_common as K
import bounded as BD

CFG = K.CFG["a4_bounded"]
EXP = K.CFG["expected"]["A4"]
FOURPI = BD.FOURPI
LOG10E = 1.0 / np.log(10.0)


# ------------------------------------------------------------------ item 1
def item1():
    c1 = CFG["item1"]
    out = dict(C8=BD.C8, C9=BD.C9, C9p=BD.C9P, CV=BD.CV, J=BD.JJ, K={}, theta={}, N_for_tol={})
    for N in c1["N"]:
        kv, th = BD.kappa(N, precise=True)
        out["K"][str(N)] = kv
        out["theta"][str(N)] = th
    for tol in c1["tol"]:
        lo, hi = c1["N_search"]
        f = lambda n: BD.kappa(n)[0] / (2 * n) - tol
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if f(mid) <= 0:
                hi = mid
            else:
                lo = mid
        out["N_for_tol"][str(tol)] = int(hi)
        out.setdefault("K_over_2N_at_N", {})[str(tol)] = BD.kappa(hi, precise=True)[0] / (2 * hi)
    out["K101_over_202_pct"] = 100 * out["K"]["101"] / 202
    return out


# ------------------------------------------------------------------ heat-kernel quantities (items 2, 3, 10a)
def make_point(pt):
    if pt["shape"] == "circle":
        return BD.Circle(pt["R"])
    return BD.Rect(pt["a"], pt["b"], pt["bc"])


def h_th(dom, x, tau):
    """h = 4 pi tau H(x, x, tau) and tau h'."""
    tau = np.atleast_1d(np.asarray(tau, float))
    if dom.kind == "circle":
        H, dH = dom.heat_centre(tau)
    else:
        H, dH = dom.heat(x, tau)
    h = FOURPI * tau * H
    return h, h + FOURPI * tau ** 2 * dH


def sup_golden(fun, lt, iters):
    """Largest fun on the ln tau grid lt, refined by golden-section search between the neighbours."""
    v = fun(lt)
    i = int(np.argmax(v))
    lo, hi = lt[max(i - 1, 0)], lt[min(i + 1, lt.size - 1)]
    x, fx = K.golden_max(lambda q: float(fun(np.array([q]))[0]), lo, hi, iters)
    return (fx, x) if fx >= v[i] else (float(v[i]), float(lt[i]))


def item2():
    c2 = CFG["item2"]
    out, curves = {}, {}
    for pt in c2["points"]:
        dom = make_point(pt)
        x = np.array(pt["x"], float)
        d = pt["d"]
        hi = max(100 * d * d, 50.0 / dom.sigma1)
        lt = np.linspace(np.log(1e-5 * d * d), np.log(hi), c2["n_tau"])
        sp = lambda q: np.abs(h_th(dom, x, np.exp(q))[1]) / 6.0
        tm = lambda q: np.abs(np.subtract(*h_th(dom, x, np.exp(q))))
        s_val, s_lt = sup_golden(sp, lt, 60)
        t_val, t_lt = sup_golden(tm, lt, 60)
        rec = dict(space=s_val, tau_space_over_d2=float(np.exp(s_lt)) / d ** 2, time=t_val,
                   tau_time_over_d2=float(np.exp(t_lt)) / d ** 2, tau_hi=hi, d=d)
        if pt["id"] == "partial_26":
            c, tc = BD.c_of_x(dom, x, tau_lo=1e-8, tau_hi=1e3)
            rec.update(c=c, tau_c=tc, space_over_c=s_val / c, time_over_c=t_val / c,
                       space_over_c_vs_013999=s_val / c - 0.13999, time_over_c_vs_4_over_e=t_val / c - 4 / np.e)
        else:
            sel = lt[::4]
            curves[pt["id"]] = dict(tau_over_d2=(np.exp(sel) / d ** 2).tolist(), abs_tau_hprime_over_6=sp(sel).tolist())
        out[pt["id"]] = rec
    return out, curves


def item3():
    c3 = CFG["item3"]
    dom = BD.Circle(1.0)
    lam = np.concatenate([[0.0], np.logspace(np.log10(c3["lambda"]["range"][0]), np.log10(c3["lambda"]["range"][1]),
                                             c3["lambda"]["n"])])
    tau = np.logspace(-5, 3, 2401)
    ed = tau
    yq = 0.5 * (ed[1:] - ed[:-1])[:, None] * BD.GLX[None, :] + 0.5 * (ed[1:] + ed[:-1])[:, None]
    wq = 0.5 * (ed[1:] - ed[:-1])[:, None] * BD.GLW[None, :]
    hq, _ = h_th(dom, None, yq.ravel())
    hq = hq.reshape(yq.shape)
    hg, thg = h_th(dom, None, tau)
    nl = lam.size
    beta = np.zeros((nl, tau.size))
    for i0 in range(0, nl, 100):
        L = lam[i0:i0 + 100]
        integ = ((1 - hq)[None] * np.exp(-L[:, None, None] * yq[None]) / yq[None] * wq[None]).sum(-1)
        beta[i0:i0 + 100, 1:] = np.cumsum(integ, axis=1)
    g = np.exp(-lam[:, None] * tau[None]) * np.abs(thg[None] - lam[:, None] * tau[None] * hg[None]) / 6.0

    def h_at(tt):
        return h_th(dom, None, tt)

    def tau_min_of(level):
        """tau_min per lambda: bisection of beta(tau) = level inside the grid interval (8-point Gauss-Legendre)."""
        res = np.full(nl, np.nan)
        k = np.argmax(beta >= level, axis=1)
        ok = (beta >= level).any(axis=1) & (k > 0)
        idx = np.nonzero(ok)[0]
        if idx.size == 0:
            return res
        a = tau[k[idx] - 1]
        b0 = beta[idx, k[idx] - 1]
        lo, hi = np.log(a), np.log(tau[k[idx]])
        L = lam[idx]
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            tm = np.exp(mid)
            yy = 0.5 * (tm - a)[:, None] * BD.GLX[None, :] + 0.5 * (tm + a)[:, None]
            ww = 0.5 * (tm - a)[:, None] * BD.GLW[None, :]
            hh = h_at(yy.ravel())[0].reshape(yy.shape)
            val = b0 + ((1 - hh) * np.exp(-L[:, None] * yy) / yy * ww).sum(-1)
            up = val >= level
            hi = np.where(up, mid, hi)
            lo = np.where(up, lo, mid)
        res[idx] = np.exp(0.5 * (lo + hi))
        return res

    def C_of(level, refine=True):
        tmin = tau_min_of(level)
        Cs = np.full(nl, np.nan)
        for q in range(nl):
            tq = tmin[q]
            if not np.isfinite(tq):
                continue
            L = lam[q]
            sel = tau > tq
            cand = np.concatenate([[tq], tau[sel]])
            hh, th = h_at(cand)
            gv = np.exp(-L * cand) * np.abs(th - L * cand * hh) / 6.0 * tq / cand
            i = int(np.argmax(gv))
            best = float(gv[i])
            if refine:
                lo = np.log(cand[max(i - 1, 0)])
                hi = np.log(cand[min(i + 1, cand.size - 1)])

                def f(lt):
                    tt = np.exp(lt)
                    h1, t1 = h_at([tt])
                    return float(np.exp(-L * tt) * abs(t1[0] - L * tt * h1[0]) / 6.0 * tq / tt)
                x, fx = K.golden_max(f, lo, hi, 40)
                best = max(best, fx)
            Cs[q] = best
        return tmin, Cs

    out = dict(lam=lam.tolist(), levels={}, figure={})
    for lev in c3["levels"]:
        tmin, Cs = C_of(lev)
        q = int(np.nanargmax(Cs))
        out["levels"][str(lev)] = dict(C_max_lambda=float(Cs[q]), lambda_at_max=float(lam[q]),
                                       lambdaR2_at_max=float(lam[q]), C_lambda0=float(Cs[0]),
                                       tau_min_lambda0=float(tmin[0]), n_lambda_no_tau_min=int(np.isnan(Cs).sum()),
                                       sup_g_of_lambdas_without_tau_min=(float(np.nanmax(np.where(np.isnan(Cs)[:, None], g, np.nan)))
                                                                         if np.isnan(Cs).any() else None))
    figl = [10 ** (-4 + k / 4) for k in range(13)]
    for lev in figl:
        _, Cs = C_of(lev, refine=False)
        out["figure"][f"{lev:.6g}"] = dict(C_max_lambda=float(np.nanmax(Cs)) if np.isfinite(Cs).any() else None,
                                           C_lambda0=float(Cs[0]) if np.isfinite(Cs[0]) else None)
    sp = lambda q: np.abs(h_th(dom, None, np.exp(q))[1]) / 6.0
    out["unconditional_sup_g_lambda0"] = sup_golden(sp, np.log(tau), 60)[0]
    return out


def item10a():
    c = CFG["item10"]["a"]
    pts = {p["id"]: p for p in CFG["item2"]["points"]}
    out = {}
    for pid in c["points"]:
        pt = pts[pid]
        dom = make_point(pt)
        x = np.array(pt["x"], float)
        d = pt["d"]
        ed = d * d * np.logspace(-6, 0, 3001)
        yq = 0.5 * (ed[1:] - ed[:-1])[:, None] * BD.GLX[None, :] + 0.5 * (ed[1:] + ed[:-1])[:, None]
        wq = 0.5 * (ed[1:] - ed[:-1])[:, None] * BD.GLW[None, :]
        hq = h_th(dom, x, yq.ravel())[0].reshape(yq.shape)
        cum = np.concatenate([[0.0], np.cumsum(((1 - hq) / yq * wq).sum(-1))])

        def beta_at(tt):
            k = int(np.searchsorted(ed, tt) - 1)
            a = ed[k]
            yy = 0.5 * (tt - a) * BD.GLX + 0.5 * (tt + a)
            ww = 0.5 * (tt - a) * BD.GLW
            return cum[k] + float(((1 - h_th(dom, x, yy)[0]) / yy * ww).sum())
        k = int(np.argmax(cum >= c["level"]))
        lo, hi = np.log(ed[k - 1]), np.log(ed[k])
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if beta_at(np.exp(mid)) >= c["level"]:
                hi = mid
            else:
                lo = mid
        rec = dict(tau_over_d2_at_level=float(np.exp(0.5 * (lo + hi))) / d ** 2)
        for at in c["at"]:
            rec[f"beta_pct_at_{at}"] = 100 * beta_at(at * d * d)
        out[pid] = rec
    return out


# ------------------------------------------------------------------ item 4
def item4():
    c4 = CFG["item4"]
    dom = BD.Circle(c4["R_m"])
    up, lo = c4["upper"], c4["lower"]
    aq = [dict(pos=("top", up["outer_face"] if up["outer_face"] == "closed" else "const"), G=up["K_m_d"] / up["b_m"],
               Sp=up["Ss_1_m"] * up["b_m"], M=1),
          dict(pos=("bottom", "const" if lo["outer_face"] == "zero drawdown" else "closed"), G=lo["K_m_d"] / lo["b_m"],
               Sp=lo["Ss_1_m"] * lo["b_m"], M=1)]
    sysd = BD.Sys([c4["T_m2_d"]], [c4["S"]], aq, 0)
    x0 = np.zeros(2)
    tmin = BD.t_at_boundary_effect(sysd, dom, x0, 0.005, 1e-2, 1e5, n_scan=80, iters=60)
    f = BD.Functional(dom, x0, x0)
    out = dict(t_min_d=tmin, boundary_effect_at_t_min=float(BD.boundary_effect(sysd, dom, x0, [tmin])[0]),
               n_modes=f.n_modes, sigma_top=f.sigma_top, M={})
    for M in c4["M"]:
        for a in aq:
            a["M"] = M
        e = float(BD.space_error(sysd, [f], [tmin])[0, 0, 0])
        e24 = float(BD.space_error(sysd, [f], [tmin], n=BD.N_CHECK)[0, 0, 0])

        def F(p):
            nt, nn = p.shape
            P = p.reshape(-1)
            lam = sysd.A(P, "exact")[:, 0, 0]
            lamM = sysd.A(P, "discrete")[:, 0, 0]
            return ((np.log(lam / lamM) + dom.g4reg(None, lamM) - dom.g4reg(None, lam)) / P).reshape(nt, nn)
        ec = float(BD.C.invert(F, np.array([tmin]), BD.N_TALBOT)[0])
        f2 = BD.Functional(dom, x0, x0, top_factor=4.0)
        e2 = float(BD.space_error(sysd, [f2], [tmin])[0, 0, 0])
        rec = dict(eps_d=sysd.eps, error_pct=100 * abs(e), error_signed=e, closed_form=ec,
                   closed_form_rel_diff=abs(e - ec) / abs(ec), talbot24_rel_diff=abs(e24 - e) / abs(e),
                   modes_x4_rel_diff=abs(e2 - e) / abs(e))
        for C in c4["C"]:
            rec[f"C{C}_eps_over_tmin_pct"] = 100 * C * sysd.eps / tmin
        rec["L13c_error_above_0.0613_eps_over_tmin"] = bool(abs(e) > 0.0613 * sysd.eps / tmin)
        out["M"][str(M)] = rec
    return out


# ------------------------------------------------------------------ systems of item 5 (also items 6, 10b)
RG = dict(T=(-2.0, 2.0), S=(-6.0, 0.0), G=(-3.0, 3.0), Sp=(-6.0, 2.0))
RG_DEC = dict(G=(-7.0, -3.0), Sp=(-9.0, -5.0))


def draw_struct(rng):
    redraw = 0
    while True:
        N = int(rng.integers(1, 4))
        M = int(rng.integers(1, 6))
        top = None if rng.random() >= 0.8 else ("closed" if rng.random() < 0.5 else "const")
        bot = None if rng.random() >= 0.8 else ("closed" if rng.random() < 0.5 else "const")
        j = int(rng.integers(0, N))
        if N > 1 or top or bot:
            return dict(N=N, M=M, top=top, bot=bot, j=j), redraw
        redraw += 1


def n_aquitards(st):
    return st["N"] - 1 + (st["top"] is not None) + (st["bot"] is not None)


def draw_params(rng, st, decoupled=False):
    na = n_aquitards(st)
    rg = dict(RG, **RG_DEC) if decoupled else RG
    return dict(logT=rng.uniform(*RG["T"], st["N"] - 1), logS=rng.uniform(*RG["S"], st["N"]),
                logG=rng.uniform(*rg["G"], na), logSp=rng.uniform(*rg["Sp"], na), decoupled=bool(decoupled))


def perturb(rng, pr, s):
    rg = dict(RG, **RG_DEC) if pr["decoupled"] else RG
    out = dict(decoupled=pr["decoupled"])
    for key, r in (("logT", "T"), ("logS", "S"), ("logG", "G"), ("logSp", "Sp")):
        v = np.asarray(pr[key], float)
        out[key] = np.clip(v + s * rng.standard_normal(v.size) * LOG10E, *rg[r])
    return out


def build(st, pr):
    T = np.concatenate([[1.0], 10 ** np.asarray(pr["logT"], float)])
    S = 10 ** np.asarray(pr["logS"], float)
    G = 10 ** np.asarray(pr["logG"], float)
    Sp = 10 ** np.asarray(pr["logSp"], float)
    aq, k = [], 0
    for i in range(st["N"] - 1):
        aq.append(dict(pos=("between", i), G=G[k], Sp=Sp[k], M=st["M"]))
        k += 1
    if st["top"]:
        aq.append(dict(pos=("top", st["top"]), G=G[k], Sp=Sp[k], M=st["M"]))
        k += 1
    if st["bot"]:
        aq.append(dict(pos=("bottom", st["bot"]), G=G[k], Sp=Sp[k], M=st["M"]))
        k += 1
    return BD.Sys(T, S, aq, st["j"])


def sys_json(st, pr):
    return dict(struct=st, params={k: (np.asarray(v).tolist() if k != "decoupled" else v) for k, v in pr.items()})


# ------------------------------------------------------------------ item 5
SHAPES = {s["id"]: s for s in CFG["item5"]["shapes"]}


def shape_setup(sh, top_factor=1.0):
    if sh["shape"] == "circle":
        dom = BD.Circle(sh["R"])
        x0 = np.array(sh["x0"], float)
        pts = [x0] + [np.array([r, 0.0]) for r in np.linspace(0.05, 0.95, 8)]
    else:
        dom = BD.Rect(sh["a"], sh["b"], sh["bc"], cls=sh["class"])
        x0 = np.array(sh["x0"], float)
        pts = [x0]
    funcs = [BD.Functional(dom, p, x0, top_factor=top_factor) for p in pts]
    if sh["class"] == "dirichlet":
        c, tc = 1.0, None
    else:
        c, tc = BD.c_of_x(dom, x0, tau_lo=1e-8, tau_hi=1e3)
    return dict(dom=dom, x0=x0, pts=pts, funcs=funcs, c=c, tau_c=tc)


def eval_uncond(S5, sysd, n=BD.N_TALBOT):
    dom, funcs, c = S5["dom"], S5["funcs"], S5["c"]
    eps, ts = sysd.eps, sysd.ts
    lo, hi = 1e-3, 100.0 / dom.sigma0
    npt = max(14, int(np.ceil(4 * np.log10(hi / lo))) + 1)
    t = ts * np.logspace(np.log10(lo), np.log10(hi), npt)
    t = t[eps / t >= BD.EPS_T_MIN]
    if t.size == 0:
        return -np.inf, dict(reason="eps/t below 1e-5 at all times")
    e = BD.space_error(sysd, funcs, t, n=n)
    q = np.abs(e) * t[None, None, :] / eps / c
    fi, ai, ti = np.unravel_index(int(np.argmax(q)), q.shape)
    best = (float(q[fi, ai, ti]), int(fi), int(ai), float(t[ti]))
    tr = t[ti] * np.array([0.6, 0.8, 1.25, 1.6])
    tr = tr[eps / tr >= BD.EPS_T_MIN]
    if tr.size:
        e2 = BD.space_error(sysd, funcs, tr, n=n)
        q2 = np.abs(e2) * tr[None, None, :] / eps / c
        f2, a2, t2 = np.unravel_index(int(np.argmax(q2)), q2.shape)
        if q2[f2, a2, t2] > best[0]:
            best = (float(q2[f2, a2, t2]), int(f2), int(a2), float(tr[t2]))
    return best[0], dict(point=best[1], aquifer=best[2], t=best[3], t_over_ts=best[3] / ts, eps=eps,
                         eps_over_t=eps / best[3])


def eval_cond(S5, sysd, n=BD.N_TALBOT):
    dom, funcs, x0 = S5["dom"], S5["funcs"], S5["x0"]
    eps, ts = sysd.eps, sysd.ts
    tmin = BD.t_at_boundary_effect(sysd, dom, x0, 0.005, 1e-4 * ts, 100.0 * ts / dom.sigma0, n_scan=60,
                                   iters=50)
    if tmin is None:
        return -np.inf, dict(reason="boundary effect never reaches 0.5 % U", admitted=False)
    t = tmin * np.logspace(0, 1, 9)
    t = t[eps / t >= BD.EPS_T_MIN]
    if t.size == 0:
        return -np.inf, dict(reason="eps/t below 1e-5", admitted=True, t_min=tmin)
    e = BD.space_error(sysd, funcs, t, n=n)
    q = np.abs(e) * tmin / eps
    fi, ai, ti = np.unravel_index(int(np.argmax(q)), q.shape)
    best = (float(q[fi, ai, ti]), int(fi), int(ai), float(t[ti]))
    tr = np.clip(t[ti] * np.array([0.6, 0.8, 1.25, 1.6]), tmin, 10 * tmin)
    tr = tr[eps / tr >= BD.EPS_T_MIN]
    if tr.size:
        e2 = BD.space_error(sysd, funcs, tr, n=n)
        q2 = np.abs(e2) * tmin / eps
        f2, a2, t2 = np.unravel_index(int(np.argmax(q2)), q2.shape)
        if q2[f2, a2, t2] > best[0]:
            best = (float(q2[f2, a2, t2]), int(f2), int(a2), float(tr[t2]))
    return best[0], dict(point=best[1], aquifer=best[2], t=best[3], t_min=tmin, t_over_tmin=best[3] / tmin,
                         eps=eps, eps_over_tmin=eps / tmin, admitted=True)


def circle_closed_check(S5, sysd, info):
    """Closed-form disc solution at the point of the maximum (independent check of the mode sum)."""
    dom = S5["dom"]
    pt = S5["pts"][info["point"]]
    r = float(np.hypot(*pt))
    i, j = info["aquifer"], sysd.j

    def g(lam):
        if r == 0.0:
            return -np.log(lam) + dom.g4reg(None, lam)
        return dom.g4_closed(r, lam)

    def F(p):
        nt, nn = p.shape
        P = p.reshape(-1)
        lam, V, Vi = BD.eigs(sysd.A(P, "exact"))
        lamM, VM, ViM = BD.eigs(sysd.A(P, "discrete"))
        v = (VM[:, i, :] * ViM[:, :, j] * g(lamM)).sum(-1) - (V[:, i, :] * Vi[:, :, j] * g(lam)).sum(-1)
        return (v / P).reshape(nt, nn)
    ec = float(BD.C.invert(F, np.array([info["t"]]), BD.N_TALBOT)[0])
    em = float(BD.space_error(sysd, [S5["funcs"][info["point"]]], [info["t"]])[0, i, 0])
    return dict(mode_sum=em, closed_form=ec, rel_diff=abs(em - ec) / max(abs(ec), 1e-300))


def closed_time_error(dom, sysd, r, t, taus, i):
    """Time error with the closed-form disc Green's function (well at the centre): Bromwich integral of
    prod(1 - z tau_k)^-1 F_M(z) on Re z = min(1/t, 0.5/tau_max) minus the Talbot value of F_M at t."""
    j = sysd.j

    def g(lam):
        if r == 0.0:
            return -np.log(lam) + dom.g4reg(None, lam)
        return dom.g4_closed(r, lam)

    def Fhat(z):
        lamM, VM, ViM = BD.eigs(sysd.A(z, "discrete"))
        return (VM[:, i, :] * ViM[:, :, j] * g(lamM)).sum(-1) / z
    c = min(1.0 / t, 0.5 / taus.max())
    e1 = np.linspace(0.0, c, 5)
    e2 = np.exp(np.arange(np.log(c), np.log(c) + 40 + 1e-12, 0.05))
    y, wy = BD.gl_panels(np.concatenate([e1, e2[1:]]))
    z = c + 1j * y
    Kz = np.exp(-np.log(1.0 - z[:, None] * taus[None, :]).sum(-1))
    s_tau = (wy * (Kz * Fhat(z)).real).sum() / np.pi

    def F(p):
        nt, nn = p.shape
        return Fhat(p.reshape(-1)).reshape(nt, nn)
    return float(s_tau - BD.C.invert(F, np.array([t]), BD.N_TALBOT)[0])


VAL_SEED = 17111


def validation_circle():
    """Check of the method, added to the plan before the run (not a result of this stage): mode sum of the
    space error (r = 0, 0.5, 0.95) and of the time error (r = 0, 0.5) against the closed-form disc solution,
    unit disc, head given on the circle, well at the centre; 12 random systems of item 5 (seed VAL_SEED)."""
    dom = BD.Circle(1.0)
    rng = np.random.default_rng(np.random.SeedSequence([VAL_SEED, 0]))
    x0 = np.zeros(2)
    sp, tm = [], []
    for _ in range(12):
        st, _ = draw_struct(rng)
        pr = draw_params(rng, st)
        sysd = build(st, pr)
        t = sysd.ts * 10 ** rng.uniform(-3, 1.2, 3)
        t = t[sysd.eps / t >= BD.EPS_T_MIN]
        for r in (0.0, 0.5, 0.95):
            S5 = dict(dom=dom, pts=[np.array([r, 0.0])], funcs=[BD.Functional(dom, [r, 0.0], x0)])
            for k in range(t.size):
                for i in range(sysd.N):
                    cc = circle_closed_check(S5, sysd, dict(point=0, aquifer=i, t=float(t[k])))
                    sp.append(abs(cc["mode_sum"] - cc["closed_form"]) * t[k] / sysd.eps)
        tt = sysd.ts * 10 ** rng.uniform(-2, 1.5)
        taus, ne, _, _, _ = draw_steps(rng, tt)
        kap = BD.kappa(ne)[0]
        for r in (0.0, 0.5):
            te = BD.time_error(sysd, [BD.Functional(dom, [r, 0.0], x0)], tt, taus)[0]
            for i in range(sysd.N):
                tc = closed_time_error(dom, sysd, r, tt, taus, i)
                tm.append(abs(te[i] - tc) / BD.bound10(sysd, 1.0, tt, ne, 0.0, i, kap=kap))
    return dict(seed=VAL_SEED, space_max_abs_diff_over_eps_over_t=float(max(sp)), space_n=len(sp),
                time_max_abs_diff_over_B10=float(max(tm)), time_n=len(tm))


def search_task(args):
    sid, mode = args
    sh = SHAPES[sid]
    k = list(SHAPES).index(sid)
    t0 = time.time()
    S5 = shape_setup(sh)
    evaluate = eval_uncond if mode == "unconditional" else eval_cond
    rng = np.random.default_rng(np.random.SeedSequence([CFG["item5"]["seed"], k, 0 if mode == "unconditional" else 1]))
    sel_rng = np.random.default_rng(np.random.SeedSequence([CFG["item5"]["seed"], k, 2 if mode == "unconditional" else 3]))
    budget = CFG["item5"]["search"]["evaluations"]
    subset_idx = set(sel_rng.choice(budget, 30, replace=False).tolist())
    conv_idx = set(sel_rng.choice(budget, 10, replace=False).tolist())
    evals, redraws, not_adm, no_valid = 0, 0, 0, 0
    best_all, cycles, subset, conv_sys = None, [], [], []

    def run(st, pr):
        nonlocal evals, not_adm, no_valid
        sysd = build(st, pr)
        v, info = evaluate(S5, sysd)
        if not np.isfinite(v):
            if info.get("admitted") is False:
                not_adm += 1
            else:
                no_valid += 1
        if evals in subset_idx:
            subset.append(dict(index=evals, value=v if np.isfinite(v) else None, **sys_json(st, pr)))
        if evals in conv_idx and np.isfinite(v):
            conv_sys.append((st, pr, v))
        evals += 1
        return v, info

    while evals < budget:
        cyc = []
        for _ in range(CFG["item5"]["search"]["start_random"]):
            if evals >= budget:
                break
            st, rd = draw_struct(rng)
            redraws += rd
            pr = draw_params(rng, st)
            v, info = run(st, pr)
            cyc.append((v, st, pr, info))
        if not cyc:
            break
        best = max(cyc, key=lambda z: z[0])
        s = 0.8
        for _ in range(CFG["item5"]["search"]["steps"]):
            if evals >= budget:
                break
            pr2 = perturb(rng, best[2], s)
            v, info = run(best[1], pr2)
            if v > best[0]:
                best = (v, best[1], pr2, info)
            else:
                s = max(0.05, s * 0.96)
        cycles.append(float(best[0]) if np.isfinite(best[0]) else None)
        if best_all is None or best[0] > best_all[0]:
            best_all = best
    res = dict(shape=sid, mode=mode, evaluations=evals, struct_redraws=redraws, not_admitted=not_adm,
               no_valid_times=no_valid, c=S5["c"], tau_c=S5["tau_c"], cycles_best=cycles,
               n_modes=[f.n_modes for f in S5["funcs"]], n_nodes=[int(f.nodes.size) for f in S5["funcs"]])
    if best_all is not None and np.isfinite(best_all[0]):
        v, st, pr, info = best_all
        sysd = build(st, pr)
        res.update(best=v, best_info=info, best_system=sys_json(st, pr))
        v24, _ = evaluate(S5, sysd, n=BD.N_CHECK)
        res["best_talbot24_rel_diff"] = abs(v24 - v) / v
        S5b = shape_setup(sh, top_factor=4.0 if sh["shape"] == "circle" else 2.0)
        vb, _ = evaluate(S5b, sysd)
        res["best_modes_doubled_rel_diff"] = abs(vb - v) / v
        if sh["shape"] == "circle":
            res["best_closed_form_check"] = circle_closed_check(S5, sysd, info)
        cv = []
        for st2, pr2, v2 in conv_sys:
            vb2, _ = evaluate(S5b, build(st2, pr2))
            cv.append(abs(vb2 - v2) / v2)
        res["random_modes_doubled_rel_diff_max"] = max(cv) if cv else None
        res["random_modes_doubled_n"] = len(cv)
    res["subset"] = subset
    res["wall_s"] = time.time() - t0
    return res


def selfcheck():
    c = CFG["item5"]["selfcheck_before_search"]
    aq = [dict(pos=("top", "closed"), G=5e4, Sp=1e6, M=1)]
    sysd = BD.Sys([1.0], [1.0], aq, 0)
    cases = [("circle", BD.Circle(1.0), [0.0, 0.0], 1.0), ("sq2", BD.Rect(2, 2, "DDDD"), [1.0, 1.0], 1.0),
             ("sq4_11", BD.Rect(4, 4, "DDDD"), [1.0, 1.0], 1.0)]
    out, ok = {}, True
    for (name, dom, x0, d), eb, es in zip(cases, c["expected_boundary_effect_pct"], c["expected_sup_e_t_over_eps"]):
        ttot = 1.0 + 1e6
        be = 100 * abs(float(BD.boundary_effect(sysd, dom, np.array(x0), [0.2 * d * d * ttot])[0]))
        f = BD.Functional(dom, x0, x0)
        tau = np.logspace(np.log10(0.02), 1, 60) * d * d
        t = tau * ttot
        t = t[sysd.eps / t <= 1e-3]
        q = np.abs(BD.space_error(sysd, [f], t)[0, 0]) * t / sysd.eps
        i = int(np.argmax(q))
        fun = lambda lt: float(np.abs(BD.space_error(sysd, [f], [np.exp(lt)])[0, 0, 0]) * np.exp(lt) / sysd.eps)
        lt, qv = K.golden_max(fun, np.log(t[max(i - 1, 0)]), np.log(t[min(i + 1, t.size - 1)]), 40)
        r1, r2 = abs(be / eb - 1), abs(qv / es - 1)
        out[name] = dict(boundary_effect_pct=be, expected_be=eb, rel_diff_be=r1, sup_e_t_over_eps=qv, expected_sup=es,
                         rel_diff_sup=r2, tau_at_sup_over_d2=float(np.exp(lt)) / ttot / d ** 2,
                         eps_over_t_at_sup=sysd.eps / float(np.exp(lt)))
        ok = ok and r1 <= c["tolerance_rel"] and r2 <= c["tolerance_rel"]
    out["passed"] = bool(ok)
    return out


# ------------------------------------------------------------------ item 6
def draw_steps(rng, t):
    c = CFG["item6"]["B10"]
    redraw = 0
    while True:
        n = int(rng.integers(c["n_steps"][0], c["n_steps"][1] + 1))
        fk = c["f"][int(rng.integers(0, len(c["f"])))]
        if fk == "random":
            s = rng.uniform(0.1, 2.0)
            tau = np.exp(s * rng.standard_normal(n))
        else:
            tau = float(fk) ** np.arange(n)
        tau = tau * t / tau.sum()
        ne = t * t / np.sum(tau ** 2)
        if ne > 2.05:
            return tau, ne, n, fk, redraw
        redraw += 1


def item6_task(args):
    cls, test, i0, i1 = args
    c6 = CFG["item6"]
    ci = ["dirichlet", "mixed", "closed"].index(cls)
    ti = ["B8", "B9", "B10"].index(test)
    rows = []
    for idx in range(i0, i1):
        rng = np.random.default_rng(np.random.SeedSequence([c6["seed"], ci, ti, idx]))
        a = rng.uniform(*c6["rectangle"]["long"])
        b = c6["rectangle"]["short"]
        if cls == "dirichlet":
            bc = "DDDD"
        elif cls == "closed":
            bc = "NNNN"
        else:
            while True:
                bc = "".join("D" if rng.random() < 0.5 else "N" for _ in range(4))
                if "D" in bc and "N" in bc:
                    break
        dom = BD.Rect(a, b, bc, cls=cls)
        x = np.array([rng.uniform(0.05 * a, 0.95 * a), rng.uniform(0.05 * b, 0.95 * b)])
        x0 = np.array([rng.uniform(0.05 * a, 0.95 * a), rng.uniform(0.05 * b, 0.95 * b)])
        st, _ = draw_struct(rng)
        pr = draw_params(rng, st)
        sysd = build(st, pr)
        f = BD.Functional(dom, x, x0)
        if cls == "dirichlet":
            c = 1.0
        else:
            c = float(np.sqrt(BD.c_of_x(dom, x)[0] * BD.c_of_x(dom, x0)[0]))
        h0 = dom.h0
        eps, ts = sysd.eps, sysd.ts
        rec = dict(index=idx, a=a, bc=bc, x=x.tolist(), x0=x0.tolist(), c=c, h0=h0, eps=eps, ts=ts,
                   n_modes=f.n_modes, **sys_json(st, pr))
        if test in ("B8", "B9"):
            t = eps * 10 ** rng.uniform(np.log10(c6[test]["t_over_eps"][0]), np.log10(c6[test]["t_over_eps"][1]), 5)
            if test == "B8":
                e = BD.space_error(sysd, [f], t)[0]
                err = np.abs(e)
            else:
                e, L = BD.space_error(sysd, [f], t, law=True)
                err = np.abs(e[0] - L[0])
            ratios, r_noh0, extra = [], [], []
            for i in range(sysd.N):
                for k in range(t.size):
                    if test == "B8":
                        bd = BD.bound8(sysd, c, eps, t[k], h0, i)
                        bn = BD.bound8(sysd, c, eps, t[k], 0.0, i)
                    else:
                        bd = BD.bound9(sysd, c, eps, t[k], h0, i)
                        bn = BD.bound9(sysd, c, eps, t[k], 0.0, i)
                    ratios.append(err[i, k] / bd)
                    r_noh0.append(err[i, k] / bn if bn > 0 else np.inf)
                    if test == "B8":
                        extra.append(err[i, k] * t[k] / (eps * c))
            ratios = np.array(ratios)
            q = int(np.argmax(ratios))
            rec.update(t=t.tolist(), ratio_max=float(ratios.max()), argmax=[q // t.size, q % t.size],
                       violations=int((ratios > 1).sum()), ratio_no_h0_max=float(np.max(r_noh0)),
                       violations_no_h0=int((np.array(r_noh0) > 1).sum()))
            if test == "B8":
                rec["sup_e_t_over_eps_c"] = float(np.max(extra))
        else:
            tq = ts * 10 ** rng.uniform(np.log10(c6["B10"]["t_over_ts"][0]), np.log10(c6["B10"]["t_over_ts"][1]), 5)
            net = [BD.network(sysd, f.nodes)]
            ratios, r_noh0, r_k1, steps = [], [], [], []
            redraws = 0
            for k in range(tq.size):
                taus, ne, n, fk, rd = draw_steps(rng, tq[k])
                redraws += rd
                err = np.abs(BD.time_error(sysd, [f], tq[k], taus, net=net)[0])
                kap = BD.kappa(ne)[0]
                for i in range(sysd.N):
                    bd = BD.bound10(sysd, c, tq[k], ne, h0, i, kap=kap)
                    ratios.append(err[i] / bd)
                    r_noh0.append(err[i] / BD.bound10(sysd, c, tq[k], ne, 0.0, i, kap=kap))
                    r_k1.append(err[i] / BD.bound10(sysd, c, tq[k], ne, h0, i, kap=1.0))
                steps.append(dict(n=n, f=fk, n_e=ne))
            ratios = np.array(ratios)
            rec.update(t=tq.tolist(), steps=steps, step_redraws=redraws, ratio_max=float(ratios.max()),
                       violations=int((ratios > 1).sum()), ratio_no_h0_max=float(np.max(r_noh0)),
                       violations_no_h0=int((np.array(r_noh0) > 1).sum()), ratio_K1_max=float(np.max(r_k1)),
                       violations_K1=int((np.array(r_k1) > 1).sum()))
        rows.append(rec)
    return dict(cls=cls, test=test, rows=rows)


def recheck_item6(rec, cls, test, top_factor=2.0, n=BD.N_TALBOT, exact=False):
    """Recompute the ratio of one stored item-6 record (modes doubled, Talbot 24, or the exact mode sum)."""
    c6 = CFG["item6"]
    ci = ["dirichlet", "mixed", "closed"].index(cls)
    ti = ["B8", "B9", "B10"].index(test)
    dom = BD.Rect(rec["a"], c6["rectangle"]["short"], rec["bc"], cls=cls)
    st = rec["struct"]
    pr = {k: (np.array(v) if k != "decoupled" else v) for k, v in rec["params"].items()}
    sysd = build(st, pr)
    f = BD.Functional(dom, rec["x"], rec["x0"], top_factor=top_factor, exact=exact)
    t = np.array(rec["t"])
    if test == "B8":
        err = np.abs(BD.space_error(sysd, [f], t, n=n)[0])
        r = max(err[i, k] / BD.bound8(sysd, rec["c"], rec["eps"], t[k], rec["h0"], i)
                for i in range(sysd.N) for k in range(t.size))
    elif test == "B9":
        e, L = BD.space_error(sysd, [f], t, law=True, n=n)
        err = np.abs(e[0] - L[0])
        r = max(err[i, k] / BD.bound9(sysd, rec["c"], rec["eps"], t[k], rec["h0"], i)
                for i in range(sysd.N) for k in range(t.size))
    else:
        rng = np.random.default_rng(np.random.SeedSequence([c6["seed"], ci, ti, rec["index"]]))
        # replay the draws of the record to get the same step sequences
        rng.uniform(*c6["rectangle"]["long"])
        if cls == "mixed":
            while True:
                bc = "".join("D" if rng.random() < 0.5 else "N" for _ in range(4))
                if "D" in bc and "N" in bc:
                    break
        rng.uniform(0, 1, 4)
        st2, _ = draw_struct(rng)
        draw_params(rng, st2)
        rng.uniform(0, 1, 5)
        net = [BD.network(sysd, f.nodes)]
        r = 0.0
        for k in range(t.size):
            taus, ne, _, _, _ = draw_steps(rng, t[k])
            err = np.abs(BD.time_error(sysd, [f], t[k], taus, net=net)[0])
            r = max(r, max(err[i] / BD.bound10(sysd, rec["c"], t[k], ne, rec["h0"], i) for i in range(sysd.N)))
    return float(r)


# ------------------------------------------------------------------ item 7
def item7():
    """c(x) at the config points. ADDED AFTER THE RESULTS: for the thick-example points also the value with
    x - 12.5 m (configs/refresh.json points_xy_m are cell centres of the 2000 m grid; the fixed-head columns i0
    and i79 have their centres at x = 12.5 and 1987.5 m, so the 1975 m domain of this stage starts at
    x = 12.5 m)."""
    out = {}
    for pt in CFG["item7"]["points"]:
        dom = BD.Rect(pt["a"], pt["b"], pt["bc"])
        c, tc = BD.c_of_x(dom, np.array(pt["x"], float), tau_lo=1e-8, tau_hi=10.0, n=1601, iters=80)
        out[pt["id"]] = dict(c=c, tau_at_sup_over_a2=tc / max(pt["a"], pt["b"]) ** 2, x=pt["x"])
        if pt["id"].startswith("thick_"):
            xd = np.array([pt["x"][0] - 12.5, pt["x"][1]])
            cd, tcd = BD.c_of_x(dom, xd, tau_lo=1e-8, tau_hi=10.0, n=1601, iters=80)
            out[pt["id"]].update(c_domain_frame=cd, x_domain_frame=xd.tolist(), added_after_results=True,
                                 note="x - 12.5 m: points in the frame of the 1975 m domain (fixed-head node centres "
                                      "at 12.5 and 1987.5 m of the 2000 m grid)")
    return out


# ------------------------------------------------------------------ item 8
class GridFunctional:
    """Finite mode sum of a grid (all modes): nodes = sigma_n, weights = phi_n(x) phi_n(x0)."""

    def __init__(self, sig, w):
        self.nodes, self.weights = sig, w
        self.same, self.rho = True, 0.0


def grid_modes(nx, ny, a, m, sides):
    """Generalised eigenproblem L phi = sigma m phi of the five-point matrix: sides (left, right, bottom, top),
    each 'D', 'N' or ('R', kappa). Returns sigma (n,), phi (n cells, n modes) with sum m phi^2 = 1."""
    n = nx * ny
    idx = lambda ix, iy: iy * nx + ix
    L = np.zeros((n, n))
    for iy in range(ny):
        for ix in range(nx):
            k = idx(ix, iy)
            if ix + 1 < nx:
                q = idx(ix + 1, iy)
                g = 2 * a[iy, ix] * a[iy, ix + 1] / (a[iy, ix] + a[iy, ix + 1])
                L[k, k] += g
                L[q, q] += g
                L[k, q] -= g
                L[q, k] -= g
            if iy + 1 < ny:
                q = idx(ix, iy + 1)
                g = 2 * a[iy, ix] * a[iy + 1, ix] / (a[iy, ix] + a[iy + 1, ix])
                L[k, k] += g
                L[q, q] += g
                L[k, q] -= g
                L[q, k] -= g

    def bnd(side, cells):
        for (ix, iy) in cells:
            k = idx(ix, iy)
            if side == "D":
                L[k, k] += 2 * a[iy, ix]
            elif isinstance(side, tuple):
                L[k, k] += a[iy, ix] / (0.5 + 1.0 / side[1])
    bnd(sides[0], [(0, iy) for iy in range(ny)])
    bnd(sides[1], [(nx - 1, iy) for iy in range(ny)])
    bnd(sides[2], [(ix, 0) for ix in range(nx)])
    bnd(sides[3], [(ix, ny - 1) for ix in range(nx)])
    mv = m.ravel()
    sm = 1.0 / np.sqrt(mv)
    sig, psi = np.linalg.eigh(sm[:, None] * L * sm[None, :])
    sig = np.maximum(sig, 0.0)
    if all(s == "N" for s in sides):
        sig[0] = 0.0
    return sig, psi * sm[:, None]


def grid_c(sig, phi, k, h0):
    tau = np.logspace(-3, 4, 1401)
    H = (phi[k] ** 2)[None, :] * np.exp(-np.outer(tau, sig))
    v = FOURPI * tau * (H.sum(1) - h0)
    i = int(np.argmax(v))
    f = lambda lt: float(FOURPI * np.exp(lt) * (np.sum(phi[k] ** 2 * np.exp(-sig * np.exp(lt))) - h0))
    x, fx = K.golden_max(f, np.log(tau[max(i - 1, 0)]), np.log(tau[min(i + 1, tau.size - 1)]), 80)
    return max(fx, float(v[i]))


def smooth_field(rng, nx, ny):
    l = rng.uniform(1.0, 5.0)
    w = rng.standard_normal((ny, nx))
    f = gaussian_filter(w, l, mode="reflect")
    return (f - f.mean()) / f.std(), l


def item8_task(args):
    cls, i0, i1 = args
    c8 = CFG["item8"]
    ci = ["dirichlet", "mixed", "closed", "third_kind"].index(cls)
    rows = []
    for idx in range(i0, i1):
        rng = np.random.default_rng(np.random.SeedSequence([c8["seed"], ci, idx]))
        nx, ny = int(rng.integers(12, 20)), int(rng.integers(12, 20))
        fa, la = smooth_field(rng, nx, ny)
        fm, lm = smooth_field(rng, nx, ny)
        sa, sm_ = rng.uniform(0, 1.5), rng.uniform(0, 1.5)
        a, m = np.exp(sa * fa), np.exp(sm_ * fm)
        if cls == "dirichlet":
            sides = ["D"] * 4
        elif cls == "closed":
            sides = ["N"] * 4
        elif cls == "mixed":
            while True:
                sides = ["D" if rng.random() < 0.5 else "N" for _ in range(4)]
                if "D" in sides and "N" in sides:
                    break
        else:
            while True:
                kinds = rng.integers(0, 3, 4)       # 0 D, 1 N, 2 third kind
                if (kinds == 2).any():
                    break
            sides = []
            for kd in kinds:
                if kd == 2:
                    sides.append(("R", float(10 ** rng.uniform(-2, np.log10(300)))))
                else:
                    sides.append("D" if kd == 0 else "N")
        sig, phi = grid_modes(nx, ny, a, m, sides)
        h0 = 1.0 / m.sum() if cls == "closed" else 0.0
        T = 10 ** rng.uniform(-1, 1, 2)
        S = 10 ** rng.uniform(-3, 0, 2)
        G, Sp = 10 ** rng.uniform(-3, 1), 10 ** rng.uniform(-2, 1)
        M = int(rng.integers(1, 5))
        sysd = BD.Sys(T, S, [dict(pos=("between", 0), G=G, Sp=Sp, M=M)], int(rng.integers(0, 2)))
        iobs = int(rng.integers(0, 2))
        kx = int(rng.integers(0, nx * ny))
        kx0 = int(rng.integers(0, nx * ny))
        f = GridFunctional(sig, phi[kx] * phi[kx0])
        cx, cx0 = grid_c(sig, phi, kx, h0), grid_c(sig, phi, kx0, h0)
        c = float(np.sqrt(cx * cx0))
        eps, ts = sysd.eps, sysd.ts
        t8 = eps * 10 ** rng.uniform(np.log10(0.3), np.log10(300.0), 7)
        e = np.abs(BD.space_error(sysd, [f], t8)[0, iobs])
        r8 = np.array([e[k] / BD.bound8(sysd, c, eps, t8[k], h0, iobs) for k in range(7)])
        r8n = np.array([e[k] / BD.bound8(sysd, c, eps, t8[k], 0.0, iobs) for k in range(7)])
        t10 = 10 ** rng.uniform(-2, np.log10(30.0), 7) * ts * nx * ny / 4
        net = [BD.network(sysd, sig)]
        r10, steps = [], []
        for k in range(7):
            taus, ne, n, fk, _ = draw_steps(rng, t10[k])
            err = abs(BD.time_error(sysd, [f], t10[k], taus, net=net)[0, iobs])
            r10.append(err / BD.bound10(sysd, c, t10[k], ne, h0, iobs))
            steps.append(dict(n=n, f=fk, n_e=ne))
        r10 = np.array(r10)
        rows.append(dict(index=idx, nx=nx, ny=ny, sigma_a=sa, sigma_m=sm_, l_a=la, l_m=lm,
                         sides=[s if isinstance(s, str) else ["R", s[1]] for s in sides], T=T.tolist(), S=S.tolist(),
                         G=G, Sp=Sp, M=M, j=sysd.j, i=iobs, cell_x=kx, cell_x0=kx0, c=c, c_x=cx, c_x0=cx0, h0=h0,
                         eps=eps, B8_ratio_max=float(r8.max()), B8_violations=int((r8 > 1).sum()),
                         B8_ratio_no_h0_max=float(r8n.max()), B10_ratio_max=float(r10.max()),
                         B10_violations=int((r10 > 1).sum()), t8=t8.tolist(), t10=t10.tolist(), steps=steps))
    return dict(cls=cls, rows=rows)


# ------------------------------------------------------------------ item 9
def item9(K1):
    c = CFG["item9"]
    Cs = dict(c["C"])
    Cs["C8"] = BD.C8
    out = {}
    for tol in c["tol"]:
        tab = {}
        for name, Cv in Cs.items():
            tab[name] = dict(C=Cv, M=[int(np.ceil(np.sqrt(Cv / (tol * r)) - 1e-12)) for r in c["t_min_over_tc"]])
        Np = int(np.ceil(1 / (2 * tol) + 1 / 6))
        Nb = K1["N_for_tol"][str(tol)]
        tab["steps"] = dict(N_plane=Np, f_max_plane=(Np + 1) / (Np - 1), N_bounded=Nb, f_max_bounded=(Nb + 1) / (Nb - 1))
        out[str(tol)] = tab
    return out


# ------------------------------------------------------------------ item 10(b)
def item10b_task(args):
    sid, i0, i1 = args
    c = CFG["item10"]["b"]
    sh = SHAPES[sid]
    k = c["shapes"].index(sid)
    dom = BD.Rect(sh["a"], sh["b"], sh["bc"])
    x0 = np.array(sh["x0"], float)
    d = dom.dist(x0)
    rows = []
    for idx in range(i0, i1):
        rng = np.random.default_rng(np.random.SeedSequence([c["seed"], k, idx]))
        dec = rng.random() < c["decoupled_fraction"]
        st, _ = draw_struct(rng)
        pr = draw_params(rng, st, decoupled=dec)
        sysd = build(st, pr)
        smin = float(np.min(sysd.S / sysd.T))
        sown = float(sysd.S[sysd.j] / sysd.T[sysd.j])
        ts_ = [0.178 * d * d * smin, 0.25 * d * d * smin, 0.178 * d * d * sown]
        be = 100 * np.abs(BD.boundary_effect(sysd, dom, x0, np.array(ts_)))
        rows.append(dict(index=idx, decoupled=bool(dec), main_pct=float(be[0]), c1_pct=float(be[1]), c2_pct=float(be[2]),
                         **sys_json(st, pr)))
    return dict(shape=sid, rows=rows)


# ------------------------------------------------------------------ main
def chunks(n, size):
    return [(i, min(i + size, n)) for i in range(0, n, size)]


def compare_expected(res):
    """Relative differences above 5 % to configs/criteria.json expected.A4 (comparison only)."""
    diffs = []

    def chk(name, got, exp):
        if exp is None or got is None:
            return
        if isinstance(exp, list):
            exp = exp[0]
        r = abs(got / exp - 1) if exp != 0 else abs(got)
        if r > 0.05:
            diffs.append(dict(quantity=name, value=got, expected=exp, rel_diff=r))
    e1 = EXP["1"]
    i1 = res["item1"]
    for k in ("C8", "C9", "C9p"):
        chk(f"1.{k}", i1[k], e1[k])
    for n, v in e1["K"].items():
        chk(f"1.K({n})", i1["K"][n], v)
    for tl, v in e1["N_for_tol"].items():
        chk(f"1.N(tol={tl})", i1["N_for_tol"][tl], v)
    chk("1.K101/202 %", i1["K101_over_202_pct"], e1["K101_over_202_pct"])
    for pid in ("circle_centre", "square_centre", "square_quarter", "rect41_centre"):
        chk(f"2.{pid}.space", res["item2"][pid]["space"], EXP["2"][pid][0])
        chk(f"2.{pid}.time", res["item2"][pid]["time"], EXP["2"][pid][1])
    p = res["item2"]["partial_26"]
    chk("2.partial.c", p["c"], EXP["2"]["partial_26"]["c"])
    chk("2.partial.space/c", p["space_over_c"], EXP["2"]["partial_26"]["space_over_c"])
    chk("2.partial.time/c", p["time_over_c"], EXP["2"]["partial_26"]["time_over_c"])
    for lev, a, b in zip(EXP["3"]["levels"], EXP["3"]["C_max_lambda"], EXP["3"]["C_lambda0"]):
        chk(f"3.C_max({lev})", res["item3"]["levels"][str(lev)]["C_max_lambda"], a)
        chk(f"3.C_lambda0({lev})", res["item3"]["levels"][str(lev)]["C_lambda0"], b)
    chk("3.lambdaR2 at 0.5 %", res["item3"]["levels"]["0.005"]["lambdaR2_at_max"], EXP["3"]["lambdaR2_at_0.005"])
    chk("3.unconditional", res["item3"]["unconditional_sup_g_lambda0"], EXP["3"]["unconditional"])
    i4 = res["item4"]
    chk("4.t_min", i4["t_min_d"], EXP["4"]["t_min_d"])
    for M, a, b, c in zip(("1", "2", "4"), EXP["4"]["error_pct"], EXP["4"]["C0613_pct"], EXP["4"]["C075_pct"]):
        chk(f"4.error M={M}", i4["M"][M]["error_pct"], a)
        chk(f"4.0.0613 eps/t M={M}", i4["M"][M]["C0.0613_eps_over_tmin_pct"], b)
        chk(f"4.0.075 eps/t M={M}", i4["M"][M]["C0.075_eps_over_tmin_pct"], c)
    for pid, v in EXP["7"].items():
        chk(f"7.{pid}", res["item7"][pid]["c"], v)
    for i, pid in enumerate(EXP["10"]["a"]["order"]):
        r = res["item10a"][pid]
        chk(f"10a.{pid}.tau/d2", r["tau_over_d2_at_level"], EXP["10"]["a"]["tau_over_d2_at_0.5pct"][i])
        chk(f"10a.{pid}.beta(0.178)", r["beta_pct_at_0.178"], EXP["10"]["a"]["beta_0.178_pct"][i])
        chk(f"10a.{pid}.beta(0.2)", r["beta_pct_at_0.2"], EXP["10"]["a"]["beta_0.2_pct"][i])
    for tl in ("0.01",):
        for name in ("0.0613", "0.075", "0.14", "0.3513", "C8"):
            key = {"0.0613": "plane_computed", "0.075": "head_given_0_5pct", "0.14": "head_given_any",
                   "0.3513": "proved", "C8": "C8"}[name]
            for got, exp in zip(res["item9"][tl][key]["M"], EXP["9"][name]):
                chk(f"9.{name}", got, exp)
    if "item5" in res:
        s5 = res["item5"]
        for sid, v in EXP["5"]["unconditional"].items():
            chk(f"5.unconditional.{sid}", s5.get(f"{sid}|unconditional", {}).get("best"), v[0])
        for sid, v in EXP["5"]["conditional"].items():
            chk(f"5.conditional.{sid}", s5.get(f"{sid}|conditional", {}).get("best"), v[0])
        for sid, v in EXP["5"]["partial_C_over_c"].items():
            chk(f"5.partial.{sid}", s5.get(f"{sid}|unconditional", {}).get("best"), v[0] if isinstance(v, list) else v)
    if "item10b" in res:
        for i, sid in enumerate(EXP["10"]["b"]["order"]):
            r = res["item10b"][sid]
            chk(f"10b.{sid}.largest", r["main_largest_pct"], EXP["10"]["b"]["largest_pct"][i])
            chk(f"10b.{sid}.control1", r["c1_largest_pct"], EXP["10"]["b"]["control1_pct"][i])
    return diffs


REPRO_SKIP = ("started", "wall_time_s", "elapsed_s", "seconds", "workers", "time_s", "wall_s")


def _rd(u, v):
    if u is None or v is None:
        return 0.0 if u is v else np.inf
    return 0.0 if u == v else abs(u - v) / max(abs(u), abs(v), 1e-300)


def repro_subset_task(args):
    """Recompute one group of the stored subset: item 5 entries are single evaluations of the stored systems
    (the search itself is sequential); items 6, 8, 10(b) entries are whole records recomputed from their seeds."""
    key, entries = args
    parts = key.split("|")
    out = []
    if parts[0] == "item5":
        S5 = shape_setup(SHAPES[parts[1]])
        evaluate = eval_uncond if parts[2] == "unconditional" else eval_cond
        for e in entries:
            pr = {k: (np.array(v) if k != "decoupled" else v) for k, v in e["params"].items()}
            v, _ = evaluate(S5, build(e["struct"], pr))
            v = float(v) if np.isfinite(v) else None
            out.append(dict(index=e["index"], stored=e["value"], recomputed=v, max_rel_difference=_rd(e["value"], v)))
    else:
        for e in entries:
            i = e["index"]
            if parts[0] == "item6":
                r = item6_task((parts[1], parts[2], i, i + 1))["rows"][0]
                val = "ratio_max"
            elif parts[0] == "item8":
                r = item8_task((parts[1], i, i + 1))["rows"][0]
                val = "B10_ratio_max"
            else:
                r = item10b_task((parts[1], i, i + 1))["rows"][0]
                val = "main_pct"
            c = K.AP.compare_obj(e, r, skip=REPRO_SKIP)
            out.append(dict(index=i, stored=e[val], recomputed=r[val], **c))
    return key, out


def repro_main(run, nw):
    orig = json.loads(K.OUT.joinpath("a4_bounded.json").read_text(encoding="utf-8"))["results"]
    sub = json.loads(K.OUT.joinpath("a4_bounded_subset.json").read_text(encoding="utf-8"))
    res = {}
    res["item1"] = item1()
    res["item2"], res["item2_curves"] = item2()
    res["item3"] = item3()
    res["item4"] = item4()
    res["item7"] = item7()
    res["item9"] = item9(res["item1"])
    res["item10a"] = item10a()
    res["selfcheck"] = selfcheck()
    res["validation_circle"] = validation_circle()
    direct = {k: K.AP.compare_obj(orig[k], v, skip=REPRO_SKIP) for k, v in res.items()}
    run.log("repro, items computed in the main process: " + "; ".join(
        f"{k} {v['max_rel_difference']:.3g} ({v['n_numbers']})" for k, v in direct.items()))
    with ProcessPoolExecutor(max_workers=nw) as pool:
        sub_out = dict(pool.map(repro_subset_task, list(sub.items())))
    worst = max((e["max_rel_difference"], k, e["index"]) for k, v in sub_out.items() for e in v)
    n_sub = sum(len(v) for v in sub_out.values())
    res["subset_recomputed"] = sub_out
    res["comparison"] = dict(direct=direct, direct_max=max(v["max_rel_difference"] for v in direct.values()),
                             direct_numbers=sum(v["n_numbers"] for v in direct.values()), subset_max=worst[0],
                             subset_max_where=f"{worst[1]} index {worst[2]}", subset_entries=n_sub)
    run.log(f"repro: direct max rel diff {res['comparison']['direct_max']:.3g} over "
            f"{res['comparison']['direct_numbers']} numbers; subset ({n_sub} entries) max {worst[0]:.3g} at "
            f"{res['comparison']['subset_max_where']}")
    run.save(res, suffix="_repro", workers=nw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = K.Run(__file__, "a4_bounded", extra=[K.HERE / "bounded.py"])
    nw, winfo = K.workers()
    run.log(f"A4{' repro' if a.repro else ''}: workers {nw} ({winfo}); C8 {BD.C8:.5f}, C9 {BD.C9:.5f}, "
            f"C9' {BD.C9P:.5f}")
    if a.repro:
        repro_main(run, nw)
        return
    res = {}
    t0 = time.time()
    res["item1"] = item1()
    run.log(f"item 1: K = {[round(v, 4) for v in res['item1']['K'].values()]}; N for tol {res['item1']['N_for_tol']}; "
            f"K(101)/202 = {res['item1']['K101_over_202_pct']:.4f} % ({time.time() - t0:.1f} s)")
    res["item2"], curves2 = item2()
    for k, v in res["item2"].items():
        run.log(f"item 2 {k}: space {v['space']:.5f}, time {v['time']:.5f}"
                + (f", c {v['c']:.4f}, space/c {v['space_over_c']:.5f}, time/c {v['time_over_c']:.5f}" if "c" in v else ""))
    res["item2_curves"] = curves2
    res["item3"] = item3()
    for lev, v in res["item3"]["levels"].items():
        run.log(f"item 3 level {lev}: C max over lambda {v['C_max_lambda']:.4f} (lambda R^2 {v['lambdaR2_at_max']:.3f}), "
                f"lambda = 0: {v['C_lambda0']:.4f}; lambdas without tau_min {v['n_lambda_no_tau_min']}")
    run.log(f"item 3 unconditional sup g (lambda = 0) {res['item3']['unconditional_sup_g_lambda0']:.5f}")
    res["item4"] = item4()
    i4 = res["item4"]
    run.log(f"item 4: t_min {i4['t_min_d']:.3f} d; " + "; ".join(
        f"M={M}: error {v['error_pct']:.4f} % U, 0.0613 eps/t {v['C0.0613_eps_over_tmin_pct']:.4f}, closed-form rel "
        f"{v['closed_form_rel_diff']:.1e}" for M, v in i4["M"].items()))
    res["item7"] = item7()
    run.log("item 7: " + "; ".join(f"{k} {v['c']:.4f}" for k, v in res["item7"].items()))
    res["item9"] = item9(res["item1"])
    res["item10a"] = item10a()
    run.log("item 10a: " + "; ".join(f"{k}: tau/d2 {v['tau_over_d2_at_level']:.4f}, beta(0.178) "
                                     f"{v['beta_pct_at_0.178']:.4f} %, beta(0.2) {v['beta_pct_at_0.2']:.4f} %"
                                     for k, v in res["item10a"].items()))
    res["selfcheck"] = selfcheck()
    run.log(f"self-check before the search: {res['selfcheck']}")
    if not res["selfcheck"]["passed"]:
        run.log("STOP: self-check differs by more than 1 %")
        run.save(res, suffix="_selfcheck_failed", workers=nw)
        sys.exit(2)
    res["validation_circle"] = validation_circle()
    run.log(f"validation against the closed-form disc solution: {res['validation_circle']}")

    subset = {}
    with ProcessPoolExecutor(max_workers=nw) as pool:
        # item 5
        tasks = [(sid, "unconditional") for sid in SHAPES] + [(sid, "conditional")
                                                               for sid in CFG["item5"]["conditional"]["shapes"]]
        futs = {pool.submit(search_task, tk): tk for tk in tasks}
        # items 6, 8, 10b submitted at once (the pool keeps the order of submission)
        t6 = []
        for cls in ("dirichlet", "mixed", "closed"):
            for test in ("B8", "B9", "B10"):
                for i0, i1 in chunks(CFG["item6"][test]["n_systems"], 50):
                    t6.append((cls, test, i0, i1))
        f6 = [pool.submit(item6_task, tk) for tk in t6]
        t8 = [(cls, i0, i1) for cls in ("dirichlet", "mixed", "closed", "third_kind")
              for i0, i1 in chunks(CFG["item8"]["classes"][cls], 50)]
        f8 = [pool.submit(item8_task, tk) for tk in t8]
        t10 = [(sid, i0, i1) for sid in CFG["item10"]["b"]["shapes"] for i0, i1 in chunks(CFG["item10"]["b"]["n_systems"], 250)]
        f10 = [pool.submit(item10b_task, tk) for tk in t10]
        res["item5"] = {}
        for fu, tk in futs.items():
            r = fu.result()
            subset[f"item5|{tk[0]}|{tk[1]}"] = r.pop("subset")
            res["item5"][f"{tk[0]}|{tk[1]}"] = r
            run.log(f"item 5 {tk[0]} {tk[1]}: best {r.get('best')}, info {r.get('best_info')}, not admitted "
                    f"{r['not_admitted']}, no valid times {r['no_valid_times']}, Talbot24 {r.get('best_talbot24_rel_diff')}, "
                    f"modes doubled {r.get('best_modes_doubled_rel_diff')}, random doubled max "
                    f"{r.get('random_modes_doubled_rel_diff_max')}, wall {r['wall_s']:.0f} s")
        rows6 = {}
        for fu in f6:
            r = fu.result()
            rows6.setdefault((r["cls"], r["test"]), []).extend(r["rows"])
        rows8 = {}
        for fu in f8:
            r = fu.result()
            rows8.setdefault(r["cls"], []).extend(r["rows"])
        rows10 = {}
        for fu in f10:
            r = fu.result()
            rows10.setdefault(r["shape"], []).extend(r["rows"])

    # item 6 summary, checks of the reported maxima
    res["item6"] = {}
    rng_c = np.random.default_rng(np.random.SeedSequence([CFG["item6"]["seed"], 99]))
    conv6, spl6 = [], []
    for (cls, test), rows in rows6.items():
        r = np.array([x["ratio_max"] for x in rows])
        q = int(np.argmax(r))
        s = dict(n=len(rows), ratio_max=float(r.max()), violations=int(sum(x["violations"] for x in rows)),
                 argmax_record=rows[q], ratio_no_h0_max=float(max(x["ratio_no_h0_max"] for x in rows)),
                 violations_no_h0=int(sum(x["violations_no_h0"] for x in rows)))
        if test == "B10":
            s.update(ratio_K1_max=float(max(x["ratio_K1_max"] for x in rows)),
                     violations_K1=int(sum(x["violations_K1"] for x in rows)),
                     step_redraws=int(sum(x["step_redraws"] for x in rows)))
        if test == "B8":
            s["sup_e_t_over_eps_c"] = float(max(x["sup_e_t_over_eps_c"] for x in rows))
        s["argmax_modes_doubled_rel_diff"] = abs(recheck_item6(rows[q], cls, test) / r[q] - 1)
        s["argmax_talbot24_rel_diff"] = (abs(recheck_item6(rows[q], cls, test, top_factor=1.0, n=BD.N_CHECK) / r[q] - 1)
                                         if test != "B10" else None)
        pick = rng_c.choice(len(rows), min(12, len(rows)), replace=False)
        for pq in pick:
            rr = rows[int(pq)]
            if rr["ratio_max"] <= 0:
                continue
            conv6.append(abs(recheck_item6(rr, cls, test) / rr["ratio_max"] - 1))
            if rr["n_modes"] <= 30000:
                spl6.append(abs(recheck_item6(rr, cls, test, top_factor=1.0, exact=True) / rr["ratio_max"] - 1))
        res["item6"][f"{cls}|{test}"] = s
        code = 3 * ["dirichlet", "mixed", "closed"].index(cls) + ["B8", "B9", "B10"].index(test)
        sel = np.random.default_rng(np.random.SeedSequence([CFG["item6"]["seed"], 98, code])).choice(
            len(rows), 5, replace=False)
        subset[f"item6|{cls}|{test}"] = [rows[int(i)] for i in sel]
        run.log(f"item 6 {cls} {test}: ratio max {s['ratio_max']:.4f}, violations {s['violations']}; without h0 "
                f"{s['ratio_no_h0_max']:.3g} ({s['violations_no_h0']} violations)"
                + (f"; K -> 1: {s['ratio_K1_max']:.3g} ({s['violations_K1']})" if test == "B10" else "")
                + (f"; sup |e| t/(eps c) {s['sup_e_t_over_eps_c']:.4f}" if test == "B8" else ""))
    res["item6_random_modes_doubled_rel_diff_max"] = float(max(conv6)) if conv6 else None
    res["item6_random_modes_doubled_n"] = len(conv6)
    res["item6_random_spline_vs_exact_mode_sum_rel_diff_max"] = float(max(spl6)) if spl6 else None
    res["item6_random_spline_vs_exact_mode_sum_n"] = len(spl6)
    # item 8
    res["item8"] = {}
    for cls, rows in rows8.items():
        s = dict(n=len(rows), B8_ratio_max=float(max(x["B8_ratio_max"] for x in rows)),
                 B8_violations=int(sum(x["B8_violations"] for x in rows)),
                 B10_ratio_max=float(max(x["B10_ratio_max"] for x in rows)),
                 B10_violations=int(sum(x["B10_violations"] for x in rows)),
                 B8_ratio_no_h0_max=float(max(x["B8_ratio_no_h0_max"] for x in rows)),
                 c_max=float(max(x["c"] for x in rows)), c_min=float(min(x["c"] for x in rows)))
        res["item8"][cls] = s
        code = ["dirichlet", "mixed", "closed", "third_kind"].index(cls)
        sel = np.random.default_rng(np.random.SeedSequence([CFG["item8"]["seed"], 98, code])).choice(len(rows), 5, replace=False)
        subset[f"item8|{cls}"] = [rows[int(i)] for i in sel]
        run.log(f"item 8 {cls}: B8 {s['B8_ratio_max']:.4f} ({s['B8_violations']}), B10 {s['B10_ratio_max']:.4f} "
                f"({s['B10_violations']}); c in [{s['c_min']:.4f}, {s['c_max']:.4f}]")
    # item 10b
    res["item10b"] = {}
    for sid, rows in rows10.items():
        m = np.array([x["main_pct"] for x in rows])
        c1 = np.array([x["c1_pct"] for x in rows])
        c2 = np.array([x["c2_pct"] for x in rows])
        res["item10b"][sid] = dict(n=len(rows), main_largest_pct=float(m.max()), main_above_0_5=int((m > 0.5).sum()),
                                   c1_largest_pct=float(c1.max()), c1_above_0_5=int((c1 > 0.5).sum()),
                                   c2_largest_pct=float(c2.max()), c2_above_0_5=int((c2 > 0.5).sum()),
                                   argmax_main=rows[int(np.argmax(m))])
        code = CFG["item10"]["b"]["shapes"].index(sid)
        sel = np.random.default_rng(np.random.SeedSequence([CFG["item10"]["b"]["seed"], 98, code])).choice(len(rows), 10, replace=False)
        subset[f"item10b|{sid}"] = [rows[int(i)] for i in sel]
        run.log(f"item 10b {sid}: largest {m.max():.4f} % U ({(m > 0.5).sum()} above 0.5 %); control 1 {c1.max():.3f} % "
                f"({(c1 > 0.5).sum()}); control 2 {c2.max():.3f} % ({(c2 > 0.5).sum()})")

    # L13
    i5 = res["item5"]
    unc_d = max(i5[f"{s}|unconditional"]["best"] for s in ("circle", "sq2", "sq4_11", "r82"))
    cond = max(i5[f"{s}|conditional"]["best"] for s in CFG["item5"]["conditional"]["shapes"])
    part = max(i5[f"{s}|unconditional"]["best"] for s in ("sq2_one", "r65", "r82_ends"))
    viol6 = sum(v["violations"] for v in res["item6"].values())
    viol8 = sum(v["B8_violations"] + v["B10_violations"] for v in res["item8"].values())
    exceed = [dict(item="6", cls=cls, test=test, record=x) for (cls, test), rows in rows6.items() for x in rows
              if x["violations"] > 0]
    exceed += [dict(item="8", cls=cls, record=x) for cls, rows in rows8.items() for x in rows
               if x["B8_violations"] + x["B10_violations"] > 0]
    if exceed:
        K.OUT.joinpath("a4_bounded_exceedances.json").write_text(json.dumps(K.AP.jsonable(exceed), indent=1),
                                                                 encoding="utf-8")
    d_main = max(v["main_largest_pct"] for v in res["item10b"].values())
    d_c1 = min(v["c1_largest_pct"] for v in res["item10b"].values())
    d_c2 = min(v["c2_largest_pct"] for v in res["item10b"].values())
    L13 = dict(
        a=dict(threshold="violations 0 (B8-B10, items 6 and 8), confirmed in 40 digits",
               value=viol6 + viol8, passed=(viol6 + viol8 == 0) if not exceed else None,
               double_exceedances=viol6 + viol8, records_with_exceedances=len(exceed),
               note="" if not exceed else "pending: every double exceedance is recomputed in 40 digits "
                                         "(a4_bounded_exceedances.json) before L13(a) is decided"),
        b=dict(threshold="<= 0.14; <= 0.075; <= 0.1401", value=[unc_d, cond, part],
               passed=bool(unc_d <= 0.14 and cond <= 0.075 and part <= 0.1401)),
        c=dict(threshold="item-4 error above 0.0613 eps/t_min", value=[i4["M"][M]["error_pct"] for M in ("1", "2", "4")],
               passed=all(i4["M"][M]["L13c_error_above_0.0613_eps_over_tmin"] for M in ("1", "2", "4"))),
        d=dict(threshold="<= 0.5 % U; both controls > 0.5 % in every shape", value=[d_main, d_c1, d_c2],
               passed=bool(d_main <= 0.5 and d_c1 > 0.5 and d_c2 > 0.5)))
    res["L13"] = L13
    dl = dict(closed_no_h0_B8=res["item6"]["closed|B8"]["violations_no_h0"],
              closed_no_h0_B10=res["item6"]["closed|B10"]["violations_no_h0"],
              B10_K_one=sum(res["item6"][f"{c}|B10"]["violations_K1"] for c in ("dirichlet", "mixed", "closed")))
    dl["detected"] = all(v > 0 for v in dl.values())
    res["deliberate_errors"] = dl
    res["expected_diffs_over_5pct"] = compare_expected(res)
    run.log(f"L13: {json.dumps(L13)}")
    run.log(f"deliberate errors: {dl}")
    run.log(f"expected values off by more than 5 %: {len(res['expected_diffs_over_5pct'])}")
    K.OUT.joinpath("a4_bounded_subset.json").write_text(json.dumps(K.AP.jsonable(subset), indent=1), encoding="utf-8")
    rows = []
    for k, v in res["item5"].items():
        rows.append(dict(item="5", key=k, value=v.get("best"), info=json.dumps(K.AP.jsonable(v.get("best_info")))))
    for k, v in res["item6"].items():
        rows.append(dict(item="6", key=k, value=v["ratio_max"], info=f"violations {v['violations']}"))
    for k, v in res["item8"].items():
        rows.append(dict(item="8", key=k + "|B8", value=v["B8_ratio_max"], info=f"violations {v['B8_violations']}"))
        rows.append(dict(item="8", key=k + "|B10", value=v["B10_ratio_max"], info=f"violations {v['B10_violations']}"))
    for k, v in res["item10b"].items():
        rows.append(dict(item="10b", key=k, value=v["main_largest_pct"], info=f"c1 {v['c1_largest_pct']}, c2 {v['c2_largest_pct']}"))
    run.save(res, rows, seeds=dict(item5=CFG["item5"]["seed"], item6=CFG["item6"]["seed"], item8=CFG["item8"]["seed"],
                                   item10b=CFG["item10"]["b"]["seed"], validation_circle=VAL_SEED), workers=nw)
    if exceed:
        run.log(f"{len(exceed)} records with double exceedances: 40-digit confirmation needed before L13(a) is decided")
        sys.exit(4)
    if not (L13["a"]["passed"] and L13["b"]["passed"] and L13["c"]["passed"] and L13["d"]["passed"]):
        run.log("L13 NOT PASSED: stop (see L13 in the JSON)")
        sys.exit(3)


if __name__ == "__main__":
    main()
