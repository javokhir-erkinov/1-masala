"""b4: implicit Euler time steps: c_tau, n_e and the B3, B3a, B4 checks with the real scheme in Hankel space.

Usage: python experiments/bounds/b4_time.py [--repro]
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import quad
from scipy.special import digamma, j0

import core as C

B4 = C.CFG["b4"]
C1 = C.CFG["bounds"]["B1"]["C1"]


# ------------------------------------------------------------------ c_tau
def c_tau(taus):
    """int_0^inf [prod (1 + lambda tau_j)^-1 - exp(-lambda t_n)] dlambda/lambda, lambda = e^y."""
    taus = np.asarray(taus, float)
    tau = taus / taus.sum()

    def f(y):
        lam = np.exp(y)
        return np.exp(-np.sum(np.log1p(lam * tau))) - np.exp(-lam)
    tp = tau[tau > 0]                 # steps below 1e-308 of t_n underflow to 0 and leave the product unchanged
    ymax = min(45.0 - np.log(tp.min()), 700.0)    # beyond lambda = e^700 the integrand is below 1e-300
    pts = sorted(set(np.clip(-np.log(tp[::max(1, len(tp) // 20)]), -45, ymax)))
    v, _ = quad(f, -45.0, ymax, points=pts[:50], epsabs=1e-15, epsrel=1e-12, limit=1000)
    return v


def geo_steps(n, f):
    """tau_k ~ f^(k-1), k = 1..n, scaled so that the last step is 1 (no overflow for large n)."""
    return f ** (np.arange(n, dtype=float) - (n - 1))


def inf_steps(f):
    k = np.arange(0, int(np.ceil(np.log(1e30) / np.log(f))) + 1)
    return (1 - 1 / f) * f ** (-k.astype(float))[::-1]


def n_e(taus):
    taus = np.asarray(taus, float)
    return taus.sum() ** 2 / np.sum(taus ** 2)


def ne_geo(n, f):
    if f == 1:
        return float(n)
    return (f ** n - 1) * (f + 1) / ((f - 1) * (f ** n + 1))


def part1(log):
    p1 = B4["part1"]
    table = {}
    rows = []
    for f in p1["f"]:
        for n in p1["n"]:
            if n == "inf":
                c = 0.0 if f == 1 else c_tau(inf_steps(f))
                ne = None if f == 1 else (f + 1) / (f - 1)
            else:
                c = c_tau(geo_steps(n, f))
                ne = ne_geo(n, f)
            table[f"f{f:g}_n{n}"] = dict(c_tau=c, n_e=ne)
            rows.append(dict(part="c_tau", f=f, n=n, c_tau_pct=100 * c, n_e=ne))
    eq = []
    for n in [1, 2, 5, 10, 20, 50, 100]:
        eq.append(abs(table[f"f1_n{n}"]["c_tau"] - (np.log(n) - digamma(n))))
    eqchk = dict(max_abs=max(eq), tolerance=p1["equal_step_check"]["tolerance_abs"],
                 passed=max(eq) <= p1["equal_step_check"]["tolerance_abs"])
    log(f"part1: equal-step check max |c - (ln n - psi(n))| = {max(eq):.2e}")
    # required steps
    rq = p1["required"]
    req = {}
    for tol in rq["tol"]:
        thr = 1 / (2 * tol) + 1 / 6
        for f in rq["f"]:
            key = f"tol{tol:g}_f{f:g}"
            # c_tau criterion
            if f == 1:
                cfun = lambda n: np.log(n) - digamma(n)
                cinf = 0.0
            else:
                cfun = lambda n, f=f: c_tau(geo_steps(int(n), f))
                cinf = c_tau(inf_steps(f))
            if cinf > tol:
                ra = dict(n=None, insufficient=True, c_inf=cinf)
            else:
                lo, hi = 1, rq["n_max"]
                if cfun(hi) > tol:
                    ra = dict(n=None, insufficient=True, c_inf=cinf, note="n_max not enough")
                else:
                    if cfun(1) <= tol:
                        hi = 1
                    while hi - lo > 1:
                        mid = (lo + hi) // 2
                        if cfun(mid) <= tol:
                            hi = mid
                        else:
                            lo = mid
                    n = hi
                    first = 1 / n if f == 1 else (f - 1) / (f ** n - 1)
                    ra = dict(n=n, c_at_n=cfun(n), c_at_n_minus_1=cfun(n - 1) if n > 1 else None,
                              first_step_over_t_min=first, insufficient=False, c_inf=cinf)
            # n_e criterion
            ne_inf = np.inf if f == 1 else (f + 1) / (f - 1)
            if ne_inf < thr:
                rb = dict(n=None, insufficient=True, n_e_inf=ne_inf)
            else:
                n = 1
                while ne_geo(n, f) < thr:
                    n += 1
                first = 1 / n if f == 1 else (f - 1) / (f ** n - 1)
                rb = dict(n=n, n_e=ne_geo(n, f), first_step_over_t_min=first, insufficient=False, threshold=thr)
            req[key] = dict(c_tau=ra, n_e=rb)
            rows.append(dict(part="required", tol=tol, f=f, n_c_tau=ra.get("n"), first_c_tau=ra.get("first_step_over_t_min"),
                             n_n_e=rb.get("n"), first_n_e=rb.get("first_step_over_t_min")))
    log("part1: required steps done")
    # monotonicity of c_tau(n) for f > 1 on a coarse grid
    mono = {}
    for f in rq["f"][1:]:
        cs = [c_tau(geo_steps(n, f)) for n in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)]
        mono[f"f{f:g}"] = bool(np.all(np.diff(cs) <= 1e-15))
    # random sequences (B3a)
    rs = p1["random_sequences"]
    rng = np.random.default_rng(rs["seed"])
    seqs = []
    for typ, nseq in (("lognormal", 500), ("geometric", 500), ("one_large_step", 500)):
        for _ in range(nseq):
            n = int(rng.integers(rs["n_steps"][0], rs["n_steps"][1] + 1))
            if typ == "lognormal":
                s = rng.uniform(0.1, 2.0)
                taus = np.exp(rng.normal(0, s, n))
            elif typ == "geometric":
                f = 10 ** rng.uniform(-0.5, 0.5)
                taus = f ** np.arange(n, dtype=float)
            else:
                taus = np.ones(n)
                taus[int(rng.integers(0, n))] *= 10 ** rng.uniform(0.3, 2.0)
            c = c_tau(taus)
            ne = n_e(taus)
            b = np.log(ne) - digamma(ne)
            seqs.append(dict(type=typ, n=n, c_tau=c, n_e=ne, bound=b, ratio=c / b))
    ratios = np.array([s["ratio"] for s in seqs])
    b3a = dict(n=len(seqs), min_ratio=float(ratios.min()), max_ratio=float(ratios.max()),
               violations=int(np.sum(ratios > 1 + 1e-9)))
    log(f"part1: B3a ratio {b3a['min_ratio']:.4f} .. {b3a['max_ratio']:.6f}, violations {b3a['violations']}")
    return dict(table=table, equal_step_check=eqchk, required=req, monotone=mono, B3a=b3a, sequences=seqs), rows


# ------------------------------------------------------------------ Hankel space
def chain(sysp, M, sigma):
    """Tridiagonal C, K(sigma) of aquifer 1 - M cells - aquifer 2 (case b) or M cells - aquifer 2 with constant
    head above (case a; sysp['case'] == 'a'). Returns (C (m,), lower/diag/upper links)."""
    g, tc = sysp["g"], sysp["tc"]
    k = g * M
    Sc = g * tc / M                  # S' / M
    if sysp["case"] == "b":
        Cd = np.r_[sysp["S1"], np.full(M, Sc), 1.0]
        links = np.r_[2 * k, np.full(M - 1, k), 2 * k]
        Tn = np.zeros(M + 2)
        Tn[0], Tn[-1] = sysp["T1"], 1.0
        extra = np.zeros(M + 2)
    else:
        Cd = np.r_[np.full(M, Sc), 1.0]
        links = np.r_[np.full(M - 1, k), 2 * k]
        Tn = np.zeros(M + 1)
        Tn[-1] = 1.0
        extra = np.zeros(M + 1)
        extra[0] = 2 * k             # link to the constant-head face
    m = Cd.size
    diag0 = np.zeros(m)
    diag0[:-1] += links
    diag0[1:] += links
    diag0 += extra
    Kd = diag0[None, :] + sigma[:, None] * Tn[None, :]
    off = -links
    return Cd, Kd, off


def thomas(a, b, c, d):
    """Solve tridiagonal (sub a, diag b, super c) for rows of b (batch first axis)."""
    n = b.shape[1]
    cp = np.empty_like(b)
    dp = np.empty_like(d)
    cp[:, 0] = c[0] / b[:, 0]
    dp[:, 0] = d[:, 0] / b[:, 0]
    for i in range(1, n):
        den = b[:, i] - a[i - 1] * cp[:, i - 1]
        if i < n - 1:
            cp[:, i] = c[i] / den
        dp[:, i] = (d[:, i] - a[i - 1] * dp[:, i - 1]) / den
    x = np.empty_like(d)
    x[:, -1] = dp[:, -1]
    for i in range(n - 2, -1, -1):
        x[:, i] = dp[:, i] - cp[:, i] * x[:, i + 1]
    return x


def stepped(Cd, Kd, off, taus, src):
    """Implicit Euler: (C + tau K) y_new = C y_old + tau f, f = src vector per step (list of (m,) arrays)."""
    ns = Kd.shape[0]
    y = np.zeros((ns, Cd.size))
    for tau, f in zip(taus, src):
        b = Cd[None, :] + tau * Kd
        rhs = Cd[None, :] * y + tau * f[None, :]
        y = thomas(tau * off, b, tau * off, rhs)
    return y


def semi(Cd, Kd, off, t, f, taus=None):
    """Semi-discrete y(t) for a source f switched on at 0 (and the Euler form if taus given)."""
    ns, m = Kd.shape
    A = np.zeros((ns, m, m))
    A[:, np.arange(m), np.arange(m)] = Kd
    A[:, np.arange(m - 1), np.arange(1, m)] = off
    A[:, np.arange(1, m), np.arange(m - 1)] = off
    ci = 1 / np.sqrt(Cd)
    As = ci[None, :, None] * A * ci[None, None, :]
    mu, Wm = np.linalg.eigh(As)
    fs = ci * f
    proj = np.einsum("sij,i->sj", Wm, fs)
    with np.errstate(invalid="ignore", divide="ignore"):
        phi = np.where(mu * t > 1e-12, -np.expm1(-mu * t) / mu, t * (1 - 0.5 * mu * t))
    y = ci[None, :] * np.einsum("sij,sj->si", Wm, phi * proj)
    out = [y]
    if taus is not None:
        lp = np.sum(np.log1p(np.multiply.outer(mu, np.asarray(taus))), axis=-1)
        with np.errstate(invalid="ignore", divide="ignore"):
            psi = np.where(mu * t > 1e-12, -np.expm1(-lp) / mu, t * np.ones_like(mu))
        out.append(ci[None, :] * np.einsum("sij,sj->si", Wm, psi * proj))
    return out


def gl_ln(lo, hi, panels=40, pts=10):
    x, w = np.polynomial.legendre.leggauss(pts)
    e = np.linspace(np.log(lo), np.log(hi), panels + 1)
    u = (0.5 * (e[1:] - e[:-1])[:, None] * x[None, :] + 0.5 * (e[1:] + e[:-1])[:, None]).ravel()
    wu = (0.5 * (e[1:] - e[:-1])[:, None] * w[None, :]).ravel()
    s = np.exp(u)
    return s, wu * s


PANEL_CAP = 4000          # oscillation-resolving grid for r > 0: more panels than this -> value not resolved


def grid_r(lo, hi, r, ppd, pts=10, osc=1):
    """Gauss-Legendre nodes in ln sigma on [lo, hi]: ppd panels per decade, and for r > 0 each panel at most
    1/osc half-period of J0(r sqrt(sigma)) (d phase / d ln sigma = r sqrt(sigma)/2). None if above PANEL_CAP."""
    x, wq = np.polynomial.legendre.leggauss(pts)
    h0 = np.log(10.0) / ppd
    if r == 0:
        n = int(np.ceil((np.log(hi) - np.log(lo)) / h0))
        e = np.linspace(np.log(lo), np.log(hi), n + 1)
    else:
        e = [np.log(lo)]
        while e[-1] < np.log(hi):
            h = min(h0, 2 * np.pi / (osc * r * np.sqrt(np.exp(e[-1] + h0))))
            e.append(min(e[-1] + h, np.log(hi)))
            if len(e) > osc * PANEL_CAP + 1:
                return None
        e = np.array(e)
    u = (0.5 * (e[1:] - e[:-1])[:, None] * x[None, :] + 0.5 * (e[1:] + e[:-1])[:, None]).ravel()
    wu = (0.5 * (e[1:] - e[:-1])[:, None] * wq[None, :]).ravel()
    s = np.exp(u)
    return s, wu * s


def e_tau_hankel(sysp, M, taus, rs, nodes=400, osc=1):
    """e_tau for both aquifers and each r; the range [1e-6, 1e4]/t is widened by a decade at both ends until the
    values of that r change by less than 1e-4 of the largest |value|. The panel density (nodes/10 panels over
    the first 10 decades) is kept when the range grows; for r > 0 the panels also follow the J0 half-period.
    Returns dict (values[a, ir], eigen-form values, widenings and flags per r)."""
    t = float(np.sum(taus))
    sstar = 1.0 / t
    ppd = (nodes // 10) / 10.0
    tol = B4["part2"]["hankel"]["stability_tolerance_rel"]
    aqn = 2 if sysp["case"] == "b" else 1
    vals = np.full((aqn, len(rs)), np.nan)
    vals_e = np.full((aqn, len(rs)), np.nan)
    info = []
    scale = None
    for ir, r in enumerate(rs):
        lo, hi = 1e-6 * sstar, 1e4 * sstar
        prev, ch, rec = None, None, None
        for it in range(21):
            g = grid_r(lo, hi, r, ppd, osc=osc)
            if g is None:
                rec = dict(r=r, resolved=False, reason=f"more than {PANEL_CAP} panels", widenings=it, range=[lo, hi])
                break
            s, w = g
            Cd, Kd, off = chain(sysp, M, s)
            f = np.zeros(Cd.size)
            f[-1] = 1.0
            ys = stepped(Cd, Kd, off, taus, [f] * len(taus))
            y, ye = semi(Cd, Kd, off, t, f, taus)
            aq = [0, Cd.size - 1] if sysp["case"] == "b" else [Cd.size - 1]
            Tq = [sysp.get("T1", 1.0), 1.0] if sysp["case"] == "b" else [1.0]
            jr = j0(r * np.sqrt(s))
            v = np.array([np.sqrt(Tq[a]) * np.sum(w * (ys - y)[:, aq[a]] * jr) for a in range(aqn)])
            ve = np.array([np.sqrt(Tq[a]) * np.sum(w * (ye - y)[:, aq[a]] * jr) for a in range(aqn)])
            if prev is not None:
                sc = max(np.max(np.abs(v)), scale or 0.0, 1e-300)
                ch = float(np.max(np.abs(v - prev)) / sc)
                if ch < tol:
                    rec = dict(r=r, resolved=True, widenings=it, change=ch, range=[lo, hi], nodes=int(s.size))
                    break
            prev = v
            lo, hi = lo / 10, hi * 10
        if rec is None:
            rec = dict(r=r, resolved=False, reason="not stable after 20 widenings", widenings=it, change=ch,
                       range=[lo, hi])
        if rec["resolved"]:
            vals[:, ir], vals_e[:, ir] = v, ve
            if ir == 0:
                scale = float(np.max(np.abs(v)))
        info.append(rec)
    return dict(values=vals, values_eigen_form=vals_e, per_r=info, t=t,
                unstable=not all(q["resolved"] for q in info),
                widenings=max(q["widenings"] for q in info))


def p2_system(args):
    """One random system: all M, n, f; e_tau, B3 and B4 ratios."""
    k, X = args
    p2 = B4["part2"]
    sysp = dict(case="b", g=X[1], tc=X[2] / X[1], S1=X[3], T1=X[4])
    t_n = X[0] * sysp["tc"]
    rs = [0.0, 1.0]
    out = []
    # e_M (semi-discrete - exact) at t_n from core, r = 1 and r = 0
    sy = C.build_case("b", np.atleast_2d(X))
    for M in p2["M"]:
        eM1 = C.evaluate(sy, C.N_MAIN, Ms=[float(M)], t=np.array([t_n]))["e"][0, 0]
        eM0 = C.evaluate(sy, C.N_MAIN, Ms=[float(M)], t=np.array([t_n]), r0=True)["e"][0, 0]
        eps = sysp["tc"] / M ** 2
        for n in p2["n_steps"]:
            for f in p2["f"]:
                taus = geo_steps(n, f)
                taus = taus / taus.sum() * t_n
                ct = c_tau(taus)
                h = e_tau_hankel(sysp, M, taus, rs, p2["hankel"]["nodes"])
                chk = None
                if (k + M + n) % 10 == 0:
                    h2 = e_tau_hankel(sysp, M, taus, rs, 2 * p2["hankel"]["nodes"], osc=2)
                    dv = np.abs(h2["values"] - h["values"])
                    if np.any(np.isfinite(dv)):
                        chk = float(np.nanmax(dv) / max(np.nanmax(np.abs(h["values"])), 1e-300))
                for a, aname in ((1, "pumped"), (0, "other")):
                    for ir, r in enumerate(rs):
                        res_r = h["per_r"][ir]
                        et = float(h["values"][a, ir])
                        eM = float((eM0 if r == 0 else eM1)[1 if a == 1 else 0])
                        full = et + eM
                        b4 = C1 * eps / t_n + ct
                        out.append(dict(system=k, M=M, n=n, f=f, group=aname, r=r, resolved=res_r["resolved"],
                                        e_tau=et, e_tau_eigen_form=float(h["values_eigen_form"][a, ir]), c_tau=ct,
                                        ratio_B3=abs(et) / ct, e_M=eM, full=full, B4_bound=b4, ratio_B4=abs(full) / b4,
                                        widenings=res_r["widenings"], not_resolved_reason=res_r.get("reason"),
                                        resolution_check=chk, eps_over_t=eps / t_n,
                                        r2S_over_4Tt=r * r / (4 * t_n)))
    return out


def part3(log):
    p3 = B4["part3"]
    sysp = dict(case="a", g=1e-7, tc=1e-3 / 1e-7)
    M = 4
    sb = p3["steps_before"]
    tb = sb["tau_1"] * sb["f"] ** np.arange(sb["n"], dtype=float)
    t30 = tb.sum()
    res = {}
    t_req = tb[-1] * sb["f"]
    for var in ("i", "ii"):
        if var == "i":
            ta = tb[-1] * sb["f"] ** np.arange(1, 41, dtype=float)
        else:
            ta = 0.01 * t_req * sb["f"] ** np.arange(0, 40, dtype=float)
        rows = []
        for kk in range(1, 41):
            taus = np.r_[tb, ta[:kk]]
            t = taus.sum()
            src_A = [1.0] * sb["n"] + [2.0] * kk
            src_B = [1.0] * (sb["n"] + kk)
            sstar = 1.0 / (t - t30)
            lo, hi = 1e-8 * sstar, 1e6 * sstar
            prev = None
            for it in range(21):
                s, w = gl_ln(lo, hi)
                Cd, Kd, off = chain(sysp, M, s)
                f1 = np.zeros(Cd.size)
                f1[-1] = 1.0
                yA = stepped(Cd, Kd, off, taus, [f1 * q for q in src_A])
                yB = stepped(Cd, Kd, off, taus, [f1 * q for q in src_B])
                (ydq,) = semi(Cd, Kd, off, t - t30, f1)
                val = np.sum(w * ((yA - yB) - ydq)[:, -1])
                if prev is not None and abs(val - prev) <= 1e-4 * abs(val):
                    break
                prev = val
                lo, hi = lo / 10, hi * 10
            ct = c_tau(ta[:kk])
            rows.append(dict(step=kk, t_after_change=t - t30, error_U_dQ=val, c_tau=ct, widenings=it))
        res[var] = rows
    ii = res["ii"]
    k_req = next(r["step"] for r in ii if r["t_after_change"] >= t_req)
    res["t_req"] = t_req
    res["ii_first_step_reaching_t_req"] = k_req
    log(f"part3: i steps 1,2,5,10: {[round(100 * abs(res['i'][k - 1]['error_U_dQ']), 2) for k in (1, 2, 5, 10)]} %; "
        f"ii step {k_req}: {100 * abs(ii[k_req - 1]['error_U_dQ']):.2f} %")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = C.Run(__file__, "b4")
    t0 = time.time()
    r1, rows = part1(run.log)
    p2 = B4["part2"]
    rng = np.random.default_rng(p2["seed"])
    L, _ = C.sample("b", p2["n_systems"], rng)
    X = 10 ** L
    W, winfo = C.workers()
    with ProcessPoolExecutor(W) as pool:
        parts = list(pool.map(p2_system, [(k, X[k]) for k in range(len(X))]))
    allr = [r for p in parts for r in p]
    run.log(f"part2: {len(allr)} values ({time.time() - t0:.0f} s)")
    summ = {}
    for g in ("pumped", "other"):
        sel = [r for r in allr if r["group"] == g and r["resolved"]]
        nres = [r for r in allr if r["group"] == g and not r["resolved"]]
        summ[g] = dict(n_rows=len(sel) + len(nres), n_not_resolved=len(nres),
                       not_resolved_r_values=sorted({r["r"] for r in nres}),
                       not_resolved_min_r2S_over_4Tt=min((r["r2S_over_4Tt"] for r in nres), default=None),
                       max_ratio_B3=max(r["ratio_B3"] for r in sel), max_ratio_B4=max(r["ratio_B4"] for r in sel),
                       violations_B3=sum(r["ratio_B3"] > 1 + 2e-4 for r in sel),
                       violations_B4=sum(r["ratio_B4"] > 1 + 2e-4 for r in sel),
                       deliberate_0_9=sum(abs(r["e_tau"]) > 0.9 * r["c_tau"] for r in sel),
                       worst_B3=max(sel, key=lambda r: r["ratio_B3"]), worst_B4=max(sel, key=lambda r: r["ratio_B4"]))
    rr = [r for r in allr if r["resolved"]]
    stepping_vs_eigen = max(abs(r["e_tau"] - r["e_tau_eigen_form"]) / max(r["c_tau"], 1e-300) for r in rr)
    res_chk = [r["resolution_check"] for r in allr if r["resolution_check"] is not None]
    run.log(f"part2: B3 max ratio pumped {summ['pumped']['max_ratio_B3']:.4f}, other {summ['other']['max_ratio_B3']:.4f}; "
            f"B4 {summ['pumped']['max_ratio_B4']:.4f}, {summ['other']['max_ratio_B4']:.4f}; "
            f"0.9 c_tau exceeded {summ['pumped']['deliberate_0_9'] + summ['other']['deliberate_0_9']} times")
    r3 = part3(run.log)
    res = dict(part1=r1, part2=dict(summary=summ, stepping_vs_eigen_form_max_over_c_tau=stepping_vs_eigen,
                                    resolution_check_max_rel=max(res_chk) if res_chk else None,
                                    not_resolved_rows=sum(not r["resolved"] for r in allr),
                                    panel_cap=PANEL_CAP, rows=allr),
               part3=r3, deliberate_B3_0_9_detected=(summ["pumped"]["deliberate_0_9"] + summ["other"]["deliberate_0_9"]) > 0,
               compute_time_s=round(time.time() - t0, 1))
    run.save(res, rows=rows, suffix="_repro" if a.repro else "", workers=W, seeds=dict(part1=B4["part1"]["random_sequences"]["seed"], part2=p2["seed"]))
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b4.json', C.OUT / 'b4_repro.json')}")


if __name__ == "__main__":
    main()
