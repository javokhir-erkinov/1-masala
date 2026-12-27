"""A1: model without aquitard storage, sufficient conditions S1-S4 (the criteria stage, A1).

s: with storage (exact layered columns), s0: without ('none': one cell k = K'/b', eps = 0, i.e. port (0, 0, K'/b')),
D = (s0 - s)/U_ij, S'_a = int S'_s dz, well in aquifer j. Three confined aquifers, two aquitards between them, outer
faces of aquifers 1 and 3 closed, no outer aquitard. F_j = L^-1{(1/p)[Ln(1/G1_jj) - Ln(1/G0_jj)]}, G = B(p)^-1
(core.assemble, no horizontal flow).
  S1: D_i >= 0 in every aquifer;  S2: D_j <= F_j;  S3: F_j <= ln(1 + sum S'_a/S_j);
  S4: D_i <= (pi/2) sum S'_a/sqrt(S_i S_j), i != j.
20 000 random systems x 10 (r, t) x 3 j (b3 case-c ranges, 1-3 materials per aquitard); rounding rule, 40-digit
evaluation of ill-conditioned and flagged points, Nelder-Mead refinement of the 30 largest ratios per check with
40-digit confirmation; deliberate errors; table of the largest D_2 against ln(1 + sum S'_a/S_2).
Double: core.build_case / core.evaluate (D) and core.ports_of + core.assemble + numpy.linalg.inv + core.invert (F);
40 digits: core.mp_case + core.mp_quantity('e') (D) and core.mp_B + mpmath (F) with r11_contours_fast.talbot_mp.

Usage: python experiments/criteria/a1_no_storage.py [--repro]
  --repro: the seed-17091 subset of systems (double pass) and the first 10 ill-conditioned 40-digit points again,
           compared with the subset stored by the main run.
"""
import argparse
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from mpmath import mp

import criteria_common as K
import b3_suprema as B3S

C = K.C15
CFG = K.CFG["a1_no_storage"]
L1 = K.CFG["thresholds"]["L1"]
EXP = K.CFG["expected"]["A1"]
RNG_B3 = C.CFG["b3"]["ranges"]
SAMP = CFG["sampling"]
TAB = CFG["table"]
NS, NP = int(SAMP["n_systems"]), int(SAMP["pairs_per_system"])
CHUNK = int(SAMP["chunk_systems"])
TOLV = float(L1["rounding_tolerance"])         # 1e-7
FLAG_THR = 1e-8
ILL_S, ILL_EIG = 1e-6, 1e12
MP_ILL_MAX, MP_FLAG_MAX, TOP = 6000, 300, int(CFG["refine"]["top"])
NM_IT = 150
F_FLOOR = 1e-6
PI2 = math.pi / 2
CHECKS = ("S1", "S2", "S3", "S4")
SUBSET_N = 400
LOG10 = math.log10


# ------------------------------------------------------------------ sampling
def lu(rng, key, size):
    lo, hi = RNG_B3[key]
    return 10.0 ** rng.uniform(LOG10(lo), LOG10(hi), size)


def sample_main(seed, n):
    """All random numbers of the main sample, drawn in a fixed order (independent of the worker count)."""
    rng = np.random.default_rng(seed)
    S = dict(S1=lu(rng, "S1_over_S2", n), S3=lu(rng, "S1_over_S2", n), T1=lu(rng, "T1_over_T2", n),
             T3=lu(rng, "T1_over_T2", n), g1=lu(rng, "r_over_B_sq", n), g2=lu(rng, "r_over_B_sq", n),
             Sp1=lu(rng, "Sp_over_S2", n), Sp2=lu(rng, "Sp_over_S2", n))
    S["nm"] = rng.integers(1, 4, (n, 2))
    S["d"] = 10.0 ** rng.uniform(0, 1, (n, 2, 3))
    S["kap"] = 10.0 ** rng.uniform(0, 3, (n, 2, 3))
    S["sig"] = 10.0 ** rng.uniform(0, 3, (n, 2, 3))
    S["ur"] = rng.random((n, NP))
    S["ut"] = rng.random((n, NP))
    return S


def col_dict(nm, d, kap, sig):
    """Normalised column shapes (cells = materials) for core.column_spec; inactive entries 1."""
    act = np.arange(3)[None, :] < nm[:, None]
    d = np.where(act, d, 0.0)
    d = np.where(act, d / d.sum(1, keepdims=True), 1.0)
    kap = np.where(act, kap, 1.0)
    sig = np.where(act, sig, 1.0)
    return dict(d=d, kap=kap, sig=sig, n=nm.astype(int), md=d.copy(), mkap=kap.copy(), msig=sig.copy(),
                nm=nm.astype(int))


def r2_range(g1, g2):
    lo_, hi_ = RNG_B3["r_over_B_sq"]
    return np.maximum(lo_ / g1, lo_ / g2), np.minimum(hi_ / g1, hi_ / g2)


def points_of(S, sid, q, j):
    """X (n, 9) of core case c (r = 1 scaling: (r/B_k)^2 = g_k r^2, t/t_c1 unchanged), wells and columns."""
    g1, g2 = S["g1"][sid], S["g2"][sid]
    lo, hi = r2_range(g1, g2)
    r2 = np.exp(np.log(lo) + S["ur"][sid, q] * (np.log(hi) - np.log(lo)))
    tlo, thi = RNG_B3["t_over_tc"]
    tq = 10.0 ** (LOG10(tlo) + S["ut"][sid, q] * (LOG10(thi) - LOG10(tlo)))
    X = np.stack([tq, g1 * r2, S["Sp1"][sid], S["S1"][sid], S["T1"][sid], S["S3"][sid], S["T3"][sid], g2 * r2,
                  S["Sp2"][sid]], 1)
    cols = [col_dict(S["nm"][sid, a], S["d"][sid, a], S["kap"][sid, a], S["sig"][sid, a]) for a in range(2)]
    return X, np.asarray(j, int), cols


def expand(idx):
    sid = np.repeat(idx, NP * 3)
    q = np.tile(np.repeat(np.arange(NP), 3), len(idx))
    j = np.tile(np.arange(3), len(idx) * NP)
    return sid, q, j


# ------------------------------------------------------------------ double evaluation
def build(X, j, cols):
    """core case c with the exact layered columns; the discrete variant replaced by 'none' (one cell k = K'/b',
    eps = 0: core.cell_port('cell', g, 0) = (0, 0, g))."""
    sy = C.build_case("c", X, j, cols)
    for a, (_, s) in enumerate(sy.aq):
        g = X[:, 1] if a == 0 else X[:, 7]
        s["k"] = g[:, None].copy()
        s["eps"] = np.zeros((len(g), 1))
        s["n"] = np.ones(len(g), int)
    return sy


def F_image(sy, p):
    ex = [C.ports_of(s, p, "exact") for _, s in sy.aq]
    no = [C.ports_of(s, p, "discrete") for _, s in sy.aq]
    B1, _ = C.assemble(sy, p, ex)
    B0, _ = C.assemble(sy, p, no)
    G1, G0 = np.linalg.inv(B1), np.linalg.inv(B0)
    ii = np.arange(p.shape[0])[:, None]
    kk = np.arange(p.shape[1])[None, :]
    jj = sy.j[:, None]
    return (np.log(1 / G1[ii, kk, jj, jj]) - np.log(1 / G0[ii, kk, jj, jj])) / p


def values(X, j, cols, n):
    """D (npts, 3), H (npts, 3), F_j (npts) with n Talbot nodes."""
    sy = build(X, j, cols)
    r = C.evaluate(sy, n, discrete=True)
    F = C.invert(lambda p: F_image(sy, p), sy.t, n)
    return r["e"][0], r["H"], F


def ill_conditioned(X, j, cols):
    sy = build(X, j, cols)
    p = (1.0 / sy.t)[:, None].astype(complex)
    ex = [C.ports_of(s, p, "exact") for _, s in sy.aq]
    B, _ = C.assemble(sy, p, ex)
    Dg = 1.0 / np.sqrt(sy.T)
    A = Dg[:, :, None] * B[:, 0].real * Dg[:, None, :]
    with np.errstate(all="ignore"):
        lam = np.linalg.eigvalsh(A)
        ratio = np.abs(lam).max(1) / np.abs(lam).min(1)
    Sj = sy.S[np.arange(len(j)), j]
    smin = np.minimum(X[:, 2], X[:, 8]) / Sj
    ill = (smin < ILL_S) | ~(ratio <= ILL_EIG)
    return ill, ratio, smin


def checks_of(D, F, X, j, Sp_factor3=1.0, s4_coef=PI2):
    """Check ratios and violations. Returns dict of arrays."""
    n = len(j)
    ar = np.arange(n)
    S = np.stack([X[:, 3], np.ones(n), X[:, 5]], 1)
    Sj = S[ar, j]
    Sps = X[:, 2] + X[:, 8]
    Dj = D[ar, j]
    lnb = np.log1p(Sps / (Sp_factor3 * Sj))
    with np.errstate(all="ignore"):
        r2 = np.where(F > F_FLOOR, Dj / F, np.nan)
        r3 = F / lnb
        r4i = D * np.sqrt(S * Sj[:, None]) / Sps[:, None]
    r4i[ar, j] = -np.inf
    i4 = np.argmax(r4i, 1)
    r4 = r4i[ar, i4]
    adj = np.abs(np.arange(3)[None, :] - j[:, None]) == 1
    r4a = np.where(adj, r4i, -np.inf).max(1)
    r4n = np.where(~adj & (np.arange(3)[None, :] != j[:, None]), r4i, -np.inf).max(1)
    b4 = s4_coef * Sps[:, None] / np.sqrt(S * Sj[:, None])
    v4 = (D - b4 > TOLV * np.maximum(1, b4))
    v4[ar, j] = False
    return dict(r1=D.min(1), i1=np.argmin(D, 1), r2=r2, r3=r3, r4=r4, i4=i4, r4_adj=r4a, r4_non=r4n,
                v1=D.min(1) < -TOLV, v2=Dj - F > TOLV * np.maximum(1, F), v3=F - lnb > TOLV * np.maximum(1, lnb),
                v4=v4.any(1), lnb=lnb, Dj=Dj)


def chunk_task(args):
    """Double pass of one chunk of systems: all pairs, all j, n = 28 and 24."""
    seed, idx = args
    S = sample_main(seed, NS)
    sid, q, j = expand(np.asarray(idx))
    X, j, cols = points_of(S, sid, q, j)
    ill, eig, smin = ill_conditioned(X, j, cols)
    D28, H28, F28 = values(X, j, cols, C.N_MAIN)
    D24, _, F24 = values(X, j, cols, C.N_CHECK)
    c28, c24 = checks_of(D28, F28, X, j), checks_of(D24, F24, X, j)
    dif = np.max(np.abs(D28 - D24), 1)
    for k in ("r1", "r2", "r3", "r4"):
        a, b = c28[k], c24[k]
        d = np.where(np.isfinite(a) & np.isfinite(b), np.abs(a - b), np.where(np.isfinite(a) == np.isfinite(b), 0, np.inf))
        dif = np.maximum(dif, d)
    flag = ~(dif <= FLAG_THR)
    e3 = checks_of(D28, F28, X, j, Sp_factor3=3.0)
    e4 = checks_of(D28, F28, X, j, s4_coef=0.1)
    out = dict(sid=sid, q=q, j=j, ill=ill, eig=eig, smin=smin, flag=flag, dif=dif, D=D28, F=F28,
               Sps=X[:, 2] + X[:, 8], err_S3=e3["v3"], err_S4=e4["v4"])
    for k in ("r1", "i1", "r2", "r3", "r4", "i4", "r4_adj", "r4_non", "v1", "v2", "v3", "v4", "lnb"):
        out[k] = c28[k]
    return out


# ------------------------------------------------------------------ 40 digits
def mp_values(X, j, cols):
    """40-digit D_i (3) and F_j at one point (arrays of one row)."""
    sy = build(X, j, cols)
    sp, cM, cX = C.mp_case(sy, 0)
    t = float(sy.t[0])
    D = C.mp_quantity(sp, cM, cX, t, "e")
    tal = C._talbot_mp()
    with mp.workdps(C.MP_DPS):
        spm = dict(sp)
        spm["T"] = [mp.mpf(x) for x in sp["T"]]
        spm["S"] = [mp.mpf(x) for x in sp["S"]]
        jj = sp["j"]

        def F(p):
            G1 = mp.inverse(C.mp_B(spm, p, cX))
            G0 = mp.inverse(C.mp_B(spm, p, cM))
            return ((mp.log(1 / G1[jj, jj]) - mp.log(1 / G0[jj, jj])) / p,)
        Fv = float(tal(F, mp.mpf(t), C.MP_N)[0])
    return np.array(D, float), Fv


def mp_task(args):
    """args: (kind, payload): 'main' (seed, sid, q, j) or 'X' (X row, j, cols of one row)."""
    kind, pl = args
    if kind == "main":
        seed, sid, q, j = pl
        S = sample_main(seed, NS)
        X, jj, cols = points_of(S, np.array([sid]), np.array([q]), np.array([j]))
    else:
        X, jj, cols = pl
    D, F = mp_values(X, jj, cols)
    c = checks_of(D[None, :], np.array([F]), X, jj)
    return dict(D=D.tolist(), F=F, **{k: float(c[k][0]) if k[0] == "r" else (int(c[k][0]) if k[0] == "i" else bool(c[k][0]))
                                     for k in ("r1", "i1", "r2", "r3", "r4", "i4", "r4_adj", "r4_non", "v1", "v2", "v3", "v4")})


# ------------------------------------------------------------------ Nelder-Mead
def nm_objective(check, X, j, cols):
    D, _, F = values(X, j, cols, C.N_MAIN)
    c = checks_of(D, F, X, j)
    if check == "S1":
        return c["r1"]
    v = c["r2"] if check == "S2" else (c["r3"] if check == "S3" else c["r4"])
    return -np.where(np.isfinite(v), v, -np.inf)


def nm_task(args):
    check, X0, j0, cols0 = args
    lo, hi = C.case_box("c")
    L0 = np.clip(np.log10(X0), lo, hi)

    def fun(Ll, rows):
        cs = [{k: v[rows] for k, v in c.items()} for c in cols0]
        return nm_objective(check, 10.0 ** Ll, j0[rows], cs)
    Lb, fb = B3S._nm_tracked(fun, L0, lo, hi, NM_IT)
    Xb = 10.0 ** Lb
    D, _, F = values(Xb, j0, cols0, C.N_MAIN)
    D24, _, F24 = values(Xb, j0, cols0, C.N_CHECK)
    c28, c24 = checks_of(D, F, Xb, j0), checks_of(D24, F24, Xb, j0)
    key = {"S1": "r1", "S2": "r2", "S3": "r3", "S4": "r4"}[check]
    return dict(check=check, X=Xb, j=j0, value=c28[key], value24=c24[key], fb=fb)


# ------------------------------------------------------------------ table
def table_task(args):
    """One value of x = sum S'_a/S_2: n_random samples (well and observation in aquifer 2), top 10 refined by
    Nelder-Mead (x fixed), the 3 largest refined values in 40 digits."""
    seed, kx, x = args
    rng = np.random.default_rng([seed, kx])
    n = int(TAB["n_random"])
    S1, S3 = lu(rng, "S1_over_S2", n), lu(rng, "S1_over_S2", n)
    T1, T3 = lu(rng, "T1_over_T2", n), lu(rng, "T1_over_T2", n)
    g1, g2 = lu(rng, "r_over_B_sq", n), lu(rng, "r_over_B_sq", n)
    w = rng.random(n)
    nm = rng.integers(1, 4, (n, 2))
    d = 10.0 ** rng.uniform(0, 1, (n, 2, 3))
    kap = 10.0 ** rng.uniform(0, 3, (n, 2, 3))
    sig = 10.0 ** rng.uniform(0, 3, (n, 2, 3))
    ur, ut = rng.random(n), rng.random(n)
    lo, hi = r2_range(g1, g2)
    r2 = np.exp(np.log(lo) + ur * (np.log(hi) - np.log(lo)))
    tlo, thi = RNG_B3["t_over_tc"]
    tq = 10.0 ** (LOG10(tlo) + ut * (LOG10(thi) - LOG10(tlo)))
    X = np.stack([tq, g1 * r2, w * x, S1, T1, S3, T3, g2 * r2, (1 - w) * x], 1)
    cols = [col_dict(nm[:, a], d[:, a], kap[:, a], sig[:, a]) for a in range(2)]
    j = np.ones(n, int)
    ill, _, _ = ill_conditioned(X, j, cols)
    D28, _, _ = values(X, j, cols, C.N_MAIN)
    D24, _, _ = values(X, j, cols, C.N_CHECK)
    v = D28[:, 1]
    flag = ~(np.abs(v - D24[:, 1]) <= FLAG_THR)
    okm = ~ill & ~flag & np.isfinite(v)
    top = np.flatnonzero(okm)[np.argsort(-v[okm])][:int(TAB["refine_top"])]
    blo, bhi = C.case_box("c")
    keep = [0, 1, 3, 4, 5, 6, 7]                    # t/tc1, G1', S1, T1, S3, T3, G2' (log10); + u = log10(S'1/S'2)
    lo8 = np.concatenate([blo[keep], [-8.0]])
    hi8 = np.concatenate([bhi[keep], [8.0]])

    def to_X(L8):
        L8 = np.atleast_2d(L8)
        ww = 1.0 / (1.0 + 10.0 ** (-L8[:, 7]))
        return np.stack([10 ** L8[:, 0], 10 ** L8[:, 1], ww * x, 10 ** L8[:, 2], 10 ** L8[:, 3], 10 ** L8[:, 4],
                         10 ** L8[:, 5], 10 ** L8[:, 6], (1 - ww) * x], 1)
    Xt = X[top]
    with np.errstate(divide="ignore"):
        u0 = np.clip(np.log10(Xt[:, 2] / Xt[:, 8]), -8, 8)
    L0 = np.clip(np.concatenate([np.log10(Xt[:, keep]), u0[:, None]], 1), lo8, hi8)
    ct = [{k: vv[top] for k, vv in c.items()} for c in cols]
    jt = j[top]

    def fun(L8, rows):
        cs = [{k: vv[rows] for k, vv in c.items()} for c in ct]
        Dd, _, _ = values(to_X(L8), jt[rows], cs, C.N_MAIN)
        return -Dd[:, 1]
    Lb, fb = B3S._nm_tracked(fun, L0, lo8, hi8, int(TAB["nm_iterations"]))
    Xb = to_X(Lb)
    Db, _, _ = values(Xb, jt, ct, C.N_MAIN)
    order = np.argsort(-Db[:, 1])[:3]
    conf = []
    for k in order:
        cs = [{kk: vv[[k]] for kk, vv in c.items()} for c in ct]
        Dm, Fm = mp_values(Xb[[k]], jt[[k]], cs)
        conf.append(dict(double=float(Db[k, 1]), value_40=float(Dm[1]), F_40=Fm, X=Xb[k].tolist(),
                         columns=[{kk: np.asarray(vv[k]).tolist() for kk, vv in c.items()} for c in ct]))
    best = max(conf, key=lambda c_: c_["value_40"])
    return dict(x=x, k=kx, n=n, n_ill=int(ill.sum()), n_flag=int((flag & ~ill).sum()),
                largest_random=float(v[top[0]]) if len(top) else None, largest_D2=best["value_40"],
                ln1px=math.log1p(x), ratio=best["value_40"] / math.log1p(x), F_at_largest=best["F_40"],
                largest_point=best["X"], confirmed=conf)


# ------------------------------------------------------------------ main
def subset_indices():
    rng = np.random.default_rng(K.CFG["reproducibility"]["subset_seed"])
    return np.sort(rng.choice(NS, SUBSET_N, replace=False))


def run_pass(ex, seed, systems, run):
    chunks = [systems[i:i + CHUNK] for i in range(0, len(systems), CHUNK)]
    outs = []
    t0 = time.time()
    for i, o in enumerate(ex.map(chunk_task, [(seed, c) for c in chunks])):
        outs.append(o)
        if (i + 1) % 10 == 0 or i + 1 == len(chunks):
            run.log(f"   double pass: {i + 1}/{len(chunks)} chunks ({time.time() - t0:.0f} s)")
    return {k: np.concatenate([o[k] for o in outs]) for k in outs[0]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    extra = [K.ROOT / "experiments" / "bounds" / "b3_suprema.py", K.ROOT / "experiments" / "revision" / "r11_contours_fast.py"]
    run = K.Run(__file__, "a1_no_storage", extra=extra)
    seed = int(SAMP["seed"])
    nw, info = K.workers()
    run.log(f"A1: {NS} systems x {NP} pairs x 3 j, seed {seed}; workers {nw} ({info})")
    sub = subset_indices()
    with ProcessPoolExecutor(nw) as ex:
        if a.repro:
            P = run_pass(ex, seed, sub, run)
            prev = json.loads((K.OUT / "a1_no_storage_subset.json").read_text(encoding="utf-8"))["results"]
            mp_pts = prev["mp_points"]
            mpv = list(ex.map(mp_task, [("main", (seed, m["sid"], m["q"], m["j"])) for m in mp_pts]))
            res = dict(subset=subset_payload(P), mp_points=[dict(m, **{"D": v["D"], "F": v["F"]})
                                                            for m, v in zip(mp_pts, mpv)])
            run.save(res, suffix="_subset_repro", workers=nw)
            cmp = K.compare(K.OUT / "a1_no_storage_subset.json", K.OUT / "a1_no_storage_subset_repro.json")
            run.log(f"repro comparison (subset of {SUBSET_N} systems, seed {K.CFG['reproducibility']['subset_seed']}, "
                    f"and {len(mp_pts)} 40-digit points): {cmp}")
            return
        P = run_pass(ex, seed, np.arange(NS), run)
        npts = len(P["j"])
        ill, flag = P["ill"], P["flag"] & ~P["ill"]
        acc = ~P["ill"] & ~P["flag"]
        run.log(f"double pass: {npts} points; ill-conditioned {int(ill.sum())} ({ill.mean():.4f}); flagged "
                f"(well-conditioned) {int(flag.sum())}; accepted {int(acc.sum())}")
        # ---- values per check (double, accepted only) and candidates for 40 digits
        val = {"S1": P["r1"], "S2": P["r2"], "S3": P["r3"], "S4": P["r4"]}
        sgn = {"S1": -1.0, "S2": 1.0, "S3": 1.0, "S4": 1.0}      # larger sgn*value = closer to the bound
        bound_rel = {"S1": None, "S2": 1.0, "S3": 1.0, "S4": PI2}
        viol_d = P["v1"] | P["v2"] | P["v3"] | P["v4"]
        mp_set = {}

        def score(k, idxs):
            v = sgn[k] * val[k][idxs]
            return np.where(np.isfinite(v), v, -np.inf)
        # ill-conditioned: priority = largest double ratio relative to its bound over S2-S4, then smallest D (S1)
        ii = np.flatnonzero(ill)
        with np.errstate(all="ignore"):
            pr = np.nanmax(np.stack([np.where(np.isfinite(P["r2"][ii]), P["r2"][ii], -np.inf),
                                     np.where(np.isfinite(P["r3"][ii]), P["r3"][ii], -np.inf),
                                     np.where(np.isfinite(P["r4"][ii]), P["r4"][ii] / PI2, -np.inf)], 0), 0)
        d1 = np.where(np.isfinite(P["r1"][ii]), P["r1"][ii], np.inf)
        order = np.lexsort((d1, -pr))
        ill_eval = ii[order][:MP_ILL_MAX]
        for i in ill_eval:
            mp_set[int(i)] = "ill"
        # flagged well-conditioned: would enter the top 30 or exceed a bound (at most 300 per check, largest first)
        fl_counts = {}
        for k in CHECKS:
            accv = score(k, np.flatnonzero(acc))
            kth = np.sort(accv)[-TOP] if accv.size >= TOP else -np.inf
            fi = np.flatnonzero(flag)
            fv = score(k, fi)
            vk = {"S1": P["v1"], "S2": P["v2"], "S3": P["v3"], "S4": P["v4"]}[k][fi]
            cand = fi[(fv > kth) | vk]
            cand = cand[np.argsort(-score(k, cand))][:MP_FLAG_MAX]
            fl_counts[k] = int(len(cand))
            for i in cand:
                mp_set.setdefault(int(i), "flagged")
        # accepted points with a double violation: confirmed in 40 digits
        for i in np.flatnonzero(acc & viol_d):
            mp_set.setdefault(int(i), "violation")
        n_flag_discarded = int(flag.sum()) - len([1 for v in mp_set.values() if v == "flagged"])
        run.log(f"40-digit points: ill {len(ill_eval)} of {len(ii)} (cap {MP_ILL_MAX}), flagged {fl_counts}, "
                f"accepted with a double violation {int((acc & viol_d).sum())}")
        keys = sorted(mp_set)
        t0 = time.time()
        mpres = {}
        for i, v in zip(keys, ex.map(mp_task, [("main", (seed, int(P["sid"][i]), int(P["q"][i]), int(P["j"][i])))
                                               for i in keys], chunksize=4)):
            mpres[i] = v
            if len(mpres) % 500 == 0:
                run.log(f"   40-digit: {len(mpres)}/{len(keys)} ({time.time() - t0:.0f} s)")
        run.log(f"40-digit evaluation of {len(keys)} points done ({time.time() - t0:.0f} s)")
        # ---- combined values: accepted double + 40-digit
        use = acc.copy()
        comb = {k: np.where(use, val[k], np.nan) for k in CHECKS}
        for k in ("r4_adj", "r4_non"):
            comb[k] = np.where(use, P[k], np.nan)
        for i, v in mpres.items():
            for k, rk in zip(CHECKS, ("r1", "r2", "r3", "r4")):
                comb[k][i] = v[rk]
            comb["r4_adj"][i] = v["r4_adj"]
            comb["r4_non"][i] = v["r4_non"]
        # ---- Nelder-Mead from the 30 largest per check
        S = sample_main(seed, NS)
        nm_out, nm_conf = {}, {}
        jobs = []
        for k in CHECKS:
            v = sgn[k] * comb[k]
            v = np.where(np.isfinite(v), v, -np.inf)
            top = np.argsort(-v)[:TOP]
            wc = [i for i in top if not P["ill"][i]]
            nm_out[k] = dict(top=[int(i) for i in top], well_conditioned=[int(i) for i in wc],
                             ill_conditioned_start=[int(i) for i in top if P["ill"][i]])
            if wc:
                wc = np.array(wc)
                X0, j0, c0 = points_of(S, P["sid"][wc], P["q"][wc], P["j"][wc])
                jobs.append((k, X0, j0, c0))
        t0 = time.time()
        for r in ex.map(nm_task, jobs):
            nm_out[r["check"]]["end"] = r
        run.log(f"Nelder-Mead done ({time.time() - t0:.0f} s)")
        # 40-digit confirmation of start (if not yet) and end points
        cj = []
        for k in CHECKS:
            for i in nm_out[k]["well_conditioned"]:
                if i not in mpres:
                    cj.append(("start", k, i, ("main", (seed, int(P["sid"][i]), int(P["q"][i]), int(P["j"][i])))))
            e = nm_out[k].get("end")
            if e is not None:
                Xb, jb = e["X"], e["j"]
                wc = np.array(nm_out[k]["well_conditioned"])
                _, _, cb = points_of(S, P["sid"][wc], P["q"][wc], P["j"][wc])
                for r_ in range(len(jb)):
                    cs = [{kk: vv[[r_]] for kk, vv in c.items()} for c in cb]
                    cj.append(("end", k, r_, ("X", (Xb[[r_]], jb[[r_]], cs))))
        t0 = time.time()
        conf = list(ex.map(mp_task, [c[3] for c in cj], chunksize=2))
        run.log(f"40-digit confirmation of {len(cj)} Nelder-Mead start/end points ({time.time() - t0:.0f} s)")
        for (what, k, i, _), v in zip(cj, conf):
            if what == "start":
                mpres[i] = v
                for kk, rk in zip(CHECKS, ("r1", "r2", "r3", "r4")):
                    comb[kk][i] = v[rk]
            nm_conf.setdefault(k, []).append(dict(what=what, index=int(i), **v))
        # ---- table
        xs = [10.0 ** (kk / 2) for kk in range(-6, 11)]
        t0 = time.time()
        table = list(ex.map(table_task, [(int(TAB["seed"]), kk, x) for kk, x in enumerate(xs)]))
        run.log(f"table done ({time.time() - t0:.0f} s)")
    # ---- statistics
    rk = {"S1": "r1", "S2": "r2", "S3": "r3", "S4": "r4"}
    stats = {}
    for k in CHECKS:
        v = comb[k]
        finite = np.isfinite(v)
        cand_end = [c for c in nm_conf.get(k, []) if c["what"] == "end"]
        endv = np.array([c[rk[k]] for c in cand_end if np.isfinite(c[rk[k]])]) if cand_end else np.array([])
        if k == "S1":
            i = int(np.nanargmin(np.where(finite, v, np.inf)))
            best_sample = float(v[i])
            best_end = float(endv.min()) if endv.size else None
            best = min([best_sample] + ([best_end] if best_end is not None else []))
        else:
            i = int(np.nanargmax(np.where(finite, v, -np.inf)))
            best_sample = float(v[i])
            best_end = float(endv.max()) if endv.size else None
            best = max([best_sample] + ([best_end] if best_end is not None else []))
        stats[k] = dict(best=best, best_sample=best_sample, best_nm_end_40=best_end, n_values=int(finite.sum()),
                        where=dict(index=i, system=int(P["sid"][i]), pair=int(P["q"][i]), j=int(P["j"][i]),
                                   ill=bool(P["ill"][i]), in_40=bool(i in mpres)))
    for k in ("r4_adj", "r4_non"):
        v = comb[k]
        stats["S4"][k] = float(np.nanmax(np.where(np.isfinite(v), v, -np.inf)))
    # violations: double (accepted) confirmed in 40 digits; 40-digit values directly
    vd = {"S1": P["v1"], "S2": P["v2"], "S3": P["v3"], "S4": P["v4"]}
    viol = {}
    for k in CHECKS:
        vk = "v" + k[1]
        dbl = np.flatnonzero(acc & vd[k])
        conf_v = [i for i in mpres if mpres[i][vk]]
        unconf = [int(i) for i in dbl if not mpres.get(int(i), {}).get(vk, False)]
        endv = [c for c in nm_conf.get(k, []) if c[vk]]
        viol[k] = dict(double_accepted=int(len(dbl)), confirmed_40=int(len(conf_v)) + len(endv),
                       confirmed_points=[int(i) for i in conf_v], nm_end_confirmed=len(endv),
                       double_not_confirmed=len(unconf))
    n_conf = sum(v["confirmed_40"] for v in viol.values())
    errs = dict(S3_third=dict(violations=int(P["err_S3"][acc].sum()), detected=bool(P["err_S3"][acc].sum() > 0)),
                S4_small=dict(violations=int(P["err_S4"][acc].sum()), detected=bool(P["err_S4"][acc].sum() > 0)))
    run.log(f"stats: S1 min D {stats['S1']['best']:.3e}; S2 max D/F {stats['S2']['best']:.6f}; S3 max F/ln "
            f"{stats['S3']['best']:.6f}; S4 max {stats['S4']['best']:.4f} (adjacent {stats['S4']['r4_adj']:.4f}, "
            f"non-adjacent {stats['S4']['r4_non']:.4f})")
    run.log(f"violations (40-digit confirmed): {n_conf}; {viol}")
    run.log(f"deliberate errors: {errs}")
    for t in table:
        run.log(f"table x = {t['x']:g}: largest D2 {t['largest_D2']:.6g}, ln(1+x) {t['ln1px']:.6g}, ratio {t['ratio']:.6f}")
    l1 = dict(threshold=L1["threshold"], violations_confirmed=int(n_conf), passed=bool(n_conf == 0), per_check=viol)
    run.log(f"L1 {'passed' if n_conf == 0 else 'NOT PASSED'}")
    exp_cmp = dict(max_D_over_F=[stats["S2"]["best"], EXP["max_D_over_F"]],
                   max_F_over_ln=[stats["S3"]["best"], EXP["max_F_over_ln"]],
                   max_S4_ratio=[stats["S4"]["best"], EXP["max_S4_ratio"]], min_D=[stats["S1"]["best"], EXP["min_D"]])
    counts = dict(n_points=int(npts), n_ill=int(ill.sum()), n_ill_40=int(len(ill_eval)),
                  n_ill_not_evaluated=int(len(ii) - len(ill_eval)), n_flagged=int(flag.sum()),
                  n_flagged_40=int(sum(1 for v in mp_set.values() if v == "flagged")),
                  n_flagged_discarded=n_flag_discarded, n_violation_40=int(sum(1 for v in mp_set.values() if v == "violation")),
                  n_accepted=int(acc.sum()), flagged_per_check=fl_counts,
                  ill_fraction_per_j=[float(ill[P["j"] == jj].mean()) for jj in range(3)])
    mp_list = [dict(index=int(i), sid=int(P["sid"][i]), q=int(P["q"][i]), j=int(P["j"][i]), why=mp_set.get(i, "nm_start"),
                    **mpres[i]) for i in sorted(mpres)]
    double_vs_40 = [abs(mpres[i]["r3"] - P["r3"][i]) for i in mpres if not P["ill"][i] and np.isfinite(P["r3"][i])]
    res = dict(counts=counts, stats=stats, violations=viol, L1=l1, deliberate_errors=errs, table=table,
               nelder_mead={k: dict(top=v["top"], ill_conditioned_start=v["ill_conditioned_start"],
                                    end_double=None if v.get("end") is None else [float(x) for x in v["end"]["value"]],
                                    end_double_n24=None if v.get("end") is None else [float(x) for x in v["end"]["value24"]],
                                    confirmed=nm_conf.get(k, [])) for k, v in nm_out.items()},
               mp_points=mp_list, expected=exp_cmp,
               double_vs_40_r3_max_abs_well_conditioned=float(max(double_vs_40)) if double_vs_40 else None,
               statement=CFG["statement"])
    rows = [dict(kind="table", x=t["x"], largest_D2=t["largest_D2"], ln1px=t["ln1px"], ratio=t["ratio"]) for t in table]
    rows += [dict(kind="stat", check=k, best=v["best"], best_sample=v["best_sample"], best_nm_end_40=v["best_nm_end_40"])
             for k, v in stats.items()]
    run.save(res, rows, seeds=dict(sampling=seed, table=int(TAB["seed"]),
                                   subset=K.CFG["reproducibility"]["subset_seed"]), workers=nw)
    # subset for the reproducibility run
    msk = np.isin(P["sid"], sub)
    Psub = {k: v[msk] for k, v in P.items()}
    first = [m for m in mp_list if m["why"] == "ill"][:10]
    run.save(dict(subset=subset_payload(Psub), mp_points=[dict(sid=m["sid"], q=m["q"], j=m["j"], D=m["D"], F=m["F"])
                                                         for m in first]), suffix="_subset", workers=nw)
    if n_conf:
        run.log("L1 NOT PASSED: STOP (the criteria stage, section 2)")


def subset_payload(P):
    return dict(sid=P["sid"].tolist(), q=P["q"].tolist(), j=P["j"].tolist(), D=P["D"].tolist(), F=P["F"].tolist(),
                ill=P["ill"].tolist(), flag=P["flag"].tolist())


if __name__ == "__main__":
    main()
