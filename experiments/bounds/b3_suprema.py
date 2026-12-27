"""b3: largest values of |e| t/eps (B1, B7, H1), |e - L/U| (t/eps)^2 (B2, H2), random non-uniform layered columns
(B1, H1) and the volume error (B5, H3) over random points, refined by Nelder-Mead, confirmed in 40 digits.

Usage: python experiments/bounds/b3_suprema.py [--repro] [--cases a,b]
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import core as C
import core_checks as K

B3 = C.CFG["b3"]
BND = C.CFG["bounds"]
HYP = C.CFG["hypotheses"]
MS = B3["task1"]["M"]
QN = ["E", "R", "RN", "V"]            # e t/eps, (e - L/U)(t/eps)^2, same with node law, volume / eps
TASK_OF = {"E": "task1", "R": "task2", "V": "task4"}
BOUND_OF = {"E": BND["B1"]["C1"], "R": BND["B2"]["C2"], "V": BND["B5"]["CV"]}
HYP_OF = {"E": HYP["H1"], "R": HYP["H2"], "V": HYP["H3"]}
MPQ = {"E": "e", "R": "res", "V": "vol"}
VT = 1 + BND["violation_tolerance_rel"]


# ------------------------------------------------------------------ evaluation (double)
def values_uniform(case, L, well, Mv, n):
    """Signed normalised values (4, npts, N) for per-point M (Mv) with n nodes, plus mask t >= eps/3."""
    X = 10 ** L
    sy = C.build_case(case, X, well)
    r = C.evaluate(sy, n, Ms=[Mv], laws=("cell", "node"), vol=True)
    eps = sy.eps(Mv)
    s = (sy.t / eps)[:, None]
    e = r["e"][0]
    Lc = r["law"]["cell"] / (Mv ** 2)[:, None]
    Ln = r["law"]["node"] / (Mv ** 2)[:, None]
    out = np.stack([e * s, (e - Lc) * s * s, (e - Ln) * s * s, r["vol"][0] / eps[:, None]], 0)
    return out, sy.t >= eps / 3, sy.j


def group_values(arr, j):
    """arr (..., npts, N) -> pumped (npts) and other (npts, the largest |.| over i != j, with index)."""
    npts, N = arr.shape[-2:]
    idx = np.arange(npts)
    pumped = arr[..., idx, j]
    if N == 1:
        return pumped, np.full(pumped.shape, np.nan), np.full(npts, -1)
    a = np.abs(arr).copy()
    a[..., idx, j] = -1
    io = np.argmax(a, axis=-1)
    other = np.take_along_axis(arr, io[..., None], axis=-1)[..., 0]
    return pumped, other, io


def chunk_uniform(args):
    """All M of the config from one exact image and one law per point (n = 28 and n = 24)."""
    case, L, well = args
    npts = L.shape[0]
    X = 10 ** L
    sy = C.build_case(case, X, well)
    res = {}
    for n in (C.N_MAIN, C.N_CHECK):
        r = C.evaluate(sy, n, Ms=MS, laws=("cell", "node"), vol=True)
        A = np.empty((4, len(MS), npts, 2))
        mask = np.empty((len(MS), npts), bool)
        for m, M in enumerate(MS):
            eps = sy.eps(float(M))
            s = (sy.t / eps)[:, None]
            e = r["e"][m]
            v = np.stack([e * s, (e - r["law"]["cell"] / M ** 2) * s * s, (e - r["law"]["node"] / M ** 2) * s * s,
                          r["vol"][m] / eps[:, None]], 0)
            p, o, _ = group_values(v, sy.j)
            A[:, m, :, 0], A[:, m, :, 1] = p, o
            mask[m] = sy.t >= eps / 3
        res[n] = A
        res["mask"] = mask
    return res


# ------------------------------------------------------------------ random columns (task 3)
CMAX, LMAX = 24, 4


def random_column(rng):
    nm = int(rng.integers(1, 5))
    kap = 10 ** rng.uniform(0, 3, nm)
    sig = 10 ** rng.uniform(0, 3, nm)
    D = 10 ** rng.uniform(0, 1, nm)
    D /= D.sum()
    nc = int(rng.integers(max(2, nm), CMAX + 1))
    counts = 1 + rng.multinomial(nc - nm, np.full(nm, 1.0 / nm))
    d, k_, s_ = [], [], []
    for m in range(nm):
        w = 10 ** rng.uniform(0, np.log10(30.0), counts[m])
        d += list(D[m] * w / w.sum())
        k_ += [kap[m]] * counts[m]
        s_ += [sig[m]] * counts[m]
    col = dict(d=np.ones(CMAX), kap=np.ones(CMAX), sig=np.ones(CMAX), n=nc, md=np.ones(LMAX), mkap=np.ones(LMAX),
               msig=np.ones(LMAX), nm=nm)
    col["d"][:nc], col["kap"][:nc], col["sig"][:nc] = d, k_, s_
    col["md"][:nm], col["mkap"][:nm], col["msig"][:nm] = D, kap, sig
    return col


def tile_cols(cols, idx):
    """List (per aquitard) of column dicts with arrays (npts, .) for the column index per point."""
    out = []
    for a in range(len(cols[0])):
        c = {k: np.array([cols[i][a][k] for i in idx]) for k in cols[0][a]}
        out.append(c)
    return out


def values_columns(case, L, well, colsets, n):
    X = 10 ** L
    sy = C.build_case(case, X, well, colsets)
    r = C.evaluate(sy, n, discrete=True)
    eps = sy.eps()
    return r["e"][0] * (sy.t / eps)[:, None], sy.j, eps / sy.t


def chunk_columns(args):
    case, L, well, colsets = args
    v28, j, eot = values_columns(case, L, well, colsets, C.N_MAIN)
    v24, _, _ = values_columns(case, L, well, colsets, C.N_CHECK)
    p28, o28, io = group_values(v28, j)
    npts = L.shape[0]
    p24 = v24[np.arange(npts), j]
    o24 = v24[np.arange(npts), np.maximum(io, 0)] if v28.shape[1] > 1 else np.full(npts, np.nan)
    return dict(p28=p28, o28=o28, p24=p24, o24=o24, eot=eot)


# ------------------------------------------------------------------ Nelder-Mead objective
def nm_rows_eval(case, X, well, q, Mv, g, colsets=None):
    """|value| for rows with quantity code q (0 E, 1 R, 3 V), M and group g (0 pumped, 1 other)."""
    if colsets is None:
        v, mk, j = values_uniform(case, X, well, Mv, C.N_MAIN)
        p, o, _ = group_values(v, j)
        val = np.where(g == 0, p[q, np.arange(len(q))], o[q, np.arange(len(q))])
        val = np.where((q == 1) & ~mk, np.nan, val)
    else:
        v, j, _ = values_columns(case, X, well, colsets, C.N_MAIN)
        p, o, _ = group_values(v, j)
        val = np.where(g == 0, p, o)
    return np.abs(val)


def nm_job(args):
    case, X0, well, q, Mv, g, colsets, lo, hi, iters = args

    def fun(Xl, rows):
        cs = None if colsets is None else [{k: v[rows] for k, v in c.items()} for c in colsets]
        return -nm_rows_eval(case, Xl, None if well is None else well[rows], q[rows], Mv[rows], g[rows], cs)
    Xb, fb = _nm_tracked(fun, X0, lo, hi, iters)
    return Xb, -fb


def _nm_tracked(fun, X0, lo, hi, iters):
    """core.nelder_mead with the row index passed to fun (rows of different groups need their own M, q, g)."""
    K_, d = X0.shape
    rows_all = np.arange(K_)
    calls = {}

    def ev(x, rows):
        return fun(x, rows)
    # replicate core.nelder_mead but with row tracking
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    lo2 = np.broadcast_to(lo, (K_, d)) if lo.ndim == 1 else lo
    hi2 = np.broadcast_to(hi, (K_, d)) if hi.ndim == 1 else hi

    def clip(x, rows):
        return np.clip(x, lo2[rows], hi2[rows])

    def evr(x, rows):
        if len(rows) == 0:
            return np.zeros(0)
        v = np.asarray(ev(x, rows), float)
        return np.where(np.isfinite(v), v, np.inf)
    step = C.CORE["nelder_mead"]["method"].split("initial simplex step ")[1].split(" ")[0]
    step = float(step)
    S = np.repeat(X0[:, None, :], d + 1, axis=1)
    for i in range(d):
        st = np.where(X0[:, i] + step <= hi2[:, i], step, -step)
        S[:, i + 1, i] += st
    S = np.clip(S, lo2[:, None, :], hi2[:, None, :])
    F = evr(S.reshape(-1, d), np.repeat(rows_all, d + 1)).reshape(K_, d + 1)
    for _ in range(iters):
        o = np.argsort(F, axis=1)
        S = np.take_along_axis(S, o[:, :, None], axis=1)
        F = np.take_along_axis(F, o, axis=1)
        xw, fb, fs, fw = S[:, -1], F[:, 0], F[:, -2], F[:, -1]
        xc = S[:, :-1].mean(axis=1)
        xr = clip(2 * xc - xw, rows_all)
        fr = evr(xr, rows_all)
        expd = fr < fb
        accr = (fr >= fb) & (fr < fs)
        outc = (fr >= fs) & (fr < fw)
        inc = fr >= fw
        x2 = np.where(expd[:, None], clip(xc + 2 * (xr - xc), rows_all),
                      np.where(outc[:, None], xc + 0.5 * (xr - xc), xc + 0.5 * (xw - xc)))
        need = np.flatnonzero(~accr)
        f2 = np.full(K_, np.inf)
        f2[need] = evr(x2[need], need)
        nx, nf = xw.copy(), fw.copy()
        m = expd & (f2 < fr)
        nx[m], nf[m] = x2[m], f2[m]
        m = expd & ~(f2 < fr)
        nx[m], nf[m] = xr[m], fr[m]
        nx[accr], nf[accr] = xr[accr], fr[accr]
        m = outc & (f2 <= fr)
        nx[m], nf[m] = x2[m], f2[m]
        m = inc & (f2 < fw)
        nx[m], nf[m] = x2[m], f2[m]
        shrink = (outc & ~(f2 <= fr)) | (inc & ~(f2 < fw))
        S[:, -1], F[:, -1] = nx, nf
        if shrink.any():
            idx = np.flatnonzero(shrink)
            Ss = S[idx, :1] + 0.5 * (S[idx, 1:] - S[idx, :1])
            S[idx, 1:] = Ss
            F[idx, 1:] = evr(Ss.reshape(-1, d), np.repeat(idx, d)).reshape(len(idx), d)
    o = np.argmin(F, axis=1)
    return S[rows_all, o], F[rows_all, o]


def nm_splits(n, rows=30):
    """Fixed batches of at most `rows` Nelder-Mead starts (independent of the worker count, so that a second
    run with another number of workers evaluates the same batches)."""
    return [s for s in np.array_split(np.arange(n), max(1, int(np.ceil(n / rows)))) if len(s)]


# ------------------------------------------------------------------ 40-digit confirmation
def mp_job(args):
    """args: (case, Lrow, well, M or None, quantity code, group, colset or None) -> |value| (40 digits)."""
    case, Lrow, well, M, qn, g, colset = args
    X = 10 ** np.atleast_2d(Lrow)
    w = None if well is None else np.array([well])
    cs = None if colset is None else [{k: (np.array([v]) if np.ndim(v) == 0 else np.asarray(v)[None])
                                       for k, v in c.items()} for c in colset]
    sy = C.build_case(case, X, w, cs)
    if cs is None:
        sp, cM, cx = C.mp_case(sy, 0, M)
        eps = float(sy.eps(np.array([float(M)]))[0])
    else:
        sp, cM, cx = C.mp_case(sy, 0)
        eps = float(sy.eps()[0])
    t = float(sy.t[0])
    if qn == "V":
        vals = C.mp_quantity(sp, cM, cx, t, "vol")
        vals = [v / eps for v in vals]
    else:
        vals = C.mp_quantity(sp, cM, cx, t, MPQ[qn], law=C.LAWC["cell"])
        sc = (t / eps) if qn == "E" else (t / eps) ** 2
        vals = [v * sc for v in vals]
    j = int(sy.j[0])
    if g == 0:
        return abs(vals[j])
    oth = [abs(v) for i, v in enumerate(vals) if i != j]
    return max(oth) if oth else float("nan")


# ------------------------------------------------------------------ main per case
def point_dict(case, Lrow, well):
    d = {n: float(10 ** x) for n, x in zip(C.CASE_PARAMS[case], Lrow)}
    if well is not None:
        d["pumped_aquifer"] = int(well) + 1
    return d


def run_case(case, pool, W, log):
    rng = np.random.default_rng(B3["seeds"][case])
    N = B3["n_points_per_case"]
    L, well = C.sample(case, N, rng)
    ch = C.CFG["workers"]["chunk_points"]
    jobs = [(case, L[i:i + ch], None if well is None else well[i:i + ch]) for i in range(0, N, ch)]
    t0 = time.time()
    parts = list(pool.map(chunk_uniform, jobs))
    A28 = np.concatenate([p[C.N_MAIN] for p in parts], axis=2)
    A24 = np.concatenate([p[C.N_CHECK] for p in parts], axis=2)
    mask = np.concatenate([p["mask"] for p in parts], axis=1)
    log(f"{case}: random phase {N} points x {len(MS)} M in {time.time() - t0:.0f} s")
    ng = 1 if case in ("a", "a_prime") else 2
    groups, starts, mp_jobs, mp_keys = {}, [], [], []
    deliberate = dict(B1_eps_over_10=0, B2_node_law=0)
    for qi, qn in enumerate(QN):
        for m, M in enumerate(MS):
            for g in range(ng):
                v28, v24 = A28[qi, m, :, g], A24[qi, m, :, g]
                ok = np.isfinite(v28) & np.isfinite(v24)
                if qn in ("R", "RN"):
                    ok &= mask[m]
                diff = np.abs(v28 - v24)
                flag = ok & (diff > C.CORE["rounding"]["threshold"])
                acc = ok & ~flag
                av = np.abs(v28)
                if qn == "RN":
                    deliberate["B2_node_law"] += int(np.sum(av[acc] > BND["B2"]["C2"]))
                    continue
                if qn == "E":
                    deliberate["B1_eps_over_10"] += int(np.sum(10 * av[acc] > BND["B1"]["C1"]))
                top = C.CORE["rounding"]["top"]
                va = np.sort(av[acc])[::-1]
                kth = va[top - 1] if va.size >= top else -np.inf
                cand = np.flatnonzero(flag & (av > kth))
                cand = cand[np.argsort(av[cand])[::-1]][:top]
                key = (qn, M, g)
                groups[key] = dict(n_points=int(ok.sum()), n_flagged=int(flag.sum()), n_recomputed=len(cand),
                                   n_discarded=int(flag.sum() - len(cand)),
                                   violations_bound=int(np.sum(av[acc] > BOUND_OF[qn] * VT)),
                                   violations_hyp=int(np.sum(av[acc] > HYP_OF[qn]["pumped" if g == 0 else "other"])),
                                   acc_idx=np.flatnonzero(acc), av=av, cand=cand)
                for c in cand:
                    mp_jobs.append((case, L[c], None if well is None else int(well[c]), M, qn, g, None))
                    mp_keys.append((key, int(c)))
    t1 = time.time()
    mp_vals = list(pool.map(mp_job, mp_jobs)) if mp_jobs else []
    log(f"{case}: {len(mp_jobs)} flagged points recomputed in 40 digits ({time.time() - t1:.0f} s)")
    conf_random = {}
    for (key, c), v in zip(mp_keys, mp_vals):
        conf_random.setdefault(key, []).append((c, v))
    # top 10 per group -> Nelder-Mead starts
    rows_X, rows_q, rows_M, rows_g, rows_w, rows_key = [], [], [], [], [], []
    qcode = {"E": 0, "R": 1, "V": 3}
    for key, gr in groups.items():
        qn, M, g = key
        rank = [(gr["av"][i], i, False) for i in gr["acc_idx"]]
        rank += [(v, c, True) for c, v in conf_random.get(key, [])]
        rank.sort(key=lambda x: -x[0] if np.isfinite(x[0]) else np.inf)
        gr["top_random"] = [dict(value=float(v), point=point_dict(case, L[i], None if well is None else well[i]),
                                 confirmed_40=bool(cf)) for v, i, cf in rank[:B3["refine_top"]]]
        for v, i, cf in rank[:B3["refine_top"]]:
            rows_X.append(L[i])
            rows_q.append(qcode[qn])
            rows_M.append(float(M))
            rows_g.append(g)
            rows_w.append(0 if well is None else int(well[i]))
            rows_key.append(key)
    rows_X = np.array(rows_X)
    rows_q, rows_M, rows_g, rows_w = map(np.array, (rows_q, rows_M, rows_g, rows_w))
    lo, hi = C.case_box(case)
    lo2 = np.tile(lo, (len(rows_X), 1))
    hi2 = np.tile(hi, (len(rows_X), 1))
    t1 = time.time()
    splits = nm_splits(len(rows_X))
    nm_args = [(case, rows_X[s], None if well is None else rows_w[s], rows_q[s], rows_M[s], rows_g[s], None,
                lo2[s], hi2[s], C.CORE["nelder_mead"]["iterations"]["b3"]) for s in splits if len(s)]
    outs = list(pool.map(nm_job, nm_args))
    Xr = np.concatenate([o[0] for o in outs])
    fr = np.concatenate([o[1] for o in outs])
    log(f"{case}: Nelder-Mead {len(rows_X)} starts ({time.time() - t1:.0f} s)")
    # n = 24 check of the refined points
    v24 = np.empty(len(Xr))
    for qv in (0, 1, 3):
        pass
    vv, mk, j = values_uniform(case, Xr, None if well is None else rows_w, rows_M, C.N_CHECK)
    p, o, _ = group_values(vv, j)
    v24 = np.abs(np.where(rows_g == 0, p[rows_q, np.arange(len(Xr))], o[rows_q, np.arange(len(Xr))]))
    # confirm the 3 largest refined per group in 40 digits
    conf_jobs, conf_keys = [], []
    for key in groups:
        idx = [i for i, k in enumerate(rows_key) if k == key]
        idx = sorted(idx, key=lambda i: -fr[i] if np.isfinite(fr[i]) else np.inf)[:C.CORE["confirmation"]["confirmed_per_group"]]
        for i in idx:
            conf_jobs.append((case, Xr[i], None if well is None else int(rows_w[i]), rows_M[i], key[0], key[2], None))
            conf_keys.append((key, i))
    t1 = time.time()
    conf_vals = list(pool.map(mp_job, conf_jobs))
    log(f"{case}: {len(conf_jobs)} refined maxima confirmed in 40 digits ({time.time() - t1:.0f} s)")
    out = {}
    for key, gr in groups.items():
        qn, M, g = key
        gname = "pumped" if g == 0 else "other"
        conf = [(v, i) for (k, i), v in zip(conf_keys, conf_vals) if k == key]
        conf += [(v, None) for c, v in conf_random.get(key, [])]
        best = max(conf, key=lambda x: x[0] if np.isfinite(x[0]) else -1)
        refined = [i for i, k in enumerate(rows_key) if k == key]
        ir = max(refined, key=lambda i: fr[i] if np.isfinite(fr[i]) else -1)
        rec = {k: v for k, v in gr.items() if k not in ("acc_idx", "av", "cand")}
        rec.update(max_confirmed=best[0], max_double_refined=float(fr[ir]),
                   refined_point=point_dict(case, Xr[ir], None if well is None else rows_w[ir]),
                   refined_v24=float(v24[ir]), refined_rounding=bool(abs(fr[ir] - v24[ir]) > C.CORE["rounding"]["threshold"]),
                   confirmed_values=[dict(value_40=v, value_double=(float(fr[i]) if i is not None else None),
                                          point=(point_dict(case, Xr[i], None if well is None else rows_w[i])
                                                 if i is not None else "random-phase flagged point"))
                                     for v, i in conf],
                   bound=BOUND_OF[qn], ratio_to_bound=best[0] / BOUND_OF[qn],
                   hypothesis=HYP_OF[qn][gname], ratio_to_hypothesis=best[0] / HYP_OF[qn][gname],
                   bound_violated_confirmed=bool(best[0] > BOUND_OF[qn] * VT),
                   finding=bool(best[0] > HYP_OF[qn][gname]))
        rec["violations_bound"] += int(sum(fr[i] > BOUND_OF[qn] * VT for i in refined))
        out[f"{TASK_OF[qn]}|M={M}|{gname}"] = rec
    # figure bins: largest accepted |e| t/eps against eps/t (task 1)
    bins = {}
    edges = np.arange(-7.0, 5.0001, 0.1)
    for g in range(ng):
        xs, ys = [], []
        for m, M in enumerate(MS):
            gr = groups[("E", M, g)]
            i = gr["acc_idx"]
            Mv = float(M)
            X = 10 ** L[i]
            tc = X[:, 2] / X[:, 1]
            if case == "c":
                tc2 = X[:, 8] / X[:, 7]
                epsv = np.maximum(tc, tc2) / Mv ** 2
            else:
                epsv = tc / Mv ** 2
            xs.append(np.log10(epsv / (X[:, 0] * tc)))
            ys.append(gr["av"][i])
        xs, ys = np.concatenate(xs), np.concatenate(ys)
        b = np.digitize(xs, edges) - 1
        mx = np.full(len(edges) - 1, np.nan)
        for k in np.unique(b[(b >= 0) & (b < len(mx))]):
            mx[k] = ys[b == k].max()
        bins["pumped" if g == 0 else "other"] = dict(log10_eps_over_t_left=edges[:-1], max_value=mx)
    return out, deliberate, bins


def run_columns(case, pool, W, log):
    cf = B3["task3"]
    rng = np.random.default_rng(cf["seeds"][case])
    nA = 2 if case == "c" else 1
    ncol, npc = cf["n_columns_per_case"], cf["n_points_per_column"]
    cols = [[random_column(rng) for _ in range(nA)] for _ in range(ncol)]
    Ls, wells = [], []
    for _ in range(ncol):
        Lc, wc = C.sample(case, npc, rng)
        Ls.append(Lc)
        wells.append(wc)
    t0 = time.time()
    jobs = [(case, Ls[c], wells[c], tile_cols(cols, [c] * npc)) for c in range(ncol)]
    parts = list(pool.map(chunk_columns, jobs))
    log(f"{case}: columns random phase {ncol} x {npc} in {time.time() - t0:.0f} s")
    ng = 1 if case in ("a", "a_prime") else 2
    thr = C.CORE["rounding"]["threshold"]
    stats = {g: dict(n_points=0, n_flagged=0, violations_bound=0, violations_hyp=0) for g in range(ng)}
    starts = []
    allv = {g: [] for g in range(ng)}
    flagged = {g: [] for g in range(ng)}
    for c, pr in enumerate(parts):
        for g in range(ng):
            v28 = pr["p28"] if g == 0 else pr["o28"]
            v24 = pr["p24"] if g == 0 else pr["o24"]
            ok = np.isfinite(v28) & np.isfinite(v24)
            flag = ok & (np.abs(v28 - v24) > thr)
            acc = ok & ~flag
            av = np.abs(v28)
            st = stats[g]
            st["n_points"] += int(ok.sum())
            st["n_flagged"] += int(flag.sum())
            st["violations_bound"] += int(np.sum(av[acc] > BND["B1"]["C1"] * VT))
            st["violations_hyp"] += int(np.sum(av[acc] > HYP["H1"]["pumped" if g == 0 else "other"]))
            flagged[g] += [(av[i], c, i) for i in np.flatnonzero(flag)]
            if acc.any():
                i = np.flatnonzero(acc)[np.argmax(av[acc])]
                starts.append((c, g, i, av[i]))
                allv[g].append((np.log10(pr["eot"][acc]), av[acc]))
    # rounding rule: flagged points above the 10th largest accepted value, at most 10, recomputed in 40 digits
    top = C.CORE["rounding"]["top"]
    flag_conf = {g: [] for g in range(ng)}
    fjobs, fkeys = [], []
    for g in range(ng):
        accv = np.sort([s[3] for s in starts if s[1] == g])[::-1]
        kth = accv[top - 1] if accv.size >= top else -np.inf
        cand = sorted([f for f in flagged[g] if f[0] > kth], key=lambda f: -f[0])[:top]
        stats[g]["n_recomputed"] = len(cand)
        stats[g]["n_discarded"] = len(flagged[g]) - len(cand)
        for v, c, i in cand:
            cs = [{k: (cols[c][a][k]) for k in cols[c][a]} for a in range(nA)]
            fjobs.append((case, Ls[c][i], None if wells[c] is None else int(wells[c][i]), None, "E", g, cs))
            fkeys.append((g, c, i))
    for (g, c, i), v in zip(fkeys, pool.map(mp_job, fjobs)):
        flag_conf[g].append(dict(value_40=v, column=c, point=point_dict(case, Ls[c][i],
                                                                         None if wells[c] is None else wells[c][i])))
    # Nelder-Mead from the largest point of every column and group
    rows_c = np.array([s[0] for s in starts])
    rows_g = np.array([s[1] for s in starts])
    rows_X = np.array([Ls[s[0]][s[2]] for s in starts])
    rows_w = np.array([0 if wells[s[0]] is None else wells[s[0]][s[2]] for s in starts])
    colsets = tile_cols(cols, rows_c)
    lo, hi = C.case_box(case)
    splits = nm_splits(len(rows_X))
    t1 = time.time()
    nm_args = [(case, rows_X[s], None if case != "c" else rows_w[s], np.zeros(len(s), int), np.ones(len(s)), rows_g[s],
                [{k: v[s] for k, v in cs.items()} for cs in colsets], np.tile(lo, (len(s), 1)), np.tile(hi, (len(s), 1)),
                C.CORE["nelder_mead"]["iterations"]["b3_columns"]) for s in splits if len(s)]
    outs = list(pool.map(nm_job, nm_args))
    Xr = np.concatenate([o[0] for o in outs])
    fr = np.concatenate([o[1] for o in outs])
    log(f"{case}: columns Nelder-Mead {len(rows_X)} starts ({time.time() - t1:.0f} s)")
    vv, j, _ = values_columns(case, Xr, None if case != "c" else rows_w, colsets, C.N_CHECK)
    p, o, _ = group_values(vv, j)
    v24 = np.abs(np.where(rows_g == 0, p, o))
    out = {}
    conf_jobs, conf_keys = [], []
    for g in range(ng):
        idx = np.flatnonzero(rows_g == g)
        idx = idx[np.argsort(-np.where(np.isfinite(fr[idx]), fr[idx], -1))][:C.CORE["confirmation"]["confirmed_per_group"]]
        for i in idx:
            cs = [{k: v[i] for k, v in c.items()} for c in colsets]
            conf_jobs.append((case, Xr[i], None if case != "c" else int(rows_w[i]), None, "E", g, cs))
            conf_keys.append((g, i))
    conf_vals = list(pool.map(mp_job, conf_jobs))
    for g in range(ng):
        gname = "pumped" if g == 0 else "other"
        conf = [(v, i) for (gg, i), v in zip(conf_keys, conf_vals) if gg == g]
        best = max(conf, key=lambda x: x[0])
        fmax = max([f["value_40"] for f in flag_conf[g]], default=-np.inf)
        if fmax > best[0]:
            log(f"{case}: task3 {gname}: a flagged random point gives {fmax:.5g} > refined {best[0]:.5g}")
        i = best[1]
        st = stats[g]
        idxg = np.flatnonzero(rows_g == g)
        st["violations_bound"] += int(np.sum(fr[idxg] > BND["B1"]["C1"] * VT))
        col_desc = [dict(n_cells=int(colsets[a]["n"][i]), n_materials=int(colsets[a]["nm"][i]),
                         d=colsets[a]["d"][i][:int(colsets[a]["n"][i])], kap=colsets[a]["kap"][i][:int(colsets[a]["n"][i])],
                         sig=colsets[a]["sig"][i][:int(colsets[a]["n"][i])]) for a in range(nA)]
        mx = max(best[0], fmax)
        out[f"task3|{gname}"] = dict(st, max_confirmed=mx, max_double_refined=float(fr[i]), refined_v24=float(v24[i]),
                                     point=point_dict(case, Xr[i], None if case != "c" else rows_w[i]), column=col_desc,
                                     confirmed_values=[dict(value_40=v, value_double=float(fr[k])) for v, k in conf],
                                     flagged_confirmed=flag_conf[g],
                                     bound=BND["B1"]["C1"], ratio_to_bound=mx / BND["B1"]["C1"],
                                     hypothesis=HYP["H1"][gname], ratio_to_hypothesis=mx / HYP["H1"][gname],
                                     bound_violated_confirmed=bool(mx > BND["B1"]["C1"] * VT),
                                     finding=bool(mx > HYP["H1"][gname]))
    bins = {}
    edges = np.arange(-7.0, 5.0001, 0.1)
    for g in range(ng):
        if not allv[g]:
            continue
        xs = np.concatenate([a for a, _ in allv[g]])
        ys = np.concatenate([b for _, b in allv[g]])
        b = np.digitize(xs, edges) - 1
        mx = np.full(len(edges) - 1, np.nan)
        for k in np.unique(b[(b >= 0) & (b < len(mx))]):
            mx[k] = ys[b == k].max()
        bins["pumped" if g == 0 else "other"] = dict(log10_eps_over_t_left=edges[:-1], max_value=mx)
    return out, bins


# ------------------------------------------------------------------ mp self-checks
def mp_checks(pool, log):
    cf = C.CORE["self_checks"]["double_vs_mp"]
    rng = np.random.default_rng(cf["seed"])
    jobs, meta = [], []
    for case in ("a", "a_prime", "b", "c"):
        got = 0
        while got < cf["points_per_case"]:
            L, w = C.sample(case, 1, rng)
            M = float(rng.choice(MS))
            X = 10 ** L
            sy = C.build_case(case, X, w)
            if sy.t[0] / sy.eps(np.array([M]))[0] > cf["t_over_eps_max"]:
                continue
            got += 1
            jobs.append((case, L, None if w is None else w, M))
    res = list(pool.map(_mp_check_job, jobs))
    worst = max(max(r) for r in res)
    law_rel = [r for r in pool.map(_law_rel_job, _law_points())]
    law_worst = max(law_rel) if law_rel else None
    tol = cf["tolerance_abs_normalised"]
    tol2 = C.CORE["self_checks"]["law_mp_central_vs_closed"]["tolerance_rel"]
    log(f"self-check double_vs_mp: max |diff| normalised {worst:.3e} (tol {tol:g}); law relative {law_worst:.3e} "
        f"(tol {tol2:g})")
    return {"double_vs_mp": dict(max_abs_normalised=worst, tolerance=tol, passed=worst <= tol, n=len(jobs),
                                 per_point_max=[max(r) for r in res]),
            "law_mp_central_vs_closed": dict(max_rel=law_worst, tolerance=tol2, passed=law_worst <= tol2,
                                             selection="first 8 points (seed) with |L| t/eps >= 1e-3, case b, M = 1")}


def _mp_check_job(args):
    case, L, w, M = args
    X = 10 ** L
    sy = C.build_case(case, X, w)
    r = C.evaluate(sy, C.N_MAIN, Ms=[np.array([M])], laws=("cell",), vol=True)
    eps = float(sy.eps(np.array([M]))[0])
    t = float(sy.t[0])
    sp, cM, cx = C.mp_case(sy, 0, M)
    me = np.array(C.mp_quantity(sp, cM, cx, t, "e"))
    ml = np.array(C.mp_quantity(sp, cM, cx, t, "law", law=C.LAWC["cell"]))
    mv = np.array(C.mp_quantity(sp, cM, cx, t, "vol"))
    s = t / eps
    return [float(np.max(np.abs(r["e"][0, 0] - me)) * s), float(np.max(np.abs(r["law"]["cell"][0] / M ** 2 - ml)) * s),
            float(np.max(np.abs(r["vol"][0, 0] - mv)) / eps)]


def _law_points():
    rng = np.random.default_rng(C.CORE["self_checks"]["law_mp_central_vs_closed"]["seed"])
    pts = []
    while len(pts) < C.CORE["self_checks"]["law_mp_central_vs_closed"]["points"]:
        L, _ = C.sample("b", 1, rng)
        sy = C.build_case("b", 10 ** L)
        r = C.evaluate(sy, C.N_MAIN, laws=("cell",))
        if np.max(np.abs(r["law"]["cell"][0])) * sy.t[0] / sy.eps(np.array([1.0]))[0] >= 1e-3:
            pts.append(L)
    return pts


def _law_rel_job(L):
    sy = C.build_case("b", 10 ** L)
    r = C.evaluate(sy, C.N_MAIN, laws=("cell",))
    sp, cM, cx = C.mp_case(sy, 0, 1)
    ml = np.array(C.mp_quantity(sp, cM, cx, float(sy.t[0]), "law", law=C.LAWC["cell"]))
    return float(np.max(np.abs(r["law"]["cell"][0] - ml)) / np.max(np.abs(ml)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--cases", default="a,a_prime,b,c")
    a = ap.parse_args()
    run = C.Run(__file__, "b3", extra=[C.HERE / "core_checks.py", C.ROOT / "experiments" / "revision" / "r11_contours_fast.py"])
    W, winfo = C.workers()
    run.log(f"workers {W} ({winfo})")
    t0 = time.time()
    res = dict(cases={}, deliberate={}, bins={})
    with ProcessPoolExecutor(W) as pool:
        res["self_checks"] = K.run_all(log=run.log, with_mp=True, mp_points=lambda: mp_checks(pool, run.log))
        for case in a.cases.split(","):
            out, dl, bins = run_case(case, pool, W, run.log)
            out3, bins3 = run_columns(case, pool, W, run.log)
            out.update(out3)
            res["cases"][case] = out
            res["deliberate"][case] = dl
            res["bins"][case] = dict(task1=bins, task3=bins3)
            for k, v in out.items():
                if v.get("bound_violated_confirmed"):
                    run.log(f"STOP: bound violated and confirmed: {case} {k} {v['max_confirmed']}")
            run.log(f"{case} done ({time.time() - t0:.0f} s)")
    tot = {k: sum(res["deliberate"][c][k] for c in res["deliberate"]) for k in ("B1_eps_over_10", "B2_node_law")}
    res["deliberate_total"] = dict(tot, detected={k: v > 0 for k, v in tot.items()})
    rows = []
    for case, out in res["cases"].items():
        for k, v in out.items():
            rows.append(dict(case=case, key=k, max_confirmed=v["max_confirmed"], bound=v["bound"],
                             ratio_to_bound=v["ratio_to_bound"], hypothesis=v["hypothesis"],
                             ratio_to_hypothesis=v["ratio_to_hypothesis"], violations_bound=v["violations_bound"],
                             violations_hyp=v["violations_hyp"], n_points=v["n_points"], n_flagged=v["n_flagged"],
                             n_discarded=v.get("n_discarded"), finding=v["finding"]))
    res["compute_time_s"] = round(time.time() - t0, 1)
    run.save(res, rows=rows, suffix="_repro" if a.repro else "", workers=W,
             seeds=dict(B3["seeds"], columns=B3["task3"]["seeds"]))
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b3.json', C.OUT / 'b3_repro.json')}")


if __name__ == "__main__":
    main()
