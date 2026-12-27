"""b5: rules for the number of cells: c(theta), required uniform M, graded rule, pilot distribution, B6.

Usage: python experiments/bounds/b5_rules.py [--repro]
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import core as C
import b3_suprema as B3S

B5 = C.CFG["b5"]
BND = C.CFG["bounds"]
THR_ABS = C.CORE["rounding"]["threshold_absolute_error"]
THR_RATIO = C.CORE["rounding"]["threshold_ratio_to_bound"]
TOP = C.CORE["rounding"]["top"]
NCONF = C.CORE["confirmation"]["confirmed_per_group"]
VT = 1 + BND["violation_tolerance_rel"]
CASES = B5["cases"]
NG = {"a": 1, "a_prime": 1, "b": 2}
GN = ("pumped", "other")


# ------------------------------------------------------------------ columns
def graded_both(d1, rho):
    """Rule of part 3: m smallest with d1 (rho^m - 1)/(rho - 1) >= 1/2; cells d1 rho^(i-1) from both faces,
    scaled to b' = 1. Returns (d, m)."""
    m = 1
    while d1 * (rho ** m - 1) / (rho - 1) < 0.5:
        m += 1
    half = d1 * rho ** np.arange(m)
    d = np.r_[half, half[::-1]]
    return d / d.sum(), m


def one_sided(M, rho):
    """Cells ~ rho^(i-1), i = 1..M, from the face of the pumped aquifer (the last cell touches it), scaled to 1."""
    d = rho ** np.arange(M)[::-1].astype(float)
    return d / d.sum()


def colset_from_d(d, npts):
    """Homogeneous aquitard divided into cells d (sum 1): column set for build_case."""
    n = len(d)
    col = dict(d=np.tile(np.asarray(d, float), (npts, 1)), kap=np.ones((npts, n)), sig=np.ones((npts, n)),
               n=np.full(npts, n), md=np.ones((npts, 1)), mkap=np.ones((npts, 1)), msig=np.ones((npts, 1)),
               nm=np.ones(npts, int))
    return [col]


def theta_seed(x):
    return int(round(-np.log10(x)))


# ------------------------------------------------------------------ absolute error / law values (double)
def abs_values(case, L, n, M=None, colset=None, law=False):
    """|e| (or, with law=True, |L| t/(eps U) for M = 1) per group: array (2, npts) (other = nan for N = 1)."""
    X = 10 ** L
    sy = C.build_case(case, X, None, colset)
    if law:
        r = C.evaluate(sy, n, laws=("cell",))
        v = r["law"]["cell"] * (sy.t / sy.tc)[:, None]
    elif colset is None:
        r = C.evaluate(sy, n, Ms=[M])
        v = r["e"][0]
    else:
        r = C.evaluate(sy, n, discrete=True)
        v = r["e"][0]
    p, o, _ = B3S.group_values(v, sy.j)
    return np.abs(np.stack([p, o])), sy


def sup_search(case, L, lo_box, hi_box, M=None, colset_fn=None, law=False):
    """Largest value per group over the random points L (log10 parameters), rounding rule with the absolute
    threshold, Nelder-Mead from the refine_top largest unflagged points, n = 24 check of the refined maximum.
    flag_cand: flagged points above the 10th largest unflagged value (at most 10) for the 40-digit recompute."""
    iters = C.CORE["nelder_mead"]["iterations"]["b5"]
    npts = L.shape[0]
    cs = None if colset_fn is None else colset_fn(npts)
    v28, _ = abs_values(case, L, C.N_MAIN, M, cs, law)
    v24, _ = abs_values(case, L, C.N_CHECK, M, cs, law)
    out = {}
    for g in range(NG[case]):
        a, b = v28[g], v24[g]
        ok = np.isfinite(a) & np.isfinite(b)
        flag = ok & (np.abs(a - b) > THR_ABS)
        idx = np.flatnonzero(ok & ~flag)
        srt = idx[np.argsort(-a[idx])]
        kth = a[srt[TOP - 1]] if srt.size >= TOP else -np.inf
        fc = np.flatnonzero(flag & (a > kth))
        fc = fc[np.argsort(-a[fc])][:TOP]
        X0 = L[srt[:B5["refine_top"]]]

        def fun(Xl, rows, g=g):
            c2 = None if colset_fn is None else colset_fn(len(rows))
            vv, _ = abs_values(case, Xl, C.N_MAIN, M, c2, law)
            return -vv[g]
        Xr, fr = B3S._nm_tracked(fun, X0, np.tile(lo_box, (len(X0), 1)), np.tile(hi_box, (len(X0), 1)), iters)
        fr = -fr
        c2 = None if colset_fn is None else colset_fn(len(Xr))
        r24, _ = abs_values(case, Xr, C.N_CHECK, M, c2, law)
        k = int(np.nanargmax(fr))
        out[g] = dict(max_double=float(fr[k]), point_L=Xr[k], v24=float(r24[g][k]),
                      rounding=bool(abs(fr[k] - r24[g][k]) > THR_ABS), n_points=int(ok.sum()),
                      n_flagged=int(flag.sum()), n_recomputed=int(fc.size), n_discarded=int(flag.sum() - fc.size),
                      max_random=float(a[srt[0]]) if srt.size else None, flag_cand=L[fc],
                      flag_cand_double=a[fc])
    return out


# ------------------------------------------------------------------ 40 digits
def mp_abs(case, Lrow, g, M=None, d=None, law=False):
    """40-digit |e| (or |L| t/t_c for M = 1) of group g at one point."""
    X = 10 ** np.atleast_2d(Lrow)
    cs = None if d is None else colset_from_d(d, 1)
    sy = C.build_case(case, X, None, cs)
    if cs is None:
        sp, cM, cx = C.mp_case(sy, 0, 1 if (law or M is None) else int(round(M)))
    else:
        sp, cM, cx = C.mp_case(sy, 0)
    t = float(sy.t[0])
    if law:
        vals = C.mp_quantity(sp, cM, cx, t, "law", law=C.LAWC["cell"])
        vals = [v * t / float(sy.tc[0]) for v in vals]
    else:
        vals = C.mp_quantity(sp, cM, cx, t, "e")
    j = int(sy.j[0])
    if g == 0:
        return abs(vals[j])
    oth = [abs(v) for i, v in enumerate(vals) if i != j]
    return max(oth) if oth else float("nan")


def _mp_job(a):
    return mp_abs(*a)


def confirm(pool, items):
    """items: list of (key, case, rec, g, M, d, law). The refined maximum and the flagged candidates of every
    record are recomputed in 40 digits. Returns key -> dict(value_40, flagged_40, max_confirmed)."""
    jobs, keys = [], []
    for key, case, rec, g, M, d, law in items:
        jobs.append((case, rec["point_L"], g, M, d, law))
        keys.append((key, "refined"))
        for Lr in rec["flag_cand"]:
            jobs.append((case, Lr, g, M, d, law))
            keys.append((key, "flagged"))
    vals = list(pool.map(_mp_job, jobs, chunksize=1))
    out = {}
    for (key, kind), v in zip(keys, vals):
        o = out.setdefault(key, dict(value_40=None, flagged_40=[]))
        if kind == "refined":
            o["value_40"] = v
        else:
            o["flagged_40"].append(v)
    for o in out.values():
        o["max_confirmed"] = max([o["value_40"]] + o["flagged_40"])
        o["flagged_above_refined"] = int(sum(v > o["value_40"] for v in o["flagged_40"]))
    return out


def pack(case, rec, conf):
    return dict(max_confirmed=conf["max_confirmed"], value_40_refined=conf["value_40"], max_double=rec["max_double"],
                v24=rec["v24"], rounding=rec["rounding"], n_points=rec["n_points"], n_flagged=rec["n_flagged"],
                n_recomputed=rec["n_recomputed"], n_discarded=rec["n_discarded"], flagged_40=conf["flagged_40"],
                flagged_above_refined=conf["flagged_above_refined"],
                point={n: float(10 ** x) for n, x in zip(C.CASE_PARAMS[case], rec["point_L"])})


# ------------------------------------------------------------------ part 1: c(theta)
def p1_job(args):
    case, k, theta = args
    rng = np.random.default_rng([B5["seeds"]["part1"], k, CASES.index(case)])
    L, _ = C.sample(case, B5["n_points"], rng)
    L[:, 0] = np.log10(theta)
    lo, hi = C.case_box(case)
    lo[0] = hi[0] = np.log10(theta)
    return case, k, sup_search(case, L, lo, hi, law=True)


# ------------------------------------------------------------------ part 2: required uniform M
def p2_job(args):
    """Smallest uniform M for every tol at one t_min (both cases and groups, the same random points for all M)."""
    i_th, th = args
    t_hi = C.CFG["b3"]["ranges"]["t_over_tc"][1]
    Ls, boxes = {}, {}
    for ci, case in enumerate(CASES):
        rng = np.random.default_rng([B5["seeds"]["part2"], i_th, ci])
        Ls[case], _ = C.sample(case, B5["n_points"], rng, t_lo=th, t_hi=t_hi)
        boxes[case] = C.case_box(case, t_lo=th)
    cache = {}
    m_lo, m_hi = 1, 2000

    def F(M):
        if M not in cache:
            worst = None
            for case in CASES:
                r = sup_search(case, Ls[case], *boxes[case], M=float(M))
                for g, v in r.items():
                    if worst is None or v["max_double"] > worst["max_double"]:
                        worst = dict(v, case=case, g=g)
            cache[M] = worst
        return cache[M]["max_double"]
    res = {}
    Mref = 8
    Fr = F(Mref)
    for tol in B5["tol"]:
        M0 = max(1, int(np.ceil(np.sqrt(Fr * Mref ** 2 / tol))))
        lo, hi = max(m_lo, int(M0 / 1.3)), min(m_hi, int(M0 * 1.3) + 1)
        while lo > m_lo and F(lo) <= tol:
            lo = max(m_lo, lo // 2)
        while F(hi) > tol and hi < m_hi:
            hi = min(m_hi, hi * 2)
        if F(lo) <= tol:
            hi = lo
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if F(mid) <= tol:
                hi = mid
            else:
                lo = mid
        res[tol] = dict(M=hi, found=F(hi) <= tol, F_M=cache[hi], F_M_minus_1=cache.get(hi - 1) if hi > 1 else None)
    return i_th, th, res, {M: v["max_double"] for M, v in sorted(cache.items())}


# ------------------------------------------------------------------ parts 3 and 6: graded columns
def column_of(tol, th, kind, M_same):
    rho = np.exp(2.62 * np.sqrt(tol))
    d1 = 2.48 * np.sqrt(tol) * np.sqrt(th)
    if kind == "graded_rule":
        return graded_both(d1, rho)
    if kind == "graded_one_sided":
        return one_sided(M_same, rho), None
    return np.full(M_same, 1.0 / M_same), None


def p3_job(args):
    tol, th, kind, M_same, seed_key = args
    d, m = column_of(tol, th, kind, M_same)
    t_hi = C.CFG["b3"]["ranges"]["t_over_tc"][1]
    out = {}
    for ci, case in enumerate(CASES):
        rng = np.random.default_rng([B5["seeds"][seed_key], int(round(1e6 * tol)), theta_seed(th), ci])
        L, _ = C.sample(case, B5["n_points"], rng, t_lo=th, t_hi=t_hi)
        lo, hi = C.case_box(case, t_lo=th)
        r = sup_search(case, L, lo, hi, colset_fn=lambda n, d=d: colset_from_d(d, n))
        for g, v in r.items():
            out[(case, g)] = v
    return tol, th, kind, d, m, out


# ------------------------------------------------------------------ part 5: pilot cells and random points
def pilot_items():
    pc = C.AP.load_config()["p3_heads"]
    items = []
    c1 = pc["configuration_1"]
    for rb in c1["r_over_B"]:
        for sp in c1["S_prime_over_S2"]:
            items.append(dict(src="pilot_configuration_1", case="a", X=[np.nan, rb ** 2, sp]))
    c2 = pc["configuration_2"]
    for rb in c2["r_over_B2"]:
        for sp in c2["S_prime_over_S2"]:
            for s1 in c2["S1_over_S2"]:
                items.append(dict(src="pilot_configuration_2", case="b", X=[np.nan, rb ** 2, sp, s1, c2["T1_over_T2"]]))
    for cell in c2["paper_cells"]["cells"]:
        for rb in c2["paper_cells"]["r_over_B2"]:
            items.append(dict(src="pilot_paper_" + cell["name"], case="b",
                              X=[np.nan, rb ** 2, cell["S_prime_over_S2"], cell["S1_over_S2"], cell["T1_over_T2"]]))
    return items


def max_over_t(case, X, th, M, refine):
    """max over t in [t_min, 1e3 t_c] of |e_M| (case a: the pumped aquifer 2; b: the larger of both):
    10 nodes per decade, the largest node refined by golden-section in ln t (20 iterations). (value, t/t_c)."""
    t_hi = C.CFG["b3"]["ranges"]["t_over_tc"][1]
    nd = int(round(10 * (np.log10(t_hi) - np.log10(th))))
    tg = th * 10 ** (np.arange(nd + 1) / 10)
    Xs = np.tile(np.asarray(X, float), (tg.size, 1))
    Xs[:, 0] = tg
    v, _ = abs_values(case, np.log10(Xs), C.N_MAIN, float(M))
    v = np.nanmax(v, axis=0)
    k = int(np.argmax(v))
    best = (float(v[k]), float(tg[k]))
    if not refine:
        return best
    a, b = np.log(tg[max(k - 1, 0)]), np.log(tg[min(k + 1, tg.size - 1)])
    gr = (np.sqrt(5) - 1) / 2

    def f(x):
        Xq = np.asarray(X, float).copy()
        Xq[0] = np.exp(x)
        vv, _ = abs_values(case, np.log10(Xq)[None], C.N_MAIN, float(M))
        return float(np.nanmax(vv))
    x1, x2 = b - gr * (b - a), a + gr * (b - a)
    f1, f2 = f(x1), f(x2)
    for _ in range(20):
        if f1 >= f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - gr * (b - a)
            f1 = f(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + gr * (b - a)
            f2 = f(x2)
        for fv, xv in ((f1, x1), (f2, x2)):
            if fv > best[0]:
                best = (fv, float(np.exp(xv)))
    return best


def p5_job(args):
    k, item, th = args
    tol = B5["part5"]["tol"]
    case, X = item["case"], item["X"]

    def ok(M):
        return max_over_t(case, X, th, M, refine=False)[0] <= tol
    lo, hi = 0, 1
    while not ok(hi):
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    M = hi
    e_M = max_over_t(case, X, th, M, refine=True)
    while e_M[0] > tol:
        M += 1
        e_M = max_over_t(case, X, th, M, refine=True)
    e_Mm1 = max_over_t(case, X, th, M - 1, refine=True) if M > 1 else None
    rule = int(np.ceil(np.sqrt(B5["part2"]["C_values"]["computed"] / (tol * th))))
    return dict(k=k, src=item["src"], case=case, X=[None if not np.isfinite(x) else float(x) for x in X],
                t_min_over_tc=th, M_required=M, err_at_M=e_M[0], t_at_M_over_tc=e_M[1],
                err_at_M_minus_1=None if e_Mm1 is None else e_Mm1[0], M_rule_0_0613=rule, ratio=M / rule)


# ------------------------------------------------------------------ part 7: B6
P7_CHUNK = 500


def p7_inputs():
    """Random inputs of part 7 (seed of the config): rho, delta1 before scaling, case and parameters per point."""
    p7c = B5["part7"]
    rng = np.random.default_rng(B5["seeds"]["part7"])
    n7 = p7c["n_points"]
    rhos = rng.uniform(*p7c["rho_range_uniform"], n7)
    dlo, dhi = p7c["delta1_over_b_before_scaling_loguniform"]
    d1s = 10 ** rng.uniform(np.log10(dlo), np.log10(dhi), n7)
    cases = np.where(np.arange(n7) < n7 // 2, "a_prime", "b")
    Lb, _ = C.sample("b", n7, rng, t_lo=p7c["t_over_tc"][0], t_hi=p7c["t_over_tc"][1])
    return rhos, d1s, cases, Lb


def p7_chunks(rhos, d1s, cases, Lb):
    return [(i, rhos[i:i + P7_CHUNK], d1s[i:i + P7_CHUNK], cases[i:i + P7_CHUNK], Lb[i:i + P7_CHUNK])
            for i in range(0, len(rhos), P7_CHUNK)]


def p7_chunk(args):
    """B6 values of one chunk. i0: global index of the first point of the chunk. Every row carries its full record
    (case, group, parameters L, rho, delta1, M, cell fractions d, bound) for the 40-digit confirmation."""
    i0, rhos, d1s, cases, L = args
    out = []
    for case in ("a_prime", "b"):
        sel = np.flatnonzero(cases == case)
        if not sel.size:
            continue
        ds = [graded_both(d1s[i], rhos[i])[0] for i in sel]
        Cp = max(len(d) for d in ds)
        col = dict(d=np.ones((sel.size, Cp)), kap=np.ones((sel.size, Cp)), sig=np.ones((sel.size, Cp)),
                   n=np.array([len(d) for d in ds]), md=np.ones((sel.size, 1)), mkap=np.ones((sel.size, 1)),
                   msig=np.ones((sel.size, 1)), nm=np.ones(sel.size, int))
        for a, d in enumerate(ds):
            col["d"][a, :len(d)] = d
        Lc = L[sel][:, :len(C.CASE_PARAMS[case])]
        v28, sy = abs_values(case, Lc, C.N_MAIN, colset=[col])
        v24, _ = abs_values(case, Lc, C.N_CHECK, colset=[col])
        X2 = sy.tc * np.array([d[0] for d in ds]) ** 2 / sy.t
        om = rhos[sel] - 1
        bound = BND["B6"]["a_X2"] * X2 + BND["B6"]["a_w2"] * om ** 2 + BND["B6"]["a_quartic"] * (X2 ** 2 + om ** 4)
        for g in range(NG[case]):
            for a, i in enumerate(sel):
                out.append(dict(i=int(i0 + i), case=case, group=GN[g], rho=float(rhos[i]), d1_before=float(d1s[i]),
                                M=len(ds[a]), X2=float(X2[a]), omega=float(om[a]), e=float(v28[g][a]),
                                e24=float(v24[g][a]), bound=float(bound[a]), ratio=float(v28[g][a] / bound[a]),
                                rounding=bool(abs(v28[g][a] - v24[g][a]) / bound[a] > THR_RATIO), L=Lc[a],
                                d=ds[a]))
    return out


def _p7_mp(rec):
    """40-digit B6 ratio of one point from its own full record (no index into other arrays). The cell fractions
    of the record are checked against the rule for its own rho and delta1 before use."""
    d = np.asarray(rec["d"], float)
    d_rule = graded_both(rec["d1_before"], rec["rho"])[0]
    if len(d) != rec["M"] or len(d_rule) != len(d) or not np.allclose(d, d_rule, rtol=0, atol=1e-15):
        raise ValueError(f"record of point {rec['i']}: cell fractions do not match its rho and delta1")
    return mp_abs(rec["case"], np.asarray(rec["L"], float), GN.index(rec["group"]), d=d) / rec["bound"]


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = C.Run(__file__, "b5", extra=[C.HERE / "b3_suprema.py", C.ROOT / "experiments" / "revision" / "r11_contours_fast.py"])
    W, winfo = C.workers()
    run.log(f"workers {W} ({winfo})")
    t0 = time.time()
    res = {}
    thetas = 10 ** (-4 + np.arange(29) / 4)
    ths = B5["t_min_over_tc"]
    with ProcessPoolExecutor(W) as pool:
        # ---------------- part 1
        p1 = list(pool.map(p1_job, [(case, k, th) for case in CASES for k, th in enumerate(thetas)], chunksize=1))
        conf = confirm(pool, [((case, k, g), case, rec, g, None, None, True) for case, k, out in p1
                              for g, rec in out.items()])
        part1 = {}
        for gname in GN:
            det, vals = {}, []
            for k in range(len(thetas)):
                rows = []
                for case, kk, out in p1:
                    if kk == k:
                        for g, rec in out.items():
                            if GN[g] == gname:
                                rows.append(dict(pack(case, rec, conf[(case, k, g)]), case=case))
                det[k] = rows
                vals.append(max(r["max_confirmed"] for r in rows))
            Cw = [max(vals[m] * thetas[k] / thetas[m] for m in range(k, len(thetas))) for k in range(len(thetas))]
            part1[gname] = dict(theta=thetas, c=vals, C_window=Cw, detail=det)
        res["part1"] = part1
        run.log(f"part1 ({time.time() - t0:.0f} s): c(theta) pumped max {max(part1['pumped']['c']):.5f}, other max "
                f"{max(part1['other']['c']):.5f}")
        # ---------------- part 2
        th2 = ths + [B5["t_min_over_tc_uniform_extra"]]
        p2 = list(pool.map(p2_job, list(enumerate(th2)), chunksize=1))
        items = []
        for i_th, th, r, cache in p2:
            for tol, v in r.items():
                items.append(((th, tol, "M"), v["F_M"]["case"], v["F_M"], v["F_M"]["g"], float(v["M"]), None, False))
                if v["F_M_minus_1"] is not None:
                    w = v["F_M_minus_1"]
                    items.append(((th, tol, "M-1"), w["case"], w, w["g"], float(v["M"] - 1), None, False))
        conf = confirm(pool, items)
        part2 = {}
        for i_th, th, r, cache in p2:
            for tol, v in r.items():
                cM = conf[(th, tol, "M")]
                cm1 = conf.get((th, tol, "M-1"))
                part2[f"theta{th:g}_tol{tol:g}"] = dict(
                    t_min_over_tc=th, tol=tol, M_required=v["M"], found_in_range=v["found"],
                    at_M=dict(pack(v["F_M"]["case"], v["F_M"], cM), case=v["F_M"]["case"], group=GN[v["F_M"]["g"]]),
                    at_M_minus_1=None if cm1 is None else dict(pack(v["F_M_minus_1"]["case"], v["F_M_minus_1"], cm1),
                                                              case=v["F_M_minus_1"]["case"],
                                                              group=GN[v["F_M_minus_1"]["g"]]),
                    confirmed_ok=bool(cM["max_confirmed"] <= tol) and (cm1 is None or cm1["max_confirmed"] > tol),
                    M_rule_0_0613=int(np.ceil(np.sqrt(B5["part2"]["C_values"]["computed"] / (tol * th)))),
                    M_rule_0_4419=int(np.ceil(np.sqrt(B5["part2"]["C_values"]["proven"] / (tol * th)))),
                    sup_double_by_M=cache)
        res["part2"] = part2
        run.log(f"part2 ({time.time() - t0:.0f} s): tol 1%: M " +
                str([part2[f'theta{th:g}_tol0.01']['M_required'] for th in th2]) + ", confirmed " +
                str([part2[f'theta{th:g}_tol0.01']['confirmed_ok'] for th in th2]))
        # ---------------- part 3
        p3 = list(pool.map(p3_job, [(tol, th, "graded_rule", None, "part3") for tol in B5["tol"] for th in ths],
                           chunksize=1))
        conf = confirm(pool, [((tol, th, case, g), case, rec, g, None, d, False) for tol, th, kind, d, m, out in p3
                              for (case, g), rec in out.items()])
        part3 = {}
        for tol, th, kind, d, m, out in p3:
            grp = {f"{case}|{GN[g]}": dict(pack(case, rec, conf[(tol, th, case, g)])) for (case, g), rec in out.items()}
            pm = max(v["max_confirmed"] for k, v in grp.items() if k.endswith("pumped"))
            ot = [v["max_confirmed"] for k, v in grp.items() if k.endswith("other")]
            part3[f"theta{th:g}_tol{tol:g}"] = dict(t_min_over_tc=th, tol=tol, m=m, M=len(d), d=d,
                                                    rho=float(np.exp(2.62 * np.sqrt(tol))),
                                                    delta1_before_scaling=float(2.48 * np.sqrt(tol) * np.sqrt(th)),
                                                    groups=grp, err_over_tol_pumped=pm / tol,
                                                    err_over_tol_other=max(ot) / tol if ot else None)
        res["part3"] = part3
        run.log(f"part3 ({time.time() - t0:.0f} s): tol 1%: M " + str([part3[f'theta{th:g}_tol0.01']['M'] for th in ths])
                + ", err/tol " + str([round(part3[f'theta{th:g}_tol0.01']['err_over_tol_pumped'], 3) for th in ths]))
        res["part4"] = {f"theta{th:g}_tol{tol:g}": dict(graded_M=part3[f"theta{th:g}_tol{tol:g}"]["M"],
                                                        uniform_required_M=part2[f"theta{th:g}_tol{tol:g}"]["M_required"],
                                                        ratio_uniform_over_graded=part2[f"theta{th:g}_tol{tol:g}"]["M_required"]
                                                        / part3[f"theta{th:g}_tol{tol:g}"]["M"])
                        for th in ths for tol in B5["tol"]}
        # ---------------- part 6
        tol6 = B5["part6"]["tol"]
        jobs = [(tol6, th, kind, part3[f"theta{th:g}_tol{tol6:g}"]["M"], "part6") for th in ths
                for kind in B5["part6"]["columns"]]
        p6 = list(pool.map(p3_job, jobs, chunksize=1))
        conf = confirm(pool, [((th, kind, case, g), case, rec, g, None, d, False) for tol, th, kind, d, m, out in p6
                              for (case, g), rec in out.items()])
        part6 = {}
        for tol, th, kind, d, m, out in p6:
            part6.setdefault(f"theta{th:g}", {})[kind] = dict(
                M=len(d), groups={f"{case}|{GN[g]}": dict(pack(case, rec, conf[(th, kind, case, g)]),
                                                          err_over_tol=conf[(th, kind, case, g)]["max_confirmed"] / tol)
                                  for (case, g), rec in out.items()})
            part6[f"theta{th:g}"][kind]["err_over_tol_max"] = max(v["err_over_tol"] for v in
                                                                  part6[f"theta{th:g}"][kind]["groups"].values())
        res["part6"] = part6
        run.log(f"part6 ({time.time() - t0:.0f} s): " + str({th: {k: round(v["err_over_tol_max"], 3) for k, v in d.items()}
                                                            for th, d in part6.items()}))
        # ---------------- part 5
        pilot = pilot_items()
        jobs = [(k, it, th) for k, it in enumerate(pilot) for th in B5["part5"]["pilot_t_min_over_tc"]]
        rng = np.random.default_rng(B5["seeds"]["part5_random"])
        nr = B5["part5"]["n_random"]
        Lr, _ = C.sample("b", nr, rng)
        thr_ = 10 ** rng.uniform(-4, -1, nr)
        for q in range(nr):
            X = list(10 ** Lr[q])
            X[0] = np.nan
            jobs.append((len(pilot) + q, dict(src="random", case="b", X=X), float(thr_[q])))
        p5 = list(pool.map(p5_job, jobs, chunksize=4))
        rp = [r["ratio"] for r in p5 if r["src"] != "random"]
        rr = [r["ratio"] for r in p5 if r["src"] == "random"]

        def stat(x):
            return dict(n=len(x), min=min(x), median=float(np.median(x)), max=max(x))
        res["part5"] = dict(rows=p5, pilot=stat(rp), random=stat(rr), all=stat(rp + rr))
        run.log(f"part5 ({time.time() - t0:.0f} s): pilot M/rule {res['part5']['pilot']}, random {res['part5']['random']}")
        # ---------------- part 7
        rhos, d1s, cases, Lb = p7_inputs()
        p7 = [r for part in pool.map(p7_chunk, p7_chunks(rhos, d1s, cases, Lb)) for r in part]
        acc = [r for r in p7 if not r["rounding"] and np.isfinite(r["ratio"])]
        flg = [r for r in p7 if r["rounding"] and np.isfinite(r["ratio"])]
        acc.sort(key=lambda r: -r["ratio"])
        kth = acc[TOP - 1]["ratio"] if len(acc) >= TOP else -np.inf
        fc = sorted([r for r in flg if r["ratio"] > kth], key=lambda r: -r["ratio"])[:TOP]
        chk = acc[:NCONF] + fc
        v40 = list(pool.map(_p7_mp, chk, chunksize=1))
        for r, v in zip(chk, v40):
            r["ratio_40"] = v
        mx40 = max(v40)
        res["part7"] = dict(n=len(p7), n_rounding=len(flg), n_recomputed=len(fc), n_discarded=len(flg) - len(fc),
                            violations=sum(r["ratio"] > VT for r in acc),
                            max_ratio_double=acc[0]["ratio"], max_ratio_confirmed=mx40,
                            bound_violated_confirmed=bool(mx40 > VT), confirmed=chk,
                            deliberate_bound_over_20=dict(n_above=sum(r["ratio"] > 1 / 20 for r in acc),
                                                          detected=sum(r["ratio"] > 1 / 20 for r in acc) > 0),
                            ratio_by_point=[dict(case=r["case"], group=r["group"], X2=r["X2"], omega=r["omega"],
                                                 M=r["M"], ratio=r["ratio"]) for r in acc])
        run.log(f"part7 ({time.time() - t0:.0f} s): B6 violations {res['part7']['violations']}, max ratio "
                f"{acc[0]['ratio']:.4f} (40 digits {mx40:.4f}), rounding {len(flg)}, bound/20 exceeded "
                f"{res['part7']['deliberate_bound_over_20']['n_above']}")
        if mx40 > VT:
            run.log("STOP: B6 violated and confirmed in 40 digits")
    res["compute_time_s"] = round(time.time() - t0, 1)
    rows = [dict(part="part2", key=k, t_min_over_tc=v["t_min_over_tc"], tol=v["tol"], M_required=v["M_required"],
                 M_rule_0_0613=v["M_rule_0_0613"], M_rule_0_4419=v["M_rule_0_4419"],
                 err_at_M=v["at_M"]["max_confirmed"], confirmed_ok=v["confirmed_ok"]) for k, v in res["part2"].items()]
    rows += [dict(part="part3", key=k, t_min_over_tc=v["t_min_over_tc"], tol=v["tol"], M=v["M"],
                  err_over_tol_pumped=v["err_over_tol_pumped"], err_over_tol_other=v["err_over_tol_other"])
             for k, v in res["part3"].items()]
    run.save(res, rows=rows, suffix="_repro" if a.repro else "", workers=W, seeds=B5["seeds"])
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b5.json', C.OUT / 'b5_repro.json')}")


if __name__ == "__main__":
    main()
