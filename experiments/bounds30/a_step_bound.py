"""A: the bound (25) that the run itself supplies (configs/bounds30.json A).

3.1 Lambda_{k,n} (common30.lambda_table, bisection to relative 1e-14) and its tests: equal steps, Lambda <= 1/(t_n - t_k),
    one cell with n equal steps, k = 1, lambda tau = 1/(n - 2): ratio error/bound for n = 100, 1000, 100 000.
3.2 Twenty linear fields (seeds 1-20, linear variant of the example stage), every well alone (2500 m3/d, aquifer 2), graded 1 %
    column, (51; 1.04) and (101; 1.02): 160 runs; the drawdown in the well cell is stored after every step
    (GradedSolver and refresh_common.march called). Reference s(t_n): same grid and same column, exact in time
    (experiments/example/exact.py, 16 Talbot nodes; 20 nodes for d = max(1e-8 m, 3 |s16 - s20|)) at 10, 20, 60, 365 d.
3.3 step_bound.csv; S1.  3.4 broken bounds: (a) n for n_e, (b) own drawdown of each well; two-cell example.
3.5 Fields 11-20, four wells together, (51; 1.04): R_q and R_o (unit well at o, separate run), S2.
3.6 The 29 unconfined problems: ratio error/R_q of sum_a Q_a s_a from the runs with the reference column and
    (51; 1.04) (arrays of the extrapolation and closing stages; group B repeated with the well cells of aquifer 2 stored) - description only.
Functions of c1_ten_fields.py, exact.py, graded_solver.py, b_blind_fields.py and c2_example.py are called.
Usage: python experiments/bounds30/a_step_bound.py [--repro]   (repro: field 1, single-well runs and reference)
"""
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common30 as K  # noqa: E402
import numpy as np  # noqa: E402
import c1_ten_fields as C1  # noqa: E402
import exact as EXA  # noqa: E402
from graded_solver import GradedSolver  # noqa: E402

X, N, F, B, C2 = K.X, K.N, K.F, K.B, K.C2
NAME = "a_step_bound"
P = K.CFG["A"]
PS, PM = P["single_well"], P["multi_well"]
MARKS = [float(m) for m in PS["output_times_d"]]
assert MARKS == C1.MARKS and PS["t_min_d"] == C1.TMIN and PS["t_end_d"] == C1.TEND and PS["Q_m3_d"] == C1.Q
SEQS = list(PS["steps"])
assert all(tuple(X.CFG["steps"]["pairs_n0_f"][{"51_104": "0.01", "101_102": "0.005"}[s]]) == tuple(PS["steps"][s])
           for s in SEQS)
Q = C1.Q
U_SINGLE = X.U_m(Q=Q)                         # U^Sigma for one well of 2500 m3/d (= U^m)
U_MULTI = X.U_m(Q=4 * Q)                      # U^Sigma for the four wells together
OBS_O = PM["o"]


def taus_of(seq):
    return np.asarray(C1.step_seq(seq), float)


def fracs(ex):
    return [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], C1.TOL, C1.TMIN) for k in range(2)]


def o_cells(ex):
    """(aquifer 0-based, flat cell) of the four places o."""
    out = []
    for o in OBS_O:
        j, i = ex.g.nearest_cell(*o["xy_m"])
        assert abs(ex.g.xc[i] - o["xy_m"][0]) < 1e-6 and abs(ex.g.yc[j] - o["xy_m"][1]) < 1e-6
        out.append((o["aquifer"] - 1, ex.flat(j, i)))
    return out


# ------------------------------------------------------------------ jobs
def exact_job(seed):
    """Unit sources at the four well cells (aquifer 2); values at the four well cells and at p5 in three aquifers,
    16 and 20 nodes, graded column."""
    ex = X.Example(seed)
    xs = EXA.Exact(ex)
    fr = fracs(ex)
    cols = [EXA.Column("graded", frac=fr[0]), EXA.Column("graded", frac=fr[1])]
    nc = ex.nc
    src = [nc + ex.flat(j, i) for (j, i) in ex.wells_ji]
    cells = src + [k * nc + c for (k, c) in o_cells(ex)[1:]]
    nn = X.CFG["exact_linear"]
    s16 = xs.solve(MARKS, cols, src, n=nn["talbot_nodes"])[:, cells, :]
    s20 = xs.solve(MARKS, cols, src, n=nn["check_nodes"])[:, cells, :]
    return {"s16": s16, "s20": s20, "cells": cells, "sources": src, "n16": nn["talbot_nodes"], "n20": nn["check_nodes"]}


def _linear_run(seed, wells, obs, taus):
    ex = X.Example(seed)
    y = GradedSolver(ex.model([1, 1], linear=True, wells=wells), fracs(ex))
    H0 = ex.H0()
    r = X.RF.march(y, H0, taus, obs=obs, field_times=MARKS)
    s = {nm: r["obs"][0, i] - r["obs"][:, i] for i, nm in enumerate(r["obs_names"])}
    a1 = X.EX["aquifer1"]
    depth = np.array([a1["ground_z_m"] - r["fields"][m][0] for m in MARKS])
    return {"s": s, "t": r["t"], "n_steps": len(taus), "balance_max": r["balance_max"], "picard_all": r["picard_all"],
            "iter_max": r["iter_max"], "depth_range_m": [float(depth.min()), float(depth.max())]}


def single_job(seed, w, seq):
    ex = X.Example(seed)
    j, i = ex.wells_ji[w]
    return _linear_run(seed, [(1, j, i, Q)], {"w": [(1, ex.flat(j, i))]}, taus_of(seq))


def multi_job(seed):
    ex = X.Example(seed)
    obs = {f"w{n + 1}": [(1, ex.flat(j, i))] for n, (j, i) in enumerate(ex.wells_ji)}
    for o, (k, c) in zip(OBS_O[1:], o_cells(ex)[1:]):
        obs[o["name"]] = [(k, c)]
    return _linear_run(seed, [(1, j, i, Q) for (j, i) in ex.wells_ji], obs, taus_of(PM["steps"]))


def unit_job(seed, oi):
    ex = X.Example(seed)
    k, c = o_cells(ex)[oi]
    j, i = divmod(c, ex.nx)
    return _linear_run(seed, [(k, j, i, 1.0)], {"o": [(k, c)]}, taus_of(PM["steps"]))


def run_job(arg):
    key, use_cache = arg
    t0 = time.time()
    kind = key[0]
    if kind == "exact":
        fn, a, grp = (lambda s: exact_job(s)), key[1], "a_exact"
    elif kind == "single":
        fn, a, grp = (lambda kk: single_job(*kk)), key[1:], "a_single"
    elif kind == "multi":
        fn, a, grp = (lambda s: multi_job(s)), key[1], "a_multi"
    elif kind == "unit":
        fn, a, grp = (lambda kk: unit_job(*kk)), key[1:], "a_unit"
    elif kind == "c2":
        r = K.c2_run((dict(seed=key[1], run="r51"), use_cache))
        return key, r, round(time.time() - t0, 1), r["peak_mb"]
    else:
        raise ValueError(kind)
    r = K.cached(grp, "_".join(str(x) for x in key[1:]), fn, a, use_cache)
    return key, r, round(time.time() - t0, 1), F.peak_mb()


def cost(key):
    return {"exact": 60.0, "single": 0.0, "multi": 70.0, "unit": 60.0, "c2": 120.0}[key[0]] + \
        (len(taus_of(key[3])) * 0.4 if key[0] == "single" else 0.0)


# ------------------------------------------------------------------ 3.1 tests of Lambda
def lambda_tests():
    out = {"equal_steps": [], "simple_bound_violations": 0, "simple_bound_checked": 0}
    for q in (2, 3, 10, 100, 1000):
        tau = 0.37
        taus = np.full(q + 1, tau)
        lam_tab = K.lambda_table(taus, q + 1)[0]           # k = 1, q steps after it
        lam_one, _ = K.lambda_factor(taus, 1, q + 1)
        exact = math.exp((q - 1) * math.log(q - 1) - q * math.log(q)) / tau if q >= 2 else None
        out["equal_steps"].append({"q": q, "table": float(lam_tab), "single": lam_one, "formula": exact,
                                   "rel_difference": abs(lam_tab - exact) / exact})
    out["equal_steps_max_rel_difference"] = max(r["rel_difference"] for r in out["equal_steps"])
    for seq in SEQS:
        taus = taus_of(seq)
        for m in MARKS:
            n = K.step_index(taus, m)
            L = K.lambda_table(taus, n)
            te = np.cumsum(taus)
            simple = 1.0 / (te[n - 1] - te[:n - 1])
            out["simple_bound_checked"] += n - 1
            out["simple_bound_violations"] += int(np.sum(L > simple * (1 + 1e-12)))
            one = [K.lambda_factor(taus, k, n)[0] for k in (1, n // 2, n - 2, n - 1)]
            out.setdefault("table_vs_single_max_rel", 0.0)
            out["table_vs_single_max_rel"] = max(out["table_vs_single_max_rel"],
                                                 max(abs(a - L[k - 1]) / L[k - 1] for a, k in zip(one, (1, n // 2, n - 2, n - 1))))
    exp_ratio = P["lambda"]["tests"]["single_cell_ratio"]
    rec = []
    for n, ev in zip(exp_ratio["n"], exp_ratio["expected"]):
        x = 1.0 / (n - 2)                     # lambda tau, tau = 1, Q = 1, one cell: s = (1 - e^{-lambda t})/lambda
        lam, tau = x, 1.0
        tn = n * tau
        # error = (R_n - e^{-lambda t_n})/lambda, R_n = (1 + x)^-n; e^{-n x} expm1(n (x - log1p x))
        d = x - math.log1p(x)
        err = math.exp(-n * x) * math.expm1(n * d) / lam
        R1 = 1.0 / (1.0 + x)                  # (s^1 - s^0)/tau_1 = R_1
        q = n - 1
        Lam = math.exp((q - 1) * math.log(q - 1) - q * math.log(q)) / tau
        bound = tn * tn / (2.0 * n) * Lam * R1
        rec.append({"n": n, "lambda_tau": x, "error": err, "bound": bound, "ratio": err / bound, "expected": ev,
                    "difference": err / bound - ev})
    out["single_cell"] = rec
    return out


# ------------------------------------------------------------------ 3.4 two-cell example
def two_cell():
    E = P["broken"]["b_example"]
    eps = 1e-3
    marks = [1.0, 2.0, 5.0, 10.0]
    taus = X.steps(1.0, 10.0, 51, 1.04, marks)
    te = np.cumsum(taus)
    out = []
    for g in (10.0, 100.0, 1000.0):
        lam = np.array([eps, 2 * g + eps])
        for q1 in (0.0, 0.01, 0.1):
            Qv = np.array([q1, 1.0])
            z = np.array([[1, 1], [1, -1]]) / math.sqrt(2.0)          # rows: eigenvectors
            c = z[:, 0] * (z @ Qv)                                     # coefficients of cell 1
            Rk = np.exp(-np.cumsum(np.log1p(np.multiply.outer(taus, lam)), axis=0))   # (n, 2)
            s_k = np.concatenate([[0.0], (c * (1 - Rk) / lam).sum(1)])
            for m in marks:
                n = K.step_index(taus, m)
                tn = te[n - 1]
                err = float((c * (Rk[n - 1] - np.exp(-lam * tn)) / lam).sum())
                rr = K.rhs25(s_k, taus, n)
                viol_low = err < -1e-15 * max(1.0, abs(s_k[n]))
                k_up = [int(k) for k, v in zip(range(1, n), rr["R"]) if err > v * (1 + 1e-12)]
                out.append({"g": g, "q1": q1, "t": m, "error": err, "own_bound_best": rr["best"], "best_k": rr["best_k"],
                            "lower_violated": bool(viol_low), "upper_violated_k": len(k_up),
                            "violated": bool(viol_low or k_up)})
    return {"setting": E, "cases": out, "n_violated": sum(1 for r in out if r["violated"]),
            "n_cases": len(out), "example": next((r for r in out if r["violated"]), None)}


# ------------------------------------------------------------------ analysis
def single_analysis(seed, w, seq, run, ref, LAM):
    taus = taus_of(seq)
    assert run["n_steps"] == len(taus)
    s = run["s"]["w"]
    rows = []
    for it, m in enumerate(MARKS):
        n = K.step_index(taus, m)
        rr = K.rhs25(s, taus, n, Lam=LAM[(seq, m)])
        ra = K.rhs25(s, taus, n, Lam=LAM[(seq, m)], use_n=True)
        se = Q * float(ref["s16"][it, w, w])
        d = max(1e-8, 3.0 * Q * abs(float(ref["s16"][it, w, w] - ref["s20"][it, w, w])))
        err = se - float(s[n])
        bound = rr["best"]
        rows.append({"field": seed, "well": w + 1, "steps": seq, "t_d": m, "n": n, "n_e": rr["n_e"],
                     "error_m": err, "bound_m": bound, "d_m": d,
                     "error_pct_U": K.pct(err, U_SINGLE[1]), "bound_pct_U": K.pct(bound, U_SINGLE[1]),
                     "ratio": err / bound, "best_k": rr["best_k"], "best_tk_over_tn": rr["best_tk_over_tn"],
                     "bound_half_m": rr["half"], "half_tk_over_tn": rr["half_tk_over_tn"],
                     "bound_half_pct_U": K.pct(rr["half"], U_SINGLE[1]),
                     "S1_passed": bool(-d <= err <= bound + d),
                     "broken_a_bound_m": ra["best"], "broken_a_violated": bool(err > ra["best"] + d),
                     "rate_min": rr["rate_min"]})
    return rows


def multi_analysis(seed, run, units, ref, LAM):
    taus = taus_of(PM["steps"])
    s = run["s"]
    S = Q * (s["w1"] + s["w2"] + s["w3"] + s["w4"])                    # sum_a Q_a s_a
    names = [o["name"] for o in OBS_O]
    rows = []
    for it, m in enumerate(MARKS):
        n = K.step_index(taus, m)
        L = LAM[(PM["steps"], m)]
        Rq = K.rhs25(S, taus, n, Lam=L)
        Rq_a = K.rhs25(S, taus, n, Lam=L, use_n=True)
        for oi, nm in enumerate(names):
            ru = units[oi]["s"]["o"]
            Ro = K.rhs25(ru, taus, n, Lam=L)
            Ro_a = K.rhs25(ru, taus, n, Lam=L, use_n=True)
            ci = 0 if oi == 0 else 3 + oi                         # row of the reference cell list
            se = Q * float(ref["s16"][it, ci, :].sum())
            d = max(1e-8, 3.0 * Q * abs(float((ref["s16"][it, ci, :] - ref["s20"][it, ci, :]).sum())))
            sn = float((s["w1"] if oi == 0 else s[nm])[n])
            err = se - sn
            bd = math.sqrt(max(Rq["best"], 0.0) * max(Ro["best"], 0.0))
            bd_a = math.sqrt(max(Rq_a["best"], 0.0) * max(Ro_a["best"], 0.0))
            rows.append({"field": seed, "o": nm, "t_d": m, "n": n, "error_m": err, "bound_m": bd, "d_m": d,
                         "error_pct_U": K.pct(err, U_MULTI[OBS_O[oi]["aquifer"] - 1]),
                         "bound_pct_U": K.pct(bd, U_MULTI[OBS_O[oi]["aquifer"] - 1]),
                         "ratio": abs(err) / bd if bd > 0 else None, "R_q": Rq["best"], "R_q_k": Rq["best_k"],
                         "R_o": Ro["best"], "R_o_k": Ro["best_k"], "S2_passed": bool(abs(err) <= bd + d),
                         "broken_a_bound_m": bd_a, "broken_a_violated": bool(abs(err) > bd_a + d)})
        # (b): each well cell judged with its own drawdown while all wells pump
        for w in range(4):
            sw = s[f"w{w + 1}"]
            rb = K.rhs25(sw, taus, n, Lam=L)
            se = Q * float(ref["s16"][it, w, :].sum())
            d = max(1e-8, 3.0 * Q * abs(float((ref["s16"][it, w, :] - ref["s20"][it, w, :]).sum())))
            err = se - float(sw[n])
            rows.append({"field": seed, "o": f"broken_b_well{w + 1}", "t_d": m, "n": n, "error_m": err,
                         "bound_m": rb["best"], "d_m": d, "broken_b_violated": bool(err < -d or err > rb["best"] + d)})
    return rows


def unconfined_group(group):
    """(problem label, Q list, runs r51/s200/s400 dict, well layer) of one group of the 29 problems."""
    out = []
    if group == "A":
        rates = B.rates()
        for s in B.P["group1"]["seeds"]:
            Qs = rates[s]
            R = {}
            for run in ("r51", "s200", "s400"):
                f = F.CACHE_DIR / "b" / f"{B.key_of(dict(group=1, seed=s, run=run, Q=Qs))}.pkl"
                R[run] = K.pickle.loads(f.read_bytes()) if f.exists() else None
            out.append((f"A_s{s}", Qs, R, "l1"))
    elif group == "C":
        cdir = str(K.ROOT / "experiments" / "closing")
        if cdir not in sys.path:
            sys.path.append(cdir)
        import ccommon as CC  # noqa: E402  (the closing stage)
        import closing_jobs as J21  # noqa: E402
        import json as _js
        rates = _js.loads((CC.OUT / "rates_group3.json").read_text(encoding="utf-8"))["results"]["rates"]
        for s in CC.CCFG["A_third_blind"]["seeds"]:
            Qs = rates[str(s)]["Q_m3_d"]
            R = {}
            for run in ("r51", "s200", "s400"):
                k = J21.key_of(dict(kind="g1", seed=s, run=run, Q=Qs, label="g3"))
                f = CC.cache_path("b3", k)
                R[run] = CC.load("b3", k) if f.exists() else None
            out.append((f"C_s{s}", Qs, R, "l1"))
    else:
        for s in B.P["group2"]["seeds"]:
            R = {"s200": K.old_c2_cache(s, "s200"), "s400": K.old_c2_cache(s, "s400"), "r51": None}
            out.append((f"B_s{s}", [Q] * 4, R, "l2"))
    return out


def unconfined_analysis(label, Qs, R, layer, r51_new=None):
    if r51_new is not None:
        R = dict(R, r51=r51_new)
    if any(R.get(k) is None for k in ("r51", "s200", "s400")):
        return [{"problem": label, "note": "array not available"}]
    r = R["r51"]
    taus = np.diff(r["t"])
    ex = X.Example(int(label.split("_s")[1]))
    E = N.extrapolate(R["s200"]["fields"], R["s400"]["fields"])
    S = sum(q * np.asarray(r["s_obs"][f"w{w + 1}_{layer}"]) for w, q in enumerate(Qs))
    lk = 0 if layer == "l1" else 1
    cells = [ex.flat(j, i) for (j, i) in ex.wells_ji]
    rows = []
    for it, m in enumerate(B.MARKS):
        n = K.step_index(taus, m)
        rr = K.rhs25(S, taus, n)
        SE = sum(q * float(E[it, lk, c]) for q, c in zip(Qs, cells))
        err = SE - float(S[n])
        rows.append({"problem": label, "t_d": m, "n": n, "error_sumQs": err, "R_q": rr["best"], "R_q_k": rr["best_k"],
                     "ratio": err / rr["best"] if rr["best"] > 0 else None, "rate_min": rr["rate_min"],
                     "note": "description, not a test ((25) is not proved for a water table)"})
    return rows


def main(repro=False):
    run = K.Run(__file__, NAME, extra=[Path(C1.__file__), Path(EXA.__file__)], repro=repro,
                seeds={"single": PS["fields"] if not repro else [1], "multi": PM["fields"] if not repro else []})
    fields = [1] if repro else PS["fields"]
    jobs = [("exact", s) for s in fields] + [("single", s, w, q) for s in fields for w in range(4) for q in SEQS]
    if not repro:
        jobs += [("multi", s) for s in PM["fields"]] + [("unit", s, oi) for s in PM["fields"] for oi in range(len(OBS_O))]
        jobs += [("c2", s) for s in B.P["group2"]["seeds"]]
    for s in PM["fields"]:
        if not repro:
            assert ("exact", s) in jobs
    jobs.sort(key=lambda k: -cost(k))
    nw, info = K.workers(mem_per_process_mb=400)
    run.log(f"A: {len(jobs)} jobs, workers {nw} {info}")
    done_n = [0]

    def on_done(r):
        done_n[0] += 1
        run.log(f"done {r[0]} in {r[2]} s, peak {r[3]} MB ({done_n[0]}/{len(jobs)})")
    recs = K.parallel(run_job, [(k, not repro) for k in jobs], nw, on_done=on_done)
    R = {r[0]: r[1] for r in recs}
    timing = {"_".join(str(x) for x in r[0]): r[2] for r in recs}
    # Lambda tables
    LAM = {}
    for seq in SEQS:
        taus = taus_of(seq)
        for m in MARKS:
            LAM[(seq, m)] = K.lambda_table(taus, K.step_index(taus, m))
    res = {"lambda_tests": lambda_tests(), "U_sigma_single_m": U_SINGLE, "U_sigma_multi_m": U_MULTI}
    rows = []
    single = {}
    for s in fields:
        ref = R[("exact", s)]
        fr_rows = []
        for w in range(4):
            for seq in SEQS:
                fr_rows += single_analysis(s, w, seq, R[("single", s, w, seq)], ref, LAM)
        single[f"f{s}"] = {"rows": fr_rows,
                           "depth_range_m": [min(R[("single", s, w, q)]["depth_range_m"][0] for w in range(4) for q in SEQS),
                                             max(R[("single", s, w, q)]["depth_range_m"][1] for w in range(4) for q in SEQS)],
                           "balance_max": max(R[("single", s, w, q)]["balance_max"] for w in range(4) for q in SEQS),
                           "picard_all": all(R[("single", s, w, q)]["picard_all"] for w in range(4) for q in SEQS),
                           "n_steps": {q: R[("single", s, 0, q)]["n_steps"] for q in SEQS}}
        rows += fr_rows
    res["single"] = single
    if not repro:
        ratios = np.array([r["ratio"] for r in rows])
        viol = [r for r in rows if not r["S1_passed"]]
        res["S1"] = {"n_checked": len(rows), "n_violated": len(viol), "violations": viol, "passed": not viol,
                     "ratio_largest": float(ratios.max()), "ratio_median": float(np.median(ratios)),
                     "ratio_smallest": float(ratios.min()),
                     "ratio_largest_at": max(rows, key=lambda r: r["ratio"]),
                     "error_negative_beyond_d": sum(1 for r in rows if r["error_m"] < -r["d_m"]),
                     "warnings_without_need": sum(1 for r in rows if r["bound_pct_U"] > 1.0 and r["error_pct_U"] < 1.0),
                     "bound_above_1pct": sum(1 for r in rows if r["bound_pct_U"] > 1.0),
                     "error_above_1pct": sum(1 for r in rows if r["error_pct_U"] > 1.0),
                     "per_steps": {q: {"ratio_largest": max(r["ratio"] for r in rows if r["steps"] == q),
                                       "ratio_median": float(np.median([r["ratio"] for r in rows if r["steps"] == q])),
                                       "warnings_without_need": sum(1 for r in rows if r["steps"] == q and r["bound_pct_U"] > 1.0
                                                                    and r["error_pct_U"] < 1.0),
                                       "error_largest_pct_U": max(r["error_pct_U"] for r in rows if r["steps"] == q),
                                       "bound_largest_pct_U": max(r["bound_pct_U"] for r in rows if r["steps"] == q)}
                                   for q in SEQS},
                     "half_over_best": {"min": min(r["bound_half_m"] / r["bound_m"] for r in rows),
                                        "max": max(r["bound_half_m"] / r["bound_m"] for r in rows)},
                     "best_tk_over_tn_range": [min(r["best_tk_over_tn"] for r in rows), max(r["best_tk_over_tn"] for r in rows)],
                     "d_largest_m": max(r["d_m"] for r in rows)}
        broken_a = sum(1 for r in rows if r["broken_a_violated"])
        # 3.5
        mrows = []
        for s in PM["fields"]:
            mrows += multi_analysis(s, R[("multi", s)], [R[("unit", s, oi)] for oi in range(len(OBS_O))],
                                    R[("exact", s)], LAM)
        mo = [r for r in mrows if not r["o"].startswith("broken_b")]
        mb = [r for r in mrows if r["o"].startswith("broken_b")]
        v2 = [r for r in mo if not r["S2_passed"]]
        res["multi"] = {"rows": mrows, "S2": {"n_checked": len(mo), "n_violated": len(v2), "violations": v2, "passed": not v2,
                                              "ratio_largest": max(r["ratio"] for r in mo),
                                              "ratio_median": float(np.median([r["ratio"] for r in mo])),
                                              "per_o": {o["name"]: {"ratio_largest": max(r["ratio"] for r in mo if r["o"] == o["name"]),
                                                                    "ratio_median": float(np.median([r["ratio"] for r in mo if r["o"] == o["name"]])),
                                                                    "error_largest_pct_U": max(abs(r["error_pct_U"]) for r in mo if r["o"] == o["name"]),
                                                                    "bound_largest_pct_U": max(r["bound_pct_U"] for r in mo if r["o"] == o["name"])}
                                                        for o in OBS_O}}}
        res["S3"] = {"a_single_violations": broken_a, "a_single_checked": len(rows),
                     "a_multi_violations": sum(1 for r in mo if r["broken_a_violated"]), "a_multi_checked": len(mo),
                     "b_multi_violations": sum(1 for r in mb if r["broken_b_violated"]), "b_multi_checked": len(mb),
                     "two_cell": two_cell()}
        res["S3"]["any_violated"] = bool(res["S3"]["a_single_violations"] or res["S3"]["a_multi_violations"]
                                         or res["S3"]["b_multi_violations"] or res["S3"]["two_cell"]["n_violated"])
        res["S3"]["weak_if_none"] = not res["S3"]["any_violated"]
        # 3.6
        un = {}
        for g in ("A", "B", "C"):
            for (lab, Qs, RR, layer) in unconfined_group(g):
                new = R.get(("c2", int(lab.split("_s")[1]))) if g == "B" else None
                un[lab] = unconfined_analysis(lab, Qs, RR, layer, r51_new=new)
        allr = [x for v in un.values() for x in v if x.get("ratio") is not None]
        res["unconfined"] = {"problems": un, "n_problems": len(un),
                             "n_with_arrays": sum(1 for v in un.values() if v and v[0].get("ratio") is not None),
                             "ratio_largest": max(x["ratio"] for x in allr) if allr else None,
                             "ratio_smallest": min(x["ratio"] for x in allr) if allr else None,
                             "ratio_median": float(np.median([x["ratio"] for x in allr])) if allr else None,
                             "n_ratio_above_1": sum(1 for x in allr if x["ratio"] > 1),
                             "n_error_negative": sum(1 for x in allr if x["error_sumQs"] < 0),
                             "per_group": {g: {"ratio_range": [min(x["ratio"] for x in allr if x["problem"].startswith(g)),
                                                               max(x["ratio"] for x in allr if x["problem"].startswith(g))],
                                               "n_ratio_above_1": sum(1 for x in allr if x["problem"].startswith(g) and x["ratio"] > 1)}
                                           for g in ("A", "B", "C") if any(x["problem"].startswith(g) for x in allr)},
                             "note": "description, not a test"}
        res["timing"] = {"jobs_s": timing, "workers": nw, "workers_info": info}
    csv_rows = [{k: r[k] for k in ("field", "well", "steps", "t_d", "n", "n_e", "error_m", "bound_m", "d_m", "error_pct_U",
                                   "bound_pct_U", "ratio", "best_k", "best_tk_over_tn", "bound_half_m", "bound_half_pct_U",
                                   "half_tk_over_tn", "S1_passed", "broken_a_bound_m", "broken_a_violated")} for r in rows]
    extra = {}
    if not repro:
        extra["step_bound_multi.csv"] = [{k: r.get(k) for k in ("field", "o", "t_d", "n", "error_m", "bound_m", "d_m", "error_pct_U",
                                                                 "bound_pct_U", "ratio", "R_q", "R_q_k", "R_o", "R_o_k", "S2_passed",
                                                                 "broken_a_violated", "broken_b_violated")} for r in res["multi"]["rows"]]
        extra["step_bound_unconfined.csv"] = [x for v in res["unconfined"]["problems"].values() for x in v]
    run.save(res, rows=csv_rows, workers_used=nw, csv_name="step_bound_repro.csv" if repro else "step_bound.csv",
             extra_csv=extra)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
