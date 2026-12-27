"""C1: ten fields, linear variant (the example stage, section 5 C1; configs/example.json C1).

Per seed: exact solution (1.6) with the exact column and with the columns none, uniform M, local 1 %, graded 1 %
(18 unit sources: three aquifers x six points); column errors of every well separately (all cells, three aquifers,
t = 10, 20, 60, 365 d) in % U^m, % U^w and cm; uniform M needed for 1 % U^m; local and graded counts; T1.
Time: GradedSolver (graded 1 %, linear variant) with (51; 1.04), (101; 1.02) and 20 steps (f = 1.2) for every well;
time error = stepped - exact-in-time solution of the same column, total error = stepped - exact; T2, T3.
Usage: python experiments/example/c1_ten_fields.py --set trial|blind [--repro]
"""
import math
import pickle
import hashlib
import inspect
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import exact as E  # noqa: E402
import numpy as np  # noqa: E402
from graded_solver import GradedSolver  # noqa: E402

NAME = "c1_ten_fields"
P = X.CFG["C1"]
MARKS = [float(m) for m in P["output_times_d"]]
TMIN, TEND = X.EX["t_min_d"], X.EX["t_end_d"]
Q = X.EX["wells"]["Q_m3_d"]
TOL = X.CFG["columns"]["tol_local_graded"]
STEPS = {"51_104": ("pair", 0.01), "101_102": ("pair", 0.005), "mf20": ("mf", None)}
UM = X.U_m()


def step_seq(key):
    kind, tol = STEPS[key]
    if kind == "pair":
        return X.pair_steps(tol, TMIN, TEND, MARKS)
    n, f = X.CFG["steps"]["mf_steps_n_f"]
    return X.mf_steps(TEND, n, f, MARKS)


def columns(ex, blind):
    Ms = X.CFG["columns"]["uniform_M_C1_blind" if blind else "uniform_M_C1"]
    loc = [X.local_M(ex.bq[k], ex.Kv[k], ex.Ss[k], TOL, TMIN).ravel() for k in range(2)]
    fr = [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], TOL, TMIN) for k in range(2)]
    cols = {"exact": [E.Column("exact")] * 2, "none": [E.Column("none")] * 2}
    for M in Ms:
        cols[f"M{M}"] = [E.Column("uniform", M=M)] * 2
    cols["local"] = [E.Column("local", M=loc[0]), E.Column("local", M=loc[1])]
    cols["graded"] = [E.Column("graded", frac=fr[0]), E.Column("graded", frac=fr[1])]
    return cols, loc, fr


def eps_of(ex, name, cols):
    """Largest delta^2 S'_s/K' over all cells and both aquitards of the column."""
    e = 0.0
    for k in range(2):
        tc = ex.tc[k].ravel()
        c = cols[name][k]
        if c.kind == "uniform":
            e = max(e, float(np.max(tc)) / c.M ** 2)
        elif c.kind == "local":
            e = max(e, float(np.max(tc / np.asarray(c.M, float) ** 2)))
        elif c.kind == "graded":
            e = max(e, float(np.max(tc)) * float(np.max(c.frac)) ** 2)
    return e


def sources(ex):
    return [k * ex.nc + ex.flat(j, i) for k in range(3) for (j, i) in ex.points_ji]


def well_src(ex, w):
    return 6 + w                     # index in sources(): aquifer 2 block, point w


def extreme(e):
    k = int(np.argmax(np.abs(e)))
    return float(e.ravel()[k]), k


def layer_errors(ex, e, T2w):
    """e: (nt, 3 nc) error [m] of one well. Largest |e| per aquifer with place and time, in % U^m, % U^w, cm."""
    Uw = X.U_w(T2w)
    out = []
    for k in range(3):
        ek = e[:, k * ex.nc:(k + 1) * ex.nc]
        v, idx = extreme(ek)
        it, ic = np.unravel_index(idx, ek.shape)
        out.append({"signed_pct_Um": 100 * v / UM[k], "pct_Um": 100 * abs(v) / UM[k], "pct_Uw": 100 * abs(v) / Uw[k],
                    "cm": 100 * v, "t_d": MARKS[it], "x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])})
    return out


def worst(per_well):
    """Largest over the wells, per aquifer."""
    out = []
    for k in range(3):
        best = max(range(len(per_well)), key=lambda w: per_well[w][k]["pct_Um"])
        out.append({**per_well[best][k], "well": best + 1})
    return out


def T1_check(ex, s_col, s_ex, eps, scale=(0.66, 0.35)):
    """|s_M - s| <= [a eps/t + b (eps/t)^2] sqrt(s_ff s_gg) for all pairs of the 18 sources (unit rates)."""
    src = sources(ex)
    out = {"eps_d": eps, "per_time": []}
    viol, rmax, rr_max = 0, 0.0, 0.0
    for it, t in enumerate(MARKS):
        Sx = s_ex[it][np.ix_(src, range(len(src)))]       # (cell g, source f)
        Sm = s_col[it][np.ix_(src, range(len(src)))]
        d = np.sqrt(np.outer(np.diag(Sx), np.diag(Sx)))
        ratio = np.abs(Sm - Sx) / d                        # e / sqrt(s_ff s_gg)
        coef = scale[0] * eps / t + scale[1] * (eps / t) ** 2 if eps is not None else None
        rec = {"t_d": t, "max_error_over_sqrt": float(ratio.max())}
        if coef is not None:
            rec["bound_coef"] = coef
            rec["max_error_over_bound"] = float(ratio.max() / coef)
            rec["violations"] = int(np.sum(ratio - coef > 1e-7))
            viol += rec["violations"]
            rmax = max(rmax, rec["max_error_over_bound"])
        rr_max = max(rr_max, rec["max_error_over_sqrt"])
        out["per_time"].append(rec)
    out["violations"] = viol if eps is not None else None
    out["max_error_over_bound"] = rmax if eps is not None else None
    out["max_error_over_sqrt"] = rr_max
    out["max_error_over_sqrt_10d"] = out["per_time"][0]["max_error_over_sqrt"]
    return out


def required_M(Ms, E_):
    """Uniform M for 1 % U^m: linear interpolation in ln error and ln M between the last M above 1 % and the next."""
    for a in range(len(Ms) - 1):
        if E_[a] > 1.0 >= E_[a + 1]:
            la, lb = math.log(E_[a]), math.log(E_[a + 1])
            w = (0.0 - la) / (lb - la)
            return math.exp(math.log(Ms[a]) + w * (math.log(Ms[a + 1]) - math.log(Ms[a])))
    return None


# ------------------------------------------------------------------ jobs
def exact_job(args):
    seed, blind = args
    t0 = time.time()
    ex = X.Example(seed)
    xs = E.Exact(ex)
    cols, loc, fr = columns(ex, blind)
    src = sources(ex)
    S = {}
    S2 = None
    for nm, cc in cols.items():
        if nm == "graded":
            S[nm], S2 = xs.solve(MARKS, cc, src, n=X.CFG["exact_linear"]["talbot_nodes"], second=True)
        else:
            S[nm] = xs.solve(MARKS, cc, src, n=X.CFG["exact_linear"]["talbot_nodes"])
    out = {"seed": seed, "blind": blind, "Kprime_ratio": ex.kprime_ratio(), "tc": ex.tc_stats(),
           "well_cell_values_w1": ex.well_cell_values(0)}
    T2w = [float(ex.T2[j, i]) for (j, i) in ex.wells_ji]
    out["T2_well_cells"] = T2w
    # column errors, every well separately
    errs = {}
    for nm in cols:
        if nm == "exact":
            continue
        per_well = [layer_errors(ex, Q * (S[nm][:, :, well_src(ex, w)] - S["exact"][:, :, well_src(ex, w)]), T2w[w])
                    for w in range(4)]
        errs[nm] = {"per_well": per_well, "worst": worst(per_well),
                    "largest_pct_Um": max(x["pct_Um"] for x in worst(per_well))}
    out["column_errors"] = errs
    Ms = [int(k[1:]) for k in cols if k.startswith("M")]
    E_ = [errs[f"M{M}"]["largest_pct_Um"] for M in Ms]
    out["required_uniform_M"] = {"M": Ms, "largest_pct_Um": E_, "M_for_1pct": required_M(Ms, E_)}
    out["local"] = {f"aquitard{k + 1}": {"mean_inner": float(loc[k].reshape(ex.ny, ex.nx)[ex.inner].mean()),
                                        "max_inner": int(loc[k].reshape(ex.ny, ex.nx)[ex.inner].max()),
                                        "mean_grid": float(loc[k].mean()), "max_grid": int(loc[k].max())} for k in range(2)}
    out["graded_cells"] = [len(f) for f in fr]
    out["graded_fractions"] = [f.tolist() for f in fr]
    out["rule_tcmax_M"] = [X.rule_M_tcmax(ex.tc[k], TOL, TMIN) for k in range(2)]
    # T1
    T1 = {}
    for nm in cols:
        if nm == "exact":
            continue
        eps = None if nm == "none" else eps_of(ex, nm, cols)
        T1[nm] = T1_check(ex, S[nm], S["exact"], eps)
    out["T1"] = T1
    if seed == X.EX["seeds"]["main"]:
        out["deliberate_T1_tenfold_small"] = {nm: T1_check(ex, S[nm], S["exact"], eps_of(ex, nm, cols),
                                                           scale=(0.066, 0.035))["violations"] for nm in ("graded", "local")}
        # Talbot check: 20 nodes, exact and graded, t = 10 and 365 d, all 18 sources, all cells (Q = 2500)
        chk = {}
        for nm in ("exact", "graded"):
            s20 = xs.solve([10.0, 365.0], cols[nm], src, n=X.CFG["exact_linear"]["check_nodes"])
            s16 = S[nm][[0, 3]]
            chk[nm] = float(Q * np.max(np.abs(s20 - s16)))
        out["talbot_check_m"] = chk
        out["talbot_check_passed"] = max(chk.values()) <= X.CFG["exact_linear"]["check_tolerance_m"]
        out["deliberate_wrong_Y_pct_Um"] = errs["none"]["largest_pct_Um"]
    # arrays needed by the time part (unit rates): exact and graded at all cells for the four well sources,
    # graded at the four well cells for all four well sources, d2s/dt2 of graded at the well cells
    wsrc = [well_src(ex, w) for w in range(4)]
    wcell = [src[i] for i in wsrc]
    arrays = {"s_exact": S["exact"][:, :, wsrc], "s_graded": S["graded"][:, :, wsrc],
              "s2_graded_wells": np.array([[S2[it, wcell[w], wsrc[w]] for w in range(4)] for it in range(len(MARKS))]),
              "wcell": wcell}
    out["wall_s"] = round(time.time() - t0, 1)
    return ("exact", seed), out, arrays


def step_job(args):
    seed, w = args
    t0 = time.time()
    ex = X.Example(seed)
    fr = [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], TOL, TMIN) for k in range(2)]
    j, i = ex.wells_ji[w]
    out = {}
    for key in STEPS:
        taus = step_seq(key)
        y = GradedSolver(ex.model([1, 1], linear=True, wells=[(1, j, i, Q)]), fr)
        H0 = ex.H0()
        r = X.RF.march(y, H0, taus, field_times=MARKS)
        s = np.array([np.concatenate([H0[k] - r["fields"][m][k] for k in range(3)]) for m in MARKS])
        depth = X.EX["aquifer1"]["ground_z_m"] - np.array([r["fields"][m][0] for m in MARKS])
        out[key] = {"s": s, "n_steps": len(taus), "taus": taus, "balance_max": r["balance_max"],
                    "picard_all": r["picard_all"], "iter_max": r["iter_max"],
                    "depth_range_m": [float(depth.min()), float(depth.max())],
                    "n_e": X.n_e_check(taus, MARKS, tol=STEPS[key][1])}
    out["wall_s"] = round(time.time() - t0, 1)
    return ("step", seed, w), out, None


def _cache_dir():
    """Cache key: source of the functions the jobs run, the module constants they use and the common files
    (configs/example.json included). Post-processing (time_part, summary, main) is not part of the key."""
    h = hashlib.sha256()
    for f in (step_seq, columns, eps_of, sources, well_src, extreme, layer_errors, worst, T1_check, required_M,
              exact_job, step_job):
        h.update(inspect.getsource(f).encode())
    h.update(repr((MARKS, TMIN, TEND, Q, TOL, STEPS, UM)).encode())
    for f in X.COMMON_FILES:
        h.update(X.sha256(f).encode())
    return X.OUT / "cache" / "c1" / h.hexdigest()[:12]


def _dispatch(job):
    """Run one job; finished jobs of a main run are cached (results/example/cache/c1), the repro run never uses
    the cache."""
    key, use_cache = job
    fn = step_job if key[0] == "step" else exact_job
    args = key[1:] if key[0] == "step" else (key[1], key[2])
    if not use_cache:
        return fn(args)
    CACHE = _cache_dir()
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / ("_".join(str(x) for x in key) + ".pkl")
    if f.exists():
        return pickle.loads(f.read_bytes())
    r = fn(args)
    f.write_bytes(pickle.dumps(r))
    return r


# ------------------------------------------------------------------ time part
def rho_tau(taus, t):
    """sup_lambda [prod(1 + lambda tau_j)^-1 - exp(-lambda t)]/(1 - exp(-lambda t)) for the steps up to t."""
    T = np.cumsum(taus)
    tj = np.asarray(taus)[: int(np.searchsorted(T, t * (1 + 1e-12), side="right"))]

    def f(x):
        lam = np.atleast_1d(x) / t
        a = np.exp(-np.log1p(np.multiply.outer(lam, tj)).sum(-1))
        b = np.exp(-lam * t)
        return (a - b) / (-np.expm1(-lam * t))
    xs = np.logspace(-6, 6, 2001)
    v = f(xs)
    k = int(np.argmax(v))
    lo, hi = math.log(xs[max(k - 1, 0)]), math.log(xs[min(k + 1, len(xs) - 1)])
    g = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if f(math.exp(a))[0] > f(math.exp(b))[0]:
            hi = b
        else:
            lo = a
    xm = math.exp(0.5 * (lo + hi))
    return float(max(v[k], f(xm)[0])), float(xm)


def time_part(ex_out, arrays, steps_out, seed):
    """Time and total errors, L4 (b) sums, T2 and T3 for one seed."""
    ex = X.Example(seed)
    T2w = ex_out["T2_well_cells"]
    res = {}
    wcell = arrays["wcell"]
    for key in STEPS:
        per_well_t, per_well_tot = [], []
        T2v, T3 = [], []
        taus = steps_out[0][key]["taus"]
        for w in range(4):
            s = steps_out[w][key]["s"]
            et = s - Q * arrays["s_graded"][:, :, w]
            eo = s - Q * arrays["s_exact"][:, :, w]
            per_well_t.append(layer_errors(ex, et, T2w[w]))
            per_well_tot.append(layer_errors(ex, eo, T2w[w]))
        rec = {"time_error": {"per_well": per_well_t, "worst": worst(per_well_t)},
               "total_error": {"per_well": per_well_tot, "worst": worst(per_well_tot)}}
        # L4 (b): max|column error| + max|time error| per aquifer (over the wells), % U^m
        col = ex_out["column_errors"]["graded"]["worst"]
        rec["L4b_sum_pct_Um"] = [col[k]["pct_Um"] + rec["time_error"]["worst"][k]["pct_Um"] for k in range(3)]
        rec["L4b_largest_pct_Um"] = max(rec["L4b_sum_pct_Um"])
        rec["total_largest_pct_Um"] = max(x["pct_Um"] for x in rec["total_error"]["worst"])
        rec["time_largest_pct_Um"] = max(x["pct_Um"] for x in rec["time_error"]["worst"])
        rec["n_steps"] = steps_out[0][key]["n_steps"]
        rec["n_e"] = steps_out[0][key]["n_e"]
        # T2: time error <= rho_tau sqrt(s_ff s_gg), pairs of the four wells, unit rates
        t2 = {"per_time": [], "violations": 0, "max_error_over_bound": 0.0}
        t2_small = 0
        for it, t in enumerate(MARKS):
            rho, xm = rho_tau(taus, t)
            G = np.array([[arrays["s_graded"][it, wcell[g], f] for f in range(4)] for g in range(4)])   # (g, f)
            St = np.array([[steps_out[f][key]["s"][it, wcell[g]] / Q for f in range(4)] for g in range(4)])
            d = np.sqrt(np.outer(np.diag(G), np.diag(G)))
            ratio = np.abs(St - G) / d
            v = int(np.sum(ratio - rho > 1e-7))
            t2_small += int(np.sum(ratio - rho / 10 > 1e-7))
            t2["per_time"].append({"t_d": t, "rho_tau": rho, "lambda_t_at_sup": xm, "max_error_over_bound": float(ratio.max() / rho),
                                   "violations": v})
            t2["violations"] += v
            t2["max_error_over_bound"] = max(t2["max_error_over_bound"], float(ratio.max() / rho))
        rec["T2"] = t2
        if seed == X.EX["seeds"]["main"] and key == "51_104":
            rec["deliberate_T2_rho_tenfold_small_violations"] = t2_small
        # T3: leading term 1/2 sum tau_j^2 d2s/dt2 in the well cells at 10 and 20 d
        T = np.cumsum(taus)
        t3 = []
        kap = 0.0
        for it, t in enumerate(MARKS[:2]):
            st2 = float(np.sum(np.asarray(taus)[T <= t * (1 + 1e-12)] ** 2))
            for w in range(4):
                lead = 0.5 * st2 * Q * arrays["s2_graded_wells"][it, w]
                e = steps_out[w][key]["s"][it, wcell[w]] - Q * arrays["s_graded"][it, wcell[w], w]
                t3.append({"t_d": t, "well": w + 1, "error_m": float(e), "leading_m": float(lead),
                           "ratio": float(e / lead) if lead != 0 else None})
                kap = max(kap, t ** 2 * abs(Q * arrays["s2_graded_wells"][it, w]) / UM[1])
        rec["T3"] = {"items": t3, "ratio_range": [min(x["ratio"] for x in t3), max(x["ratio"] for x in t3)],
                     "kappa": kap}
        rec["depth_range_m"] = [min(steps_out[w][key]["depth_range_m"][0] for w in range(4)),
                                max(steps_out[w][key]["depth_range_m"][1] for w in range(4))]
        rec["balance_max"] = max(steps_out[w][key]["balance_max"] for w in range(4))
        rec["picard_all"] = all(steps_out[w][key]["picard_all"] for w in range(4))
        res[key] = rec
    return res


def main(which, repro=False):
    blind = which == "blind"
    seeds = X.EX["seeds"]["blind" if blind else "trial"]
    name = f"{NAME}_{which}"
    run = X.Run(__file__, name, repro=repro, seeds=seeds)
    all_seeds = list(seeds)
    if repro:
        seeds = X.repro_subset(seeds)
        run.seeds = seeds
        run.log(f"repro subset of seeds (seed 18099): {seeds}")
    nw, info = X.workers()
    jobs = [(("exact", s, blind), not repro) for s in seeds] + [(("step", s, w), not repro) for s in seeds for w in range(4)]
    run.log(f"C1 {which}: {len(seeds)} seeds, {len(jobs)} jobs, workers {nw} {info}")
    t0 = time.time()
    first = _dispatch(jobs[0])
    run.log(f"first job (exact, seed {seeds[0]}) {first[1]['wall_s']} s; estimate {first[1]['wall_s'] * len(seeds) / nw:.0f} s "
            f"for the exact part")
    recs = [first] + X.parallel(_dispatch, jobs[1:], nw)
    run.log(f"all jobs done in {time.time() - t0:.0f} s")
    ex_out = {r[0][1]: (r[1], r[2]) for r in recs if r[0][0] == "exact"}
    st_out = {}
    for r in recs:
        if r[0][0] == "step":
            st_out.setdefault(r[0][1], {})[r[0][2]] = r[1]
    fields = {}
    rows = []
    for s in seeds:
        o, arr = ex_out[s]
        tp = time_part(o, arr, st_out[s], s)
        o = dict(o)
        o["time"] = tp
        fields[str(s)] = o
        rows.append(dict(seed=s, Kprime_ratio=max(o["Kprime_ratio"]), required_M=o["required_uniform_M"]["M_for_1pct"],
                         graded_err_pct_Um=o["column_errors"]["graded"]["largest_pct_Um"],
                         local_err_pct_Um=o["column_errors"]["local"]["largest_pct_Um"],
                         time_51_aq2_signed=tp["51_104"]["time_error"]["worst"][1]["signed_pct_Um"],
                         time_101_aq2_signed=tp["101_102"]["time_error"]["worst"][1]["signed_pct_Um"],
                         total_51_pct=tp["51_104"]["total_largest_pct_Um"], total_101_pct=tp["101_102"]["total_largest_pct_Um"],
                         L4b_51=tp["51_104"]["L4b_largest_pct_Um"], L4b_101=tp["101_102"]["L4b_largest_pct_Um"]))
    res = {"set": which, "fields": fields, "U_m": UM}     # seeds: run metadata (repro: the seed-18099 subset)
    if not repro:
        res["summary"] = summary(fields, blind)
    bal = {"max_relative": max(st_out[s][w][k]["balance_max"] for s in seeds for w in range(4) for k in STEPS),
           "picard_all": all(st_out[s][w][k]["picard_all"] for s in seeds for w in range(4) for k in STEPS)}
    run.save(res, rows=rows, workers_used=nw, balance=bal)


def rng(vals):
    v = [x for x in vals if x is not None]
    return [min(v), max(v)] if v else None


def summary(fields, blind):
    th = X.CFG["thresholds"]
    F = list(fields.values())
    out = {"Kprime_ratio_min": min(max(o["Kprime_ratio"]) for o in F)}
    out["L0_C"] = {"min_ratio_over_seeds": min(min(o["Kprime_ratio"]) for o in F),
                   "passed": all(min(o["Kprime_ratio"]) >= th["L0"]["C_Kprime_ratio_min_each_seed"] for o in F)}
    cols = list(F[0]["column_errors"])
    out["column_error_ranges_pct_Um"] = {nm: [rng([o["column_errors"][nm]["worst"][k]["pct_Um"] for o in F]) for k in range(3)]
                                         for nm in cols}
    # % U^w: largest over all wells and aquifers (U^w depends on the well; the well with the largest % U^m is not always
    # the one with the largest % U^w). Corrected after the trial set, before the blind set (report: check_example.md)
    out["column_error_ranges_pct_Uw_largest"] = {nm: rng([max(x["pct_Uw"] for pw in o["column_errors"][nm]["per_well"] for x in pw)
                                                         for o in F]) for nm in cols}
    out["required_M"] = [o["required_uniform_M"]["M_for_1pct"] for o in F]
    out["local"] = {a: {"mean_inner": rng([o["local"][a]["mean_inner"] for o in F]),
                        "mean_grid": rng([o["local"][a]["mean_grid"] for o in F]),
                        "max_grid": rng([o["local"][a]["max_grid"] for o in F])} for a in ("aquitard1", "aquitard2")}
    out["graded_cells"] = [o["graded_cells"] for o in F]
    out["rule_tcmax_M"] = [o["rule_tcmax_M"] for o in F]
    for key in STEPS:
        out[f"time_{key}"] = {
            "time_error_aq2_signed_pct_Um": [o["time"][key]["time_error"]["worst"][1]["signed_pct_Um"] for o in F],
            "time_error_largest_pct_Um": [o["time"][key]["time_largest_pct_Um"] for o in F],
            "time_error_largest_pct_Uw": [max(x["pct_Uw"] for pw in o["time"][key]["time_error"]["per_well"] for x in pw)
                                          for o in F],
            "total_error_largest_pct_Uw": [max(x["pct_Uw"] for pw in o["time"][key]["total_error"]["per_well"] for x in pw)
                                           for o in F],
            "total_error_largest_pct_Um": [o["time"][key]["total_largest_pct_Um"] for o in F],
            "total_error_aq2_signed_pct_Um": [o["time"][key]["total_error"]["worst"][1]["signed_pct_Um"] for o in F],
            "L4b_largest_pct_Um": [o["time"][key]["L4b_largest_pct_Um"] for o in F],
            "T2_violations": sum(o["time"][key]["T2"]["violations"] for o in F),
            "T2_max_error_over_bound": max(o["time"][key]["T2"]["max_error_over_bound"] for o in F),
            "T3_ratio_range": rng([x for o in F for x in o["time"][key]["T3"]["ratio_range"]]),
            "kappa_range": rng([o["time"][key]["T3"]["kappa"] for o in F]),
            "n_e_all_passed": all(r.get("passed") in (True, None) for o in F for r in o["time"][key]["n_e"]),
            "linear_depth_range_m": rng([x for o in F for x in o["time"][key]["depth_range_m"]])}
    out["graded_column_error_signs_aq2"] = [o["column_errors"]["graded"]["worst"][1]["signed_pct_Um"] for o in F]
    out["T1"] = {nm: {"violations": sum(o["T1"][nm]["violations"] or 0 for o in F) if nm != "none" else None,
                      "max_error_over_bound": rng([o["T1"][nm]["max_error_over_bound"] for o in F]),
                      "max_error_over_sqrt_10d_pct": rng([100 * o["T1"][nm]["max_error_over_sqrt_10d"] for o in F]),
                      "eps_d": rng([o["T1"][nm]["eps_d"] for o in F])} for nm in cols}
    out["L1"] = {"T1_violations": sum(o["T1"][nm]["violations"] or 0 for o in F for nm in cols if nm != "none"),
                 "T2_violations": sum(o["time"][k]["T2"]["violations"] for o in F for k in STEPS)}
    out["L1"]["passed"] = out["L1"]["T1_violations"] == 0 and out["L1"]["T2_violations"] == 0
    # L3, L4, L10 (judged on the blind set; computed for both sets, the trial values are only reported)
    def lim_rec(vals_by_seed, lim):
        s, v = max(vals_by_seed.items(), key=lambda kv: kv[1])
        return {"value_pct_Um": v, "seed": int(s), "threshold_pct_Um": lim, "passed": v <= lim}
    L3 = {}
    for nm in ("local", "graded"):
        vals = {s: o["column_errors"][nm]["largest_pct_Um"] for s, o in fields.items()}
        r = lim_rec(vals, th["L3"]["pct_Um"])
        o = fields[str(r["seed"])]["column_errors"][nm]["worst"]
        k = int(np.argmax([x["pct_Um"] for x in o]))
        r.update(aquifer=k + 1, well=o[k]["well"], t_d=o[k]["t_d"], x_m=o[k]["x_m"], y_m=o[k]["y_m"])
        L3[nm] = r
    out["L3"] = L3
    L4 = {}
    for key, rule in (("51_104", "1+1"), ("101_102", "1+0.5")):
        a = lim_rec({s: o["time"][key]["total_largest_pct_Um"] for s, o in fields.items()}, th["L4"]["pct_Um"])
        b = lim_rec({s: o["time"][key]["L4b_largest_pct_Um"] for s, o in fields.items()}, th["L4"]["pct_Um"])
        L4[rule] = {"a": a, "b": b}
    out["L4"] = L4
    out["L10"] = {"a_51_104": lim_rec({s: o["time"]["51_104"]["time_largest_pct_Um"] for s, o in fields.items()},
                                      th["L10"]["pct_Um"]),
                  "b_101_102": lim_rec({s: o["time"]["101_102"]["time_largest_pct_Um"] for s, o in fields.items()},
                                       th["L10"]["pct_Um"]),
                  "a_seeds_above_1pct": [int(s) for s, o in fields.items() if o["time"]["51_104"]["time_largest_pct_Um"] > 1.0]}
    out["judged_on"] = "blind" if blind else "trial (L3, L4, L10 are judged on the blind set; these values are only reported)"
    return out


if __name__ == "__main__":
    which = sys.argv[sys.argv.index("--set") + 1] if "--set" in sys.argv else "trial"
    main(which, repro="--repro" in sys.argv)
