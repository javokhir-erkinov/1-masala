"""B: problems not computed before (configs/final.json B).

Group 1: four wells in the unconfined aquifer 1 (as C2b), seeds 11-20, rates chosen in advance by the rule of the
config (--rates, before any error is computed; results/final/rates_group1.json, commit '20 rates').
Group 2: four wells in aquifer 2, every setting of C2, seeds 12-20.
Six runs per problem: graded 1 % with (51; 1.04) and (101; 1.02); reference column with (51; 1.04), (101; 1.02),
(200; 1.01), (400; 1.005); one (800; 1.0025) per group (L33). Two-run estimate e = (s' - s'')/(r - 1),
s* = s'' - e, against E = 2 s400 - s200; L29-L33.
c2_example.job (group 2) and c2b_water_table_wells.job (group 1) are called; the rates of group 1 replace
c2b_water_table_wells.P["Q_m3_d"] in memory only; step_seq of c2_example gets the extra spec "s800".
Added after the results of the reference stage.
Usage: python experiments/final/b_blind_fields.py --check | --rates | (main) | --repro
  --check: first computation, repeats C2b rule_1_1 of the reference stage (cache results/numbers/cache/c) through this
           script and measures the memory of one process
"""
import sys
import json
import math
import pickle
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fcommon as F  # noqa: E402
import numpy as np  # noqa: E402
import c2_example as C2  # noqa: E402
import c2b_water_table_wells as C2B  # noqa: E402

X, N = F.X, F.N
NAME = "b_blind_fields"
P = F.FCFG["B"]
MARKS = C2.MARKS
TMIN, TEND = C2.TMIN, C2.TEND
A1 = X.EX["aquifer1"]
LEV = X.CFG["thresholds"]["L5"]["b_level_m"]
_orig_step_seq = C2.step_seq


def step_seq(spec, marks=None, t_end=None, t_min=None):
    marks = MARKS if marks is None else marks
    t_end = TEND if t_end is None else t_end
    t_min = TMIN if t_min is None else t_min
    if spec == "s800":
        return N.seq_steps("s800", t_min, t_end, marks)
    return _orig_step_seq(spec, marks=marks, t_end=t_end, t_min=t_min)


C2.step_seq = step_seq            # c2_example.job and c2b.job look it up in the c2_example module

RUNS = {"g51": ("graded0.01", "0.01"), "g101": ("graded0.01", "0.005"), "r51": ("ref", "0.01"),
        "r101": ("ref", "0.005"), "s200": ("ref", "ref2"), "s400": ("ref", "ref"), "s800": ("ref", "s800")}
RATES_FILE = F.OUT / "rates_group1.json"


def T1w_of(ex):
    return [float(ex.K1[j, i] * (A1["initial_head_m"] - A1["bottom_z_m"])) for (j, i) in ex.wells_ji]


def Q_of(q, T1w):
    return [int(10 * math.floor(qq * t / 10.0 + 0.5)) for qq, t in zip(q, T1w)]


def _job(spec):
    s = dict(seed=spec["seed"], variant=spec["run"], column=RUNS[spec["run"]][0], steps=RUNS[spec["run"]][1])
    if spec["group"] == 1:
        C2B.P = dict(C2B.P, Q_m3_d=list(spec["Q"]))        # in memory only
        r = C2B.job(s)
    else:
        r = C2.job(s)
    keep = ("t", "fields", "s_obs", "aq_cum", "q_cum", "n_steps", "cells", "balance_max", "picard_all", "iter_max",
            "dry_cells", "thickness_wells_m", "stopped_km2", "wall_s")
    return {k: r[k] for k in keep if k in r}


def key_of(spec):
    q = "" if spec["group"] == 2 else "_Q" + "-".join(str(int(v)) for v in spec["Q"])
    return f"g{spec['group']}_s{spec['seed']}_{spec['run']}{q}"


def run_one(arg):
    spec, use_cache = arg
    t0 = time.time()
    r = dict(F.cached("b", key_of(spec), _job, spec, use_cache))
    r["spec"] = spec
    r["peak_mb"] = F.peak_mb()
    r["elapsed_here_s"] = round(time.time() - t0, 1)
    return r


def cost(spec):
    n = len(step_seq(RUNS[spec["run"]][1]))
    return n * (3.0 if RUNS[spec["run"]][0] == "ref" else 1.6)


# ------------------------------------------------------------------ check
def check():
    run = F.Run(__file__, NAME, repro=False)
    nw, info = F.workers_all()
    spec = dict(group=1, seed=4, run="g51", Q=list(X.CFG["C2b"]["Q_m3_d"]))
    t0 = time.time()
    r = run_one((spec, False))
    old = pickle.loads((N.CACHE_DIR / "c" / "C2b_rule_1_1.pkl").read_bytes())
    d = float(np.max(np.abs(r["fields"] - old["fields"])))
    dobs = max(float(np.max(np.abs(np.asarray(r["s_obs"][k]) - np.asarray(old["s_obs"][k])))) for k in old["s_obs"])
    spec2 = dict(group=2, seed=11, run="r51")
    r2 = run_one((spec2, False))
    old2 = pickle.loads((N.CACHE_DIR / "c" / "C2_short_steps_only_51.pkl").read_bytes())
    d2 = float(np.max(np.abs(r2["fields"] - old2["fields"])))
    res = {"check": {"C2b_rule_1_1_seed4": {"max_abs_difference_fields_m": d, "max_abs_difference_obs_m": dobs,
                                            "passed": max(d, dobs) < 1e-12, "wall_s": r["wall_s"], "peak_mb": r["peak_mb"]},
                     "C2_short_steps_only_51_seed11": {"max_abs_difference_fields_m": d2, "passed": d2 < 1e-12,
                                                       "wall_s": r2["wall_s"], "peak_mb": r2["peak_mb"]}},
           "memory_one_process_mb": max(r["peak_mb"], r2["peak_mb"]), "workers_all": [nw, info],
           "wall_s": round(time.time() - t0, 1)}
    run.log(f"check: {res}")
    run.save(res, suffix="_check", workers_used=1)


# ------------------------------------------------------------------ rates of group 1
def select_rates():
    run = F.Run(__file__, "rates_group1", extra=[Path(C2.__file__), Path(C2B.__file__)])
    memo = json.loads((F.OUT / f"{NAME}_check.json").read_text(encoding="utf-8"))["results"]["memory_one_process_mb"]
    nw, info = F.workers_all(mem_per_process_mb=memo)
    seeds = P["group1"]["seeds"]
    R = P["rates_group1"]
    exs = {s: X.Example(s) for s in seeds}
    T1 = {s: T1w_of(exs[s]) for s in seeds}
    q = {s: [20.0] * 4 for s in seeds}
    settled, hist = {}, []
    it = 0
    while len(settled) < len(seeds):
        it += 1
        pend = [s for s in seeds if s not in settled]
        sp = [dict(group=1, seed=s, run="g51", Q=Q_of(q[s], T1[s])) for s in pend]
        run.log(f"iteration {it}: {[(d['seed'], d['Q']) for d in sp]}, workers {nw} {info}")
        recs = F.parallel_unordered(run_one, [(d, True) for d in sp], nw)
        for d, r in zip(sp, recs):
            s = d["seed"]
            th = {w: np.asarray(v) for w, v in r["thickness_wells_m"].items()}
            hmin = [float(th[f"w{w + 1}"].min()) for w in range(4)]
            hlast = [float(th[f"w{w + 1}"][-1]) for w in range(4)]
            below = [w for w in range(4) if hmin[w] < 6.0]
            bad = (r["dry_cells"] > 0) or (not r["picard_all"])
            reason = None
            if below:
                red, reason = below, "thickness below 6 m"
            elif bad:
                red = [w for w in range(4) if hlast[w] < 6.0] or [0, 1, 2, 3]
                reason = "dry cell" if r["dry_cells"] > 0 else "Picard not converged"
            else:
                red = []
            hist.append({"iteration": it, "seed": s, "q_w_m": list(q[s]), "Q_m3_d": d["Q"], "h_min_m": hmin,
                         "h_last_m": hlast, "dry_cells": r["dry_cells"], "picard_all": r["picard_all"],
                         "reduced_wells": [w + 1 for w in red], "reason": reason, "wall_s": r.get("wall_s")})
            if red:
                for w in red:
                    q[s][w] -= 2.0
                    if q[s][w] <= 0:
                        raise RuntimeError(f"seed {s} well {w + 1}: q_w reached 0")
            else:
                settled[s] = {"seed": s, "q_w_m": list(q[s]), "Q_m3_d": d["Q"], "T1w_m2_d": T1[s], "h_min_m": hmin,
                              "h_min_overall_m": min(hmin), "iterations": it, "dry_cells": r["dry_cells"],
                              "picard_all": r["picard_all"], "cache_key": key_of(d)}
        run.log(f"settled: {sorted(settled)}")
    res = {"rule": R, "rates": {str(s): settled[s] for s in seeds}, "history": hist,
           "memory_one_process_mb": memo, "errors_computed": False}
    run.save(res, workers_used=nw)


# ------------------------------------------------------------------ analysis
def rates():
    d = json.loads(RATES_FILE.read_text(encoding="utf-8"))["results"]["rates"]
    return {int(s): v["Q_m3_d"] for s, v in d.items()}


def problems(only=None):
    Qs = rates()
    out = []
    for s in P["group1"]["seeds"]:
        out.append(dict(group=1, seed=s, Q=Qs[s]))
    for s in P["group2"]["seeds"]:
        out.append(dict(group=2, seed=s))
    if only:
        out = [p for p in out if (p["group"], p["seed"]) in only]
    return out


def U_of(group):
    if group == 1:
        return X.U_m(Q=X.EX["wells"]["Q_m3_d"], T_pumped=X.CFG["units"]["T_m_m2_d"][0])
    return X.U_m()


def days(r):
    return [X.reach_day(r["t"], r["s_obs"][f"p{n + 1}_l3"], LEV) for n in range(6)]


def aq_at(r, t):
    return float(np.interp(t, r["t"], r["aq_cum"])), float(np.interp(t, r["t"], r["q_cum"]))


def analyze(p, R):
    g, seed = p["group"], p["seed"]
    ex = X.Example(seed)
    U = U_of(g)
    lab = lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}  # noqa: E731
    run = {k: R[(g, seed, k)] for k in ("g51", "g101", "r51", "r101", "s200", "s400")}
    out = {"group": g, "seed": seed, "U_m": U, "n_steps": {k: v["n_steps"] for k, v in run.items()},
           "cells": {k: v["cells"] for k, v in run.items()},
           "balance_max": max(v["balance_max"] for v in run.values()), "picard_all": all(v["picard_all"] for v in run.values()),
           "dry_cells": {k: v["dry_cells"] for k, v in run.items()}}
    if g == 1:
        out["Q_m3_d"] = p["Q"]
    th = run["s400"]["thickness_wells_m"]
    out["min_thickness_well_cells_m"] = float(min(np.min(v) for v in th.values())) if th else None
    if run["s200"]["dry_cells"] > 0 or run["s400"]["dry_cells"] > 0:
        out["not_computed"] = "a cell dried in the reference runs (not computed)"
        return out
    E = N.extrapolate(run["s200"]["fields"], run["s400"]["fields"])
    t51, t101 = step_seq("0.01"), step_seq("0.005")
    rr = F.ratio_fine_coarse(t51, t101, MARKS)
    out["ratio_ne_fine_over_coarse"] = rr.tolist()
    out["n_e"] = {"51": F.n_e_marks(t51, MARKS), "101": F.n_e_marks(t101, MARKS),
                  "200": F.n_e_marks(step_seq("ref2"), MARKS), "400": F.n_e_marks(step_seq("ref"), MARKS)}
    ka = N.kappa(run["s200"]["fields"], run["s400"]["fields"], out["n_e"]["200"], out["n_e"]["400"], U,
                 list(range(len(MARKS))))
    out["kappa"] = {"largest": ka["largest"], "t_d": MARKS[ka["t_index"]], "aquifer": ka["aquifer"], **lab(ka["cell"])}
    sg = F.extrapolate(run["g51"]["fields"], run["g101"]["fields"], rr)
    sr = F.extrapolate(run["r51"]["fields"], run["r101"]["fields"], rr)
    simple_g = 2 * run["g101"]["fields"] - run["g51"]["fields"]
    simple_r = 2 * run["r101"]["fields"] - run["r51"]["fields"]
    err = {"rule_1_1": run["g51"]["fields"] - E, "rule_1_05": run["g101"]["fields"] - E, "s_star_total": sg - E,
           "s_star_steps_only": sr - E, "simple_total": simple_g - E, "simple_steps_only": simple_r - E,
           "steps_only_51": run["r51"]["fields"] - E, "steps_only_101": run["r101"]["fields"] - E,
           "s200_own": run["s200"]["fields"] - E, "s400_own": run["s400"]["fields"] - E}
    out["errors"] = {k: F.largest(v, MARKS, U, label=lab) for k, v in err.items()}
    out["ratios_reference_column"] = F.ratios(run["r51"]["fields"], run["r101"]["fields"], E, rr, U, MARKS, label=lab)
    out["ratios_graded_column"] = F.ratios(run["g51"]["fields"], run["g101"]["fields"], E, rr, U, MARKS, label=lab)
    d24 = np.abs(run["s200"]["fields"] - run["s400"]["fields"])
    out["max_s200_minus_s400_pct_Um"] = float(max(100 * d24[:, k].max() / U[k] for k in range(3)))
    # 2 cm day in aquifer 3
    D2, D4, Dc, Df = days(run["s200"]), days(run["s400"]), days(run["g51"]), days(run["g101"])
    dl, skipped = [], 0
    for n in range(6):
        tE = (2 * D4[n] - D2[n]) if (D2[n] is not None and D4[n] is not None) else None
        rec = {"point": n + 1, "E_d": tE, "g51_d": Dc[n], "g101_d": Df[n]}
        if Dc[n] is not None and Df[n] is not None:
            rt = F.n_e_time(t101, Df[n]) / F.n_e_time(t51, Df[n])
            rec["r_at_t101"] = rt
            rec["t_star_d"] = Df[n] - (Dc[n] - Df[n]) / (rt - 1.0)
        if tE is None or tE < MARKS[0] - 1e-9 or tE > MARKS[-1]:
            skipped += 1
            rec["counted"] = False
        else:
            rec["counted"] = True
            for k_, nm in (("g51_d", "error_g51_d"), ("g101_d", "error_g101_d"), ("t_star_d", "error_t_star_d")):
                rec[nm] = (rec[k_] - tE) if rec.get(k_) is not None else None
        dl.append(rec)
    out["day_2cm"] = dl
    out["day_2cm_points_not_counted"] = skipped
    cnt = [d for d in dl if d["counted"]]
    for nm in ("error_g51_d", "error_g101_d", "error_t_star_d"):
        vals = [d[nm] for d in cnt if d.get(nm) is not None]
        out[f"day_2cm_largest_{nm}"] = max(vals, key=abs) if vals else None
    out["aquifer3_reaches_2cm_in_year"] = bool(cnt)
    # aquitard water at 365 d
    t = MARKS[-1]
    V2, _ = aq_at(run["s200"], t)
    V4, Qv = aq_at(run["s400"], t)
    VE = 2 * V4 - V2
    Vc, _ = aq_at(run["g51"], t)
    Vf, _ = aq_at(run["g101"], t)
    Vs = Vf - (Vc - Vf) / (rr[-1] - 1.0)
    out["aquitard_water_365d"] = {"E_m3": VE, "pumped_m3": Qv, "share_E_pct": 100 * VE / Qv,
                                  **{f"{nm}_pct_of_E": 100 * (v - VE) / VE for nm, v in (("g51", Vc), ("g101", Vf), ("s_star", Vs))},
                                  **{f"{nm}_pct_of_pumped": 100 * (v - VE) / Qv for nm, v in (("g51", Vc), ("g101", Vf), ("s_star", Vs))}}
    # thresholds of the problem
    th = F.TH
    rc = out["ratios_reference_column"]
    out["L29"] = {"value_pct_Um": out["errors"]["s_star_total"]["largest_pct_U"], "passed": out["errors"]["s_star_total"]["largest_pct_U"] <= th["L29"]["pct_Um"]}
    out["L30"] = {"value_pct_Um": out["errors"]["s_star_steps_only"]["largest_pct_U"], "passed": out["errors"]["s_star_steps_only"]["largest_pct_U"] <= th["L30"]["pct_Um"]}
    a_ok = th["L31"]["a_range"][0] <= rc["new_ratio"] <= th["L31"]["a_range"][1]
    b_ok = rc["new_ratio_min"] is None or (th["L31"]["b_range"][0] <= rc["new_ratio_min"] and rc["new_ratio_max"] <= th["L31"]["b_range"][1])
    out["L31"] = {"a_value": rc["new_ratio"], "a_passed": a_ok, "b_min": rc["new_ratio_min"], "b_max": rc["new_ratio_max"],
                  "b_passed": b_ok, "passed": a_ok and b_ok}
    dts = out["day_2cm_largest_error_t_star_d"]
    out["L32"] = {"a_value_d": dts, "a_passed": dts is None or abs(dts) <= th["L32"]["a_days"],
                  "b_value_pct": out["aquitard_water_365d"]["s_star_pct_of_E"],
                  "b_passed": abs(out["aquitard_water_365d"]["s_star_pct_of_E"]) <= th["L32"]["b_pct"]}
    out["L32"]["passed"] = out["L32"]["a_passed"] and out["L32"]["b_passed"]
    out["rule_alone_enough"] = {"rule_1_1_le_2": out["errors"]["rule_1_1"]["largest_pct_U"] <= 2.0,
                                "rule_1_05_le_1.5": out["errors"]["rule_1_05"]["largest_pct_U"] <= 1.5}
    return out


def row_of(o):
    if "not_computed" in o:
        return dict(group=o["group"], seed=o["seed"], note=o["not_computed"])
    e = o["errors"]
    def f(k):
        a = e[k]["largest_at"]
        return {f"{k}_pct_Um": e[k]["largest_signed_pct_U"], f"{k}_aq": a["aquifer"], f"{k}_t_d": a["t_d"],
                f"{k}_x_m": a["x_m"], f"{k}_y_m": a["y_m"]}
    rc = o["ratios_reference_column"]
    w = o["aquitard_water_365d"]
    row = dict(group=o["group"], seed=o["seed"], Q_m3_d="/".join(str(v) for v in o.get("Q_m3_d", [2500] * 4)),
               min_thickness_m=o["min_thickness_well_cells_m"], kappa=o["kappa"]["largest"])
    for k in ("rule_1_1", "rule_1_05", "s_star_total", "s_star_steps_only", "simple_total"):
        row.update(f(k))
    row.update(old_ratio=rc["old_ratio"], new_ratio=rc["new_ratio"], new_ratio_min=rc["new_ratio_min"],
               new_ratio_max=rc["new_ratio_max"],
               day_err_g51_d=o["day_2cm_largest_error_g51_d"], day_err_g101_d=o["day_2cm_largest_error_g101_d"],
               day_err_t_star_d=o["day_2cm_largest_error_t_star_d"],
               day_note="" if o["aquifer3_reaches_2cm_in_year"] else "aquifer 3 does not reach 2 cm in a year",
               water_err_g51_pct=w["g51_pct_of_E"], water_err_g101_pct=w["g101_pct_of_E"], water_err_s_star_pct=w["s_star_pct_of_E"])
    return row


def main(repro=False):
    only = [(1, P["group1"]["seeds"][0]), (2, P["group2"]["seeds"][0])] if repro else None
    run = F.Run(__file__, NAME, extra=[Path(C2.__file__), Path(C2B.__file__), RATES_FILE], repro=repro)
    memo = json.loads((F.OUT / f"{NAME}_check.json").read_text(encoding="utf-8"))["results"]["memory_one_process_mb"]
    nw, info = F.workers_all(mem_per_process_mb=memo)
    pr = problems(only)
    sp = []
    for p in pr:
        for k in ("g51", "g101", "r51", "r101", "s200", "s400"):
            s = dict(group=p["group"], seed=p["seed"], run=k)
            if p["group"] == 1:
                s["Q"] = p["Q"]
            sp.append(s)
    sp.sort(key=lambda s: -cost(s))
    run.log(f"B: {len(pr)} problems, {len(sp)} runs, workers {nw} {info}")
    t_first = {}

    def done(r):
        s = r["spec"]
        run.log(f"done {key_of(s)}: {r.get('wall_s')} s (here {r['elapsed_here_s']} s), peak {r['peak_mb']} MB")
        k = (s["group"], s["seed"])
        t_first.setdefault(k, []).append(r.get("wall_s") or 0.0)
        if len(t_first[k]) == 6 and "first_problem" not in t_first:
            t_first["first_problem"] = {"problem": list(k), "one_core_s": sum(t_first[k])}
            tot = sum(t_first[k]) * len(pr)
            run.log(f"first problem complete {k}: {sum(t_first[k]):.0f} s on one core; all {len(pr)} problems about "
                    f"{tot / 60:.0f} core-min, {tot / 60 / nw:.0f} min with {nw} workers")
    recs = F.parallel_unordered(run_one, [(s, not repro) for s in sp], nw, on_done=done)
    R = {(r["spec"]["group"], r["spec"]["seed"], r["spec"]["run"]): r for r in recs}
    res = {"problems": {}}
    for p in pr:
        res["problems"][f"g{p['group']}_s{p['seed']}"] = analyze(p, R)
    rows = {1: [], 2: []}
    for o in res["problems"].values():
        rows[o["group"]].append(row_of(o))
    if not repro:
        # s800 per group (L33)
        sp8, pick = [], {}
        for g in (1, 2):
            cand = [o for o in res["problems"].values() if o["group"] == g and "not_computed" not in o]
            o = max(cand, key=lambda o_: o_["max_s200_minus_s400_pct_Um"])
            pick[g] = o["seed"]
            s = dict(group=g, seed=o["seed"], run="s800")
            if g == 1:
                s["Q"] = o["Q_m3_d"]
            sp8.append(s)
        run.log(f"s800: {pick}")
        r8 = F.parallel_unordered(run_one, [(s, True) for s in sp8], min(nw, 2), on_done=done)
        res["L33"] = {}
        for s, r in zip(sp8, r8):
            g = s["group"]
            ex = X.Example(s["seed"])
            U = U_of(g)
            s200, s400 = R[(g, s["seed"], "s200")]["fields"], R[(g, s["seed"], "s400")]["fields"]
            E = N.extrapolate(s200, s400)
            Ep = N.extrapolate(s400, r["fields"])
            lab = lambda ic, e=ex: {"x_m": float(e.g.xc[ic % e.nx]), "y_m": float(e.g.yc[ic // e.nx])}  # noqa: E731
            L = F.largest(Ep - E, MARKS, U, label=lab)
            res["L33"][f"group{g}"] = {"seed": s["seed"], "value_pct_Um": L["largest_pct_U"], "where": L["largest_at"],
                                       "per_aquifer": L["per_aquifer"], "threshold_pct_Um": F.TH["L33"]["pct_Um"],
                                       "passed": L["largest_pct_U"] <= F.TH["L33"]["pct_Um"],
                                       "s800_own_error": F.largest(r["fields"] - E, MARKS, U)["largest_pct_U"],
                                       "n_steps_s800": r["n_steps"]}
        for g in (1, 2):
            ps = [o for o in res["problems"].values() if o["group"] == g]
            ok = [o for o in ps if "not_computed" not in o]
            res[f"summary_group{g}"] = {
                "n_problems": len(ps), "not_computed": [o["seed"] for o in ps if "not_computed" in o],
                "rule_1_1_enough": sum(o["rule_alone_enough"]["rule_1_1_le_2"] for o in ok),
                "rule_1_05_enough": sum(o["rule_alone_enough"]["rule_1_05_le_1.5"] for o in ok),
                "s_star_enough_L29": sum(o["L29"]["passed"] for o in ok),
                "L29_all": all(o["L29"]["passed"] for o in ok) and len(ok) == len(ps),
                "L30_all": all(o["L30"]["passed"] for o in ok), "L31_all": all(o["L31"]["passed"] for o in ok),
                "L32_all": all(o["L32"]["passed"] for o in ok),
                "largest": {k: max(o["errors"][k]["largest_pct_U"] for o in ok) for k in
                            ("rule_1_1", "rule_1_05", "s_star_total", "s_star_steps_only", "simple_total")},
                "new_ratio_range": [min(o["ratios_reference_column"]["new_ratio"] for o in ok),
                                    max(o["ratios_reference_column"]["new_ratio"] for o in ok)]}
        res["timing"] = {"first_problem": t_first.get("first_problem"),
                         "run_wall_s": {key_of(r["spec"]): r.get("wall_s") for r in recs + r8},
                         "peak_mb_largest": max(r["peak_mb"] for r in recs + r8)}
        stop = not all(v["passed"] for v in res["L33"].values())
        run.log(f"L33: {res['L33']}; summaries {res['summary_group1']} {res['summary_group2']}")
        if stop:
            run.log("STOP: L33 not passed (configs/final.json stop_rules)")
    bal = {"max_relative": max(r["balance_max"] for r in recs), "picard_all": all(r["picard_all"] for r in recs)}
    run.save(res, workers_used=nw, balance=bal)
    if not repro:
        X.RF.write_csv(F.OUT / "group1.csv", rows[1])
        X.RF.write_csv(F.OUT / "group2.csv", rows[2])


if __name__ == "__main__":
    if "--check" in sys.argv:
        check()
    elif "--rates" in sys.argv:
        select_rates()
    else:
        main(repro="--repro" in sys.argv)
