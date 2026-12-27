"""v8 (replaces t16, t17, t18, t21): solver checks.

(a) condensed scheme (aquitard unknowns eliminated) against the full system with every sublayer as a layer:
    r9_timing.work_condensed(M) and r9_timing.work_full(M), t3 setting, M = 8; head difference at the 9 points over
    all steps. No timing (time keys of r9 are dropped).
(b) Picard: every case of t16 (its variants list) and of t21 (its cases list). t21's diagnostic_step() gives per
    iteration the max head change dh_inf, the normalised nonlinear residual and the number of cells that switch
    evaporation mode, and at the stop the relative balance. t16 cases: t16's compute_variant() with the step of
    t16's PicardSolver replaced by t21's diagnostic_step(); t21 cases: t21's build_and_run(). picard_converged:
    dh_inf < tol at the stop.
(c) annual balance in m3 of both models from e1 rule1 (results/refresh/e1_thick.json).
(d) largest relative balance residual of every run of the recomputation stage (all results/refresh/*.json present when this
    script runs; it is run after the other scripts).
Usage: python experiments/refresh/v8_solver.py [--repro]
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402

NAME = "v8_solver"
T16F = C.ROOT / "experiments" / "t16_picard_test.py"
T21F = C.ROOT / "experiments" / "t21_picard_residual.py"
R9F = C.ROOT / "experiments" / "revision" / "r9_timing.py"
TOL = C.GEN["picard"]["tol_m"]
MAXIT = C.GEN["picard"]["maxit"]


def t21_namespace():
    src = T21F.read_text(encoding="utf-8")
    ns = {"__file__": str(T21F), "__name__": "t21_prefix"}
    exec(compile(src.split("\ncases = [")[0], str(T21F), "exec"), ns)
    return ns


def literal_list(path, head):
    src = Path(path).read_text(encoding="utf-8")
    body = src.split("\n" + head + " = [", 1)[1].split("\n]\n", 1)[0]
    return eval("[" + body + "\n]", {"None": None})


T16_VARIANTS = literal_list(T16F, "variants")
T21_CASES = literal_list(T21F, "cases")


def part_a(M):
    import r9_timing as R9
    a = R9.work_condensed(M)
    b = R9.work_full(M)
    oa, ob = np.array(a["obs"]), np.array(b["obs"])
    d = np.abs(oa - ob)
    k = np.unravel_index(int(np.argmax(d)), d.shape)
    drop = ("t_setup_s", "t_solve_s", "obs", "times", "heads_obs_end")
    return {"M": M, "condensed": {x: v for x, v in a.items() if x not in drop},
            "full": {x: v for x, v in b.items() if x not in drop},
            "max_abs_head_difference_m": float(d.max()), "at_step": int(k[0]), "at_point": int(k[1]),
            "times_equal": bool(np.array_equal(np.array(a["times"]), np.array(b["times"]))),
            "limit_m": C.CFG["thresholds"]["P5"]["limit_m"],
            "passed": bool(d.max() <= C.CFG["thresholds"]["P5"]["limit_m"])}


def summarise(steps):
    """steps: list of dicts with records (per iteration), stop_norm, stop_balance."""
    it = [len(s["records"]) for s in steps]
    conv = [bool(s["records"][-1]["dh_inf_m"] < TOL) for s in steps]
    sw = [sum(r["regime_switch_cells"] for r in s["records"]) for s in steps]
    hard = max(range(len(steps)), key=lambda i: (it[i], sw[i]))
    return {"n_steps": len(steps), "iterations_max": max(it), "iterations_mean": float(np.mean(it)),
            "dh_inf_at_stop_max_m": max(s["records"][-1]["dh_inf_m"] for s in steps),
            "normalised_residual_at_stop_max": max(s["stop_norm"] for s in steps),
            "balance_at_stop_max": max(s["stop_balance"] for s in steps),
            "mode_switch_cells_total": int(sum(sw)), "mode_switch_cells_step_max": int(max(sw)),
            "non_converged_steps": int(sum(not c for c in conv)), "picard_converged_all": all(conv),
            "hardest_step": {"index": hard, "t_d": steps[hard].get("t"), "tau_d": steps[hard].get("tau"),
                             "records": steps[hard]["records"], "stop_normalised_residual": steps[hard]["stop_norm"],
                             "stop_balance": steps[hard]["stop_balance"]}}


def job(spec):
    src, args = spec
    ns = t21_namespace()
    if src == "t16":
        Pik = ns["PicardSolver"]
        diag = ns["diagnostic_step"]

        def advance(s, H0, t, tau, maxit=MAXIT, tol=TOL, relax=1.0):
            Hn, records, norm, balrel = diag(s, H0, t, tau, maxit, tol)
            return Hn, {"t": t + tau, "tau": tau, "iter": len(records), "records": records, "stop_norm": norm,
                        "stop_balance": balrel}
        Pik.advance = advance
        y, H, tl, bals, actual = ns["compute_variant"](*args)
        steps = bals
        info = {"source": "t16 compute_variant", "parameters": {k: v for k, v in actual.items()
                                                              if k != "t6_base_parameters_match"}}
    else:
        name, E0, tau_max, fixed = args
        y, zs, Hf, st, initial_d = ns["build_and_run"](name, E0, tau_max, fixed)
        steps = [{"t": None, "tau": s["tau"], **s} for s in st]
        tt = np.cumsum([s["tau"] for s in st])
        for s, t in zip(steps, tt):
            s["t"] = float(t)
        info = {"source": "t21 build_and_run", "ground_level_m": float(zs)}
    return {"case": args[0], "src": src, **info, **summarise(steps)}


def part_c():
    e1 = C.load("e1_thick")
    out = {}
    for m in ("rule1", "rule1_none"):
        out[m] = {"annual_m3": e1["results"]["runs"][m]["sources"]["annual"],
                  "json_key": f"results/refresh/e1_thick.json results.runs.{m}.sources.annual"}
    return out


def part_d():
    rows = []
    for f in sorted(C.OUT.glob("*.json")):
        if f.name.startswith("sha_") or f.stem == NAME or f.stem.endswith("_repro"):
            continue
        d = json.loads(f.read_text(encoding="utf-8"))
        if "results" not in d:
            continue
        r = d["results"]
        if isinstance(r.get("runs"), dict):
            for k, v in r["runs"].items():
                if isinstance(v, dict) and "balance_max" in v:
                    rows.append({"file": f.name, "run": k, "balance_max": v["balance_max"],
                                 "picard_all": v.get("picard_all")})
        if isinstance(r.get("balance_table"), list):
            for v in r["balance_table"]:
                rows.append({"file": f.name, **v})
        b = d.get("balance") or {}
        rows.append({"file": f.name, "run": "(whole script)", "balance_max": b.get("max_relative"),
                     "picard_all": b.get("picard_all")})
    lim = C.CFG["thresholds"]["P6"]["balance"]
    vals = [r for r in rows if r.get("balance_max") is not None]
    worst = max(vals, key=lambda r: r["balance_max"]) if vals else None
    pic = [r for r in rows if r.get("picard_all") is False]
    return {"rows": rows, "max": worst, "limit": lim,
            "P6_balance_passed": bool(worst is not None and worst["balance_max"] <= lim),
            "P6_picard_failures": pic, "P6_picard_passed": not pic}


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[T16F, T21F, R9F, C.ROOT / "experiments/t5_heterogeneous.py"], repro=repro)
    jobs = [("t16", tuple(v)) for v in T16_VARIANTS] + [("t21", tuple(c)) for c in T21_CASES]
    if repro:
        jobs = [j for j in jobs if j[1][0] == "base"]
    nw, info = C.workers()
    C.log(NAME, f"{len(jobs)} Picard cases, workers {nw} {info}")
    out = C.parallel(job, jobs, nw)
    res = {"a_condensed_vs_full": part_a(8),
           "b_picard": {f"{o['src']}|{o['case']}": o for o in out}}
    C.log(NAME, f"(a) {res['a_condensed_vs_full']['max_abs_head_difference_m']:.3e} m")
    if not repro:
        res["c_annual_balance"] = part_c()
        d = part_d()
        a = res["a_condensed_vs_full"]
        own = [{"file": f"{NAME}.json", "run": "(a) condensed M=8", "balance_max": a["condensed"]["balance_max_relative"],
                "picard_all": True},
               {"file": f"{NAME}.json", "run": "(a) full layers M=8", "balance_max": a["full"]["balance_max_relative"],
                "picard_all": True}]
        own += [{"file": f"{NAME}.json", "run": f"(b) {k}", "balance_max": o["balance_at_stop_max"],
                 "picard_all": o["picard_converged_all"],
                 "note": "t21 diagnostic: |balance| / pumped volume of the step"} for k, o in res["b_picard"].items()]
        d["rows"] += own
        vals = [r for r in d["rows"] if r.get("balance_max") is not None]
        d["max"] = max(vals, key=lambda r: r["balance_max"])
        d["P6_balance_passed"] = bool(d["max"]["balance_max"] <= d["limit"])
        d["P6_picard_failures"] = [r for r in d["rows"] if r.get("picard_all") is False]
        d["P6_picard_passed"] = not d["P6_picard_failures"]
        res["d_balance_table"] = d
    res["P5"] = {"value_m": res["a_condensed_vs_full"]["max_abs_head_difference_m"],
                 "passed": res["a_condensed_vs_full"]["passed"]}
    rows = [{"case": k, **{x: v for x, v in o.items() if not isinstance(v, (dict, list))}}
            for k, o in res["b_picard"].items()]
    bal = [res["a_condensed_vs_full"]["condensed"]["balance_max_relative"],
           res["a_condensed_vs_full"]["full"]["balance_max_relative"]]
    run.save(res, rows=rows, balance={"max_relative": max(bal), "note": "part (a); part (b) in b_picard"})


if __name__ == "__main__":
    main("--repro" in sys.argv)
