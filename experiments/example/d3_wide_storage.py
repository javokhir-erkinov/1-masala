"""D3: domain B 10 km of the recomputation stage (e2_domains) with S'_s of both aquitards changed (the example stage, D3).

S'_s = 1e-4, 5e-5, 1.6e-5; settings rule1 and rule05; M as D1. The 4e-4 row and 'none' are read from
results/refresh/e2_domains.json (results.B10_full.rule05, results.runs.B10_rule05(_none)); a number not stored
is computed here. Spin-up: e2_domains.spinup with its folder moved to results/example/d3_spinup, compared with
results/refresh/e2_spinup/B10_n1.npz. Control: 4e-4, rule1 reproduces the recomputation stage at the five points (<= 1e-9 m).
For the redrawn figure threshold_delay (the recomputation stage drew it from rule1): A3 rule05 and its 'none' at 4e-4.
L11 (rule05 vs rule1). L12 on this grid is computed by d2_kernel.py.
Usage: python experiments/example/d3_wide_storage.py [--repro | --repro-full]
"""
import sys
import json
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import dcommon as DC  # noqa: E402
import numpy as np  # noqa: E402

NAME = "d3_wide_storage"
DC.LOGNAME["name"] = NAME
P = DC.D["D3"]
DOM = ("B", 10)
E16 = X.ROOT / "results" / "refresh" / "e2_domains.json"
SPIN_OLD = X.ROOT / "results" / "refresh" / "e2_spinup"
DC.E2.SPIN = X.OUT / "d3_spinup"              # the folder of the recomputation stage is not written


def job(spec):
    DC.LOGNAME["name"] = NAME
    DC.E2.SPIN = X.OUT / "d3_spinup"
    t0 = time.time()
    if spec["kind"] == "spinup":
        key, rep = DC.E2.spinup((tuple(spec["dom"]), 1))
        return dict(spec=spec, report=rep, wall_s=round(time.time() - t0, 1))
    DC.set_ss(spec["ss"])
    r = DC.E2.job(dict(name=spec["name"], dom=tuple(spec["dom"]), n=1, M=spec["M"], steps=spec["steps"]))
    r = {k: v for k, v in r.items() if k not in ("fields", "grid", "profiles", "flux")}
    r["spec"] = spec
    r["wall_s"] = round(time.time() - t0, 1)
    return r


def specs():
    sp, Ms = [], {}
    for ss in P["Ss_prime_values"]:
        for st in ("rule1", "rule05"):
            M, tc = DC.M_rule(ss, st, dom=DOM)
            Ms[f"{ss:g}|{st}"] = {"M": M, "tc_max_d": tc}
            sp.append(dict(kind="run", name=f"{st}_{ss:g}", ss=ss, M=M, steps=st, dom=list(DOM)))
    sp.append(dict(kind="run", name="control_rule1_4e-4", ss=4e-4, M=DC.S2D["rule1"]["M_thick"], steps="rule1",
                   dom=list(DOM)))
    sp.append(dict(kind="run", name="A3_rule05_4e-4", ss=4e-4, M=DC.S2D["rule05"]["M_thick"], steps="rule05",
                   dom=["A", 3]))
    sp.append(dict(kind="run", name="A3_rule05_none", ss=4e-4, M=None, steps="rule05", dom=["A", 3]))
    return sp, Ms


def main(repro=False, full=False):
    run = X.Run(__file__, NAME, extra=[Path(DC.__file__), X.ROOT / "experiments/refresh/e2_domains.py", E16], repro=repro)
    old = json.loads(E16.read_text(encoding="utf-8"))["results"]
    nw, info = X.workers()
    sp, Ms = specs()
    res = {"M_rule": Ms, "source_recomputation_stage": {"file": X.rel(E16), "sha256": X.sha256(E16)}}
    if not repro:
        # spin-ups first (the runs read them)
        spins = X.parallel(job, [dict(kind="spinup", dom=["B", 10]), dict(kind="spinup", dom=["A", 3])], min(2, nw))
        res["spin_up"] = {}
        for s in spins:
            d = s["spec"]["dom"]
            nm = f"{d[0]}{d[1]}_n1.npz"
            a = np.load(DC.E2.SPIN / nm)["H0"]
            b = np.load(SPIN_OLD / nm)["H0"]
            res["spin_up"][f"{d[0]}{d[1]}"] = {"report": s["report"], "max_difference_from_recomputation_stage_m":
                                               float(np.max(np.abs(a - b))), "file": X.rel(DC.E2.SPIN / nm)}
        run.log(f"spin-up: {res['spin_up']}")
    elif not full:
        sp = X.repro_subset(sp)
        run.seeds = [s["name"] for s in sp]          # run metadata: the seed-18099 subset of the runs
    else:
        run.seeds = [s["name"] for s in sp]          # --repro-full: every run again (main run took 29.2 min < 30 min)
    run.log(f"D3: {len(sp)} runs, workers {nw} {info}")
    sp.sort(key=lambda s: -(sum(s["M"]) if s["M"] else 50) * (2 if s["steps"] == "rule05" else 1) *
            (3 if s["dom"][0] == "B" else 1))
    R = {r["spec"]["name"]: r for r in X.parallel(job, sp, nw)}
    runs_old = old["runs"]
    none05, none1 = runs_old["B10_rule05_none"], runs_old["B10_rule1_none"]
    if "control_rule1_4e-4" in R:
        c, o = R["control_rule1_4e-4"], runs_old["B10_rule1"]
        dif = max(float(np.max(np.abs(np.asarray(c["s"][k]) - np.asarray(o["s"][k])))) for k in o["s"])
        res["control_4e-4_rule1"] = {"max_difference_m": dif, "passed": dif <= 1e-9}

    def full_row(a, none):
        pr = DC.pair_lite(a, none)
        row = DC.table_row(a, pr)
        row["evaporation_reduction_m3"] = {"with": a["sources"]["annual"]["evaporation_reduction_m3"],
                                           "without": none["sources"]["annual"]["evaporation_reduction_m3"]}
        row["s365_none_cm"] = {p: pr["s365_cm"][p]["without"] for p in DC.POINTS5}
        return row, pr
    res["rows"] = {"0.0004": {"rule05": full_row(runs_old["B10_rule05"], none05)[0], "source": "the recomputation stage"},
                   "none": {"rule05": {"t_1cm_d": DC.pair_lite(runs_old["B10_rule05"], none05)["times"],
                                       "cumulative": none05["sources"]["cumulative"],
                                       "annual": none05["sources"]["annual"]}, "source": "the recomputation stage"}}
    rows_csv = []
    for ss in P["Ss_prime_values"]:
        key = f"{ss:g}"
        if f"rule05_{key}" not in R:
            continue
        a05 = R[f"rule05_{key}"]
        row05, p05 = full_row(a05, none05)
        row = {"rule05": row05, "early_late_rule05": DC.early_late(a05, none05), "n_steps": a05["n_steps"],
               "balance_max": a05["balance_max"], "picard_all": a05["picard_all"]}
        if f"rule1_{key}" in R:
            a1 = R[f"rule1_{key}"]
            row1, p1 = full_row(a1, none1)
            row["rule1"] = row1
            row["L11"] = DC.l11_values(a1, a05, p1, p05)
        res["rows"][key] = row
        rows_csv.append(dict(Ss=ss, **{f"t1cm_{p}": row05["t_1cm_d"][p] for p in DC.POINTS5},
                             **{f"ratio_{p}": row05["ratio_1cm"][p] for p in DC.POINTS5},
                             diff_mid_pct=100 * row05["model_difference_aq2_t_ge_1d"]["mid"]["max_rel"],
                             diff_mid_t=row05["model_difference_aq2_t_ge_1d"]["mid"]["t_d"],
                             share_aquitards_0_365=100 * row05["cumulative"]["0_365d"]["aquitards"],
                             evap_reduction_m3=row05["evaporation_reduction_m3"]["with"]))
    if "A3_rule05_4e-4" in R and "A3_rule05_none" in R:
        res["A3_rule05_for_threshold_delay"] = DC.pair_lite(R["A3_rule05_4e-4"], R["A3_rule05_none"])["times"]
        res["A0_rule05_for_threshold_delay"] = DC.pair_lite(runs_old["A0_rule05"], runs_old["A0_rule05_none"])["times"]
        res["B10_rule05_for_threshold_delay"] = DC.pair_lite(runs_old["B10_rule05"], none05)["times"]
    res["L11"] = {k: v["L11"] for k, v in res["rows"].items() if isinstance(v, dict) and "L11" in v}
    res["uncertainty_recomputation_stage"] = {k: {"u_ct": v.get("u_ct"), "u_xy": v.get("u_xy"), "value": v.get("value")}
                                     for k, v in old["uncertainty"].items() if k.startswith("B10|") and isinstance(v, dict)}
    res["timing"] = {k: r["wall_s"] for k, r in R.items()}
    bal = {"max_relative": max(r["balance_max"] for r in R.values()), "picard_all": all(r["picard_all"] for r in R.values())}
    run.save(res, rows=rows_csv, workers_used=nw, balance=bal, suffix="_repro_full" if full else None)


if __name__ == "__main__":
    full = "--repro-full" in sys.argv
    main(repro="--repro" in sys.argv or full, full=full)
