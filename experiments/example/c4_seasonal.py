"""C4: seasonal regime on the unconfined example, seed 4 (the example stage, section 5 C4).

Pumping 180 d, stopped 185 d; outputs 10, 20, 30, 60, 120 d after every change and at the end of each period.
Reference: column of the C2 reference, (200; 1.01) restarted in every period. Variants: 1 + 1 % rule with the count
restarted; same rule NOT restarted (steps keep growing over 0-365 d); M = 1 with the fine steps; fine column and
20 steps (f = 1.2) in every period. L8 = L5 (a) for the restarted rule; the not restarted rule is a control.
Usage: python experiments/example/c4_seasonal.py [--repro]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import numpy as np  # noqa: E402
import c2_example as C2  # noqa: E402

NAME = "c4_seasonal"
P = X.CFG["C4"]
TH = X.CFG["thresholds"]
T1, T2 = P["pumping_d"], P["stopped_d"]
TEND = T1 + T2
OUTS = [float(x) for x in P["outputs_after_each_change_d"]]
MARKS1 = OUTS + [T1]
MARKS2 = OUTS + [T2]
MARKS = MARKS1 + [T1 + m for m in MARKS2]
TMIN = X.EX["t_min_d"]
VARIANTS = {"reference": ("ref", "ref2", True), "rule_1_1_restarted": ("graded0.01", "0.01", True),
            "rule_1_1_not_restarted": ("graded0.01", "0.01", False), "M1": ("M1", "ref2", True),
            "mf20": ("ref", "mf20", True)}


class Rate:
    """Q during the pumping period (step end <= 180 d), 0 afterwards (multiaquifer takes Q at the step end)."""

    def __init__(self, Q):
        self.Q = Q

    def __call__(self, t):
        return self.Q if t <= T1 * (1 + 1e-9) else 0.0


def step_plan(spec, restarted):
    if restarted:
        a = C2.step_seq(spec, marks=MARKS1, t_end=T1)
        b = C2.step_seq(spec, marks=MARKS2, t_end=T2)
        return np.concatenate([a, b])
    return C2.step_seq(spec, marks=MARKS, t_end=TEND)


def job(spec):
    t0 = time.time()
    ex = X.Example(spec["seed"])
    fr = C2.column(ex, spec["column"])
    taus = step_plan(spec["steps"], spec["restarted"])
    wells = [(1, j, i, Rate(X.EX["wells"]["Q_m3_d"])) for (j, i) in ex.wells_ji]
    r = C2.run_nonlinear(ex, fr, taus, wells, MARKS)
    tt = np.cumsum(taus)
    assert any(abs(tt - T1) < 1e-9 * T1), "180 d is not a step end"
    r["spec"] = spec
    r["n_e"] = X.n_e_check(taus, MARKS)
    r["wall_s"] = round(time.time() - t0, 1)
    return r


def main(repro=False):
    seed = X.CFG["C2"]["seed"]
    run = X.Run(__file__, NAME, extra=[Path(C2.__file__)], repro=repro, seeds=[seed])
    sp = [dict(seed=seed, variant=v, column=c, steps=s, restarted=rs) for v, (c, s, rs) in VARIANTS.items()]
    nw, info = X.workers()
    run.log(f"C4: {len(sp)} runs, workers {nw} {info}")
    R = {r["spec"]["variant"]: r for r in X.parallel(job, sp, nw)}
    ex = X.Example(seed)
    Um = X.U_m()
    Uw_of = lambda w: X.U_w(float(ex.T2[ex.wells_ji[w]]))  # noqa: E731
    ref = R["reference"]
    res = {"seed": seed, "marks_d": MARKS, "U_m": Um, "reference": {
        "n_steps": ref["n_steps"], "cells": ref["cells"], "balance_max": ref["balance_max"],
        "largest_drawdown_m": {f"{m:g}": [float(ref["fields"][k, L].max()) for L in range(3)] for k, m in enumerate(MARKS)}},
        "variants": {}}
    rows = []
    for v, r in R.items():
        if v == "reference":
            continue
        row = C2.compare(ex, r, ref, MARKS, Um, Uw_of, 0.0)
        # errors after each change separately
        e = r["fields"] - ref["fields"]
        parts = {}
        for nm, sel in (("pumping", [k for k, m in enumerate(MARKS) if m <= T1]),
                        ("recovery", [k for k, m in enumerate(MARKS) if m > T1])):
            parts[nm] = [float(100 * np.abs(e[sel, L]).max() / Um[L]) for L in range(3)]
        out = {"errors": row["errors"], "largest_pct_Um": row["largest_pct_Um"], "by_period_pct_Um": parts,
               "n_steps": r["n_steps"], "cells": r["cells"], "balance_max": r["balance_max"],
               "aquitard_water_difference_pct": row["aquitard_water_difference_pct"],
               "L5a_passed": row["largest_pct_Um"] <= TH["L5"]["a_pct_Um_all_cells"]}
        # aquifer-2 error at well 1 against time (figure 'seasonal')
        tv = r["t"][1:]
        out["well1_l2_error_cm"] = {"t": tv, "cm": 100 * (r["s_obs"]["p1_l2"][1:] - np.interp(tv, ref["t"], ref["s_obs"]["p1_l2"]))}
        res["variants"][v] = out
        rows.append(dict(variant=v, n_steps=out["n_steps"], cells=out["cells"],
                         **{f"signed_cm_l{k + 1}": out["errors"][k]["cm"] for k in range(3)},
                         **{f"t_d_l{k + 1}": out["errors"][k]["t_d"] for k in range(3)}, pct_Um=out["largest_pct_Um"]))
    res["L8"] = {"value_pct_Um": res["variants"]["rule_1_1_restarted"]["largest_pct_Um"],
                 "threshold_pct_Um": TH["L5"]["a_pct_Um_all_cells"],
                 "passed": res["variants"]["rule_1_1_restarted"]["L5a_passed"],
                 "where": res["variants"]["rule_1_1_restarted"]["errors"]}
    res["controls"] = {v: {"L5a_value_pct_Um": res["variants"][v]["largest_pct_Um"],
                           "fails_L5a": not res["variants"][v]["L5a_passed"]}
                       for v in ("rule_1_1_not_restarted", "M1", "mf20")}
    bal = {"max_relative": max(r["balance_max"] for r in R.values()), "picard_all": all(r["picard_all"] for r in R.values())}
    run.save(res, rows=rows, workers_used=nw, balance=bal)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
