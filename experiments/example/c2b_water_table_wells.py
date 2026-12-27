"""C2b: wells in the unconfined aquifer 1, seed 4 (the example stage, section 5 C2b).

Rates 2500, 2200, 1600, 1400 m3/d (chosen in advance from T1 = 245, 110, 72, 57 m2/d); reference (200; 1.01) with
the column of the C2 reference; variants 1 + 1, 1 + 0.5, M = 1, 20 steps. If a cell dries in the reference: STOP
(the rate is not changed). L0 (two well cells lose >= 40 % of the thickness by 365 d), L5 (a) with U^m of aquifer 1
and also with the C2 threshold.
Usage: python experiments/example/c2b_water_table_wells.py [--repro]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import numpy as np  # noqa: E402
import c2_example as C2  # noqa: E402

NAME = "c2b_water_table_wells"
P = X.CFG["C2b"]
MARKS = C2.MARKS
TH = X.CFG["thresholds"]
VARIANTS = {"reference": ("ref", "ref2"), "rule_1_1": ("graded0.01", "0.01"), "rule_1_05": ("graded0.01", "0.005"),
            "M1": ("M1", "ref2"), "mf20": ("ref", "mf20")}


def job(spec):
    t0 = time.time()
    ex = X.Example(spec["seed"])
    fr = C2.column(ex, spec["column"])
    taus = C2.step_seq(spec["steps"])
    wells = [(0, j, i, q) for (j, i), q in zip(ex.wells_ji, P["Q_m3_d"])]
    r = C2.run_nonlinear(ex, fr, taus, wells, MARKS)
    r["spec"] = spec
    r["wall_s"] = round(time.time() - t0, 1)
    return r


def main(repro=False):
    seed = P["seed"]
    run = X.Run(__file__, NAME, extra=[Path(C2.__file__)], repro=repro, seeds=[seed])
    sp = [dict(seed=seed, variant=v, column=c, steps=s) for v, (c, s) in VARIANTS.items()]
    nw, info = X.workers()
    run.log(f"C2b: {len(sp)} runs, workers {nw} {info}")
    R = {r["spec"]["variant"]: r for r in X.parallel(job, sp, nw)}
    ex = X.Example(seed)
    T1m = X.CFG["units"]["T_m_m2_d"][0]
    Um = X.U_m(Q=X.EX["wells"]["Q_m3_d"], T_pumped=T1m)       # 1.658, 1.149, 0.856
    Um_C2 = X.U_m()
    a1 = X.EX["aquifer1"]
    T1w = [float(ex.K1[j, i] * (a1["initial_head_m"] - a1["bottom_z_m"])) for (j, i) in ex.wells_ji]
    Uw1 = [q / (4 * np.pi * t) for q, t in zip(P["Q_m3_d"], T1w)]
    ref = R["reference"]
    # thickness in the well cells at 10, 60, 365 d
    def thick(r):
        out = {}
        for m in (10.0, 60.0, 365.0):
            k = MARKS.index(m)
            out[f"{int(m)}d"] = [float(a1["initial_head_m"] - r["fields"][k, 0, ex.flat(j, i)] - a1["bottom_z_m"])
                                 for (j, i) in ex.wells_ji]
        return out
    th_ref = thick(ref)
    h0 = a1["initial_head_m"] - a1["bottom_z_m"]
    drop40 = sum(1 for v in th_ref["365d"] if (h0 - v) / h0 >= 0.4 - 1e-12)
    dry_ref = ref["dry_cells"]
    res = {"seed": seed, "Q_m3_d": P["Q_m3_d"], "T1_well_cells_m2_d": T1w, "U_m": Um, "U_w1_per_well": Uw1,
           "reference": {"thickness_well_cells_m": th_ref, "dry_cells": dry_ref, "n_steps": ref["n_steps"],
                         "cells": ref["cells"], "evaporation_stopped_km2": dict(zip([str(int(m)) for m in MARKS], ref["stopped_km2"])),
                         "largest_drawdown_m": {str(int(m)): [float(ref["fields"][k, L].max()) for L in range(3)]
                                                for k, m in enumerate(MARKS)},
                         "balance_max": ref["balance_max"], "picard_all": ref["picard_all"]},
           "L0": {"well_cells_drop_ge_40pct_at_365d": drop40,
                  "required": TH["L0"]["C2b_well_cells_thickness_drop_ge_40pct_at_365d_min"],
                  "dry_cells_reference": dry_ref, "dry_cells_max": TH["L0"]["C2b_dry_cells_max"],
                  "passed": bool(drop40 >= TH["L0"]["C2b_well_cells_thickness_drop_ge_40pct_at_365d_min"] and
                                 dry_ref <= TH["L0"]["C2b_dry_cells_max"])},
           "variants": {}}
    if dry_ref > 0:
        res["STOP"] = "a cell dried in the reference: stop and write (rate not changed)"
        run.log("STOP: a cell dried in the reference")
    rows = []
    for v, r in R.items():
        if v == "reference":
            continue
        row = C2.compare(ex, r, ref, MARKS, Um, lambda w: [Uw1[w]] * 3, X.EX["t_min_d"])
        rowc2 = C2.compare(ex, r, ref, MARKS, Um_C2, lambda w: [Uw1[w]] * 3, X.EX["t_min_d"])
        e = {"errors": row["errors"], "largest_pct_Um": row["largest_pct_Um"],
             "largest_pct_Um_C2_units": rowc2["largest_pct_Um"],
             "thickness_well_cells_m": thick(r), "dry_cells": r["dry_cells"],
             "evaporation_stopped_km2": dict(zip([str(int(m)) for m in MARKS], r["stopped_km2"])),
             "n_steps": r["n_steps"], "cells": r["cells"], "balance_max": r["balance_max"]}
        e["L5a"] = {"value_pct_Um": e["largest_pct_Um"], "passed": e["largest_pct_Um"] <= TH["L5"]["a_pct_Um_all_cells"],
                    "value_pct_Um_C2": e["largest_pct_Um_C2_units"],
                    "passed_C2_threshold": e["largest_pct_Um_C2_units"] <= TH["L5"]["a_pct_Um_all_cells"]}
        res["variants"][v] = e
        rows.append(dict(variant=v, n_steps=e["n_steps"], cells=e["cells"],
                         **{f"signed_cm_l{k + 1}": e["errors"][k]["cm"] for k in range(3)},
                         **{f"t_d_l{k + 1}": e["errors"][k]["t_d"] for k in range(3)},
                         pct_Um=e["largest_pct_Um"], pct_Um_C2=e["largest_pct_Um_C2_units"], dry=e["dry_cells"]))
    res["L5"] = {v: res["variants"][v]["L5a"] for v in ("rule_1_1", "rule_1_05")}
    res["controls"] = {v: {"L5a_value_pct_Um": res["variants"][v]["largest_pct_Um"],
                           "fails_L5a": not res["variants"][v]["L5a"]["passed"]} for v in ("M1", "mf20")}
    bal = {"max_relative": max(r["balance_max"] for r in R.values()), "picard_all": all(r["picard_all"] for r in R.values())}
    run.save(res, rows=rows, workers_used=nw, balance=bal)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
