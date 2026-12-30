"""B: extrapolation in the sublayers as well (configs/bounds30.json B).

s* = (33) from (51; 1.04) and (101; 1.02) with the graded 1 % column M; s** = s* + (4/3)(s_2M - s_M), both (51; 1.04);
the 2M column halves every sublayer of M. Four wells in aquifer 2 together, every setting of group 2 of the extrapolation stage
(c2_example.job through common30.c2_job). Reference E = 2 s400 - s200 on the reference column R plus
(4/3)(s_2R - s_R), both (101; 1.02). Old fields 12-20: analysis after the result only (arrays of the extrapolation stage where they
exist). New fields 31-40: the test (S5). S4 on seed 31 and on the new field with the largest error of s**:
(a) (1/3)(s_4R - 2 s_2R + s_R), (b) |E' - E|, E' = 2 s800 - s400.
Errors in % U^Sigma (Q_sum = 10 000 m3/d), largest over all cells, three aquifers and the output times 10 ... 365 d.
Usage: python experiments/bounds30/b_sublayer_extrapolation.py [--repro]   (repro: seed 31, eight runs, no cache)
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common30 as K  # noqa: E402
import numpy as np  # noqa: E402

X, N, F, B, C2 = K.X, K.N, K.F, K.B, K.C2
NAME = "b_sublayer_extrapolation"
P = K.CFG["B"]
MARKS = C2.MARKS
assert MARKS == [10.0, 20.0, 30.0, 60.0, 100.0, 200.0, 365.0]
U = X.U_m(Q=4 * X.EX["wells"]["Q_m3_d"])          # U^Sigma, Q_sum = 10 000 m3/d
NEW = P["new_fields"]["seeds"]
OLD = P["old_fields"]["seeds"]
RUNS_NEW = list(P["runs_per_new_field"])
RUNS_OLD_NEW = ["g2M51", "r2R101", "r51"]
RUNS_OLD_CACHED = ["g51", "g101", "r101", "s200", "s400"]


def get_runs(seed, use_cache):
    """Specs to compute for one field (old fields: arrays of the extrapolation stage are read where they exist)."""
    if seed in NEW:
        return [dict(seed=seed, run=r) for r in RUNS_NEW]
    out = [dict(seed=seed, run=r) for r in RUNS_OLD_NEW]
    for r in RUNS_OLD_CACHED:
        if K.old_c2_cache(seed, r) is None:
            out.append(dict(seed=seed, run=r))
    return out


def lab_of(ex):
    return lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}


def analyze(seed, R):
    ex = X.Example(seed)
    lab = lab_of(ex)
    f = {k: v["fields"] for k, v in R.items()}
    E = N.extrapolate(f["s200"], f["s400"])
    cR = 4.0 / 3.0 * (f["r2R101"] - f["r101"])
    Ec = E + cR
    t51, t101 = B.step_seq("0.01"), B.step_seq("0.005")
    rr = F.ratio_fine_coarse(t51, t101, MARKS)
    s_star = F.extrapolate(f["g51"], f["g101"], rr)
    corrM = 4.0 / 3.0 * (f["g2M51"] - f["g51"])
    s_ss = s_star + corrM
    col_before = f["g51"] - (f["r51"] + cR)
    col_after = col_before + corrM
    out = {"seed": seed, "test": seed in NEW, "U_sigma_m": U,
           "n_steps": {k: v["n_steps"] for k, v in R.items()}, "cells": {k: v["cells"] for k, v in R.items()},
           "balance_max": max(v["balance_max"] for v in R.values()), "picard_all": all(v["picard_all"] for v in R.values()),
           "dry_cells": {k: v["dry_cells"] for k, v in R.items()}, "ratio_ne_101_over_51": rr.tolist()}
    errs = {"s_prime_rules_1_1": f["g51"] - Ec, "s_star": s_star - Ec, "s_star_star": s_ss - Ec,
            "column_before": col_before, "column_after": col_after,
            "s_star_against_E": s_star - E, "s_star_star_against_E": s_ss - E}
    out["errors"] = {k: F.largest(v, MARKS, U, label=lab) for k, v in errs.items()}
    out["reference_correction_cR"] = F.largest(cR, MARKS, U, label=lab)
    out["sublayer_correction_M"] = F.largest(corrM, MARKS, U, label=lab)
    out["s200_minus_s400"] = F.largest(f["s200"] - f["s400"], MARKS, U, label=lab)
    return out


def s4(seed, R):
    ex = X.Example(seed)
    lab = lab_of(ex)
    f = {k: v["fields"] for k, v in R.items()}
    a = (f["r4R101"] - 2.0 * f["r2R101"] + f["r101"]) / 3.0
    E = N.extrapolate(f["s200"], f["s400"])
    Ep = N.extrapolate(f["s400"], f["s800"])
    la, lb = F.largest(a, MARKS, U, label=lab), F.largest(Ep - E, MARKS, U, label=lab)
    tot = la["largest_pct_U"] + lb["largest_pct_U"]
    return {"seed": seed, "a_change_of_correction": la, "b_E_prime_minus_E": lb, "sum_pct_U": tot,
            "threshold_pct_U": K.TH["S4"]["limit_pct_U_sigma"], "passed": tot <= K.TH["S4"]["limit_pct_U_sigma"],
            "n_steps_s800": R["s800"]["n_steps"], "cells_4R": R["r4R101"]["cells"]}


def row_of(o):
    e = o["errors"]
    row = {"seed": o["seed"], "set": "new (test)" if o["test"] else "old (after the result)"}
    for k in ("s_prime_rules_1_1", "s_star", "s_star_star", "column_before", "column_after"):
        a = e[k]["largest_at"]
        row.update({f"{k}_pct_U": e[k]["largest_signed_pct_U"], f"{k}_aq": a["aquifer"], f"{k}_t_d": a["t_d"],
                    f"{k}_x_m": a["x_m"], f"{k}_y_m": a["y_m"]})
    row["reference_correction_pct_U"] = o["reference_correction_cR"]["largest_signed_pct_U"]
    return row


def main(repro=False):
    seeds = [31] if repro else NEW + OLD
    run = K.Run(__file__, NAME, repro=repro, seeds={"new": [s for s in seeds if s in NEW], "old": [s for s in seeds if s in OLD]})
    use_cache = not repro
    specs = []
    for s in seeds:
        specs += get_runs(s, use_cache)
    if not repro:
        specs += [dict(seed=31, run="r4R101"), dict(seed=31, run="s800")]
    specs.sort(key=lambda s: -K.c2_cost(s))
    nw, info = K.workers(mem_per_process_mb=250)
    run.log(f"B: {len(seeds)} fields, {len(specs)} runs, workers {nw} {info}")
    cnt = [0]

    def done(r):
        cnt[0] += 1
        run.log(f"done {K.c2_key(r['spec'])}: {r.get('wall_s')} s (here {r['elapsed_here_s']} s), peak {r['peak_mb']} MB "
                f"({cnt[0]}/{len(specs)})")
    recs = K.parallel(K.c2_run, [(s, use_cache) for s in specs], nw, on_done=done)
    RR = {(r["spec"]["seed"], r["spec"]["run"]): r for r in recs}
    for s in seeds:
        if s in OLD:
            for r in RUNS_OLD_CACHED:
                if (s, r) not in RR:
                    RR[(s, r)] = K.old_c2_cache(s, r)
    res = {"problems": {}}
    for s in seeds:
        runs = RUNS_NEW if s in NEW else RUNS_OLD_NEW + RUNS_OLD_CACHED
        R = {k: RR[(s, k)] for k in runs}
        res["problems"][f"s{s}"] = analyze(s, R)
    if not repro:
        P_ = res["problems"]
        new = [P_[f"s{s}"] for s in NEW]
        old = [P_[f"s{s}"] for s in OLD]
        worst = max(new, key=lambda o: o["errors"]["s_star_star"]["largest_pct_U"])["seed"]
        s4_seeds = [31] if worst == 31 else [31, worst]
        if worst != 31:
            sp2 = [dict(seed=worst, run="r4R101"), dict(seed=worst, run="s800")]
            sp2.sort(key=lambda s: -K.c2_cost(s))
            run.log(f"S4: worst new field {worst}; runs {sp2}")
            cnt[0] = 0
            r2 = K.parallel(K.c2_run, [(s, True) for s in sp2], min(nw, 2), on_done=done)
            for r in r2:
                RR[(r["spec"]["seed"], r["spec"]["run"])] = r
            recs += r2
        res["S4"] = {"fields": s4_seeds, "worst_new_field": worst,
                     "per_field": {f"s{s}": s4(s, {k: RR[(s, k)] for k in ("r101", "r2R101", "r4R101", "s200", "s400", "s800")})
                                   for s in s4_seeds}}
        res["S4"]["passed"] = all(v["passed"] for v in res["S4"]["per_field"].values())
        res["S4"]["largest_sum_pct_U"] = max(v["sum_pct_U"] for v in res["S4"]["per_field"].values())
        th5 = K.TH["S5"]["limit_pct_U_sigma"]
        res["S5"] = {"threshold_pct_U": th5,
                     "per_field": {f"s{o['seed']}": {"value_pct_U": o["errors"]["s_star_star"]["largest_pct_U"],
                                                     "signed_pct_U": o["errors"]["s_star_star"]["largest_signed_pct_U"],
                                                     "where": o["errors"]["s_star_star"]["largest_at"],
                                                     "passed": o["errors"]["s_star_star"]["largest_pct_U"] <= th5} for o in new}}
        res["S5"]["n_failed"] = sum(1 for v in res["S5"]["per_field"].values() if not v["passed"])
        res["S5"]["passed"] = res["S5"]["n_failed"] == 0
        res["S5"]["largest_pct_U"] = max(v["value_pct_U"] for v in res["S5"]["per_field"].values())

        def rng(lst, k):
            v = [o["errors"][k]["largest_pct_U"] for o in lst]
            return [min(v), max(v)]
        res["summary"] = {grp: {k: rng(lst, k) for k in ("s_prime_rules_1_1", "s_star", "s_star_star", "column_before", "column_after",
                                                           "s_star_against_E", "s_star_star_against_E")}
                          | {"reference_correction": [min(o["reference_correction_cR"]["largest_pct_U"] for o in lst),
                                                      max(o["reference_correction_cR"]["largest_pct_U"] for o in lst)]}
                          for grp, lst in (("new", new), ("old", old))}
        res["timing"] = {"run_wall_s": {K.c2_key(r["spec"]): r.get("wall_s") for r in recs},
                         "peak_mb_largest": max(r["peak_mb"] for r in recs), "workers": nw, "workers_info": info}
        run.log(f"S5 {res['S5']['largest_pct_U']:.4f} ({res['S5']['n_failed']} failed); S4 {res['S4']['largest_sum_pct_U']:.5f}; "
                f"summary {res['summary']}")
    rows = [row_of(o) for o in res["problems"].values()]
    run.save(res, rows=rows, workers_used=nw,
             csv_name="sublayer_extrapolation_repro.csv" if repro else "sublayer_extrapolation.csv")


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
