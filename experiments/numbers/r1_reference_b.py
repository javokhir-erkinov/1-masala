"""r1 (B): time-refined reference for part B of the example stage (configs/numbers.json r1_reference_b).

B1-B4 with the reference column of the example stage: s200 (200; 1.01), s400 (400; 1.005) (B3 also s800 (800; 1.0025)).
E = 2 s400 - s200; E' = 2 s800 - s400 (B3). Variants against E: 0.5 + 0.5 %, 1 + 0.5 %, 1 + 1 %, 1 + 0.25 %,
column only (against s400), steps only (101; 1.02) and (51; 1.04) with the reference column, M = 10 and M = 1 with
(5; 1.2); B1 and B4 also the column five times finer with (101; 1.02) (L26). kappa in the well cell, U^h errors
(B2, B3), L2 against E, L20 (B3), L21 (recomputed variants against s400 = reference of the example stage reproduce the
JSON of the example stage), L26. The functions job, U, errors of experiments/example/b1_water_table.py are called; its
step_seq and column get two extra specs ("0.000625" = s800, "0.0025" = (201; 1.01); "fine5"), every other spec goes
to the original function.
Added after the results of the example stage.
Usage: python experiments/numbers/r1_reference_b.py [--repro | --repro-subset]
  --repro: all runs again without cache; --repro-subset: B3 and B4 only (if the main run took more than 30 min)
"""
import sys
import json
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ncommon as N  # noqa: E402
import numpy as np  # noqa: E402
import b1_water_table as B1  # noqa: E402

X = N.X
NAME = "r1_reference_b"
B = X.CFG["B"]
MARKS = B1.MARKS
TMIN = B1.TMIN
CASES = list(B["cases"])

_orig_step_seq, _orig_column = B1.step_seq, B1.column


def step_seq(spec):
    if spec == "0.000625":                       # s800 (numeric name: b1.job takes float() of it for n_e)
        return N.seq_steps("s800", TMIN, MARKS[-1], MARKS)
    if spec == "0.0025":                         # (201; 1.01): steps of the 0.25 % rule
        return X.steps(TMIN, MARKS[-1], 201, 1.01, MARKS)
    return _orig_step_seq(spec)


def column(case, spec):
    if spec == "fine5":                          # 0.5 % rule, delta1/5 and growth exp(2.62 sqrt(tol)/5)
        return B1.fracs(case, 0.005, 5.0)
    return _orig_column(case, spec)


B1.step_seq = step_seq                           # b1.job looks these names up in its module at call time
B1.column = column

RUNS = {"s200": ("ref", "ref2"), "s400": ("ref", "ref"), "s800": ("ref", "0.000625"),
        "rule_05_05": ("graded0.005", "0.005"), "rule_1_05": ("graded0.01", "0.005"), "rule_1_1": ("graded0.01", "0.01"),
        "rule_1_025": ("graded0.01", "0.0025"), "column_only": ("graded0.005", "ref"),
        "steps_only_101": ("ref", "0.005"), "steps_only_51": ("ref", "0.01"), "M10": ("M10", "f12"), "M1": ("M1", "f12"),
        "fine5_101": ("fine5", "0.005")}
VS_E = ["rule_05_05", "rule_1_05", "rule_1_1", "rule_1_025", "steps_only_101", "steps_only_51", "M10", "M1"]
L21_MAP = {"rule_05_05": "rule_05_05", "rule_1_1": "rule_1_1", "column_only": "column_only",
           "steps_only_101": "steps_only", "M10": "M10", "M1": "M1"}


def specs(cases):
    out = []
    for case in cases:
        for v, (col, st) in RUNS.items():
            if v == "s800" and case != "B3":
                continue
            if v == "fine5_101" and case not in ("B1", "B4"):
                continue
            out.append(dict(case=case, variant=v, column=col, steps=st))
    return out


def run_one(arg):
    spec, use_cache = arg
    t0 = time.time()
    r = N.cached("b", f"{spec['case']}_{spec['variant']}", B1.job, spec, use_cache)
    r = dict(r)
    r["peak_mb"] = N.peak_mb()
    r["elapsed_here_s"] = round(time.time() - t0, 1)
    return r


def main(repro=False, subset=False):
    cases = ["B3", "B4"] if subset else CASES
    run = N.Run(__file__, NAME, extra=[Path(B1.__file__)], repro=repro, seeds=cases if subset else None)
    nw, info = N.workers(mem_per_process_mb=250)
    sp = specs(cases)
    run.log(f"r1 B: {len(sp)} runs, workers {nw} {info}")
    order = sorted(sp, key=lambda s: -len(step_seq(s["steps"])))
    recs = X.parallel(run_one, [(s, not repro) for s in order], nw)
    run.log(f"largest peak memory of a run: {max(r['peak_mb'] for r in recs)} MB")
    R = {(r["spec"]["case"], r["spec"]["variant"]): r for r in recs}
    g = B1.grid()
    old = json.loads((X.OUT / "b1_water_table.json").read_text(encoding="utf-8"))["results"]["cases"]
    res = {"marks_d": MARKS, "grid": {"nx": g.nx, "ny": g.ny}, "cases": {}}
    rows, l21 = [], []
    taus = {v: step_seq(st) for v, (_, st) in RUNS.items()}
    ne = {v: N.n_e_at(taus[v], MARKS) for v in taus}
    use = list(range(len(MARKS)))
    for case in cases:
        p = B1.params(case)
        U = B1.U(case)
        s200, s400 = R[(case, "s200")]["fields"], R[(case, "s400")]["fields"]
        E = N.extrapolate(s200, s400)
        c = {"U_m": U, "pumped_aquifer": p["layer"] + 1,
             "own_error": {"s200": N.largest(s200 - E, MARKS, U, nx=g.nx), "s400": N.largest(s400 - E, MARKS, U, nx=g.nx)},
             "n_steps": {v: R[(case, v)]["n_steps"] for v in RUNS if (case, v) in R},
             "cells": {v: R[(case, v)]["cells"] for v in RUNS if (case, v) in R},
             "variants": {}}
        for k in ("s200", "s400"):
            c["own_error"][k + "_largest_pct_U"] = max(x["pct_U"] for x in c["own_error"][k])
        # kappa in the well cell (corner, pumped aquifer)
        kap = N.kappa(s200, s400, ne["s200"], ne["s400"], U, use, cells=[(p["layer"], 0)])
        c["kappa_well_cell"] = {"largest": kap["largest"], "t_d": MARKS[kap["t_index"]], "per_time": kap["per_time"]}
        kap_all = N.kappa(s200, s400, ne["s200"], ne["s400"], U, use)
        c["kappa_all_cells"] = {"largest": kap_all["largest"], "t_d": MARKS[kap_all["t_index"]],
                                "aquifer": kap_all["aquifer"], "cell_j_i": [kap_all["cell"] // g.nx, kap_all["cell"] % g.nx]}
        for v in VS_E:
            err = N.largest(R[(case, v)]["fields"] - E, MARKS, U, nx=g.nx)
            c["variants"][v] = {"errors": err, "largest_pct_U": max(x["pct_U"] for x in err),
                                "n_steps": R[(case, v)]["n_steps"], "cells": R[(case, v)]["cells"],
                                "balance_max": R[(case, v)]["balance_max"], "picard_all": R[(case, v)]["picard_all"]}
            if v in old[case]["variants"]:
                c["variants"][v]["example_stage_largest_pct_U"] = old[case]["variants"][v]["largest_pct_U"]
            elif v == "steps_only_101":
                c["variants"][v]["example_stage_largest_pct_U"] = old[case]["variants"]["steps_only"]["largest_pct_U"]
            rows.append(dict(case=case, variant=v, against="E", **{f"signed_pct_U_l{k + 1}": err[k]["signed_pct_U"] for k in range(3)},
                             **{f"t_d_l{k + 1}": err[k]["t_d"] for k in range(3)}, largest_pct_U=c["variants"][v]["largest_pct_U"]))
        err = N.largest(R[(case, "column_only")]["fields"] - s400, MARKS, U, nx=g.nx)
        c["variants"]["column_only"] = {"against": "s400", "errors": err, "largest_pct_U": max(x["pct_U"] for x in err),
                                        "example_stage_largest_pct_U": old[case]["variants"]["column_only"]["largest_pct_U"]}
        rows.append(dict(case=case, variant="column_only", against="s400",
                         **{f"signed_pct_U_l{k + 1}": err[k]["signed_pct_U"] for k in range(3)},
                         **{f"t_d_l{k + 1}": err[k]["t_d"] for k in range(3)}, largest_pct_U=c["variants"]["column_only"]["largest_pct_U"]))
        # L21: recomputed variants against s400 (= reference of the example stage) reproduce the example-stage JSON
        for v, ov in L21_MAP.items():
            e18 = old[case]["variants"][ov]
            e19 = B1.errors(R[(case, v)], R[(case, "s400")], case, g.nx)
            vals = [(max(x["pct_U"] for x in e19), e18["largest_pct_U"])] + \
                   [(e19[k]["signed_pct_U"], e18["errors"][k]["signed_pct_U"]) for k in range(3)]
            rel = max(abs(a - b) / max(abs(b), 1e-300) for a, b in vals)
            l21.append({"case": case, "variant": v, "max_rel": rel})
        if case == "B3":
            d = 100 * float(np.max(np.abs(s200 - s400)))
            rel = abs(d - old["B3"]["reference_difference_cm"]) / old["B3"]["reference_difference_cm"]
            l21.append({"case": case, "variant": "reference_2_difference_cm", "max_rel": rel})
            s800 = R[(case, "s800")]["fields"]
            Ep = N.extrapolate(s400, s800)
            dE = N.largest(Ep - E, MARKS, U, nx=g.nx)
            c["E_prime_minus_E"] = {"errors": dE, "largest_pct_U": max(x["pct_U"] for x in dE)}
            c["own_error"]["s800"] = N.largest(s800 - E, MARKS, U, nx=g.nx)
            c["own_error"]["s800_largest_pct_U"] = max(x["pct_U"] for x in c["own_error"]["s800"])
        if case in ("B1", "B4"):
            d = R[(case, "fine5_101")]["fields"] - R[(case, "steps_only_101")]["fields"]
            dl = N.largest(d, MARKS, U, nx=g.nx)
            i1 = MARKS.index(1.0)
            aq2_1d = 100 * float(np.max(np.abs(d[i1, 1]))) / U[1]
            c["reference_column_check"] = {"difference": dl, "largest_pct_U": max(x["pct_U"] for x in dl),
                                           "reference_column_error_pct_U": 4 / 3 * max(x["pct_U"] for x in dl),
                                           "aq2_1d_difference_pct_U": aq2_1d, "aq2_1d_reference_column_error_pct_U": 4 / 3 * aq2_1d,
                                           "cells_fine5": R[(case, "fine5_101")]["cells"]}
        if case in ("B2", "B3"):
            h_min = R[(case, "s400")]["min_thickness_m"]
            T1w = B["K1"] * (X.EX["aquifer1"]["initial_head_m"] - X.EX["aquifer1"]["bottom_z_m"])
            Uh = p["Q"] / (4 * np.pi * T1w * h_min / 20.0)
            uh = {"Q": p["Q"], "T1w_m2_d": T1w, "h_min_m": h_min, "h_min_t_d": R[(case, "s400")]["min_thickness_t_d"], "U_h_m": Uh}
            for v in ("steps_only_101", "steps_only_51"):
                e = R[(case, v)]["fields"][:, 0, 0] - E[:, 0, 0]
                it = int(np.argmax(np.abs(e)))
                uh[v] = {"pct_Uh": 100 * abs(float(e[it])) / Uh, "signed_pct_Uh": 100 * float(e[it]) / Uh, "t_d": MARKS[it]}
            kh = N.kappa(s200, s400, ne["s200"], ne["s400"], [Uh, Uh, Uh], use, cells=[(0, 0)])
            uh["kappa_h"] = {"largest": kh["largest"], "t_d": MARKS[kh["t_index"]]}
            c["U_h"] = uh
        res["cases"][case] = c
    # thresholds
    th = N.TH
    L2 = {}
    for v, lim in (("rule_05_05", th["L2"]["rule_05_05_pct_U"]), ("rule_1_1", th["L2"]["rule_1_1_pct_U"])):
        per = {cs: res["cases"][cs]["variants"][v]["largest_pct_U"] for cs in cases}
        worst = max(per, key=per.get)
        k = int(np.argmax([x["pct_U"] for x in res["cases"][worst]["variants"][v]["errors"]]))
        e = res["cases"][worst]["variants"][v]["errors"][k]
        L2[v] = {"threshold_pct_U": lim, "per_case_pct_U": per, "value_pct_U": per[worst], "case": worst,
                 "aquifer": k + 1, "t_d": e["t_d"], "cell_j_i": e["cell_j_i"], "passed": per[worst] <= lim,
                 "per_case_passed": {cs: per[cs] <= lim for cs in cases}}
    res["L2"] = L2
    res["L21"] = {"items": l21, "max_rel": max(x["max_rel"] for x in l21), "threshold": th["L21"]["relative"],
                  "passed": max(x["max_rel"] for x in l21) <= th["L21"]["relative"]}
    if "B3" in cases:
        v = res["cases"]["B3"]["E_prime_minus_E"]
        k = int(np.argmax([x["pct_U"] for x in v["errors"]]))
        res["L20_B3"] = {"value_pct_U": v["largest_pct_U"], "threshold_pct_U": th["L20"]["pct_U"],
                         "passed": v["largest_pct_U"] <= th["L20"]["pct_U"], "where": v["errors"][k]}
    res["L26_B"] = {cs: {"value_pct_U": res["cases"][cs]["reference_column_check"]["largest_pct_U"],
                         "threshold_pct_U": th["L26"]["pct_U"],
                         "passed": res["cases"][cs]["reference_column_check"]["largest_pct_U"] <= th["L26"]["pct_U"]}
                    for cs in cases if cs in ("B1", "B4")}
    res["L25_B_not_judged"] = {cs: {v: res["cases"][cs]["U_h"][v]["pct_Uh"] for v in ("steps_only_101", "steps_only_51")}
                               for cs in cases if cs in ("B2", "B3")}
    # step counts: rule of section 1.4 and the variant with growth after an output time (counting only)
    cnt = {}
    for nm, (n0, f) in (("s200", (200, 1.01)), ("s400", (400, 1.005)), ("s800", (800, 1.0025)), ("101_102", (101, 1.02)),
                        ("51_104", (51, 1.04)), ("201_101", (201, 1.01)), ("5_12", (5, 1.2))):
        cnt[nm] = {"section_1_4": len(X.steps(TMIN, MARKS[-1], n0, f, MARKS)),
                   "growth_after_mark": len(N.steps_growth_after_mark(TMIN, MARKS[-1], n0, f, MARKS))}
    res["step_counts"] = cnt
    res["L2_example_stage"] = {v: {cs: old[cs]["variants"][v]["largest_pct_U"] for cs in cases} for v in ("rule_05_05", "rule_1_1")}
    bal = {"max_relative": max(r["balance_max"] for r in recs), "picard_all": all(r["picard_all"] for r in recs)}
    run.log(f"L2: {[(v, L2[v]['value_pct_U'], L2[v]['passed']) for v in L2]}; L21 max rel {res['L21']['max_rel']:.2e}; "
            f"L20 {res.get('L20_B3', {}).get('value_pct_U')}; L26 {res['L26_B']}")
    if subset:      # aggregates over the four cases are not the same quantity on a subset: per-case results only
        res = {k: res[k] for k in ("marks_d", "grid", "cases", "step_counts")}
    run.save(res, rows=rows, workers_used=nw, balance=bal,
             suffix="_repro_subset" if subset else None)
    if not repro:
        st = N.OUT / "step_times.json"
        d = json.loads(st.read_text(encoding="utf-8")) if st.exists() else {}
        d["B"] = {"marks_d": MARKS, "note": "step ends t_k (d) of every sequence used in r1_reference_b (B1-B4)",
                  "sequences": {v: np.cumsum(taus[v]).tolist() for v in taus}}
        st.write_text(json.dumps(X.jsonable(d), indent=1), encoding="utf-8")
    if not res["L21"]["passed"] or ("L20_B3" in res and not res["L20_B3"]["passed"]):
        run.log("STOP: L20 or L21 not passed (configs/numbers.json stop_rules)")


if __name__ == "__main__":
    sub = "--repro-subset" in sys.argv
    main(repro="--repro" in sys.argv or sub, subset=sub)
