"""A: the two-run estimate e = (s' - s'')/(r - 1) and the extrapolation s* = s'' - e on the arrays of the reference stage
(configs/final.json A). Marked 'after the results of the reference stage'.

B1-B4: results/numbers/cache/b; C2 (seed 4), C2_short (seed 11), C2b: results/numbers/cache/c; C1 (20 fields,
four wells): results/example/cache/c1/89ed6cc1ff35 (E = exact-in-time solution of the graded 1 % column; total
error against the exact solution). Read only.
Recomputed: B2 and B3 rule_1_05 (b1_water_table.job; already in the cache of the reference stage, the recomputation is the
control of this script); extra: C2_short and C2b graded 0.5 % with (101; 1.02) (c2_example.job, c2b.job).
L28: max|s' - s''| and max|s'' - E| of results/numbers/r2_two_runs.json reproduced.
Usage: python experiments/final/a_corrected.py [--repro]
"""
import sys
import json
import pickle
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fcommon as F  # noqa: E402
import numpy as np  # noqa: E402
import b1_water_table as B1  # noqa: E402
import c2_example as C2  # noqa: E402
import c2b_water_table_wells as C2B  # noqa: E402
import c1_ten_fields as C1  # noqa: E402

X, N = F.X, F.N
NAME = "a_corrected"
C1CACHE = X.OUT / "cache" / "c1" / "89ed6cc1ff35"
R2 = json.loads((N.OUT / "r2_two_runs.json").read_text(encoding="utf-8"))["results"]
LEV = X.CFG["thresholds"]["L5"]["b_level_m"]


def load(group, key):
    return pickle.loads((N.CACHE_DIR / group / f"{key}.pkl").read_bytes())


# ------------------------------------------------------------------ jobs
def _job(spec):
    if spec["kind"] == "b":
        return B1.job(dict(case=spec["case"], variant="rule_1_05", column="graded0.01", steps="0.005"))
    s = dict(seed=spec["seed"], variant="graded05_101", column="graded0.005", steps="0.005")
    r = C2.job(s) if spec["kind"] == "c2" else C2B.job(s)
    keep = ("t", "fields", "s_obs", "aq_cum", "q_cum", "n_steps", "cells", "balance_max", "picard_all", "wall_s")
    return {k: r[k] for k in keep}


def run_one(arg):
    spec, use_cache = arg
    t0 = time.time()
    r = dict(F.cached("a", spec["key"], _job, spec, use_cache))
    r["spec"] = spec
    r["peak_mb"] = F.peak_mb()
    r["elapsed_here_s"] = round(time.time() - t0, 1)
    return r


# ------------------------------------------------------------------ pieces
def days_of(r):
    return [X.reach_day(r["t"], r["s_obs"][f"p{n + 1}_l3"], LEV) for n in range(6)]


def day_and_water(R, t51, t101, marks):
    """2 cm day (aquifer 3, six points) and aquitard water at 10, 30, 365 d for g51, g101, t*/V* and the
    simple extrapolation, against E (2 t400 - t200, 2 V400 - V200)."""
    D2, D4 = days_of(R["s200"]), days_of(R["s400"])
    Dc, Df = days_of(R["g51"]), days_of(R["g101"])
    out, skipped = [], 0
    for n in range(6):
        tE = (2 * D4[n] - D2[n]) if (D2[n] is not None and D4[n] is not None) else None
        rec = {"point": n + 1, "E_d": tE, "g51_d": Dc[n], "g101_d": Df[n]}
        if Dc[n] is not None and Df[n] is not None:
            rt = F.n_e_time(t101, Df[n]) / F.n_e_time(t51, Df[n])
            rec["r_at_t101"] = rt
            rec["t_star_d"] = Df[n] - (Dc[n] - Df[n]) / (rt - 1.0)
            rec["simple_d"] = 2 * Df[n] - Dc[n]
        rec["counted"] = tE is not None and marks[0] - 1e-9 <= tE <= marks[-1]
        if not rec["counted"]:
            skipped += 1
        else:
            for k_ in ("g51_d", "g101_d", "t_star_d", "simple_d"):
                rec[f"error_{k_}"] = (rec[k_] - tE) if rec.get(k_) is not None else None
        out.append(rec)
    big = {}
    for k_ in ("g51_d", "g101_d", "t_star_d", "simple_d"):
        vals = [d[f"error_{k_}"] for d in out if d["counted"] and d.get(f"error_{k_}") is not None]
        big[k_] = max(vals, key=abs) if vals else None
    rr = F.ratio_fine_coarse(t51, t101, marks)
    wat = {}
    for m in (10.0, 30.0, 365.0):
        k = marks.index(m)
        v = {nm: float(np.interp(m, R[nm]["t"], R[nm]["aq_cum"])) for nm in ("s200", "s400", "g51", "g101")}
        Qv = float(np.interp(m, R["s400"]["t"], R["s400"]["q_cum"]))
        VE = 2 * v["s400"] - v["s200"]
        Vs = v["g101"] - (v["g51"] - v["g101"]) / (rr[k] - 1.0)
        Vsim = 2 * v["g101"] - v["g51"]
        wat[f"{int(m)}d"] = {"E_m3": VE, "pumped_m3": Qv,
                             **{f"{nm}_pct_of_E": 100 * (val - VE) / VE for nm, val in (("g51", v["g51"]), ("g101", v["g101"]), ("s_star", Vs), ("simple", Vsim))},
                             **{f"{nm}_pct_of_pumped": 100 * (val - VE) / Qv for nm, val in (("g51", v["g51"]), ("g101", v["g101"]), ("s_star", Vs), ("simple", Vsim))}}
    return {"day_2cm": out, "day_2cm_points_not_counted": skipped, "day_2cm_largest_error": big, "aquitard_water": wat}


def case_block(fields, t51, t101, marks, U, lab, col05=None, col05_label=None):
    """fields: dict with r51, r101 (reference column), g51, g101 (graded 1 %), E (reference); optional 0.5 % column."""
    E = fields["E"]
    rr = F.ratio_fine_coarse(t51, t101, marks)
    out = {"n_e_51": F.n_e_marks(t51, marks), "n_e_101": F.n_e_marks(t101, marks), "ratio_ne_fine_over_coarse": rr.tolist()}
    out["ratios_reference_column"] = F.ratios(fields["r51"], fields["r101"], E, rr, U, marks, label=lab)
    out["ratios_graded_column"] = F.ratios(fields["g51"], fields["g101"], E, rr, U, marks, label=lab)
    ss_r = F.extrapolate(fields["r51"], fields["r101"], rr)
    ss_g = F.extrapolate(fields["g51"], fields["g101"], rr)
    err = {"s_star_steps_only": ss_r - E, "s_star_total": ss_g - E,
           "simple_steps_only": 2 * fields["r101"] - fields["r51"] - E, "simple_total": 2 * fields["g101"] - fields["g51"] - E,
           "steps_only_51": fields["r51"] - E, "steps_only_101": fields["r101"] - E,
           "rule_1_1": fields["g51"] - E, "rule_1_05": fields["g101"] - E,
           "column_only_1pct": fields["g101"] - fields["r101"]}
    if col05 is not None:
        err["column_only_05pct"] = col05 - fields["r101"]
    out["errors"] = {k: F.largest(v, marks, U, label=lab) for k, v in err.items()}
    if col05_label:
        out["column_only_05pct_source"] = col05_label
    # L4 (b)-like sum: max|column (1 %)| + max|step (101)| per aquifer
    s = [out["errors"]["column_only_1pct"]["per_aquifer"][k]["pct_U"] + out["errors"]["steps_only_101"]["per_aquifer"][k]["pct_U"]
         for k in range(3)]
    out["sum_column1_step101_pct_U"] = {"per_aquifer": s, "largest": max(s), "aquifer": int(np.argmax(s)) + 1}
    return out


def l28_item(name, recomputed, stored):
    rel = abs(recomputed - stored) / max(abs(stored), 1e-300)
    return {"item": name, "recomputed": recomputed, "reference_stage": stored, "rel": rel}


def l28_from(fields51, fields101, E, U, marks, stored_per_aquifer, name):
    out = []
    for k in range(3):
        e = 100 * float(np.max(np.abs(fields51[:, k] - fields101[:, k]))) / U[k]
        er = 100 * float(np.max(np.abs(fields101[:, k] - E[:, k]))) / U[k]
        out.append(l28_item(f"{name} aq{k + 1} max|s'-s''|", e, stored_per_aquifer[k]["e_largest_pct_U"]))
        out.append(l28_item(f"{name} aq{k + 1} max|s''-E|", er, stored_per_aquifer[k]["error_largest_pct_U"]))
    return out


# ------------------------------------------------------------------ main
def main(repro=False):
    run = F.Run(__file__, NAME, extra=[Path(B1.__file__), Path(C2.__file__), Path(C2B.__file__), Path(C1.__file__),
                                       N.OUT / "r2_two_runs.json"], repro=repro)
    memo = 200.0
    nw, info = F.workers_all(mem_per_process_mb=memo)
    sp = [dict(kind="b", case="B2", key="B2_rule_1_05"), dict(kind="b", case="B3", key="B3_rule_1_05"),
          dict(kind="c2", seed=11, key="C2_short_graded05_101"), dict(kind="c2b", seed=4, key="C2b_graded05_101")]
    run.log(f"A: {len(sp)} runs, workers {nw} {info}")
    recs = F.parallel_unordered(run_one, [(s, not repro) for s in sp], min(nw, len(sp)))
    RR = {r["spec"]["key"]: r for r in recs}
    res = {"after_results_of_reference_stage": True, "recomputed_control": {}, "cases": {}}
    l28 = []
    for c in ("B2", "B3"):
        old = load("b", f"{c}_rule_1_05")["fields"]
        d = float(np.max(np.abs(RR[f"{c}_rule_1_05"]["fields"] - old)))
        res["recomputed_control"][f"{c}_rule_1_05"] = {"max_abs_difference_m": d, "passed": d < 1e-12,
                                                       "wall_s": RR[f"{c}_rule_1_05"].get("wall_s")}
    # ---------------- B
    g = B1.grid()
    t51b, t101b = B1.step_seq("0.01"), B1.step_seq("0.005")
    for c in ("B1", "B2", "B3", "B4"):
        U = B1.U(c)
        lab = lambda ic: {"cell_j_i": [ic // g.nx, ic % g.nx]}  # noqa: E731
        f = {"E": N.extrapolate(load("b", f"{c}_s200")["fields"], load("b", f"{c}_s400")["fields"]),
             "r51": load("b", f"{c}_steps_only_51")["fields"], "r101": load("b", f"{c}_steps_only_101")["fields"],
             "g51": load("b", f"{c}_rule_1_1")["fields"], "g101": load("b", f"{c}_rule_1_05")["fields"]}
        o = case_block(f, t51b, t101b, B1.MARKS, U, lab, col05=load("b", f"{c}_rule_05_05")["fields"],
                       col05_label="rule_05_05 (graded 0.5 %, (101; 1.02)) - steps_only_101")
        co = load("b", f"{c}_column_only")["fields"] - load("b", f"{c}_s400")["fields"]
        o["column_only_05pct_s400_steps"] = F.largest(co, B1.MARKS, U, label=lab)
        res["cases"][c] = o
        l28 += l28_from(f["r51"], f["r101"], f["E"], U, B1.MARKS, R2["cases"][c]["per_aquifer"], c)
        run.log(f"{c}: old {o['ratios_reference_column']['old_ratio']:.3f} new {o['ratios_reference_column']['new_ratio']:.4f} "
                f"s* steps {o['errors']['s_star_steps_only']['largest_pct_U']:.4f} total {o['errors']['s_star_total']['largest_pct_U']:.3f}")
    # ---------------- C2, C2_short, C2b
    t51c, t101c = C2.step_seq("0.01"), C2.step_seq("0.005")
    Um = X.U_m()
    Um_b = X.U_m(Q=X.EX["wells"]["Q_m3_d"], T_pumped=X.CFG["units"]["T_m_m2_d"][0])
    for grp, seed, U in (("C2", 4, Um), ("C2_short", 11, Um), ("C2b", 4, Um_b)):
        ex = X.Example(seed)
        lab = lambda ic, e=ex: {"x_m": float(e.g.xc[ic % e.nx]), "y_m": float(e.g.yc[ic // e.nx])}  # noqa: E731
        Rr = {"s200": load("c", f"{grp}_s200"), "s400": load("c", f"{grp}_s400"), "g51": load("c", f"{grp}_rule_1_1"),
              "g101": load("c", f"{grp}_rule_1_05")}
        f = {"E": N.extrapolate(Rr["s200"]["fields"], Rr["s400"]["fields"]),
             "r51": load("c", f"{grp}_steps_only_51")["fields"], "r101": load("c", f"{grp}_steps_only_101")["fields"],
             "g51": Rr["g51"]["fields"], "g101": Rr["g101"]["fields"]}
        if grp == "C2":
            c05, lab05 = load("c", "C2_rule_05_05")["fields"], "rule_05_05 (graded 0.5 %, (101; 1.02)) - steps_only_101"
        else:
            k05 = f"{grp}_graded05_101"
            c05, lab05 = RR[k05]["fields"], f"{k05} (computed here) - steps_only_101"
        o = case_block(f, t51c, t101c, C2.MARKS, U, lab, col05=c05, col05_label=lab05)
        o.update(day_and_water(Rr, t51c, t101c, C2.MARKS))
        res["cases"][grp] = o
        l28 += l28_from(f["r51"], f["r101"], f["E"], U, C2.MARKS, R2["cases"][grp]["per_aquifer"], grp)
        run.log(f"{grp}: old {o['ratios_reference_column']['old_ratio']:.3f} new {o['ratios_reference_column']['new_ratio']:.4f} "
                f"s* steps {o['errors']['s_star_steps_only']['largest_pct_U']:.4f} total {o['errors']['s_star_total']['largest_pct_U']:.3f} "
                f"t* {o['day_2cm_largest_error']['t_star_d']}")
    # ---------------- C1
    UM = X.U_m()
    Q = X.EX["wells"]["Q_m3_d"]
    t51, t101 = C1.step_seq("51_104"), C1.step_seq("101_102")
    rr = F.ratio_fine_coarse(t51, t101, C1.MARKS)
    c1 = {"n_e_51": F.n_e_marks(t51, C1.MARKS), "n_e_101": F.n_e_marks(t101, C1.MARKS), "ratio_ne_fine_over_coarse": rr.tolist(),
          "trial": {}, "blind": {}}
    for seed in range(1, 21):
        blind = seed > 10
        arr = pickle.loads((C1CACHE / f"exact_{seed}_{blind}.pkl").read_bytes())[2]
        per = []
        for w in range(4):
            st = pickle.loads((C1CACHE / f"step_{seed}_{w}.pkl").read_bytes())[1]
            nc = arr["s_graded"].shape[1] // 3
            sh = lambda a: np.asarray(a).reshape(a.shape[0], 3, nc)  # noqa: E731
            Eg = sh(Q * arr["s_graded"][:, :, w])
            Ex = sh(Q * arr["s_exact"][:, :, w])
            s51, s101 = sh(st["51_104"]["s"]), sh(st["101_102"]["s"])
            rat = F.ratios(s51, s101, Eg, rr, UM, C1.MARKS)
            ss = F.extrapolate(s51, s101, rr)
            rec = {"well": w + 1, "ratios": rat,
                   "s_star_steps_only": F.largest(ss - Eg, C1.MARKS, UM)["largest_pct_U"],
                   "simple_steps_only": F.largest(2 * s101 - s51 - Eg, C1.MARKS, UM)["largest_pct_U"],
                   "steps_only_101": F.largest(s101 - Eg, C1.MARKS, UM)["largest_pct_U"],
                   "s_star_total": F.largest(ss - Ex, C1.MARKS, UM)["largest_pct_U"],
                   "rule_1_05_total": F.largest(s101 - Ex, C1.MARKS, UM)["largest_pct_U"],
                   "column_only_graded1pct": F.largest(Eg - Ex, C1.MARKS, UM)["largest_pct_U"]}
            per.append(rec)
            st19 = R2["C1"]["blind" if blind else "trial"][str(seed)][w]["per_aquifer"]
            l28 += l28_from(s51, s101, Eg, UM, C1.MARKS, st19, f"C1 seed {seed} well {w + 1}")
        c1["blind" if blind else "trial"][str(seed)] = per
    for s_ in ("trial", "blind"):
        allr = [r for v in c1[s_].values() for r in v]
        c1[f"summary_{s_}"] = {
            "n": len(allr),
            "old_ratio_range": [min(r["ratios"]["old_ratio"] for r in allr), max(r["ratios"]["old_ratio"] for r in allr)],
            "new_ratio_range": [min(r["ratios"]["new_ratio"] for r in allr), max(r["ratios"]["new_ratio"] for r in allr)],
            "new_ratio_places_range": [min(r["ratios"]["new_ratio_min"] for r in allr if r["ratios"]["new_ratio_min"] is not None),
                                       max(r["ratios"]["new_ratio_max"] for r in allr if r["ratios"]["new_ratio_max"] is not None)],
            "s_star_steps_only_max": max(r["s_star_steps_only"] for r in allr),
            "s_star_total_range": [min(r["s_star_total"] for r in allr), max(r["s_star_total"] for r in allr)],
            "rule_1_05_total_range": [min(r["rule_1_05_total"] for r in allr), max(r["rule_1_05_total"] for r in allr)]}
    res["cases"]["C1"] = c1
    run.log(f"C1: {c1['summary_trial']} {c1['summary_blind']}")
    ctl = [l28_item(f"{k} cache", v["max_abs_difference_m"], 0.0) | {"rel": v["max_abs_difference_m"]}
           for k, v in res["recomputed_control"].items()]
    res["L28"] = {"items_n": len(l28) + len(ctl), "max_rel": max(x["rel"] for x in l28 + ctl),
                  "worst": max(l28 + ctl, key=lambda x: x["rel"]), "threshold": F.TH["L28"]["relative"],
                  "recomputed_runs": ctl}
    res["L28"]["passed"] = res["L28"]["max_rel"] <= F.TH["L28"]["relative"]
    exp = F.FCFG["A"]["expected"]
    res["expected_comparison"] = {}
    for c in ("B1", "B2", "B3", "B4", "C2", "C2_short", "C2b"):
        o = res["cases"][c]
        ours = [o["ratios_reference_column"]["old_ratio"], o["ratios_reference_column"]["new_ratio"],
                o["errors"]["s_star_steps_only"]["largest_pct_U"], o["errors"]["s_star_total"]["largest_pct_U"]]
        res["expected_comparison"][c] = {"ours": ours, "expected": exp[c], "columns": exp["columns"]}
    res["expected_comparison"]["C2_short_t_star"] = {"ours": res["cases"]["C2_short"]["day_2cm_largest_error"]["t_star_d"],
                                                     "expected": exp["C2_short_t_star_error_d"]}
    run.log(f"L28: max rel {res['L28']['max_rel']:.3e} over {res['L28']['items_n']} items, passed {res['L28']['passed']}")
    if not res["L28"]["passed"]:
        run.log("STOP: L28 not passed (configs/final.json stop_rules)")
    run.save(res, workers_used=min(nw, len(sp)))


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
