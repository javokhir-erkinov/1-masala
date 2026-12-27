"""3.2: third run on ten new problems - TEST (configs/closing.json A_third_blind).

Fields 21-30, four wells in the unconfined aquifer 1, every setting and U^m of group 1 of the extrapolation stage; rates chosen
without looking at any error (closing_queue.py, results/closing/rates_group3.json, commit '21 rates').
Six runs per problem (g51, g101: graded 1 %; r51, r101, s200, s400: reference column) and one s800 (L49).
s*_1 = from (51; 1.04) and (101; 1.02), s*_2 = from (101; 1.02) and (200; 1.01). L45-L49.
Arrays: results/closing/cache/b3 (repro: cache/repro_b3, field 21).
Usage: python experiments/closing/a_third_blind.py [--repro]
"""
import sys
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccommon as C  # noqa: E402
import numpy as np  # noqa: E402
import b_blind_fields as B  # noqa: E402
import closing_jobs as J  # noqa: E402

X, N, F = C.X, C.N, C.F
NAME = "a_third_blind"
MARKS = B.MARKS
CF = C.CCFG["A_third_blind"]
RUNS6 = ("g51", "g101", "r51", "r101", "s200", "s400")


def rates_of(repro):
    f = C.OUT / ("rates_group3_repro.json" if repro else "rates_group3.json")
    return json.loads(f.read_text(encoding="utf-8"))["results"]["rates"]


def load_runs(seed, Q, group):
    R = {}
    for r in RUNS6 + ("s800",):
        k = J.key_of(dict(kind="g1", seed=seed, run=r, Q=Q, label="g3"))
        f = C.cache_path(group, k)
        R[r] = C.load(group, k) if f.exists() else None
    return R


def analyze(seed, rate, R):
    U = B.U_of(1)
    ex = X.Example(seed)
    lab = lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}  # noqa: E731
    out = {"seed": seed, "Q_m3_d": rate["Q_m3_d"], "marked_well": rate["marked_well"], "rates_in_interval": rate["in_interval"],
           "n_steps": {k: R[k]["n_steps"] for k in RUNS6}, "balance_max": max(R[k]["balance_max"] for k in RUNS6),
           "picard_all": all(R[k]["picard_all"] for k in RUNS6), "dry_cells": {k: R[k]["dry_cells"] for k in RUNS6}}
    th = R["s400"]["thickness_wells_m"]
    out["min_thickness_well_cells_m"] = float(min(np.min(v) for v in th.values()))
    out["min_thickness_per_well_m"] = [float(np.min(th[f"w{w + 1}"])) for w in range(4)]
    if R["s200"]["dry_cells"] > 0 or R["s400"]["dry_cells"] > 0:
        out["not_computed"] = "a cell dried in the reference runs (not computed)"
        return out, None
    t51, t101, t200 = B.step_seq("0.01"), B.step_seq("0.005"), B.step_seq("ref2")
    rr1 = F.ratio_fine_coarse(t51, t101, MARKS)
    rr2 = F.ratio_fine_coarse(t101, t200, MARKS)
    f = {k: R[k]["fields"] for k in RUNS6}
    E = N.extrapolate(f["s200"], f["s400"])
    Ep = N.extrapolate(f["s400"], R["s800"]["fields"]) if R["s800"] is not None else None
    Eref = Ep if Ep is not None else E
    out["reference_used"] = "E'" if Ep is not None else "E"
    ne = {"51": F.n_e_marks(t51, MARKS), "101": F.n_e_marks(t101, MARKS), "200": F.n_e_marks(t200, MARKS),
          "400": F.n_e_marks(B.step_seq("ref"), MARKS)}
    ka = N.kappa(f["s200"], f["s400"], ne["200"], ne["400"], U, list(range(len(MARKS))))
    out["kappa"] = {"largest": ka["largest"], "t_d": MARKS[ka["t_index"]], "aquifer": ka["aquifer"], **lab(ka["cell"])}
    s1t = F.extrapolate(f["g51"], f["g101"], rr1)
    s1 = F.extrapolate(f["r51"], f["r101"], rr1)
    s2 = F.extrapolate(f["r101"], f["s200"], rr2)
    errs = {"rule_1_1": f["g51"], "rule_1_05": f["g101"], "s_star_1_total": s1t, "steps_51": f["r51"],
            "steps_101": f["r101"], "steps_200": f["s200"], "s_star_1_steps": s1, "s_star_2_steps": s2}
    out["errors"] = {k: F.largest(v - Eref, MARKS, U, label=lab) for k, v in errs.items()}
    out["errors_against_E"] = {k: F.largest(v - E, MARKS, U, label=lab) for k, v in errs.items()}
    if Ep is not None:
        out["E_prime_minus_E"] = F.largest(Ep - E, MARKS, U, label=lab)
    out["max_s200_minus_s400_pct_Um"] = float(max(100 * np.abs(f["s200"][:, k] - f["s400"][:, k]).max() / U[k] for k in range(3)))
    d12 = F.largest(s1 - s2, MARKS, U, label=lab)
    out["s1_minus_s2"] = d12
    out["s1_minus_s2_over_s1_error"] = d12["largest_pct_U"] / out["errors"]["s_star_1_steps"]["largest_pct_U"]
    # L48: |s1 - s2|/|s1 - Eref| at every place where |s1 - Eref| > 0.1 % U
    Ua = np.asarray(U, float)[None, :, None]
    q = np.abs(s1 - Eref) / Ua
    mask = q > 1e-3
    rat = np.abs(s1 - s2)[mask] / np.abs(s1 - Eref)[mask]
    out["L48_places"] = {"n": int(mask.sum()), "ratio_min": float(rat.min()) if rat.size else None,
                         "ratio_max": float(rat.max()) if rat.size else None}
    out["ratios_reference_column_s1"] = F.ratios(f["r51"], f["r101"], Eref, rr1, U, MARKS, label=lab)
    # 2 cm day in aquifer 3 (as in the extrapolation stage): g51, g101, t*_1
    D2, D4, Dc, Df = B.days(R["s200"]), B.days(R["s400"]), B.days(R["g51"]), B.days(R["g101"])
    dl = []
    for n in range(6):
        tE = (2 * D4[n] - D2[n]) if (D2[n] is not None and D4[n] is not None) else None
        rec = {"point": n + 1, "E_d": tE, "g51_d": Dc[n], "g101_d": Df[n]}
        if Dc[n] is not None and Df[n] is not None:
            rt = F.n_e_time(t101, Df[n]) / F.n_e_time(t51, Df[n])
            rec["t_star_1_d"] = Df[n] - (Dc[n] - Df[n]) / (rt - 1.0)
        rec["counted"] = tE is not None and MARKS[0] - 1e-9 <= tE <= MARKS[-1]
        if rec["counted"]:
            for k_ in ("g51_d", "g101_d", "t_star_1_d"):
                rec[f"error_{k_}"] = (rec[k_] - tE) if rec.get(k_) is not None else None
        dl.append(rec)
    out["day_2cm"] = dl
    out["day_2cm_points_not_counted"] = sum(1 for d in dl if not d["counted"])
    for k_ in ("g51_d", "g101_d", "t_star_1_d"):
        v = [d[f"error_{k_}"] for d in dl if d["counted"] and d.get(f"error_{k_}") is not None]
        out[f"day_2cm_largest_error_{k_}"] = max(v, key=abs) if v else None
    # wells
    wells = []
    for w, ic in enumerate(C.well_cells(ex)):
        e1 = (s1 - Eref)[:, 0, ic]
        wells.append({"problem": f"g3_s{seed}", "well": w + 1, "cell": ic, "min_thickness_m": out["min_thickness_per_well_m"][w],
                      "acceleration_day": C.accel_day(R["r101"]["t"], R["r101"]["s_obs"][f"w{w + 1}_l1"]),
                      "s_star_1_error_365d_pct_Um": C.pct(e1[-1], U[0]),
                      "s_star_2_error_365d_pct_Um": C.pct((s2 - Eref)[-1, 0, ic], U[0]),
                      "s_star_1_error_largest_in_cell_pct_Um": C.pct(e1[np.argmax(np.abs(e1))], U[0]),
                      "reference_used": out["reference_used"]})
    out["wells"] = wells
    out["accelerating_wells"] = [{"well": w["well"], "day": w["acceleration_day"]} for w in wells if w["acceleration_day"] is not None]
    return out, wells


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[C.OUT / ("rates_group3_repro.json" if repro else "rates_group3.json"),
                                       Path(B.__file__), Path(J.__file__)], repro=repro)
    rates = rates_of(repro)
    group = "repro_b3" if repro else "b3"
    seeds = [21] if repro else CF["seeds"]
    res = {"test": True, "rates_file": "rates_group3_repro.json" if repro else "rates_group3.json", "problems": {}}
    rows, wells = [], []
    for s in seeds:
        rate = rates[str(s)]
        R = load_runs(s, rate["Q_m3_d"], group)
        if repro:                                 # s800 is not repeated: the main-run array is used
            R["s800"] = load_runs(s, rate["Q_m3_d"], "b3")["s800"]
        o, w = analyze(s, rate, R)
        res["problems"][f"g3_s{s}"] = o
        if w:
            wells += w
        if "not_computed" in o:
            rows.append(dict(problem=f"g3_s{s}", note=o["not_computed"]))
            continue
        e = o["errors"]
        row = dict(problem=f"g3_s{s}", reference=o["reference_used"], Q_m3_d="/".join(str(v) for v in o["Q_m3_d"]),
                   min_thickness_m=o["min_thickness_well_cells_m"],
                   accelerating=";".join(f"w{a['well']} {a['day']:.0f} d" for a in o["accelerating_wells"]) or "none",
                   kappa=o["kappa"]["largest"])
        for k in ("rule_1_1", "rule_1_05", "s_star_1_total", "steps_51", "steps_101", "steps_200", "s_star_1_steps",
                  "s_star_2_steps"):
            a = e[k]["largest_at"]
            row.update({f"{k}_pct_Um": e[k]["largest_signed_pct_U"], f"{k}_aq": a["aquifer"], f"{k}_t_d": a["t_d"],
                        f"{k}_x_m": a["x_m"], f"{k}_y_m": a["y_m"]})
        row.update(s1_minus_s2_over_s1_error=o["s1_minus_s2_over_s1_error"],
                   L48_n=o["L48_places"]["n"], L48_min=o["L48_places"]["ratio_min"], L48_max=o["L48_places"]["ratio_max"],
                   day_err_g51_d=o["day_2cm_largest_error_g51_d"], day_err_g101_d=o["day_2cm_largest_error_g101_d"],
                   day_err_t_star_1_d=o["day_2cm_largest_error_t_star_1_d"])
        rows.append(row)
    P = res["problems"]
    ok = {k: o for k, o in P.items() if "not_computed" not in o}
    if not repro:
        p8 = [k for k, o in ok.items() if o["reference_used"] == "E'"]
        EpE = ok[p8[0]]["E_prime_minus_E"]["largest_pct_U"] if p8 else None
        big = max(ok, key=lambda k: ok[k]["max_s200_minus_s400_pct_Um"]) if ok else None
        res["L49"] = {"problem": p8[0] if p8 else None, "largest_s200_minus_s400_problem": big,
                      "value_pct_Um": EpE, "where": ok[p8[0]]["E_prime_minus_E"]["largest_at"] if p8 else None,
                      "threshold_pct_Um": C.TH["L49"]["pct_Um"], "passed": EpE is not None and EpE <= C.TH["L49"]["pct_Um"]}
        for L, key in (("L45", "s_star_1_total"), ("L46", "s_star_1_steps"), ("L47", "s_star_2_steps")):
            thr = C.TH[L]["pct_Um"]
            res[L] = {}
            for k, o in P.items():
                if "not_computed" in o:
                    res[L][k] = {"value_pct_Um": None, "verdict": "failed", "note": o["not_computed"]}
                    continue
                v = o["errors"][key]["largest_pct_U"]
                res[L][k] = {"value_pct_Um": v, "against": o["reference_used"],
                             "value_against_E_pct_Um": o["errors_against_E"][key]["largest_pct_U"],
                             "where": o["errors"][key]["largest_at"], "threshold_pct_Um": thr,
                             "verdict": C.judge(v, thr, o["reference_used"] == "E'", EpE)}
            res[f"{L}_summary"] = {vv: sum(1 for x in res[L].values() if x["verdict"] == vv)
                                   for vv in ("passed", "failed", "not decided at the reference accuracy")}
        lo, hi = C.TH["L48"]["range"]
        res["L48"] = {}
        for k, o in ok.items():
            pl = o["L48_places"]
            if pl["n"] == 0:
                res["L48"][k] = {"n_places": 0, "verdict": "does not apply"}
            else:
                res["L48"][k] = {"n_places": pl["n"], "min": pl["ratio_min"], "max": pl["ratio_max"], "range": [lo, hi],
                                 "verdict": "passed" if lo <= pl["ratio_min"] and pl["ratio_max"] <= hi else "failed"}
        # 2 x 2 tables
        def cell(acc, big_):
            return ("acceleration" if acc else "no_acceleration") + "|" + ("above_0.1" if big_ else "below_0.1")
        t2p = {cell(a, b): 0 for a in (True, False) for b in (True, False)}
        for k, o in ok.items():
            t2p[cell(bool(o["accelerating_wells"]), o["errors"]["s_star_1_steps"]["largest_pct_U"] > 0.1)] += 1
        t2w = {cell(a, b): 0 for a in (True, False) for b in (True, False)}
        for w in wells:
            t2w[cell(w["acceleration_day"] is not None, abs(w["s_star_1_error_largest_in_cell_pct_Um"]) > 0.1)] += 1
        res["table_2x2_problems"] = t2p
        res["table_2x2_wells"] = t2w
        res["table_2x2_note"] = "problems: largest steps-only error of s*_1 over all cells; wells: largest |s*_1 - reference| in the well cell (aquifer 1, all output times)"
        run.log(f"L45 {res['L45_summary']} L46 {res['L46_summary']} L47 {res['L47_summary']} L48 "
                f"{[(k, v['verdict']) for k, v in res['L48'].items()]} L49 {res['L49']['value_pct_Um']}; 2x2 {t2p} {t2w}")
    sfx = "_repro" if repro else ""
    run.save(res, rows=rows, workers_used=1, csv_name=f"third_blind{sfx}.csv", extra_csv={f"wells_group3{sfx}.csv": wells})


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
