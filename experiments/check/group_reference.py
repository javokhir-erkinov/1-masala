"""1.1: Table D.3 of groups A, B, C against E' where s800 exists - ANALYSIS AFTER THE RESULTS (configs/check.json
group_reference). Saved arrays only, no new run.

Reference: E' = 2 s800 - s400 where s800 exists (g1_s11, g1_s20, g2_s19, g3_s22), E = 2 s400 - s200 elsewhere.
* all error rows of Table D.3 per problem and their ranges per group; the ratio of the estimate of (34) to the true
  error of the steps (runs with 51 and 101 steps, reference column) at the place of the largest error and the
  smallest and largest over the places with an error above 0.1 % U_k (fcommon.ratios);
* B: acceleration at the 36 wells by the definition of 3.1 (ccommon.accel_day, series in aquifer 1 above the well,
  the only series saved per step) and by the mean rates between the output times of the reference drawdown in the
  well cell (aquifers 2 and 1);
* the twelve accelerating wells: n_e |error| at 365 d for 51, 101 and 200 steps and its decrease in per cent.
The verdicts and numbers of the extrapolation and closing stages are not changed; they are written beside the new values.
Arrays: results/final/cache/b, results/closing/cache/g1s20, results/closing/cache/b3 (read only).
Usage: python experiments/check/group_reference.py [--repro]
"""
import sys
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kcommon as K  # noqa: E402
import numpy as np  # noqa: E402
import a_third_run as A3  # noqa: E402
import a_third_blind as AB  # noqa: E402

C, X, N, F = K.C, K.X, K.N, K.F
B = A3.B
NAME = "group_reference"
MARKS = B.MARKS
GR = K.KCFG["group_reference"]
ROWS = ("rule_1_1", "rule_1_05", "steps_only_51", "steps_only_101", "s_star_total", "s_star_steps_only",
        "s_star_2_steps_only")
J20 = json.loads((F.OUT / "b_blind_fields.json").read_text(encoding="utf-8"))["results"]["problems"]
J21C = json.loads((C.OUT / "a_third_blind.json").read_text(encoding="utf-8"))["results"]["problems"]
J21A = json.loads((C.OUT / "a_third_run.json").read_text(encoding="utf-8"))["results"]["problems"]


def runs_AB(p):
    R = A3.load_runs(p, ("g51", "g101", "r51", "r101", "s200", "s400"))
    return R


def runs_C(seed):
    rate = AB.rates_of(False)[str(seed)]
    return AB.load_runs(seed, rate["Q_m3_d"], "b3")


def day_ref(R, Ep):
    """2 cm days of the reference: E (2 D400 - D200) or E' (2 D800 - D400)."""
    D2, D4 = B.days(R["s200"]), B.days(R["s400"])
    if Ep:
        D8 = B.days(R["s800"])
        return [(2 * D8[n] - D4[n]) if (D8[n] is not None and D4[n] is not None) else None for n in range(6)]
    return [(2 * D4[n] - D2[n]) if (D2[n] is not None and D4[n] is not None) else None for n in range(6)]


def mean_rates(E, ic, k):
    t = np.r_[0.0, np.asarray(MARKS, float)]
    s = np.r_[0.0, E[:, k, ic]]
    v = np.diff(s) / np.diff(t)
    return v


def analyze(label, group, seed, R, U):
    ex = X.Example(seed)
    lab = lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}  # noqa: E731
    t51, t101, t200 = B.step_seq("0.01"), B.step_seq("0.005"), B.step_seq("ref2")
    rr1 = F.ratio_fine_coarse(t51, t101, MARKS)
    rr2 = F.ratio_fine_coarse(t101, t200, MARKS)
    f = {k: R[k]["fields"] for k in ("g51", "g101", "r51", "r101", "s200", "s400")}
    E = N.extrapolate(f["s200"], f["s400"])
    has8 = R.get("s800") is not None
    Ep = N.extrapolate(f["s400"], R["s800"]["fields"]) if has8 else None
    Eref = Ep if has8 else E
    ne = {"51": F.n_e_marks(t51, MARKS), "101": F.n_e_marks(t101, MARKS), "200": F.n_e_marks(t200, MARKS),
          "400": F.n_e_marks(B.step_seq("ref"), MARKS)}
    ka = N.kappa(f["s200"], f["s400"], ne["200"], ne["400"], U, list(range(len(MARKS))))
    sg = F.extrapolate(f["g51"], f["g101"], rr1)
    s1 = F.extrapolate(f["r51"], f["r101"], rr1)
    s2 = F.extrapolate(f["r101"], f["s200"], rr2)
    fl = {"rule_1_1": f["g51"], "rule_1_05": f["g101"], "steps_only_51": f["r51"], "steps_only_101": f["r101"],
          "s_star_total": sg, "s_star_steps_only": s1, "s_star_2_steps_only": s2}
    out = {"group": group, "seed": seed, "reference_used": "E'" if has8 else "E", "U_m": U,
           "kappa": {"largest": ka["largest"], "t_d": MARKS[ka["t_index"]], "aquifer": ka["aquifer"], **lab(ka["cell"])},
           "errors": {k: F.largest(v - Eref, MARKS, U, label=lab) for k, v in fl.items()},
           "ratios_reference_column": F.ratios(f["r51"], f["r101"], Eref, rr1, U, MARKS, label=lab)}
    if has8:
        out["errors_against_E"] = {k: F.largest(v - E, MARKS, U, label=lab) for k, v in fl.items()}
        out["ratios_reference_column_against_E"] = F.ratios(f["r51"], f["r101"], E, rr1, U, MARKS, label=lab)
        out["E_prime_minus_E"] = F.largest(Ep - E, MARKS, U, label=lab)
    # 2 cm day in aquifer 3
    tE = day_ref(R, has8)
    Df, Dc = B.days(R["g101"]), B.days(R["g51"])
    dl = []
    for n in range(6):
        rec = {"point": n + 1, "ref_d": tE[n], "g101_d": Df[n]}
        if Dc[n] is not None and Df[n] is not None:
            rt = F.n_e_time(t101, Df[n]) / F.n_e_time(t51, Df[n])
            rec["t_star_d"] = Df[n] - (Dc[n] - Df[n]) / (rt - 1.0)
        rec["counted"] = tE[n] is not None and MARKS[0] - 1e-9 <= tE[n] <= MARKS[-1]
        if rec["counted"]:
            rec["error_g101_d"] = (Df[n] - tE[n]) if Df[n] is not None else None
            rec["error_t_star_d"] = (rec["t_star_d"] - tE[n]) if rec.get("t_star_d") is not None else None
        dl.append(rec)
    out["day_2cm"] = dl
    out["day_2cm_points_not_counted"] = sum(1 for d in dl if not d["counted"])
    for nm in ("error_g101_d", "error_t_star_d"):
        v = [d[nm] for d in dl if d["counted"] and d.get(nm) is not None]
        out[f"day_2cm_largest_{nm}"] = max(v, key=abs) if v else None
    # wells
    wells = []
    kq = GR["groups"][label]["wells_aquifer"] - 1
    for w, ic in enumerate(C.well_cells(ex)):
        rec = {"problem": f"g{group}_s{seed}", "group": label, "well": w + 1, "cell": ic,
               "acceleration_day_3_1": C.accel_day(R["r101"]["t"], R["r101"]["s_obs"][f"w{w + 1}_l1"]),
               "reference_used": out["reference_used"]}
        if label == "B":
            for k, nm in ((1, "aquifer2"), (0, "aquifer1")):
                v = mean_rates(Eref, ic, k)
                rec[f"mean_rates_{nm}_m_d"] = v.tolist()
                rec[f"mean_rate_grows_{nm}"] = bool(np.any(np.diff(v) > 0))
        e = {nn: float(fl_[-1, kq, ic] - Eref[-1, kq, ic]) for nn, fl_ in (("51", f["r51"]), ("101", f["r101"]),
                                                                         ("200", f["s200"]))}
        rec["n_e_365"] = {nn: float(ne[nn][-1]) for nn in ("51", "101", "200")}
        rec["error_365_pct_Um"] = {nn: C.pct(v, U[kq]) for nn, v in e.items()}
        rec["ne_times_abs_error_365_m"] = {nn: rec["n_e_365"][nn] * abs(e[nn]) for nn in e}
        a = rec["ne_times_abs_error_365_m"]
        rec["decrease_51_to_101_pct"] = 100 * (1 - a["101"] / a["51"])
        rec["decrease_101_to_200_pct"] = 100 * (1 - a["200"] / a["101"])
        wells.append(rec)
    return out, wells


def beside(label, key):
    """Values of the extrapolation and closing stages for the same problem (not changed)."""
    if label in ("A", "B"):
        o = J20[key]
        b = {k: o["errors"][k]["largest_pct_U"] for k in ROWS if k in o["errors"]}
        b["kappa"] = o["kappa"]["largest"]
        b["ratio_new"] = o["ratios_reference_column"]["new_ratio"]
        b["ratio_min"] = o["ratios_reference_column"]["new_ratio_min"]
        b["ratio_max"] = o["ratios_reference_column"]["new_ratio_max"]
        b["day_g101"] = o["day_2cm_largest_error_g101_d"]
        b["day_t_star"] = o["day_2cm_largest_error_t_star_d"]
        a = J21A.get(key, {})
        if "against_ref" in a:
            b["s_star_2_steps_only_closing_stage"] = a["against_ref"]["s_star_2"]["largest_pct_U"]
            b["s_star_2_reference_closing_stage"] = a["reference_used"]
        b["source"] = "results/final/b_blind_fields.json (E); s_star_2: results/closing/a_third_run.json"
        return b
    o = J21C[key]
    m = {"rule_1_1": "rule_1_1", "rule_1_05": "rule_1_05", "steps_only_51": "steps_51", "steps_only_101": "steps_101",
         "s_star_total": "s_star_1_total", "s_star_steps_only": "s_star_1_steps", "s_star_2_steps_only": "s_star_2_steps"}
    b = {k: o["errors"][v]["largest_pct_U"] for k, v in m.items()}
    b["kappa"] = o["kappa"]["largest"]
    b["ratio_new"] = o["ratios_reference_column_s1"]["new_ratio"]
    b["ratio_min"] = o["ratios_reference_column_s1"]["new_ratio_min"]
    b["ratio_max"] = o["ratios_reference_column_s1"]["new_ratio_max"]
    b["day_g101"] = o["day_2cm_largest_error_g101_d"]
    b["day_t_star"] = o["day_2cm_largest_error_t_star_1_d"]
    b["source"] = "results/closing/a_third_blind.json (" + o["reference_used"] + ")"
    return b


def ranges(P, label):
    keys = [k for k, o in P.items() if o["group_label"] == label]
    out = {}
    for r in ROWS:
        v = [P[k]["errors"][r]["largest_pct_U"] for k in keys]
        out[r] = {"min": min(v), "max": max(v), "argmin": keys[int(np.argmin(v))], "argmax": keys[int(np.argmax(v))]}
    v = [P[k]["kappa"]["largest"] for k in keys]
    out["kappa"] = {"min": min(v), "max": max(v)}
    for nm in ("day_2cm_largest_error_g101_d", "day_2cm_largest_error_t_star_d"):
        v = [P[k][nm] for k in keys if P[k][nm] is not None]
        out[nm] = {"min": min(v), "max": max(v), "n_problems": len(v), "n_not_reaching": len(keys) - len(v)} if v else None
    for nm in ("new_ratio", "new_ratio_min", "new_ratio_max"):
        v = [P[k]["ratios_reference_column"][nm] for k in keys if P[k]["ratios_reference_column"][nm] is not None]
        out[f"ratio_{nm}"] = {"min": min(v), "max": max(v)}
    inside = [k for k in keys if abs(P[k]["ratios_reference_column"]["new_ratio"] - 1) <= 0.05]
    out["ratio_within_5pct_at_largest"] = {"n": len(inside), "of": len(keys), "problems": inside}
    return out


def main(repro=False):
    run = K.Run(__file__, NAME, extra=[Path(A3.__file__), Path(AB.__file__), Path(B.__file__),
                                       F.OUT / "b_blind_fields.json", C.OUT / "a_third_blind.json",
                                       C.OUT / "a_third_run.json", C.OUT / "rates_group3.json"], repro=repro)
    P, W, rows = {}, [], []
    todo = []
    for p in A3.problems():
        label = "A" if p["group"] == 1 else "B"
        todo.append((label, p))
    for s in GR["groups"]["C"]["seeds"]:
        todo.append(("C", {"key": f"g3_s{s}", "group": 3, "seed": s}))
    for label, p in todo:
        if label == "C":
            R = runs_C(p["seed"])
            U = B.U_of(1)
        else:
            if "not_computed" in p["stored"]:
                P[p["key"]] = {"group_label": label, "not_computed": True}
                continue
            R = runs_AB(p)
            U = B.U_of(p["group"])
        o, w = analyze(label, p["group"], p["seed"], R, U)
        o["group_label"] = label
        o["beside_extrapolation_and_closing_stages"] = beside(label, p["key"])
        P[p["key"]] = o
        W += w
        row = dict(problem=p["key"], group=label, reference=o["reference_used"], kappa=o["kappa"]["largest"])
        for r in ROWS:
            row[f"{r}_pct_Um"] = o["errors"][r]["largest_pct_U"]
            row[f"{r}_old_pct_Um"] = o["beside_extrapolation_and_closing_stages"].get(r)
        rc = o["ratios_reference_column"]
        row.update(ratio_at_largest=rc["new_ratio"], ratio_min=rc["new_ratio_min"], ratio_max=rc["new_ratio_max"],
                   day_g101_d=o["day_2cm_largest_error_g101_d"], day_t_star_d=o["day_2cm_largest_error_t_star_d"])
        rows.append(row)
        run.log(f"{p['key']}: ref {o['reference_used']}, s* steps {o['errors']['s_star_steps_only']['largest_pct_U']:.4f}, "
                f"ratio {rc['new_ratio']:.4f}")
    res = {"analysis_after_results": True, "problems": P}
    res["ranges"] = {g: ranges(P, g) for g in ("A", "B", "C")}
    acc = [w for w in W if w["group"] in ("A", "C") and w["acceleration_day_3_1"] is not None]
    res["accelerating_wells"] = acc
    res["accelerating_wells_n"] = len(acc)
    if acc:
        res["decrease_51_to_101_pct"] = {"min": min(w["decrease_51_to_101_pct"] for w in acc),
                                         "max": max(w["decrease_51_to_101_pct"] for w in acc)}
        res["decrease_101_to_200_pct"] = {"min": min(w["decrease_101_to_200_pct"] for w in acc),
                                          "max": max(w["decrease_101_to_200_pct"] for w in acc)}
    wb = [w for w in W if w["group"] == "B"]
    res["B_wells"] = {"n": len(wb),
                      "accelerating_3_1": sum(1 for w in wb if w["acceleration_day_3_1"] is not None),
                      "mean_rate_grows_aquifer2": sum(1 for w in wb if w["mean_rate_grows_aquifer2"]),
                      "mean_rate_grows_aquifer1": sum(1 for w in wb if w["mean_rate_grows_aquifer1"])}
    res["wells"] = W
    sfx = "_repro" if repro else ""
    wrows = [{k: (json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in w.items()} for w in W]
    run.save(res, rows=rows, csv_name=f"group_reference{sfx}.csv", extra_csv={f"group_reference_wells{sfx}.csv": wrows})


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
