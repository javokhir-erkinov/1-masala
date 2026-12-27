"""C2: the example with an unconfined aquifer 1, seed 4, four wells together (the example stage, section 5 C2).

Reference 1: column 2.5 times finer than the tol 1 % rule, steps (400; 1.005); reference 2: same column, (200; 1.01).
Column only (reference steps): none, M = 1, 2, 3, 5, 10, 20, 40; rules 0.5 + 0.5, 1 + 0.5, 1 + 1, 2 + 2, 5 + 5 %;
steps only (reference column): daily, 20 steps f = 1.2; both coarse: M = 1 and 20 steps. L5, L6, controls.
--short: C2 short on the blind seed 11 (reference (200; 1.01); 1 + 1, 1 + 0.5, M = 1, M = 10, 20 steps).
Usage: python experiments/example/c2_example.py [--short] [--repro]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import numpy as np  # noqa: E402
from graded_solver import GradedSolver  # noqa: E402

NAME = "c2_example"
P = X.CFG["C2"]
MARKS = [float(m) for m in P["output_times_d"]]
TMIN, TEND = X.EX["t_min_d"], X.EX["t_end_d"]
Q = X.EX["wells"]["Q_m3_d"]
TH = X.CFG["thresholds"]


# ------------------------------------------------------------------ columns and steps
def column(ex, spec):
    if spec == "none":
        return [None, None]
    if spec == "ref":
        return [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], 0.01, TMIN, fine=2.5) for k in range(2)]
    if spec.startswith("graded"):
        tol = float(spec[6:])
        return [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], tol, TMIN) for k in range(2)]
    if spec.startswith("M"):
        M = int(spec[1:])
        return [np.full(M, 1.0 / M)] * 2
    raise ValueError(spec)


def step_seq(spec, marks=None, t_end=None, t_min=None):
    marks = MARKS if marks is None else marks
    t_end = TEND if t_end is None else t_end
    t_min = TMIN if t_min is None else t_min
    if spec in ("ref", "ref2"):
        n0, f = X.CFG["steps"]["reference" if spec == "ref" else "reference_2"]
        return X.steps(t_min, t_end, n0, f, marks)
    if spec == "daily":
        return X.daily(t_end)
    if spec == "mf20":
        n, f = X.CFG["steps"]["mf_steps_n_f"]
        return X.mf_steps(t_end, n, f, marks)
    return X.pair_steps(float(spec), t_min, t_end, marks)


RULES = {"rule_05_05": ("graded0.005", "0.005"), "rule_1_05": ("graded0.01", "0.005"), "rule_1_1": ("graded0.01", "0.01"),
         "rule_2_2": ("graded0.02", "0.02"), "rule_5_5": ("graded0.05", "0.05")}


def variants(short=False):
    if short:
        v = {"reference": ("ref", "ref2"), "rule_1_1": RULES["rule_1_1"], "rule_1_05": RULES["rule_1_05"],
             "M1": ("M1", "ref2"), "M10": ("M10", "ref2"), "mf20": ("ref", "mf20")}
        return v
    v = {"reference": ("ref", "ref"), "reference_2": ("ref", "ref2"), "none": ("none", "ref")}
    for M in X.CFG["columns"]["uniform_M_C2"]:
        v[f"M{M}"] = (f"M{M}", "ref")
    v.update(RULES)
    v["daily"] = ("ref", "daily")
    v["mf20"] = ("ref", "mf20")
    v["M1_mf20"] = ("M1", "mf20")
    return v


# ------------------------------------------------------------------ unconfined runner (also used by C2b, C4)
def run_nonlinear(ex, fr, taus, wells, marks, Sy=None):
    """GradedSolver on the unconfined example. wells: [(layer, j, i, Q or callable)]. Returns drawdown fields at the
    marks (nt, 3, nc), aquifer-3 drawdown at the six points after every step, water-table thickness at the points,
    cumulative aquitard water and pumped volume at the step times."""
    model = ex.model([0 if f is None else len(f) for f in fr], linear=False, wells=wells, Sy=Sy)
    y = GradedSolver(model, fr)
    H0 = ex.H0()
    obs = {f"p{n + 1}_l{k + 1}": [(k, ex.flat(j, i))] for k in range(3) for n, (j, i) in enumerate(ex.points_ji)}
    obs.update({f"w{n + 1}_l1": [(0, ex.flat(j, i))] for n, (j, i) in enumerate(ex.wells_ji)})
    r = X.RF.march(y, H0, taus, obs=obs, field_times=marks)
    names = r["obs_names"]
    oa = r["obs"]
    s_obs = {nm: oa[0, i] - oa[:, i] for i, nm in enumerate(names)}
    fields = np.array([[H0[k] - r["fields"][m][k] for k in range(3)] for m in marks])
    t = r["t"]
    aq = np.concatenate([[0.0], np.cumsum([sum(b["aquitard_water_m3"]) for b in r["bals"]])])
    qv = np.concatenate([[0.0], np.cumsum([b["Q"] for b in r["bals"]])])
    h1 = np.array([r["fields"][m][0] for m in marks])
    a1 = X.EX["aquifer1"]
    A = ex.g.A.ravel()
    stopped = [float(np.sum(A[(a1["ground_z_m"] - hh) >= a1["Delta_m"] - 1e-12])) / 1e6 for hh in h1]
    dry = int(np.sum(h1 - a1["bottom_z_m"] <= model.b_min * 1.0001))
    return dict(t=t, fields=fields, s_obs=s_obs, aq_cum=aq, q_cum=qv, n_steps=len(taus),
                cells=[0 if f is None else len(f) for f in fr], balance_max=r["balance_max"], picard_all=r["picard_all"],
                iter_max=r["iter_max"], stopped_km2=stopped, dry_cells=dry,
                thickness_wells_m={nm[:2]: (oa[:, i] - a1["bottom_z_m"]) for i, nm in enumerate(names) if nm.endswith("_l1") and nm.startswith("w")})


def nearest_well(ex, x, y):
    d = [np.hypot(ex.g.xc[i] - x, ex.g.yc[j] - y) for (j, i) in ex.wells_ji]
    return int(np.argmin(d))


def compare(ex, run, ref, marks, Um, Uw_of_well, t_from):
    """Table row of a variant against a reference."""
    e = run["fields"] - ref["fields"]
    use = [k for k, m in enumerate(marks) if m >= t_from - 1e-9]
    err = []
    for k in range(3):
        ek = e[use, k, :]
        idx = int(np.argmax(np.abs(ek)))
        it, ic = np.unravel_index(idx, ek.shape)
        v = float(ek[it, ic])
        x, y = float(ex.g.xc[ic % ex.nx]), float(ex.g.yc[ic // ex.nx])
        w = nearest_well(ex, x, y)
        Uw = Uw_of_well(w)
        err.append({"cm": 100 * v, "abs_cm": 100 * abs(v), "pct_Um": 100 * abs(v) / Um[k], "signed_pct_Um": 100 * v / Um[k],
                    "pct_Uw": 100 * abs(v) / Uw[k], "nearest_well": w + 1, "t_d": marks[use[it]], "x_m": x, "y_m": y})
    # day of 2 cm in aquifer 3 at the six points
    lev = TH["L5"]["b_level_m"]
    days, skipped = [], 0
    for n in range(6):
        nm = f"p{n + 1}_l3"
        dr = X.reach_day(ref["t"], ref["s_obs"][nm], lev)
        dv = X.reach_day(run["t"], run["s_obs"][nm], lev)
        if dr is None or dr < marks[0] - 1e-9 or dr > marks[-1]:
            skipped += 1
            days.append({"point": n + 1, "reference_d": dr, "variant_d": dv, "difference_d": None})
            continue
        days.append({"point": n + 1, "reference_d": dr, "variant_d": dv, "difference_d": (dv - dr) if dv is not None else None})
    dd = [d["difference_d"] for d in days if d["difference_d"] is not None]
    k = int(np.argmax(np.abs(dd))) if dd else None
    # aquitard water difference, % of the pumped volume
    wat = {}
    for m in (10.0, 30.0, 365.0):
        if m > marks[-1] + 1e-9:
            continue
        va = float(np.interp(m, run["t"], run["aq_cum"]))
        vr = float(np.interp(m, ref["t"], ref["aq_cum"]))
        vq = float(np.interp(m, ref["t"], ref["q_cum"]))
        wat[f"{int(m)}d"] = 100 * (va - vr) / vq
    # area with aquifer-3 drawdown >= 5 cm at 60 d
    area = None
    if 60.0 in marks:
        i60 = marks.index(60.0)
        area = float(np.sum(ex.g.A.ravel()[run["fields"][i60, 2] >= 0.05])) / 1e6
    return {"errors": err, "largest_pct_Um": max(x["pct_Um"] for x in err), "day_2cm": days,
            "day_2cm_largest_difference_d": dd[k] if dd else None, "day_2cm_points_not_counted": skipped,
            "aquitard_water_difference_pct": wat, "area_5cm_60d_km2": area, "n_steps": run["n_steps"],
            "cells": run["cells"], "balance_max": run["balance_max"], "picard_all": run["picard_all"]}


def L5(row, which="C2"):
    lim_a = TH["L5"]["a_pct_Um_all_cells"]
    a = row["largest_pct_Um"] <= lim_a
    b = (row["day_2cm_largest_difference_d"] is None) or abs(row["day_2cm_largest_difference_d"]) <= TH["L5"]["b_days"]
    c = all(abs(v) <= TH["L5"]["c_pct"] for v in row["aquitard_water_difference_pct"].values())
    return {"a": a, "b": b, "c": c, "a_value_pct_Um": row["largest_pct_Um"],
            "b_value_d": row["day_2cm_largest_difference_d"],
            "c_value_pct": max(row["aquitard_water_difference_pct"].values(), key=abs)}


# ------------------------------------------------------------------ jobs
def job(spec):
    t0 = time.time()
    ex = X.Example(spec["seed"])
    fr = column(ex, spec["column"])
    taus = step_seq(spec["steps"])
    wells = [(1, j, i, Q) for (j, i) in ex.wells_ji]
    r = run_nonlinear(ex, fr, taus, wells, MARKS)
    r["spec"] = spec
    r["n_e"] = X.n_e_check(taus, MARKS, tol=(float(spec["steps"]) if spec["steps"][0] == "0" else None))
    r["wall_s"] = round(time.time() - t0, 1)
    return r


def main(short=False, repro=False):
    seed = P["short_blind"]["seed"] if short else P["seed"]
    name = NAME + ("_short_seed11" if short else "")
    run = X.Run(__file__, name, repro=repro, seeds=[seed])
    V = variants(short)
    sp = [dict(seed=seed, variant=v, column=c, steps=s) for v, (c, s) in V.items()]
    nw, info = X.workers()
    run.log(f"C2{' short' if short else ''} seed {seed}: {len(sp)} runs, workers {nw} {info}")
    order = sorted(sp, key=lambda s: (s["steps"] not in ("ref",), s["steps"] != "ref2"))
    recs = X.parallel(job, order, nw)
    R = {r["spec"]["variant"]: r for r in recs}
    ex = X.Example(seed)
    Um = X.U_m()
    Uw_of = lambda w: X.U_w(float(ex.T2[ex.wells_ji[w]]))  # noqa: E731
    ref = R["reference"]
    res = {"seed": seed, "U_m": Um, "reference": {
        "n_steps": ref["n_steps"], "cells": ref["cells"],
        "largest_drawdown_m": {str(int(m)): [float(ref["fields"][k, L].max()) for L in range(3)] for k, m in enumerate(MARKS)},
        "aquitard_share_pct": {str(int(m)): 100 * float(np.interp(m, ref["t"], ref["aq_cum"]) / np.interp(m, ref["t"], ref["q_cum"]))
                               for m in (10.0, 30.0, 365.0)},
        "day_2cm_aq3_d": [X.reach_day(ref["t"], ref["s_obs"][f"p{n + 1}_l3"], TH["L5"]["b_level_m"]) for n in range(6)],
        "area_5cm_60d_km2": float(np.sum(ex.g.A.ravel()[ref["fields"][MARKS.index(60.0), 2] >= 0.05])) / 1e6,
        "evaporation_stopped_km2": ref["stopped_km2"], "dry_cells": ref["dry_cells"],
        "balance_max": ref["balance_max"], "picard_all": ref["picard_all"]}, "variants": {}}
    rows = []
    ref2 = R.get("reference_2")
    for v, r in R.items():
        if v == "reference":
            continue
        row = compare(ex, r, ref, MARKS, Um, Uw_of, TMIN)
        row["n_e"] = r["n_e"]
        if ref2 is not None and v != "reference_2":
            row["against_reference_2"] = {k: compare(ex, r, ref2, MARKS, Um, Uw_of, TMIN)[k] for k in
                                          ("errors", "day_2cm_largest_difference_d", "aquitard_water_difference_pct")}
        row["L5"] = L5(row)
        res["variants"][v] = row
        rows.append(dict(variant=v, n_steps=row["n_steps"], cells=row["cells"],
                         cm_l1=row["errors"][0]["abs_cm"], cm_l2=row["errors"][1]["abs_cm"], cm_l3=row["errors"][2]["abs_cm"],
                         pct_Um_l2=row["errors"][1]["pct_Um"], day_2cm=row["day_2cm_largest_difference_d"],
                         water_10=row["aquitard_water_difference_pct"].get("10d"),
                         water_30=row["aquitard_water_difference_pct"].get("30d"),
                         water_365=row["aquitard_water_difference_pct"].get("365d"), area_5cm_60d=row["area_5cm_60d_km2"]))
    # thresholds
    rules = ["rule_1_1", "rule_1_05"]
    res["L5"] = {v: {**res["variants"][v]["L5"], "passed": all(res["variants"][v]["L5"][k] for k in ("a", "b", "c"))}
                 for v in rules}
    ctrl = ["M1", "M10", "mf20"] + ([] if short else ["daily"])
    res["controls"] = {v: {"L5a_value_pct_Um": res["variants"][v]["largest_pct_Um"],
                           "fails_L5a": not res["variants"][v]["L5"]["a"],
                           "note": "threshold separates" if not res["variants"][v]["L5"]["a"] else "threshold does not separate"}
                       for v in ctrl}
    if ref2 is not None:
        d = ref2["fields"] - ref["fields"]
        k = int(np.argmax(np.abs(d)))
        it, L, ic = np.unravel_index(k, d.shape)
        res["L6"] = {"value_cm": float(100 * abs(d.ravel()[k])), "threshold_cm": TH["L6"]["cm"],
                     "passed": float(100 * abs(d.ravel()[k])) <= TH["L6"]["cm"], "aquifer": int(L) + 1, "t_d": MARKS[it],
                     "x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}
    if not repro and not short:
        i30 = MARKS.index(30.0)
        np.savez_compressed(X.OUT / f"{name}_fields.npz", reference_l3_30d=ref["fields"][i30, 2],
                            M1_l3_30d=R["M1"]["fields"][i30, 2], xc=ex.g.xc, yc=ex.g.yc)
        res["curves"] = {v: {"t": R[v]["t"], "s_p1_l3": R[v]["s_obs"]["p1_l3"],
                             "aquitard_share": np.where(R[v]["q_cum"] > 0, R[v]["aq_cum"] / np.maximum(R[v]["q_cum"], 1e-300), 0.0)}
                         for v in ("reference", "none", "M1", "M3", "M10", "rule_1_1")}
    bal = {"max_relative": max(r["balance_max"] for r in recs), "picard_all": all(r["picard_all"] for r in recs)}
    run.save(res, rows=rows, workers_used=nw, balance=bal)


if __name__ == "__main__":
    main(short="--short" in sys.argv, repro="--repro" in sys.argv)
