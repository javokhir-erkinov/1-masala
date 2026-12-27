"""r1 (C): time-refined reference for C2 (seed 4), C2 short (seed 11), C2b and C4 of the example stage
(configs/numbers.json r1_reference_c).

s200 (200; 1.01) and s400 (400; 1.005) with the reference column of the example stage (C2b also s800); E = 2 s400 - s200,
E' = 2 s800 - s400 (C2b). Variants of the example stage recomputed and compared with E (C2b also 1 + 0.25 %); steps only
(101; 1.02) and (51; 1.04) with the reference column (r2, L25); C2 the column five times finer with (101; 1.02)
(L26). Day of 2 cm in aquifer 3 and aquitard water extrapolated: 2 t400 - t200, 2 V400 - V200. Column-only variants
(none, M = 1 ... 40) stay against the reference of the example stage (their steps are the reference steps), not recomputed.
kappa in the well cells and over all cells, U^h errors (C2b), L5 and L8 against E, L20 (C2b), L21, L25, L26.
Functions of experiments/example/c2_example.py (job, run_nonlinear, compare, column, step_seq, L5),
c2b_water_table_wells.py (job) and c4_seasonal.py (job, step_plan) are called; step_seq and column of c2_example get
extra specs ("s800", "0.0025" = (201; 1.01); "fine5"), every other spec goes to the original function.
Added after the results of the example stage.
Usage: python experiments/numbers/r1_reference_c.py [--repro | --repro-subset]
  --repro-subset: C2b (without s800) and seed 11 again without cache (main run longer than 30 min)
"""
import sys
import json
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ncommon as N  # noqa: E402
import numpy as np  # noqa: E402
import c2_example as C2  # noqa: E402
import c2b_water_table_wells as C2B  # noqa: E402
import c4_seasonal as C4  # noqa: E402

X = N.X
NAME = "r1_reference_c"
TMIN, TEND = C2.TMIN, C2.TEND
TH18 = X.CFG["thresholds"]

_orig_step_seq, _orig_column = C2.step_seq, C2.column


def step_seq(spec, marks=None, t_end=None, t_min=None):
    marks = C2.MARKS if marks is None else marks
    t_end = TEND if t_end is None else t_end
    t_min = TMIN if t_min is None else t_min
    if spec == "s800":
        return N.seq_steps("s800", t_min, t_end, marks)
    if spec == "0.0025":
        return X.steps(t_min, t_end, 201, 1.01, marks)
    return _orig_step_seq(spec, marks=marks, t_end=t_end, t_min=t_min)


def column(ex, spec):
    if spec == "fine5":
        return [X.graded_fracs(ex.bq[k], ex.Kv[k], ex.Ss[k], 0.005, TMIN, fine=5.0) for k in range(2)]
    return _orig_column(ex, spec)


C2.step_seq = step_seq        # c2_example.job, c2b.job and c4.step_plan look these up in the c2_example module
C2.column = column

BASE = {"s200": ("ref", "ref2"), "s400": ("ref", "ref"), "steps_only_101": ("ref", "0.005"),
        "steps_only_51": ("ref", "0.01")}
GROUPS = {
    "C2": dict(seed=4, kind="c2", runs={**BASE, **C2.RULES, "daily": ("ref", "daily"), "mf20": ("ref", "mf20"),
                                        "M1_mf20": ("M1", "mf20"), "fine5_101": ("fine5", "0.005")}),
    "C2_short": dict(seed=11, kind="c2", runs={**BASE, "rule_1_1": C2.RULES["rule_1_1"], "rule_1_05": C2.RULES["rule_1_05"],
                                               "mf20": ("ref", "mf20")}),
    "C2b": dict(seed=4, kind="c2b", runs={**BASE, "s800": ("ref", "s800"), "rule_1_1": ("graded0.01", "0.01"),
                                          "rule_1_05": ("graded0.01", "0.005"), "rule_1_025": ("graded0.01", "0.0025"),
                                          "mf20": ("ref", "mf20")}),
    "C4": dict(seed=4, kind="c4", runs={"s200": ("ref", "ref2", True), "s400": ("ref", "ref", True),
                                        "rule_1_1_restarted": ("graded0.01", "0.01", True),
                                        "rule_1_1_not_restarted": ("graded0.01", "0.01", False), "mf20": ("ref", "mf20", True)}),
}
OLD_FILE = {"C2": "c2_example.json", "C2_short": "c2_example_short_seed11.json", "C2b": "c2b_water_table_wells.json",
            "C4": "c4_seasonal.json"}
OWN_REF18 = {"C2": "s400", "C2_short": "s200", "C2b": "s200", "C4": "s200"}


def marks_of(group):
    return C4.MARKS if group == "C4" else C2.MARKS


def taus_of(group, v):
    r = GROUPS[group]["runs"][v]
    if group == "C4":
        return C4.step_plan(r[1], r[2])
    return step_seq(r[1])


def specs(groups, skip=()):
    out = []
    for gname in groups:
        G = GROUPS[gname]
        for v, r in G["runs"].items():
            if (gname, v) in skip:
                continue
            s = dict(group=gname, seed=G["seed"], variant=v, column=r[0], steps=r[1])
            if G["kind"] == "c4":
                s["restarted"] = r[2]
            out.append(s)
    return out


def _job(spec):
    k = GROUPS[spec["group"]]["kind"]
    s = {kk: vv for kk, vv in spec.items() if kk != "group"}
    return (C2.job if k == "c2" else C2B.job if k == "c2b" else C4.job)(s)


def run_one(arg):
    spec, use_cache = arg
    t0 = time.time()
    r = dict(N.cached("c", f"{spec['group']}_{spec['variant']}", _job, spec, use_cache))
    r["spec"] = dict(r.get("spec") or {}, **spec)        # the jobs of the example stage return the spec without "group"
    r["peak_mb"] = N.peak_mb()
    r["elapsed_here_s"] = round(time.time() - t0, 1)
    return r


# ------------------------------------------------------------------ against E
def n_e_marks(group, taus):
    if group != "C4":
        return N.n_e_at(taus, marks_of(group))
    tt = np.cumsum(taus)
    k1 = int(np.argmin(np.abs(tt - C4.T1)))
    a, b = taus[:k1 + 1], taus[k1 + 1:]
    return N.n_e_at(a, C4.MARKS1) + N.n_e_at(b, C4.MARKS2) if len(b) else None


def E_day_and_water(s200, s400, marks):
    lev = TH18["L5"]["b_level_m"]
    days = []
    for n in range(6):
        nm = f"p{n + 1}_l3"
        d2 = X.reach_day(s200["t"], s200["s_obs"][nm], lev)
        d4 = X.reach_day(s400["t"], s400["s_obs"][nm], lev)
        days.append({"point": n + 1, "s200_d": d2, "s400_d": d4,
                     "E_d": (2 * d4 - d2) if (d2 is not None and d4 is not None) else None})
    wat = {}
    for m in (10.0, 30.0, 365.0):
        if m > marks[-1] + 1e-9:
            continue
        v2 = float(np.interp(m, s200["t"], s200["aq_cum"]))
        v4 = float(np.interp(m, s400["t"], s400["aq_cum"]))
        q = float(np.interp(m, s400["t"], s400["q_cum"]))
        wat[f"{int(m)}d"] = {"E_m3": 2 * v4 - v2, "q_m3": q, "s200_m3": v2, "s400_m3": v4}
    return days, wat


def compare_E(ex, run, E, s400, Eday, Ewat, marks, Um, Uw_of, t_from):
    """c2_example.compare against the field E (errors, area), with the day of 2 cm and the aquitard water taken
    against their extrapolated values."""
    pseudo = dict(s400)
    pseudo["fields"] = E
    row = C2.compare(ex, run, pseudo, marks, Um, Uw_of, t_from)
    lev = TH18["L5"]["b_level_m"]
    days, skipped = [], 0
    for d in Eday:
        dv = X.reach_day(run["t"], run["s_obs"][f"p{d['point']}_l3"], lev)
        dr = d["E_d"]
        if dr is None or dr < marks[0] - 1e-9 or dr > marks[-1]:
            skipped += 1
            days.append({"point": d["point"], "reference_d": dr, "variant_d": dv, "difference_d": None})
            continue
        days.append({"point": d["point"], "reference_d": dr, "variant_d": dv, "difference_d": (dv - dr) if dv is not None else None})
    dd = [d["difference_d"] for d in days if d["difference_d"] is not None]
    k = int(np.argmax(np.abs(dd))) if dd else None
    row["day_2cm"] = days
    row["day_2cm_largest_difference_d"] = dd[k] if dd else None
    row["day_2cm_points_not_counted"] = skipped
    row["aquitard_water_difference_pct"] = {key: 100 * (float(np.interp(float(key[:-1]), run["t"], run["aq_cum"])) - w["E_m3"]) / w["q_m3"]
                                            for key, w in Ewat.items()}
    return row


def main(repro=False, subset=False):
    groups = ["C2_short", "C2b"] if subset else list(GROUPS)
    skip = {("C2b", "s800")} if subset else set()
    run = N.Run(__file__, NAME, extra=[Path(C2.__file__), Path(C2B.__file__), Path(C4.__file__)], repro=repro,
                seeds={g: GROUPS[g]["seed"] for g in groups})
    nw, info = N.workers(mem_per_process_mb=300)
    sp = specs(groups, skip)
    run.log(f"r1 C: {len(sp)} runs, workers {nw} {info}")
    order = sorted(sp, key=lambda s: -len(taus_of(s["group"], s["variant"])))
    recs = X.parallel(run_one, [(s, not repro) for s in order], nw)
    run.log(f"largest peak memory of a run: {max(r['peak_mb'] for r in recs)} MB")
    R = {(r["spec"]["group"], r["spec"]["variant"]): r for r in recs}
    th = N.TH
    res = {"groups": {}}
    rows, l21 = [], []
    ex = X.Example(4)
    ex11 = X.Example(11) if "C2_short" in groups else None
    for gname in groups:
        G = GROUPS[gname]
        exg = ex11 if gname == "C2_short" else ex
        marks = marks_of(gname)
        t_from = 0.0 if gname == "C4" else TMIN
        use = [k for k, m in enumerate(marks) if m >= t_from - 1e-9]
        old = json.loads((X.OUT / OLD_FILE[gname]).read_text(encoding="utf-8"))["results"]
        if gname == "C2b":
            Um = X.U_m(Q=X.EX["wells"]["Q_m3_d"], T_pumped=X.CFG["units"]["T_m_m2_d"][0])
            a1 = X.EX["aquifer1"]
            T1w = [float(exg.K1[j, i] * (a1["initial_head_m"] - a1["bottom_z_m"])) for (j, i) in exg.wells_ji]
            Uw1 = [q / (4 * np.pi * t) for q, t in zip(X.CFG["C2b"]["Q_m3_d"], T1w)]
            Uw_of = lambda w: [Uw1[w]] * 3  # noqa: E731
            pumped = 0
        else:
            Um = X.U_m()
            Uw_of = lambda w, e=exg: X.U_w(float(e.T2[e.wells_ji[w]]))  # noqa: E731
            pumped = 1
        s200, s400 = R[(gname, "s200")], R[(gname, "s400")]
        E = N.extrapolate(s200["fields"], s400["fields"])
        Eday, Ewat = E_day_and_water(s200, s400, marks)
        gres = {"seed": G["seed"], "U_m": Um, "marks_d": marks,
                "n_steps": {v: R[(gname, v)]["n_steps"] for v in G["runs"] if (gname, v) in R},
                "cells": {v: R[(gname, v)]["cells"] for v in G["runs"] if (gname, v) in R},
                "E": {"largest_drawdown_m": {f"{m:g}": [float(E[k, L].max()) for L in range(3)] for k, m in enumerate(marks)},
                      "day_2cm_aq3_d": [d["E_d"] for d in Eday], "aquitard_water": Ewat,
                      "aquitard_share_pct": {k: 100 * w["E_m3"] / w["q_m3"] for k, w in Ewat.items()}},
                "own_error": {}, "variants": {}}
        if 60.0 in marks:
            gres["E"]["area_5cm_60d_km2"] = float(np.sum(exg.g.A.ravel()[E[marks.index(60.0), 2] >= 0.05])) / 1e6
        for k in ("s200", "s400"):
            ow = N.largest(R[(gname, k)]["fields"] - E, marks, Um, use=use, nx=exg.nx, xc=exg.g.xc, yc=exg.g.yc)
            gres["own_error"][k] = {"errors": ow, "largest_pct_Um": max(x["pct_U"] for x in ow)}
        # kappa
        t2, t4 = taus_of(gname, "s200"), taus_of(gname, "s400")
        n2, n4 = n_e_marks(gname, t2), n_e_marks(gname, t4)
        wc = [(pumped, exg.flat(j, i)) for (j, i) in exg.wells_ji]
        kw = N.kappa(s200["fields"], s400["fields"], n2, n4, Um, use, cells=wc)
        ka = N.kappa(s200["fields"], s400["fields"], n2, n4, Um, use)
        gres["kappa_well_cells"] = {"largest": kw["largest"], "t_d": marks[kw["t_index"]],
                                    "well": [c for _, c in wc].index(kw["cell"]) + 1}
        gres["kappa_all_cells"] = {"largest": ka["largest"], "t_d": marks[ka["t_index"]], "aquifer": ka["aquifer"],
                                   "x_m": float(exg.g.xc[ka["cell"] % exg.nx]), "y_m": float(exg.g.yc[ka["cell"] // exg.nx])}
        # variants against E
        for v in G["runs"]:
            if v in ("s200", "s400", "s800", "fine5_101"):
                continue
            r = R[(gname, v)]
            row = compare_E(exg, r, E, s400, Eday, Ewat, marks, Um, Uw_of, t_from)
            out = {k: row[k] for k in ("errors", "largest_pct_Um", "day_2cm", "day_2cm_largest_difference_d",
                                       "day_2cm_points_not_counted", "aquitard_water_difference_pct", "area_5cm_60d_km2",
                                       "n_steps", "cells", "balance_max", "picard_all")}
            if gname == "C2b":
                rc = compare_E(exg, r, E, s400, Eday, Ewat, marks, X.U_m(), Uw_of, t_from)
                out["largest_pct_Um_C2_units"] = rc["largest_pct_Um"]
            if gname == "C4":
                e = r["fields"] - E
                out["by_period_pct_Um"] = {nm: [float(100 * np.abs(e[sel, L]).max() / Um[L]) for L in range(3)]
                                           for nm, sel in (("pumping", [k for k, m in enumerate(marks) if m <= C4.T1]),
                                                           ("recovery", [k for k, m in enumerate(marks) if m > C4.T1]))}
                out["by_period_cm_aq2"] = {nm: vv[1] * Um[1] for nm, vv in out["by_period_pct_Um"].items()}
            if gname in ("C2", "C2_short"):
                out["L5"] = C2.L5(row)
                out["L5"]["passed"] = all(out["L5"][k] for k in ("a", "b", "c"))
            else:
                out["L5a_passed"] = row["largest_pct_Um"] <= TH18["L5"]["a_pct_Um_all_cells"]
            ov = old["variants"].get(v)
            if ov is not None:
                out["example_stage"] = {"largest_pct_Um": ov["largest_pct_Um"], "errors_cm": [x.get("cm") for x in ov["errors"]],
                                    "day_2cm_largest_difference_d": ov.get("day_2cm_largest_difference_d"),
                                    "aquitard_water_difference_pct": ov.get("aquitard_water_difference_pct")}
                if gname == "C4":
                    out["example_stage"]["by_period_pct_Um"] = ov["by_period_pct_Um"]
            gres["variants"][v] = out
            rows.append(dict(group=gname, variant=v, n_steps=out["n_steps"], **{f"cm_l{k + 1}": out["errors"][k]["cm"] for k in range(3)},
                             **{f"t_d_l{k + 1}": out["errors"][k]["t_d"] for k in range(3)}, pct_Um=out["largest_pct_Um"],
                             day_2cm=out["day_2cm_largest_difference_d"],
                             **{f"water_{k}": vv for k, vv in out["aquitard_water_difference_pct"].items()},
                             pct_Um_example_stage=(ov or {}).get("largest_pct_Um")))
            # L21: against the own reference of the example stage
            if ov is not None:
                ref18 = R[(gname, OWN_REF18[gname])]
                if gname == "C2b":
                    r18 = C2.compare(exg, r, ref18, marks, Um, Uw_of, TMIN)
                    vals = [(r18["largest_pct_Um"], ov["largest_pct_Um"])] + [(r18["errors"][k]["cm"], ov["errors"][k]["cm"]) for k in range(3)]
                elif gname == "C4":
                    e = r["fields"] - ref18["fields"]
                    vals = []
                    for nm, sel in (("pumping", [k for k, m in enumerate(marks) if m <= C4.T1]),
                                    ("recovery", [k for k, m in enumerate(marks) if m > C4.T1])):
                        vals += [(float(100 * np.abs(e[sel, L]).max() / Um[L]), ov["by_period_pct_Um"][nm][L]) for L in range(3)]
                else:
                    r18 = C2.compare(exg, r, ref18, marks, Um, Uw_of, TMIN)
                    vals = [(r18["largest_pct_Um"], ov["largest_pct_Um"])] + [(r18["errors"][k]["cm"], ov["errors"][k]["cm"]) for k in range(3)]
                    if r18["day_2cm_largest_difference_d"] is not None:
                        vals.append((r18["day_2cm_largest_difference_d"], ov["day_2cm_largest_difference_d"]))
                    vals += [(r18["aquitard_water_difference_pct"][k], ov["aquitard_water_difference_pct"][k])
                             for k in r18["aquitard_water_difference_pct"]]
                rel = max(abs(a - b) / max(abs(b), 1e-300) for a, b in vals)
                l21.append({"group": gname, "variant": v, "max_rel": rel})
        # own reference difference of the example stage (C2: L6 = |s200 - s400|)
        if gname == "C2":
            d = 100 * float(np.max(np.abs(s200["fields"] - s400["fields"])))
            l21.append({"group": gname, "variant": "L6_reference_difference_cm",
                        "max_rel": abs(d - old["L6"]["value_cm"]) / old["L6"]["value_cm"]})
        # column-only variants of the example stage (kept, not recomputed)
        keep = {"C2": ["none"] + [f"M{M}" for M in X.CFG["columns"]["uniform_M_C2"]], "C2_short": ["M1", "M10"],
                "C2b": ["M1"], "C4": ["M1"]}[gname]
        gres["column_only_kept_from_example_stage"] = {v: {"largest_pct_Um": old["variants"][v]["largest_pct_Um"],
                                                       "errors_cm": [x.get("cm") for x in old["variants"][v]["errors"]]}
                                                   for v in keep if v in old["variants"]}
        if gname == "C2b":
            s800 = R.get((gname, "s800"))
            if s800 is not None:
                Ep = N.extrapolate(s400["fields"], s800["fields"])
                dE = N.largest(Ep - E, marks, Um, nx=exg.nx, xc=exg.g.xc, yc=exg.g.yc)
                gres["E_prime_minus_E"] = {"errors": dE, "largest_pct_Um": max(x["pct_U"] for x in dE)}
                ow = N.largest(s800["fields"] - E, marks, Um, use=use, nx=exg.nx)
                gres["own_error"]["s800"] = {"errors": ow, "largest_pct_Um": max(x["pct_U"] for x in ow)}
            # U^h in the well cells of aquifer 1
            uh = {"per_well": []}
            for w, (j, i) in enumerate(exg.wells_ji):
                c = exg.flat(j, i)
                h_min = float(np.min(s400["thickness_wells_m"][f"w{w + 1}"]))
                Q = X.CFG["C2b"]["Q_m3_d"][w]
                Uh = Q / (4 * np.pi * T1w[w] * h_min / 20.0)
                Uh2 = 2500.0 / (4 * np.pi * X.CFG["units"]["T_m_m2_d"][0] * h_min / 20.0)
                rec = {"well": w + 1, "Q": Q, "T1w_m2_d": T1w[w], "h_min_m": h_min, "U_h_m": Uh, "U_h_median_T_m": Uh2}
                for v in ("steps_only_101", "steps_only_51"):
                    e = R[(gname, v)]["fields"][:, 0, c] - E[:, 0, c]
                    it = int(np.argmax(np.abs(e[use])))
                    rec[v] = {"pct_Uh": 100 * abs(float(e[use[it]])) / Uh, "signed_pct_Uh": 100 * float(e[use[it]]) / Uh,
                              "pct_Uh_median_T": 100 * abs(float(e[use[it]])) / Uh2, "t_d": marks[use[it]]}
                kh = N.kappa(s200["fields"], s400["fields"], n2, n4, [Uh] * 3, use, cells=[(0, c)])
                rec["kappa_h"] = {"largest": kh["largest"], "t_d": marks[kh["t_index"]]}
                uh["per_well"].append(rec)
            for v in ("steps_only_101", "steps_only_51"):
                b = max(uh["per_well"], key=lambda r_: r_[v]["pct_Uh"])
                uh[v] = {"largest_pct_Uh": b[v]["pct_Uh"], "well": b["well"], "t_d": b[v]["t_d"],
                         "threshold_pct_Uh": th["L25"]["pct_Uh"]["101_102" if v.endswith("101") else "51_104"]}
                uh[v]["passed"] = uh[v]["largest_pct_Uh"] <= uh[v]["threshold_pct_Uh"]
            uh["kappa_h_largest"] = max(r_["kappa_h"]["largest"] for r_ in uh["per_well"])
            gres["U_h"] = uh
        if gname == "C2":
            d = R[(gname, "fine5_101")]["fields"] - R[(gname, "steps_only_101")]["fields"]
            dl = N.largest(d, marks, Um, use=use, nx=exg.nx, xc=exg.g.xc, yc=exg.g.yc)
            gres["reference_column_check"] = {"difference": dl, "largest_pct_Um": max(x["pct_U"] for x in dl),
                                              "reference_column_error_pct_Um": 4 / 3 * max(x["pct_U"] for x in dl),
                                              "cells_fine5": R[(gname, "fine5_101")]["cells"]}
        res["groups"][gname] = gres
    # thresholds
    if not subset:
        L5 = {}
        for gname in ("C2", "C2_short"):
            for v in ("rule_1_1", "rule_1_05"):
                L5[f"{gname}|{v}"] = res["groups"][gname]["variants"][v]["L5"]
        for v in ("rule_1_1", "rule_1_05"):
            o = res["groups"]["C2b"]["variants"][v]
            L5[f"C2b|{v}"] = {"a": o["L5a_passed"], "a_value_pct_Um": o["largest_pct_Um"],
                              "a_value_pct_Um_C2_units": o["largest_pct_Um_C2_units"],
                              "a_passed_C2_units": o["largest_pct_Um_C2_units"] <= TH18["L5"]["a_pct_Um_all_cells"], "passed": o["L5a_passed"]}
        res["L5"] = L5
        o = res["groups"]["C4"]["variants"]["rule_1_1_restarted"]
        res["L8"] = {"value_pct_Um": o["largest_pct_Um"], "threshold_pct_Um": th["L8"]["pct_Um"],
                     "passed": o["largest_pct_Um"] <= th["L8"]["pct_Um"], "where": o["errors"]}
        res["controls"] = {f"{g}|{v}": {"L5a_value_pct_Um": res["groups"][g]["variants"][v]["largest_pct_Um"],
                                        "fails_L5a": res["groups"][g]["variants"][v]["largest_pct_Um"] > TH18["L5"]["a_pct_Um_all_cells"]}
                           for g, v in (("C2", "daily"), ("C2", "mf20"), ("C2", "M1_mf20"), ("C2_short", "mf20"), ("C2b", "mf20"),
                                        ("C4", "rule_1_1_not_restarted"), ("C4", "mf20"))}
        v = res["groups"]["C2b"]["E_prime_minus_E"]
        k = int(np.argmax([x["pct_U"] for x in v["errors"]]))
        res["L20_C2b"] = {"value_pct_U": v["largest_pct_Um"], "threshold_pct_U": th["L20"]["pct_U"],
                          "passed": v["largest_pct_Um"] <= th["L20"]["pct_U"], "where": v["errors"][k]}
        res["L21"] = {"items": l21, "max_rel": max(x["max_rel"] for x in l21), "threshold": th["L21"]["relative"],
                      "passed": max(x["max_rel"] for x in l21) <= th["L21"]["relative"]}
        res["L25"] = {v: res["groups"]["C2b"]["U_h"][v] for v in ("steps_only_101", "steps_only_51")}
        rc = res["groups"]["C2"]["reference_column_check"]
        res["L26_C2"] = {"value_pct_Um": rc["largest_pct_Um"], "threshold_pct_Um": th["L26"]["pct_U"],
                         "passed": rc["largest_pct_Um"] <= th["L26"]["pct_U"]}
        cnt = {}
        for nm, (n0, f) in (("s200", (200, 1.01)), ("s400", (400, 1.005)), ("s800", (800, 1.0025)), ("101_102", (101, 1.02)),
                            ("51_104", (51, 1.04)), ("26_108", (26, 1.08)), ("11_12", (11, 1.2)), ("201_101", (201, 1.01))):
            cnt[nm] = {"section_1_4": len(X.steps(TMIN, TEND, n0, f, C2.MARKS)),
                       "growth_after_mark": len(N.steps_growth_after_mark(TMIN, TEND, n0, f, C2.MARKS)),
                       "no_output_times": len(X.steps(TMIN, TEND, n0, f, []))}
        res["step_counts_C2_marks"] = cnt
        run.log(f"L5: {[(k, v['passed']) for k, v in L5.items()]}; L8 {res['L8']['value_pct_Um']:.3f}; "
                f"L20 {res['L20_C2b']['value_pct_U']:.4f}; L21 {res['L21']['max_rel']:.2e}; "
                f"L25 {[(v, res['L25'][v]['largest_pct_Uh']) for v in res['L25']]}; L26 {res['L26_C2']['value_pct_Um']:.4f}")
    bal = {"max_relative": max(r["balance_max"] for r in recs), "picard_all": all(r["picard_all"] for r in recs)}
    run.save(res, rows=rows, workers_used=nw, balance=bal, suffix="_repro_subset" if subset else None)
    if not repro:
        st = N.OUT / "step_times.json"
        d = json.loads(st.read_text(encoding="utf-8")) if st.exists() else {}
        d["C"] = {g: {"marks_d": marks_of(g), "sequences": {v: np.cumsum(taus_of(g, v)).tolist() for v in GROUPS[g]["runs"]}}
                  for g in groups}
        d["C"]["note"] = "step ends t_k (d) of every sequence used in r1_reference_c; C4: both periods, restarted where marked"
        st.write_text(json.dumps(X.jsonable(d), indent=1), encoding="utf-8")
        if not res["L21"]["passed"] or not res["L20_C2b"]["passed"]:
            run.log("STOP: L20 or L21 not passed (configs/numbers.json stop_rules)")


if __name__ == "__main__":
    sub = "--repro-subset" in sys.argv
    main(repro="--repro" in sys.argv or sub, subset=sub)
