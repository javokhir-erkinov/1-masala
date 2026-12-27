"""3.1: third run on the 19 problems of the extrapolation stage - ANALYSIS AFTER THE RESULTS (not a test; configs/closing.json).

s*_1 from (51; 1.04) and (101; 1.02), s*_2 from (101; 1.02) and (200; 1.01), reference column; E = 2 s400 - s200,
E' = 2 s800 - s400 where s800 exists (g1_s11, g2_s19 of the extrapolation stage; g1_s20 computed in the queue of the closing stage).
Arrays: results/final/cache/b (read only), results/closing/cache/g1s20; B2, B3 (b1_water_table) and C2b of the reference
stage from results/numbers/cache (b, c), read only. L37 (stop), L39, L40, L41.
Usage: python experiments/closing/a_third_run.py [--l37 | --repro]
"""
import sys
import json
import pickle
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccommon as C  # noqa: E402
import numpy as np  # noqa: E402
import b_blind_fields as B  # noqa: E402
import b1_water_table as B1  # noqa: E402

X, N, F = C.X, C.N, C.F
NAME = "a_third_run"
MARKS = B.MARKS
BJ = F.OUT / "b_blind_fields.json"
CACHE_B = F.CACHE_DIR / "b"


def bkey(g, seed, run, Q=None):
    return B.key_of(dict(group=g, seed=seed, run=run, Q=Q))


def problems():
    P = json.loads(BJ.read_text(encoding="utf-8"))["results"]["problems"]
    Qs = B.rates()
    out = []
    for key, o in P.items():
        g, s = o["group"], o["seed"]
        out.append(dict(key=key, group=g, seed=s, Q=Qs.get(s) if g == 1 else None, stored=o))
    return out


def load_runs(p, runs=("r51", "r101", "s200", "s400")):
    R = {r: pickle.loads((CACHE_B / f"{bkey(p['group'], p['seed'], r, p['Q'])}.pkl").read_bytes()) for r in runs}
    f8 = CACHE_B / f"{bkey(p['group'], p['seed'], 's800', p['Q'])}.pkl"
    g8 = C.cache_path("g1s20", bkey(p["group"], p["seed"], "s800", p["Q"]))
    R["s800"] = pickle.loads(f8.read_bytes()) if f8.exists() else (pickle.loads(g8.read_bytes()) if g8.exists() else None)
    R["s800_source"] = X.rel(f8) if f8.exists() else (X.rel(g8) if g8.exists() else None)
    return R


def seqs():
    return B.step_seq("0.01"), B.step_seq("0.005"), B.step_seq("ref2")


def labeler(seed):
    ex = X.Example(seed)
    return ex, (lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])})


# ------------------------------------------------------------------ L37
def l37():
    t51, t101, _ = seqs()
    rr1 = F.ratio_fine_coarse(t51, t101, MARKS)
    items = []
    for p in problems():
        o = p["stored"]
        if "not_computed" in o:
            continue
        R = load_runs(p, ("r51", "r101", "s200", "s400"))
        U = B.U_of(p["group"])
        E = N.extrapolate(R["s200"]["fields"], R["s400"]["fields"])
        s1 = F.extrapolate(R["r51"]["fields"], R["r101"]["fields"], rr1)
        v = F.largest(s1 - E, MARKS, U)["largest_pct_U"]
        nr = F.ratios(R["r51"]["fields"], R["r101"]["fields"], E, rr1, U, MARKS)["new_ratio"]
        for nm, a, b in (("s_star_steps_only", v, o["errors"]["s_star_steps_only"]["largest_pct_U"]),
                         ("new_ratio", nr, o["ratios_reference_column"]["new_ratio"])):
            items.append({"problem": p["key"], "item": nm, "recomputed": a, "extrapolation_stage": b,
                          "rel": abs(a - b) / max(abs(b), 1e-300)})
    mx = max(i["rel"] for i in items)
    return {"items_n": len(items), "max_rel": mx, "worst": max(items, key=lambda i: i["rel"]),
            "threshold": C.TH["L37"]["relative"], "passed": mx <= C.TH["L37"]["relative"], "items": items}


# ------------------------------------------------------------------ one problem
def block(fields, taus, marks, U, lab, E, Ep=None, thick=None):
    """fields: r51, r101, s200; taus: t51, t101, t200. Errors against Eref (E' if given, else E) and against E."""
    t51, t101, t200 = taus
    rr1 = F.ratio_fine_coarse(t51, t101, marks)
    rr2 = F.ratio_fine_coarse(t101, t200, marks)
    s1 = F.extrapolate(fields["r51"], fields["r101"], rr1)
    s2 = F.extrapolate(fields["r101"], fields["s200"], rr2)
    Eref = Ep if Ep is not None else E
    out = {"reference_used": "E'" if Ep is not None else "E", "ratio_ne_101_over_51": rr1.tolist(),
           "ratio_ne_200_over_101": rr2.tolist()}
    for nm, ref in (("against_ref", Eref), ("against_E", E)):
        out[nm] = {k: F.largest(v - ref, marks, U, label=lab) for k, v in
                   (("steps_101", fields["r101"]), ("steps_200", fields["s200"]), ("s_star_1", s1), ("s_star_2", s2))}
    out["e2_ratio"] = F.ratios(fields["r101"], fields["s200"], Eref, rr2, U, marks, label=lab)
    d12 = F.largest(s1 - s2, marks, U, label=lab)
    out["s1_minus_s2"] = d12
    out["s1_minus_s2_over_s1_error"] = d12["largest_pct_U"] / out["against_ref"]["s_star_1"]["largest_pct_U"]
    if Ep is not None:
        out["E_prime_minus_E"] = F.largest(Ep - E, marks, U, label=lab)
    if thick is not None:
        out["min_thickness_well_cells_m"] = thick
    return out, s1, s2, Eref


def analyze_problem(p):
    t51, t101, t200 = seqs()
    R = load_runs(p)
    U = B.U_of(p["group"])
    ex, lab = labeler(p["seed"])
    E = N.extrapolate(R["s200"]["fields"], R["s400"]["fields"])
    Ep = N.extrapolate(R["s400"]["fields"], R["s800"]["fields"]) if R["s800"] is not None else None
    th = R["s400"]["thickness_wells_m"]
    thick = float(min(np.min(v) for v in th.values())) if th else None
    f = {k: R[k]["fields"] for k in ("r51", "r101", "s200")}
    out, s1, s2, Eref = block(f, (t51, t101, t200), MARKS, U, lab, E, Ep, thick)
    out.update(group=p["group"], seed=p["seed"], U_m=U, s800_source=R["s800_source"])
    wells = []
    if p["group"] == 1:
        for w, ic in enumerate(C.well_cells(ex)):
            r101 = R["r101"]
            wells.append({"problem": p["key"], "well": w + 1, "cell": ic,
                          "min_thickness_m": float(np.min(th[f"w{w + 1}"])),
                          "acceleration_day": C.accel_day(r101["t"], r101["s_obs"][f"w{w + 1}_l1"]),
                          "s_star_1_error_365d_pct_Um": C.pct(s1[-1, 0, ic] - Eref[-1, 0, ic], U[0]),
                          "s_star_2_error_365d_pct_Um": C.pct(s2[-1, 0, ic] - Eref[-1, 0, ic], U[0]),
                          "reference_used": out["reference_used"]})
    return out, wells, (s1, s2, Eref, R, U, ex)


def well_table(p, s1, s2, Eref, R, U, ex, well):
    ic = C.well_cells(ex)[well - 1]
    rows = []
    for i, m in enumerate(MARKS):
        rows.append({"problem": p["key"], "well": well, "t_d": m, "s400_m": float(R["s400"]["fields"][i, 0, ic]),
                     "steps_101_pct_Um": C.pct(R["r101"]["fields"][i, 0, ic] - Eref[i, 0, ic], U[0]),
                     "steps_200_pct_Um": C.pct(R["s200"]["fields"][i, 0, ic] - Eref[i, 0, ic], U[0]),
                     "s_star_1_pct_Um": C.pct(s1[i, 0, ic] - Eref[i, 0, ic], U[0]),
                     "s_star_2_pct_Um": C.pct(s2[i, 0, ic] - Eref[i, 0, ic], U[0])})
    return rows


def extra_cases():
    """B2, B3 (b1_water_table, the reference stage, cache b) and C2b (cache c): s*_1 and s*_2 from existing arrays."""
    out = {}
    g = B1.grid()
    for c in ("B2", "B3"):
        ld = lambda v: pickle.loads((N.CACHE_DIR / "b" / f"{c}_{v}.pkl").read_bytes())["fields"]  # noqa: E731
        f = {"r51": ld("steps_only_51"), "r101": ld("steps_only_101"), "s200": ld("s200")}
        E = N.extrapolate(f["s200"], ld("s400"))
        lab = lambda ic: {"cell_j_i": [ic // g.nx, ic % g.nx]}  # noqa: E731
        o, *_ = block(f, (B1.step_seq("0.01"), B1.step_seq("0.005"), B1.step_seq("ref2")), B1.MARKS, B1.U(c), lab, E)
        out[c] = o
    ld = lambda v: pickle.loads((N.CACHE_DIR / "c" / f"C2b_{v}.pkl").read_bytes())["fields"]  # noqa: E731
    f = {"r51": ld("steps_only_51"), "r101": ld("steps_only_101"), "s200": ld("s200")}
    E = N.extrapolate(f["s200"], ld("s400"))
    Ep = N.extrapolate(ld("s400"), ld("s800"))
    ex, lab = labeler(4)
    Ub = X.U_m(Q=X.EX["wells"]["Q_m3_d"], T_pumped=X.CFG["units"]["T_m_m2_d"][0])
    o, *_ = block(f, seqs(), MARKS, Ub, lab, E, Ep)
    out["C2b"] = o
    return out


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[BJ, F.OUT / "rates_group1.json", Path(B.__file__), Path(B1.__file__)], repro=repro)
    L37 = l37()
    run.log(f"L37: max rel {L37['max_rel']:.3e} over {L37['items_n']} items, passed {L37['passed']}")
    res = {"analysis_after_results_of_extrapolation_stage": True, "L37": L37, "problems": {}, "extra_reference_stage": {}}
    if not L37["passed"]:
        run.log("STOP: L37 not passed")
        run.save(res, workers_used=1)
        return
    wells, wtab, rows = [], [], []
    keep = {}
    for p in problems():
        if "not_computed" in p["stored"]:
            res["problems"][p["key"]] = {"not_computed": p["stored"]["not_computed"]}
            continue
        o, w, k = analyze_problem(p)
        res["problems"][p["key"]] = o
        wells += w
        keep[p["key"]] = (p, k)
        a, e = o["against_ref"], o["e2_ratio"]
        row = dict(problem=p["key"], reference=o["reference_used"], min_thickness_m=o["min_thickness_well_cells_m"])
        for nm in ("steps_101", "steps_200", "s_star_1", "s_star_2"):
            L = a[nm]
            row.update({f"{nm}_pct_Um": L["largest_signed_pct_U"], f"{nm}_aq": L["largest_at"]["aquifer"],
                        f"{nm}_t_d": L["largest_at"]["t_d"], f"{nm}_x_m": L["largest_at"]["x_m"], f"{nm}_y_m": L["largest_at"]["y_m"]})
        row.update(e2_ratio=e["new_ratio"], e2_ratio_min=e["new_ratio_min"], e2_ratio_max=e["new_ratio_max"],
                   s1_minus_s2_pct_Um=o["s1_minus_s2"]["largest_pct_U"], s1_minus_s2_over_s1_error=o["s1_minus_s2_over_s1_error"],
                   s_star_2_against_E_pct_Um=o["against_E"]["s_star_2"]["largest_pct_U"])
        rows.append(row)
    for pk, well in (("g1_s11", 3), ("g1_s20", 4)):
        p, (s1, s2, Eref, R, U, ex) = keep[pk]
        wtab += well_table(p, s1, s2, Eref, R, U, ex, well)
    res["wells_group1"] = wells
    res["well_tables"] = wtab
    res["extra_reference_stage"] = extra_cases()
    # thresholds
    P = res["problems"]
    g20 = P["g1_s20"].get("E_prime_minus_E")
    res["L39"] = {"value_pct_Um": g20["largest_pct_U"] if g20 else None, "where": g20["largest_at"] if g20 else None,
                  "threshold_pct_Um": C.TH["L39"]["pct_Um"],
                  "passed": bool(g20 and g20["largest_pct_U"] <= C.TH["L39"]["pct_Um"])}
    res["L40"] = {}
    for pk in ("g1_s11", "g1_s20"):
        o = P[pk]
        if o["reference_used"] != "E'":
            res["L40"][pk] = {"value": None, "passed": False, "note": "no s800"}
            continue
        v = o["against_ref"]["s_star_2"]["largest_pct_U"] / o["against_ref"]["s_star_1"]["largest_pct_U"]
        res["L40"][pk] = {"value": v, "s_star_2_pct_Um": o["against_ref"]["s_star_2"]["largest_pct_U"],
                          "s_star_1_pct_Um": o["against_ref"]["s_star_1"]["largest_pct_U"],
                          "threshold": C.TH["L40"]["ratio_max"], "passed": v <= C.TH["L40"]["ratio_max"]}
    EpE = {g: max([P[k]["E_prime_minus_E"]["largest_pct_U"] for k in P if "E_prime_minus_E" in P[k] and P[k]["group"] == g]
                  or [None]) if any("E_prime_minus_E" in P[k] and P[k].get("group") == g for k in P) else None for g in (1, 2)}
    res["group_max_E_prime_minus_E_pct_Um"] = EpE
    res["L41"] = {}
    for pk, o in P.items():
        if "not_computed" in o:
            res["L41"][pk] = {"value_pct_Um": None, "verdict": "failed", "note": "not computed"}
            continue
        v = o["against_ref"]["s_star_2"]["largest_pct_U"]
        res["L41"][pk] = {"value_pct_Um": v, "against": o["reference_used"],
                          "value_against_E_pct_Um": o["against_E"]["s_star_2"]["largest_pct_U"],
                          "where": o["against_ref"]["s_star_2"]["largest_at"], "threshold_pct_Um": C.TH["L41"]["pct_Um"],
                          "verdict": C.judge(v, C.TH["L41"]["pct_Um"], o["reference_used"] == "E'", EpE[o["group"]])}
    res["L41_summary"] = {vv: sum(1 for x in res["L41"].values() if x["verdict"] == vv)
                          for vv in ("passed", "failed", "not decided at the reference accuracy")}
    run.log(f"L39 {res['L39']['value_pct_Um']}; L40 {[(k, v.get('value')) for k, v in res['L40'].items()]}; L41 {res['L41_summary']}")
    sfx = "_repro" if repro else ""
    run.save(res, rows=rows, workers_used=1, csv_name=f"third_run{sfx}.csv",
             extra_csv={f"wells_group1{sfx}.csv": wells, f"third_run_wells_g1_s11_g1_s20{sfx}.csv": wtab})


if __name__ == "__main__":
    if "--l37" in sys.argv:
        r = l37()
        print({k: v for k, v in r.items() if k != "items"})
    else:
        main(repro="--repro" in sys.argv)
