"""e1: thick-aquitard example (t6, t10, t12, t18, r2) with the paper's rule (configs/refresh.json runs.e1_thick).

Runs (80 x 40): rule1, rule05, old, mixed and the storage-free model with the same steps; refined(2): rule1, old;
grid study refined(1, 2, 4): M = 16, 29 legacy steps; one no-well run per grid (stationarity of the initial state).
Initial state: steady_state() of the model without wells (as t6/t12). Drawdown s = H0 - H after the no-well check.
Usage: python experiments/refresh/e1_thick.py [--repro]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import numpy as np  # noqa: E402
import multiaquifer as m1  # noqa: E402

NAME = "e1_thick"
R = C.CFG["runs"]["e1_thick"]
S = C.S2D
PROF_T = [1.0, 5.0, 30.0, 120.0, 365.0]
FIELD_T = [30.0, 365.0]
THR = [0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05]
M1 = S["rule1"]["M_thick"]
M05 = S["rule05"]["M_thick"]
MOLD = [S["old"]["M"]] * 2
MG = [C.GEN["plan_grid"]["cheap_setting_365"]["M"]] * 2


def specs():
    out = []
    for nm, M, st in (("rule1", M1, "rule1"), ("rule05", M05, "rule05"), ("old", MOLD, "old"), ("mixed", M05, "rule1")):
        out.append(dict(name=nm, n=1, M=M, steps=st))
    for st in ("rule1", "rule05", "old"):
        out.append(dict(name=f"{st}_none", n=1, M=None, steps=st))
    for st, M in (("rule1", M1), ("old", MOLD)):
        out.append(dict(name=f"ref2_{st}", n=2, M=M, steps=st))
        out.append(dict(name=f"ref2_{st}_none", n=2, M=None, steps=st))
    for n in (1, 2, 4):
        out.append(dict(name=f"grid_n{n}", n=n, M=MG, steps="grid29"))
        out.append(dict(name=f"grid_n{n}_none", n=n, M=None, steps="grid29"))
    out.append(dict(name="nowell_n1", n=1, M=M1, steps="rule1", wells=False))
    for n in (2, 4):
        out.append(dict(name=f"nowell_n{n}", n=n, M=MG, steps="grid29", wells=False))
    return out


REPRO = ["rule1", "rule1_none", "old", "old_none", "grid_n1", "grid_n1_none", "grid_n2", "grid_n2_none"]


def job(spec):
    t0 = time.time()
    case = C.Case("thick", spec["n"])
    M = spec["M"]
    base = case.base(M)
    H0 = m1.Solver(m1.Model(case.g, **base)).steady_state(case.guess())
    wells = spec.get("wells", True)
    model = m1.Model(case.g, well_list=case.wells() if wells else [], **base)
    y = m1.Solver(model)
    if M:
        y._aquitard_initial(H0)
    u_init = [None if u is None else u.copy() for u in y.u]
    taus = C.setting_steps(spec["steps"])
    obs = {f"{p}_l{k + 1}": [(k, c) for c in case.flat(*C.POINTS[p])] for p in C.POINTS for k in range(3)}
    cols = {f"aq{k + 1}_{p}": (k, case.flat(*C.POINTS[p])) for p in ("window", "well_762") for k in range(2)}
    r = C.march(y, H0, taus, obs=obs, flux=cols, prof=cols if M else None, prof_times=PROF_T, field_times=FIELD_T)
    E_pre, W_pre = C.pre_pumping_rates(model, y, H0)
    out = dict(spec=spec, n_steps=len(taus), t=r["t"], balance_max=r["balance_max"], picard_all=r["picard_all"],
               iter_max=r["iter_max"], E_pre_m3_d=E_pre, W_pre_m3_d=W_pre, B_pre_m3_d=E_pre - W_pre,
               n_e=C.n_e_table(taus, C.MARKS_2D), tc_max_d=case.tc_max)
    obs_arr = r["obs"]
    if wells:
        out["s"] = {nm: (obs_arr[0, i] - obs_arr[:, i]) for i, nm in enumerate(r["obs_names"])}
        out["flux"] = {nm: {"q_top": r["flux"][:, i, 0], "q_bot": r["flux"][:, i, 1]}
                       for i, nm in enumerate(r["flux_names"])}
        out["budget"] = {q: [b[q] for b in r["bals"]] for q in ("t", "dV_aquifer", "dV_aquitard", "W", "E", "Q",
                                                                  "boundary", "iter")}
        src = C.sources(r["bals"], E_pre, E_pre - W_pre)
        out["sources"] = {"share_at_1d": src["share_at_1d"], "cumulative": src["cumulative"], "annual": src["annual"],
                          "rate_share": src["rate_share"]}
        if M:
            out["profiles"] = {}
            for nm, (k, cc) in cols.items():
                ui = np.mean(u_init[k][:, cc], axis=1)
                out["profiles"][nm] = {str(tt): (ui - np.array(r["profiles"][tt][nm])).tolist() for tt in PROF_T}
                out["profiles"][nm]["zeta_over_b"] = ((np.arange(M[k]) + 0.5) / M[k]).tolist()
        out["fields"] = {str(tt): [(H0[k] - r["fields"][tt][k]).reshape(case.ny, case.nx) for k in range(3)]
                         for tt in FIELD_T}
        out["grid"] = dict(nx=case.nx, ny=case.ny, xc=case.g.xc, yc=case.g.yc)
    else:
        drift = max(float(np.max(np.abs(r["H"][k] - np.asarray(H0[k]).ravel()))) for k in range(3))
        out["no_well_max_change_m"] = drift
        out["no_well_obs_max_change_m"] = float(np.max(np.abs(obs_arr - obs_arr[0])))
    out["wall_s"] = round(time.time() - t0, 1)
    C.log(NAME, f"done {spec['name']} n={spec['n']} steps={len(taus)} {out['wall_s']} s balance={r['balance_max']:.2e}")
    return out


# ------------------------------------------------------------------ post-processing
def max_rel(t, s, s0, t_min=0.0, frac=0.05):
    t, s, s0 = map(np.asarray, (t, s, s0))
    m = (s > frac * s.max()) & (t >= t_min * (1 - 1e-12))
    if not m.any():
        return None
    e = np.abs(s[m] - s0[m]) / s[m]
    k = int(np.argmax(e))
    return {"max_rel": float(e[k]), "t_d": float(t[m][k]), "signed": float((s[m][k] - s0[m][k]) / s[m][k])}


def pair(a, b):
    """Comparison of a storage run a with the storage-free run b on the same steps."""
    t = np.asarray(a["t"])
    assert np.allclose(t, b["t"])
    out = {"aquifer2": {}, "times": {}, "s365_cm": {}, "s_marks_m": {}}
    for p in ("mid", "well_762", "well_1262", "window", "west"):
        out["aquifer2"][p] = {"all_t": max_rel(t, a["s"][f"{p}_l2"], b["s"][f"{p}_l2"]),
                              "t_ge_1d": max_rel(t, a["s"][f"{p}_l2"], b["s"][f"{p}_l2"], t_min=1.0)}
        sa, sb = np.asarray(a["s"][f"{p}_l1"]), np.asarray(b["s"][f"{p}_l1"])
        out["times"][p] = {}
        for d in THR:
            ta, tb = C.reach_time(t, sa, d), C.reach_time(t, sb, d)
            out["times"][p][f"{d * 1000:g}mm"] = {"with": ta, "without": tb,
                                                  "ratio": ta / tb if (ta and tb) else None,
                                                  "delay_d": ta - tb if (ta and tb) else None}
        out["s365_cm"][p] = {"with": 100 * float(sa[-1]), "without": 100 * float(sb[-1])}
        out["s_marks_m"][p] = {f"l{k + 1}": {"with": C.at_marks(t, a["s"][f"{p}_l{k + 1}"], C.MARKS_2D),
                                             "without": C.at_marks(t, b["s"][f"{p}_l{k + 1}"], C.MARKS_2D)}
                               for k in range(3)}
    fa, fb = a["fields"]["365.0"][0], b["fields"]["365.0"][0]
    d = np.asarray(fb) - np.asarray(fa)
    j, i = np.unravel_index(int(np.argmax(d)), d.shape)
    out["water_table_365_difference_max_cm"] = 100 * float(d[j, i])
    out["water_table_365_difference_xy_m"] = [float(a["grid"]["xc"][i]), float(a["grid"]["yc"][j])]
    out["water_table_365_max_cm"] = {"with": 100 * float(np.max(fa)), "without": 100 * float(np.max(fb))}
    return out


def strip(r):
    """Run record for JSON (fields to NPZ)."""
    return {k: v for k, v in r.items() if k not in ("fields", "grid")}


def p8(res):
    """P8 (configs/refresh.json thresholds.P8): rule1 vs rule05 at t >= 1 d; control old."""
    th = C.CFG["thresholds"]["P8"]
    a, b = res["runs"]["rule1"], res["runs"]["rule05"]
    pa, pb, po = res["pairs"]["rule1"], res["pairs"]["rule05"], res["pairs"]["old"]
    out = {}
    da = []
    for p in C.POINTS:
        va = np.array(C.at_marks(a["t"], a["s"][f"{p}_l1"], C.MARKS_2D))
        vb = np.array(C.at_marks(b["t"], b["s"][f"{p}_l1"], C.MARKS_2D))
        da.append(float(np.max(np.abs(va - vb))))
    out["a_water_table_max_mm"] = 1000 * max(da)
    out["a_passed"] = out["a_water_table_max_mm"] <= th["a_water_table_mm"]
    db = []
    for p in pa["times"]:
        for d in pa["times"][p]:
            for mdl in ("with", "without"):
                x, y = pa["times"][p][d][mdl], pb["times"][p][d][mdl]
                if x and y:
                    db.append(abs(x - y) / y)
    out["b_times_max_pct"] = 100 * max(db)
    out["b_passed"] = out["b_times_max_pct"] <= th["b_times_pct"]
    dc = []
    for p in C.POINTS:
        va = np.array(C.at_marks(a["t"], a["s"][f"{p}_l2"], C.MARKS_2D))
        vb = np.array(C.at_marks(b["t"], b["s"][f"{p}_l2"], C.MARKS_2D))
        m = vb > 0.05 * vb.max()
        dc.append(float(np.max(np.abs(va[m] - vb[m]) / vb[m])))
    out["c_aquifer2_max_pct"] = 100 * max(dc)
    out["c_passed"] = out["c_aquifer2_max_pct"] <= th["c_aquifer2_pct"]

    def dvals(pp, run):
        v = [100 * pp["aquifer2"][p]["t_ge_1d"]["max_rel"] for p in ("mid", "well_762", "well_1262", "window", "west")
             if pp["aquifer2"][p]["t_ge_1d"]]
        v += [100 * run["sources"]["share_at_1d"][k] for k in sorted(run["sources"]["share_at_1d"])]
        for w in ("0_1d", "0_30d", "0_365d"):
            v += [100 * run["sources"]["cumulative"][w][k] for k in ("aquitards", "aquifers", "boundaries",
                                                                   "evaporation_reduction")]
        return np.array(v)
    out["d_max_pp"] = float(np.max(np.abs(dvals(pa, a) - dvals(pb, b))))
    out["d_passed"] = out["d_max_pp"] <= th["d_difference_and_shares_pp"]
    out["control_old_d_max_pp"] = float(np.max(np.abs(dvals(po, res["runs"]["old"]) - dvals(pb, b))))
    out["control_old_fails_d"] = out["control_old_d_max_pp"] > th["d_difference_and_shares_pp"]
    t = np.asarray(b["t"])
    e_rows = {}
    for p in ("mid", "well_762", "well_1262", "window", "west"):
        s, s0 = np.asarray(b["s"][f"{p}_l2"]), np.asarray(res["runs"]["rule05_none"]["s"][f"{p}_l2"])
        m = s > 0.05 * s.max()
        e = np.where(m, np.abs(s - s0) / np.where(m, s, 1.0), 0.0)
        early = e[(t >= 0.5 - 1e-12) & (t < 1.0 - 1e-12)]
        late = e[t >= 1.0 - 1e-12]
        e_rows[p] = {"max_0.5_1d": float(early.max()) if early.size else None, "max_ge_1d": float(late.max()),
                     "passed": bool((early.max() if early.size else 0.0) <= late.max())}
    out["e"] = e_rows
    out["e_passed"] = all(v["passed"] for v in e_rows.values())
    out["passed_all"] = all(out[k] for k in ("a_passed", "b_passed", "c_passed", "d_passed", "e_passed")) and \
        out["control_old_fails_d"]
    return out


def uncertainty(res):
    """u_ct = |rule05 - rule1|; u_xy from the grid study (365 d: n = 1, 2, 4) and from old n = 1, 2 (times,
    shares, annual quantities, p = 1.4). Printed values from rule05."""
    P = res["pairs"]
    out = {}
    # 365 d water-table drawdown at the points, both models
    for p in C.POINTS:
        for mdl in ("with", "without"):
            v05 = P["rule05"]["s365_cm"][p][mdl]
            v1 = P["rule1"]["s365_cm"][p][mdl]
            g = [P[f"grid_n{n}"]["s365_cm"][p][mdl] for n in (1, 2, 4)]
            ux = C.u_xy(g)
            uct = abs(v05 - v1)
            u = uct + ux["u_xy"]
            out[f"s365_cm|{p}|{mdl}"] = {"value": v05, "rule1": v1, "u_ct": uct, "u_xy": ux, "u_num": u,
                                         "print_value": C.print_value(v05, u)}
    # threshold times and shares
    for p in C.POINTS:
        for d in P["rule05"]["times"][p]:
            for mdl in ("with", "without"):
                v05, v1 = P["rule05"]["times"][p][d][mdl], P["rule1"]["times"][p][d][mdl]
                g = [P["old"]["times"][p][d][mdl], P["ref2_old"]["times"][p][d][mdl]]
                if None in (v05, v1) or None in g:
                    out[f"t_{d}|{p}|{mdl}"] = {"value": v05, "rule1": v1, "note": "not reached in one setting"}
                    continue
                ux = C.u_xy(g)
                uct = abs(v05 - v1)
                out[f"t_{d}|{p}|{mdl}"] = {"value": v05, "rule1": v1, "u_ct": uct, "u_xy": ux, "u_num": uct + ux["u_xy"],
                                           "print_value": C.print_value(v05, uct + ux["u_xy"])}
    for w in ("0_1d", "0_30d", "0_365d"):
        for k in ("aquitards", "aquifers", "boundaries", "evaporation_reduction"):
            v05 = 100 * res["runs"]["rule05"]["sources"]["cumulative"][w][k]
            v1 = 100 * res["runs"]["rule1"]["sources"]["cumulative"][w][k]
            g = [100 * res["runs"]["old"]["sources"]["cumulative"][w][k],
                 100 * res["runs"]["ref2_old"]["sources"]["cumulative"][w][k]]
            ux = C.u_xy(g)
            uct = abs(v05 - v1)
            out[f"share_pct|{w}|{k}"] = {"value": v05, "rule1": v1, "u_ct": uct, "u_xy": ux, "u_num": uct + ux["u_xy"],
                                         "print_value": C.print_value(v05, uct + ux["u_xy"])}
    for q in ("evaporation_reduction_m3", "Q_total_m3"):
        v05 = res["runs"]["rule05"]["sources"]["annual"][q]
        v1 = res["runs"]["rule1"]["sources"]["annual"][q]
        g = [res["runs"]["old"]["sources"]["annual"][q], res["runs"]["ref2_old"]["sources"]["annual"][q]]
        ux = C.u_xy(g)
        uct = abs(v05 - v1)
        out[f"annual|{q}"] = {"value": v05, "rule1": v1, "u_ct": uct, "u_xy": ux, "u_num": uct + ux["u_xy"],
                              "print_value": C.print_value(v05, uct + ux["u_xy"])}
    # largest model difference in aquifer 2 at mid
    for p in ("mid", "well_1262", "window", "west"):
        v05 = 100 * P["rule05"]["aquifer2"][p]["t_ge_1d"]["max_rel"]
        v1 = 100 * P["rule1"]["aquifer2"][p]["t_ge_1d"]["max_rel"]
        g = [100 * P["old"]["aquifer2"][p]["all_t"]["max_rel"], 100 * P["ref2_old"]["aquifer2"][p]["all_t"]["max_rel"]]
        ux = C.u_xy(g)
        uct = abs(v05 - v1)
        out[f"aquifer2_maxrel_pct|{p}"] = {"value": v05, "rule1": v1, "u_ct": uct, "u_xy": ux,
                                          "u_num": uct + ux["u_xy"], "print_value": C.print_value(v05, uct + ux["u_xy"])}
    # rule1 on refined(2) against old on refined(2): u_xy nearly the same
    cmpx = {}
    for p in C.POINTS:
        a = abs(P["rule1"]["s365_cm"][p]["with"] - P["ref2_rule1"]["s365_cm"][p]["with"])
        b = abs(P["old"]["s365_cm"][p]["with"] - P["ref2_old"]["s365_cm"][p]["with"])
        cmpx[p] = {"rule1_n1_minus_n2_cm": a, "old_n1_minus_n2_cm": b}
    out["u_xy_rule1_vs_old_check"] = cmpx
    return out


def old_new(res):
    rows = []
    P = res["pairs"]
    f6, f12, fr2, f18 = ("results/json/t6_thick_aquitard.json", "results/json/t12_water_table_delay.json",
                         "results/revision/r2_convergence_thick.json", "results/json/t18_balance.json")
    nm12 = {"window": "window", "well_762": "well_762", "well_1262": "well_1262", "west": "edge"}
    for p, q in nm12.items():
        for mdl, ok in (("with", "with_storage"), ("without", "no_storage")):
            o = C.old_value(f12, ["points", q, f"s_365_{ok}_m"])
            rows.append(C.on_row(f"s365_cm|{p}|{mdl}", 100 * o, f12, f"points.{q}.s_365_{ok}_m x100",
                                 P["rule05"]["s365_cm"][p][mdl], f"results/refresh/{NAME}.json",
                                 f"pairs.rule05.s365_cm.{p}.{mdl}", "aquitard columns and time step (M 16 -> 106/281)"))
            o = C.old_value(f12, ["points", q, f"t_1cm_{ok}"])
            rows.append(C.on_row(f"t_1cm|{p}|{mdl}", o, f12, f"points.{q}.t_1cm_{ok}",
                                 P["rule05"]["times"][p]["10mm"][mdl], f"results/refresh/{NAME}.json",
                                 f"pairs.rule05.times.{p}.10mm.{mdl}", "aquitard columns and time step"))
            o = C.old_value(f12, ["points", q, f"t_1mm_{ok}"])
            rows.append(C.on_row(f"t_1mm|{p}|{mdl}", o, f12, f"points.{q}.t_1mm_{ok}",
                                 P["rule05"]["times"][p]["1mm"][mdl], f"results/refresh/{NAME}.json",
                                 f"pairs.rule05.times.{p}.1mm.{mdl}", "aquitard columns and time step"))
    o = C.old_value(f6, ["aquifer 2 (20,40)", "max_rel_diff"])
    rows.append(C.on_row("aquifer2_maxrel|mid", o, f6, "aquifer 2 (20,40).max_rel_diff",
                         P["rule05"]["aquifer2"]["mid"]["t_ge_1d"]["max_rel"], f"results/refresh/{NAME}.json",
                         "pairs.rule05.aquifer2.mid.t_ge_1d.max_rel", "aquitard columns (M 16 -> 106/281), time step; old over all t"))
    o = C.old_value(f6, ["aquifer 2 (20,30)", "max_rel_diff"])
    rows.append(C.on_row("aquifer2_maxrel|well_762", o, f6, "aquifer 2 (20,30).max_rel_diff",
                         P["rule05"]["aquifer2"]["well_762"]["t_ge_1d"]["max_rel"], f"results/refresh/{NAME}.json",
                         "pairs.rule05.aquifer2.well_762.t_ge_1d.max_rel", "aquitard columns and time step; pumped 25 m cell"))
    o = C.old_value(f6, ["aquifer 2 (20,40)", "max_rel_diff"])
    rows.append(C.on_row("aquifer2_maxrel|mid|old_setting", o, f6, "aquifer 2 (20,40).max_rel_diff",
                         P["old"]["aquifer2"]["mid"]["all_t"]["max_rel"], f"results/refresh/{NAME}.json",
                         "pairs.old.aquifer2.mid.all_t.max_rel", "same setting: must agree (code)"))
    o = C.old_value(f6, ["with_storage", "aquitard_share"])
    rows.append(C.on_row("annual_aquitard_share", o, f6, "with_storage.aquitard_share",
                         res["runs"]["rule05"]["sources"]["cumulative"]["0_365d"]["aquitards"],
                         f"results/refresh/{NAME}.json", "runs.rule05.sources.cumulative.0_365d.aquitards",
                         "aquitard columns and time step"))
    try:
        o = C.old_value(fr2, ["results", "runs", "M_M16", "e_annual_boundaries"])
        rows.append(C.on_row("annual_boundary_share", o, fr2, "results.runs.M_M16.e_annual_boundaries",
                             res["runs"]["rule05"]["sources"]["cumulative"]["0_365d"]["boundaries"],
                             f"results/refresh/{NAME}.json", "runs.rule05.sources.cumulative.0_365d.boundaries",
                             "aquitard columns and time step"))
        o = C.old_value(fr2, ["results", "runs", "M_M16", "e_annual_E_total_m3"])
        rows.append(C.on_row("annual_E_total_m3", o, fr2, "results.runs.M_M16.e_annual_E_total_m3",
                             res["runs"]["rule05"]["sources"]["annual"]["E_total_m3"], f"results/refresh/{NAME}.json",
                             "runs.rule05.sources.annual.E_total_m3", "aquitard columns and time step"))
        o = C.old_value(fr2, ["results", "runs", "grid_160x80_M16", "table6", "window", "s365_with_cm"])
        rows.append(C.on_row("s365_cm|window|refined2_M16", o, fr2,
                             "results.runs.grid_160x80_M16.table6.window.s365_with_cm (rcommon.Case(refine=2))",
                             P["grid_n2"]["s365_cm"]["window"]["with"], f"results/refresh/{NAME}.json",
                             "pairs.grid_n2.s365_cm.window.with",
                             "plan grid definition: r2 moved the fixed-head line (Case(refine=2)); refined() keeps it"))
    except (KeyError, FileNotFoundError):
        pass
    return rows


def main(repro=False):
    run = C.Run(__file__, NAME, repro=repro)
    sp = specs()
    if repro:
        sp = [s for s in sp if s["name"] in REPRO]
    nw, info = C.workers()
    C.log(NAME, f"{len(sp)} runs, workers {nw} {info}")
    order = sorted(sp, key=lambda s: -(s["n"] ** 2) * (1 + (s["M"] is not None) * (sum(s["M"]) if s["M"] else 0) / 50))
    recs = C.parallel(job, order, nw)
    runs = {r["spec"]["name"]: r for r in recs}
    res = {"runs": {k: strip(v) for k, v in runs.items()}, "pairs": {}}
    for nm in runs:
        if nm.endswith("_none") or nm.startswith("nowell"):
            continue
        partner = f"{nm}_none" if f"{nm}_none" in runs else ("rule1_none" if nm == "mixed" else None)
        if partner:
            res["pairs"][nm] = pair(runs[nm], runs[partner])
    res["no_well"] = {k: {"max_change_m": v["no_well_max_change_m"], "obs_max_change_m": v["no_well_obs_max_change_m"],
                          "stationary_1e-8": v["no_well_max_change_m"] <= 1e-8}
                      for k, v in runs.items() if k.startswith("nowell")}
    npz = {}
    for k, v in runs.items():
        if "fields" in v:
            for tt, fl in v["fields"].items():
                for L in range(3):
                    npz[f"{k}|t{tt}|l{L + 1}"] = np.asarray(fl[L])
            npz[f"{k}|xc"] = np.asarray(v["grid"]["xc"])
            npz[f"{k}|yc"] = np.asarray(v["grid"]["yc"])
    if not repro:
        res["P8"] = p8(res)
        res["uncertainty"] = uncertainty(res)
        res["mixed_vs_rule1_vs_rule05"] = {
            p: {"rule1": res["pairs"]["rule1"]["aquifer2"][p]["t_ge_1d"], "mixed": res["pairs"]["mixed"]["aquifer2"][p]["t_ge_1d"],
                "rule05": res["pairs"]["rule05"]["aquifer2"][p]["t_ge_1d"]} for p in ("mid", "well_1262", "window", "west")}
        C.old_new_rows(NAME, old_new(res))
    bal = {"max_relative": max(v["balance_max"] for v in runs.values()),
           "picard_all_converged": all(v["picard_all"] for v in runs.values()),
           "per_run": {k: v["balance_max"] for k, v in runs.items()}}
    run.save(res, balance=bal, npz=npz)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
