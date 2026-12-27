"""v1 (replaces t1, r5): the finite-volume code itself against Theis, Hantush-Jacob and the three-aquifer problem.

Reference of the three-aquifer problem: fixed Talbot of experiments/bounds/core.py (24 and 28 nodes, v_ref.py),
Stehfest 12 of multiaquifer/analytical.py beside it. Points: cell centres nearest to r = 10, 30, 100 m on each grid, the
reference at the true r of that centre. Settings: configs/refresh.json runs.v1_analytic.
P1b: e_xy = 4/3 (e(rule) - e(rule_fine)), each error at its own r; e_ct = e(rule) - e_xy.
Usage: python experiments/refresh/v1_analytic.py [--repro]
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402
import multiaquifer as m1  # noqa: E402
from multiaquifer import analytical  # noqa: E402
import r5_fv_analytic as R5  # noqa: E402
import v_ref  # noqa: E402

NAME = "v1_analytic"
RCFG = C.CFG["runs"][NAME]
EXT = C.EX["three_aquifer_t1"]
TH, HJ = C.EX["theis"], C.EX["hantush_jacob"]
MARKS = [float(x) for x in EXT["times_d"]]
RADII = [float(x) for x in EXT["radii_m"]]
T, S = EXT["T"], EXT["S"]
KV, BQ, SS = EXT["Kv"], EXT["bq_m"], EXT["Ss_1_m"]
Q = EXT["Q_m3_d"]
JP = EXT["pumped_aquifer"] - 1
T_END = MARKS[-1]


def grid_of(name):
    gk = "grid_fine" if name == "rule_fine" else "grid"
    G = EXT[gk]
    q = float(np.sqrt(1.15)) if G["growth"] == "sqrt(1.15)" else float(G["growth"])
    return R5.grid(G["L_m"], G["d0_m"], q)        # (g, c, obs)


def taus_of(name):
    s = RCFG["settings"]["rule" if name == "rule_fine" else name]
    if name == "old":
        L = s["legacy_steps"]
        return C.legacy_steps(L["tau0"], L["f"], L["tau_max"], T_END)
    st = s["steps"]
    return C.steps(s["t_min_d"], T_END, st["n0"], st["f"], MARKS, st["tau_max"])


def M_of(name):
    return list(RCFG["settings"]["rule" if name == "rule_fine" else name]["M"])


def job(spec):
    prob, name = spec
    g, c, obs_i = grid_of(name)
    taus = taus_of(name)
    if prob == "t1":
        M = M_of(name)
        mo = m1.Model(g, N=3, K=[t / EXT["b_m"] for t in T], b=[EXT["b_m"]] * 3, S=S, unconfined=False, Kv=KV, bq=BQ,
                      Ss=SS, M=M, well_list=[m1.Well(JP, c, c, Q)])
        obs = {f"a{k + 1}_r{int(r)}": [(k, c * g.nx + i)] for k in range(3) for r, i in zip(RADII, obs_i)}
        H0 = [np.zeros(g.nc)] * 3
    elif prob == "theis":                          # as r5 run_theis (second layer inactive)
        b = 10.0
        mo = m1.Model(g, N=2, K=[TH["T"] / b, 1.0], b=[b, 1.0], S=[TH["S"], 1e-4], unconfined=False,
                      active=[True, False], M=[0], well_list=[m1.Well(0, c, c, TH["Q"])])
        obs = {f"r{int(r)}": [(0, c * g.nx + i)] for r, i in zip(RADII, obs_i)}
        H0 = [np.zeros(g.nc)] * 2
    else:                                          # as r5 run_hj (upper layer fixed head, aquitard M = 0)
        b = 10.0
        mo = m1.Model(g, N=2, K=[1.0, HJ["T"] / b], b=[1.0, b], S=[1e-4, HJ["S"]], unconfined=False,
                      Kv=[2.0 / HJ["c_d"]], bq=[2.0], Ss=[0.0], M=[0], hD=[0.0, np.nan],
                      well_list=[m1.Well(1, c, c, HJ["Q"])])
        obs = {f"r{int(r)}": [(1, c * g.nx + i)] for r, i in zip(RADII, obs_i)}
        H0 = [np.zeros(g.nc)] * 2
    y = m1.Solver(mo)
    r = C.march(y, H0, taus, obs=obs)
    radii = [float(g.xc[i] - g.xc[c]) for i in obs_i]
    return dict(prob=prob, name=name, nx=g.nx, t=r["t"], s=-r["obs"], obs_names=r["obs_names"], taus=taus,
                radii=radii, balance_max=r["balance_max"], picard_all=r["picard_all"], iter_max=r["iter_max"],
                n_steps=len(taus), M=(M_of(name) if prob == "t1" else [0]))


def eps_bound(M, t):
    """0.0613 eps_j / t, eps_j = (b'_j/M_j)^2 S's_j / K'_j (column bound of the rule at time t)."""
    return [C.C_RULE * (BQ[k] / M[k]) ** 2 * SS[k] / KV[k] / t for k in range(2)]


def t1_post(r):
    t = r["t"][1:]
    s = r["s"][1:]
    name = r["name"]
    t_min = RCFG["settings"]["old"]["window_t_min_d"] if name == "old" else RCFG["settings"][name if name != "rule_fine" else "rule"]["t_min_d"]
    out = {"nx": r["nx"], "M": r["M"], "n_steps": r["n_steps"], "balance_max": r["balance_max"],
           "picard_all": r["picard_all"], "iter_max": r["iter_max"], "n_e_at_marks": C.n_e_table(r["taus"], MARKS),
           "points": []}
    refs = {}
    for n_r, rr in enumerate(r["radii"]):
        s28 = v_ref.three_aquifer(rr, t, 28)
        s24 = v_ref.three_aquifer(rr, t, 24)
        qv = [0.0, 0.0, 0.0]
        qv[JP] = Q
        sst = analytical.multi_aquifer(rr, t, T, S, KV, BQ, SS, qv)
        refs[rr] = s28
        for k in range(3):
            col = r["obs_names"].index(f"a{k + 1}_r{int(RADII[n_r])}")
            U = C.U_ij(Q, T[k], T[JP])
            m = C.measures(t, s[:, col], s28[:, k], U, t_min)
            ta = m["t_at_max_abs_e_d"]
            ne = C.n_e_table(r["taus"], [ta])[0]
            p = {"aquifer": k + 1, "r_m": rr, "window_t_min_d": t_min, **m,
                 "n_e_at_t_max": ne["n_e"], "c_tau_at_t_max": ne["c_tau"],
                 "column_bound_0613_eps_over_t": eps_bound(r["M"], ta) if r["M"][0] else None,
                 "talbot_24_vs_28_max_rel": float(np.max(np.abs(s24[:, k] - s28[:, k])) / np.max(s28[:, k])),
                 "stehfest12_vs_talbot28_max_rel": float(np.max(np.abs(sst[:, k] - s28[:, k])) / np.max(s28[:, k]))}
            if name == "old":
                p["window_0p01"] = C.measures(t, s[:, col], s28[:, k], U, 0.01)
            out["points"].append(p)
    return out, refs


def single_post(r):
    t = r["t"][1:]
    s = r["s"][1:]
    P = TH if r["prob"] == "theis" else HJ
    U = P["Q"] / (4 * np.pi * P["T"])
    t_min = RCFG["settings"]["old"]["window_t_min_d"] if r["name"] == "old" else RCFG["settings"]["rule"]["t_min_d"]
    out = {"nx": r["nx"], "n_steps": r["n_steps"], "balance_max": r["balance_max"], "picard_all": r["picard_all"],
           "iter_max": r["iter_max"], "points": []}
    r["ref"] = []                                   # reference series for the NPZ (figure)
    for n_r, rr in enumerate(r["radii"]):
        if r["prob"] == "theis":
            se = analytical.theis(rr, t, P["T"], P["S"], P["Q"])
        else:
            se = analytical.hantush_jacob(rr, t, P["T"], P["S"], P["Q"], P["c_d"])
        r["ref"].append(np.asarray(se, float))
        m = C.measures(t, s[:, n_r], se, U, t_min)
        ne = C.n_e_table(r["taus"], [m["t_at_max_abs_e_d"]])[0]
        p = {"r_m": rr, "window_t_min_d": t_min, **m, "n_e_at_t_max": ne["n_e"], "c_tau_at_t_max": ne["c_tau"]}
        if r["name"] == "old":
            p["window_0p01"] = C.measures(t, s[:, n_r], se, U, 0.01)
        out["points"].append(p)
    return out


def p1b(runs, refs):
    """e_xy = 4/3 (e(rule) - e(rule_fine)); e_ct = e(rule) - e_xy; rule_1pct: same e_xy at the output times."""
    a, b, c1 = runs["rule"], runs["rule_fine"], runs["rule_1pct"]
    assert np.allclose(a["t"], b["t"])
    t = a["t"][1:]
    win = t >= RCFG["settings"]["rule"]["t_min_d"] * (1 - 1e-12)
    mk_a = [int(np.argmin(abs(t - m))) for m in MARKS]
    t1 = c1["t"][1:]
    mk_c = [int(np.argmin(abs(t1 - m))) for m in MARKS]
    out = {"definition": RCFG["P1b"], "points": []}
    worst = {"rule": (0, None), "rule_1pct": (0, None), "rule_total": (0, None)}
    for n_r in range(3):
        ra, rb = a["radii"][n_r], b["radii"][n_r]
        refa, refb = refs["rule"][ra], refs["rule_fine"][rb]
        refc = refs["rule_1pct"][c1["radii"][n_r]]
        for k in range(3):
            nm = f"a{k + 1}_r{int(RADII[n_r])}"
            U = C.U_ij(Q, T[k], T[JP])
            ea = a["s"][1:, a["obs_names"].index(nm)] - refa[:, k]
            eb = b["s"][1:, b["obs_names"].index(nm)] - refb[:, k]
            exy = 4.0 / 3.0 * (ea - eb)
            ect = ea - exy
            ec = c1["s"][1:, c1["obs_names"].index(nm)] - refc[:, k]
            ect_c = ec[mk_c] - exy[mk_a]
            i1 = int(np.argmax(np.abs(ect[win])))
            i0 = int(np.argmax(np.abs(ea[win])))
            i2 = int(np.argmax(np.abs(ect_c)))
            p = {"aquifer": k + 1, "r_rule_m": ra, "r_rule_fine_m": rb, "U_m": U,
                 "rule_total_max_pct_U": float(abs(ea[win][i0]) / U * 100), "rule_total_t_d": float(t[win][i0]),
                 "rule_total_signed_pct_U": float(ea[win][i0] / U * 100),
                 "e_xy_at_t_max_m": float(exy[win][i1]),
                 "rule_e_ct_max_pct_U": float(abs(ect[win][i1]) / U * 100), "rule_e_ct_t_d": float(t[win][i1]),
                 "rule_e_ct_signed_pct_U": float(ect[win][i1] / U * 100),
                 "rule_1pct_total_at_marks_max_pct_U": float(np.max(np.abs(ec[mk_c])) / U * 100),
                 "rule_1pct_e_ct_max_pct_U": float(abs(ect_c[i2]) / U * 100), "rule_1pct_e_ct_t_d": MARKS[i2],
                 "rule_1pct_e_ct_signed_pct_U": float(ect_c[i2] / U * 100),
                 "rule_e_ct_at_marks_pct_U": (ect[mk_a] / U * 100).tolist(),
                 "rule_1pct_e_ct_at_marks_pct_U": (ect_c / U * 100).tolist(),
                 "e_xy_at_marks_pct_U": (exy[mk_a] / U * 100).tolist()}
            out["points"].append(p)
            for key, val in (("rule", p["rule_e_ct_max_pct_U"]), ("rule_1pct", p["rule_1pct_e_ct_max_pct_U"]),
                             ("rule_total", p["rule_total_max_pct_U"])):
                if val > worst[key][0]:
                    worst[key] = (val, f"aquifer {k + 1}, r = {RADII[n_r]:g} m")
    th = C.CFG["thresholds"]["P1b"]
    out["max"] = {k: {"value_pct_U": v[0], "where": v[1]} for k, v in worst.items()}
    out["P1b_rule_passed"] = bool(worst["rule"][0] <= th["rule_pct"])
    out["P1b_rule_1pct_passed"] = bool(worst["rule_1pct"][0] <= th["rule_1pct_pct"])
    return out


def _match(points, r, aq=None):
    """Index of the point with radius r (and aquifer aq). The old t1 lists are aquifer-major and the new one is
    radius-major, so old and new points are paired by (aquifer, r), never by position."""
    for j, p in enumerate(points):
        if abs(p["r_m"] - r) < 1e-6 and (aq is None or p["aquifer"] == aq):
            return j
    raise KeyError((aq, r))


def old_new(res):
    rows = []
    r5f = "results/revision/r5_fv_analytic.json"
    r5 = C.old_value(r5f, ["results"])
    new_f = f"results/refresh/{NAME}.json"
    new_t1 = res["t1"]["old"]["points"]
    for n, o in enumerate(r5["t1_three_aquifers_growth1.05"]["points"]):
        j = _match(new_t1, o["r_m"], o["aquifer"])
        p = new_t1[j]
        rows.append(C.on_row(f"t1_old_aq{p['aquifer']}_r{p['r_m']:.2f}_i", o["i_maxdiff_over_maxs"], r5f,
                             f"results.t1_three_aquifers_growth1.05.points[{n}].i_maxdiff_over_maxs", p["i"], new_f,
                             f"results.t1.old.points[{j}].i",
                             "reference: Stehfest 12 (old) vs Talbot 28 (new); same model, M, steps and grid"))
    t1f = "results/json/t1_analytical.json"
    t1 = C.old_value(t1f, [])
    if t1.get("M") == 20 and t1.get("step_growth") == 1.05:
        for n, o in enumerate(t1["points"]):
            j = _match(new_t1, o["r"], o["aquifer"])
            p = new_t1[j]
            rows.append(C.on_row(f"t1_json_aq{o['aquifer']}_r{o['r']:.2f}_max_abs", o["max_abs"], t1f,
                                 f"points[{n}].max_abs", p["max_abs_e_m"], new_f,
                                 f"results.t1.old.points[{j}].max_abs_e_m",
                                 "reference: Stehfest 12 (old) vs Talbot 28 (new)"))
    for prob, key in (("theis", "theis"), ("hantush_jacob", "hantush_jacob")):
        for n, o in enumerate(r5[key]["points"]):
            j = _match(res[prob]["old"]["points"], o["r_m"])
            p = res[prob]["old"]["points"][j]
            rows.append(C.on_row(f"{prob}_old_r{p['r_m']:.2f}_i", o["i_maxdiff_over_maxs"], r5f,
                                 f"results.{key}.points[{n}].i_maxdiff_over_maxs", p["i"], new_f,
                                 f"results.{prob}.old.points[{j}].i", "same code, grid, steps and reference"))
    C.old_new_rows(NAME, rows)
    return rows


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[HERE / "v_ref.py", C.ROOT / "experiments/revision/r5_fv_analytic.py",
                                       C.ROOT / "experiments/bounds/core.py", C.ROOT / "experiments/aplus/columns.py",
                                       C.ROOT / "multiaquifer/analytical.py"], repro=repro)
    jobs = [("t1", n) for n in ("old", "rule", "rule_fine", "rule_1pct")]
    jobs += [(p, n) for p in ("theis", "hj") for n in RCFG["theis_hj_settings"]]
    nw, info = C.workers()
    C.log(NAME, f"{len(jobs)} runs, workers {nw} {info}")
    raw = C.parallel(job, jobs, nw)
    res = {"t1": {}, "theis": {}, "hantush_jacob": {}}
    refs = {}
    series = {}
    bal = []
    for r in raw:
        C.log(NAME, f"done {r['prob']} {r['name']} steps={r['n_steps']} balance={r['balance_max']:.2e}")
        bal.append({"run": f"{r['prob']}_{r['name']}", "balance_max": r["balance_max"], "picard_all": r["picard_all"],
                    "iter_max": r["iter_max"]})
        if r["prob"] == "t1":
            res["t1"][r["name"]], refs[r["name"]] = t1_post(r)
        else:
            res["theis" if r["prob"] == "theis" else "hantush_jacob"][r["name"]] = single_post(r)
            series[f"{r['prob']}_{r['name']}_ref"] = np.column_stack(r["ref"])     # at t[1:]
        series[f"{r['prob']}_{r['name']}_t"] = r["t"]
        series[f"{r['prob']}_{r['name']}_s"] = r["s"]
        series[f"{r['prob']}_{r['name']}_r"] = np.asarray(r["radii"])
        series[f"{r['prob']}_{r['name']}_obs_names"] = np.asarray(r["obs_names"])
        series[f"{r['prob']}_{r['name']}_U"] = np.asarray(
            [C.U_ij(Q, T[k], T[JP]) for k in range(3)] if r["prob"] == "t1" else
            [(TH if r["prob"] == "theis" else HJ)["Q"] / (4 * np.pi * (TH if r["prob"] == "theis" else HJ)["T"])])
    runs = {r["name"]: r for r in raw if r["prob"] == "t1"}
    for nm in runs:
        rr = runs[nm]
        for n_r, x in enumerate(rr["radii"]):
            series[f"t1_{nm}_ref28_r{int(RADII[n_r])}"] = refs[nm][x]
    res["P1b"] = p1b(runs, refs)
    i_all = [(p["i"], p["aquifer"], p["r_m"]) for p in res["t1"]["rule"]["points"]]
    worst = max(i_all)
    res["P1"] = {"what": C.CFG["thresholds"]["P1"]["what"], "max_i_pct": worst[0] * 100,
                 "where": f"aquifer {worst[1]}, r = {worst[2]:.2f} m",
                 "passed": bool(worst[0] * 100 <= C.CFG["thresholds"]["P1"]["limit_pct"])}
    res["balance_table"] = bal
    rows = []
    for prob in ("t1", "theis", "hantush_jacob"):
        for nm, v in res[prob].items():
            for p in v["points"]:
                rows.append({"problem": prob, "setting": nm, **{k: p[k] for k in p if not isinstance(p[k], (dict, list))}})
    if not repro:
        old_new(res)
    balance = {"max_relative": max(b["balance_max"] for b in bal), "picard_all": all(b["picard_all"] for b in bal)}
    run.save(res, rows=rows, balance=balance, npz=series)
    C.log(NAME, f"P1 {res['P1']}  P1b {res['P1b']['max']}")


if __name__ == "__main__":
    main("--repro" in sys.argv)
