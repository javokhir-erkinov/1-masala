"""e2: thick example on extended domains (t15, r3), configs/refresh.json runs.e2_domains.

A: fixed-head boundaries moved 0, 1, 3 km in x only (1 km wide corridor); B: all sides 3, 10, 20, 40 km.
Initial state: uniform heads, 100 years without wells in the storage-free model, continued with growing steps,
check year (max change <= 1e-9 m); steady_state() is not used. The no-well run is made only at B 3 km.
Usage: python experiments/refresh/e2_domains.py [--repro]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import e1_thick as E1  # noqa: E402
import numpy as np  # noqa: E402
import multiaquifer as m1  # noqa: E402

NAME = "e2_domains"
R = C.CFG["runs"]["e2_domains"]
DOMS = [("A", 0), ("A", 1), ("A", 3), ("B", 3), ("B", 10), ("B", 20), ("B", 40)]
SPIN = C.OUT / "e2_spinup"
M1, M05, MOLD, MG = E1.M1, E1.M05, E1.MOLD, E1.MG


def dname(dom):
    return f"{dom[0]}{dom[1]}"


def specs():
    out = []
    for d in DOMS:
        out.append(dict(name=f"{dname(d)}_rule1", dom=d, n=1, M=M1, steps="rule1"))
        out.append(dict(name=f"{dname(d)}_rule1_none", dom=d, n=1, M=None, steps="rule1"))
    for d in (("A", 0), ("B", 10)):
        out.append(dict(name=f"{dname(d)}_rule05", dom=d, n=1, M=M05, steps="rule05"))
        out.append(dict(name=f"{dname(d)}_rule05_none", dom=d, n=1, M=None, steps="rule05"))
    out.append(dict(name="B10_old", dom=("B", 10), n=1, M=MOLD, steps="old"))
    out.append(dict(name="B10_old_none", dom=("B", 10), n=1, M=None, steps="old"))
    for n in (1, 2):
        out.append(dict(name=f"B10_grid_n{n}", dom=("B", 10), n=n, M=MG, steps="grid29"))
        out.append(dict(name=f"B10_grid_n{n}_none", dom=("B", 10), n=n, M=None, steps="grid29"))
    out.append(dict(name="B3_rule1_nowell", dom=("B", 3), n=1, M=M1, steps="rule1", wells=False))
    return out


REPRO = ["B3_rule1", "B3_rule1_none", "A1_rule1", "A1_rule1_none"]


def spin_path(dom, n):
    return SPIN / f"{dname(dom)}_n{n}.npz"


def spinup(args):
    """Uniform heads -> 100 years without wells (storage-free), growing steps to 1e6 years, check year."""
    dom, n = args
    t0 = time.time()
    case = C.Case("thick", n, dom=dom)
    ys = m1.Solver(m1.Model(case.g, **case.base(None)))
    H = case.guess()
    rep = {}
    taus = C.legacy_steps(1.0, 1.2, 200.0, 36500.0)
    r = C.march(ys, H, taus)
    rep["years_100"] = {"n_steps": len(taus), "balance_max": r["balance_max"], "picard_all": r["picard_all"]}
    H = r["H"]
    # continuation: steps growing by 1.2 from 200 d without cap until 1e6 years in total
    t, tau, tl = 36500.0, 240.0, []
    while t < 3.65e8:
        tau = min(tau, 3.65e8 - t)
        tl.append(tau)
        t += tau
        tau *= 1.2
    r2 = C.march(ys, H, np.array(tl))
    rep["continuation"] = {"n_steps": len(tl), "t_end_years": t / 365.0, "balance_max": r2["balance_max"],
                           "picard_all": r2["picard_all"]}
    H = r2["H"]
    r3 = C.march(ys, H, C.legacy_steps(1.0, 1.2, 10.0, 365.0))
    ch = max(float(np.max(np.abs(r3["H"][k] - H[k]))) for k in range(3))
    rep["check_year"] = {"max_change_m": ch, "passed_1e-9": ch <= 1e-9, "balance_max": r3["balance_max"],
                         "picard_all": r3["picard_all"]}
    rep["head_range_m"] = [[float(h.min()), float(h.max())] for h in H]
    rep["wall_s"] = round(time.time() - t0, 1)
    SPIN.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(spin_path(dom, n), H0=np.array(H))
    C.log(NAME, f"spin-up {dname(dom)} n={n}: check year {ch:.2e} m, {rep['wall_s']} s")
    return (dname(dom), n), rep


def job(spec):
    t0 = time.time()
    dom, n = spec["dom"], spec["n"]
    case = C.Case("thick", n, dom=dom)
    M = spec["M"]
    base = case.base(M)
    H0 = list(np.load(spin_path(dom, n))["H0"])
    wells = spec.get("wells", True)
    model = m1.Model(case.g, well_list=case.wells() if wells else [], **base)
    y = m1.Solver(model)
    if M:
        y._aquitard_initial(H0)
    u_init = [None if u is None else u.copy() for u in y.u]
    taus = C.setting_steps(spec["steps"])
    obs = {f"{p}_l{k + 1}": [(k, c) for c in case.flat(*C.POINTS[p])] for p in C.POINTS for k in range(3)}
    full = dname(dom) == "B10"
    cols = {f"aq{k + 1}_{p}": (k, case.flat(*C.POINTS[p])) for p in ("window", "well_762") for k in range(2)}
    r = C.march(y, H0, taus, obs=obs, flux=cols, prof=cols if (M and full) else None, prof_times=E1.PROF_T,
                field_times=E1.FIELD_T)
    E_pre, W_pre = C.pre_pumping_rates(model, y, H0)
    out = dict(spec={**spec, "dom": list(dom)}, n_steps=len(taus), t=r["t"], balance_max=r["balance_max"],
               picard_all=r["picard_all"], iter_max=r["iter_max"], E_pre_m3_d=E_pre, W_pre_m3_d=W_pre,
               B_pre_m3_d=E_pre - W_pre, grid_nx_ny=[case.nx, case.ny])
    oa = r["obs"]
    if wells:
        out["s"] = {nm: (oa[0, i] - oa[:, i]) for i, nm in enumerate(r["obs_names"])}
        out["budget"] = {q: [b[q] for b in r["bals"]] for q in ("t", "dV_aquifer", "dV_aquitard", "W", "E", "Q",
                                                                  "boundary", "iter")}
        src = C.sources(r["bals"], E_pre, E_pre - W_pre)
        out["sources"] = {"share_at_1d": src["share_at_1d"], "cumulative": src["cumulative"], "annual": src["annual"],
                          "rate_share": src["rate_share"]}
        out["flux"] = {nm: {"q_top": r["flux"][:, i, 0], "q_bot": r["flux"][:, i, 1]}
                       for i, nm in enumerate(r["flux_names"])}
        if M and full:
            out["profiles"] = {}
            for nm, (k, cc) in cols.items():
                ui = np.mean(u_init[k][:, cc], axis=1)
                out["profiles"][nm] = {str(tt): (ui - np.array(r["profiles"][tt][nm])).tolist() for tt in E1.PROF_T}
        # fields of the main-domain part (original 80 x 40 cells)
        out["fields"] = {str(tt): [case.to_base_grid(np.asarray(H0[k]).ravel() - r["fields"][tt][k]) for k in range(3)]
                         for tt in E1.FIELD_T}
        out["grid"] = dict(xc=12.5 + 25 * np.arange(80), yc=12.5 + 25 * np.arange(40))
    else:
        out["H_nowell_obs"] = oa
        out["no_well_max_change_m"] = max(float(np.max(np.abs(r["H"][k] - np.asarray(H0[k]).ravel()))) for k in range(3))
    out["wall_s"] = round(time.time() - t0, 1)
    C.log(NAME, f"done {spec['name']} steps={len(taus)} {out['wall_s']} s balance={r['balance_max']:.2e}")
    return out


def table(runs, d, st="rule1"):
    a, b = runs[f"{d}_{st}"], runs[f"{d}_{st}_none"]
    p = E1.pair(a, b)
    return {"times": p["times"], "s365_cm": p["s365_cm"], "aquifer2": p["aquifer2"],
            "water_table_365_difference_max_cm": p["water_table_365_difference_max_cm"],
            "water_table_365_difference_xy_m": p["water_table_365_difference_xy_m"],
            "evaporation_reduction_m3": {"with": a["sources"]["annual"]["evaporation_reduction_m3"],
                                         "without": b["sources"]["annual"]["evaporation_reduction_m3"]},
            "sources_with": a["sources"]["cumulative"], "sources_without": b["sources"]["cumulative"],
            "share_at_1d_with": a["sources"]["share_at_1d"]}


def quantities(tb):
    """Flat dict of the quantities checked for domain independence."""
    q = {}
    for p in C.POINTS:
        for d, v in tb["times"][p].items():
            for mdl in ("with", "without"):
                q[f"t_{d}|{p}|{mdl}"] = v[mdl]
        for mdl in ("with", "without"):
            q[f"s365_cm|{p}|{mdl}"] = tb["s365_cm"][p][mdl]
    for mdl in ("with", "without"):
        q[f"evaporation_reduction_m3|{mdl}"] = tb["evaporation_reduction_m3"][mdl]
    for w in ("0_1d", "0_30d", "0_365d"):
        for k in ("aquitards", "aquifers", "boundaries", "evaporation_reduction"):
            q[f"share|{w}|{k}"] = tb["sources_with"][w][k]
    return q


def invariance(tabs):
    """Smallest B domain after which a quantity changes by < 2 % in every larger B domain (times: all points)."""
    order = ["B3", "B10", "B20", "B40"]
    Q = {d: quantities(tabs[d]) for d in order}
    out = {}
    for key in Q["B3"]:
        found = None
        for i, d in enumerate(order[:-1]):
            v = Q[d][key]
            ok = v is not None and all(Q[e][key] is not None and abs(Q[e][key] - v) / abs(v) < 0.02 for e in order[i + 1:])
            if ok:
                found = d
                break
        out[key] = {"domain": found, "values": {d: Q[d][key] for d in order},
                    "value": Q[found][key] if found else None}
    # times: all five points together
    grp = {}
    for key, v in out.items():
        if key.startswith("t_"):
            thr, p, mdl = key.split("|")
            grp.setdefault(f"{thr}|{mdl}", []).append(v["domain"])
    out["_times_all_points"] = {g: (max(ds, key=order.index) if all(ds) else None) for g, ds in grp.items()}
    return out


def uncertainty(runs, tabs):
    """u_ct and u_xy as configs/refresh.json runs.e2_domains.settings."""
    out = {}
    rel_ct = {}
    for d in ("A0", "B10"):
        t1 = quantities(tabs[d])
        t05 = quantities(table(runs, d, "rule05"))
        for k in t1:
            if t1[k] is not None and t05[k] is not None:
                out[f"{d}|{k}"] = {"value": t05[k], "rule1": t1[k], "u_ct": abs(t05[k] - t1[k])}
                if d == "B10":
                    rel_ct[k] = abs(t05[k] - t1[k]) / abs(t05[k]) if t05[k] else None
    g1 = quantities(table(runs, "B10", "grid_n1"))
    g2 = quantities(table(runs, "B10", "grid_n2"))
    rel_xy = {}
    for k in g1:
        if g1[k] is not None and g2[k] is not None and g1[k] != 0:
            ux = C.u_xy([g1[k], g2[k]])
            rel_xy[k] = ux["u_xy"] / abs(g1[k])
    e1rel = {}
    try:
        e1u = C.load("e1_thick")["results"]["uncertainty"]
        for k, v in e1u.items():
            if isinstance(v, dict) and v.get("u_xy") and v.get("value"):
                e1rel[k] = v["u_xy"]["u_xy"] / abs(v["value"])
    except FileNotFoundError:
        pass
    for d in tabs:
        q = quantities(tabs[d])
        for k, v in q.items():
            if v is None:
                continue
            key = f"{d}|{k}"
            rec = out.get(key, {"value": v, "rule1": v})
            if "u_ct" not in rec:
                rec["u_ct"] = 2 * rel_ct[k] * abs(v) if rel_ct.get(k) is not None else None
                rec["u_ct_rule"] = "2 x relative rule05 - rule1 difference at B 10 km"
            if k.startswith("s365") or k.startswith("evaporation") or "0_365d" in k:
                rx = rel_xy.get(k)
                rec["u_xy_rule"] = "B 10 km refined(1, 2), M = 16, 29 steps, p = 1.4 (relative)"
            else:
                kk = k.replace("t_10mm", "t_10mm").replace("share|", "share_pct|")
                rx = e1rel.get(kk)
                rec["u_xy_rule"] = "relative u_xy of e1"
            rec["u_xy"] = rx * abs(v) if rx is not None else None
            if rec.get("u_ct") is not None and rec.get("u_xy") is not None:
                rec["u_num"] = rec["u_ct"] + rec["u_xy"]
                rec["print_value"] = C.print_value(rec["value"], rec["u_num"])
            out[key] = rec
    return out


def old_new(tabs, spin):
    """t15 (s at 365 d, 1 cm times) and r3 (1 mm - 5 cm times, evaporation reduction) for A 0, 1, 3 km."""
    rows = []
    nf = f"results/refresh/{NAME}.json"
    why = "initial state (100-year run instead of steady_state), aquitard columns (M 16 -> 75/199) and time step"
    f15 = "results/json/t15_boundary_sensitivity.json"
    t15 = C.old_value(f15, [])
    pm15 = {"window": "window", "well_762": "well_762", "well_1262": "well_1262", "edge": "west"}
    for d, key in (("A0", "base"), ("A1", "far_1km"), ("A3", "far_3km")):
        for po, p in pm15.items():
            v = t15[key]["points"][po]
            for q, mdl, nk in (("s_365_with_storage_m", "with", "s365_cm"), ("s_365_no_storage_m", "without", "s365_cm")):
                rows.append(C.on_row(f"{d}|s365_cm|{p}|{mdl}", 100 * v[q], f15, f"{key}.points.{po}.{q} x100",
                                     tabs[d]["s365_cm"][p][mdl], nf, f"results.tables.{d}.s365_cm.{p}.{mdl}", why))
            for q, mdl in (("t_1cm_with_storage", "with"), ("t_1cm_no_storage", "without")):
                rows.append(C.on_row(f"{d}|t_10mm|{p}|{mdl}", v[q], f15, f"{key}.points.{po}.{q}",
                                     tabs[d]["times"][p]["10mm"][mdl], nf, f"results.tables.{d}.times.{p}.10mm.{mdl}", why))
    fr3 = "results/revision/r3_threshold_delay.json"
    r3 = C.old_value(fr3, ["results"])
    pm3 = {"window": "window", "well_762": "well_762", "well_1262": "well_1262", "west": "west", "centre_1012_512": "mid"}
    for d, key, pk in (("A0", "base_domain", "points"), ("A1", "extended_1000m", "points_new_def"),
                       ("A3", "extended_3000m", "points_new_def")):
        for po, p in pm3.items():
            for thr, v in r3[key][pk][po].items():
                if thr not in tabs[d]["times"][p]:
                    continue
                for q, mdl in (("t_with_d", "with"), ("t_without_d", "without")):
                    rows.append(C.on_row(f"{d}|t_{thr}|{p}|{mdl}", v.get(q), fr3, f"results.{key}.{pk}.{po}.{thr}.{q}",
                                         tabs[d]["times"][p][thr][mdl], nf, f"results.tables.{d}.times.{p}.{thr}.{mdl}",
                                         why))
        ev = r3[key]["evaporation"]
        for mk, mdl in (("with_storage", "with"), ("without_storage", "without")):
            rows.append(C.on_row(f"{d}|evaporation_reduction_m3|{mdl}", ev[mk]["annual_reduction_vs_pre_m3"], fr3,
                                 f"results.{key}.evaporation.{mk}.annual_reduction_vs_pre_m3",
                                 tabs[d]["evaporation_reduction_m3"][mdl], nf,
                                 f"results.tables.{d}.evaporation_reduction_m3.{mdl}", why))
    return rows


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[Path(E1.__file__)], repro=repro)
    sp = specs()
    if repro:
        sp = [s for s in sp if s["name"] in REPRO]
    nw, info = C.workers()
    need = sorted({(tuple(s["dom"]), s["n"]) for s in sp}, key=lambda x: -x[0][1] * x[1])
    C.log(NAME, f"spin-ups {len(need)}, runs {len(sp)}, workers {nw} {info}")
    spin = dict(C.parallel(spinup, need, nw))
    order = sorted(sp, key=lambda s: -(s["dom"][1] + 2) * s["n"] ** 2 * (1 + (sum(s["M"]) if s["M"] else 0) / 50))
    recs = C.parallel(job, order, nw)
    runs = {r["spec"]["name"]: r for r in recs}
    res = {"spin_up": {f"{k[0]}_n{k[1]}": v for k, v in spin.items()},
           "runs": {k: E1.strip(v) for k, v in runs.items()}}
    if not repro:
        tabs = {dname(d): table(runs, dname(d)) for d in DOMS}
        res["tables"] = tabs
        res["B10_full"] = {st: E1.pair(runs[f"B10_{st}"], runs[f"B10_{st}_none"]) for st in ("rule1", "rule05", "old")}
        res["invariance_B"] = invariance(tabs)
        res["uncertainty"] = uncertainty(runs, tabs)
        a, b = runs["B3_rule1"], runs["B3_rule1_nowell"]
        diffs = []
        for i, nm in enumerate(a["s"]):
            s_def = np.asarray(b["H_nowell_obs"])[:, i] - (np.asarray(b["H_nowell_obs"])[0, i] - np.asarray(a["s"][nm]))
            diffs.append(float(np.max(np.abs(s_def - np.asarray(a["s"][nm])))))
        res["B3_no_well_check"] = {"max_change_m": b["no_well_max_change_m"],
                                   "drawdown_definition_difference_m": max(diffs),
                                   "passed_1e-8": b["no_well_max_change_m"] <= 1e-8}
        try:
            e1r = C.load("e1_thick")["results"]["pairs"]["rule1"]
            res["A0_vs_e1_rule1"] = {p: {"e1_s365_cm": e1r["s365_cm"][p]["with"], "A0_s365_cm": tabs["A0"]["s365_cm"][p]["with"]}
                                     for p in C.POINTS}
        except FileNotFoundError:
            pass
        C.old_new_rows(NAME, old_new(tabs, spin))
    else:
        res["tables"] = {d: table(runs, d) for d in ("B3", "A1")}
    bal = {"max_relative": max([v["balance_max"] for v in runs.values()] +
                               [max(s["years_100"]["balance_max"], s["continuation"]["balance_max"],
                                    s["check_year"]["balance_max"]) for s in spin.values()]),
           "picard_all_converged": all(v["picard_all"] for v in runs.values()),
           "picard_spin_up": {f"{k[0]}_n{k[1]}": [s["years_100"]["picard_all"], s["continuation"]["picard_all"],
                                                  s["check_year"]["picard_all"]] for k, s in spin.items()}}
    npz = {}
    for k, v in runs.items():
        if "fields" in v:
            for tt, fl in v["fields"].items():
                for L in range(3):
                    npz[f"{k}|t{tt}|l{L + 1}"] = np.asarray(fl[L])
    run.save(res, balance=bal, npz=npz)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
