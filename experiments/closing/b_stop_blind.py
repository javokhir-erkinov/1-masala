"""Pump stop (configs/closing.json B_stop).

Fields 12-20, wells, rates and every setting of group 2 of the extrapolation stage (aquifer 2, 2500 m3/d each); the four wells
stop at 180 d, the step sequence restarts at the stop (c4_seasonal.step_plan(restarted=True)); outputs 10, 20, 30,
60, 120, 180; 190, 200, 210, 240, 300, 365 d. Six runs per problem and one s800 (L44). After the stop n_e', n_e''
and t are counted from the stop; the steps-only s* with n_e counted from the pump start is written next to it.
L38 (controls, run in the queue), L42, L43, L44.
Arrays: results/closing/cache/stop (repro: cache/repro_stop, fields 12 and 17).
Usage: python experiments/closing/b_stop_blind.py [--repro]
"""
import sys
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccommon as C  # noqa: E402
import numpy as np  # noqa: E402
import closing_jobs as J  # noqa: E402
import c4_seasonal as C4  # noqa: E402

X, N, F = C.X, C.N, C.F
NAME = "b_stop_blind"
CF = C.CCFG["B_stop"]
MARKS = C4.MARKS
RUNS6 = ("g51", "g101", "r51", "r101", "s200", "s400")
BEFORE = [k for k, m in enumerate(MARKS) if m <= C4.T1 + 1e-9]
AFTER = [k for k, m in enumerate(MARKS) if m > C4.T1 + 1e-9]
STEPS = {"51": "0.01", "101": "0.005", "200": "ref2", "400": "ref", "800": "s800"}


def taus(spec):
    return C4.step_plan(spec, True)


def ne_restarted(t):
    """n_e at the marks with t and the steps counted from the last change (pump start, then the stop)."""
    tt = np.cumsum(t)
    k1 = int(np.argmin(np.abs(tt - C4.T1)))
    return np.array(N.n_e_at(t[:k1 + 1], C4.MARKS1) + N.n_e_at(t[k1 + 1:], C4.MARKS2))


def ne_from_start(t):
    return np.array(N.n_e_at(t, MARKS))


def load_runs(seed, group):
    R = {}
    for r in RUNS6 + ("s800",):
        k = J.key_of(dict(kind="c4", seed=seed, run=r))
        R[r] = C.load(group, k) if C.cache_path(group, k).exists() else None
    return R


def vol(r, t):
    return float(np.interp(t, r["t"], r["aq_cum"]))


def analyze(seed, R):
    U = X.U_m()
    ex = X.Example(seed)
    lab = lambda ic: {"x_m": float(ex.g.xc[ic % ex.nx]), "y_m": float(ex.g.yc[ic // ex.nx])}  # noqa: E731
    f = {k: R[k]["fields"] for k in RUNS6}
    t51, t101 = taus(STEPS["51"]), taus(STEPS["101"])
    rr = ne_restarted(t101) / ne_restarted(t51)
    rr0 = ne_from_start(t101) / ne_from_start(t51)
    E = N.extrapolate(f["s200"], f["s400"])
    Ep = N.extrapolate(f["s400"], R["s800"]["fields"]) if R["s800"] is not None else None
    Eref = Ep if Ep is not None else E
    out = {"seed": seed, "reference_used": "E'" if Ep is not None else "E", "U_m": U,
           "n_steps": {k: R[k]["n_steps"] for k in RUNS6}, "balance_max": max(R[k]["balance_max"] for k in RUNS6),
           "picard_all": all(R[k]["picard_all"] for k in RUNS6),
           "ratio_ne_101_over_51_restarted": rr.tolist(), "ratio_ne_101_over_51_from_start": rr0.tolist()}
    s_tot = F.extrapolate(f["g51"], f["g101"], rr)
    s_st = F.extrapolate(f["r51"], f["r101"], rr)
    s_st0 = F.extrapolate(f["r51"], f["r101"], rr0)
    errs = {"rule_1_1": f["g51"], "rule_1_05": f["g101"], "steps_51": f["r51"], "steps_101": f["r101"],
            "s_star_total": s_tot, "s_star_steps": s_st, "simple_total": 2 * f["g101"] - f["g51"],
            "s_star_steps_ne_from_start": s_st0}
    out["periods"] = {}
    for per, use in (("before_stop", BEFORE), ("after_stop", AFTER)):
        o = {"errors": {k: F.largest(v - Eref, MARKS, U, use=use, label=lab) for k, v in errs.items()},
             "errors_against_E": {k: F.largest(v - E, MARKS, U, use=use, label=lab) for k, v in errs.items()},
             "ratios_reference_column": F.ratios(f["r51"], f["r101"], Eref, rr, U, MARKS, use=use, label=lab)}
        out["periods"][per] = o
    out["errors_all_times"] = {k: F.largest(v - Eref, MARKS, U, label=lab) for k, v in errs.items()}
    if Ep is not None:
        out["E_prime_minus_E"] = F.largest(Ep - E, MARKS, U, label=lab)
    out["max_s200_minus_s400_pct_Um"] = float(max(100 * np.abs(f["s200"][:, k] - f["s400"][:, k]).max() / U[k] for k in range(3)))
    # aquitard water at the end of the year
    tend = MARKS[-1]
    V2, V4 = vol(R["s200"], tend), vol(R["s400"], tend)
    VE = 2 * V4 - V2
    Vc, Vf = vol(R["g51"], tend), vol(R["g101"], tend)
    Vs = Vf - (Vc - Vf) / (rr[-1] - 1.0)
    out["aquitard_water_365d"] = {"E_m3": VE, "pumped_m3": float(np.interp(tend, R["s400"]["t"], R["s400"]["q_cum"])),
                                  **{f"{nm}_pct_of_E": 100 * (v - VE) / VE for nm, v in (("g51", Vc), ("g101", Vf), ("s_star", Vs))}}
    return out


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[Path(J.__file__), Path(C4.__file__)], repro=repro)
    group = "repro_stop" if repro else "stop"
    seeds = [12, 17] if repro else CF["seeds"]
    res = {"scope": CF["scope"], "problems": {}}
    rows = []
    for s in seeds:
        R = load_runs(s, group)
        if repro:                                  # s800 is not repeated: the main-run array is used
            R["s800"] = load_runs(s, "stop")["s800"]
        o = analyze(s, R)
        res["problems"][f"stop_s{s}"] = o
        for per in ("before_stop", "after_stop"):
            p = o["periods"][per]
            e, rc = p["errors"], p["ratios_reference_column"]
            row = dict(problem=f"stop_s{s}", period=per, reference=o["reference_used"])
            for k in ("rule_1_1", "rule_1_05", "steps_51", "steps_101", "s_star_total", "s_star_steps", "simple_total"):
                a = e[k]["largest_at"]
                row.update({f"{k}_pct_Um": e[k]["largest_signed_pct_U"], f"{k}_aq": a["aquifer"], f"{k}_t_d": a["t_d"],
                            f"{k}_x_m": a["x_m"], f"{k}_y_m": a["y_m"]})
            row["s_star_steps_ne_from_start_pct_Um"] = e["s_star_steps_ne_from_start"]["largest_signed_pct_U"] if per == "after_stop" else ""
            row.update(old_ratio=rc["old_ratio"], new_ratio=rc["new_ratio"])
            w = o["aquitard_water_365d"]
            row.update(water_g51_pct=w["g51_pct_of_E"] if per == "after_stop" else "",
                       water_g101_pct=w["g101_pct_of_E"] if per == "after_stop" else "",
                       water_s_star_pct=w["s_star_pct_of_E"] if per == "after_stop" else "")
            rows.append(row)
    P = res["problems"]
    if not repro:
        p8 = [k for k, o in P.items() if o["reference_used"] == "E'"]
        EpE = P[p8[0]]["E_prime_minus_E"]["largest_pct_U"] if p8 else None
        big = max(P, key=lambda k: P[k]["max_s200_minus_s400_pct_Um"])
        res["L44"] = {"problem": p8[0] if p8 else None, "largest_s200_minus_s400_problem": big, "value_pct_Um": EpE,
                      "where": P[p8[0]]["E_prime_minus_E"]["largest_at"] if p8 else None,
                      "threshold_pct_Um": C.TH["L44"]["pct_Um"], "passed": EpE is not None and EpE <= C.TH["L44"]["pct_Um"]}
        res["L42"], res["L43"] = {}, {}
        for k, o in P.items():
            h8 = o["reference_used"] == "E'"
            for per in ("before_stop", "after_stop"):
                v = o["periods"][per]["errors"]["s_star_steps"]["largest_pct_U"]
                res["L42"][f"{k}|{per}"] = {"value_pct_Um": v, "against": o["reference_used"],
                                            "value_against_E_pct_Um": o["periods"][per]["errors_against_E"]["s_star_steps"]["largest_pct_U"],
                                            "where": o["periods"][per]["errors"]["s_star_steps"]["largest_at"],
                                            "threshold_pct_Um": C.TH["L42"]["pct_Um"],
                                            "verdict": C.judge(v, C.TH["L42"]["pct_Um"], h8, EpE)}
            v = o["errors_all_times"]["s_star_total"]["largest_pct_U"]
            res["L43"][k] = {"value_pct_Um": v, "against": o["reference_used"], "where": o["errors_all_times"]["s_star_total"]["largest_at"],
                             "threshold_pct_Um": C.TH["L43"]["pct_Um"], "verdict": C.judge(v, C.TH["L43"]["pct_Um"], h8, EpE)}
        for L in ("L42", "L43"):
            res[f"{L}_summary"] = {vv: sum(1 for x in res[L].values() if x["verdict"] == vv)
                                   for vv in ("passed", "failed", "not decided at the reference accuracy")}
        run.log(f"L42 {res['L42_summary']} L43 {res['L43_summary']} L44 {res['L44']['value_pct_Um']}")
    sfx = "_repro" if repro else ""
    run.save(res, rows=rows, workers_used=1, csv_name=f"stop_group{sfx}.csv")


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
