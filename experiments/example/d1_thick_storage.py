"""D1: the thick-aquitard example of the recomputation stage (e1_thick) with S'_s of both aquitards changed (the example stage, D1).

S'_s = 1e-4, 5e-5, 1.6e-5 (Zhuang et al. 2024); M by the recomputation-stage rule at the largest t_c of each aquitard;
settings rule1 and rule05 (steps of the recomputation stage). The 4e-4 row and the storage-free run ('none', independent of
S'_s) are read from results/refresh/e1_thick.json (results.pairs.rule05, results.runs.rule05_none). Control:
S'_s = 4e-4, rule1 reproduces the drawdown of the recomputation stage at the five points (<= 1e-9 m). L11: rule05 vs rule1.
Usage: python experiments/example/d1_thick_storage.py [--repro]
"""
import sys
import json
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import dcommon as DC  # noqa: E402
import numpy as np  # noqa: E402

NAME = "d1_thick_storage"
DC.LOGNAME["name"] = NAME
P = DC.D["D1"]
E16 = X.ROOT / "results" / "refresh" / "e1_thick.json"


def job(spec):
    DC.LOGNAME["name"] = NAME
    t0 = time.time()
    DC.set_ss(spec["ss"])
    r = DC.E1.job(dict(name=spec["name"], n=1, M=spec["M"], steps=spec["steps"]))
    r = DC.E1.strip(r)
    r["ss"] = spec["ss"]
    r["wall_s"] = round(time.time() - t0, 1)
    return r


def main(repro=False):
    run = X.Run(__file__, NAME, extra=[Path(DC.__file__), X.ROOT / "experiments/refresh/e1_thick.py", E16], repro=repro)
    old = json.loads(E16.read_text(encoding="utf-8"))["results"]
    sp = []
    Ms = {}
    for ss in P["Ss_prime_values"]:
        for st in ("rule1", "rule05"):
            M, tc = DC.M_rule(ss, st)
            Ms[f"{ss:g}|{st}"] = {"M": M, "tc_max_d": tc}
            sp.append(dict(name=f"{st}_{ss:g}", ss=ss, M=M, steps=st))
    sp.append(dict(name="control_rule1_4e-4", ss=4e-4, M=DC.S2D["rule1"]["M_thick"], steps="rule1"))
    nw, info = X.workers()
    run.log(f"D1: {len(sp)} runs, workers {nw} {info}; M {Ms}")
    sp.sort(key=lambda s: -sum(s["M"]) * (2 if s["steps"] == "rule05" else 1))
    R = {r["spec"]["name"]: r for r in X.parallel(job, sp, nw)}
    none05, none1 = old["runs"]["rule05_none"], old["runs"]["rule1_none"]
    res = {"M_rule": Ms, "source_recomputation_stage": {"file": X.rel(E16), "sha256": X.sha256(E16),
                                               "keys": ["results.runs.rule05_none", "results.runs.rule1_none",
                                                        "results.runs.rule05", "results.pairs.rule05",
                                                        "results.uncertainty"]}, "rows": {}}
    # control: 4e-4, rule1 against the recomputation stage at the five points (aquifers 1-3)
    c = R["control_rule1_4e-4"]
    o = old["runs"]["rule1"]
    dif = max(float(np.max(np.abs(np.asarray(c["s"][k]) - np.asarray(o["s"][k])))) for k in o["s"])
    res["control_4e-4_rule1"] = {"max_difference_m": dif, "passed": dif <= 1e-9}
    # rows: recomputation-stage row (4e-4) and the new S'_s
    rows_csv = []
    res["rows"]["0.0004"] = {"rule05": DC.table_row(old["runs"]["rule05"], DC.pair_lite(old["runs"]["rule05"], none05)),
                             "source": "the recomputation stage"}
    for ss in P["Ss_prime_values"]:
        key = f"{ss:g}"
        if f"rule05_{key}" not in R:
            continue
        a05 = R[f"rule05_{key}"]
        p05 = DC.pair_lite(a05, none05)
        row = {"rule05": DC.table_row(a05, p05), "early_late_rule05": DC.early_late(a05, none05),
               "n_steps": a05["n_steps"], "balance_max": a05["balance_max"], "picard_all": a05["picard_all"]}
        if f"rule1_{key}" in R:
            a1 = R[f"rule1_{key}"]
            p1 = DC.pair_lite(a1, none1)
            row["rule1"] = DC.table_row(a1, p1)
            row["L11"] = DC.l11_values(a1, a05, p1, p05)
        res["rows"][key] = row
        rows_csv.append(dict(Ss=ss, **{f"t1cm_{p}": row["rule05"]["t_1cm_d"][p] for p in DC.POINTS5},
                             **{f"ratio_{p}": row["rule05"]["ratio_1cm"][p] for p in DC.POINTS5},
                             diff_mid_pct=100 * row["rule05"]["model_difference_aq2_t_ge_1d"]["mid"]["max_rel"],
                             diff_mid_t=row["rule05"]["model_difference_aq2_t_ge_1d"]["mid"]["t_d"],
                             diff_w762_pct=100 * row["rule05"]["model_difference_aq2_t_ge_1d"]["well_762"]["max_rel"],
                             share_1d=100 * row["rule05"]["share_at_1d"]["aquitards"],
                             share_0_1=100 * row["rule05"]["cumulative"]["0_1d"]["aquitards"],
                             share_0_365=100 * row["rule05"]["cumulative"]["0_365d"]["aquitards"]))
    unc = old["uncertainty"]
    res["uncertainty_recomputation_stage"] = {k: {"u_ct": v.get("u_ct"), "u_xy": v.get("u_xy"), "value": v.get("value")}
                                     for k, v in unc.items() if isinstance(v, dict)}
    res["L11"] = {k: v["L11"] for k, v in res["rows"].items() if "L11" in v}
    res["timing"] = {k: r["wall_s"] for k, r in R.items()}
    bal = {"max_relative": max(r["balance_max"] for r in R.values()), "picard_all": all(r["picard_all"] for r in R.values())}
    run.save(res, rows=rows_csv, workers_used=nw, balance=bal)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
