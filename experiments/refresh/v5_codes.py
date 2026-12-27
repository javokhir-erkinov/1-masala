"""v5: MODFLOW 6 and TTim on the three-aquifer problem (t3, t11), configs/refresh.json runs.v5_codes.

MODFLOW 6: 43 layers (3 + 2 x 20), t3 steps (175, multiplier 1.05, 10 d) via r9_timing.work_mf6 (M = 20);
our code with the same steps via r9_timing.work_condensed (M = 20). Deliberate error: the K' of the two aquitards
swapped in MODFLOW. TTim (as t11) against the Laplace reference (Talbot 24/28 of bounds/core.py) and against the code.
Usage: python experiments/refresh/v5_codes.py [--repro]
"""
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import numpy as np  # noqa: E402
import flopy  # noqa: E402,F401
import ttim  # noqa: E402
import r9_timing as R9  # noqa: E402
import v_ref  # noqa: E402

NAME = "v5_codes"
MZ = 20


def mf6_run(swap):
    ws = tempfile.mkdtemp(prefix="v5_mf6_")
    kv = list(R9.KV)
    if swap:
        R9.KV = [kv[1], kv[0]]
    try:
        out = R9.work_mf6(MZ, ws)
    finally:
        R9.KV = kv
        shutil.rmtree(ws, ignore_errors=True)
    for k in ("t_setup_s", "t_solve_s", "mf6_peak_wset_bytes"):
        out.pop(k, None)
    return out


def job(which):
    if which == "mf6":
        return which, mf6_run(False)
    if which == "mf6_swap":
        return which, mf6_run(True)
    if which == "code":
        with C.BalanceRecorder() as rec:
            out = R9.work_condensed(MZ)
        for k in ("t_setup_s", "t_solve_s"):
            out.pop(k, None)
        out["picard"] = rec.summary()
        return which, out
    raise ValueError(which)


def ttim_part():
    T, S, b = R9.T, R9.S, 10.0
    Kv, bq, Ss, Q = R9.KV, R9.BQ, R9.SS, R9.Q
    tt = np.logspace(-3, 1, 25)
    z = [0.0, -10.0, -15.0, -25.0, -33.0, -43.0]
    ml = ttim.ModelMaq(kaq=[T[k] / b for k in range(3)], z=z, c=[bq[k] / Kv[k] for k in range(2)],
                       Saq=[S[k] / b for k in range(3)], Sll=Ss, topboundary="conf", tmin=1e-4, tmax=20.0, M=20)
    ttim.Well(ml, xw=0.0, yw=0.0, rw=0.1, tsandQ=[(0.0, Q)], layers=1)
    ml.solve(silent=True)
    out = []
    g, c, obs = R9.grid()
    for i in obs:
        r = float(g.xc[i] - g.xc[c])
        st = -ml.head(r, 0.0, tt)
        ref24 = v_ref.three_aquifer(r, tt, 24)
        ref28 = v_ref.three_aquifer(r, tt, 28)
        for k in range(3):
            m = tt >= 1e-2
            out.append({"r_m": r, "aquifer": k + 1, "max_s_ref_m": float(ref28[:, k].max()),
                        "ttim_vs_ref_rel": float(np.max(np.abs(st[k] - ref28[:, k])[m]) / ref28[:, k].max()),
                        "ref24_vs_ref28_rel": float(np.max(np.abs(ref24[:, k] - ref28[:, k])) / ref28[:, k].max())})
    return {"ttim_version": ttim.__version__, "times_d": tt.tolist(), "rows": out}, ml


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[Path(R9.__file__), Path(v_ref.__file__)], repro=repro)
    nw, _ = C.workers()
    jobs = ["mf6", "code"] if repro else ["mf6", "mf6_swap", "code"]
    out = dict(C.parallel(job, jobs, min(nw, len(jobs))))
    mf, cd = np.array(out["mf6"]["obs"]), np.array(out["code"]["obs"])
    tm, tc = np.array(out["mf6"]["times"]), np.array(out["code"]["times"])
    res = {"mf6": {k: v for k, v in out["mf6"].items() if k not in ("obs",)},
           "code": {k: v for k, v in out["code"].items() if k not in ("obs",)}}
    assert np.allclose(tm, tc, rtol=1e-10, atol=1e-12), "MODFLOW and code times differ"
    d = np.abs(mf - cd)
    res["mf6_vs_code_max_abs_m"] = float(d.max())
    res["mf6_vs_code_per_point_m"] = d.max(axis=0).tolist()
    if not repro:
        sw = np.array(out["mf6_swap"]["obs"])
        res["deliberate_swap_vs_code_max_abs_m"] = float(np.abs(sw - cd).max())
        res["deliberate_detected"] = res["deliberate_swap_vs_code_max_abs_m"] > 1e-3
        tt, ml = ttim_part()
        res["ttim"] = tt
        # TTim against the code at the code's cell centres
        g, c, obs = R9.grid()
        rows = []
        for n, i in enumerate(obs):
            r = float(g.xc[i] - g.xc[c])
            for k in range(3):
                sc = -cd[:, k * 3 + n]
                st = -ml.head(r, 0.0, tc[1:])[k]
                # TTim returns NaN before its tmin (1e-4 d) and the code times start at ~1e-4 d:
                # numerator and denominator both over t >= 0.01 d
                m = tc[1:] >= 1e-2
                rows.append({"r_m": r, "aquifer": k + 1,
                             "ttim_vs_code_rel": float(np.max(np.abs(st - sc[1:])[m]) / np.max(np.abs(st[m])))})
        res["ttim_vs_code"] = rows
        p4 = C.CFG["thresholds"]["P4"]
        res["P4"] = {"mf6_m": res["mf6_vs_code_max_abs_m"], "mf6_passed": res["mf6_vs_code_max_abs_m"] <= p4["modflow_m"],
                     "ttim_rel": max(x["ttim_vs_ref_rel"] for x in tt["rows"]),
                     "ttim_passed": max(x["ttim_vs_ref_rel"] for x in tt["rows"]) <= p4["ttim_rel"]}
        f3, f11 = "results/json/t3_modflow.json", "results/json/t11_ttim.json"
        o3 = C.old_value(f3, ["points"])
        rows_on = [C.on_row("mf6_vs_code_max_abs_m", max(x["multiaquifer_vs_modflow_max"] for x in o3), f3,
                            "max points[].multiaquifer_vs_modflow_max", res["mf6_vs_code_max_abs_m"],
                            f"results/refresh/{NAME}.json", "results.mf6_vs_code_max_abs_m", "same computation")]
        o11 = C.old_value(f11, ["points"])
        rows_on.append(C.on_row("ttim_vs_ref_rel_max", max(x["ttim_vs_reference_rel"] for x in o11), f11,
                                "max points[].ttim_vs_reference_rel (Stehfest 12 reference)", res["P4"]["ttim_rel"],
                                f"results/refresh/{NAME}.json", "results.P4.ttim_rel", "reference: Talbot 28 instead of Stehfest 12"))
        C.old_new_rows(NAME, rows_on)
    bal = {"max_relative": out["code"]["balance_max_relative"],
           "picard_all_converged": out["code"]["picard"]["picard_all"],
           "mf6_percent_discrepancy": out["mf6"]["balance_percent_difference_last_step"]}
    run.save(res, balance=bal)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
