"""Shared parts of D1 and D3 (the example stage, section 5 D): calls of the recomputation-stage scripts with S'_s changed.

e1_thick / e2_domains import their own 'common' (experiments/refresh/common.py); here it is loaded as
X.RF and put under that name only while they are imported. Their log lines go to the example log (the
recomputation-stage logs are not written). S'_s of both aquitards: rcommon.SS_THICK, read by refresh Case at construction.
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import numpy as np  # noqa: E402

RF = X.RF
_mine = sys.modules.get("common")
sys.modules["common"] = RF
sys.path.insert(1, str(X.ROOT / "experiments" / "refresh"))
import e1_thick as E1  # noqa: E402
import e2_domains as E2  # noqa: E402
sys.modules["common"] = _mine

D = X.CFG["D"]
S2D = RF.S2D
POINTS5 = ("window", "well_762", "well_1262", "west", "mid")
LOGNAME = {"name": "d"}


def _log(name, msg):
    line = f"[{time.strftime('%H:%M:%S')}] ({name}) {msg}"
    print(line, flush=True)
    with open(X.LOG / f"example_{LOGNAME['name']}.log", "a", encoding="utf-8") as f:
        f.write(line + "\n")


RF.log = _log                     # e1/e2 call C.log at run time -> example log


def set_ss(ss):
    RF.RC.SS_THICK = [float(ss), float(ss)]


def M_rule(ss, setting, dom=None):
    """Recomputation-stage rule at the largest t_c of each aquitard (tol and t_min of the setting)."""
    set_ss(ss)
    case = RF.Case("thick", 1, dom=dom)
    s = S2D[setting]
    return [RF.rule_M(case.tc_max[k], s["tol"], s["t_min_d"]) for k in range(2)], case.tc_max


def max_rel(t, s, s0, t_min=0.0):
    return E1.max_rel(t, s, s0, t_min=t_min)


def pair_lite(a, b):
    """E1.pair without the water-table field (the storage-free run of the recomputation stage has no stored fields)."""
    t = np.asarray(a["t"])
    tb = np.asarray(b["t"])
    assert len(t) == len(tb) and np.allclose(t, tb)
    out = {"aquifer2": {}, "times": {}, "s365_cm": {}}
    for p in POINTS5:
        sa2, sb2 = np.asarray(a["s"][f"{p}_l2"]), np.asarray(b["s"][f"{p}_l2"])
        out["aquifer2"][p] = {"all_t": max_rel(t, sa2, sb2), "t_ge_1d": max_rel(t, sa2, sb2, t_min=1.0)}
        sa, sb = np.asarray(a["s"][f"{p}_l1"]), np.asarray(b["s"][f"{p}_l1"])
        out["times"][p] = {}
        for d in E1.THR:
            ta, tb_ = RF.reach_time(t, sa, d), RF.reach_time(t, sb, d)
            out["times"][p][f"{d * 1000:g}mm"] = {"with": ta, "without": tb_, "ratio": ta / tb_ if (ta and tb_) else None}
        out["s365_cm"][p] = {"with": 100 * float(sa[-1]), "without": 100 * float(sb[-1])}
    return out


def early_late(a, b):
    """P8 (e) quantities of the recomputation stage: largest relative aquifer-2 difference at 0.5-1 d and at t >= 1 d."""
    t = np.asarray(a["t"])
    out = {}
    for p in POINTS5:
        s, s0 = np.asarray(a["s"][f"{p}_l2"]), np.asarray(b["s"][f"{p}_l2"])
        m = s > 0.05 * s.max()
        e = np.where(m, np.abs(s - s0) / np.where(m, s, 1.0), 0.0)
        early = e[(t >= 0.5 - 1e-12) & (t < 1.0 - 1e-12)]
        late = e[t >= 1.0 - 1e-12]
        kl = int(np.argmax(np.where(t >= 1.0 - 1e-12, e, -1)))
        out[p] = {"max_0.5_1d_pct": 100 * float(early.max()) if early.size else None,
                  "max_ge_1d_pct": 100 * float(late.max()), "time_of_max_ge_1d_d": float(t[kl]),
                  "time_of_max_all_d": float(t[int(np.argmax(e))])}
    return out


def table_row(run, pr):
    """Table quantities of one S'_s (from a storage run and its pair with 'none')."""
    row = {"t_1cm_d": {p: pr["times"][p]["10mm"]["with"] for p in POINTS5},
           "t_1cm_none_d": {p: pr["times"][p]["10mm"]["without"] for p in POINTS5},
           "ratio_1cm": {p: pr["times"][p]["10mm"]["ratio"] for p in POINTS5},
           "s365_cm": {p: pr["s365_cm"][p]["with"] for p in POINTS5},
           "model_difference_aq2_t_ge_1d": {p: pr["aquifer2"][p]["t_ge_1d"] for p in POINTS5},
           "share_at_1d": run["sources"]["share_at_1d"], "cumulative": run["sources"]["cumulative"],
           "annual": run["sources"]["annual"]}
    return row


def l11_values(r1, r05, p1, p05):
    """L11: rule05 against rule1: (a) 1 cm times [%]; (b) model difference and shares [percentage points]."""
    a = []
    for p in POINTS5:
        x, y = p1["times"][p]["10mm"]["with"], p05["times"][p]["10mm"]["with"]
        if x and y:
            a.append(abs(x - y) / y)

    def dvals(pp, run):
        v = [100 * pp["aquifer2"][p]["t_ge_1d"]["max_rel"] for p in POINTS5 if pp["aquifer2"][p]["t_ge_1d"]]
        v += [100 * run["sources"]["share_at_1d"][k] for k in sorted(run["sources"]["share_at_1d"])]
        for w in ("0_1d", "0_30d", "0_365d"):
            v += [100 * run["sources"]["cumulative"][w][k] for k in ("aquitards", "aquifers", "boundaries",
                                                                   "evaporation_reduction")]
        return np.array(v)
    th = X.CFG["thresholds"]["L11"]
    va, vb = 100 * max(a), float(np.max(np.abs(dvals(p1, r1) - dvals(p05, r05))))
    return {"a_times_pct": va, "a_passed": va <= th["a_pct"], "b_pp": vb, "b_passed": vb <= th["b_pp"]}
