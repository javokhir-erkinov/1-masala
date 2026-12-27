"""R5 (audit H5): the finite-volume code itself against Theis, Hantush-Jacob and the t1 three-aquifer test.

Metrics per observation radius: (i) max |s_fv - s_ref| / max s_ref over the window;
(ii) pointwise max |s_fv - s_ref| / s_ref over times where s_ref exceeds 1%, 5% and 20% of its maximum.
Observation radii are the distances of the cell centres nearest to 10, 30 and 100 m.
Usage: python experiments/revision/r5_fv_analytic.py
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rcommon as C  # noqa: E402
import multiaquifer as m1  # noqa: E402
from multiaquifer import analytical  # noqa: E402

NAME = "r5_fv_analytic"
FRACS = (0.01, 0.05, 0.20)


def metrics(t, sn, se, t_min=1e-3):
    i = t >= t_min
    t, sn, se = t[i], sn[i], se[i]
    out = {"max_abs_m": float(np.max(np.abs(sn - se))), "max_ref_m": float(se.max()),
           "i_maxdiff_over_maxs": float(np.max(np.abs(sn - se)) / se.max())}
    for f in FRACS:
        m = se >= f * se.max()
        e = np.abs(sn[m] - se[m]) / se[m]
        k = int(np.argmax(e))
        out[f"ii_pointwise_above_{int(f * 100)}pct"] = float(e[k])
        out[f"ii_t_at_max_{int(f * 100)}pct"] = float(t[m][k])
    return out


def grid(L=20000.0, d0=2.0, q=1.15):
    dx = m1.Grid.telescopic(L, d0, q)
    g = m1.Grid(dx, dx)
    c = g.nx // 2
    obs = [int(np.argmin(abs(g.xc - (g.xc[c] + r)))) for r in (10.0, 30.0, 100.0)]
    return g, c, obs


def run_theis(T=100.0, S=1e-4, Q=500.0, t_end=10.0, tau0=1e-4, growth=1.05, L=20000.0, d0=2.0, q=1.15):
    g, c, obs = grid(L, d0, q)
    b = 10.0
    mo = m1.Model(g, N=2, K=[T / b, 1.0], b=[b, 1.0], S=[S, 1e-4], unconfined=False, active=[True, False],
                  M=[0], well_list=[m1.Well(0, c, c, Q)])
    y = m1.Solver(mo)
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * 2, t_end, tau0, growth, obs_points=[(0, c, i) for i in obs])
    out = {"nx": g.nx, "balance_max": max(abs(y.balance_error(bb)[1]) for bb in bals), "points": []}
    for n, i in enumerate(obs):
        r = g.xc[i] - g.xc[c]
        se = analytical.theis(r, tl[1:], T, S, Q)
        out["points"].append({"r_m": float(r), **metrics(tl[1:], -o[1:, n], se)})
    return out


def run_hj(T=100.0, S=1e-4, Q=500.0, cres=2000.0, t_end=10.0, tau0=1e-4, growth=1.05, L=20000.0, d0=2.0, q=1.15):
    g, c, obs = grid(L, d0, q)
    b = 10.0
    mo = m1.Model(g, N=2, K=[1.0, T / b], b=[1.0, b], S=[1e-4, S], unconfined=False, Kv=[2.0 / cres], bq=[2.0],
                  Ss=[0.0], M=[0], hD=[0.0, np.nan], well_list=[m1.Well(1, c, c, Q)])
    y = m1.Solver(mo)
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * 2, t_end, tau0, growth, obs_points=[(1, c, i) for i in obs])
    out = {"nx": g.nx, "balance_max": max(abs(y.balance_error(bb)[1]) for bb in bals), "points": []}
    for n, i in enumerate(obs):
        r = g.xc[i] - g.xc[c]
        se = analytical.hantush_jacob(r, tl[1:], T, S, Q, cres)
        out["points"].append({"r_m": float(r), **metrics(tl[1:], -o[1:, n], se)})
    return out


def run_t1(growth=1.05, M=20):
    T = [200.0, 100.0, 300.0]; S = [2e-4, 1e-4, 3e-4]
    Kv = [2e-3, 1e-3]; bq = [5.0, 8.0]; Ss = [1e-4, 1e-4]; Q = 500.0
    g, c, obs = grid()
    mo = m1.Model(g, N=3, K=[t / 10 for t in T], b=[10.0] * 3, S=S, unconfined=False, Kv=Kv, bq=bq, Ss=Ss,
                  M=[M, M], well_list=[m1.Well(1, c, c, Q)])
    y = m1.Solver(mo)
    obs_list = [(k, c, i) for k in range(3) for i in obs]
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * 3, 10.0, 1e-4, growth, obs_points=obs_list)
    out = {"nx": g.nx, "growth": growth, "M": M, "balance_max": max(abs(y.balance_error(bb)[1]) for bb in bals),
           "points": []}
    idx = tl > 1e-3
    for n, (k, j, i) in enumerate(obs_list):
        r = g.xc[i] - g.xc[c]
        se = analytical.multi_aquifer(r, tl[idx], T, S, Kv, bq, Ss, [0, Q, 0])[:, k]
        out["points"].append({"aquifer": k + 1, "r_m": float(r), **metrics(tl[idx], -o[idx, n], se)})
    return out


if __name__ == "__main__":
    t_start = time.time()
    res = {}
    res["theis"] = run_theis()
    print("theis", flush=True)
    res["hantush_jacob"] = run_hj()
    print("hj", flush=True)
    res["t1_three_aquifers_growth1.05"] = run_t1(1.05)
    print("t1 1.05", flush=True)
    res["t1_three_aquifers_growth1.2"] = run_t1(1.2)
    print("t1 1.2", flush=True)
    # small configurations used by the new unit tests (same functions, coarser grid and steps)
    res["test_configuration_theis"] = run_theis(t_end=1.0, tau0=1e-3, growth=1.1, L=5000.0, d0=2.0, q=1.2)
    res["test_configuration_hantush_jacob"] = run_hj(t_end=1.0, tau0=1e-3, growth=1.1, L=5000.0, d0=2.0, q=1.2)
    rows = []
    for k, v in res.items():
        for p in v["points"]:
            rows.append({"case": k, **p})
    bal = max(v["balance_max"] for v in res.values())
    params = {"theis": dict(T=100.0, S=1e-4, Q=500.0), "hantush_jacob": dict(T=100.0, S=1e-4, Q=500.0, c_d=2000.0,
              note="upper layer fixed head 0, aquitard without storage (M=0)"),
              "t1": "T=200,100,300; S=2e-4,1e-4,3e-4; K'=2e-3,1e-3; b'=5,8; S's=1e-4; M=20; Q=500 from aquifer 2",
              "grid": "telescopic, 2 m central cell, growth 1.15, 20 km", "time": "tau0=1e-4 d, growth 1.05, 10 d",
              "window": "t >= 1e-3 d", "fractions_for_metric_ii": FRACS,
              "theis_setup": "N=2 with the second layer inactive (no coupling); multiaquifer needs N >= 2"}
    C.save(NAME, res, params, t_start, rows=rows, balance={"max_relative": bal})
