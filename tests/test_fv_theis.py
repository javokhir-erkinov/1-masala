"""Finite-volume code (multiaquifer.Solver) against the Theis solution.

Configuration: one confined aquifer (T = 100 m2/d, S = 1e-4, Q = 500 m3/d) represented as N = 2 with
the second layer inactive; telescopic grid 5 km, central cell 2 m, growth 1.2; tau0 = 1e-3 d, steps
growing by 1.1 to t = 1 d. Metric: max |s_fv - s_Theis| / max s_Theis over t >= 1e-3 d at the cell
centres nearest to 10, 30 and 100 m.

Observed values (results/revision/r5_fv_analytic.json, case test_configuration_theis):
0.0459, 0.0295, 0.0061. Tolerances below allow about 20 % above these values.
"""
import functools

import numpy as np

import multiaquifer as m1
from multiaquifer import analytical

T, S, Q, B = 100.0, 1e-4, 500.0, 10.0
TOL = {10.0: 0.055, 30.0: 0.035, 100.0: 0.0075}


@functools.lru_cache(maxsize=1)
def _run():
    dx = m1.Grid.telescopic(5000.0, 2.0, 1.2)
    g = m1.Grid(dx, dx)
    c = g.nx // 2
    obs = {r: int(np.argmin(abs(g.xc - (g.xc[c] + r)))) for r in TOL}
    mo = m1.Model(g, N=2, K=[T / B, 1.0], b=[B, 1.0], S=[S, 1e-4], unconfined=False, active=[True, False],
                  M=[0], well_list=[m1.Well(0, c, c, Q)])
    y = m1.Solver(mo)
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * 2, 1.0, 1e-3, 1.1, obs_points=[(0, c, i) for i in obs.values()])
    return g, c, obs, tl, o, y, bals


def test_fv_theis_relative_to_max():
    g, c, obs, tl, o, y, bals = _run()
    t = tl[1:]
    keep = t >= 1e-3
    for n, (r_nominal, i) in enumerate(obs.items()):
        r = g.xc[i] - g.xc[c]
        se = analytical.theis(r, t[keep], T, S, Q)
        sn = -o[1:, n][keep]
        err = np.max(np.abs(sn - se)) / se.max()
        assert err < TOL[r_nominal], (r_nominal, err)


def test_fv_theis_balance():
    *_, y, bals = _run()
    assert max(abs(y.balance_error(b)[1]) for b in bals) < 1e-10
    assert all(b["picard_converged"] for b in bals)
