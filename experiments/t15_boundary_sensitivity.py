"""Experiment 15: sensitivity of the results of experiment 12 to the prescribed-head boundaries.
Variants: (1) base (experiment 12); (2) western and eastern boundaries moved 1 km and (3) 3 km farther away
(additional cells grow from 25 m by factor 1.2, properties are extended with the edge values,
boundary heads are unchanged, i.e. the river and canal stages are the same, only farther away);
(4) all prescribed heads 0.5 m higher, (5) 0.5 m lower (land surface unchanged, so evaporation changes).
Every variant is run with (M=16) and without (M=0) aquitard storage.
Run: python experiments/t15_boundary_sensitivity.py"""
import os as _os
_os.makedirs('results/json', exist_ok=True)
import json, os, time
import numpy as np
import multiaquifer as m1

src = open(os.path.join(os.path.dirname(__file__), "t5_heterogeneous.py")).read().split("\nresults_out, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g5, k_fields, well_positions, nx, ny, Lx = t5["g"], t5["k_fields"], t5["well_positions"], t5["nx"], t5["ny"], t5["Lx"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]
K5, Kv5 = k_fields(True)
Kv5 = [Kv5[0] / 1e-3 * Kv0[0], Kv5[1] / 5e-4 * Kv0[1]]
P = {"window": (26, 56), "well_762": (20, 30), "well_1262": (20, 50), "edge": (32, 10)}
# boundary heads of the base variant (west, east) for every aquifer
hL, hR = [18.0, 17.0, 16.5], [16.0, 15.5, 15.0]


def extra_cells(L):
    d, s = [], 0.0
    while s < L:
        d.append(25.0 * 1.2 ** (len(d) + 1)); s += d[-1]
    return d[::-1]


def variant(L_ext, dh):
    pad = extra_cells(L_ext) if L_ext > 0 else []
    p = len(pad)
    dx = np.array(pad + list(g5.dx) + pad[::-1])
    g = m1.Grid(dx, g5.dy, x0=-sum(pad))
    ed = lambda a: np.pad(np.broadcast_to(a, (ny, nx)), ((0, 0), (p, p)), mode="edge")
    K = [ed(k) for k in K5]; Kv = [ed(k) for k in Kv5]
    X = np.broadcast_to(g.xc, (ny, g.nx))
    hd = []
    for k in range(3):
        h = np.where(X < Lx / 2, hL[k], hR[k]) + dh
        hd.append(np.where((np.arange(g.nx) == 0) | (np.arange(g.nx) == g.nx - 1), h, np.nan))
    well_list = [m1.Well(k, j, i + p, Q) for (k, j, i, Q) in well_positions]
    return g, K, Kv, hd, well_list, p


def simulate(g, K, Kv, hd, well_list, p, M):
    """Drawdown = run without wells minus run with wells (both from the same initial state).
    In this way any drift of a not fully steady initial state does not enter the drawdown."""
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], unconfined=True, z_bottom=0.0,
                z_surface=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4, Kv=Kv, bq=bq, Ss=Ss, M=[M, M], hD=hd)
    # Initial state: starting steady_state() directly from a uniform guess on the extended domain
    # converges to a spurious solution (water table below all boundaries). Therefore first a 100-year transient
    # run without wells, then refinement with steady_state(). The steady state does not depend on aquitard storage.
    ys = m1.Solver(m1.Model(g, **{**base, "M": [0, 0]}))
    H0 = ys.steady_state([np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    H0 = ys.simulate(H0, 36500.0, 1.0, 1.2, tau_max=200.0)[0]
    H0 = ys.steady_state(H0)
    obs_list = [(0, j, i + p) for (j, i) in P.values()]
    run_results = []
    for qq in ([], well_list):
        y = m1.Solver(m1.Model(g, well_list=qq, **base))
        if M:
            y._aquitard_initial(H0)
        H, tl, o, bals = y.simulate([h.copy() for h in H0], 365.0, 0.02, 1.12, tau_max=2.0, obs_points=obs_list)
        run_results.append((H, np.asarray(tl), np.asarray(o), float(max(abs(y.balance_error(b)[1]) for b in bals))))
    (H_0, tl_0, o_0, b_0), (H_q, tl, o_q, b_q) = run_results
    assert len(tl_0) == len(tl) and np.allclose(tl_0, tl)
    s1 = (H_0[0] - H_q[0]).reshape(ny, g.nx)[:, p:p + nx]
    s_t = {k: (o_0[:, n] - o_q[:, n]) for n, k in enumerate(P)}
    drift_m = float(np.abs(o_0[-1] - o_0[0]).max())
    return tl, s_t, s1, max(b_0, b_q), drift_m


def time_to_reach(tl, s, d):
    k = np.argmax(s >= d)
    if s[k] < d:
        return None
    return float(tl[0]) if k == 0 else float(np.interp(d, [s[k - 1], s[k]], [tl[k - 1], tl[k]]))


V = {"base": (0, 0.0), "far_1km": (1000, 0.0), "far_3km": (3000, 0.0), "head_+0.5": (0, 0.5), "head_-0.5": (0, -0.5)}
results_out = {}
for label_name, (Le, dh) in V.items():
    t0 = time.time()
    a = variant(Le, dh)
    tl1, st1, s1, b1, d1 = simulate(*a, 16)
    tl0, st0, s0, b0, d0 = simulate(*a, 0)
    r = {"extra_cells_each_side": a[5], "balance_rel_max": max(b1, b0),
         "no_well_water_table_drift_obs_points_max_m": max(d1, d0), "points": {}}
    for k in P:
        x, y_ = st1[k], st0[k]
        t1, t0_ = time_to_reach(tl1, x, 0.01), time_to_reach(tl0, y_, 0.01)
        r["points"][k] = {"s_365_with_storage_m": float(x[-1]), "s_365_no_storage_m": float(y_[-1]),
                            "reduction_365_rel": float((y_[-1] - x[-1]) / y_[-1]) if y_[-1] > 0 else None,
                            "t_1cm_with_storage": t1, "t_1cm_no_storage": t0_,
                            "t_1cm_ratio": (t1 / t0_) if (t1 and t0_) else None}
    d = s0 - s1
    r["diff_365_max_m"] = float(d.max()); r["s1_365_max_with_storage"] = float(s1.max())
    r["time_s"] = round(time.time() - t0)
    results_out[label_name] = r
    print(label_name, json.dumps(r), flush=True)
json.dump(results_out, open("results/json/t15_boundary_sensitivity.json", "w"), indent=1)
