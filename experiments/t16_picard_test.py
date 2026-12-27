import csv
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import multiaquifer as m1
from multiaquifer.model import value_at

os.makedirs("results/json", exist_ok=True)
os.makedirs("results/csv", exist_ok=True)

src = open(os.path.join(os.path.dirname(__file__), "t5_heterogeneous.py")).read().split("\nresults_out, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, k_fields, hd, well_positions, nx, ny = t5["g"], t5["k_fields"], t5["hd"], t5["well_positions"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]
bq = [15.0, 20.0]
Ss = [4e-4, 4e-4]


class PicardSolver(m1.Solver):
    def advance(s, H0, t, tau, maxit=50, tol=1e-8, relax=1.0):
        relax = getattr(s, "_relax", relax)
        m, nc, N, A = s.m, s.nc, s.N, s.A
        AN = np.tile(A, N)
        if s.u[0] is None and any(Mk > 0 for Mk in m.M):
            s._aquitard_initial(H0)
        aj = [s._aquitard_condense(k, tau) for k in range(N - 1)]
        h0 = np.concatenate(H0)
        Sv = np.concatenate([m.S[k].ravel() for k in range(N)])
        W = m.recharge_at(t + tau).ravel()
        Qv = np.zeros(N * nc)
        for w in m.well_list:
            Qv[w.aquifer_index * nc + w.j * s.g.nx + w.i] += value_at(w.Q, t + tau)
        h = h0.copy()
        h[s.fixed_idx] = s.hfix
        free, fx = s.free_idx, s.fixed_idx
        dmax = 0.0
        residual_norm = 0.0
        for it in range(maxit):
            Hk_lin = [h[k * nc:(k + 1) * nc].copy() for k in range(N)]
            L, r = s._operator(Hk_lin, aj)
            E, dE = m.evaporation_at(Hk_lin[0].reshape(s.g.ny, s.g.nx))
            E, dE = E.ravel(), dE.ravel()
            diag = Sv * AN / tau
            diag[:nc] += dE * A
            rhs = Sv * AN / tau * h0 + r - Qv
            rhs[:nc] += (W - E + dE * Hk_lin[0]) * A
            Mtx = (L + sp.diags(diag)).tocsr()
            Aff = Mtx[free][:, free]
            b = rhs[free] - Mtx[free][:, fx] @ s.hfix
            candidate = h.copy()
            candidate[free] = spla.spsolve(Aff.tocsc(), b)
            dmax = float(np.max(np.abs(candidate - h))) if free.size else 0.0
            h[free] = h[free] + relax * (candidate[free] - h[free])
            residual = Mtx[free] @ h - rhs[free]
            residual_norm = float(np.linalg.norm(residual))
            if dmax < tol:
                break

        Hk = [h[k * nc:(k + 1) * nc] for k in range(N)]
        L, r = s._operator(Hk, aj)
        E, dE = m.evaporation_at(Hk[0].reshape(s.g.ny, s.g.nx))
        E, dE = E.ravel(), dE.ravel()
        Elin = (E + dE * (h[:nc] - Hk[0])) * A
        dV_aqt = 0.0
        for k in range(N - 1):
            d = aj[k]
            if d.get("alpha") is None:
                continue
            ht, hb = Hk[k], Hk[k + 1]
            un = d["a"] + d["alpha"] * ht[None, :] + d["beta"] * hb[None, :]
            msk = s.qmask[k]
            dV_aqt += np.sum((m.Ss[k].ravel() * d["dl"] * A * (un - s.u[k]).sum(0))[msk])
            s.u[k] = np.where(msk[None, :], un, s.u[k])
        bal = dict(
            t=t + tau,
            dV_aquifer=float(np.sum((Sv * AN * (h - h0))[free])),
            dV_aquitard=float(dV_aqt),
            W=float(tau * np.sum((W * A)[free[free < nc]])),
            E=float(tau * np.sum(Elin[free[free < nc]])),
            Q=float(tau * np.sum(Qv[free])),
            boundary=0.0,
            iter=it + 1,
            dmax=float(dmax),
            residual_norm=float(residual_norm),
        )
        if s.fixed_idx.size:
            bal["boundary"] = float(tau * np.sum((L @ h - r)[s.fixed_idx]))
        satmin = float(np.min(Hk[0].reshape(s.g.ny, s.g.nx) - m.z_bottom))
        bal["sat_min"] = satmin
        bal["b_min_worked"] = bool(satmin <= m.b_min * (1.0 + 1e-8))
        return Hk, bal


def compute_variant(label_name, E0, tau_max, z_surface, K1_factor=None, well_factor=1.0, relax=1.0):
    K, Kv = k_fields(True)
    if K1_factor is not None:
        X, Y = np.meshgrid(g.xc, g.yc)
        lx, ly, ax, ay = 800.0, 600.0, 300.0, 150.0
        ell = ((X-lx)/ax)**2 + ((Y-ly)/ay)**2 < 1
        K[0] = 8.0 * np.where(ell, K1_factor, 1.0)
        line = abs(Y - (350.0 + 100.0 * np.sin(2*np.pi*X/2000.0))) < 60
        K[0] = np.where(line, 8.0*2.5, K[0])
    Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
    wells = [m1.Well(k, j, i, well_factor * Q) for k, j, i, Q in well_positions]
    base = dict(N=3, K=K, b=[0.0,15.0,25.0], S=[0.10,3e-4,4e-4],
                unconfined=True, z_bottom=0.0, z_surface=z_surface,
                E0=E0, Delta=3.0, nE=1.5, W=6e-4,
                Kv=Kv, bq=bq, Ss=Ss, M=[16,16], hD=hd, well_list=wells)
    # as in T6: steady state without the wells, then the run in time with the wells.
    base_no_wells = dict(base)
    base_no_wells["well_list"] = []
    initial_model = m1.Model(g, **base_no_wells)
    H0 = m1.Solver(initial_model).steady_state(
        [np.full(g.nc,17.0), np.full(g.nc,16.5), np.full(g.nc,16.0)])
    y = PicardSolver(m1.Model(g, **base))
    y._relax = relax
    expected_kv = [Kv0[0] * k_fields(True)[1][0] / 1e-3,
                   Kv0[1] * k_fields(True)[1][1] / 5e-4]
    t6_match = {
        "unconfined": bool(y.m.unconfined is True),
        "E0_matches_variant": bool(y.m.E0 == E0),
        "Delta": bool(y.m.Delta == 3.0),
        "nE": bool(y.m.nE == 1.5),
        "z_surface_matches_variant": bool(np.all(y.m.z_surface == z_surface)),
        "W": bool(np.all(y.m.recharge_at(0.0) == 6e-4)),
        "Kv": bool(all(np.allclose(a,b,rtol=1e-15,atol=0.0) for a,b in zip(y.m.Kv,expected_kv))),
        "bq": bool(np.array_equal(np.array([a[0,0] for a in y.m.bq]),np.array([15.0,20.0]))),
        "Ss": bool(all(np.all(a == b) for a,b in zip(y.m.Ss,Ss))),
        "M": bool(y.m.M == [16,16]),
        "initial_steady_no_wells": bool(initial_model.well_list == []),
    }
    if not all(t6_match.values()):
        raise AssertionError(f"the T16 model does not match the base parameters of t6: {t6_match}")
    y._aquitard_initial(H0)
    H, tl, obs, bals = y.simulate(H0, 365.0, 0.02, 1.12, tau_max=tau_max,
                               obs_points=[(1,20,30),(1,20,40),(0,20,40),(2,28,40)],
                               maxit=50, tol=1e-8)
    step_sizes = np.diff(tl)
    actual = {
        "E0_m_d": float(E0),
        "z_ground_m": float(z_surface),
        "tau0_d": 0.02,
        "tau_growth": 1.12,
        "tau_max_d": float(tau_max),
        "t_end_d": 365.0,
        "K1_lens_ratio": float(K1_factor if K1_factor is not None else 0.25),
        "wells_Q_m3_d": [
            {"aquifer": int(k), "j": int(j), "i": int(i), "Q": float(well_factor*Q)}
            for k,j,i,Q in well_positions
        ],
        "well_discharge_total_m3_d": float(sum(well_factor*q[3] for q in well_positions)),
        "n_steps": int(len(step_sizes)),
        "largest_step_d": float(np.max(step_sizes)),
        "initial_h_steady_no_wells": True,
        "t6_base_parameters_match": t6_match,
    }
    return y, H, tl, bals, actual


variants = [
    ("base", 1.5e-3, 2.0, 20.0, None, 1.0),
    ("evaporation_0.0075", 7.5e-3, 2.0, 20.0, None, 1.0),
    ("evaporation_0.015", 1.5e-2, 2.0, 20.0, None, 1.0),
    ("ground_18.5m_delta_3", 1.5e-3, 2.0, 18.5, None, 1.0),
    ("tau_10", 1.5e-3, 10.0, 20.0, None, 1.0),
    ("tau_30", 1.5e-3, 30.0, 20.0, None, 1.0),
    ("K1_lens_0.025", 1.5e-3, 2.0, 20.0, 0.025, 1.0),
    ("wells_2x", 1.5e-3, 2.0, 20.0, None, 2.0),
]

results_out = {"variants": {}, "base_comparison": {}}
table_rows = []
actual_parameters = {}
for args in variants:
    label_name = args[0]
    y, H, tl, bals, actual = compute_variant(*args)
    iters = np.array([b["iter"] for b in bals])
    dmaxs = np.array([b["dmax"] for b in bals])
    residuals = np.array([b["residual_norm"] for b in bals])
    satmins = np.array([b["sat_min"] for b in bals])
    nc = y.nc
    failed = iters >= 50
    relax_row = None
    if failed.any():
        relax_args = list(args)
        relax_args[0] = label_name + "_relax_0.7"
        yr, Hr, tlr, br, _actualr = compute_variant(*relax_args, relax=0.7)
        ir = np.array([b["iter"] for b in br])
        relax_row = {"variant": relax_args[0],
                     "max_iterations": int(ir.max()),
                     "mean_iterations": float(ir.mean()),
                     "steps_not_converged": int(np.sum(ir >= 50)),
                     "largest_balance_residual": float(max(abs(yr.balance_error(b)[1]) for b in br)),
                     "min_thickness": float(np.min([b["sat_min"] for b in br]))}
    relmax = max(abs(y.balance_error(b)[1]) for b in bals)
    row = {
        "variant": label_name,
        "parameters_and_steps": actual,
        "max_iterations": int(iters.max()),
        "mean_iterations": float(iters.mean()),
        "steps_not_converged": int(failed.sum()),
        "largest_balance_residual": float(relmax),
        "one_step_largest_abs_h_change": float(dmaxs.max()),
        "largest_linearised_residual_norm": float(residuals.max()),
        "aquifer1_min_thickness": float(satmins.min()),
        "b_min_active": bool(np.any(satmins <= y.m.b_min*(1+1e-8))),
        "relaxation_0.7_result": relax_row,
    }
    results_out["variants"][label_name] = row
    actual_parameters[label_name] = actual
    table_rows.append(row)
    print(json.dumps(row, ensure_ascii=False, indent=1))

base_param = actual_parameters["base"]
assert actual_parameters["tau_10"]["n_steps"] != base_param["n_steps"]
assert not np.isclose(actual_parameters["tau_10"]["largest_step_d"],
                      base_param["largest_step_d"])
assert not np.isclose(actual_parameters["tau_30"]["largest_step_d"],
                      actual_parameters["tau_10"]["largest_step_d"])
assert np.isclose(actual_parameters["tau_10"]["largest_step_d"],10.0)
assert actual_parameters["tau_30"]["largest_step_d"] == 30.0
assert actual_parameters["evaporation_0.0075"]["E0_m_d"] != base_param["E0_m_d"]
assert actual_parameters["evaporation_0.015"]["E0_m_d"] != base_param["E0_m_d"]
assert actual_parameters["ground_18.5m_delta_3"]["z_ground_m"] != base_param["z_ground_m"]
assert actual_parameters["K1_lens_0.025"]["K1_lens_ratio"] != base_param["K1_lens_ratio"]
assert actual_parameters["wells_2x"]["well_discharge_total_m3_d"] == 2*base_param["well_discharge_total_m3_d"]
results_out["base_comparison"] = {
    "t6_unconfined_Delta_nE_W_bq_Ss_M_match": True,
    "variant_parameters_and_actual_steps_checked": True,
    "tau_10_n_steps_and_largest_step_differ_from_base": True,
    "tau_30_actual_largest_step_30_d": True,
    "n_steps_per_variant": {
        label_name: param_set["n_steps"]
        for label_name, param_set in actual_parameters.items()
    },
    "largest_step_d_per_variant": {
        label_name: param_set["largest_step_d"]
        for label_name, param_set in actual_parameters.items()
    },
}

with open("results/json/t16_picard_test.json", "w", encoding="utf-8") as f:
    json.dump(results_out, f, ensure_ascii=False, indent=1)

with open("results/csv/t16_picard_test.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = ["variant","max_iterations","mean_iterations","n_steps","largest_step_d","steps_not_converged",
              "largest_balance_residual","one_step_largest_abs_h_change",
              "largest_linearised_residual_norm","aquifer1_min_thickness","b_min_active"]
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for row in table_rows:
        w.writerow({**{k: row[k] for k in fields if k in row},
                    "n_steps": row["parameters_and_steps"]["n_steps"],
                    "largest_step_d": row["parameters_and_steps"]["largest_step_d"]})
