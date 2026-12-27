"""T21 of the first release: true residual of the Picard iteration."""
import csv, json, os, sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import multiaquifer as m1
from tools import q1_style as U
T16 = ROOT / "experiments" / "t16_picard_test.py"

# the variables and the function compute_variant of t16 are loaded into this script
# without running the computations of t16.
src = T16.read_text(encoding="utf-8")
prefix = src.split("\nvariants = [", 1)[0]
t16 = {"__file__": str(T16)}
exec(compile(prefix, str(T16), "exec"), t16)
PicardSolver = t16["PicardSolver"]
compute_variant = t16["compute_variant"]


def diagnostic_step(y, H0, t, tau, maxit=50, tol=1e-8):
    m, nc, N, A = y.m, y.nc, y.N, y.A
    AN = np.tile(A, N)
    h0 = np.concatenate(H0)
    Sv = np.concatenate([m.S[k].ravel() for k in range(N)])
    W = m.recharge_at(t + tau).ravel()
    Qv = np.zeros(N * nc)
    from multiaquifer.model import value_at
    for w in m.well_list:
        Qv[w.aquifer_index * nc + w.j * y.g.nx + w.i] += value_at(w.Q, t + tau)
    aj = [y._aquitard_condense(k, tau) for k in range(N - 1)]
    h = h0.copy()
    h[y.fixed_idx] = y.hfix
    free, fixed = y.free_idx, y.fixed_idx
    records = []
    previous_mode = (m.z_surface.ravel() - h[:nc]) < m.Delta

    for it in range(maxit):
        Hlin = [h[k * nc:(k + 1) * nc].copy() for k in range(N)]
        L, r = y._operator(Hlin, aj)
        E, dE = m.evaporation_at(Hlin[0].reshape(y.g.ny, y.g.nx))
        E, dE = E.ravel(), dE.ravel()
        diag = Sv * AN / tau
        diag[:nc] += dE * A
        rhs = Sv * AN / tau * h0 + r - Qv
        rhs[:nc] += (W - E + dE * Hlin[0]) * A
        Mtx = (L + sp.diags(diag)).tocsr()
        Aff = Mtx[free][:, free]
        b = rhs[free] - Mtx[free][:, fixed] @ y.hfix
        hn = h.copy()
        hn[free] = spla.spsolve(Aff.tocsc(), b)

        dmax = float(np.max(np.abs(hn - h))) if free.size else 0.0
        # nonlinear residual at the iterate h itself.
        E_h, dE_h = m.evaporation_at(hn[:nc].reshape(y.g.ny, y.g.nx))
        E_h = E_h.ravel()
        L_h, r_h = y._operator([hn[k * nc:(k + 1) * nc] for k in range(N)], aj)
        exact_diag = Sv * AN / tau
        exact_rhs = Sv * AN / tau * h0 + r_h - Qv
        exact_rhs[:nc] += (W - E_h) * A
        exact_A = (L_h + sp.diags(exact_diag)).tocsr()
        resid = exact_A @ hn - exact_rhs
        norm_res = float(np.linalg.norm(resid[free]) / max(np.linalg.norm(exact_rhs[free]), 1e-300))

        mode = (m.z_surface.ravel() - hn[:nc]) < m.Delta
        switched = int(np.count_nonzero(mode != previous_mode))
        h = hn
        previous_mode = mode
        records.append({
            "iteration": it + 1,
            "dh_inf_m": dmax,
            "normalised_residual": norm_res,
            "regime_switch_cells": switched,
        })
        if dmax < tol:
            break

    Hn = [h[k * nc:(k + 1) * nc].copy() for k in range(N)]
    L, r = y._operator(Hn, aj)
    E, dE = m.evaporation_at(Hn[0].reshape(y.g.ny, y.g.nx))
    E, dE = E.ravel(), dE.ravel()
    exact_diag = Sv * AN / tau
    exact_A = (L + sp.diags(exact_diag)).tocsr()
    exact_rhs = Sv * AN / tau * h0 + r - Qv
    exact_rhs[:nc] += (W - E) * A
    resid = exact_A @ h - exact_rhs
    norm_res = float(np.linalg.norm(resid[free]) / max(np.linalg.norm(exact_rhs[free]), 1e-300))

    dV_aqt = 0.0
    for k in range(N - 1):
        d = aj[k]
        if d.get("alpha") is None:
            continue
        ht, hb = Hn[k], Hn[k + 1]
        un = d["a"] + d["alpha"] * ht[None, :] + d["beta"] * hb[None, :]
        msk = y.qmask[k]
        dV_aqt += np.sum((m.Ss[k].ravel() * d["dl"] * A * (un - y.u[k]).sum(0))[msk])
        y.u[k] = np.where(msk[None, :], un, y.u[k])
    bal = dict(
        dV_aquifer=float(np.sum((Sv * AN * (h-h0))[free])),
        dV_aquitard=float(dV_aqt),
        W=float(tau * np.sum((W*A)[free[free < nc]])),
        E=float(tau * np.sum((E*A)[free[free < nc]])),
        Q=float(tau * np.sum(Qv[free]))
    )
    bal["boundary"] = float(tau * np.sum((L @ h-r)[fixed]))
    pumped = float(tau * np.sum(Qv))
    abs_balance, _ = y.balance_error(bal)
    balance_rel = abs(abs_balance) / max(abs(pumped), 1e-300)
    return Hn, records, norm_res, balance_rel


def run_variant(name, E0, tau_max, z_surface, z_adjust=False):
    _, H, tl, bals, actual = compute_variant(name, E0, tau_max, z_surface)
    # to rebuild H and the initial state H0 (steady state without wells, from the solver of t16)
    # the parameters of the variant are taken with the base of t16.
    y = m1.Solver(actual_model if False else m1.Model)
    return None


def build_and_run(name, E0, tau_max, tau_fixed=None, E_adjust=False):
    # steady state without wells again, from the base field and model of t16.
    src_t5 = (ROOT / "experiments" / "t5_heterogeneous.py").read_text(encoding="utf-8")
    prefix_t5 = src_t5.split("\nresults_out, R = {}, {}", 1)[0]
    t5 = {}
    exec(compile(prefix_t5, "t5", "exec"), t5)
    g = t5["g"]; k_fields = t5["k_fields"]; hd = t5["hd"]; well_positions = t5["well_positions"]
    K, Kv_field = k_fields(True)
    Kv = [1e-4 * Kv_field[0] / 1e-3, 5e-5 * Kv_field[1] / 5e-4]
    base = dict(N=3, K=K, b=[0.0,15.0,25.0], S=[0.10,3e-4,4e-4],
                unconfined=True, z_bottom=0.0, z_surface=20.0, E0=E0,
                Delta=3.0, nE=1.5, W=6e-4, Kv=Kv,
                bq=[15.0,20.0], Ss=[4e-4,4e-4], M=[16,16], hD=hd)
    no_wells = m1.Model(g, well_list=[], **base)
    H0 = m1.Solver(no_wells).steady_state(
        [np.full(g.nc,17.0), np.full(g.nc,16.5), np.full(g.nc,16.0)])
    z_initial = float(np.median(H0[0]) + 2.7)
    initial_d = z_initial - H0[0]
    base["z_surface"] = z_initial
    wells = [m1.Well(k,j,i,Q) for k,j,i,Q in well_positions]
    model = m1.Model(g, well_list=wells, **base)
    y = PicardSolver(model)
    y._aquitard_initial(H0)

    tau0 = 0.02
    step_growth = 1.12
    if tau_fixed is not None:
        tau0 = float(tau_fixed)
        step_growth = 1.0
    tau = tau0
    t = 0.0
    step_records = []
    while t < 365.0 - 1e-12:
        tau = min(tau, tau_max, 365.0-t)
        Hn, records, stop_norm, stop_balance = diagnostic_step(y, H0, t, tau)
        H0 = Hn
        step_records.append({
            "step": len(step_records)+1, "tau": tau,
            "records": records, "stop_norm": stop_norm,
            "stop_balance": stop_balance,
            "d_min": float(np.min(z_initial-Hn[0])),
            "d_max": float(np.max(z_initial-Hn[0])),
        })
        t += tau
        tau *= step_growth
    return y, z_initial, H0, step_records, initial_d


cases = [
    ("base", 1.5e-3, 2.0, None),
    ("evaporation_5mm_d", 5e-3, 2.0, None),
    ("evaporation_10mm_d", 1e-2, 2.0, None),
    ("tau_10_d", 1.5e-3, 10.0, 10.0),
    ("tau_30_d", 1.5e-3, 30.0, 30.0),
]
rows = []
all_step_records = {}
for name, E0, tau_max, fixed in cases:
    y, zs, H_final, steps, initial_d = build_and_run(name, E0, tau_max, fixed)
    it_counts = [len(s["records"]) for s in steps]
    switch_counts = [s["records"][-1]["regime_switch_cells"] if s["records"] else 0 for s in steps]
    max_step_switch = max((sum(r["regime_switch_cells"] for r in s["records"]) for s in steps), default=0)
    total_switch = sum(sum(r["regime_switch_cells"] for r in s["records"]) for s in steps)
    max_stop_norm = max((s["stop_norm"] for s in steps), default=0.0)
    max_stop_balance = max((s["stop_balance"] for s in steps), default=0.0)
    row = {"state": name, "steps": len(steps),
           "max_iterations": max(it_counts, default=0),
           "mean_iterations": float(np.mean(it_counts)) if it_counts else 0.0,
           "regime_max_per_step": max_step_switch,
           "regime_cells_total": total_switch,
           "max_normalised_residual_at_stop": max_stop_norm,
           "max_balance_residual_at_stop": max_stop_balance,
           "ground_level_m": float(zs),
           "initial_d_min_m": float(np.min(initial_d)),
           "initial_d_max_m": float(np.max(initial_d)),
           "initial_cells_d_below_D": int(np.count_nonzero(initial_d < 3.0)),
           "d_min_m": min(s["d_min"] for s in steps),
           "d_max_m": max(s["d_max"] for s in steps)}
    rows.append(row)
    all_step_records[name] = {"steps": steps}
    print(json.dumps(row, ensure_ascii=False), flush=True)

os.makedirs("results/json", exist_ok=True)
os.makedirs("results/csv", exist_ok=True)
results_out = {"tables": rows, "depth_and_regime": all_step_records}
with open("results/json/t21_picard_residual.json", "w", encoding="utf-8") as f:
    json.dump(results_out, f, ensure_ascii=False, indent=2)
with open("results/csv/t21_picard_residual.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = list(rows[0].keys())
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

# iterations of the step with the most switches of the evaporation mode.
heavy = max(rows, key=lambda r: r["regime_max_per_step"])
name = heavy["state"]
step = max(all_step_records[name]["steps"],
           key=lambda s: sum(r["regime_switch_cells"] for r in s["records"]))
rec = step["records"]
U.apply_style()
fig, ax = plt.subplots(figsize=(U.W1, 2.4))
ax.semilogy([r["iteration"] for r in rec], [r["dh_inf_m"] for r in rec], marker="o", label=r"$||\Delta h||_\infty$")
ax.semilogy([r["iteration"] for r in rec], [r["normalised_residual"] for r in rec], marker="s", label="normalized residual")
switches = [r["regime_switch_cells"] for r in rec]
ax.semilogy([r["iteration"] for r in rec],
            [max(s, 1e-12) for s in switches], marker="^", label="mode switches")
ax.set_xlabel("Iteration")
ax.set_ylabel("Value")
ax.set_title(name)
U.end_labels(ax)
U.save_figure(fig, "results/graphs/t21_picard_residual_en.png")
