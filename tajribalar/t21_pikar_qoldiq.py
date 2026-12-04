"""T21: nonlinear Picard residuals and evaporation regime switching."""
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import masala1 as m1
from masala1.model import qiymat
from vositalar import q1_uslub as U

T16 = ROOT / "tajribalar" / "t16_pikar_sinov.py"
source = T16.read_text(encoding="utf-8")
prefix = source.split("\nvariants = [", 1)[0]
namespace = {"__file__": str(T16)}
exec(compile(prefix, str(T16), "exec"), namespace)
PicardSolver = namespace["PikarYechuvchi"]


def diagnostic_step(solver, h0_heads, time, tau, max_iterations=50, tol=1e-8):
    model = solver.m
    nc = solver.nc
    layers = solver.N
    area = solver.A
    area_all = np.tile(area, layers)
    storage = np.concatenate([model.S[k].ravel() for k in range(layers)])
    infiltration = model.infiltratsiya(time + tau).ravel()
    rhs_well = np.zeros(layers * nc)
    for well in model.quduqlar:
        rhs_well[well.qatlam * nc + well.j * solver.g.nx + well.i] += (
            qiymat(well.Q, time + tau)
        )
    aquitards = [solver._ajratuvchi(k, tau) for k in range(layers - 1)]
    h0 = np.concatenate(h0_heads)
    h = h0.copy()
    h[solver.berk] = solver.hfix
    free = solver.erkin
    fixed = solver.berk
    previous_mode = (model.z_yer.ravel() - h[:nc]) < model.Delta
    records = []

    for iteration in range(max_iterations):
        linear_heads = [
            h[k * nc:(k + 1) * nc].copy() for k in range(layers)
        ]
        linear_operator, exchange_rhs = solver._operator(linear_heads, aquitards)
        evaporation, evaporation_derivative = model.buglanish(
            linear_heads[0].reshape(solver.g.ny, solver.g.nx)
        )
        evaporation = evaporation.ravel()
        evaporation_derivative = evaporation_derivative.ravel()
        diagonal = storage * area_all / tau
        diagonal[:nc] += evaporation_derivative * area
        rhs = storage * area_all / tau * h0 + exchange_rhs - rhs_well
        rhs[:nc] += (
            infiltration - evaporation
            + evaporation_derivative * linear_heads[0]
        ) * area
        matrix = (linear_operator + sp.diags(diagonal)).tocsr()
        free_matrix = matrix[free][:, free]
        free_rhs = rhs[free] - matrix[free][:, fixed] @ solver.hfix
        candidate = h.copy()
        candidate[free] = spla.spsolve(free_matrix.tocsc(), free_rhs)
        dh_inf = (
            float(np.max(np.abs(candidate - h))) if free.size else 0.0
        )

        evaporation_h, _ = model.buglanish(
            candidate[:nc].reshape(solver.g.ny, solver.g.nx)
        )
        evaporation_h = evaporation_h.ravel()
        nonlinear_operator, nonlinear_exchange = solver._operator(
            [candidate[k * nc:(k + 1) * nc] for k in range(layers)],
            aquitards,
        )
        nonlinear_rhs = storage * area_all / tau * h0
        nonlinear_rhs += nonlinear_exchange - rhs_well
        nonlinear_rhs[:nc] += (infiltration - evaporation_h) * area
        nonlinear_matrix = (
            nonlinear_operator + sp.diags(storage * area_all / tau)
        ).tocsr()
        residual = nonlinear_matrix @ candidate - nonlinear_rhs
        normalized_residual = float(
            np.linalg.norm(residual[free])
            / max(np.linalg.norm(nonlinear_rhs[free]), 1e-300)
        )
        mode = (model.z_yer.ravel() - candidate[:nc]) < model.Delta
        switched = int(np.count_nonzero(mode != previous_mode))
        h = candidate
        previous_mode = mode
        records.append({
            "iteration": iteration + 1,
            "dh_inf_m": dh_inf,
            "normalized_residual": normalized_residual,
            "mode_switched_cells": switched,
        })
        if dh_inf < tol:
            break

    heads = [
        h[k * nc:(k + 1) * nc].copy() for k in range(layers)
    ]
    operator, exchange_rhs = solver._operator(heads, aquitards)
    evaporation, _ = model.buglanish(
        heads[0].reshape(solver.g.ny, solver.g.nx)
    )
    evaporation = evaporation.ravel()
    matrix = (
        operator + sp.diags(storage * area_all / tau)
    ).tocsr()
    rhs = storage * area_all / tau * h0 + exchange_rhs - rhs_well
    rhs[:nc] += (infiltration - evaporation) * area
    residual = matrix @ h - rhs
    stop_residual = float(
        np.linalg.norm(residual[free])
        / max(np.linalg.norm(rhs[free]), 1e-300)
    )

    aquitard_storage = 0.0
    for k in range(layers - 1):
        data = aquitards[k]
        if data.get("alpha") is None:
            continue
        upper, lower = heads[k], heads[k + 1]
        aquitard_heads = (
            data["a"] + data["alpha"] * upper[None, :]
            + data["beta"] * lower[None, :]
        )
        mask = solver.qmask[k]
        aquitard_storage += np.sum((
            model.Ss[k].ravel() * data["dl"] * area
            * (aquitard_heads - solver.u[k]).sum(0)
        )[mask])
        solver.u[k] = np.where(
            mask[None, :], aquitard_heads, solver.u[k]
        )

    # Keys are those expected by masala1 (balans_xatosi).
    balance = {
        "dV_qatlam": float(np.sum((storage * area_all * (h - h0))[free])),
        "dV_ajratuvchi": float(aquitard_storage),
        "W": float(tau * np.sum((infiltration * area)[free[free < nc]])),
        "E": float(tau * np.sum((evaporation * area)[free[free < nc]])),
        "Q": float(tau * np.sum(rhs_well[free]) ),
        "chegara": float(tau * np.sum((operator @ h - exchange_rhs)[fixed]))
    }
    absolute_balance, relative_balance = solver.balans_xatosi(balance)
    return heads, records, stop_residual, abs(relative_balance)


def build_and_run(name, e0, tau_max, fixed_tau=None):
    t5_source = (ROOT / "tajribalar" / "t5_geterogen.py").read_text(encoding="utf-8")
    prefix = t5_source.split("\nnat, R = {}, {}", 1)[0]
    fixture = {}
    exec(compile(prefix, "t5", "exec"), fixture)
    grid = fixture["g"]
    fields = fixture["maydonlar"]
    fixed_heads = fixture["hd"]
    well_locations = fixture["quduq_joy"]
    conductivity, kv_field = fields(True)
    kv = [
        1e-4 * kv_field[0] / 1e-3,
        5e-5 * kv_field[1] / 5e-4,
    ]
    base = {
        "N": 3,
        "K": conductivity,
        "b": [0.0, 15.0, 25.0],
        "S": [0.10, 3e-4, 4e-4],
        "bosimsiz": True,
        "z_tub": 0.0,
        "z_yer": 20.0,
        "E0": e0,
        "Delta": 3.0,
        "nE": 1.5,
        "W": 6e-4,
        "Kv": kv,
        "bq": [15.0, 20.0],
        "Ss": [4e-4, 4e-4],
        "M": [16, 16],
        "hD": fixed_heads,
    }
    no_well_model = m1.Model(grid, quduqlar=[], **base)
    initial_heads = m1.Yechuvchi(no_well_model).statsionar([
        np.full(grid.nc, 17.0),
        np.full(grid.nc, 16.5),
        np.full(grid.nc, 16.0),
    ])
    ground_surface = float(np.median(initial_heads[0]) + 2.7)
    initial_depth = ground_surface - initial_heads[0]
    base["z_yer"] = ground_surface
    wells = [m1.Quduq(k, j, i, value)
             for k, j, i, value in well_locations]
    model = m1.Model(grid, quduqlar=wells, **base)
    solver = PicardSolver(model)
    solver._ajratuvchi_boshlang(initial_heads)

    tau = fixed_tau or 0.02
    growth = 1.0 if fixed_tau is not None else 1.12
    time = 0.0
    step_records = []
    while time < 365.0 - 1e-12:
        tau = min(tau, tau_max, 365.0 - time)
        heads, records, stop_residual, stop_balance = diagnostic_step(
            solver, initial_heads, time, tau
        )
        initial_heads = heads
        depths = ground_surface - heads[0]
        step_records.append({
            "step": len(step_records) + 1,
            "tau_days": tau,
            "records": records,
            "stop_normalized_residual": stop_residual,
            "stop_balance_residual": stop_balance,
            "d_min_m": float(np.min(depths)),
            "d_max_m": float(np.max(depths)),
        })
        time += tau
        tau *= growth
    return ground_surface, initial_depth, step_records


cases = [
    ("base", 1.5e-3, 2.0, None),
    ("evaporation_5mm_day", 5e-3, 2.0, None),
    ("evaporation_10mm_day", 1e-2, 2.0, None),
    ("tau_10_days", 1.5e-3, 10.0, 10.0),
    ("tau_30_days", 1.5e-3, 30.0, 30.0),
]
rows = []
all_steps = {}
for name, e0, tau_max, fixed_tau in cases:
    ground_surface, initial_depth, steps = build_and_run(
        name, e0, tau_max, fixed_tau
    )
    iteration_counts = [len(step["records"]) for step in steps]
    switched_per_step = [
        sum(record["mode_switched_cells"] for record in step["records"])
        for step in steps
    ]
    row = {
        "case": name,
        "steps": len(steps),
        "max_iterations": max(iteration_counts),
        "average_iterations": float(np.mean(iteration_counts)),
        "max_mode_switches_per_step": max(switched_per_step),
        "total_mode_switched_cells": sum(switched_per_step),
        "stop_max_normalized_residual": max(
            step["stop_normalized_residual"] for step in steps
        ),
        "stop_max_balance_residual": max(
            step["stop_balance_residual"] for step in steps
        ),
        "ground_surface_m": ground_surface,
        "initial_d_min_m": float(np.min(initial_depth)),
        "initial_d_max_m": float(np.max(initial_depth)),
        "initial_cells_below_Delta": int(np.count_nonzero(initial_depth < 3.0)),
        "d_min_m": min(step["d_min_m"] for step in steps),
        "d_max_m": max(step["d_max_m"] for step in steps),
    }
    rows.append(row)
    all_steps[name] = {"steps": steps}
    print(json.dumps(row, ensure_ascii=False), flush=True)

os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)
results = {"table": rows, "iteration_records": all_steps}
with open("natijalar/json/t21_pikar_qoldiq.json", "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)
with open("natijalar/csv/t21_pikar_qoldiq.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = list(rows[0])
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)

heavy = max(rows, key=lambda row: row["max_mode_switches_per_step"])
heavy_name = heavy["case"]
heaviest_step = max(
    all_steps[heavy_name]["steps"],
    key=lambda step: sum(
        record["mode_switched_cells"] for record in step["records"]
    ),
)
U.qollash()
fig, ax = plt.subplots(figsize=(U.W1, 2.4))
records = heaviest_step["records"]
ax.semilogy(
    [record["iteration"] for record in records],
    [record["dh_inf_m"] for record in records],
    marker="o", label=r"$\|\Delta h\|_\infty$",
)
ax.semilogy(
    [record["iteration"] for record in records],
    [record["normalized_residual"] for record in records],
    marker="s", label="Normalized nonlinear residual",
)
ax.semilogy(
    [record["iteration"] for record in records],
    [max(record["mode_switched_cells"], 1e-12) for record in records],
    marker="^", label="Mode-switched cells",
)
ax.set_xlabel("Picard iteration")
ax.set_ylabel("Value")
ax.set_title(heavy_name)
U.oxiriga_yorliq(ax)
U.saqlash(fig, "natijalar/grafiklar/t21_pikar_qoldiq_en.png")
