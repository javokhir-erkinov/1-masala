"""T22: sensitivity to well-cell size and Peaceman radius."""
import csv
import json
import os

import numpy as np

import masala1 as m1
from masala1 import etalon

T = [200.0, 100.0, 300.0]
S = [2e-4, 1e-4, 3e-4]
KV = [2e-3, 1e-3]
BQ = [5.0, 8.0]
SS = [1e-4, 1e-4]
Q = 500.0
TIMES = [0.1, 1.0, 10.0]
RADII = [10.0, 30.0, 100.0, 300.0]
DX_VALUES = [40.0, 20.0, 10.0, 5.0, 2.5]


def run_grid(dx_w, tau0, growth):
    dx = m1.Tor.teleskop(20000.0, dx_w, 1.15)
    grid = m1.Tor(dx, dx)
    center = grid.nx // 2
    model = m1.Model(
        grid, N=3, K=[value / 10 for value in T], b=[10.0] * 3,
        S=S, bosimsiz=False, Kv=KV, bq=BQ, Ss=SS, M=[20, 20],
        quduqlar=[m1.Quduq(1, center, center, Q)],
    )
    solver = m1.Yechuvchi(model)
    observations = [(k, center, int(np.argmin(abs(grid.xc - (grid.xc[center] + r)))))
                    for k in range(3) for r in RADII]
    observations.append((1, center, center))

    heads = [np.zeros(grid.nc) for _ in range(3)]
    times = [0.0]
    values = [np.array([heads[k][j * grid.nx + i] for k, j, i in observations])]
    targets = [0.1, 1.0, 10.0]
    target_index = 0
    time = 0.0
    tau = tau0
    target_time_difference = 0.0
    while time < 10.0 - 1e-12:
        upper = targets[target_index] if target_index < len(targets) else 10.0
        tau = min(tau, upper - time, 10.0 - time)
        heads, _ = solver.qadam(heads, time, tau)
        time += tau
        if target_index < len(targets) and time >= targets[target_index] - 1e-10:
            # Actual end-of-step time before it is snapped to the target.
            target_time_difference = max(
                target_time_difference, abs(time - targets[target_index])
            )
            time = targets[target_index]
            times.append(time)
            values.append(np.array([heads[k][j * grid.nx + i]
                                    for k, j, i in observations]))
            target_index += 1
        tau = min(tau * growth, 2.0)
    return (grid, center, heads, np.asarray(times), np.asarray(values),
            target_time_difference)


def point_errors(grid, center, times, values, radius):
    index = int(np.argmin(abs(grid.xc - (grid.xc[center] + radius))))
    actual_radius = grid.xc[index] - grid.xc[center]
    result = {}
    column = len(RADII) + RADII.index(radius)
    for target in TIMES:
        row_index = int(np.where(np.isclose(times, target, rtol=0.0, atol=1e-9))[0][0])
        exact = float(etalon.kop_qatlam(
            actual_radius, [target], T, S, KV, BQ, SS, [0, Q, 0]
        )[0, 1])
        numerical = float(-values[row_index, column])
        result[str(target)] = {
            "exact_radius_m": actual_radius,
            "exact_m": exact,
            "numerical_m": numerical,
            "absolute_m": abs(numerical - exact),
            "relative_percent": 100 * abs(numerical - exact) / max(abs(exact), 1e-30),
        }
    return result


rows = []
max_target_time_difference = 0.0
for dx_w in DX_VALUES:
    coarse = run_grid(dx_w, 1e-4, 1.20)
    fine = run_grid(dx_w, 1e-5, 1.05)
    grid, center, heads, fine_times, fine_values, fine_time_difference = fine
    (coarse_grid, coarse_center, _, coarse_times, coarse_values,
     coarse_time_difference) = coarse
    max_target_time_difference = max(
        max_target_time_difference, fine_time_difference, coarse_time_difference
    )
    row = {
        "dx_w_m": dx_w,
        "nx": grid.nx,
        "fine": {},
        "coarse": {},
        "well": {},
    }
    for radius in RADII:
        if radius >= 2 * dx_w:
            row["fine"][str(radius)] = point_errors(
                grid, center, fine_times, fine_values, radius
            )
            row["coarse"][str(radius)] = point_errors(
                coarse_grid, coarse_center, coarse_times, coarse_values, radius
            )
        else:
            row["fine"][str(radius)] = "r < 2*dx_w"
            row["coarse"][str(radius)] = "r < 2*dx_w"

    re = 0.198 * dx_w
    well_values = {}
    for target in TIMES:
        row_index = int(np.where(np.isclose(fine_times, target, rtol=0.0, atol=1e-9))[0][0])
        exact = float(etalon.kop_qatlam(
            re, [target], T, S, KV, BQ, SS, [0, Q, 0]
        )[0, 1])
        numerical = float(-fine_values[row_index, -1])
        well_values[str(target)] = {
            "exact_m": exact,
            "numerical_m": numerical,
            "absolute_m": abs(numerical - exact),
            "relative_percent": 100 * abs(numerical - exact) / max(abs(exact), 1e-30),
        }
    row["well"] = {"re_m": re, "times": well_values}
    rows.append(row)
    print(json.dumps(row, ensure_ascii=False), flush=True)

# A separate run with a 5-cell x 5-cell uniform well neighborhood:
# exactly five 5 m cells in each direction, the well in the middle one,
# then the same 1.15 telescope outward.
telescope_dx = m1.Tor.teleskop(20000.0, 5.0, 1.15)
outer_dx = telescope_dx[telescope_dx.size // 2 + 1:]  # growth part, from 5.75 m
uniform_dx = np.concatenate([outer_dx[::-1], np.full(5, 5.0), outer_dx])
uniform_grid = m1.Tor(uniform_dx, uniform_dx)
uniform_center = outer_dx.size + 2
assert uniform_center == uniform_grid.nx // 2
assert np.all(uniform_dx[uniform_center - 2:uniform_center + 3] == 5.0)
assert uniform_dx[uniform_center - 3] > 5.0 and uniform_dx[uniform_center + 3] > 5.0
uniform_central_dx = uniform_dx[uniform_center - 7:uniform_center + 8]
print("uniform 5x5 grid: nx =", uniform_grid.nx, "center =", uniform_center,
      "central 15 dx =", np.round(uniform_central_dx, 4).tolist(), flush=True)
uniform_model = m1.Model(
    uniform_grid, N=3, K=[value / 10 for value in T], b=[10.0] * 3,
    S=S, bosimsiz=False, Kv=KV, bq=BQ, Ss=SS, M=[20, 20],
    quduqlar=[m1.Quduq(1, uniform_center, uniform_center, Q)],
)
uniform_solver = m1.Yechuvchi(uniform_model)
uniform_heads = [np.zeros(uniform_grid.nc) for _ in range(3)]
uniform_values = {}
time = 0.0
tau = 1e-5
for target in TIMES:
    while time < target - 1e-12:
        tau = min(tau, target - time)
        uniform_heads, _ = uniform_solver.qadam(uniform_heads, time, tau)
        time += tau
        tau = min(tau * 1.05, 2.0)
    max_target_time_difference = max(max_target_time_difference, abs(time - target))
    time = target
    exact = float(etalon.kop_qatlam(
        0.99, [target], T, S, KV, BQ, SS, [0, Q, 0]
    )[0, 1])
    numerical = float(-uniform_heads[1][uniform_center * uniform_grid.nx + uniform_center])
    uniform_values[str(target)] = {
        "exact_m": exact,
        "numerical_m": numerical,
        "absolute_m": abs(numerical - exact),
        "relative_percent": 100 * abs(numerical - exact) / max(abs(exact), 1e-30),
    }
print(json.dumps({"uniform_5m_well_5x5": uniform_values}, ensure_ascii=False), flush=True)

orders = {}
for radius in RADII:
    eligible = [row for row in rows if isinstance(row["fine"].get(str(radius)), dict)]
    if len(eligible) < 2:
        continue
    orders[str(radius)] = {}
    for target in TIMES:
        pairwise = []
        for coarse_row, fine_row in zip(eligible[:-1], eligible[1:]):
            h_coarse = coarse_row["dx_w_m"]
            h_fine = fine_row["dx_w_m"]
            e_coarse = coarse_row["fine"][str(radius)][str(target)]["relative_percent"] / 100.0
            e_fine = fine_row["fine"][str(radius)][str(target)]["relative_percent"] / 100.0
            if e_coarse > 1e-3 and e_fine > 1e-3:
                pairwise.append(float(np.log(e_coarse / e_fine) /
                                      np.log(h_coarse / h_fine)))
        orders[str(radius)][str(target)] = pairwise

results = {
    "radii_m": RADII,
    "times_days": TIMES,
    "coarse_regime": {"tau0_days": 1e-4, "growth": 1.20},
    "fine_regime": {"tau0_days": 1e-5, "growth": 1.05, "tau_max_days": 2.0},
    "equivalent_radius_factor": 0.198,
    "grids": rows,
    "orders": orders,
    "max_target_time_difference_days": max_target_time_difference,
    "uniform_5m_well_5x5": {
        "well_neighborhood_cell_count": 25,
        "uniform_zone_description": "A 5 by 5 block of 5 m cells surrounds the centered well before telescoping begins.",
        "dx_w_m": 5.0,
        "nx": uniform_grid.nx,
        "center_index": uniform_center,
        "central_15_dx_m": uniform_central_dx.tolist(),
        "re_m": 0.99,
        "times": uniform_values,
    },
}

os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)
with open("natijalar/json/t22_quduq_tor.json", "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)

with open("natijalar/csv/t22_quduq_tor.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = [
        "dx_w_m", "r_m", "time_days", "exact_r_m", "exact_m",
        "numerical_m", "absolute_m", "relative_percent",
        "fine_regime",
    ]
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for row in rows:
        for radius in RADII:
            if isinstance(row["fine"].get(str(radius)), dict):
                for target in TIMES:
                    fine = row["fine"][str(radius)][str(target)]
                    writer.writerow({
                        "dx_w_m": row["dx_w_m"], "r_m": radius, "time_days": target,
                        "exact_r_m": fine["exact_radius_m"], "exact_m": fine["exact_m"],
                        "numerical_m": fine["numerical_m"],
                        "absolute_m": fine["absolute_m"],
                        "relative_percent": fine["relative_percent"],
                        "fine_regime": True,
                    })

with open("natijalar/csv/t22_quduq_re.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = ["dx_w_m", "re_m", "time_days", "exact_m", "numerical_m",
              "absolute_m", "relative_percent"]
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for row in rows:
        for target in TIMES:
            value = row["well"]["times"][str(target)]
            writer.writerow({
                "dx_w_m": row["dx_w_m"], "re_m": row["well"]["re_m"],
                "time_days": target, "exact_m": value["exact_m"],
                "numerical_m": value["numerical_m"],
                "absolute_m": value["absolute_m"],
                "relative_percent": value["relative_percent"],
            })
