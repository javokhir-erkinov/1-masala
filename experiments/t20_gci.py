"""T20 of the first release: Roache GCI and the order for a K' field with a jump."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from t8_convergence import coarsen, solve as solve_smooth
import multiaquifer as m1


L = 1000.0
T_END = 5.0
LEVELS = [(20, 4, 1 / 2), (40, 8, 1 / 8), (80, 16, 1 / 32)]
REFERENCE_LEVEL = (160, 32, 1 / 128)
POINTS = [(475.0, 575.0), (275.0, 275.0), (725.0, 725.0)]


def _solve_jump(n, tau, M):
    """Equations of T8, but Kv of the first aquitard jumps on a square."""
    g = m1.Grid(np.full(n, L / n), np.full(n, L / n))
    X, Y = np.meshgrid(g.xc, g.yc)
    K = [
        5 * np.exp(0.5 * np.sin(2 * np.pi * X / L) * np.cos(np.pi * Y / L)),
        3 * np.exp(0.4 * np.cos(2 * np.pi * Y / L)),
        8.0 + 0 * X,
    ]
    kv1 = 5e-3 * (1 + 0.5 * np.sin(np.pi * X / L))
    kv1 = kv1.copy()
    kv1[(X >= 400.0) & (X <= 600.0) & (Y >= 400.0) & (Y <= 600.0)] *= 20.0
    mo = m1.Model(
        g,
        N=3,
        K=K,
        b=[10.0] * 3,
        S=[1e-3, 5e-4, 5e-4],
        unconfined=False,
        Kv=[kv1, 2e-3 + 0 * X],
        bq=[4.0, 4.0],
        Ss=[2e-3, 2e-3],
        M=[M, M],
    )
    h1 = np.exp(
        -((X - 0.45 * L) ** 2 + (Y - 0.55 * L) ** 2) / (0.12 * L) ** 2
    )
    y = m1.Solver(mo)
    H0 = [h1.ravel(), np.zeros(g.nc), np.zeros(g.nc)]
    y._aquitard_initial(H0)
    H = H0
    t = 0.0
    while t < T_END - 1e-12:
        H, _ = y.advance(H, t, tau)
        t += tau
    return np.array([h.reshape(n, n) for h in H])


def _value_at_point(A, n, x, y):
    g = m1.Grid(np.full(n, L / n), np.full(n, L / n))
    interp = RegularGridInterpolator(
        (g.yc, g.xc), A, method="linear", bounds_error=True
    )
    return float(interp([[y, x]])[0])


def _gci(f1, f2, f3):
    """f1 fine, f2 medium, f3 coarse grid."""
    d12 = f2 - f1
    d23 = f3 - f2
    if d12 == 0.0 or d23 == 0.0 or d12 * d23 <= 0.0:
        return {
            "p": None,
            "gci_fine": None,
            "gci_coarse": None,
            "asymptotic_ratio": None,
            "oscillating": bool(d12 * d23 <= 0.0),
        }
    p = float(np.log(abs(d23 / d12)) / np.log(2.0))
    den = 2.0**p - 1.0
    if abs(den) < 1e-14 or abs(f1) < 1e-30 or abs(f2) < 1e-30:
        return {
            "p": p,
            "gci_fine": None,
            "gci_coarse": None,
            "asymptotic_ratio": None,
            "oscillating": False,
        }
    gci12 = float(1.25 * abs(d12) / den / abs(f1))
    gci23 = float(1.25 * abs(d23) / den / abs(f2))
    ratio = float(gci23 / (2.0**p * gci12))
    return {
        "p": p,
        "gci_fine": gci12,
        "gci_coarse": gci23,
        "asymptotic_ratio": ratio,
        "oscillating": False,
    }


def _orders3(fine, medium, coarse):
    if fine <= 0 or medium <= 0 or coarse <= 0:
        return [None, None]
    return [
        float(np.log2(coarse / medium)),
        float(np.log2(medium / fine)),
    ]


def _error_series(solutions, ref):
    rmse, maxerr = [], []
    for (n, _M, _tau), A in zip(LEVELS, solutions):
        diff = A - coarsen(ref, n)
        rmse.append(float(np.sqrt(np.mean(diff**2))))
        maxerr.append(float(np.max(np.abs(diff))))
    return rmse, maxerr


def _field_gci(solutions):
    fields = [
        coarsen(solutions[2], 20),
        coarsen(solutions[1], 20),
        solutions[0],
    ]
    # RMS head of all three aquifers together: the quantity of Roache.
    rms_levels = [float(np.sqrt(np.mean(A**2))) for A in fields]
    return _gci(*rms_levels)


def _cell_gci(solutions):
    f20 = solutions[0]
    f40 = coarsen(solutions[1], 20)
    f80 = coarsen(solutions[2], 20)
    records = []
    for k in range(3):
        for j in range(20):
            for i in range(20):
                gci = _gci(f80[k, j, i], f40[k, j, i], f20[k, j, i])
                records.append(
                    {
                        "aquifer": k + 1,
                        "j": j,
                        "i": i,
                        "f20_m": float(f20[k, j, i]),
                        "f40_20_mean_m": float(f40[k, j, i]),
                        "f80_20_mean_m": float(f80[k, j, i]),
                        **gci,
                    }
                )
    return records


def _point_gci(solutions):
    levels = [(20, solutions[0]), (40, solutions[1]), (80, solutions[2])]
    rows = []
    for n_point, (x, y) in enumerate(POINTS, start=1):
        for k in range(3):
            vals = [
                _value_at_point(A[k], n, x, y)
                for n, A in levels
            ]
            gci = _gci(vals[2], vals[1], vals[0])
            rows.append(
                {
                    "point": n_point,
                    "x_m": x,
                    "y_m": y,
                    "aquifer": k + 1,
                    "f20_m": vals[0],
                    "f40_m": vals[1],
                    "f80_m": vals[2],
                    **gci,
                }
            )
    return rows


def _valid_summary(records, key):
    values = [r[key] for r in records if r[key] is not None]
    if not values:
        return {"median": None, "minimum": None, "maximum": None}
    return {
        "median": float(np.median(values)),
        "minimum": float(np.min(values)),
        "maximum": float(np.max(values)),
    }


def _run_levels(jump=False):
    solution = []
    for n, M, tau in LEVELS:
        A = (
            _solve_jump(n, tau, M)
            if jump
            else solve_smooth(n, tau, M)[0]
        )
        solution.append(A)
        print(
            "jump" if jump else "smooth",
            "n, M, tau =", n, M, tau,
            flush=True,
        )
    n, M, tau = REFERENCE_LEVEL
    ref = (
        _solve_jump(n, tau, M)
        if jump
        else solve_smooth(n, tau, M)[0]
    )
    return solution, ref


def _compute_case(jump=False):
    solutions, ref = _run_levels(jump)
    rmse, maxerr = _error_series(solutions, ref)
    p_rmse = _orders3(rmse[2], rmse[1], rmse[0])
    p_max = _orders3(maxerr[2], maxerr[1], maxerr[0])
    cell_gci = _cell_gci(solutions)
    point_gci = _point_gci(solutions)
    field_gci = _field_gci(solutions)
    return {
        "state": "jump" if jump else "smooth",
        "n": [x[0] for x in LEVELS],
        "M": [x[1] for x in LEVELS],
        "tau_d": [x[2] for x in LEVELS],
        "analytical": {
            "n": REFERENCE_LEVEL[0],
            "M": REFERENCE_LEVEL[1],
            "tau_d": REFERENCE_LEVEL[2],
        },
        "rmse_reference_m": rmse,
        "max_error_reference_m": maxerr,
        "p_rmse_20_40_80": p_rmse,
        "p_max_20_40_80": p_max,
        "gci_whole_field": field_gci,
        "gci_fine_pct": (
            None if field_gci["gci_fine"] is None
            else 100.0 * field_gci["gci_fine"]
        ),
        "asymptotic_ratio": field_gci["asymptotic_ratio"],
        "cells_gci": cell_gci,
        "cells_gci_oscillating_count": sum(
            1 for x in cell_gci if x["oscillating"]
        ),
        "cells_gci_valid_p_count": sum(
            1 for x in cell_gci if x["p"] is not None
        ),
        "points_gci": point_gci,
        "points": [
            {"x_m": x, "y_m": y} for x, y in POINTS
        ],
    }


def _write_csv(result):
    out = ROOT / "results" / "csv"
    out.mkdir(parents=True, exist_ok=True)
    detail = []
    points = []
    for state in result["states"]:
        for row in state["cells_gci"]:
            detail.append({"state": state["state"], **row})
        for row in state["points_gci"]:
            points.append({"state": state["state"], **row})
    for filename, rows in (
        ("t20_gci_cells.csv", detail),
        ("t20_gci_points.csv", points),
    ):
        with (out / filename).open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    summary = []
    for state in result["states"]:
        summary.append(
            {
                "state": state["state"],
                "rmse_m": state["rmse_reference_m"],
                "max_error_m": state["max_error_reference_m"],
                "p_rmse_20_40_80": state["p_rmse_20_40_80"],
                "p_max_20_40_80": state["p_max_20_40_80"],
                "gci_fine_pct": state["gci_fine_pct"],
                "asymptotic_ratio": state["asymptotic_ratio"],
                "cells_gci_oscillating_count": state[
                    "cells_gci_oscillating_count"
                ],
            }
        )
    with (out / "t20_gci_summary.csv").open(
        "w", newline="", encoding="utf-8-sig"
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)


def main():
    states = [_compute_case(False), _compute_case(True)]
    expected_rmse = [9.139237130378028e-4, 2.1597375586862472e-4,
                     4.309546202397916e-5]
    expected_p = [2.081217732377618, 2.3252481475761053]
    smooth = states[0]
    comparison = {
        "rmse_m_matches_t14": all(
            abs(a - b) <= 5e-12
            for a, b in zip(smooth["rmse_reference_m"], expected_rmse)
        ),
        "order_matches_t14": all(
            abs(a - b) <= 5e-7
            for a, b in zip(smooth["p_rmse_20_40_80"], expected_p)
        ),
        "expected_rmse_m": expected_rmse,
        "expected_rmse_order": expected_p,
        "smooth_rmse_20_40_80_m": smooth["rmse_reference_m"],
        "smooth_order_rmse_20_40_80": smooth["p_rmse_20_40_80"],
    }
    if not comparison["rmse_m_matches_t14"]:
        raise RuntimeError("the smooth case of T20 did not reproduce the RMSE values of T14.")
    if not comparison["order_matches_t14"]:
        raise RuntimeError("the smooth case of T20 did not reproduce the orders of T14.")
    result = {
        "method": {
            "gci_order": "p=ln((f3-f2)/(f2-f1))/ln(2), f1=80, f2=40, f3=20",
            "gci_fine": "1.25*abs(f2-f1)/(2**p-1)/abs(f1)",
            "asymptotic": "GCI_23/(2**p*GCI_12)",
            "gci_fine_value": "RMS of the heads of the 20x20 field in the three aquifers together",
            "points_m": POINTS,
        },
        "t14_reconfirmed": comparison,
        "states": states,
    }
    outjson = ROOT / "results" / "json" / "t20_gci.json"
    outjson.parent.mkdir(parents=True, exist_ok=True)
    outjson.write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    _write_csv(result)
    for state in states:
        print(
            state["state"],
            "RMSE=", state["rmse_reference_m"],
            "max error=", state["max_error_reference_m"],
            "p(RMSE)=", state["p_rmse_20_40_80"],
            "p(max)=", state["p_max_20_40_80"],
            "GCI fine (%)=", state["gci_fine_pct"],
            "asymptotic ratio=", state["asymptotic_ratio"],
            "oscillating cells=", state["cells_gci_oscillating_count"],
        )
    print("agreement with T14:", comparison)


if __name__ == "__main__":
    main()
