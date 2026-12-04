"""T23: decision map for neglecting aquitard elastic storage."""
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from masala1 import etalon
from vositalar import q1_uslub as U

T = [200.0, 100.0, 300.0]
S = [2e-4, 1e-4, 3e-4]
KV = [1e-3, 1e-3]
BQ = [5.0, 5.0]
Q = [0.0, 500.0, 0.0]
EPS_VALUES = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
RB_VALUES = [0.01, 0.03, 0.1, 0.3, 1.0]
T_OVER_TC = np.logspace(-3, 3, 61)

B = np.sqrt(T[1] * BQ[0] / KV[0])
TC = BQ[0] ** 2 * 1e-4 / KV[0]
TIME = TC * T_OVER_TC

maximum_error = {
    5: np.full((2, len(RB_VALUES), len(EPS_VALUES)), np.nan),
    1: np.full((2, len(RB_VALUES), len(EPS_VALUES)), np.nan),
}
detail_rows = []
threshold_rows = []

for eps_index, eps in enumerate(EPS_VALUES):
    for rb_index, rb in enumerate(RB_VALUES):
        radius = rb * B
        ss = eps * float(np.sum(S)) / BQ[0]
        with_storage = etalon.kop_qatlam(
            radius, TIME, T, S, KV, BQ, [ss, ss], Q
        )
        without_storage = etalon.kop_qatlam(
            radius, TIME, T, S, KV, BQ, [0.0, 0.0], Q
        )
        error_aquifer2 = (
            np.abs(with_storage[:, 1] - without_storage[:, 1])
            / np.maximum(np.abs(with_storage[:, 1]), 1e-30)
        )
        scale_aquifer2 = float(np.max(np.abs(with_storage[:, 1])))
        error_aquifer1 = (
            np.abs(with_storage[:, 0] - without_storage[:, 0])
            / max(scale_aquifer2, 1e-30)
        )
        absolute_aquifer1 = np.abs(with_storage[:, 0] - without_storage[:, 0])

        for threshold in (5, 1):
            for layer_index, values in enumerate((error_aquifer2, error_aquifer1)):
                above = np.flatnonzero(values > threshold / 100.0)
                if above.size:
                    maximum_error[threshold][layer_index, rb_index, eps_index] = (
                        100 * np.max(values)
                    )
                    threshold_rows.append({
                        "eps": eps,
                        "r_over_B": rb,
                        "aquifer": 2 if layer_index == 0 else 1,
                        "threshold_percent": threshold,
                        "from_t_over_tc": float(T_OVER_TC[above[0]]),
                        "to_t_over_tc": float(T_OVER_TC[above[-1]]),
                    })

        for layer, values, absolute in (
            (2, error_aquifer2, None),
            (1, error_aquifer1, absolute_aquifer1),
        ):
            above5 = np.flatnonzero(values > 0.05)
            above1 = np.flatnonzero(values > 0.01)
            detail_rows.append({
                "eps": eps,
                "r_over_B": rb,
                "aquifer": layer,
                "max_error_percent": float(100 * np.max(values)),
                "max_absolute_difference_aquifer1_m": (
                    float(np.max(absolute)) if absolute is not None else None
                ),
                "over5_start_t_over_tc": (
                    float(T_OVER_TC[above5[0]]) if above5.size else None
                ),
                "over5_end_t_over_tc": (
                    float(T_OVER_TC[above5[-1]]) if above5.size else None
                ),
                "over1_start_t_over_tc": (
                    float(T_OVER_TC[above1[0]]) if above1.size else None
                ),
                "over1_end_t_over_tc": (
                    float(T_OVER_TC[above1[-1]]) if above1.size else None
                ),
                "under5_all_times": bool(not above5.size),
                "under1_all_times": bool(not above1.size),
            })

under5 = [
    (row["eps"], row["r_over_B"])
    for row in detail_rows
    if row["aquifer"] == 2 and row["under5_all_times"]
]
under1 = [
    (row["eps"], row["r_over_B"])
    for row in detail_rows
    if row["aquifer"] == 2 and row["under1_all_times"]
]

# Comparison point near r/B = 0.042.
radius42 = 0.042 * B
eps42 = 1e-4 * BQ[0] / float(np.sum(S))
with_storage42 = etalon.kop_qatlam(
    radius42, TIME, T, S, KV, BQ,
    [eps42 * np.sum(S) / BQ[0], eps42 * np.sum(S) / BQ[0]], Q,
)
without_storage42 = etalon.kop_qatlam(
    radius42, TIME, T, S, KV, BQ, [0.0, 0.0], Q
)
error42 = (
    np.abs(with_storage42[:, 1] - without_storage42[:, 1])
    / np.maximum(np.abs(with_storage42[:, 1]), 1e-30)
)

epsilon_limit = {}
for eps in (1e-3, 1e-4):
    ss = eps * float(np.sum(S)) / BQ[0]
    elastic = etalon.kop_qatlam(
        0.042 * B, TIME, T, S, KV, BQ, [ss, ss], Q
    )
    no_storage = etalon.kop_qatlam(
        0.042 * B, TIME, T, S, KV, BQ, [0.0, 0.0], Q
    )
    scale = float(np.max(np.abs(elastic[:, 1])))
    epsilon_limit[str(eps)] = {
        "aquifer2_percent": float(
            100 * np.max(np.abs(elastic[:, 1] - no_storage[:, 1])
                         / np.maximum(np.abs(elastic[:, 1]), 1e-30))
        ),
        "aquifer1_normalized_percent": float(
            100 * np.max(np.abs(elastic[:, 0] - no_storage[:, 0])
                         / max(scale, 1e-30))
        ),
    }

results = {
    "eps_values": EPS_VALUES,
    "r_over_B": RB_VALUES,
    "t_over_tc": T_OVER_TC.tolist(),
    "detail_rows": detail_rows,
    "threshold_ranges": threshold_rows,
    "under5_all_times_aquifer2": under5,
    "under1_all_times_aquifer2": under1,
    "r_over_B_042": {
        "radius_m": float(radius42),
        "eps": float(eps42),
        "max_error_percent_aquifer2": float(100 * np.max(error42)),
        "t2_r30_over_B": float(30.0 / B),
    },
    "epsilon_limit_check": epsilon_limit,
}

os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)
with open("natijalar/json/t23_zaxira_xaritasi.json", "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)
with open("natijalar/csv/t23_zaxira_xaritasi.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = ["eps", "r_over_B", "aquifer", "threshold_percent",
              "from_t_over_tc", "to_t_over_tc"]
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for row in threshold_rows:
        writer.writerow(row)
with open("natijalar/csv/t23_zaxira_xaritasi_table.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = list(detail_rows[0])
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(detail_rows)

U.qollash()
fig, axs = plt.subplots(1, 2, figsize=(U.W2, 3.0), sharex=True, sharey=True)
for ax, layer_index, title in (
    (axs[0], 0, "Aquifer 2: |s-s0|/|s|"),
    (axs[1], 1, "Aquifer 1: |s-s0|/max_t s2"),
):
    x, y = np.meshgrid(EPS_VALUES, RB_VALUES)
    z = maximum_error[1][layer_index]
    ax.contourf(x, y, z, levels=[0, 1, 5, 10, 30, 100],
                cmap=U.CMAP_KETMA, alpha=0.9)
    contours = ax.contour(
        x, y, z, levels=[1, 5], colors=[U.TOR, U.MATN], linewidths=0.8
    )
    U.kontur_yorliq(ax, contours, lambda value: f"{value:g}%")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\epsilon=S'_s b'/\sum S_k$")
    ax.set_title(title, loc="left")
axs[0].set_ylabel(r"$r/B$")
U.saqlash(fig, "natijalar/grafiklar/t23_zaxira_xaritasi_en.png")
