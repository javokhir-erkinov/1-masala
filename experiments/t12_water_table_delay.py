"""Experiment 12 (setting of experiment 6, thick clay aquitards): delay of the water-table response
in the heterogeneous domain. For the models with (M=16) and without (M=0) aquitard storage:
water-table drawdown in aquifer 1 versus time at selected points and over the whole domain at t=365 d.
At every point the local t_c of aquitard 1 and the time for the drawdown to reach 1 cm are computed.
Run: python experiments/t12_water_table_delay.py"""
import json, sys, os
import csv
import os as _os
for _p in ['results/graphs', 'results/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import multiaquifer as m1

PLOT_CSV_ONLY = "--plot-csv" in sys.argv[1:]
if PLOT_CSV_ONLY:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from tools import q1_style as U
    from matplotlib.lines import Line2D
    U.apply_style()
    with open("results_csv/t12_water_table_delay.csv", newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    line_rows = [r for r in rows if r["panel"] == "a" and r["element"] == "line"]
    curves, current, previous_x = [], [], None
    for row in line_rows:
        xval = float(row["x"])
        if current and xval <= previous_x:
            curves.append(current)
            current = []
        current.append(row)
        previous_x = xval
    if current:
        curves.append(current)
    if len(curves) != 8:
        raise ValueError(f"Expected 8 stored time-series curves, found {len(curves)}.")

    COLOURS4 = [U.DARK_ORANGE, U.BLUE, U.GREEN, U.TEXT2_COLOUR]
    fig, ax = plt.subplots(1, 2, figsize=(U.W2, 3.4), gridspec_kw={"width_ratios": [1, 1.15]})
    for i, curve in enumerate(curves):
        xvals = np.array([float(r["x"]) for r in curve])
        yvals = np.array([float(r["y"]) for r in curve])
        color = COLOURS4[i // 2]
        ax[0].plot(xvals, yvals, color=color, ls="-" if i % 2 == 0 else "--",
                   lw=1.3 if i % 2 == 0 else 1.1,
                   label=curve[0]["label"] if i % 2 == 0 else "_not_accounted")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 20); ax[0].set_xlim(0.1, 365)
    ax[0].set_xlabel(rows[0]["x_label"]); ax[0].set_ylabel(rows[0]["y_label"])
    U.panel_letter(ax[0], "(a)", y=1.05)
    handles = [Line2D([], [], color=COLOURS4[k], lw=1.3) for k in range(4)]
    labels = [curves[2 * k][0]["label"] for k in range(4)]
    handles += [Line2D([], [], color=U.TEXT2_COLOUR, ls="-"), Line2D([], [], color=U.TEXT2_COLOUR, ls="--")]
    labels += [
        "elastic water release accounted for",
        "elastic water release not accounted for",
    ]
    fig.legend(handles, labels, loc="outside lower center", ncol=3, fontsize=7,
               handlelength=2, columnspacing=1.2)
    map_rows = [r for r in rows if r["panel"] == "b" and r["element"] == "field"]
    xs = np.array(sorted({float(r["x"]) for r in map_rows}))
    ys = np.array(sorted({float(r["y"]) for r in map_rows}))
    xi = {value: i for i, value in enumerate(xs)}
    yi = {value: i for i, value in enumerate(ys)}
    z = np.empty((len(ys), len(xs)))
    for row in map_rows:
        z[yi[float(row["y"])], xi[float(row["x"])]] = float(row["z"])
    dx, dy = np.diff(xs).mean(), np.diff(ys).mean()
    im = ax[1].imshow(z, origin="lower",
                      extent=[xs[0] - dx / 2, xs[-1] + dx / 2, ys[0] - dy / 2, ys[-1] + dy / 2],
                      cmap=U.CMAP_SEQ, aspect="equal")
    cb = fig.colorbar(im, ax=ax[1], shrink=.75, pad=.02)
    cb.set_label(r"$s_1^0-s_1$, cm")
    cb.outline.set_linewidth(.5)
    point_data = [("window", 56, 26, U.DARK_ORANGE), ("well_762", 30, 20, U.BLUE),
                  ("well_1262", 50, 20, U.GREEN), ("edge", 10, 32, U.TEXT2_COLOUR)]
    for key, i, j, color in point_data:
        ax[1].plot(25 * i + 12.5, 25 * j + 12.5, "+", color=color, ms=7, mew=1.6,
                   zorder=6, label="_point")
    wells = [(1, 30, 20), (1, 50, 20), (1, 40, 12), (2, 40, 28)]
    for layer, i, j in wells:
        ax[1].plot(25 * i + 12.5, 25 * j + 12.5, "^" if layer == 1 else "o",
                   mfc="white", mec=U.TEXT_COLOUR, mew=.8, ms=5.5, zorder=5, label="_well")
    ax[1].set_xlabel(r"$x$, m"); ax[1].set_ylabel(r"$y$, m")
    ax[1].set_title("overestimate after 365 d", loc="left", pad=11)
    U.panel_letter(ax[1], "(b)", x=-0.04, y=1.11)
    ax[1].legend(handles=[
        Line2D([], [], marker="^", linestyle="none", markerfacecolor="white", markeredgecolor=U.TEXT_COLOUR,
               label="well in aquifer 2"),
        Line2D([], [], marker="o", linestyle="none", markerfacecolor="white", markeredgecolor=U.TEXT_COLOUR,
               label="well in aquifer 3"),
    ], loc="lower center", bbox_to_anchor=(0.5, 1.16), ncol=1,
       fontsize=7, handletextpad=0.4, borderpad=0.3)
    U.save_figure(fig, "results/graphs/t12_water_table_delay.png")
    raise SystemExit(0)
src = open(os.path.join(os.path.dirname(__file__), "t5_heterogeneous.py")).read().split("\nresults_out, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, k_fields, hd, well_positions, nx, ny = t5["g"], t5["k_fields"], t5["hd"], t5["well_positions"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]
K, Kv = k_fields(True)
Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
KV1 = np.broadcast_to(Kv[0], (ny, nx)).ravel()

# observation points (j, i): cell centre x = 25 i + 12.5, y = 25 j + 12.5
P = {"window": (26, 56), "well_762": (20, 30), "well_1262": (20, 50), "edge": (32, 10)}


def simulate(M):
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], unconfined=True, z_bottom=0.0,
                z_surface=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4, Kv=Kv, bq=bq, Ss=Ss, M=[M, M], hD=hd)
    H0 = m1.Solver(m1.Model(g, **base)).steady_state([np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    y = m1.Solver(m1.Model(g, well_list=[m1.Well(*q) for q in well_positions], **base))
    if M:
        y._aquitard_initial(H0)
    obs_list = [(0, j, i) for (j, i) in P.values()]
    H, tl, o, bals = y.simulate([h.copy() for h in H0], 365.0, 0.02, 1.12, tau_max=2.0, obs_points=obs_list)
    s1 = (H0[0] - H[0]).reshape(ny, nx)
    s_t = {k: (H0[0][j * nx + i] - o[:, n]) for n, (k, (j, i)) in enumerate(P.items())}
    return np.asarray(tl), s_t, s1, float(max(abs(y.balance_error(b)[1]) for b in bals))


def time_to_reach(tl, s, d):
    k = np.argmax(s >= d)
    if s[k] < d:
        return None
    if k == 0:
        return float(tl[0])
    return float(np.interp(d, [s[k - 1], s[k]], [tl[k - 1], tl[k]]))


tl1, st1, s1, b1 = simulate(16)
tl0, st0, s0, b0 = simulate(0)
results_out = {"points": {}, "balance_rel_max": max(b1, b0)}
for k, (j, i) in P.items():
    col = j * nx + i
    tc = bq[0] ** 2 * Ss[0] / KV1[col]
    a, b = st1[k], st0[k]
    results_out["points"][k] = {
        "x": 25 * i + 12.5, "y": 25 * j + 12.5, "Kv1": float(KV1[col]), "t_c1_d": float(tc),
        "s_365_with_storage_m": float(a[-1]), "s_365_no_storage_m": float(b[-1]),
        "reduction_365_rel": float((b[-1] - a[-1]) / b[-1]) if b[-1] > 0 else None,
        "t_1cm_with_storage": time_to_reach(tl1, a, 0.01), "t_1cm_no_storage": time_to_reach(tl0, b, 0.01),
        "t_1mm_with_storage": time_to_reach(tl1, a, 0.001), "t_1mm_no_storage": time_to_reach(tl0, b, 0.001)}
d = s0 - s1
results_out["diff_365_max_m"] = float(d.max())
jm, im_ = np.unravel_index(np.argmax(d), d.shape)
results_out["diff_365_max_location"] = [25 * int(im_) + 12.5, 25 * int(jm) + 12.5]
results_out["s1_365_max_with_storage"] = float(s1.max()); results_out["s1_365_max_no_storage"] = float(s0.max())
print(json.dumps(results_out, indent=1))
json.dump(results_out, open("results/json/t12_water_table_delay.json", "w"), indent=1)

# ---- figure: common style (tools/q1_style.py), 600 dpi PNG + vector PDF
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from tools import q1_style as U
from matplotlib.lines import Line2D
U.apply_style()
fig, ax = plt.subplots(1, 2, figsize=(U.W2, 3.4), gridspec_kw={"width_ratios": [1, 1.15]})
label_name = {"window": "window (1412.5, 662.5)",
       "well_762": "above well (762.5, 512.5)",
       "well_1262": "above well (1262.5, 512.5)",
       "edge": "west (262.5, 812.5)"}
COLOURS4 = [U.DARK_ORANGE, U.BLUE, U.GREEN, U.TEXT2_COLOUR]
for k, c in zip(P, COLOURS4):
    ax[0].plot(tl1[1:], 100 * st1[k][1:], color=c, ls="-", lw=1.3, label=label_name[k])
    ax[0].plot(tl0[1:], 100 * st0[k][1:], color=c, ls="--", lw=1.1, label="_not_accounted")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 20); ax[0].set_xlim(0.1, 365)
ax[0].set_xlabel(r"$t$, d"); ax[0].set_ylabel("water-table drawdown, cm")
U.panel_letter(ax[0], "(a)", y=1.05)
# key: 4 points (colour) and 2 models (line style) in one shared legend below the figure
hh = [Line2D([], [], color=c, lw=1.3) for c in COLOURS4] + [Line2D([], [], color=U.TEXT2_COLOUR, ls=q) for q in ("-", "--")]
tt = [label_name[k] for k in P] + [
    "with aquitard storage",
    "without aquitard storage",
]
fig.legend(hh, tt, loc="outside lower center", ncol=3, fontsize=7.5, handlelength=2.2, columnspacing=1.5)
im = ax[1].imshow(100 * d, origin="lower", extent=[0, 2000, 0, 1000], cmap="q1_sequential", aspect="equal")
cb = fig.colorbar(im, ax=ax[1], shrink=.75, pad=.02); cb.set_label(r"$s_1^0-s_1$, cm"); cb.outline.set_linewidth(.5)
for (k, (j, i)), c in zip(P.items(), COLOURS4):
    ax[1].plot(25 * i + 12.5, 25 * j + 12.5, "+", color=c, ms=7, mew=1.6, zorder=6, label="_n")
for (kk, jj, ii, Q) in well_positions:
    x, yy = 25 * ii + 12.5, 25 * jj + 12.5
    ax[1].plot(x, yy, "^" if kk == 1 else "o", mfc="white", mec=U.TEXT_COLOUR, mew=.8, ms=5.5, zorder=5, label="_q")
ax[1].set_xlabel(r"$x$, m"); ax[1].set_ylabel(r"$y$, m")
ax[1].set_title("overestimate after 365 d", loc="left", pad=9)
U.panel_letter(ax[1], "(b)", x=-0.04, y=1.11)
ax[1].legend(
    handles=[
        Line2D([], [], marker="^", linestyle="none", markerfacecolor="white",
               markeredgecolor=U.TEXT_COLOUR, label="well in aquifer 2"),
        Line2D([], [], marker="o", linestyle="none", markerfacecolor="white",
               markeredgecolor=U.TEXT_COLOUR, label="well in aquifer 3"),
    ],
    loc="lower center", bbox_to_anchor=(0.5, 1.16), ncol=1,
    fontsize=7, handletextpad=0.4, borderpad=0.3,
)
U.save_figure(fig, "results/graphs/t12_water_table_delay_en.png")
