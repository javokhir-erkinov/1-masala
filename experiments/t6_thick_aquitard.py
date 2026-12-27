"""Experiment 6: thick clay aquitards (t ≲ t_c), heterogeneous domain of experiment 5, constant recharge.
Models with and without aquitard storage: drawdown, inter-aquifer flow and the sources of the pumped water."""
import json
import os as _os
for _p in ['results/graphs', 'results/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import multiaquifer as m1
import importlib.util, sys, os

spec = importlib.util.spec_from_file_location("t5", os.path.join(os.path.dirname(__file__), "t5_heterogeneous.py"))
src = open(spec.origin).read().split("\nresults_out, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, k_fields, hd, well_positions, nx, ny = t5["g"], t5["k_fields"], t5["hd"], t5["well_positions"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]; bq = [15.0, 20.0]; Ss = [4e-4, 4e-4]
tc = [bq[k] ** 2 * Ss[k] / Kv0[k] for k in range(2)]
eps = [Ss[k] * bq[k] / (0.10 if k == 0 else 3e-4) for k in range(2)]


def simulate(with_storage):
    K, Kv = k_fields(True)
    Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], unconfined=True, z_bottom=0.0,
                z_surface=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=6e-4,  # constant: changes come only from the wells
                Kv=Kv, bq=bq, Ss=Ss if with_storage else [0.0, 0.0], M=[16, 16] if with_storage else [0, 0], hD=hd)
    H = m1.Solver(m1.Model(g, **base)).steady_state(
        [np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    y = m1.Solver(m1.Model(g, well_list=[m1.Well(*q) for q in well_positions], **base))
    y._aquitard_initial(H)
    obs_list = [(1, 20, 30), (1, 20, 40), (0, 20, 40), (2, 28, 40)]
    Hn, tl, o, bals = y.simulate(H, 365.0, 0.02, 1.12, tau_max=2.0, obs_points=obs_list)
    return dict(H0=H, H=Hn, t=tl, o=o, bals=bals,
                balance_rel=max(abs(y.balance_error(b)[1]) for b in bals))


R = {k: simulate(k == "with_storage") for k in ("with_storage", "no_storage")}
results_out = {"t_c_d": tc, "eps": eps}
for k, r in R.items():
    storage_total = {q: float(sum(b[q] for b in r["bals"])) for q in ("dV_aquifer", "dV_aquitard", "W", "E", "Q", "boundary")}
    s = [r["H0"][i] - r["H"][i] for i in range(3)]
    results_out[k] = {"balance_rel_max": r["balance_rel"], "totals_m3": storage_total,
              "drawdown_max_m": [float(x.max()) for x in s],
              "aquitard_share": -storage_total["dV_aquitard"] / storage_total["Q"]}
o1, o0 = R["with_storage"]["o"], R["no_storage"]["o"]
t = R["with_storage"]["t"]
for n, label_name in enumerate(["aquifer 2 (20,30)", "aquifer 2 (20,40)", "aquifer 1 (20,40)", "aquifer 3 (28,40)"]):
    s1 = o1[0, n] - o1[:, n]
    s0 = np.interp(t, R["no_storage"]["t"], o0[0, n] - o0[:, n])
    i = s1 > 0.05 * s1.max()
    results_out[label_name] = {"s_365_with_storage": float(s1[-1]), "s_365_no_storage": float(s0[-1]),
                "max_rel_diff": float(np.max(abs(s1[i] - s0[i]) / s1[i])) if i.any() else None}
print(json.dumps(results_out, indent=1))
json.dump(results_out, open("results/json/t6_thick_aquitard.json", "w"), indent=1)

# ---- figure: common style (tools/q1_style.py), 600 dpi PNG + vector PDF
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from tools import q1_style as U
from matplotlib.lines import Line2D
U.apply_style()
fig, ax = plt.subplots(1, 2, figsize=(U.W2, 2.8))
# four observation points: three categorical colours + dark grey (group 4)
COLOURS4 = U.CATEGORICAL + [U.TEXT2_COLOUR]
label_names = (["aquifer 2, near well", "aquifer 2, centre", "aquifer 1, centre", "aquifer 3, near well"])
for n, (label_name, c) in enumerate(zip(label_names, COLOURS4)):
    ax[0].plot(t, o1[0, n] - o1[:, n], color=c, ls="-", label=label_name)
    ax[0].plot(R["no_storage"]["t"], o0[0, n] - o0[:, n], color=c, ls="--", label="_not_accounted")
ax[0].set_xlabel(r"$t$, d"); ax[0].set_ylabel(r"drawdown $s$, m")
ax[0].set_xlim(0, 365); ax[0].set_ylim(bottom=0)
ax[0].legend([Line2D([], [], color=U.TEXT2_COLOUR, ls=q) for q in ("-", "--")],
             ["with aquitard storage", "without aquitard storage"], loc="center", bbox_to_anchor=(0.45, 0.55), fontsize=7.5)
U.panel_letter(ax[0], "(a)")
U.end_labels(ax[0], fontsize=7.5)
b = R["with_storage"]["bals"]; tt = np.array([x["t"] for x in b]); dt = np.diff(np.r_[0, tt])
Qr = np.array([x["Q"] for x in b]) / dt
ax[1].plot(tt, -np.array([x["dV_aquitard"] for x in b]) / dt / Qr * 100, color=U.BLUE, ls="-",
           label="aquitard storage")
ax[1].plot(tt, -np.array([x["dV_aquifer"] for x in b]) / dt / Qr * 100, color=U.DARK_ORANGE, ls="--",
           label="aquifer storage")
ax[1].plot(tt, np.array([x["boundary"] + x["W"] - x["E"] for x in b]) / dt / Qr * 100, color=U.GREEN, ls=":",
           label="boundaries and\nreduced evaporation")
ax[1].set_xscale("log"); ax[1].set_xlabel(r"$t$, d"); ax[1].set_ylabel("share of pumping rate, %")
ax[1].set_title("sources of pumped water", loc="left", pad=3); U.panel_letter(ax[1], "(b)")
ax[1].legend(loc="center right", fontsize=7.5)
U.save_figure(fig, "results/graphs/t6_thick_aquitard_en.png")
