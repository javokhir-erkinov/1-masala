"""Experiment 5: K(x,y), unconfined upper aquifer, recharge, evaporation and wells.
Four cases: aquitard with/without storage x heterogeneous/homogeneous K.
Initial state: steady state without wells. Simulation length 365 days."""
import json
import os as _os
for _p in ['results/graphs', 'results/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import multiaquifer as m1

Lx, Ly, nx, ny = 2000.0, 1000.0, 80, 40
g = m1.Grid(np.full(nx, Lx / nx), np.full(ny, Ly / ny))
X, Y = np.meshgrid(g.xc, g.yc)


def ellipse(cx, cy, a, b):
    return ((X - cx) / a) ** 2 + ((Y - cy) / b) ** 2 < 1


def k_fields(is_heterogeneous):
    if not is_heterogeneous:
        return [8.0, 12.0, 20.0], [1e-3, 5e-4]
    K1 = 8.0 * np.where(ellipse(800, 600, 300, 150), 0.25, 1.0)
    K1 = np.where(abs(Y - (0.35 * Ly + 0.1 * Ly * np.sin(2 * np.pi * X / Lx))) < 60, 8.0 * 2.5, K1)
    K2 = 12.0 * (1 + 0.4 * np.sin(2 * np.pi * X / Lx) * np.cos(np.pi * Y / Ly))
    K2 = np.where(ellipse(1300, 400, 250, 180), 12.0 * 0.3, K2)
    K3 = 20.0 * np.where(X > 1100, 1.5, 0.8)
    Kv1 = 1e-3 * np.where(ellipse(1500, 650, 200, 120), 20.0, 1.0)  # hydrogeological window
    Kv2 = 5e-4 * (1 + 0.5 * np.cos(2 * np.pi * X / Lx))
    return [K1, K2, K3], [Kv1, Kv2]


hd = [np.where(X < Lx / nx, 18.0, np.where(X > Lx - Lx / nx, 16.0, np.nan)),
      np.where(X < Lx / nx, 17.0, np.where(X > Lx - Lx / nx, 15.5, np.nan)),
      np.where(X < Lx / nx, 16.5, np.where(X > Lx - Lx / nx, 15.0, np.nan))]
well_positions = [(1, 20, 30, 800.0), (1, 20, 50, 800.0), (1, 12, 40, 600.0), (2, 28, 40, 1000.0)]


def simulate(with_storage, is_heterogeneous):
    K, Kv = k_fields(is_heterogeneous)
    base = dict(N=3, K=K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], unconfined=True, z_bottom=0.0,
                z_surface=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=lambda t: 6e-4 * (1 + np.cos(2 * np.pi * (t - 60) / 365)),
                Kv=Kv, bq=[6.0, 8.0], Ss=[3e-4, 2e-4] if with_storage else [0.0, 0.0],
                M=[12, 12] if with_storage else [0, 0], hD=hd)
    mo0 = m1.Model(g, **base)
    H = m1.Solver(mo0).steady_state([np.full(g.nc, 17.0), np.full(g.nc, 16.5), np.full(g.nc, 16.0)])
    mo = m1.Model(g, well_list=[m1.Well(*q) for q in well_positions], **base)
    y = m1.Solver(mo)
    y._aquitard_initial(H)
    obs_list = [(1, 20, 30), (0, 20, 30), (2, 20, 30), (0, 30, 60)]
    Hn, tl, o, bals = y.simulate(H, 365.0, 0.05, 1.15, tau_max=5.0, obs_points=obs_list)
    storage_total = {k: float(sum(b[k] for b in bals)) for k in ("dV_aquifer", "dV_aquitard", "W", "E", "Q", "boundary")}
    return dict(H0=[h.reshape(ny, nx) for h in H], H=[h.reshape(ny, nx) for h in Hn], t=tl, o=o, storage_total=storage_total,
                balance_rel=max(abs(y.balance_error(b)[1]) for b in bals), iter_max=max(b["iter"] for b in bals))


results_out, R = {}, {}
for sig in (True, False):
    for get in (True, False):
        key = f"{'with_storage' if sig else 'no_storage'}_{'heterogeneous' if get else 'homogeneous'}"
        r = simulate(sig, get)
        R[key] = r
        s2 = r["H0"][1] - r["H"][1]
        results_out[key] = {"totals_m3": r["storage_total"], "balance_rel_max": r["balance_rel"], "picard_max": r["iter_max"],
                    "drawdown_aquifer2_max_m": float(s2.max()),
                    "drawdown_aquifer1_max_m": float((r["H0"][0] - r["H"][0]).max()),
                    "well_water_share_from_aquitard": -r["storage_total"]["dV_aquitard"] / r["storage_total"]["Q"]}
        print(key, json.dumps(results_out[key]))
json.dump(results_out, open("results/json/t5_heterogeneous.json", "w"), indent=1)

fig, ax = plt.subplots(2, 2, figsize=(10, 5.6), sharex=True, sharey=True)
LABEL_NAMES = {"with_storage_heterogeneous": "heterogeneous, aquitard storage accounted for", "no_storage_heterogeneous": "heterogeneous, aquitard storage not accounted for", "with_storage_homogeneous": "homogeneous, aquitard storage accounted for", "no_storage_homogeneous": "homogeneous, aquitard storage not accounted for"}
for a, key in zip(ax.ravel(), ["with_storage_heterogeneous", "no_storage_heterogeneous", "with_storage_homogeneous", "no_storage_homogeneous"]):
    r = R[key]
    s = r["H0"][1] - r["H"][1]
    cs = a.contourf(g.xc, g.yc, s, levels=np.linspace(0, max(R[k]["H0"][1].max() - 0 for k in R) * 0 + 4.0, 17), cmap="viridis_r", extend="max")
    a.contour(g.xc, g.yc, r["H0"][0] - r["H"][0], levels=[0.1, 0.25, 0.5, 1.0], colors="w", linewidths=.7)
    a.set_title(LABEL_NAMES.get(key, key), fontsize=9)
    a.set_aspect("equal")
for a in ax[1]: a.set_xlabel(r"$x$, m")
for a in ax[:, 0]: a.set_ylabel(r"$y$, m")
fig.colorbar(cs, ax=ax, label="drawdown in aquifer 2, m (white: aquifer 1)")
fig.savefig("results/graphs/t5_heterogeneous.png", dpi=200, metadata={"Software": None})
