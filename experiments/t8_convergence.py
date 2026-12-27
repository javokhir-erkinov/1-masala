"""Experiment 8 of the first release: order of convergence in the grid (h, delta) and in the time step (tau)
for three aquifers. Confined aquifers, smooth K(x,y), storage in the aquitards, no flow at the boundary,
initial state: a Gaussian mound in aquifer 1. Error against the finest solution (cell averages)."""
import json
import numpy as np
import multiaquifer as m1

L = 1000.0
t_end = 5.0


def solve(n, tau, M):
    g = m1.Grid(np.full(n, L / n), np.full(n, L / n))
    X, Y = np.meshgrid(g.xc, g.yc)
    K = [5 * np.exp(0.5 * np.sin(2 * np.pi * X / L) * np.cos(np.pi * Y / L)),
         3 * np.exp(0.4 * np.cos(2 * np.pi * Y / L)), 8.0 + 0 * X]
    mo = m1.Model(g, N=3, K=K, b=[10.0] * 3, S=[1e-3, 5e-4, 5e-4], unconfined=False,
                  Kv=[5e-3 * (1 + 0.5 * np.sin(np.pi * X / L)), 2e-3], bq=[4.0, 4.0], Ss=[2e-3, 2e-3], M=[M, M])
    h1 = np.exp(-((X - 0.45 * L) ** 2 + (Y - 0.55 * L) ** 2) / (0.12 * L) ** 2)
    y = m1.Solver(mo)
    H0 = [h1.ravel(), np.zeros(g.nc), np.zeros(g.nc)]
    y._aquitard_initial(H0)
    t = 0.0
    H = H0
    while t < t_end - 1e-12:
        H, _ = y.advance(H, t, tau)
        t += tau
    return np.array([h.reshape(n, n) for h in H]), y


def coarsen(A, n):
    f = A.shape[1] // n
    return A.reshape(3, n, f, n, f).mean(axis=(2, 4))


if __name__ == "__main__":
    results_out = {}
    # space: h and delta refined together, small tau
    tau = 1 / 64
    ref, _ = solve(160, tau, 32)
    e = []
    for n, M in ((20, 4), (40, 8), (80, 16)):
        A, _ = solve(n, tau, M)
        e.append(float(np.sqrt(np.mean((A - coarsen(ref, n)) ** 2))))
    p = np.log2(np.array(e[:-1]) / np.array(e[1:]))
    results_out["space"] = {"n": [20, 40, 80], "M": [4, 8, 16], "rmse_m": e, "order": p.tolist(), "ref": "160x160, M=32, tau=1/64"}
    print("space", e, p)
    # time
    ref, _ = solve(40, 1 / 256, 8)
    e = []
    taus = [0.5, 0.25, 0.125, 0.0625]
    for tau in taus:
        A, _ = solve(40, tau, 8)
        e.append(float(np.sqrt(np.mean((A - ref) ** 2))))
    p = np.log2(np.array(e[:-1]) / np.array(e[1:]))
    results_out["time"] = {"tau": taus, "rmse_m": e, "order": p.tolist(), "ref": "40x40, M=8, tau=1/256"}
    print("time", e, p)
    json.dump(results_out, open("results/json/t8_convergence.json", "w"), indent=1)
