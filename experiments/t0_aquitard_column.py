"""Table 2 of the first release: accuracy of the division of the aquitard into sublayers (one column).
The head at the upper face of the aquitard column is raised at once by 1 m, the lower face stays at 0 m.
The flux q+ through the upper face at t = 0.5 d is compared with the series solution.
K' = 1e-2 m/d, b' = 2 m, S'_s = 1e-2 1/m, tau = 1e-4 d, M = 4, 8, 16, 32.
Run: python experiments/t0_aquitard_column.py
Result: results/json/t0_aquitard_column.json"""
import json, os
import numpy as np
import multiaquifer as m1

Kv, b, Ss, tau, t_final = 1e-2, 2.0, 1e-2, 1e-4, 0.5


def single_column(M):
    g = m1.Grid([1.0], [1.0])
    y = m1.Solver(m1.Model(g, N=2, unconfined=False, Kv=[Kv], bq=[b], Ss=[Ss], M=[M], hD=[1.0, 0.0]))
    y.u[0] = np.zeros((M, 1))
    H = [np.array([1.0]), np.array([0.0])]
    t = 0.0
    for _ in range(int(round(t_final / tau))):
        H, _b = y.advance(H, t, tau)
        t += tau
    q = 2 * Kv / (b / M) * (1.0 - y.u[0][0, 0])
    n = np.arange(1, 400)
    q_ex = Kv / b * (1 + 2 * np.sum(np.exp(-n ** 2 * np.pi ** 2 * (Kv / Ss) * t / b ** 2)))
    return q, q_ex


Ms = [4, 8, 16, 32]
rel_errors = []
for M in Ms:
    q, q_ex = single_column(M)
    rel_errors.append(abs(q - q_ex) / q_ex)
    print(f"M = {M:3d}   q+ = {q:.6e}   exact = {q_ex:.6e}   relative error = {rel_errors[-1]:.2e}", flush=True)
orders = [float(np.log2(rel_errors[i] / rel_errors[i + 1])) for i in range(len(rel_errors) - 1)]
results_out = {"Kv": Kv, "bq": b, "Ss": Ss, "tau": tau, "t": t_final, "M": Ms,
       "rel_error": [float(e) for e in rel_errors], "order": orders}
os.makedirs("results/json", exist_ok=True)
json.dump(results_out, open("results/json/t0_aquitard_column.json", "w"), indent=1)
print("orders:", ["%.2f" % p for p in orders])
