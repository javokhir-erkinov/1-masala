"""Table 2: accuracy of the aquitard subdivision (a single column).
The head at the top of the aquitard column is raised by 1 m at once, the bottom is kept at 0 m.
The flux q+ at the top boundary at t = 0.5 d is compared with the exact series solution.
K' = 1e-2 m/d, b' = 2 m, S'_s = 1e-2 1/m, tau = 1e-4 d, M = 4, 8, 16, 32.
Run: python tajribalar/t0_ajratuvchi_ustun.py
Output: natijalar/json/t0_ajratuvchi_ustun.json"""
import json, os
import numpy as np
import masala1 as m1

Kv, b, Ss, tau, t_oxir = 1e-2, 2.0, 1e-2, 1e-4, 0.5


def ustun(M):
    g = m1.Tor([1.0], [1.0])
    y = m1.Yechuvchi(m1.Model(g, N=2, bosimsiz=False, Kv=[Kv], bq=[b], Ss=[Ss], M=[M], hD=[1.0, 0.0]))
    y.u[0] = np.zeros((M, 1))
    H = [np.array([1.0]), np.array([0.0])]
    t = 0.0
    for _ in range(int(round(t_oxir / tau))):
        H, _b = y.qadam(H, t, tau)
        t += tau
    q = 2 * Kv / (b / M) * (1.0 - y.u[0][0, 0])
    n = np.arange(1, 400)
    q_ex = Kv / b * (1 + 2 * np.sum(np.exp(-n ** 2 * np.pi ** 2 * (Kv / Ss) * t / b ** 2)))
    return q, q_ex


Ms = [4, 8, 16, 32]
xato = []
for M in Ms:
    q, q_ex = ustun(M)
    xato.append(abs(q - q_ex) / q_ex)
    print(f"M = {M:3d}   q+ = {q:.6e}   aniq = {q_ex:.6e}   nisbiy xato = {xato[-1]:.2e}", flush=True)
tartib = [float(np.log2(xato[i] / xato[i + 1])) for i in range(len(xato) - 1)]
nat = {"Kv": Kv, "bq": b, "Ss": Ss, "tau": tau, "t": t_oxir, "M": Ms,
       "nisbiy_xato": [float(e) for e in xato], "tartib": tartib}
os.makedirs("natijalar/json", exist_ok=True)
json.dump(nat, open("natijalar/json/t0_ajratuvchi_ustun.json", "w"), indent=1)
print("tartib:", ["%.2f" % p for p in tartib])
