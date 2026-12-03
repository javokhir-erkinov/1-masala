"""Experiment 14: convergence when the grid spacing, the aquitard sublayer and the time step are refined TOGETHER.
Problem of experiment 8. At every level Delta x and delta are halved and tau is divided by four (tau ~ h^2),
so the expected overall order in h is 2. Reference: 160x160, M=32, tau=1/128.
Run: python tajribalar/t14_birgalikda_yaqinlashish.py"""
import os as _os
_os.makedirs('natijalar/json', exist_ok=True)
import json, sys, pathlib, time
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from t8_yaqinlashish import yechim, oqir

bosqich = [(20, 4, 1 / 2), (40, 8, 1 / 8), (80, 16, 1 / 32)]
t0 = time.time()
ref, _ = yechim(160, 1 / 128, 32)
print("etalon tayyor", round(time.time() - t0), "s", flush=True)
e_rms, e_max, e_q = [], [], []
for n, M, tau in bosqich:
    A, _ = yechim(n, tau, M)
    d = A - oqir(ref, n)
    e_rms.append(float(np.sqrt(np.mean(d ** 2))))
    e_max.append(float(np.abs(d).max()))
    e_q.append([float(np.sqrt(np.mean(d[k] ** 2))) for k in range(3)])
    print(n, M, tau, e_rms[-1], e_max[-1], flush=True)
tart = lambda e: np.log2(np.array(e[:-1]) / np.array(e[1:])).tolist()
nat = {"n": [b[0] for b in bosqich], "M": [b[1] for b in bosqich], "tau": [b[2] for b in bosqich],
       "rmse_m": e_rms, "tartib_rmse": tart(e_rms), "max_m": e_max, "tartib_max": tart(e_max),
       "rmse_qatlamlar_m": e_q, "ref": "160x160, M=32, tau=1/128", "vaqt_s": round(time.time() - t0)}
print(json.dumps(nat, indent=1))
json.dump(nat, open("natijalar/json/t14_birgalikda_yaqinlashish.json", "w"), indent=1)
