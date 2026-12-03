"""Experiment 9: order of convergence in each discretisation parameter separately.
(a) Delta x only (M=16, tau=1/8 fixed); (b) aquitard sublayer delta=b'/M only (n=40, tau=1/8);
The reference uses the same tau and, in (a), the same M, so the time error cancels in the difference.
(c) tau only (n=40, M=16). The problem is the same as in experiment 8."""
import json, sys, pathlib
import os as _os
for _p in ['natijalar/json']:
    _os.makedirs(_p, exist_ok=True)
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from t8_yaqinlashish import yechim, oqir

nat = {}
tau = 1 / 8
ref, _ = yechim(160, tau, 16)
e = [float(np.sqrt(np.mean((yechim(n, tau, 16)[0] - oqir(ref, n)) ** 2))) for n in (20, 40, 80)]
nat["dx"] = {"n": [20, 40, 80], "rmse_m": e, "tartib": np.log2(np.array(e[:-1]) / np.array(e[1:])).tolist(),
             "ref": "160x160, M=16, tau=1/8"}
print("dx", nat["dx"], flush=True)
ref, _ = yechim(40, tau, 128)
Ms = [2, 4, 8, 16]
e = [float(np.sqrt(np.mean((yechim(40, tau, M)[0] - ref) ** 2))) for M in Ms]
nat["delta"] = {"M": Ms, "rmse_m": e, "tartib": np.log2(np.array(e[:-1]) / np.array(e[1:])).tolist(),
                "ref": "40x40, M=128, tau=1/8"}
print("delta", nat["delta"], flush=True)
ref, _ = yechim(40, 1 / 256, 16)
taus = [0.5, 0.25, 0.125, 0.0625]
e = [float(np.sqrt(np.mean((yechim(40, t, 16)[0] - ref) ** 2))) for t in taus]
nat["tau"] = {"tau": taus, "rmse_m": e, "tartib": np.log2(np.array(e[:-1]) / np.array(e[1:])).tolist(),
              "ref": "40x40, M=16, tau=1/256"}
print("tau", nat["tau"])
json.dump(nat, open("natijalar/json/t9_alohida_yaqinlashish.json", "w"), indent=1)
