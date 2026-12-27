"""Laplace-domain references of the recomputation stage through experiments/bounds/core.py (fixed Talbot, columns.talbot_fixed).

three_aquifer(r, t, n): drawdown (len(t), N) of the multi-aquifer system with exact aquitard ports
(core.System, core.evaluate); s_i = U_ij H_i, U_ij = Q / (4 pi sqrt(T_i T_j)).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (ROOT, ROOT / "experiments" / "bounds", ROOT / "experiments" / "aplus"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import core  # noqa: E402

T1 = dict(T=[200.0, 100.0, 300.0], S=[2e-4, 1e-4, 3e-4], Kv=[2e-3, 1e-3], bq=[5.0, 8.0], Ss=[1e-4, 1e-4],
          Q=500.0, j=1)


def system(r, t, T, S, Kv, bq, Ss, j, top=None, bottom=None):
    t = np.atleast_1d(np.asarray(t, float))
    n = len(t)
    Tm = np.tile(np.asarray(T, float), (n, 1))
    Sm = np.tile(np.asarray(S, float), (n, 1))
    aq = []
    if top is not None:
        kv, b, ss = top
        aq.append((("top", "const"), dict(kind="uniform", G=np.full(n, kv / b), tc=np.full(n, b * b * ss / kv))))
    for k in range(len(T) - 1):
        aq.append((("between", k), dict(kind="uniform", G=np.full(n, Kv[k] / bq[k]),
                                        tc=np.full(n, bq[k] ** 2 * Ss[k] / Kv[k]))))
    if bottom is not None:
        kv, b, ss = bottom
        aq.append((("bottom", "const"), dict(kind="uniform", G=np.full(n, kv / b), tc=np.full(n, b * b * ss / kv))))
    sy = core.System(Tm, Sm, np.full(n, j, int), np.full(n, float(r)), aq)
    sy.t = t
    return sy


def drawdown(r, t, n, T, S, Kv, bq, Ss, Q, j, top=None, bottom=None):
    sy = system(r, t, T, S, Kv, bq, Ss, j, top, bottom)
    H = core.evaluate(sy, n, t=sy.t)["H"]
    U = Q / (4 * np.pi * np.sqrt(np.asarray(T, float) * T[j]))
    return H * U[None, :]


def three_aquifer(r, t, n=28, **kw):
    p = {**T1, **kw}
    return drawdown(r, t, n, p["T"], p["S"], p["Kv"], p["bq"], p["Ss"], p["Q"], p["j"])
