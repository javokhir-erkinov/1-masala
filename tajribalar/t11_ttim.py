"""Experiment 11: independent comparison with TTim (Bakker 2013, semi-analytic Laplace-domain analytic element method).
Problem of experiment 1: three confined aquifers, two elastic aquitards, well in the middle aquifer.
Compared: (1) TTim and our Laplace-domain reference solution; (2) TTim and the numerical solution (masala1).
TTim is a different method and a different code, so this check is independent of MODFLOW 6.
Run: python tajribalar/t11_ttim.py"""
import json, os, time
import numpy as np
import ttim
import masala1 as m1
from masala1 import etalon

T = [200.0, 100.0, 300.0]; S = [2e-4, 1e-4, 3e-4]; b = [10.0] * 3
Kv = [2e-3, 1e-3]; bq = [5.0, 8.0]; Ss = [1e-4, 1e-4]
Q = 500.0
rr = [10.0, 30.0, 100.0]
tt = np.logspace(-3, 1, 25)

# --- TTim: z from top to bottom: aquifer 1, aquitard 1, aquifer 2, aquitard 2, aquifer 3
z = [0.0, -10.0, -15.0, -25.0, -33.0, -43.0]
ml = ttim.ModelMaq(kaq=[T[k] / b[k] for k in range(3)], z=z,
                   c=[bq[k] / Kv[k] for k in range(2)],
                   Saq=[S[k] / b[k] for k in range(3)], Sll=Ss,
                   topboundary="conf", tmin=1e-4, tmax=20.0, M=20)
rw = 0.1
ttim.Well(ml, xw=0.0, yw=0.0, rw=rw, tsandQ=[(0.0, Q)], layers=1)
ml.solve(silent=True)
s_tt = {r: -ml.head(r, 0.0, tt) for r in rr}          # (3, nt), drawdown

# --- reference solution
s_et = {r: etalon.kop_qatlam(r, tt, T, S, Kv, bq, Ss, [0, Q, 0]).T for r in rr}

# --- numerical solution (grid of experiment 1)
dx = m1.Tor.teleskop(20000.0, 2.0, 1.15)
g = m1.Tor(dx, dx)
c = g.nx // 2
mo = m1.Model(g, N=3, K=[T[k] / b[k] for k in range(3)], b=b, S=S, bosimsiz=False,
              Kv=Kv, bq=bq, Ss=Ss, M=[20, 20], quduqlar=[m1.Quduq(1, c, c, Q)])
y = m1.Yechuvchi(mo)
obs = [int(np.argmin(abs(g.xc - (g.xc[c] + r)))) for r in rr]
kuz = [(k, c, i) for k in range(3) for i in obs]
t0 = time.time()
H, tl, o, bals = y.hisob([np.zeros(g.nc)] * 3, 10.0, 1e-4, 1.1, kuzat=kuz)
cpu = time.time() - t0

res = {"ttim_versiya": ttim.__version__, "cpu_sonli_s": cpu, "nuqtalar": []}
for n, (k, j, i) in enumerate(kuz):
    r_num = float(g.xc[i] - g.xc[c])
    r = rr[obs.index(i)]
    sn = np.interp(tt, tl, -o[:, n])
    st = s_tt[r][k]
    se = s_et[r][k]
    # numerical solution at the cell centre (r_num); TTim at the same point
    st_num = -ml.head(r_num, 0.0, tt)[k]
    m = tt >= 1e-2
    res["nuqtalar"].append({
        "qatlam": k + 1, "r": r, "r_sonli": r_num,
        "ttim_vs_etalon_nisbiy": float(np.max(abs(st - se)[m]) / np.max(se)),
        "ttim_vs_sonli_nisbiy": float(np.max(abs(st_num - sn)[m]) / np.max(st_num)),
        "s_max_m": float(np.max(se))})
os.makedirs("natijalar/json", exist_ok=True)
json.dump(res, open("natijalar/json/t11_ttim.json", "w"), indent=1)
print(json.dumps(res, indent=1))
