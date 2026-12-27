"""GradedSolver (the example stage, section 1.5): multiaquifer.Solver with aquitard cells of given fractions.

frac[k]: fractions of the cells of aquitard k from top to bottom (sum 1), the same in every plan cell; None: storage
neglected (M = 0 mode of Solver). Only three places are rewritten:
(i)   the aquitard system: delta_m = frac_m b', face conductance 2K'/delta_1 and 2K'/delta_M, between cells
      2K'/(delta_m + delta_m+1), storage S'_s delta_m/tau; multiaquifer.fv_solver.thomas_solve is imported;
(ii)  the initial linear profile at the cell centres;
(iii) the water taken from every aquitard, sum S'_s delta_m A (u^n - u^n+1), collected separately and put into the
      budget (Solver.advance is called unchanged; its aquitard volume, which assumes equal cells, is replaced).
"""
import numpy as np

import multiaquifer as m1
from multiaquifer.fv_solver import thomas_solve


class GradedSolver(m1.Solver):
    def __init__(s, model, frac):
        s.frac = [None if f is None else np.asarray(f, float) for f in frac]
        for f in s.frac:
            if f is not None:
                assert abs(f.sum() - 1.0) < 1e-12 and np.all(f > 0)
        model.M = [0 if f is None else len(f) for f in s.frac]
        super().__init__(model)
        s.water = [[] for _ in s.frac]       # water taken from every aquitard per step [m3]

    # (i) aquitard system
    def _aquitard_condense(s, k, tau):
        if s.frac[k] is None:
            return super()._aquitard_condense(k, tau)
        m = s.m
        fr = s.frac[k]
        M = len(fr)
        Kv, bq, Ss = m.Kv[k].ravel(), m.bq[k].ravel(), m.Ss[k].ravel()
        msk = s.qmask[k]
        dl = fr[:, None] * bq[None, :]                       # (M, nc)
        ce_t = 2 * Kv / dl[0]
        ce_b = 2 * Kv / dl[-1]
        st = Ss[None, :] * dl / tau
        dia = st.copy()
        dia[0] += ce_t
        dia[-1] += ce_b
        if M > 1:
            cm = 2 * Kv[None, :] / (dl[:-1] + dl[1:])        # (M-1, nc)
            dia[:-1] += cm
            dia[1:] += cm
            off = -cm
        else:
            off = np.zeros((0, s.nc))
        rhs = np.zeros((M, s.nc, 3))
        rhs[:, :, 0] = st * s.u[k]
        rhs[0, :, 1] = ce_t
        rhs[-1, :, 2] = ce_b
        X = thomas_solve(dia, off, rhs)
        a, al, be = X[:, :, 0], X[:, :, 1], X[:, :, 2]
        w = msk.astype(float)
        return dict(tt=w * ce_t * (1 - al[0]), tb=-w * ce_t * be[0],
                    bt=-w * ce_b * al[-1], bb=w * ce_b * (1 - be[-1]),
                    rt=w * ce_t * a[0], rb=w * ce_b * a[-1],
                    a=a, alpha=al, beta=be, st=st, dl=bq / M, dl_m=dl)

    # (ii) initial linear profile at the cell centres
    def _aquitard_initial(s, H):
        for k in range(s.N - 1):
            if s.frac[k] is None:
                s.u[k] = np.zeros((0, s.nc))      # no cells; keeps Solver's 'u[0] is None' test false
                continue
            fr = s.frac[k]
            z = np.cumsum(fr) - fr / 2
            ht, hb = H[k], H[k + 1]
            s.u[k] = ht[None, :] + (hb - ht)[None, :] * z[:, None]

    # (iii) aquitard water collected separately and put into the budget
    def advance(s, H0, t, tau, maxit=50, tol=1e-8):
        if any(u is None for u in s.u) and any(f is not None for f in s.frac):
            s._aquitard_initial([np.asarray(h, float).ravel() for h in H0])
        u_old = [None if u is None else u.copy() for u in s.u]
        H, bal = super().advance(H0, t, tau, maxit, tol)
        dV, water = 0.0, []
        for k, fr in enumerate(s.frac):
            if fr is None:
                water.append(0.0)
                continue
            msk = s.qmask[k]
            dl = fr[:, None] * s.m.bq[k].ravel()[None, :]
            v = float(np.sum((s.m.Ss[k].ravel() * s.A * (dl * (s.u[k] - u_old[k])).sum(0))[msk]))
            dV += v
            water.append(-v)
            s.water[k].append(-v)
        bal["dV_aquitard"] = dV
        bal["aquitard_water_m3"] = water
        return H, bal
