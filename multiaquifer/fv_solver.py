"""Conservative finite-volume scheme (implicit Euler), coupled time step.

In every time step:
1. the tridiagonal system in each aquitard column is solved with the Thomas algorithm and the
   aquitard unknowns are expressed through the heads of the adjacent aquifers (static condensation);
   this gives a 2x2 symmetric positive semi-definite exchange matrix for every column;
2. one symmetric sparse system is solved for the heads of all aquifers;
3. the transmissivity of the unconfined aquifer and evaporation are resolved by Picard iteration;
4. the aquitard heads are recovered and the water balance is computed.
"""
import warnings

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .model import value_at


def thomas_solve(dia, off, rhs):
    """Thomas algorithm vectorised over columns.
    dia: (M, n); off: (M-1, n) symmetric off-diagonal; rhs: (M, n, r)."""
    M = dia.shape[0]
    c = np.zeros_like(off)
    d = np.empty_like(rhs)
    beta = dia[0].copy()
    d[0] = rhs[0] / beta[:, None]
    for m in range(1, M):
        c[m - 1] = off[m - 1] / beta
        beta = dia[m] - off[m - 1] * c[m - 1]
        d[m] = (rhs[m] - off[m - 1][:, None] * d[m - 1]) / beta[:, None]
    for m in range(M - 2, -1, -1):
        d[m] -= c[m][:, None] * d[m + 1]
    return d


def _face_conductance(T, d, axis):
    """Face conductance between cells: resistances in series (harmonic mean)."""
    if axis == 1:
        a, b = T[:, :-1], T[:, 1:]
        da, db = d[:-1][None, :], d[1:][None, :]
    else:
        a, b = T[:-1, :], T[1:, :]
        da, db = d[:-1][:, None], d[1:][:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = da / (2 * a) + db / (2 * b)
        C = np.where((a > 0) & (b > 0), 1.0 / r, 0.0)
    return C


class Solver:
    def __init__(s, model):
        s.m = model
        g = model.mesh
        s.g = g
        N, nc = model.N, g.nc
        s.N, s.nc = N, nc
        act_all = np.concatenate([a.ravel() for a in model.active])
        fix = np.concatenate([~np.isnan(h.ravel()) for h in model.hD]) & act_all
        s.free_idx = np.flatnonzero(act_all & ~fix)
        s.fixed_idx = np.flatnonzero(fix)
        s.hfix = np.concatenate([h.ravel() for h in model.hD])[s.fixed_idx]
        s.A = g.A.ravel()
        # aquitard columns: both adjacent aquifers are active
        s.qmask = [(model.active[k] & model.active[k + 1]).ravel() for k in range(N - 1)]
        s.u = [None] * (N - 1)
        s.step_history = []

    # ---- aquitard: condensation ----
    def _aquitard_condense(s, k, tau):
        m = s.m
        M = m.M[k]
        Kv, bq, Ss = m.Kv[k].ravel(), m.bq[k].ravel(), m.Ss[k].ravel()
        msk = s.qmask[k]
        if M == 0:
            c = np.where(msk, Kv / bq, 0.0)
            z = np.zeros(s.nc)
            return dict(tt=c, tb=-c, bt=-c, bb=c, rt=z, rb=z, alpha=None)
        dl = bq / M
        ci = Kv / dl
        ce = 2 * Kv / dl
        st = Ss * dl / tau
        dia = np.empty((M, s.nc))
        dia[:] = st + 2 * ci
        if M == 1:
            dia[0] = st + 2 * ce
        else:
            dia[0] = st + ce + ci
            dia[-1] = st + ce + ci
        off = np.broadcast_to(-ci, (M - 1, s.nc)).copy()
        rhs = np.zeros((M, s.nc, 3))
        rhs[:, :, 0] = st * s.u[k]
        rhs[0, :, 1] = ce
        rhs[-1, :, 2] = ce
        X = thomas_solve(dia, off, rhs)
        a, al, be = X[:, :, 0], X[:, :, 1], X[:, :, 2]
        w = msk.astype(float)
        return dict(tt=w * ce * (1 - al[0]), tb=-w * ce * be[0],
                    bt=-w * ce * al[-1], bb=w * ce * (1 - be[-1]),
                    rt=w * ce * a[0], rb=w * ce * a[-1],
                    a=a, alpha=al, beta=be, st=st, dl=dl)

    def _aquitard_initial(s, H):
        for k in range(s.N - 1):
            M = s.m.M[k]
            if M == 0:
                continue
            z = (np.arange(M) + 0.5) / M
            ht, hb = H[k], H[k + 1]
            s.u[k] = ht[None, :] + (hb - ht)[None, :] * z[:, None]

    # ---- operator ----
    def _T(s, k, h):
        m = s.m
        if k == 0 and m.unconfined:
            T = m.K[0] * np.maximum(h.reshape(s.g.ny, s.g.nx) - m.z_bottom, m.b_min)
        else:
            T = m.K[k] * m.b[k]
        return np.where(m.active[k], T, 0.0)

    def _operator(s, H, aj):
        """Flow operator L (horizontal + vertical) and vertical source term r."""
        g, nc, N = s.g, s.nc, s.N
        I, J, V = [], [], []
        idx = np.arange(nc).reshape(g.ny, g.nx)
        for k in range(N):
            T = s._T(k, H[k])
            off = k * nc
            for C, p, q in ((_face_conductance(T, g.dx, 1) * g.dy[:, None], idx[:, :-1], idx[:, 1:]),
                            (_face_conductance(T, g.dy, 0) * g.dx[None, :], idx[:-1, :], idx[1:, :])):
                C, p, q = C.ravel(), p.ravel() + off, q.ravel() + off
                I += [p, q, p, q]
                J += [p, q, q, p]
                V += [C, C, -C, -C]
        r = np.zeros(N * nc)
        A = s.A
        for k in range(N - 1):
            d = aj[k]
            t0, b0 = k * nc + np.arange(nc), (k + 1) * nc + np.arange(nc)
            I += [t0, t0, b0, b0]
            J += [t0, b0, t0, b0]
            V += [A * d["tt"], A * d["tb"], A * d["bt"], A * d["bb"]]
            r[t0] += A * d["rt"]
            r[b0] += A * d["rb"]
        L = sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))),
                          shape=(N * nc, N * nc))
        return L, r

    # ---- one time step ----
    def advance(s, H0, t, tau, maxit=50, tol=1e-8):
        m, nc, N, A = s.m, s.nc, s.N, s.A
        AN = np.tile(A, N)
        if s.u[0] is None and any(Mk > 0 for Mk in m.M):
            s._aquitard_initial(H0)
        aj = [s._aquitard_condense(k, tau) for k in range(N - 1)]
        h0 = np.concatenate(H0)
        Sv = np.concatenate([m.S[k].ravel() for k in range(N)])
        W = m.recharge_at(t + tau).ravel()
        Qv = np.zeros(N * nc)
        for w in m.well_list:
            Qv[w.aquifer_index * nc + w.j * s.g.nx + w.i] += value_at(w.Q, t + tau)
        h = h0.copy()
        h[s.fixed_idx] = s.hfix
        free, fx = s.free_idx, s.fixed_idx
        converged = True
        for it in range(maxit):
            Hk_lin = [h[k * nc:(k + 1) * nc].copy() for k in range(N)]
            L, r = s._operator(Hk_lin, aj)
            E, dE = m.evaporation_at(Hk_lin[0].reshape(s.g.ny, s.g.nx))
            E, dE = E.ravel(), dE.ravel()
            diag = Sv * AN / tau
            diag[:nc] += dE * A
            rhs = Sv * AN / tau * h0 + r - Qv
            rhs[:nc] += (W - E + dE * Hk_lin[0]) * A
            Mtx = (L + sp.diags(diag)).tocsr()
            Aff = Mtx[free][:, free]
            b = rhs[free] - Mtx[free][:, fx] @ s.hfix
            hn = h.copy()
            hn[free] = spla.spsolve(Aff.tocsc(), b)
            dmax = np.max(np.abs(hn - h)) if free.size else 0.0
            h = hn
            if not (m.unconfined or m.E0 > 0) or dmax < tol:
                break
        else:
            # maxit reached without meeting the tolerance: keep the last iterate, but say so
            converged = False
            warnings.warn(f"Picard iteration did not converge in {maxit} iterations at t = {t + tau:g} d "
                          f"(last max head change {dmax:.3e} m)", RuntimeWarning, stacklevel=2)
        # final balance: the discrete equations hold exactly for the last linearisation
        Hk = [h[k * nc:(k + 1) * nc] for k in range(N)]
        L, r = s._operator(Hk_lin, aj)
        Elin = (E + dE * (h[:nc] - Hk_lin[0])) * A
        dV_aqt = 0.0
        for k in range(N - 1):
            d = aj[k]
            if d.get("alpha") is None:
                continue
            ht, hb = Hk[k], Hk[k + 1]
            un = d["a"] + d["alpha"] * ht[None, :] + d["beta"] * hb[None, :]
            msk = s.qmask[k]
            dV_aqt += np.sum((m.Ss[k].ravel() * d["dl"] * A * (un - s.u[k]).sum(0))[msk])
            s.u[k] = np.where(msk[None, :], un, s.u[k])
        out_fix = (L @ h - r)[fx]
        bal = dict(
            t=t + tau,
            dV_aquifer=float(np.sum((Sv * AN * (h - h0))[free])),
            dV_aquitard=float(dV_aqt),
            W=float(tau * np.sum((W * A)[free[free < nc]])),
            E=float(tau * np.sum(Elin[free[free < nc]])),
            Q=float(tau * np.sum(Qv[free])),
            boundary=float(tau * np.sum(out_fix)),
            iter=it + 1,
            picard_converged=converged,
        )
        return Hk, bal

    def _balance_sum(s, bal):
        inflow = bal["W"] - bal["E"] - bal["Q"] + bal["boundary"]
        storage_total = bal["dV_aquifer"] + bal["dV_aquitard"]
        balance_scale = max(abs(bal["W"]) + abs(bal["E"]) + abs(bal["Q"]) + abs(bal["boundary"]), 1e-300)
        return storage_total - inflow, (storage_total - inflow) / balance_scale

    def balance_error(s, bal):
        """Water-balance residual of the step [m3] and its relative value."""
        return s._balance_sum(bal)

    def simulate(s, H0, t_final, tau0, step_growth=1.0, tau_max=None, obs_points=(), maxit=50, tol=1e-8):
        """Time stepping. obs_points: [(layer, j, i), ...]. Returns: H, times, observations, balances."""
        H = [np.asarray(h, float).ravel().copy() for h in H0]
        t, tau = 0.0, tau0
        tl, obs, bals = [0.0], [[H[k][j * s.g.nx + i] for (k, j, i) in obs_points]], []
        while t < t_final * (1 - 1e-12):
            tau = min(tau, t_final - t)
            H, bal = s.advance(H, t, tau, maxit, tol)
            t += tau
            tl.append(t)
            obs.append([H[k][j * s.g.nx + i] for (k, j, i) in obs_points])
            bals.append(bal)
            tau *= step_growth
            if tau_max:
                tau = min(tau, tau_max)
        return H, np.array(tl), np.array(obs), bals

    def steady_state(s, H0, maxit=200, tol=1e-9, t_recharge=None):
        """Steady state (without storage terms): a few steps with a very large time step.
        t_recharge: if None (default), recharge is evaluated as before, at t = 1e14 d; otherwise
        the recharge W(t_recharge) is held constant during the steady-state solve."""
        H = [np.asarray(h, float).ravel().copy() for h in H0]
        s._aquitard_initial(H)
        W_orig = s.m.W
        if t_recharge is not None:
            s.m.W = np.array(value_at(W_orig, t_recharge), dtype=float)
        try:
            for _ in range(5):
                H, _b = s.advance(H, 0.0, 1e14, maxit, tol)
        finally:
            s.m.W = W_orig
        s._aquitard_initial(H)
        return H
