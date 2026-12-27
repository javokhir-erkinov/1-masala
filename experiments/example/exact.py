"""Exact solution of the linear variant (the example stage, section 1.6): exact in z and t, only the plan grid discrete.

At every Talbot node p: [L_T + A(p S_i) + A(E0/Delta) delta_i1 + A(K'/b') Y] s_bar = q/p,
L_T: horizontal operator of multiaquifer (harmonic mean; Solver._operator called with zero aquitard terms),
A: cell area, Y: 2 x 2 matrix of every aquitard column, exact (core.exact_port) or of its cells (core.cell_uniform
for equal cells, core.stack_cells 'cell' for the graded fractions), 'none': Y11 = Y12 = 1 in units K'/b'.
Complex scipy.sparse.linalg.splu, one LU per p, all sources in one right-hand-side matrix; fixed Talbot
(columns.talbot_fixed, nodes from core.times_p).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import multiaquifer as m1
import common as X

C15 = X.C15
AP = X.AP


class Column:
    """Column spec of one aquitard: kind 'exact' | 'none' | 'uniform' (M) | 'local' (M array) | 'graded' (frac)."""

    def __init__(self, kind, M=None, frac=None):
        self.kind, self.M, self.frac = kind, M, (None if frac is None else np.asarray(frac, float))

    def label(self):
        if self.kind == "uniform":
            return f"M{self.M}"
        return self.kind


def port(col, p, G, tc, bq, Kv, Ss):
    """(u, v, c) of one aquitard at the scalar node p for all plan cells (arrays (nc,))."""
    if col.kind == "exact":
        return C15.exact_port(G, p * tc)
    if col.kind == "none":
        z = np.zeros_like(G, dtype=complex)
        return z, z, G.astype(complex)
    if col.kind in ("uniform", "local"):
        M = np.broadcast_to(np.asarray(col.M, float), G.shape)
        return C15.cell_uniform(G, p * tc, M)
    if col.kind == "graded":
        fr = col.frac
        dl = fr[None, :] * bq[:, None]                    # (nc, M)
        k = Kv[:, None] / dl
        x = p * dl ** 2 * Ss[:, None] / Kv[:, None]
        return C15.stack_cells("cell", k, x, len(fr))
    raise ValueError(col.kind)


class Exact:
    """Laplace-domain solver of the linear variant of one Example."""

    def __init__(self, ex):
        self.ex = ex
        nc = ex.nc
        model = ex.model([0, 0], linear=True)
        y = m1.Solver(model)
        z = np.zeros(nc)
        aj = [dict(tt=z, tb=z, bt=z, bb=z, rt=z, rb=z) for _ in range(2)]
        H = ex.H0()
        self.L, _ = y._operator(H, aj)                    # horizontal part only (aquitard terms zero)
        self.L = self.L.tocsc()
        self.A = ex.g.A.ravel()
        a1 = X.EX["aquifer1"]
        self.evap = np.zeros(3 * nc)
        self.evap[:nc] = self.A * a1["E0_m_d"] / a1["Delta_m"]
        self.Svec = np.concatenate([np.full(nc, ex.S[k]) * self.A for k in range(3)])
        self.G = [ex.Kv[k].ravel() / ex.bq[k].ravel() for k in range(2)]
        self.tcv = [ex.tc[k].ravel() for k in range(2)]
        self.bqv = [ex.bq[k].ravel() for k in range(2)]
        self.Kvv = [ex.Kv[k].ravel() for k in range(2)]
        self.Ssv = [ex.Ss[k].ravel() for k in range(2)]
        self.nc = nc

    def matrix(self, p, cols):
        nc, A = self.nc, self.A
        diag = p * self.Svec + self.evap
        rows, cs, vals = [], [], []
        diag = diag.astype(complex)
        for k in range(2):
            u, v, c = port(cols[k], p, self.G[k], self.tcv[k], self.bqv[k], self.Kvv[k], self.Ssv[k])
            t0 = k * nc + np.arange(nc)
            b0 = (k + 1) * nc + np.arange(nc)
            diag[t0] += A * (c + u)
            diag[b0] += A * (c + v)
            rows += [t0, b0]
            cs += [b0, t0]
            vals += [-A * c, -A * c]
        Mx = self.L.astype(complex) + sp.diags(diag) + sp.csc_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cs))), shape=(3 * nc, 3 * nc))
        return Mx.tocsc()

    def solve(self, times, cols, sources, n=16, second=False):
        """Drawdown per unit rate (Q = 1 m3/d) at all cells: array (len(times), 3 nc, nsrc);
        sources: list of flat unknown indices (layer*nc + cell). second: also d2s/dt2 = L^-1{p^2 s_bar - s'(0+)}
        (s'(0+) = 1/(S A) in the source cell; its inverse is a delta at t = 0)."""
        times = np.atleast_1d(np.asarray(times, float))
        ns = len(sources)
        B = np.zeros((3 * self.nc, ns))
        for c, s in enumerate(sources):
            B[s, c] = 1.0
        out = np.empty((len(times), 3 * self.nc, ns))
        out2 = np.empty_like(out) if second else None
        s0 = np.zeros((3 * self.nc, ns))
        for c, s in enumerate(sources):
            s0[s, c] = 1.0 / self.Svec[s]
        for it, t in enumerate(times):
            P = C15.times_p(None, [t], n)                   # (1, n)
            Fp = np.empty((3 * self.nc, ns, 1, n), complex)
            for q in range(n):
                p = P[0, q]
                lu = spla.splu(self.matrix(p, cols))
                Fp[:, :, 0, q] = lu.solve((B / p).astype(complex))
            out[it] = AP.talbot_fixed(lambda pp: Fp, [t], n)[..., 0]
            if second:
                F2 = P[None, None, :, :] ** 2 * Fp - s0[:, :, None, None]
                out2[it] = AP.talbot_fixed(lambda pp: F2, [t], n)[..., 0]
        return (out, out2) if second else out
