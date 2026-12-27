"""Common module of the bounds stage (error bounds of the aquitard cells and of the time steps).

An aquitard is a two-port: (self of the upper face; self of the lower face; between them). In double precision
a port is kept as (u, v, c) with a = c + u, b = c + v (no difference of nearly equal numbers when stacking); in
mpmath the elimination formula is used literally. N aquifers, aquitards between them and at the outer faces;
B(p): diagonal p S_i + self terms of the faces touching aquifer i, off-diagonal -c. A = T^(-1/2) B T^(-1/2).
s_i/U_ij = L^-1{(1/p) [V diag(2 K0(r sqrt(lambda))) V^-1]_ij}, U_ij = Q/(4 pi sqrt(T_i T_j)).
All scripts of experiments/bounds import from this module; parameters come from configs/bounds.json.
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.special as sps

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for _p in (ROOT, ROOT / "experiments" / "aplus", ROOT / "experiments" / "revision"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import columns as AP  # noqa: E402

CFG_PATH = ROOT / "configs" / "bounds.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CFG["outputs"]["dir"]
FIG = ROOT / CFG["outputs"]["fig_dir"]
CSVF = ROOT / CFG["outputs"]["csv_dir_figures"]
LOG = ROOT / CFG["outputs"]["log_dir"]
CORE = CFG["core"]
N_MAIN = CORE["inversion"]["n_main"]
N_CHECK = CORE["inversion"]["n_check"]
MP_DPS = CORE["inversion"]["mp"]["dps"]
MP_N = CORE["inversion"]["mp"]["n"]
LAWC = {k: tuple(v) for k, v in CORE["law"]["coefficients_cS_cK"].items()}   # scheme -> (c_S, c_K)


# ------------------------------------------------------------------ series of w coth w and w / sinh w
def _series_coefficients(nmax=7):
    """a_n (w coth w), b_n (w / sinh w) as power series in x = w^2, exact from Bernoulli numbers."""
    a, b = [], []
    with mp.workdps(30):
        for n in range(nmax):
            B = mp.bernoulli(2 * n) / mp.factorial(2 * n)
            a.append(float(2 ** (2 * n) * B))
            b.append(float((2 - 2 ** (2 * n)) * B))
    return np.array(a), np.array(b)


_A, _B = _series_coefficients()
_FD = _A - _B                       # w tanh(w/2)
_N = np.arange(len(_A))


def _poly(c, x):
    out = np.zeros_like(x)
    for ck in c[::-1]:
        out = out * x + ck
    return out


def F_parts(x):
    """(w tanh(w/2), w / sinh w) for complex x = w^2, Re w >= 0, without overflow."""
    x = np.asarray(x, complex)
    w = np.sqrt(x)
    em = np.exp(-w)
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        fd = w * (-np.expm1(-w)) / (1 + em)
        f12 = 2 * w * em / (-np.expm1(-2 * w))
    s = np.abs(x) < 1e-6
    if np.any(s):
        fd = np.where(s, _poly(_FD[:4], x), fd)
        f12 = np.where(s, _poly(_B[:4], x), f12)
    return fd, f12


def xF_prime_parts(x):
    """(x d/dx [w tanh(w/2)], x d/dx [w / sinh w]); series for |x| < 0.05."""
    x = np.asarray(x, complex)
    w = np.sqrt(x)
    em = np.exp(-w)
    e2 = em * em
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        den = -np.expm1(-2 * w)
        coth = (1 + e2) / den
        x11 = 0.5 * w * (coth - w * 4 * e2 / (den * den))
        x12 = 0.5 * w * (2 * em / den) * (1 - w * coth)
    xd = x11 - x12
    s = np.abs(x) < 0.05
    if np.any(s):
        xd = np.where(s, _poly(_FD * _N, x), xd)
        x12 = np.where(s, _poly(_B * _N, x), x12)
    return xd, x12


# ------------------------------------------------------------------ ports (double, (u, v, c) form)
def cell_port(scheme, k, x):
    """One cell, x = p eps_c, k = K'/delta: (u, v, c)."""
    k = np.asarray(k)
    x = np.asarray(x, complex)
    if scheme == "cell":
        c = 4 * k / (4 + x)
        u = 2 * k * x / (4 + x)
    elif scheme == "node":
        c = k * np.ones_like(x)
        u = k * x / 2
    elif scheme == "fe":
        c = k * (1 - x / 6)
        u = k * x / 2
    elif scheme == "exact":
        fd, f12 = F_parts(x)
        c, u = k * f12, k * fd
    else:
        raise ValueError(scheme)
    return u, u, c


def exact_port(G, P):
    """Homogeneous aquitard as one exact layer: G = K'/b', P = p t_c."""
    return cell_port("exact", G, P)


def law_port(G, P, f, scheme):
    """d(port)/dh of an exact layer with K'(1 + h c_K p eps), S'_s(1 + h c_S p eps), p eps = f P:
    G (f P) [c_K F + (c_S - c_K) P F'] in (du, dv, dc) form."""
    cS, cK = LAWC[scheme]
    fd, f12 = F_parts(P)
    xd, x12 = xF_prime_parts(P)
    pref = G * f * np.asarray(P, complex)
    du = pref * (cK * fd + (cS - cK) * xd)
    dc = pref * (cK * f12 + (cS - cK) * x12)
    return du, du, dc


def cell_uniform(G, P, M):
    """M equal cells of the cell scheme, closed form (units K'/b' times G): Y0 = 2M tanh(a), g = 2M a,
    a = asinh(sqrt(P)/(2M)); Y12 = Y0/sinh g, Y11 - Y12 = Y0 tanh(g/2)."""
    M = np.asarray(M, float)
    P = np.asarray(P, complex)
    a = np.arcsinh(np.sqrt(P) / (2 * M))
    Y0 = 2 * M * np.tanh(a)
    g = 2 * M * a
    eg = np.exp(-g)
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        c = Y0 * 2 * eg / (-np.expm1(-2 * g))
        u = Y0 * (-np.expm1(-g)) / (1 + eg)
    G = np.asarray(G)
    return G * u, G * u, G * c


def stack2(p1, p2):
    """(u, v, c) of p1 above p2; algebraically identical to a <- a - c^2/m etc. with m = b + a2."""
    u, v, c = p1
    u2, v2, c2 = p2
    s = v + u2
    m = c + c2 + s
    return u + c * s / m, v2 + c2 * s / m, c * c2 / m


def stack2_dual(p1, d1, p2, d2):
    """stack2 with forward-mode derivatives."""
    u, v, c = p1
    du, dv, dc = d1
    u2, v2, c2 = p2
    du2, dv2, dc2 = d2
    s = v + u2
    ds = dv + du2
    m = c + c2 + s
    dm = dc + dc2 + ds
    out = (u + c * s / m, v2 + c2 * s / m, c * c2 / m)
    dout = (du + (dc * s + c * ds) / m - c * s * dm / m ** 2,
            dv2 + (dc2 * s + c2 * ds) / m - c2 * s * dm / m ** 2,
            (dc * c2 + c * dc2) / m - c * c2 * dm / m ** 2)
    return out, dout


def stack_cells(scheme, k, x, n):
    """Stack of cells along the last axis of k, x (shape (..., C)); n: active cells per row (broadcast to the
    leading shape); rows with fewer cells are left unchanged after their last cell."""
    C = k.shape[-1]
    st = cell_port(scheme, k[..., 0], x[..., 0])
    for i in range(1, C):
        nxt = cell_port(scheme, k[..., i], x[..., i])
        new = stack2(st, nxt)
        act = np.asarray(n) > i
        st = tuple(np.where(act, a, b) for a, b in zip(new, st))
    return st


def stack_cells_law(k, x, n, scheme):
    """Law derivative of a stack of cells, every cell replaced by an exact layer (x = p eps_c, f = 1)."""
    C = k.shape[-1]
    st = cell_port("exact", k[..., 0], x[..., 0])
    ds = law_port(k[..., 0], x[..., 0], 1.0, scheme)
    for i in range(1, C):
        nxt = cell_port("exact", k[..., i], x[..., i])
        dn = law_port(k[..., i], x[..., i], 1.0, scheme)
        new, dnew = stack2_dual(st, ds, nxt, dn)
        act = np.asarray(n) > i
        st = tuple(np.where(act, a, b) for a, b in zip(new, st))
        ds = tuple(np.where(act, a, b) for a, b in zip(dnew, ds))
    return st, ds


def stack_literal(ports):
    """Elimination formula a <- a - c^2/m, b <- b2 - c2^2/m, c <- c c2/m on (a, b, c) ports (double; for the
    self-check against the (u, v, c) form)."""
    a, b, c = ports[0]
    for a2, b2, c2 in ports[1:]:
        m = b + a2
        a, b, c = a - c * c / m, b2 - c2 * c2 / m, c * c2 / m
    return a, b, c


# ------------------------------------------------------------------ system
class System:
    """Vectorised system for npts points. T, S: (npts, N); j: (npts,) pumped aquifer (0-based); r: (npts,);
    aquitards: list of (pos, spec), pos = ('between', i) | ('top', 'const'|'closed') | ('bottom', ...).
    spec kinds: 'uniform' {G, tc}, 'cells' {k, eps, n, mk, meps, nm} (shape (npts, C) and (npts, L)),
    'kernel' {G, tc, Y}."""

    def __init__(self, T, S, j, r, aquitards):
        self.T = np.asarray(T, float)
        self.S = np.asarray(S, float)
        self.npts, self.N = self.T.shape
        self.j = np.asarray(j, int)
        self.r = np.asarray(r, float)
        self.aq = aquitards

    def eps(self, M=None):
        """eps = max eps_c over all aquitards (uniform: t_c/M^2)."""
        e = np.zeros(self.npts)
        for pos, sp in self.aq:
            if sp["kind"] == "uniform":
                e = np.maximum(e, sp["tc"] / np.asarray(M, float) ** 2)
            elif sp["kind"] == "cells":
                e = np.maximum(e, np.where(np.arange(sp["eps"].shape[1])[None, :] < sp["n"][:, None],
                                           sp["eps"], 0.0).max(axis=1))
            else:
                e = np.maximum(e, sp["tc"])
        return e


def ports_of(sp, p, variant, M=None, scheme="cell"):
    """Port (u, v, c) of one aquitard spec at p (npts, nn). variant: 'exact' or 'discrete'."""
    if sp["kind"] == "uniform":
        G, tc = sp["G"][:, None], sp["tc"][:, None]
        if variant == "exact":
            return exact_port(G, p * tc)
        Mv = np.broadcast_to(np.asarray(M, float), (len(sp["G"]),))[:, None]
        if scheme == "cell":
            return cell_uniform(G, p * tc, Mv)
        Mi = int(np.max(Mv))
        k = np.broadcast_to((G * Mv)[..., None], p.shape + (Mi,))
        x = np.broadcast_to((p * tc / Mv ** 2)[..., None], p.shape + (Mi,))
        return stack_cells(scheme, k, x, Mv)
    if sp["kind"] == "cells":
        if variant == "exact":
            k = np.broadcast_to(sp["mk"][:, None, :], p.shape + sp["mk"].shape[1:])
            x = p[..., None] * sp["meps"][:, None, :]
            return stack_cells("exact", k, x, sp["nm"][:, None])
        k = np.broadcast_to(sp["k"][:, None, :], p.shape + sp["k"].shape[1:])
        x = p[..., None] * sp["eps"][:, None, :]
        return stack_cells(scheme, k, x, sp["n"][:, None])
    if sp["kind"] == "kernel":
        G, tc = sp["G"][:, None], sp["tc"][:, None]
        if variant == "exact":
            return exact_port(G, p * tc)
        y11, y12 = sp["Y"](p * tc)
        return G * (y11 - y12), G * (y11 - y12), G * y12
    raise ValueError(sp["kind"])


def law_ports_of(sp, p, scheme="cell"):
    """(exact port, law derivative) of one aquitard; uniform: derivative for M = 1 (divide by M^2)."""
    if sp["kind"] == "uniform":
        G, tc = sp["G"][:, None], sp["tc"][:, None]
        P = p * tc
        return exact_port(G, P), law_port(G, P, 1.0, scheme)
    if sp["kind"] == "cells":
        k = np.broadcast_to(sp["k"][:, None, :], p.shape + sp["k"].shape[1:])
        x = p[..., None] * sp["eps"][:, None, :]
        return stack_cells_law(k, x, sp["n"][:, None], scheme)
    raise ValueError(sp["kind"])


def _face_terms(pos, port, dport=None):
    """List of (row, col, value[, derivative]) contributions of one aquitard to B."""
    u, v, c = port
    if dport is not None:
        du, dv, dc = dport
    kind = pos[0]
    if kind == "between":
        i = pos[1]
        out = [(i, i, c + u), (i + 1, i + 1, c + v), (i, i + 1, -c), (i + 1, i, -c)]
        if dport is not None:
            out = [(i, i, c + u, dc + du), (i + 1, i + 1, c + v, dc + dv), (i, i + 1, -c, -dc), (i + 1, i, -c, -dc)]
        return out
    if kind == "top":        # aquifer 0 touches the lower face (v)
        if pos[1] == "const":
            val = c + v
            der = None if dport is None else dc + dv
        else:
            val = v + c * u / (c + u)
            der = None if dport is None else dv + (dc * u * u + c * c * du) / (c + u) ** 2
        return [("top", "top", val) if dport is None else ("top", "top", val, der)]
    if kind == "bottom":     # aquifer N-1 touches the upper face (u)
        if pos[1] == "const":
            val = c + u
            der = None if dport is None else dc + du
        else:
            val = u + c * v / (c + v)
            der = None if dport is None else du + (dc * v * v + c * c * dv) / (c + v) ** 2
        return [("bot", "bot", val) if dport is None else ("bot", "bot", val, der)]
    raise ValueError(pos)


def assemble(sy, p, ports, dports=None):
    """B (npts, nn, N, N) and dB (law) from the aquitard ports."""
    N = sy.N
    B = np.zeros(p.shape + (N, N), complex)
    dB = None if dports is None else np.zeros_like(B)
    for i in range(N):
        B[..., i, i] = p * sy.S[:, i:i + 1]
    for k, (pos, _) in enumerate(sy.aq):
        terms = _face_terms(pos, ports[k], None if dports is None else dports[k])
        for t in terms:
            a, b = t[0], t[1]
            a = 0 if a == "top" else (N - 1 if a == "bot" else a)
            b = 0 if b == "top" else (N - 1 if b == "bot" else b)
            B[..., a, b] += t[2]
            if dB is not None:
                dB[..., a, b] += t[3]
    return B, dB


def _colj(X, j):
    """X (npts, nn, N, N) -> column j of each point: (npts, nn, N)."""
    n0, n1 = X.shape[:2]
    return X[np.arange(n0)[:, None], np.arange(n1)[None, :], :, j[:, None]]


def fK(sy, lam, r0=False):
    """2 K0(r sqrt(lambda)) (or -log(lambda) for r = 0 differences) and its derivative in lambda."""
    sq = np.sqrt(lam)
    if r0:
        return -np.log(lam), -1.0 / lam
    rr = sy.r[:, None, None]
    z = rr * sq
    return 2 * sps.kv(0, z), -rr * sps.kv(1, z) / sq


def eig_data(sy, B, r0=False):
    D = 1.0 / np.sqrt(sy.T)
    A = D[:, None, :, None] * B * D[:, None, None, :]
    lam, V = np.linalg.eig(A)
    Vi = np.linalg.inv(V)
    f, fp = fK(sy, lam, r0)
    return dict(D=D, lam=lam, V=V, Vi=Vi, f=f, fp=fp, r0=r0)


def H_of(sy, ed):
    """[V diag(f) V^-1]_ij for all i: (npts, nn, N)."""
    Vij = _colj(ed["Vi"], sy.j)
    return np.einsum("...ik,...k->...i", ed["V"], ed["f"] * Vij)


def dH_of(sy, ed, dB):
    """Derivative of [V f(Lambda) V^-1]_ij for B -> B + dB (Daleckii-Krein)."""
    D = ed["D"]
    dA = D[:, None, :, None] * dB * D[:, None, None, :]
    lam, f, fp = ed["lam"], ed["f"], ed["fp"]
    dl = lam[..., :, None] - lam[..., None, :]
    df = f[..., :, None] - f[..., None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        G = df / dl
    near = np.abs(dl) < 1e-6 * np.abs(lam[..., :, None])
    if np.any(near):
        mid = 0.5 * (lam[..., :, None] + lam[..., None, :])
        mid = np.broadcast_to(mid, G.shape)
        rr = np.broadcast_to(sy.r[:, None, None, None], G.shape)
        sq = np.sqrt(mid[near])
        if ed.get("r0"):
            G[near] = -1.0 / mid[near]
        else:
            G[near] = -rr[near] * sps.kv(1, rr[near] * sq) / sq
    X = ed["Vi"] @ dA @ ed["V"]
    Y = ed["V"] @ (X * G) @ ed["Vi"]
    return _colj(Y, sy.j)


def times_p(sy, t, n):
    """Talbot nodes p (npts, n) as built inside columns.talbot_fixed."""
    t = np.asarray(t, float)
    k = np.arange(1, n)
    th = k * np.pi / n
    cot = 1.0 / np.tan(th)
    rr = 2.0 * n / (5.0 * t)
    sk = rr[:, None] * th[None, :] * (cot[None, :] + 1j)
    return np.concatenate([rr[:, None].astype(complex), sk], axis=1)


def invert(F, t, n):
    """columns.talbot_fixed; F(p) returns (..., npts, n)."""
    return AP.talbot_fixed(F, np.asarray(t, float), n)


def evaluate(sy, n, Ms=None, laws=(), vol=False, discrete=False, t=None, r0=False, scheme="cell"):
    """Time values at t (default sy.t) with n fixed-Talbot nodes (columns.talbot_fixed).
    Ms: list of M (uniform aquitards, cell closed form); discrete=True: one variant from the specs themselves
    ('cells' or 'kernel'). Returns dict with e (nvar, npts, N) = (s_M - s)/U, law[scheme] (npts, N) = L/U for
    the specs' cells (uniform: M = 1), vol (nvar, npts, N) = sqrt(S_i S_j)(I_M - I)/Q, H (npts, N) = s/U."""
    t = sy.t if t is None else t
    variants = list(Ms) if Ms is not None else ([None] if discrete else [])
    nv, N = len(variants), sy.N
    sqS = np.sqrt(sy.S * sy.S[np.arange(sy.npts), sy.j][:, None])

    def F(p):
        ex = [ports_of(s, p, "exact") for _, s in sy.aq]
        B, _ = assemble(sy, p, ex)
        ed = eig_data(sy, B, r0)
        out = []
        if not r0:
            out.append(H_of(sy, ed))
        for sc in laws:
            dps_ = []
            for _, s in sy.aq:
                if s["kind"] == "uniform":
                    dps_.append(law_port(s["G"][:, None], p * s["tc"][:, None], 1.0, sc))
                else:
                    kk = np.broadcast_to(s["k"][:, None, :], p.shape + s["k"].shape[1:])
                    xx = p[..., None] * s["eps"][:, None, :]
                    dps_.append(stack_cells_law(kk, xx, s["n"][:, None], sc)[1])
            _, dB = assemble(sy, p, ex, dps_)
            out.append(dH_of(sy, ed, dB))
        if vol:
            Bi = np.linalg.inv(B)
            Bij = _colj(Bi, sy.j)
        for M in variants:
            pm = [ports_of(s, p, "discrete", M, scheme) for _, s in sy.aq]
            BM, _ = assemble(sy, p, pm)
            edM = eig_data(sy, BM, r0)
            out.append(H_of(sy, edM) - (H_of(sy, ed) if r0 else out[0]))
            if vol:
                BMi = np.linalg.inv(BM)
                out.append(-np.einsum("...ik,...k->...i", BMi, np.einsum("...ik,...k->...i", BM - B, Bij)))
        arr = np.stack(out, 0)                          # (Q, npts, nn, N)
        return np.moveaxis(arr, -1, 1) / p              # (Q, N, npts, nn)
    vals = invert(F, t, n)                              # (Q, N, npts)
    vals = np.moveaxis(vals, 1, -1)                     # (Q, npts, N)
    res, q = {}, 0
    if not r0:
        res["H"] = vals[0]
        q = 1
    res["law"] = {}
    for sc in laws:
        res["law"][sc] = vals[q]
        q += 1
    e, v = [], []
    for _ in variants:
        e.append(vals[q])
        q += 1
        if vol:
            v.append(vals[q] * sqS)
            q += 1
    res["e"] = np.array(e) if e else None
    res["vol"] = np.array(v) if v else None
    return res


# ------------------------------------------------------------------ case builders (dimensionless T2 = S2 = r = 1)
CASE_PARAMS = {"a": ["t_over_tc", "r_over_B_sq", "Sp_over_S2"],
               "a_prime": ["t_over_tc", "r_over_B_sq", "Sp_over_S2"],
               "b": ["t_over_tc", "r_over_B_sq", "Sp_over_S2", "S1_over_S2", "T1_over_T2"],
               "c": ["t_over_tc", "r_over_B_sq", "Sp_over_S2", "S1_over_S2", "T1_over_T2", "S3_over_S2", "T3_over_T2",
                     "r_over_B2_sq", "Sp2_over_S2"]}
RANGE_KEY = {"t_over_tc": "t_over_tc", "r_over_B_sq": "r_over_B_sq", "Sp_over_S2": "Sp_over_S2",
             "S1_over_S2": "S1_over_S2", "T1_over_T2": "T1_over_T2", "S3_over_S2": "S1_over_S2",
             "T3_over_T2": "T1_over_T2", "r_over_B2_sq": "r_over_B_sq", "Sp2_over_S2": "Sp_over_S2"}


def case_box(case, ranges=None, t_lo=None):
    ranges = ranges or CFG["b3"]["ranges"]
    names = CASE_PARAMS[case]
    lo = np.array([np.log10(ranges[RANGE_KEY[n]][0]) for n in names])
    hi = np.array([np.log10(ranges[RANGE_KEY[n]][1]) for n in names])
    if t_lo is not None:
        lo[0] = np.log10(t_lo)
    return lo, hi


def sample(case, n, rng, t_lo=None, t_hi=None):
    lo, hi = case_box(case)
    if t_lo is not None:
        lo[0] = np.log10(t_lo)
    if t_hi is not None:
        hi[0] = np.log10(t_hi)
    L = lo + (hi - lo) * rng.random((n, len(lo)))
    well = rng.integers(0, 3, n) if case == "c" else None
    return L, well


def build_case(case, X, well=None, columns=None):
    """System for points X (npts, d) of linear parameter values. columns: None (uniform aquitards) or a list
    (one per aquitard) of normalised random column shapes {d, kap, sig, n, mat, nm} (npts, C)."""
    X = np.atleast_2d(X)
    n = X.shape[0]
    one = np.ones(n)
    tc1 = X[:, 2] / X[:, 1]
    specs = [dict(kind="uniform", G=X[:, 1], tc=tc1)]
    if case in ("a", "a_prime"):
        T, S, j = one[:, None], one[:, None], np.zeros(n, int)
        pos = [("top", "const" if case == "a" else "closed")]
    elif case == "b":
        T = np.stack([X[:, 4], one], 1)
        S = np.stack([X[:, 3], one], 1)
        j = np.ones(n, int)
        pos = [("between", 0)]
    elif case == "c":
        T = np.stack([X[:, 4], one, X[:, 6]], 1)
        S = np.stack([X[:, 3], one, X[:, 5]], 1)
        j = np.asarray(well, int)
        specs.append(dict(kind="uniform", G=X[:, 7], tc=X[:, 8] / X[:, 7]))
        pos = [("between", 0), ("between", 1)]
    else:
        raise ValueError(case)
    if columns is not None:
        g_S = [(X[:, 1], X[:, 2])] + ([(X[:, 7], X[:, 8])] if case == "c" else [])
        specs = [column_spec(col, g, Sp) for col, (g, Sp) in zip(columns, g_S)]
    sy = System(T, S, j, one, list(zip(pos, specs)))
    sy.t = X[:, 0] * tc1
    sy.tc = tc1
    return sy


def column_spec(col, g, Sp):
    """Scale a normalised column (d sum 1 over active cells, kap, sig relative K', S'_s) so that
    1/sum(delta/K') = g and sum(S'_s delta) = Sp. Returns a 'cells' spec with material layers for the exact
    column; t_c := Sp/g."""
    d, kap, sig, n = col["d"], col["kap"], col["sig"], col["n"]
    act = np.arange(d.shape[1])[None, :] < n[:, None]
    R = np.where(act, d / kap, 0).sum(1)              # sum delta/K' for b' = K_ref = 1
    Sg = np.where(act, sig * d, 0).sum(1)
    G0 = g * R                                         # K_ref/b'
    tau0 = Sp / (G0 * Sg)                              # b'^2 S_ref/K_ref
    k = G0[:, None] * kap / d
    eps = tau0[:, None] * d * d * sig / kap
    mk = G0[:, None] * col["mkap"] / col["md"]
    meps = tau0[:, None] * col["md"] ** 2 * col["msig"] / col["mkap"]
    return dict(kind="cells", k=np.where(act, k, 1.0), eps=np.where(act, eps, 0.0), n=n, mk=mk, meps=meps,
                nm=col["nm"], tc=Sp / g)


# ------------------------------------------------------------------ run metadata
class Run:
    def __init__(self, script, name, extra=()):
        self.script, self.name = Path(script).resolve(), name
        self.extra = [Path(__file__).resolve(), CFG_PATH, ROOT / "experiments" / "aplus" / "columns.py"] + \
            [Path(e).resolve() for e in extra]
        self.t0 = time.time()
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.h_start = self.hashes()
        for d in (OUT, FIG, CSVF, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.logf = open(LOG / f"{name}.log", "a", encoding="utf-8")

    def hashes(self):
        return {str(f.relative_to(ROOT)).replace("\\", "/"): AP.sha256(f) for f in [self.script] + self.extra}

    def log(self, s):
        line = f"[{time.strftime('%H:%M:%S')}] {s}"
        print(line, flush=True)
        self.logf.write(line + "\n")
        self.logf.flush()

    def save(self, results, rows=None, seeds=None, suffix="", workers=None):
        h_end = self.hashes()
        data = dict(script=self.name, config=CFG, config_file="configs/bounds.json",
                    config_sha256=AP.sha256(CFG_PATH), git=AP.git_info(), hashes_start=self.h_start,
                    hashes_end=h_end, hashes_equal=self.h_start == h_end, run_valid=self.h_start == h_end,
                    versions=dict(AP.versions(), flint=_flint_version()), started=self.started,
                    wall_time_s=round(time.time() - self.t0, 2), workers=workers, seeds=seeds or {},
                    results=results)
        fn = OUT / f"{self.name}{suffix}.json"
        fn.write_text(json.dumps(AP.jsonable(data), indent=1), encoding="utf-8")
        if rows:
            import csv
            keys = []
            for r in rows:
                keys += [k for k in r if k not in keys]
            with open(OUT / f"{self.name}{suffix}.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                for r in rows:
                    w.writerow({k: AP.jsonable(r.get(k)) for k in keys})
        self.log(f"saved {fn.name}; hashes equal: {self.h_start == h_end}; wall {time.time() - self.t0:.1f} s")
        return fn


def _flint_version():
    try:
        import flint
        return flint.__version__
    except ImportError:
        return None


def workers():
    """Free logical cores minus one (config rule), at least 1, at most 6."""
    n, info = AP.free_workers(lo=2, hi=7)
    return max(1, min(6, n - 1)), info


def compare_json(f1, f2):
    a = json.loads(Path(f1).read_text(encoding="utf-8"))["results"]
    b = json.loads(Path(f2).read_text(encoding="utf-8"))["results"]
    return AP.compare_obj(a, b, skip=("started", "wall_time_s", "elapsed_s", "seconds", "workers", "time_s"))


# ------------------------------------------------------------------ lockstep Nelder-Mead
def nelder_mead(fun, X0, lo, hi, iters, step=0.25):
    """Minimise fun over the box [lo, hi] from every row of X0 (K, d) at once. fun: (k, d) -> (k,).
    Standard coefficients 1, 2, 0.5, 0.5; points clipped to the box; nan counts as +inf."""
    X0 = np.atleast_2d(np.asarray(X0, float))
    K, d = X0.shape
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)

    def clip(x):
        return np.clip(x, lo, hi)

    def ev(x):
        if len(x) == 0:
            return np.zeros(0)
        v = np.asarray(fun(x), float)
        return np.where(np.isfinite(v), v, np.inf)

    S = np.repeat(X0[:, None, :], d + 1, axis=1)
    for i in range(d):
        st = np.where(X0[:, i] + step <= hi[i], step, -step)
        S[:, i + 1, i] += st
    S = clip(S)
    F = ev(S.reshape(-1, d)).reshape(K, d + 1)
    for _ in range(iters):
        o = np.argsort(F, axis=1)
        S = np.take_along_axis(S, o[:, :, None], axis=1)
        F = np.take_along_axis(F, o, axis=1)
        xw, fb, fs, fw = S[:, -1], F[:, 0], F[:, -2], F[:, -1]
        xc = S[:, :-1].mean(axis=1)
        xr = clip(2 * xc - xw)
        fr = ev(xr)
        expd = fr < fb
        accr = (fr >= fb) & (fr < fs)
        outc = (fr >= fs) & (fr < fw)
        inc = fr >= fw
        x2 = np.where(expd[:, None], clip(xc + 2 * (xr - xc)),
                      np.where(outc[:, None], xc + 0.5 * (xr - xc), xc + 0.5 * (xw - xc)))
        need = ~accr
        f2 = np.full(K, np.inf)
        f2[need] = ev(x2[need])
        nx, nf = xw.copy(), fw.copy()
        m = expd & (f2 < fr)
        nx[m], nf[m] = x2[m], f2[m]
        m = expd & ~(f2 < fr)
        nx[m], nf[m] = xr[m], fr[m]
        nx[accr], nf[accr] = xr[accr], fr[accr]
        m = outc & (f2 <= fr)
        nx[m], nf[m] = x2[m], f2[m]
        m = inc & (f2 < fw)
        nx[m], nf[m] = x2[m], f2[m]
        shrink = (outc & ~(f2 <= fr)) | (inc & ~(f2 < fw))
        S[:, -1], F[:, -1] = nx, nf
        if shrink.any():
            idx = np.flatnonzero(shrink)
            Ss = S[idx, :1] + 0.5 * (S[idx, 1:] - S[idx, :1])
            S[idx, 1:] = Ss
            F[idx, 1:] = ev(Ss.reshape(-1, d)).reshape(len(idx), d)
    o = np.argmin(F, axis=1)
    return S[np.arange(K), o], F[np.arange(K), o]


# ------------------------------------------------------------------ rounding selection
def select_group(v28, v24, scale, top=None, thr=None):
    """Rounding rule of the config for one group: returns (accepted mask, flagged mask, list of flagged
    indices to recompute in 40 digits, number discarded)."""
    top = top or CORE["rounding"]["top"]
    thr = CORE["rounding"]["threshold"] if thr is None else thr
    ok = np.isfinite(v28) & np.isfinite(v24)
    flag = ok & (np.abs(v28 - v24) * scale > thr)
    acc = ok & ~flag
    va = np.sort(v28[acc])[::-1]
    kth = va[top - 1] if va.size >= top else -np.inf
    cand = np.flatnonzero(flag & (v28 > kth))
    cand = cand[np.argsort(v28[cand])[::-1]][:top]
    return acc, flag, cand, int(flag.sum() - len(cand))


# ------------------------------------------------------------------ mpmath reference (40 digits)
def mp_port(scheme, k, x):
    """Literal (a, b, c) of one cell / exact layer in mpmath."""
    if scheme == "cell":
        return k * (2 - 4 / (4 + x)), k * (2 - 4 / (4 + x)), 4 * k / (4 + x)
    if scheme == "node":
        return k * (1 + x / 2), k * (1 + x / 2), k
    if scheme == "fe":
        return k * (1 + x / 3), k * (1 + x / 3), k * (1 - x / 6)
    w = mp.sqrt(x)
    a = k * w * mp.coth(w)
    return a, a, k * w / mp.sinh(w)


def mp_stack(ports):
    a, b, c = ports[0]
    for a2, b2, c2 in ports[1:]:
        m = b + a2
        a, b, c = a - c * c / m, b2 - c2 * c2 / m, c * c2 / m
    return a, b, c


def mp_column_ports(col, p, h=0, law=None):
    """col: dict(kind='cells', cells=[(k, eps)], scheme) or dict(kind='layers', layers=[(k, eps_layer,
    eps_cell)]) (exact layers; law perturbation h with law=(c_S, c_K) uses eps_cell)."""
    if col["kind"] == "cells":
        return mp_stack([mp_port(col["scheme"], k, p * e) for k, e in col["cells"]])
    ports = []
    layers = col["cells_law"] if (h and "cells_law" in col) else col["layers"]
    for k, el, ec in layers:
        if h and law is not None:
            cS, cK = law
            xc = p * ec
            kk = k * (1 + h * cK * xc)
            P = p * el * (1 + h * cS * xc) / (1 + h * cK * xc)
        else:
            kk, P = k, p * el
        ports.append(mp_port("exact", kk, P))
    return mp_stack(ports)


def mp_B(sp, p, cols, h=0, law=None):
    """sp: dict(T, S, pos list); cols: list of column dicts (one per aquitard)."""
    N = len(sp["T"])
    B = mp.matrix(N, N)
    for i in range(N):
        B[i, i] = p * sp["S"][i]
    for pos, col in zip(sp["pos"], cols):
        a, b, c = mp_column_ports(col, p, h, law)
        if pos[0] == "between":
            i = pos[1]
            B[i, i] += a
            B[i + 1, i + 1] += b
            B[i, i + 1] -= c
            B[i + 1, i] -= c
        elif pos[0] == "top":
            B[0, 0] += b if pos[1] == "const" else b - c * c / a
        else:
            B[N - 1, N - 1] += a if pos[1] == "const" else a - c * c / b
    return B


def mp_H(sp, B):
    N = len(sp["T"])
    D = [1 / mp.sqrt(x) for x in sp["T"]]
    A = mp.matrix(N, N)
    for i in range(N):
        for k in range(N):
            A[i, k] = D[i] * B[i, k] * D[k]
    if N == 1:
        lam, V = [A[0, 0]], mp.matrix([[1]])
    else:
        lam, V = mp.eig(A)
    Vi = mp.inverse(V)
    j = sp["j"]
    if sp.get("r0"):
        f = [-mp.log(x) for x in lam]
    else:
        f = [2 * mp.besselk(0, sp["r"] * mp.sqrt(x)) for x in lam]
    return [mp.fsum(V[i, k] * f[k] * Vi[k, j] for k in range(N)) for i in range(N)]


def _talbot_mp():
    import r11_contours_fast as R11F
    return R11F.talbot_mp


def mp_quantity(sp, cols_M, cols_ex, t, quantity, law=None, scale=1.0):
    """40-digit time values for every aquifer i. quantity: 'e' ((s_M - s)/U), 'law' (L/U with law), 'res'
    (e - L/U), 'vol' (sqrt(S_i S_j)(I_M - I)/(Q) per unit Q, times scale), 'H' (s/U, exact)."""
    tal = _talbot_mp()
    N = len(sp["T"])
    hstep = mp.mpf(CORE["law"]["mpmath"].split("h = ")[1].split(",")[0])
    with mp.workdps(MP_DPS):
        sp = dict(sp)
        sp["T"] = [mp.mpf(x) for x in sp["T"]]
        sp["S"] = [mp.mpf(x) for x in sp["S"]]
        sp["r"] = mp.mpf(sp.get("r", 1.0))

        def F(p):
            if quantity == "vol":
                BM = mp_B(sp, p, cols_M)
                Bx = mp_B(sp, p, cols_ex)
                IM, Ix = mp.inverse(BM), mp.inverse(Bx)
                j = sp["j"]
                return tuple(mp.sqrt(sp["S"][i] * sp["S"][j]) * (IM[i, j] - Ix[i, j]) / p * scale for i in range(N))
            out = [mp.mpf(0)] * N
            if quantity in ("e", "res"):
                HM = mp_H(sp, mp_B(sp, p, cols_M))
                Hx = mp_H(sp, mp_B(sp, p, cols_ex))
                out = [(a - b) / p for a, b in zip(HM, Hx)]
            if quantity == "H":
                Hx = mp_H(sp, mp_B(sp, p, cols_ex))
                out = [a / p for a in Hx]
            if quantity in ("law", "res"):
                Hp = mp_H(sp, mp_B(sp, p, cols_ex, hstep, law))
                Hm = mp_H(sp, mp_B(sp, p, cols_ex, -hstep, law))
                L = [(a - b) / (2 * hstep) / p for a, b in zip(Hp, Hm)]
                out = [o - l for o, l in zip(out, L)] if quantity == "res" else L
            return tuple(out)
        vals = tal(F, mp.mpf(float(t)), MP_N)
        return [float(v) for v in vals]


def mp_case(sy, idx, M=None, column_mode=False):
    """mp description of point idx of a System built by build_case: (sp, cols_M, cols_ex)."""
    sp = dict(T=[float(x) for x in sy.T[idx]], S=[float(x) for x in sy.S[idx]], j=int(sy.j[idx]),
              r=float(sy.r[idx]), pos=[pos for pos, _ in sy.aq])
    cols_M, cols_ex = [], []
    for pos, s in sy.aq:
        if s["kind"] == "uniform":
            G, tc = mp.mpf(float(s["G"][idx])), mp.mpf(float(s["tc"][idx]))
            Mi = int(M)
            cols_M.append(dict(kind="cells", scheme="cell", cells=[(G * Mi, tc / Mi ** 2)] * Mi))
            cols_ex.append(dict(kind="layers", layers=[(G, tc, tc / Mi ** 2)]))
        else:
            n = int(s["n"][idx])
            cells = [(mp.mpf(float(s["k"][idx, c])), mp.mpf(float(s["eps"][idx, c]))) for c in range(n)]
            cols_M.append(dict(kind="cells", scheme="cell", cells=cells))
            nm = int(s["nm"][idx])
            # exact column by materials; law on the cells (each cell as an exact layer)
            lay = [(mp.mpf(float(s["mk"][idx, m])), mp.mpf(float(s["meps"][idx, m])), None) for m in range(nm)]
            cols_ex.append(dict(kind="layers", layers=lay, cells_law=[(k, e, e) for k, e in cells]))
    return sp, cols_M, cols_ex
