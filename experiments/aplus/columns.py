"""Common module of the A+ pilot: aquitard columns, transfer functions, Laplace inversion and the
one- and two-aquifer Laplace solutions. All pilot scripts import only from this module.

Dimensionless column: zeta = z/b' in [0, 1], P = p t_c, t_c = b'^2 S'_s / K'. Transfer functions are
divided by K'/b':
  Y11(P): flux at the loaded face / head at that face, zero head at the opposite face;
  Y12(P): flux at the opposite face / head at the loaded face, same conditions.
Exact: Y11 = w coth w, Y12 = w / sinh w, w = sqrt(P).
Discrete column (as in multiaquifer): cell-centred finite volumes, cell thicknesses d_i (sum 1), interior face
conductance 1/(distance between neighbouring centres), boundary face 1/(d_edge/2); cell yield P d_i.
"""
import hashlib
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
import scipy.special as sps

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CONFIG = ROOT / "configs" / "aplus_pilot.json"
OUT = ROOT / "results" / "aplus"
FIG = OUT / "fig"
CSV_FIG = ROOT / "results_csv"
LOG = ROOT / "results" / "log"


def load_config():
    return json.loads(CONFIG.read_text(encoding="utf-8"))


# ------------------------------------------------------------------ grids
def uniform(M):
    return np.full(M, 1.0 / M)


def geometric(M, rho):
    """Symmetric grid refined towards both faces: from each face cell i = 1..M/2 ~ rho^(i-1)."""
    if M % 2:
        raise ValueError("geometric grid needs even M")
    half = rho ** np.arange(M // 2, dtype=float)
    d = np.r_[half, half[::-1]]
    return d / d.sum()


def grid_mp(kind, M, rho, dps=50):
    """The same grid built in mpmath arithmetic (rho read as its decimal string), for the 50-digit late-time
    check: a float grid has sum(d) - 1 ~ 1e-16, which dominates (Y_M(P) - 1)/P at P = 1e-20."""
    with mp.workdps(dps):
        if kind == "uniform":
            return [mp.mpf(1) / M] * M
        r = mp.mpf(repr(float(rho)))
        half = [r ** i for i in range(M // 2)]
        d = half + half[::-1]
        s = mp.fsum(d)
        return [x / s for x in d]


def grid_list(cfg):
    c = cfg["column"]
    out = [dict(name=f"U{M}", kind="uniform", M=M, rho=1.0, d=uniform(M)) for M in c["uniform_M"]]
    out += [dict(name=f"G{M}_{rho:g}", kind="geometric", M=M, rho=rho, d=geometric(M, rho))
            for M in c["geometric_M"] for rho in c["geometric_rho"]]
    return out


def conductances(d, edge_factor=2.0):
    """Dimensionless face conductances (units K'/b'): boundary edge_factor/d_edge (2/d = 1/(d/2)),
    interior 2/(d_i + d_{i+1}). edge_factor = 1 is the deliberate error K'/delta."""
    d = np.asarray(d, float)
    return edge_factor / d[0], 2.0 / (d[:-1] + d[1:]), edge_factor / d[-1]


# ------------------------------------------------------------------ transfer functions
def Y_exact(P):
    """(Y11, Y12) for complex or real P (numpy), stable for small and large |P|."""
    P = np.asarray(P, complex)
    w = np.sqrt(P)
    em = np.exp(-w)
    den = -np.expm1(-2 * w)                       # 1 - exp(-2w)
    small = np.abs(w) < 1e-4
    with np.errstate(invalid="ignore", divide="ignore"):
        y11 = w * (1 + em * em) / den
        y12 = 2 * w * em / den
    if np.any(small):
        p = P[small]
        y11[small] = 1 + p / 3 - p * p / 45
        y12[small] = 1 - p / 6 + 7 * p * p / 360
    return y11, y12


def Y_discrete(P, d, edge_factor=2.0):
    """(Y11_M, Y12_M) by the complex Thomas algorithm, vectorised over P (O(M) per P)."""
    P = np.atleast_1d(np.asarray(P, complex))
    g0, gi, gM = conductances(d, edge_factor)
    M = len(d)
    gl = np.r_[g0, gi]                             # left face of cell i
    gr = np.r_[gi, gM]                             # right face of cell i
    diag = P[None, :] * np.asarray(d)[:, None] + (gl + gr)[:, None]
    # forward sweep: a_i h_{i-1} + b_i h_i + c_i h_{i+1} = r_i, a_i = -gl_i, c_i = -gr_i, r_1 = g0
    cp = np.empty((M, P.size), complex)
    rp = np.empty((M, P.size), complex)
    cp[0] = -gr[0] / diag[0]
    rp[0] = g0 / diag[0]
    for i in range(1, M):
        den = diag[i] + gl[i] * cp[i - 1]
        cp[i] = -gr[i] / den
        rp[i] = (gl[i] * rp[i - 1]) / den
    h = np.empty((M, P.size), complex)
    h[-1] = rp[-1]
    for i in range(M - 2, -1, -1):
        h[i] = rp[i] - cp[i] * h[i + 1]
    return g0 * (1 - h[0]), gM * h[-1]


def Y_discrete_mp(P, d, edge_factor=2, dps=30):
    """Same Thomas algorithm in mpmath arithmetic (d given as floats or mp numbers)."""
    with mp.workdps(dps):
        d = [x if isinstance(x, mp.mpf) else mp.mpf(float(x)) for x in d]
        P = mp.mpmathify(P)
        M = len(d)
        g0 = mp.mpf(edge_factor) / d[0]
        gM = mp.mpf(edge_factor) / d[-1]
        gi = [2 / (d[i] + d[i + 1]) for i in range(M - 1)]
        gl = [g0] + gi
        gr = gi + [gM]
        diag = [P * d[i] + gl[i] + gr[i] for i in range(M)]
        cp, rp = [None] * M, [None] * M
        cp[0] = -gr[0] / diag[0]
        rp[0] = g0 / diag[0]
        for i in range(1, M):
            den = diag[i] + gl[i] * cp[i - 1]
            cp[i] = -gr[i] / den
            rp[i] = gl[i] * rp[i - 1] / den
        h = [None] * M
        h[-1] = rp[-1]
        for i in range(M - 2, -1, -1):
            h[i] = rp[i] - cp[i] * h[i + 1]
        return g0 * (1 - h[0]), gM * h[-1]


def Y_exact_mp(P):
    P = mp.mpmathify(P)
    if P == 0:
        return mp.mpf(1), mp.mpf(1)
    w = mp.sqrt(P)
    return w * mp.coth(w), w / mp.sinh(w)


def make_kernel(spec):
    """spec: 'exact', 'none' (Y11 = Y12 = 1) or a cell-thickness array; returns f(P) -> (Y11, Y12)."""
    if isinstance(spec, str) and spec == "exact":
        return Y_exact
    if isinstance(spec, str) and spec == "none":
        return lambda P: (np.ones_like(np.asarray(P, complex)), np.ones_like(np.asarray(P, complex)))
    d = np.asarray(spec, float)

    def f(P):
        shp = np.shape(P)
        y11, y12 = Y_discrete(np.ravel(P), d)
        return y11.reshape(shp), y12.reshape(shp)
    return f


def make_kernel_mp(spec):
    if isinstance(spec, str) and spec == "exact":
        return Y_exact_mp
    if isinstance(spec, str) and spec == "none":
        return lambda P: (mp.mpf(1), mp.mpf(1))
    d = list(np.asarray(spec, float))
    return lambda P: Y_discrete_mp(P, d)


# ------------------------------------------------------------------ Laplace inversion
def talbot_fixed(F, t, n=24):
    """Fixed Talbot contour (Abate and Valko 2004) in double precision. F maps a complex array p to a
    complex array (any leading shape, broadcast along the last axis = nodes). t: 1-D array."""
    t = np.atleast_1d(np.asarray(t, float))
    k = np.arange(1, n)
    th = k * np.pi / n
    cot = 1.0 / np.tan(th)
    r = 2.0 * n / (5.0 * t)                              # (nt,)
    sk = r[:, None] * th[None, :] * (cot[None, :] + 1j)  # (nt, n-1)
    sig = th + (th * cot - 1.0) * cot
    p = np.concatenate([r[:, None].astype(complex), sk], axis=1)     # (nt, n)
    Fp = F(p)
    w = np.concatenate([np.full((t.size, 1), 0.5 + 0j), (np.exp(t[:, None] * sk) * (1 + 1j * sig[None, :]))], axis=1)
    w[:, 0] *= np.exp(r * t)
    return (r / n) * np.real(np.sum(w * Fp, axis=-1))


def talbot_fixed_multi(F, t, keys, n=24):
    """As talbot_fixed, but F(p) returns a dict; all keys are inverted from one evaluation of F."""
    t = np.atleast_1d(np.asarray(t, float))
    k = np.arange(1, n)
    th = k * np.pi / n
    cot = 1.0 / np.tan(th)
    r = 2.0 * n / (5.0 * t)
    sk = r[:, None] * th[None, :] * (cot[None, :] + 1j)
    sig = th + (th * cot - 1.0) * cot
    p = np.concatenate([r[:, None].astype(complex), sk], axis=1)
    Fp = F(p)
    w = np.concatenate([np.full((t.size, 1), 0.5 + 0j), (np.exp(t[:, None] * sk) * (1 + 1j * sig[None, :]))], axis=1)
    w[:, 0] *= np.exp(r * t)
    return {key: (r / n) * np.real(np.sum(w * Fp[key], axis=-1)) for key in keys}


def invert_mp(F, t, method="talbot", dps=30):
    with mp.workdps(dps):
        return float(mp.re(mp.invertlaplace(F, mp.mpf(t), method=method)))


# ------------------------------------------------------------------ physical set-up
class Setup:
    """Dimensional parameters of one cell. base: T2, S2, b', K' (config); groups: r/B (r/B2), S'/S2,
    and for configuration 2 S1/S2, T1/T2."""

    def __init__(self, base, r_over_B, Sp_over_S2, S1_over_S2=None, T1_over_T2=None, Kp=None):
        self.T2, self.S2 = base["T2_m2_d"], base["S2"]
        self.bp, self.Kp = base["b_prime_m"], (base["K_prime_m_d"] if Kp is None else Kp)
        self.Kp_ref = base["K_prime_m_d"]
        self.Ssp = Sp_over_S2 * self.S2 / self.bp
        B2_ref = np.sqrt(self.T2 * self.bp / self.Kp_ref)
        self.r = r_over_B * B2_ref
        self.tc = self.bp ** 2 * self.Ssp / self.Kp_ref     # t_c of the reference K' (time axis)
        self.tc_actual = self.bp ** 2 * self.Ssp / self.Kp if self.Kp > 0 else np.inf
        self.Q = 4 * np.pi * self.T2 * 1.0                  # Q/(4 pi T2) = 1 m
        self.two = S1_over_S2 is not None
        if self.two:
            self.S1 = S1_over_S2 * self.S2
            self.T1 = T1_over_T2 * self.T2
        self.beta = r_over_B / 4 * np.sqrt(Sp_over_S2)

    def leak(self, p, Yfun, T):
        """(K'/b')/T * (Y11, Y12) at P = p t_c (zero when K' = 0)."""
        if self.Kp == 0:
            z = np.zeros_like(np.asarray(p, complex))
            return z, z
        y11, y12 = Yfun(np.asarray(p, complex) * self.tc_actual)
        c = self.Kp / self.bp / T
        return c * y11, c * y12


def laplace_config1(st, p, Yfun):
    """Configuration 1: dict of Laplace images s2 (pumped aquifer), V_pumped, V_far."""
    p = np.asarray(p, complex)
    l11, l12 = st.leak(p, Yfun, st.T2)
    q = p * st.S2 / st.T2 + l11
    sq = np.sqrt(q)
    s2 = st.Q / (2 * np.pi * st.T2 * p) * sps.kv(0, st.r * sq)
    Vp = st.Q * l11 / (p ** 2 * q)        # Q (K'/(b' T2)) Y11 / (p^2 q)
    Vf = st.Q * l12 / (p ** 2 * q)
    return dict(s2=s2, V_pumped=Vp, V_far=Vf)


def config2_matrix(st, p, Yfun):
    p = np.asarray(p, complex)
    a11, a12 = st.leak(p, Yfun, st.T1)
    a22, a21 = st.leak(p, Yfun, st.T2)
    A = np.empty(p.shape + (2, 2), complex)
    A[..., 0, 0] = p * st.S1 / st.T1 + a11
    A[..., 0, 1] = -a12
    A[..., 1, 0] = -a21
    A[..., 1, 1] = p * st.S2 / st.T2 + a22
    return A


def laplace_config2(st, p, Yfun, eig="closed"):
    """Configuration 2: s1, s2, V_pumped (face of aquifer 2), V_far (face of aquifer 1), and the two
    balance residuals. eig: 'closed' (2x2 formula) or 'numpy' (numpy.linalg.eig). No eigh."""
    p = np.asarray(p, complex)
    A = config2_matrix(st, p, Yfun)
    f2 = st.Q / (st.T2 * p)
    a, b, c, d = A[..., 0, 0], A[..., 0, 1], A[..., 1, 0], A[..., 1, 1]
    if eig == "numpy":
        lam, V = np.linalg.eig(A)
    else:
        tr2 = 0.5 * (a + d)
        x = 0.5 * (a - d)
        # coupling y = sqrt(b) sqrt(c) (y^2 = b c). When |y| <= 1e-100 max(|a|, |d|) (Y12 ~ 1e-100 or smaller at
        # large P) the coupling is dropped in the eigen-decomposition only: the eigenvalues then differ from a, d
        # by < 1e-200 relative, below double precision, and b c can no longer underflow (S1 = S2, T1 = T2 gives
        # a = d exactly, where an underflowed b c made both eigenvectors equal).
        y = np.sqrt(b) * np.sqrt(c)
        weak = np.abs(y) <= 1e-100 * np.maximum(np.abs(a), np.abs(d))
        be, ce = np.where(weak, 0.0, b), np.where(weak, 0.0, c)
        disc = np.sqrt(x ** 2 + be * ce)
        lam = np.stack([tr2 - disc, tr2 + disc], axis=-1)
        # eigenvectors: (b, lam - a) or (lam - d, c), choose the better conditioned one; scaled by the
        # largest component
        # lam_k - a = -x -/+ disc and lam_k - d = x -/+ disc are formed directly: lam_k itself may round to tr2
        V = np.empty(A.shape, complex)
        for k, sgn in ((0, -1.0), (1, 1.0)):
            v1 = np.stack([be, -x + sgn * disc], axis=-1)
            v2 = np.stack([x + sgn * disc, ce], axis=-1)
            n1, n2 = np.max(np.abs(v1), axis=-1), np.max(np.abs(v2), axis=-1)
            use1 = n1 >= n2
            v = np.where(use1[..., None], v1, v2)
            nrm = np.where(use1, n1, n2)
            deg = nrm <= 1e-250 * np.maximum(np.abs(a), np.abs(d))
            v = np.where(deg[..., None], np.stack([np.where(k == 0, 1.0, 0.0) * np.ones_like(a),
                                                   np.where(k == 0, 0.0, 1.0) * np.ones_like(a)], axis=-1), v)
            nrm = np.where(deg, 1.0, nrm)
            V[..., :, k] = v / nrm[..., None]
    rhs = np.stack([np.zeros_like(f2), f2], axis=-1)
    coef = np.linalg.solve(V, rhs[..., None])[..., 0]
    K = sps.kv(0, st.r * np.sqrt(lam))
    s = np.einsum("...ij,...j->...i", V, K * coef) / (2 * np.pi)
    # volumes: I = A^-1 (0, Q/(T2 p))
    det = a * d - b * c
    I1 = -b * f2 / det
    I2 = a * f2 / det
    l11_2, l12_2 = st.leak(p, Yfun, 1.0)    # (K'/b') Y
    V2 = (l11_2 * I2 - l12_2 * I1) / p
    V1 = (l12_2 * I2 - l11_2 * I1) / p
    res_p = (st.S2 * I2 + V2) / (st.Q / p ** 2) - 1
    # far balance relative to V1; where V1 < 1e-12 of the pumped volume Q/p^2 the denominator is 1e-12 Q/p^2
    res_f = (st.S1 * I1 - V1) / np.maximum(np.abs(V1), 1e-12 * np.abs(st.Q / p ** 2))
    return dict(s1=s[..., 0], s2=s[..., 1], V_pumped=V2, V_far=V1, balance_pumped=res_p, balance_far=res_f)


# ---- mpmath versions (30-digit reference)
def laplace_config1_mp(st, p, Ymp, which):
    p = mp.mpmathify(p)
    if st.Kp == 0:
        l11 = l12 = mp.mpf(0)
    else:
        y11, y12 = Ymp(p * mp.mpf(st.tc_actual))
        c = mp.mpf(st.Kp) / st.bp / st.T2
        l11, l12 = c * y11, c * y12
    q = p * mp.mpf(st.S2) / st.T2 + l11
    if which == "s2":
        return st.Q / (2 * mp.pi * st.T2 * p) * mp.besselk(0, st.r * mp.sqrt(q))
    if which == "V_pumped":
        return st.Q * l11 / (p ** 2 * q)
    return st.Q * l12 / (p ** 2 * q)


def laplace_config2_mp(st, p, Ymp, which):
    p = mp.mpmathify(p)
    if st.Kp == 0:
        y11 = y12 = mp.mpf(0)
        c = mp.mpf(0)
    else:
        y11, y12 = Ymp(p * mp.mpf(st.tc_actual))
        c = mp.mpf(st.Kp) / st.bp
    a = p * mp.mpf(st.S1) / st.T1 + c * y11 / st.T1
    b = -c * y12 / st.T1
    cc = -c * y12 / st.T2
    d = p * mp.mpf(st.S2) / st.T2 + c * y11 / st.T2
    f2 = st.Q / (st.T2 * p)
    if which in ("V_pumped", "V_far"):
        det = a * d - b * cc
        I1, I2 = -b * f2 / det, a * f2 / det
        if which == "V_pumped":
            return c * (y11 * I2 - y12 * I1) / p
        return c * (y12 * I2 - y11 * I1) / p
    A = mp.matrix([[a, b], [cc, d]])
    E, ER = mp.eig(A)
    w = mp.inverse(ER) * mp.matrix([0, f2])
    v = [w[k] * mp.besselk(0, st.r * mp.sqrt(E[k])) for k in range(2)]
    s = ER * mp.matrix(v)
    return (s[0] if which == "s1" else s[1]) / (2 * mp.pi)


def evaluate(st, config, Yfun, t, which, n=24):
    """Time-domain values of `which` at times t (fixed Talbot, double precision)."""
    lap = laplace_config1 if config == 1 else laplace_config2
    return talbot_fixed(lambda p: lap(st, p, Yfun)[which], t, n)


def evaluate_mp(st, config, spec, t, which, method="talbot", dps=30):
    Ymp = make_kernel_mp(spec)
    lap = laplace_config1_mp if config == 1 else laplace_config2_mp
    with mp.workdps(dps):
        return invert_mp(lambda p: lap(st, p, Ymp, which), t, method, dps)


# ------------------------------------------------------------------ error measures
def window_max(t, err, mask, t_min):
    """Largest |err| over nodes with mask and t >= t_min: (index, value) or (None, None)."""
    m = mask & (t >= t_min * (1 - 1e-12))
    if not m.any():
        return None, None
    i = np.flatnonzero(m)
    k = int(i[np.argmax(np.abs(err[m]))])
    return k, float(err[k])


def refine_max(fun, t, k, lo_bound, n_iter=12):
    """Golden-section search of |fun(t)| in ln t between the neighbours of node k (not below lo_bound).
    fun returns (err, valid). Returns (t*, err*)."""
    a = np.log(max(t[k - 1], lo_bound)) if k > 0 else np.log(t[k])
    b = np.log(t[k + 1]) if k < len(t) - 1 else np.log(t[k])
    best = (float(t[k]), None)
    e0, ok0 = fun(float(t[k]))
    best = (float(t[k]), e0 if ok0 else None)
    if b <= a:
        return best
    g = (np.sqrt(5) - 1) / 2

    def f(x):
        e, ok = fun(float(np.exp(x)))
        return (abs(e) if ok else -1.0), e
    x1, x2 = b - g * (b - a), a + g * (b - a)
    (f1, e1), (f2, e2) = f(x1), f(x2)
    cand = [(np.exp(x1), f1, e1), (np.exp(x2), f2, e2)]
    for _ in range(n_iter):
        if f1 >= f2:
            b, x2, f2, e2 = x2, x1, f1, e1
            x1 = b - g * (b - a)
            f1, e1 = f(x1)
            cand.append((np.exp(x1), f1, e1))
        else:
            a, x1, f1, e1 = x1, x2, f2, e2
            x2 = a + g * (b - a)
            f2, e2 = f(x2)
            cand.append((np.exp(x2), f2, e2))
    for tt, ff, ee in cand:
        if ff >= 0 and (best[1] is None or ff > abs(best[1])):
            best = (float(tt), float(ee))
    return best


# ------------------------------------------------------------------ run metadata and output
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def code_hashes(script, extra=()):
    files = [Path(script).resolve(), Path(__file__).resolve(), CONFIG] + [Path(e).resolve() for e in extra]
    return {str(f.relative_to(ROOT)).replace("\\", "/"): sha256(f) for f in files}


def git_info():
    try:
        h = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        d = subprocess.run(["git", "status", "--porcelain", "--", "experiments", "configs", "multiaquifer"], cwd=ROOT,
                           capture_output=True, text=True).stdout.strip()
        return {"commit": h or None, "tracked_code_clean": d == ""}
    except OSError:
        return {"commit": None, "tracked_code_clean": None}


def free_workers(lo=2, hi=6):
    """Worker count: logical cores minus busy cores (CPU load over 2 s), at least lo, at most hi."""
    import os
    try:
        import psutil
        n = psutil.cpu_count() or os.cpu_count()
        busy = int(round(n * psutil.cpu_percent(interval=2) / 100))
    except ImportError:
        n, busy = os.cpu_count(), None
    free = n - (busy or 0)
    return max(lo, min(hi, free)), dict(logical=n, busy=busy, rule=f"logical - busy, at least {lo}, at most {hi}")


def versions():
    return {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
            "mpmath": mp.__version__, "platform": platform.platform()}


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, float):
        return None if not np.isfinite(o) else o
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


class Run:
    """Collects metadata: config copy, git, hashes at start and end, versions, times, seeds."""

    def __init__(self, script, name, extra=()):
        self.script, self.name, self.extra = script, name, tuple(extra)
        self.cfg = load_config()
        self.t0 = time.time()
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.h_start = code_hashes(script, self.extra)
        LOG.mkdir(parents=True, exist_ok=True)
        OUT.mkdir(parents=True, exist_ok=True)
        FIG.mkdir(parents=True, exist_ok=True)
        self.logf = open(LOG / f"{name}.log", "a", encoding="utf-8")

    def log(self, s):
        line = f"[{time.strftime('%H:%M:%S')}] {s}"
        print(line, flush=True)
        self.logf.write(line + "\n")
        self.logf.flush()

    def save(self, results, rows=None, seeds=None, suffix=""):
        h_end = code_hashes(self.script, self.extra)
        data = dict(script=self.name, config=self.cfg, config_file="configs/aplus_pilot.json", git=git_info(),
                    hashes_start=self.h_start, hashes_end=h_end, hashes_equal=self.h_start == h_end,
                    run_valid=self.h_start == h_end, versions=versions(), started=self.started,
                    wall_time_s=round(time.time() - self.t0, 2), seeds=seeds or {}, results=results)
        fn = OUT / f"{self.name}{suffix}.json"
        fn.write_text(json.dumps(jsonable(data), indent=1), encoding="utf-8")
        if rows:
            import csv
            keys = []
            for r in rows:
                keys += [k for k in r if k not in keys]
            with open(OUT / f"{self.name}{suffix}.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                for r in rows:
                    w.writerow({k: jsonable(r.get(k)) for k in keys})
        self.log(f"saved {fn.name}; hashes equal: {self.h_start == h_end}")
        return fn


def figure_tools():
    """(plt, q1_style, series, logaxes): figures only from JSON, q1_style style, Okabe-Ito series."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mt
    sys.path.insert(0, str(ROOT / "tools"))
    sys.path.insert(0, str(ROOT / "experiments" / "revision"))
    import q1_style as U
    import rstyle as Rs
    U.apply_style()

    def logaxes(ax, x=True, y=True):
        if x:
            ax.set_xscale("log")
        if y:
            ax.set_yscale("log")
        for a, on in ((ax.xaxis, x), (ax.yaxis, y)):
            if on:
                a.set_major_locator(mt.LogLocator(base=10, numticks=7))
                a.set_major_formatter(mt.FuncFormatter(
                    lambda v, _: f"{v:g}" if 1e-2 <= v <= 1e3 else rf"$10^{{{int(round(np.log10(v)))}}}$"))
                a.set_minor_formatter(mt.NullFormatter())
    return plt, U, Rs.series, logaxes


def write_figure_sources(stem, rows, source_json):
    """CSV of the plotted data in results_csv/ and <stem>_sources.json next to the figure."""
    import csv
    CSV_FIG.mkdir(exist_ok=True)
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(CSV_FIG / f"{stem}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: jsonable(r.get(k)) for k in keys})
    (FIG / f"{stem}_sources.json").write_text(json.dumps(dict(
        figure=f"results/aplus/fig/{stem}.png", source_json=f"results/aplus/{Path(source_json).name}",
        source_sha256=sha256(source_json), data_csv=f"results_csv/{stem}.csv", git=git_info()), indent=1),
        encoding="utf-8")


def compare_runs(f1, f2, skip=("started", "wall_time_s", "elapsed_s", "seconds", "workers")):
    """Largest difference between two result JSONs (numbers: relative, others: equality)."""
    a = json.loads(Path(f1).read_text())["results"]
    b = json.loads(Path(f2).read_text())["results"]
    return compare_obj(a, b, skip)


def compare_obj(a, b, skip=("started", "wall_time_s", "elapsed_s", "seconds", "workers")):
    """Largest relative difference of all numbers in two JSON-like objects (non-numbers: equality)."""
    a, b = json.loads(json.dumps(jsonable(a))), json.loads(json.dumps(jsonable(b)))
    worst = [0.0, None, 0]

    def walk(x, y, path):
        if isinstance(x, dict) and isinstance(y, dict):
            for k in set(x) | set(y):
                if any(s in k for s in skip):
                    continue
                walk(x.get(k), y.get(k), path + "/" + k)
        elif isinstance(x, list) and isinstance(y, list):
            if len(x) != len(y):
                worst[:] = [np.inf, path + " (length)", worst[2]]
                return
            for i, (u, v) in enumerate(zip(x, y)):
                walk(u, v, f"{path}[{i}]")
        elif isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
            worst[2] += 1
            dlt = abs(x - y) / max(abs(x), abs(y), 1e-300) if x != y else 0.0
            if dlt > worst[0]:
                worst[:2] = [dlt, path]
        elif x != y:
            worst[:] = [np.inf, path, worst[2]]
    walk(a, b, "")
    return dict(max_rel_difference=worst[0], where=worst[1], n_numbers=worst[2])
