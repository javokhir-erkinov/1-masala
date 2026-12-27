"""Bounded domain library of the criteria stage, A4 (configs/criteria.json, a4_bounded).

Omega is a circle (well at the centre) or a rectangle; on every piece of the boundary the same condition holds in
all aquifers (head given 'D' or closed 'N'). With phi_n, sigma_n the normalised eigenfunctions and eigenvalues of
-Laplace, the Laplace image of the drawdown in U_ij units is

    s_i/U_ij = (4 pi/p) sum_n phi_n(x) phi_n(x0) [(sigma_n + A(p))^-1]_ij,   A = T^-1/2 B(p) T^-1/2,

B(p) from experiments/bounds/core.py (ports, assemble: called, not rewritten). With A = V diag(lambda) V^-1 every
quantity is a mode sum of functions of sigma built from the poles 1/(sigma + lambda_k). The mode sum follows
a4_bounded.numerics: the function is computed at 160 nodes uniform in u = ln(sigma + sigma_1/2) over
[0, sigma_top] and interpolated by a cubic spline to the modes sigma_n < sigma_top, which enter with the smooth
partition chi(sigma_n/sigma_top); the rest of the sum is its free-space (Weyl) continuum. Since the spline is
linear in the node values, the interpolated mode sum is a fixed linear functional of the node values (weights
beta_m = sum_n phi_n(x) phi_n(x0) chi_n b_m(sigma_n), b_m the cardinal splines); the continuum adds Gauss-Legendre
nodes. Nothing is smoothed by exp(-sigma a).

The time error of implicit Euler uses, per node sigma, the symmetric matrix D^-1/2 (sigma T^ + K^) D^-1/2 of the
cell-centred column network (numpy.linalg.eigh); its free-space part (x != x0) is a Bromwich integral with the
kernel prod(1 - z tau_m)^-1 minus the Talbot value of the same image.
"""
import numpy as np
import scipy.special as sps
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
import mpmath as mp

import criteria_common as K

C = K.C15
A4 = K.CFG["a4_bounded"]
NUM = A4["numerics"]
FOURPI = 4.0 * np.pi
N_TALBOT = NUM["talbot"]["n"]
N_CHECK = NUM["talbot"]["check"]
N_NODES = 160
EPS_T_MIN = NUM["eps_over_t_min"]

# ------------------------------------------------------------------ proved constants (closed form)
PHI0 = A4["bounds"]["phi0_over_pi"] * np.pi
PSI0 = PHI0 / 2.0
JJ = 1.0 / (30.0 * np.sin(PHI0)) + 1.0 / (36.0 * np.cos(PSI0))
C8 = 1.0 / (12.0 * np.cos(PSI0) ** 2 * abs(np.cos(PHI0)))
C9 = JJ / (2.0 * np.cos(PSI0) ** 2 * np.cos(PHI0) ** 2)
C9P = JJ / (4.0 * np.pi * np.cos(PSI0) ** 2 * abs(np.cos(PHI0)))
CV = float(A4["bounds"]["B8"]["CV"])


def _logk(theta, N):
    x = 1.0 / (1.0 - theta - 1.0 / N)
    return np.log(x) - (1.0 - theta) * N * np.log1p(x / N) - np.log(theta - 1.0 / N)


def kappa(N, precise=False):
    """K(N) = min over 1/N < theta < 1 - 1/N of x (1 + x/N)^(-(1 - theta) N)/(theta - 1/N), x = 1/(1 - theta - 1/N):
    2001-point start grid, bounded minimize_scalar; precise: mpmath (dps 30) root of the derivative."""
    N = float(N)
    lo, hi = 1.0 / N, 1.0 - 1.0 / N
    th = np.linspace(lo, hi, 2003)[1:-1]
    v = _logk(th, N)
    i = int(np.argmin(v))
    a, b = th[max(i - 1, 0)], th[min(i + 1, th.size - 1)]
    r = minimize_scalar(lambda q: _logk(q, N), bounds=(a, b), method="bounded", options={"xatol": 1e-13})
    if not precise:
        return float(np.exp(r.fun)), float(r.x)
    with mp.workdps(30):
        Nm = mp.mpf(N)

        def f(q):
            x = 1 / (1 - q - 1 / Nm)
            return mp.log(x) - (1 - q) * Nm * mp.log(1 + x / Nm) - mp.log(q - 1 / Nm)
        q = mp.findroot(lambda q: mp.diff(f, q), mp.mpf(r.x))
        return float(mp.exp(f(q))), float(q)


# ------------------------------------------------------------------ smooth partition and quadrature
GLX, GLW = np.polynomial.legendre.leggauss(8)


def chi(s):
    """C-infinity partition: 1 for s <= 1/2, 0 for s >= 1."""
    u = np.clip(2.0 * np.asarray(s, float) - 1.0, 0.0, 1.0)

    def psi(v):
        out = np.zeros_like(v)
        m = v > 0
        out[m] = np.exp(-1.0 / v[m])
        return out
    a, b = psi(1.0 - u), psi(u)
    return a / (a + b)


def gl_panels(edges):
    edges = np.asarray(edges, float)
    a, b = edges[:-1], edges[1:]
    x = 0.5 * (b - a)[:, None] * GLX[None, :] + 0.5 * (a + b)[:, None]
    w = 0.5 * (b - a)[:, None] * GLW[None, :]
    return x.ravel(), w.ravel()


def _kn(n, z):
    """K_n of a complex array (principal branch), scaled form; K_n = 0 where Re z > 700 (below the smallest
    double; scipy returns NaN for |z| ~ 1e9)."""
    z = np.asarray(z, complex)
    out = np.zeros(z.shape, complex)
    m = z.real <= 700.0
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        out[m] = sps.kve(n, z[m]) * np.exp(-z[m])
    return out


def k0(z):
    return _kn(0, z)


def k1(z):
    return _kn(1, z)


# ------------------------------------------------------------------ domains
def jzeros(n):
    """First n positive zeros of J0: scipy.special.jn_zeros up to 5000, beyond McMahon's expansion with two
    Newton steps (config circle_modes)."""
    m = min(n, 5000)
    z = sps.jn_zeros(0, m)
    if n > m:
        k = np.arange(m + 1, n + 1, dtype=float)
        b = (k - 0.25) * np.pi
        x = b + 1.0 / (8.0 * b) - 124.0 / (3.0 * (8.0 * b) ** 3)
        for _ in range(2):
            x = x + sps.j0(x) / sps.j1(x)
        z = np.concatenate([z, x])
    return z


class Circle:
    """Disc of radius R with the head given on the rim; the well at the centre (only radial modes enter)."""
    kind = "circle"

    def __init__(self, R=1.0):
        self.R = float(R)
        self.cls = "dirichlet"
        self.h0 = 0.0
        self._z = jzeros(256)
        self.sigma0 = self.sigma1 = (self._z[0] / self.R) ** 2

    def zeros_upto(self, jmax):
        while self._z[-1] < jmax:
            self._z = jzeros(2 * self._z.size)
        return self._z[self._z < jmax]

    def dist(self, x):
        return self.R - float(np.hypot(*x))

    def modes(self, x, x0, sigma_top):
        assert np.hypot(*x0) == 0.0, "circle: well at the centre"
        j = self.zeros_upto(self.R * np.sqrt(sigma_top))
        r = float(np.hypot(*x))
        w = sps.j0(j * r / self.R) / (np.pi * self.R ** 2 * sps.j1(j) ** 2)
        return (j / self.R) ** 2, w

    def heat_centre(self, tau):
        """H(0, 0, tau) and dH/dtau (radial mode sums until exp(-sigma tau) < 1e-18)."""
        tau = np.atleast_1d(np.asarray(tau, float))
        H, dH = np.zeros_like(tau), np.zeros_like(tau)
        order = np.argsort(tau)
        for blk in np.array_split(order, max(1, tau.size // 64)):
            tmin = tau[blk].min()
            j = self.zeros_upto(self.R * np.sqrt(41.5 / tmin) + 10)
            sig = (j / self.R) ** 2
            wt = 1.0 / (np.pi * self.R ** 2 * sps.j1(j) ** 2)
            E = np.exp(-np.outer(tau[blk], sig))
            H[blk] = E @ wt
            dH[blk] = -(E @ (wt * sig))
        return H, dH

    def g4reg(self, x0, lam):
        """4 pi G_reg(lambda) at the centre: -2 K0(R k)/I0(R k), k = sqrt(lambda)."""
        z = self.R * np.sqrt(np.asarray(lam, complex))
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            return -2.0 * sps.kve(0, z) / sps.ive(0, z) * np.exp(-z - np.abs(z.real))

    def g4_closed(self, r, lam):
        """4 pi [G(r, 0; lambda)] = 2 K0(r k) - 2 K0(R k) I0(r k)/I0(R k) (r > 0), for checks."""
        k = np.sqrt(np.asarray(lam, complex))
        zr, zR = r * k, self.R * k
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            corr = sps.kve(0, zR) * sps.ive(0, zr) / sps.ive(0, zR) * np.exp(-zR + np.abs(zr.real) - np.abs(zR.real))
        return 2.0 * k0(zr) - 2.0 * corr


def modes1d(L, bl, br, kmax):
    """One-dimensional modes on [0, L]: DD sin(k pi x/L), NN cos(k pi x/L), DN sin((k + 1/2) pi x/L),
    ND cos((k + 1/2) pi x/L); returns (q, eigenvalues (q pi/L)^2)."""
    k = np.arange(int(kmax), dtype=float)
    if bl == "D" and br == "D":
        q = k + 1.0
    elif bl == "N" and br == "N":
        q = k
    else:
        q = k + 0.5
    return q, (q * np.pi / L) ** 2


def fun1d(L, bl, q, x):
    arg = q * np.pi * x / L
    if bl == "D":
        return np.sqrt(2.0 / L) * np.sin(arg)
    f = np.sqrt(2.0 / L) * np.cos(arg)
    return np.where(q == 0, np.sqrt(1.0 / L), f)


def heat1d(L, bl, br, x, tau):
    """Diagonal one-dimensional heat kernel H(x, x, tau) and its tau-derivative (mode sums until
    exp(-sigma tau) < 1e-18)."""
    tau = np.atleast_1d(np.asarray(tau, float))
    H, dH = np.zeros_like(tau), np.zeros_like(tau)
    order = np.argsort(tau)
    for blk in np.array_split(order, max(1, tau.size // 32)):
        tmin = tau[blk].min()
        kmax = int(L * np.sqrt(41.5 / tmin) / np.pi) + 3
        q, lam = modes1d(L, bl, br, kmax)
        f2 = fun1d(L, bl, q, x) ** 2
        E = np.exp(-np.outer(tau[blk], lam))
        H[blk] = E @ f2
        dH[blk] = -(E @ (f2 * lam))
    return H, dH


def gy(L, bb, bt, y0, kap2):
    """One-dimensional Green's function of -d2/dy2 + kappa^2 on [0, L] at y = y0 = source (closed form):
    (1/(2k)) (1 + sB e^(-2k y0)) (1 + sT e^(-2k (L - y0)))/(1 - sB sT e^(-2k L)), s = -1 head given, +1 closed."""
    k = np.sqrt(np.asarray(kap2, complex))
    sB = -1.0 if bb == "D" else 1.0
    sT = -1.0 if bt == "D" else 1.0
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        return ((1 + sB * np.exp(-2 * k * y0)) * (1 + sT * np.exp(-2 * k * (L - y0)))
                / (2 * k * (1 - sB * sT * np.exp(-2 * k * L))))


class Rect:
    """Rectangle [0, a] x [0, b]; bc = conditions on the left (x = 0), right, bottom (y = 0), top: 'D' head
    given, 'N' closed."""
    kind = "rect"

    def __init__(self, a, b, bc, cls=None):
        self.a, self.b, self.bc = float(a), float(b), bc
        self.closed = bc == "NNNN"
        self.cls = cls or ("dirichlet" if bc == "DDDD" else ("closed" if self.closed else "partial"))
        self.h0 = 1.0 / (self.a * self.b) if self.closed else 0.0
        _, lx = modes1d(self.a, bc[0], bc[1], 3)
        _, ly = modes1d(self.b, bc[2], bc[3], 3)
        ev = np.sort((lx[:, None] + ly[None, :]).ravel())
        self.sigma0 = float(ev[0])
        self.sigma1 = float(ev[ev > 0][0])
        self.signs = [(-1.0 if c == "D" else 1.0) for c in bc]

    def dist(self, x):
        return float(min(x[0], self.a - x[0], x[1], self.b - x[1]))

    def modes(self, x, x0, sigma_top):
        kx = int(self.a * np.sqrt(sigma_top) / np.pi) + 2
        ky = int(self.b * np.sqrt(sigma_top) / np.pi) + 2
        qx, lx = modes1d(self.a, self.bc[0], self.bc[1], kx)
        qy, ly = modes1d(self.b, self.bc[2], self.bc[3], ky)
        fx = fun1d(self.a, self.bc[0], qx, x[0]) * fun1d(self.a, self.bc[0], qx, x0[0])
        fy = fun1d(self.b, self.bc[2], qy, x[1]) * fun1d(self.b, self.bc[2], qy, x0[1])
        sig, w = [], []
        for i in range(kx):
            if lx[i] >= sigma_top:
                break
            m = ly < sigma_top - lx[i]
            sig.append(lx[i] + ly[m])
            w.append(fx[i] * fy[m])
        return np.concatenate(sig), np.concatenate(w)

    def heat(self, x, tau):
        """H(x, x, tau) = H_x H_y and dH/dtau."""
        hx, dhx = heat1d(self.a, self.bc[0], self.bc[1], x[0], tau)
        hy, dhy = heat1d(self.b, self.bc[2], self.bc[3], x[1], tau)
        return hx * hy, dhx * hy + hx * dhy

    # ---- boundary effect: image wells, shifted argument when 2e4 images do not reach R sqrt|lambda| >= 40
    def images(self, x0, rmax):
        a, b = self.a, self.b
        sL, sR, sB, sT = self.signs
        mx, my = int(rmax / (2 * a)) + 2, int(rmax / (2 * b)) + 2
        m = np.arange(-mx, mx + 1)
        n = np.arange(-my, my + 1)
        DX = np.concatenate([2 * m * a, 2 * m * a - 2 * x0[0]])
        SX = np.concatenate([(sL * sR) ** np.abs(m), sL * (sL * sR) ** np.abs(m)])
        OX = np.concatenate([m == 0, np.zeros(m.size, bool)])
        DY = np.concatenate([2 * n * b, 2 * n * b - 2 * x0[1]])
        SY = np.concatenate([(sB * sT) ** np.abs(n), sB * (sB * sT) ** np.abs(n)])
        OY = np.concatenate([n == 0, np.zeros(n.size, bool)])
        R = np.hypot(DX[:, None], DY[None, :])
        S = SX[:, None] * SY[None, :]
        keep = ~(OX[:, None] & OY[None, :]) & (R <= rmax)
        R, S = R[keep], S[keep]
        o = np.argsort(R)
        return R[o], S[o]

    def rcap(self):
        return np.sqrt(2e4 * self.a * self.b / np.pi)

    def _images_cached(self, x0, rmax):
        key = (float(x0[0]), float(x0[1]))
        cache = self.__dict__.setdefault("_img_cache", {})
        if key not in cache or cache[key][0] < rmax:
            r = max(rmax, 1.25 * self.rcap())
            cache[key] = (r,) + self.images(x0, r)
        _, R, S = cache[key]
        n = int(np.searchsorted(R, rmax, side="right"))
        return R[:n], S[:n]

    def _direct(self, x0, lam):
        sq = np.sqrt(lam)
        need = 40.0 / np.abs(sq)
        R, S = self._images_cached(x0, float(need.max()))
        out = np.zeros(lam.shape, complex)
        nimg = np.searchsorted(R, need, side="right")
        edges = [0, 64, 256, 1024, 4096, 8192, 16384, 10 ** 9]
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (nimg > lo) & (nimg <= hi) if lo > 0 else (nimg <= hi)
            if not sel.any():
                continue
            nn = int(min(nimg[sel].max(), R.size))
            z = R[:nn, None] * sq[sel][None, :]
            out[sel] = (S[:nn, None] * 2.0 * k0(z)).sum(0)
        return out

    def gdiff(self, x0, lam, mu, mmax=4000):
        """4 pi [G_Omega(x0, x0; lambda) - G_Omega(x0, x0; mu)]: modes along the shorter side, closed-form
        one-dimensional Green's function along the other."""
        if self.a <= self.b:
            L, bl, br, xs, Ly, bb, bt, ys = self.a, self.bc[0], self.bc[1], x0[0], self.b, self.bc[2], self.bc[3], x0[1]
        else:
            L, bl, br, xs, Ly, bb, bt, ys = self.b, self.bc[2], self.bc[3], x0[1], self.a, self.bc[0], self.bc[1], x0[0]
        q, al = modes1d(L, bl, br, mmax)
        X2 = fun1d(L, bl, q, xs) ** 2
        out = np.zeros(lam.shape, complex)
        gmu = gy(Ly, bb, bt, ys, al + mu)
        for i in range(0, lam.size, 64):
            lb = lam[i:i + 64]
            g = gy(Ly, bb, bt, ys, al[:, None] + lb[None, :])
            out[i:i + 64] = FOURPI * (X2[:, None] * (g - gmu[:, None])).sum(0)
        return out

    def g4reg(self, x0, lam):
        """4 pi G_reg(lambda) at the source point x0 (images k != 0 of 2 K0(R_k sqrt(lambda)) with signs)."""
        lam = np.asarray(lam, complex)
        shp = lam.shape
        lam = lam.ravel()
        need = 40.0 / np.abs(np.sqrt(lam))
        rc = self.rcap()
        out = np.zeros(lam.shape, complex)
        d = need <= rc
        if d.any():
            out[d] = self._direct(x0, lam[d])
        if (~d).any():
            mu = (40.0 / rc) ** 2
            gmu = self._direct(x0, np.array([mu], complex))[0]
            ls = lam[~d]
            out[~d] = gmu + self.gdiff(x0, ls, mu) + np.log(ls / mu)
        return out.reshape(shp)


def c_of_x(dom, x, h0=None, tau_lo=1e-8, tau_hi=10.0, n=1601, iters=80):
    """c(x) = sup_tau 4 pi tau [H(x, x, tau) - h0] on a log grid of tau/L^2 (L the larger side), refined by
    golden-section search in ln tau to relative 1e-5 or better."""
    h0 = dom.h0 if h0 is None else h0
    L2 = max(dom.a, dom.b) ** 2
    tau = L2 * np.logspace(np.log10(tau_lo), np.log10(tau_hi), n)
    H, _ = dom.heat(x, tau)
    v = FOURPI * tau * (H - h0)
    i = int(np.argmax(v))
    lo, hi = np.log(tau[max(i - 1, 0)]), np.log(tau[min(i + 1, n - 1)])

    def f(lt):
        tt = np.exp(lt)
        return float(FOURPI * tt * (dom.heat(x, tt)[0][0] - h0))
    lt, val = K.golden_max(f, lo, hi, iters)
    return max(val, float(v[i])), float(np.exp(lt))


# ------------------------------------------------------------------ mode-sum functional
class Functional:
    """S[f] ~ sum_n phi_n(x) phi_n(x0) f(sigma_n) as sum_s weights_s f(nodes_s) (+ the free-space term for
    x != x0, added by the caller from closed forms)."""

    def __init__(self, dom, x, x0, top_factor=1.0, n_nodes=N_NODES, exact=False):
        """exact=True: the modes themselves are the nodes (weights phi phi chi), no spline (check only)."""
        self.dom = dom
        x, x0 = np.asarray(x, float), np.asarray(x0, float)
        self.x, self.x0 = x, x0
        self.rho = float(np.hypot(*(x - x0)))
        self.same = self.rho == 0.0
        self.dmin = min(dom.dist(x), dom.dist(x0))
        st = (60.0 / self.dmin) ** 2 * top_factor
        self.sigma_top = st
        sig, w = dom.modes(x, x0, st)
        ss = dom.sigma1 / 2.0
        u = np.linspace(np.log(ss), np.log(st + ss), n_nodes)
        nodes = np.exp(u) - ss
        nodes[0] = 0.0
        spl = CubicSpline(u, np.eye(n_nodes), axis=0)
        wc = w * chi(sig / st)
        beta = np.zeros(n_nodes)
        for i in range(0, sig.size, 20000):
            beta += wc[i:i + 20000] @ spl(np.log(sig[i:i + 20000] + ss))
        self.n_modes = int(sig.size)
        self.modes_sig, self.modes_w = sig, w
        if self.same:
            v1 = np.log(st)
            e = np.concatenate([np.linspace(np.log(st / 2), v1, 9), v1 + np.linspace(0, 24, 13)[1:]])
            v, wv = gl_panels(e)
            s = np.exp(v)
            gam = (1.0 - chi(s / st)) * s * wv / FOURPI
        else:
            # sigma_q small: the time error and the late-time poles vary on scales far below sigma_1
            sq = 1e-12 * st
            self.sigma_q = sq
            ul = np.append(np.arange(np.log(sq), np.log(st + sq), 0.25), np.log(st + sq))
            ed = np.exp(ul) - sq
            ed[0] = 0.0
            kk = np.arange(1, int(self.rho * np.sqrt(st) / np.pi) + 1)
            ed = np.unique(np.concatenate([ed, (kk * np.pi / self.rho) ** 2, [st]]))
            ed = ed[(ed >= 0) & (ed <= st)]
            uu, wu = gl_panels(np.log(ed + sq))
            s = np.exp(uu) - sq
            gam = -sps.j0(self.rho * np.sqrt(s)) * chi(s / st) * (s + sq) * wu / FOURPI
        if exact:
            nodes, beta = sig, wc
            n_nodes = sig.size
        self.nodes = np.concatenate([nodes, s])
        self.weights = np.concatenate([beta, gam])
        self.n_spline = n_nodes

    def exact_sum(self, fvals_modes):
        """Plain truncated mode sum with the partition (for the spline check)."""
        return np.sum(self.modes_w * chi(self.modes_sig / self.sigma_top) * fvals_modes, axis=-1)


# ------------------------------------------------------------------ layered system
class Sys:
    """N aquifers (T, S), aquitards: list of dict(pos, G = K'/b', Sp = S'_s b', M) with pos as in core
    (('between', i), ('top', 'closed'|'const'), ('bottom', 'closed'|'const')); well aquifer j (0-based)."""

    def __init__(self, T, S, aq, j):
        self.T = np.asarray(T, float)
        self.S = np.asarray(S, float)
        self.N = self.T.size
        self.aq = aq
        self.j = int(j)

    @property
    def eps(self):
        return max(a["Sp"] / a["G"] / a["M"] ** 2 for a in self.aq)

    @property
    def ts(self):
        return (self.S.sum() + sum(a["Sp"] for a in self.aq)) / self.T.sum()

    def _core(self):
        T, S = self.T[None, :], self.S[None, :]
        aqs = [(a["pos"], dict(kind="uniform", G=np.array([a["G"]]), tc=np.array([a["Sp"] / a["G"]])))
               for a in self.aq]
        return C.System(T, S, np.array([self.j]), np.ones(1), aqs)

    def A(self, p, variant, law=False):
        """A = T^-1/2 B T^-1/2 at p (flat complex array); law: also dA of the exact columns, divided by M^2."""
        sy = self._core()
        P = np.asarray(p, complex).reshape(1, -1)
        if variant == "exact":
            ports = [C.ports_of(sp, P, "exact") for _, sp in sy.aq]
        else:
            ports = [C.ports_of(sp, P, "discrete", M=a["M"], scheme="cell") for (_, sp), a in zip(sy.aq, self.aq)]
        dports = None
        if law:
            dports = []
            for (_, sp), a in zip(sy.aq, self.aq):
                du, dv, dc = C.law_port(sp["G"][:, None], P * sp["tc"][:, None], 1.0, "cell")
                m2 = float(a["M"]) ** 2
                dports.append((du / m2, dv / m2, dc / m2))
        B, dB = C.assemble(sy, P, ports, dports)
        Dh = 1.0 / np.sqrt(self.T)
        A = Dh[:, None] * B[0] * Dh[None, :]
        if law:
            return A, Dh[:, None] * dB[0] * Dh[None, :]
        return A


def eigs(A):
    lam, V = np.linalg.eig(A)
    return lam, V, np.linalg.inv(V)


def zc(lamA, lamB, nodes, weights):
    """Z[p, k, l] = sum_s w_s/((s + lamA[p, k])(s + lamB[p, l]))."""
    rA = 1.0 / (nodes[None, :, None] + lamA[:, None, :])
    rB = 1.0 / (nodes[None, :, None] + lamB[:, None, :])
    return np.matmul(np.swapaxes(rA * weights[None, :, None], 1, 2), rB)


def _divdiff(f, fp, lam):
    """Divided differences G_kl = (f_k - f_l)/(lam_k - lam_l), f' on (near) coincident pairs."""
    dl = lam[..., :, None] - lam[..., None, :]
    df = f[..., :, None] - f[..., None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        G = df / dl
    near = np.abs(dl) <= 1e-9 * np.maximum(np.abs(lam[..., :, None]), 1e-300)
    if np.any(near):
        mid = np.broadcast_to(0.5 * (fp[..., :, None] + fp[..., None, :]), G.shape)
        G = np.where(near, mid, G)
    return G


def space_images(sysd, funcs, p, law=False):
    """Laplace images (U units) at flat p for every functional and observation aquifer:
    e = (s_M - s)/U (shape (nf, P, N)); law: also L/U of the exact columns (law_port/M^2)."""
    j = sysd.j
    if law:
        A, dA = sysd.A(p, "exact", law=True)
    else:
        A = sysd.A(p, "exact")
    AM = sysd.A(p, "discrete")
    lam, V, Vi = eigs(A)
    lamM, VM, ViM = eigs(AM)
    X = ViM @ (A - AM) @ V
    Y = VM[:, :, :, None] * X[:, None, :, :] * Vi[:, None, None, :, j]
    c = V * Vi[:, :, j][:, None, :]
    cM = VM * ViM[:, :, j][:, None, :]
    if law:
        XL = Vi @ dA @ V
        YL = -(V[:, :, :, None] * XL[:, None, :, :] * Vi[:, None, None, :, j])
    out_e, out_l = [], []
    for f in funcs:
        Z = zc(lamM, lam, f.nodes, f.weights)
        val = FOURPI * np.einsum("pikl,pkl->pi", Y, Z)
        if not f.same:
            sqM, sq = np.sqrt(lamM), np.sqrt(lam)
            val = val + np.einsum("pik,pk->pi", cM, 2.0 * k0(f.rho * sqM)) - np.einsum("pik,pk->pi", c, 2.0 * k0(f.rho * sq))
        out_e.append(val)
        if law:
            ZL = zc(lam, lam, f.nodes, f.weights)
            vl = FOURPI * np.einsum("pikl,pkl->pi", YL, ZL)
            if not f.same:
                sq = np.sqrt(lam)
                fv = 2.0 * k0(f.rho * sq)
                fpv = -f.rho * k1(f.rho * sq) / sq
                G = _divdiff(fv, fpv, lam)
                vl = vl + np.einsum("pikl,pkl->pi", -YL, G)
            out_l.append(vl)
    pe = np.asarray(p, complex).reshape(-1)
    E = np.stack(out_e, 0) / pe[None, :, None]
    if law:
        return E, np.stack(out_l, 0) / pe[None, :, None]
    return E


def space_error(sysd, funcs, t, n=N_TALBOT, law=False):
    """e(t) (and L(t)) in U units: arrays (nf, N, nt)."""
    t = np.atleast_1d(np.asarray(t, float))

    def F(p):
        nt, nn = p.shape
        r = space_images(sysd, funcs, p.reshape(-1), law=law)
        if law:
            e, l = r
            st = np.stack([e, l], 0)
        else:
            st = r[None]
        st = st.reshape(st.shape[0], st.shape[1], nt, nn, sysd.N)
        return np.moveaxis(st, -1, 2)          # (q, nf, N, nt, nn)
    v = C.invert(F, t, n)
    return (v[0], v[1]) if law else v[0]


def boundary_images(sysd, dom, x0, p):
    """(s_bounded - s_plane)/U_jj image at the well point of the pumped aquifer (exact columns)."""
    j = sysd.j
    A = sysd.A(p, "exact")
    lam, V, Vi = eigs(A)
    c = V[:, j, :] * Vi[:, :, j]
    g = dom.g4reg(x0, lam)
    return (c * g).sum(-1) / np.asarray(p, complex).reshape(-1)


def boundary_effect(sysd, dom, x0, t, n=N_TALBOT):
    t = np.atleast_1d(np.asarray(t, float))

    def F(p):
        nt, nn = p.shape
        return boundary_images(sysd, dom, x0, p.reshape(-1)).reshape(nt, nn)
    return C.invert(F, t, n)


def t_at_boundary_effect(sysd, dom, x0, level, t_lo, t_hi, n_scan=60, iters=50):
    """First time where |boundary effect| = level (log scan, then bisection in ln t); None if never."""
    ts = np.logspace(np.log10(t_lo), np.log10(t_hi), n_scan)
    k = None
    for b0 in range(0, n_scan, 12):          # the scan stops at the block with the first crossing
        be = np.abs(boundary_effect(sysd, dom, x0, ts[b0:b0 + 12]))
        above = np.nonzero(be >= level)[0]
        if above.size:
            k = b0 + int(above[0])
            break
    if k is None or k == 0:
        return None
    lo, hi = np.log(ts[k - 1]), np.log(ts[k])
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if abs(boundary_effect(sysd, dom, x0, [np.exp(mid)])[0]) >= level:
            hi = mid
        else:
            lo = mid
    return float(np.exp(0.5 * (lo + hi)))


# ------------------------------------------------------------------ time error (implicit Euler)
def network(sysd, sigma):
    """Eigen-decomposition of D^-1/2 (sigma T^ + K^) D^-1/2 of the M-cell column network for every sigma:
    returns lam (ns, n) (clipped at 0), v (ns, n, n), aquifer rows are 0..N-1."""
    N = sysd.N
    Dv = list(sysd.S)
    edges = []          # (a, b, g)
    diag_extra = {}
    nidx = N
    for a in sysd.aq:
        M, G, Sp = int(a["M"]), a["G"], a["Sp"]
        cells = list(range(nidx, nidx + M))
        nidx += M
        Dv += [Sp / M] * M
        for c1, c2 in zip(cells[:-1], cells[1:]):
            edges.append((c1, c2, G * M))
        kind = a["pos"][0]
        if kind == "between":
            i = a["pos"][1]
            edges.append((i, cells[0], 2 * G * M))
            edges.append((cells[-1], i + 1, 2 * G * M))
        elif kind == "top":
            edges.append((cells[-1], 0, 2 * G * M))
            if a["pos"][1] == "const":
                diag_extra[cells[0]] = diag_extra.get(cells[0], 0.0) + 2 * G * M
        else:
            edges.append((N - 1, cells[0], 2 * G * M))
            if a["pos"][1] == "const":
                diag_extra[cells[-1]] = diag_extra.get(cells[-1], 0.0) + 2 * G * M
    n = nidx
    Kh = np.zeros((n, n))
    for a, b, g in edges:
        Kh[a, a] += g
        Kh[b, b] += g
        Kh[a, b] -= g
        Kh[b, a] -= g
    for c, g in diag_extra.items():
        Kh[c, c] += g
    Dv = np.asarray(Dv)
    dh = 1.0 / np.sqrt(Dv)
    Ks = dh[:, None] * Kh * dh[None, :]
    sig = np.asarray(sigma, float)
    Mat = np.broadcast_to(Ks, (sig.size, n, n)).copy()
    idx = np.arange(N)
    Mat[:, idx, idx] += sig[:, None] * (sysd.T / sysd.S)[None, :]
    lam, v = np.linalg.eigh(Mat)
    closed_all = not diag_extra
    if closed_all:
        z = np.nonzero(sig == 0.0)[0]
        if z.size:
            nul = np.sqrt(Dv) / np.sqrt(Dv.sum())
            for q in z:
                k = int(np.argmax(np.abs(v[q].T @ nul)))
                lam[q, k] = 0.0
    return np.maximum(lam, 0.0), v


def wfun(lam, taus):
    """w(lambda) = [prod(1 + lambda tau_m)^-1 - exp(-lambda t)]/lambda; |lambda t| < 1e-5: lambda sum tau^2/2."""
    taus = np.asarray(taus, float)
    t = taus.sum()
    lam = np.asarray(lam, float)
    small = np.abs(lam * t) < 1e-5
    ls = np.where(small, 1.0, lam)
    lp = np.log1p(ls[..., None] * taus).sum(-1)
    w = (np.exp(-lp) - np.exp(-ls * t)) / ls
    return np.where(small, lam * np.sum(taus ** 2) / 2.0, w)


def free_time_error(sysd, rho, t, taus, n=N_TALBOT):
    """Free-space (s^tau - s)/U at distance rho for all observation aquifers: Bromwich integral of the M-cell
    image with the kernel prod(1 - z tau_m)^-1 minus its Talbot value."""
    j = sysd.j
    taus = np.asarray(taus, float)
    c = min(1.0 / t, 0.5 / taus.max())

    def Fhat(z):
        lamM, VM, ViM = eigs(sysd.A(z, "discrete"))
        cM = VM * ViM[:, :, j][:, None, :]
        return np.einsum("pik,pk->pi", cM, 2.0 * k0(rho * np.sqrt(lamM))) / z[:, None]
    e1 = np.linspace(0.0, c, 5)
    lmax = np.log(c) + 40.0
    e2 = np.exp(np.arange(np.log(c), lmax + 1e-12, 0.1))
    y, wy = gl_panels(np.concatenate([e1, e2[1:]]))
    z = c + 1j * y
    Kz = np.exp(-np.log(1.0 - z[:, None] * taus[None, :]).sum(-1))
    Fz = Fhat(z)
    s_tau = (wy[:, None] * (Kz[:, None] * Fz).real).sum(0) / np.pi

    def F(p):
        nt, nn = p.shape
        return Fhat(p.reshape(-1)).T.reshape(sysd.N, nt, nn)
    s_cont = C.invert(F, np.array([t]), n)[:, 0]
    return s_tau - s_cont


def time_error(sysd, funcs, t, taus, net=None):
    """(s^tau - s)/U at the observation point of every functional, all aquifers: (nf, N)."""
    out = []
    for k, f in enumerate(funcs):
        lam, v = net[k] if net is not None else network(sysd, f.nodes)
        w = wfun(lam, taus)
        Ni = sysd.N
        sq = np.sqrt(sysd.S)
        # E_i(sigma) = sum_k v_ik v_jk w_k/sqrt(S_i S_j)
        E = np.einsum("sik,sk,sk->si", v[:, :Ni, :], v[:, sysd.j, :], w) / (sq[None, :] * sq[sysd.j])
        val = -FOURPI * np.sqrt(sysd.T * sysd.T[sysd.j]) * (f.weights @ E)
        if not f.same:
            val = val + free_time_error(sysd, f.rho, t, taus)
        out.append(val)
    return np.array(out)


# ------------------------------------------------------------------ bounds (U_ij units)
def bound8(sysd, c, eps, t, h0, i):
    j = sysd.j
    tt = np.sqrt(sysd.T[i] * sysd.T[j])
    ss = np.sqrt(sysd.S[i] * sysd.S[j])
    return C8 * c * eps / t + CV * h0 * FOURPI * tt * eps / ss


def bound9(sysd, c, eps, t, h0, i):
    j = sysd.j
    tt = np.sqrt(sysd.T[i] * sysd.T[j])
    ss = np.sqrt(sysd.S[i] * sysd.S[j])
    return C9 * c * (eps / t) ** 2 + C9P * h0 * FOURPI * tt * eps ** 2 / (t * ss)


def bound10(sysd, c, t, ne, h0, i, kap=None):
    j = sysd.j
    tt = np.sqrt(sysd.T[i] * sysd.T[j])
    ss = np.sqrt(sysd.S[i] * sysd.S[j])
    kv = kappa(ne)[0] if kap is None else kap
    return c * kv / (2 * ne) + h0 * FOURPI * tt * t / (2 * ne * ss) * ((ne - 1) / ne) ** (ne - 1)
