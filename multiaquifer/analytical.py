"""Reference solutions for verification.

* Theis (1935) and Hantush–Jacob (1955) solutions.
* Multi-layer radial system: N homogeneous aquifers separated by aquitards with elastic
  storage, constant-rate wells. The aquitard equation is solved exactly in the Laplace
  domain (Hemker 1985, Hemker–Maas 1987 approach), the aquifer system is reduced to Bessel
  functions through eigenvalues, and the time domain is recovered with the Stehfest method.
"""
from math import factorial
import numpy as np
from scipy.special import exp1, k0
from scipy.integrate import quad


def theis(r, t, T, S, Q):
    u = r * r * S / (4 * T * np.asarray(t, float))
    return Q / (4 * np.pi * T) * exp1(u)


def hantush_W(u, beta):
    f = lambda y: np.exp(-y - beta * beta / (4 * y)) / y
    v, _ = quad(f, u, np.inf, limit=200)
    return v


def hantush_jacob(r, t, T, S, Q, c):
    """Head in the overlying layer is constant, aquitard without storage; c = b'/K' [d]."""
    B = np.sqrt(T * c)
    return np.array([Q / (4 * np.pi * T) * hantush_W(r * r * S / (4 * T * tt), r / B)
                     for tt in np.atleast_1d(t)])


def _stehfest(Ns):
    V = np.zeros(Ns)
    h = Ns // 2
    for i in range(1, Ns + 1):
        s = 0.0
        for k in range((i + 1) // 2, min(i, h) + 1):
            s += (k ** h * factorial(2 * k) /
                  (factorial(h - k) * factorial(k) * factorial(k - 1) * factorial(i - k) * factorial(2 * k - i)))
        V[i - 1] = (-1) ** (i + h) * s
    return V


def _outer_term(p, Kv, bq, Ss):
    """Diagonal term of an outer aquitard whose outer side has a constant head."""
    c = Kv / bq
    if Ss == 0.0:
        return c
    lam = bq * np.sqrt(p * Ss / Kv)
    return c * lam / np.tanh(lam)


def _B(p, Kv, bq, Ss, N, upper_aquitard=None, lower_aquitard=None):
    B = np.zeros((N, N))
    if upper_aquitard is not None:
        B[0, 0] += _outer_term(p, *upper_aquitard)
    if lower_aquitard is not None:
        B[-1, -1] += _outer_term(p, *lower_aquitard)
    for k in range(N - 1):
        c = Kv[k] / bq[k]
        if Ss[k] == 0.0:
            a = d = c
        else:
            lam = bq[k] * np.sqrt(p * Ss[k] / Kv[k])
            a = c * lam / np.tanh(lam)
            d = c * lam / np.sinh(lam) if lam < 700 else 0.0
        B[k, k] += a
        B[k + 1, k + 1] += a
        B[k, k + 1] -= d
        B[k + 1, k] -= d
    return B


def multi_aquifer_laplace(r, p, T, S, Kv, bq, Ss, Q, upper_aquitard=None, lower_aquitard=None):
    """Drawdown s(r, p) in the Laplace domain, for every aquifer.
    upper_aquitard, lower_aquitard: (K', b', S'_s) - aquitard above and below the system, constant head outside it."""
    T, S, Q = map(lambda v: np.asarray(v, float), (T, S, Q))
    N = len(T)
    Dm = 1.0 / np.sqrt(T)
    As = Dm[:, None] * (np.diag(S * p) + _B(p, Kv, bq, Ss, N, upper_aquitard, lower_aquitard)) * Dm[None, :]
    lam, U = np.linalg.eigh(As)
    Kr = k0(r * np.sqrt(lam))
    return Dm * (U @ (Kr * (U.T @ (Dm * Q)))) / (2 * np.pi * p)


def multi_aquifer(r, t, T, S, Kv, bq, Ss, Q, Ns=12, upper_aquitard=None, lower_aquitard=None):
    """Drawdown in the time domain: array of shape (len(t), N)."""
    V = _stehfest(Ns)
    t = np.atleast_1d(np.asarray(t, float))
    out = np.zeros((len(t), len(T)))
    for n, tt in enumerate(t):
        a = np.log(2.0) / tt
        for i in range(Ns):
            out[n] += V[i] * multi_aquifer_laplace(r, (i + 1) * a, T, S, Kv, bq, Ss, Q, upper_aquitard, lower_aquitard)
        out[n] *= a
    return out
