"""Problem data.

Aquifers are numbered 0, 1, ..., N-1 from top to bottom; aquitard k lies between
aquifers k and k+1. All fields are arrays of shape (ny, nx) or scalars.
Units: m, day.
"""
from dataclasses import dataclass, field
from typing import Callable, Union
import numpy as np

Son = Union[float, Callable[[float], float]]


def qiymat(v, t):
    return v(t) if callable(v) else v


@dataclass
class Quduq:
    """Well: aquifer index, cell (j, i), rate Q > 0 means abstraction [m3/d]."""
    qatlam: int
    j: int
    i: int
    Q: Son


@dataclass
class Model:
    tor: object
    N: int = 3
    K: list = None            # hydraulic conductivity of the aquifers K_k(x,y) [m/d]
    b: list = None            # thickness of a confined aquifer b_k(x,y) [m]
    S: list = None            # storage coefficient S_k (specific yield mu for the upper aquifer) [-]
    bosimsiz: bool = True     # aquifer 0 is unconfined (T = K (h - z_tub))
    z_tub: object = 0.0       # bottom of the unconfined aquifer [m]
    z_yer: object = None      # land surface (for evaporation) [m]
    Kv: list = None           # vertical hydraulic conductivity of the aquitard K'_k(x,y) [m/d]
    bq: list = None           # aquitard thickness b'_k(x,y) [m]
    Ss: list = None           # specific storage of the aquitard S'_s [1/m]
    M: list = None            # number of aquitard sublayers (0 = no storage, quasi-steady)
    W: Son = 0.0              # recharge [m/d]: scalar, array or function of t
    E0: float = 0.0           # evaporation rate at the land surface [m/d]
    Delta: float = 3.0        # extinction depth of evaporation [m] (Averyanov)
    nE: float = 1.0           # Averyanov exponent
    aktiv: list = None        # domain mask: cells with True are active
    hD: list = None           # prescribed head (Dirichlet condition); np.nan means free
    quduqlar: list = field(default_factory=list)
    b_min: float = 1e-3       # minimum saturated thickness of the unconfined aquifer [m]

    def __post_init__(s):
        g = s.tor
        shp = (g.ny, g.nx)
        full = lambda v: np.broadcast_to(np.asarray(v, float), shp).copy()
        N, Nq = s.N, s.N - 1
        s.K = [full(v) for v in (s.K or [1.0] * N)]
        s.b = [full(v) for v in (s.b or [1.0] * N)]
        s.S = [full(v) for v in (s.S or [1e-4] * N)]
        s.Kv = [full(v) for v in (s.Kv or [1e-3] * Nq)]
        s.bq = [full(v) for v in (s.bq or [1.0] * Nq)]
        s.Ss = [full(v) for v in (s.Ss or [1e-5] * Nq)]
        s.M = list(s.M if s.M is not None else [10] * Nq)
        s.z_tub = full(s.z_tub)
        s.z_yer = full(s.z_yer if s.z_yer is not None else 1e30)
        s.aktiv = [np.broadcast_to(np.asarray(v, bool), shp).copy()
                   for v in (s.aktiv or [True] * N)]
        s.hD = [full(v) for v in (s.hD or [np.nan] * N)]

    # evaporation E(h) and its derivative (S.F. Averyanov law)
    def buglanish(s, h):
        if s.E0 == 0.0:
            z = np.zeros_like(h)
            return z, z
        d = s.z_yer - h
        x = np.clip(1.0 - d / s.Delta, 0.0, 1.0)
        E = s.E0 * x ** s.nE
        dE = np.where((d > 0) & (d < s.Delta), s.E0 * s.nE * x ** (s.nE - 1) / s.Delta, 0.0)
        return E, dE

    def infiltratsiya(s, t):
        return np.broadcast_to(np.asarray(qiymat(s.W, t), float), (s.tor.ny, s.tor.nx))
