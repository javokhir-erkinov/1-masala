"""Tests of the A+ pilot column module (experiments/aplus/columns.py).

Checked: conserved quantities of the discrete column (total elastic yield, steady conductance), the uniform
late-time coefficients alpha_M = 1/3 - 1/(12 M^2), gamma_M = -1/6 - 1/(12 M^2), the deliberate boundary error
(K'/delta instead of 2K'/delta) that must fail, Thomas against a dense solve, the fixed Talbot inversion against
Theis, configurations 1 and 2 against multiaquifer.analytical.multi_aquifer_laplace at real p, the 2x2 balance, and the
deliberate Y11/Y12 swap that must fail the comparison with the analytical solution.
"""
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
import scipy.special as sps

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "aplus"))
import columns as A  # noqa: E402
from multiaquifer import analytical  # noqa: E402

CFG = A.load_config()
BASE = CFG["p3_heads"]["dimensional_base"]
GRIDS = [g for g in A.grid_list(CFG) if g["name"] in ("U1", "U3", "U8", "U128", "G12_2.5", "G16_2.2", "G24_3")]


@pytest.mark.parametrize("g", GRIDS, ids=lambda g: g["name"])
def test_conserved(g):
    with mp.workdps(30):
        tot = mp.fsum(mp.mpf(x) for x in g["d"])
        y11, y12 = A.Y_discrete_mp(0, g["d"])
        assert abs(tot - 1) < 1e-12
        assert abs(y11 - 1) < 1e-12 and abs(y12 - 1) < 1e-12


@pytest.mark.parametrize("M", [1, 3, 8, 24])
def test_late_time_uniform(M):
    with mp.workdps(50):
        P = mp.mpf("1e-20")
        y11, y12 = A.Y_discrete_mp(P, A.grid_mp("uniform", M, 1.0, 50), dps=50)
        a, g = (y11 - 1) / P, (y12 - 1) / P
        assert abs(a / (mp.mpf(1) / 3 - mp.mpf(1) / (12 * M * M)) - 1) < 1e-12
        assert abs(g / (-mp.mpf(1) / 6 - mp.mpf(1) / (12 * M * M)) - 1) < 1e-12


def test_deliberate_boundary_error_fails():
    with mp.workdps(30):
        y11, _ = A.Y_discrete_mp(0, A.uniform(8), edge_factor=1)
    assert abs(y11 - 1) > 1e-3


def test_thomas_vs_dense():
    d = A.geometric(12, 2.5)
    P = np.array([0.3, 30.0 + 40j, 1e4])
    g0, gi, gM = A.conductances(d)
    gl, gr = np.r_[g0, gi], np.r_[gi, gM]
    y11, y12 = A.Y_discrete(P, d)
    for k, p in enumerate(P):
        Mx = np.diag(p * d + gl + gr) - np.diag(gi, 1) - np.diag(gi, -1)
        rhs = np.zeros(len(d), complex)
        rhs[0] = g0
        h = np.linalg.solve(Mx, rhs)
        assert abs(g0 * (1 - h[0]) - y11[k]) < 1e-12 * abs(y11[k])
        assert abs(gM * h[-1] - y12[k]) < 1e-12 * max(abs(y12[k]), 1e-300)


def test_grid_mp_matches_float_grid():
    for kind, M, rho in (("uniform", 12, 1.0), ("geometric", 16, 2.2)):
        dm = A.grid_mp(kind, M, rho)
        df = A.uniform(M) if kind == "uniform" else A.geometric(M, rho)
        assert max(abs(float(a) - b) for a, b in zip(dm, df)) < 1e-15


def test_talbot_multi_equals_single():
    st = A.Setup(BASE, 0.1, 1.0, 300.0, 1.0)
    t = st.tc * np.logspace(-2, 2, 5)
    multi = A.talbot_fixed_multi(lambda p: A.laplace_config2(st, p, A.Y_exact), t, ("s2", "V_far"))
    for key in ("s2", "V_far"):
        assert np.array_equal(multi[key], A.evaluate(st, 2, A.Y_exact, t, key))


def test_exact_small_and_large_P():
    P = np.array([1e-9, 1e-3, 1.0, 1e3, 1e8])
    y11, y12 = A.Y_exact(P)
    for k, p in enumerate(P):
        r11, r12 = A.Y_exact_mp(p)
        assert abs(y11[k] / complex(r11) - 1) < 1e-12
        assert abs(y12[k] - complex(r12)) < 1e-12 * max(1.0, abs(complex(r12)))


def test_talbot_theis():
    st = A.Setup(BASE, 0.1, 1.0, Kp=0.0)
    t = st.tc * np.logspace(-3, 3, 7)
    s = A.evaluate(st, 1, A.Y_exact, t, "s2")
    u = st.r ** 2 * st.S2 / (4 * st.T2 * t)
    assert np.max(np.abs(s / sps.exp1(u) - 1)) < 1e-7


def _analytical_c1(st, p):
    return np.array([analytical.multi_aquifer_laplace(st.r, x, [st.T2], [st.S2], [], [], [], [st.Q],
                                              upper_aquitard=(st.Kp, st.bp, st.Ssp))[0] for x in p])


def test_config1_vs_analytical():
    st = A.Setup(BASE, 0.3, 1.0)
    p = np.logspace(-6, 2, 9)
    mine = A.laplace_config1(st, p, A.Y_exact)["s2"].real
    assert np.max(np.abs(mine / _analytical_c1(st, p) - 1)) < 1e-10


def test_config2_vs_analytical_and_balance():
    st = A.Setup(BASE, 0.1, 1.0, 300.0, 1.0)
    p = np.logspace(-6, 2, 9)
    L = A.laplace_config2(st, p, A.Y_exact)
    ref = np.array([analytical.multi_aquifer_laplace(st.r, x, [st.T1, st.T2], [st.S1, st.S2], [st.Kp], [st.bp], [st.Ssp],
                                             [0.0, st.Q]) for x in p])
    assert np.max(np.abs(L["s2"].real / ref[:, 1] - 1)) < 1e-10
    assert np.max(np.abs(L["s1"].real / ref[:, 0] - 1)) < 1e-8
    assert np.max(np.abs(L["balance_pumped"])) < 1e-10 and np.max(np.abs(L["balance_far"])) < 1e-10


def test_config2_equal_aquifers_tiny_Y12():
    """S1 = S2, T1 = T2 gives a = d; at large p, Y12 ~ 1e-304 and b c underflows (p3 failure before the fix)."""
    st = A.Setup(BASE, 0.1, 1.0, 1.0, 1.0)
    p = np.array([1.0, 1e3, 1e5, 1e6])
    L = A.laplace_config2(st, p, A.Y_exact)
    ref = np.array([analytical.multi_aquifer_laplace(st.r, x, [st.T1, st.T2], [st.S1, st.S2], [st.Kp], [st.bp], [st.Ssp],
                                             [0.0, st.Q]) for x in p])
    assert np.all(np.isfinite(L["s2"]))
    assert np.max(np.abs(L["s2"].real / ref[:, 1] - 1)) < 1e-10
    pc = p * (1 + 1j)
    Lc = A.laplace_config2(st, pc, A.Y_exact)
    Ln = A.laplace_config2(st, pc, A.Y_exact, eig="numpy")
    assert np.max(np.abs(Lc["s2"] / Ln["s2"] - 1)) < 1e-10


def test_swapped_kernel_fails():
    st = A.Setup(BASE, 0.3, 1.0)
    p = np.logspace(-6, 2, 9)
    swapped = lambda P: A.Y_exact(P)[::-1]
    mine = A.laplace_config1(st, p, swapped)["s2"].real
    assert np.max(np.abs(mine / _analytical_c1(st, p) - 1)) > 1e-3
