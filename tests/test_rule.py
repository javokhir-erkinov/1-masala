"""Tests of tools/rule.py (the extrapolation stage, L35): step counts of the step rule, items 1, 2 and 5 of c1,
and the third function on U(t) = ln t solved by hand."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import rule  # noqa: E402

MARKS = [10, 20, 30, 60, 100, 200, 365]       # experiments/example/c2_example.py MARKS
C = 0.0613


@pytest.mark.parametrize("tol,n0,f,count", [(None, 400, 1.005, 1265), (0.005, None, None, 325),
                                            (0.01, None, None, 169), (0.02, None, None, 91),
                                            (0.05, None, None, 43)])
def test_step_counts(tol, n0, f, count):
    r = rule.step_rule(10.0, 365.0, tol if tol else 0.01, MARKS, n0=n0, f=f)
    assert r["n_steps"] == count
    assert abs(float(np.sum(r["taus"])) - 365.0) < 1e-9


@pytest.mark.parametrize("tol,n0,f", [(0.005, 101, 1.02), (0.01, 51, 1.04), (0.02, 26, 1.08), (0.05, 11, 1.2)])
def test_step_pairs(tol, n0, f):
    r = rule.step_rule(10.0, 365.0, tol, MARKS)
    assert (r["n0"], r["f"]) == (n0, f)
    assert r["n0"] == math.ceil(1 / (2 * tol) + 1 / 6)


@pytest.mark.parametrize("tc,tmin,M", [(100, 1, 25), (100, 30, 5), (910.6, 1, 75), (910.6, 30, 14),
                                       (422.5, 1, 51), (422.5, 25, 11), (422.5 * 365, 30, 178)])
def test_item1_equal(tc, tmin, M):
    # b' = 1 m, K' = 1 m/d, S'_s = t_c 1/m -> t_c = b'^2 S'_s/K'
    a = rule.aquitard_rule(1.0, tc, 1.0, tmin, 0.01, C, "equal")
    assert a["sublayers"] == M
    assert abs(a["t_c_d"] - tc) < 1e-9 * tc
    assert abs(sum(a["thicknesses_m"]) - 1.0) < 1e-12


TABLE3 = {0.005: [46, 32, 22, 12], 0.01: [32, 24, 16, 10], 0.02: [24, 18, 12, 6], 0.05: [16, 12, 8, 6]}


@pytest.mark.parametrize("tol", sorted(TABLE3))
def test_item2_refined_table3(tol):
    for th, M in zip([1e-4, 1e-3, 1e-2, 1e-1], TABLE3[tol]):
        a = rule.aquitard_rule(1.0, 1.0 / th, 1.0, 1.0, tol, C, "refined")
        assert a["sublayers"] == M, (tol, th)
        assert abs(sum(a["thicknesses_m"]) - 1.0) < 1e-12


def test_item2_examples_and_item3_bound():
    assert rule.aquitard_rule(1.0, 910.6, 1.0, 1.0, 0.01, C, "refined")["sublayers"] == 24
    assert rule.aquitard_rule(1.0, 422.5 * 365, 1.0, 30.0, 0.01, C, "refined")["sublayers"] == 30
    a = rule.aquitard_rule(1.0, 1.0, 1.0, 1.0, 0.01, C, "refined")
    assert round(100 * a["proved_estimate"], 1) == 23.3
    assert not a["inside_proved_range"]


def test_refined_rejects_other_coefficients():
    with pytest.raises(ValueError):
        rule.aquitard_rule(1.0, 1.0, 1.0, 1.0, 0.01, C, "refined", delta1_coefficient=2.0)


def test_extrapolate_ln_t():
    # Backward Euler for ds/dt = 1/t has a first-order error; the exact error of s at t with steps of mean
    # length is ~ c/n_e. Take U(t) = ln t as the "true" value and two "runs" with errors c/n_e' and c/n_e''.
    t = np.array([10.0, 30.0, 365.0])
    U = np.log(t)
    c = 0.7
    ne1, ne2 = np.array([40.0, 55.0, 80.0]), np.array([90.0, 120.0, 170.0])
    s1, s2 = U - c / ne1, U - c / ne2
    s_star, e = rule.extrapolate_two_runs(s1, s2, ne1, ne2)
    # by hand: r = ne2/ne1, e = (s1 - s2)/(r - 1) = (-c/ne1 + c/ne2)/(ne2/ne1 - 1) = -c/ne2
    assert np.max(np.abs(e - (-c / ne2))) < 1e-13
    assert np.max(np.abs(s_star - U)) < 1e-13
