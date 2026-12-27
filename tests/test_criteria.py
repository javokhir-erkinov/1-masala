"""Tests of the criteria stage (experiments/criteria).

(a) A4 item 1: the constants C8, C9, C9' of the bounds B8, B9 and the factor K(N) of B10 at the six N of the
    config, the smallest N with K(N)/(2N) <= tol, and K(101)/202.
(b) A4 item 4: the example of a disc of radius 2000 m (t_min at a boundary effect of 0.5 % U and the space error
    for M = 1, 2, 4); the mode sum agrees with the closed-form disc solution.
(c) A3 row 1 (two identical aquifers, closed outer faces, M = 1): the error is above tol just before t_h and at
    most tol just after it, for tol = 5 % and 1 % (t_h of results/criteria/a3_published.json, t/t_c), and t_h in
    days agrees with configs/criteria.json expected.A3.
Reference numbers: the values of the criteria stage, section 5 (as written there) and configs/criteria.json expected.A4 /
expected.A3, given there with 2-6 significant digits; the tolerance is 0.6 unit of the last given digit.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "criteria"))
import criteria_common as K  # noqa: E402
import bounded as BD  # noqa: E402
import a4_bounded as A4  # noqa: E402
import a3_published as A3  # noqa: E402

E1 = K.CFG["expected"]["A4"]["1"]
E4 = K.CFG["expected"]["A4"]["4"]
E3 = K.CFG["expected"]["A3"]


def close(v, e):
    """|v - e| <= 0.6 unit of the last digit of e as written (repr of the JSON float)."""
    s = repr(float(e))
    dec = len(s.split(".")[1]) if "." in s and "e" not in s else 0
    return abs(v - float(e)) <= 0.6 * 10.0 ** -dec


def test_a4_item1_constants():
    assert abs(BD.C8 - 0.6723599) <= 1e-7
    assert abs(BD.C9 - 0.8048426) <= 1e-7
    assert abs(BD.C9P - 0.0581538) <= 1e-7
    assert close(BD.C8, E1["C8"]) and close(BD.C9, E1["C9"]) and close(BD.C9P, E1["C9p"])


def test_a4_item1_kappa():
    want = {11: 1.97655, 26: 1.65768, 51: 1.56216, 77: 1.53061, 101: 1.51625, 151: 1.50121}
    for N, v in want.items():
        kp, _ = BD.kappa(N, precise=True)
        kd, _ = BD.kappa(N)
        assert abs(kp - v) <= 0.6e-5, (N, kp, v)
        assert abs(kd - kp) <= 1e-8 * kp, (N, kd, kp)
        assert close(kp, E1["K"][str(N)]), (N, kp, E1["K"][str(N)])


def test_a4_item1_steps():
    r = A4.item1()
    assert r["N_for_tol"] == {"0.005": 151, "0.01": 77, "0.02": 40, "0.05": 18}
    for tol, N in r["N_for_tol"].items():
        assert BD.kappa(N)[0] / (2 * N) <= float(tol) < BD.kappa(N - 1)[0] / (2 * (N - 1))
    assert abs(r["K101_over_202_pct"] - 0.7506) <= 0.6e-4


@pytest.fixture(scope="module")
def item4():
    return A4.item4()


def test_a4_item4_t_min(item4):
    assert abs(item4["t_min_d"] - 92.112) <= 0.6e-3, item4["t_min_d"]
    assert close(item4["t_min_d"], E4["t_min_d"])
    assert abs(abs(item4["boundary_effect_at_t_min"]) - 0.005) <= 1e-9


def test_a4_item4_errors(item4):
    for M, v, e, c1, c2 in zip(("1", "2", "4"), (0.72398, 0.18149, 0.04541), E4["error_pct"], E4["C0613_pct"],
                               E4["C075_pct"]):
        r = item4["M"][M]
        assert close(r["error_pct"], v), (M, r["error_pct"], v)
        # section-5 values of another code (its t_min is given as 92.1 d, this code gives 92.112 d): 0.6 unit of the
        # last given digit, at least 2e-4 relative
        for got, want in ((r["error_pct"], e), (r["C0.0613_eps_over_tmin_pct"], c1), (r["C0.075_eps_over_tmin_pct"], c2)):
            assert close(got, want) or abs(got / want - 1) <= 2e-4, (M, got, want)
        assert r["closed_form_rel_diff"] <= 1e-6, (M, r["closed_form_rel_diff"])
        assert r["talbot24_rel_diff"] <= 1e-6 and r["modes_x4_rel_diff"] <= 1e-6
        assert r["L13c_error_above_0.0613_eps_over_tmin"]
    # the error is of order eps/t: M doubled -> error / 4
    assert abs(item4["M"]["1"]["error_pct"] / item4["M"]["2"]["error_pct"] - 4) <= 0.02


# t_h of row 1, M = 1 (t/t_c) from results/criteria/a3_published.json (results.rows.1.M.1.tol.*.t_h.value)
ROW1_TH = {0.05: 0.5331838813966382, 0.01: 2.7272161888802464}


@pytest.mark.parametrize("tol", [0.05, 0.01])
def test_a3_row1_t_h(tol):
    row = next(r for r in A3.all_rows() if r["id"] == "1")
    th = ROW1_TH[tol]
    e_before = A3.max_err(row, 1, [th * (1 - 1e-6)], A3.N_MAIN)[0][0]
    e_after = A3.max_err(row, 1, [th * (1 + 1e-6)], A3.N_MAIN)[0][0]
    assert np.isfinite(e_before) and np.isfinite(e_after)
    assert e_before > tol >= e_after, (e_before, e_after)
    assert close(th * float(row["tc"]), E3["1_M1"][f"{tol:g}"][2]), (th * row["tc"], E3["1_M1"][f"{tol:g}"][2])
