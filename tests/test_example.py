"""Tests of the example stage (configs/example.json tests): GradedSolver against Solver with equal fractions, the
budget of every step, and the parameters of seed 4 in the first well cell."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
# experiments/refresh/common.py (test_refresh.py) has the same module name: import this one and give the name back
_prev = sys.modules.pop("common", None)
sys.path.insert(0, str(ROOT / "experiments" / "example"))
import common as X  # noqa: E402
import multiaquifer as m1  # noqa: E402
from graded_solver import GradedSolver  # noqa: E402
sys.modules.pop("common", None)
sys.path.remove(str(ROOT / "experiments" / "example"))
if _prev is not None:
    sys.modules["common"] = _prev


@pytest.fixture(scope="module")
def ex4():
    return X.Example(4)


def test_well_cell_values_seed4(ex4):
    want = X.CFG["tests"]["well_cell_values"]
    got = ex4.well_cell_values(0)
    for g, w in zip(got, want):
        assert abs(g - w) <= 1e-3 * abs(w), (got, want)


def test_grid_size(ex4):
    assert [ex4.nx, ex4.ny] == X.EX["grid"]["expected_cells"]


@pytest.mark.parametrize("linear", [True, False])
def test_graded_equals_solver_equal_fractions(ex4, linear):
    j, i = ex4.wells_ji[0]
    wells = [(1, j, i, 2500.0)]
    taus = [0.5, 1.0, 2.0]
    ya = m1.Solver(ex4.model([10, 10], linear=linear, wells=wells))
    yb = GradedSolver(ex4.model([10, 10], linear=linear, wells=wells), [np.full(10, 0.1), np.full(10, 0.1)])
    ra = X.RF.march(ya, ex4.H0(), taus)
    rb = X.RF.march(yb, ex4.H0(), taus)
    d = max(float(np.max(np.abs(a - b))) for a, b in zip(ra["H"], rb["H"]))
    assert d <= 1e-12, d
    assert rb["balance_max"] <= 1e-9, rb["balance_max"]


def test_budget_graded_every_step(ex4):
    j, i = ex4.wells_ji[1]
    fr = [X.graded_fracs(ex4.bq[k], ex4.Kv[k], ex4.Ss[k], 0.01, 10.0) for k in range(2)]
    y = GradedSolver(ex4.model([1, 1], linear=False, wells=[(1, j, i, 2500.0)]), fr)
    r = X.RF.march(y, ex4.H0(), [0.2, 0.4, 0.8, 1.6])
    rel = [abs(y.balance_error(b)[1]) for b in r["bals"]]
    assert max(rel) <= 1e-9, rel
    # aquitard water is positive (pumping draws water from the aquitards)
    assert all(sum(b["aquitard_water_m3"]) > 0 for b in r["bals"])
