"""Tests of the step bound (25), of the worked example and of their helper functions (configs/bounds30.json A, C).

(a) Lambda_{k,n}: closed form (q - 1)^(q - 1)/(q^q tau) for q equal steps, the simple bound 1/(t_n - t_k), the
    vectorised table equal to the single bisection; q = 1 gives 1/tau_n.
(b) Bound (25) for random sums of exponentials (any non-negative weights and rates) and random steps:
    0 <= s(t_n) - s^n <= right-hand side for every k.
(c) One cell, n equal steps, k = 1, lambda tau = 1/(n - 2): the ratio of the error to the bound grows towards 1
    and stays below 1 (Appendix E.6).
(d) The two-cell case of the broken bound (b): every combination is written and counted (no count is expected).
(e) The implicit Euler value E[s(X)] computed by the Bromwich integral equals the recurrence of implicit Euler for one
    exponential; the Theis kernel gives psi(n) - ln n.
(f) The counts of the worked example: 25 and 60 equal sublayers, 16 refined, 219 and 202 steps.
The values are computed in a separate process (python <this file> --compute): the modules of A-C change other
modules in memory and put folders with modules of the same name (common.py) on the path, which must not reach the
other test files.
Run: python -m pytest -q tests/test_bounds30.py
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

CODE_DIR = Path(__file__).resolve().parents[1] / "experiments" / "bounds30"
SEED = 20261230


def compute():
    sys.path.insert(0, str(CODE_DIR))
    import numpy as np
    import common30 as K
    import a_step_bound as A
    import c_worked_example as CW
    out = {}
    lt = A.lambda_tests()
    out["lambda"] = {k: lt[k] for k in ("equal_steps_max_rel_difference", "simple_bound_checked",
                                        "simple_bound_violations", "table_vs_single_max_rel")}
    taus = [0.5, 0.3, 0.2]
    out["q_one"] = [K.lambda_factor(taus, 2, 3)[0], float(K.lambda_table(taus, 3)[-1])]
    out["single_cell_ratios"] = [r["ratio"] for r in lt["single_cell"]]
    rng = np.random.default_rng(SEED)
    mix = {"checked": 0, "lower_violations": 0, "upper_violations": 0}
    for _ in range(40):
        m = int(rng.integers(1, 6))
        lam = 10.0 ** rng.uniform(-3, 2, m)
        mu = rng.uniform(0.0, 1.0, m)
        n = int(rng.integers(3, 120))
        tau = 10.0 ** rng.uniform(-2, 0, n)
        tau = np.sort(tau) if rng.random() < 0.5 else tau
        Rk = np.exp(-np.cumsum(np.log1p(np.multiply.outer(tau, lam)), axis=0))
        s_k = np.concatenate([[0.0], (mu * (1 - Rk) / lam).sum(1)])
        err = float((mu * (Rk[-1] - np.exp(-lam * float(tau.sum()))) / lam).sum())
        rr = K.rhs25(s_k, tau, n)
        mix["lower_violations"] += int(err < -1e-14 * max(1.0, s_k[-1]))
        mix["upper_violations"] += int(np.sum(err > rr["R"] * (1 + 1e-10) + 1e-15))
        mix["checked"] += n - 1
    out["mixtures"] = mix
    tc = A.two_cell()
    out["two_cell"] = {"n_cases": tc["n_cases"], "len_cases": len(tc["cases"]), "n_violated": tc["n_violated"],
                       "sum_violated": sum(c["violated"] for c in tc["cases"]),
                       "finite": all(math.isfinite(c["error"]) and math.isfinite(c["own_bound_best"])
                                     for c in tc["cases"])}
    nodes = CW.gl_nodes()
    ev = []
    for n in (5, 51, 219):
        tau = np.linspace(0.5, 1.5, n) / n
        v = CW.euler_value(tau, n, lambda p: 1.0 / (p * (p + 0.7)), nodes)[0]
        s = 0.0
        for t in tau:
            s = (s + t) / (1.0 + 0.7 * t)                             # (s^k - s^{k-1})/tau + lam s^k = 1
        ev.append(abs(float(v) - s))
    out["euler_vs_recurrence"] = ev
    out["theis"] = CW.theis_check(nodes)["largest_abs_difference"]
    c = CW.counts()
    out["counts"] = {k: c[k] for k in ("M_equal_computed_C", "M_equal_proved_C", "M_refined", "steps_219", "steps_202")}
    out["refined_sum_over_b"] = sum(c["refined_thicknesses_m"]) / CW.BP
    out["steps_sum_over_t_end"] = [float(sum(CW.steps_219())) / CW.TEND, float(sum(CW.steps_202())) / CW.TEND]
    return out


@pytest.fixture(scope="module")
def R():
    r = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--compute"], capture_output=True, text=True,
                       encoding="utf-8", timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    return json.loads(r.stdout.strip().splitlines()[-1])


def test_lambda_closed_form_and_simple_bound(R):
    L = R["lambda"]
    assert L["equal_steps_max_rel_difference"] < 1e-10
    assert L["simple_bound_checked"] > 0 and L["simple_bound_violations"] == 0
    assert L["table_vs_single_max_rel"] < 1e-10


def test_lambda_q_one(R):
    assert R["q_one"] == pytest.approx([5.0, 5.0], rel=1e-15)


def test_bound25_random_sums_of_exponentials(R):
    m = R["mixtures"]
    assert m["checked"] > 100 and m["lower_violations"] == 0 and m["upper_violations"] == 0


def test_single_cell_ratio_tends_to_one(R):
    ratios = R["single_cell_ratios"]
    assert all(0 < x < 1 for x in ratios)
    assert all(b > a for a, b in zip(ratios, ratios[1:]))
    assert ratios[-1] > 0.9


def test_two_cell_every_combination_written(R):
    """A demonstration, not a test: its count of violations is a result (a_step_bound.py); bookkeeping only."""
    t = R["two_cell"]
    assert t["n_cases"] == 36 == t["len_cases"]
    assert t["n_violated"] == t["sum_violated"] and t["finite"]


def test_euler_value_equals_recurrence(R):
    assert max(R["euler_vs_recurrence"]) < 1e-8


def test_theis_kernel_psi_minus_ln(R):
    assert R["theis"] < 1e-6


def test_counts_of_the_worked_example(R):
    c = R["counts"]
    assert (c["M_equal_computed_C"], c["M_equal_proved_C"], c["M_refined"]) == (25, 60, 16)
    assert (c["steps_219"], c["steps_202"]) == (219, 202)
    assert R["refined_sum_over_b"] == pytest.approx(1.0, rel=1e-12)
    assert R["steps_sum_over_t_end"] == pytest.approx([1.0, 1.0], rel=1e-12)


if __name__ == "__main__" and "--compute" in sys.argv:
    print(json.dumps(compute()))
