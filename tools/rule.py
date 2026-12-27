"""Rules of the paper as three open functions (the extrapolation stage, configs/final.json C.rule_py).

The functions read no file and print nothing; every constant is an argument. Units: m, d.
They call graded_fracs, local_M and steps of experiments/example/common.py (the example stage).

aquitard_rule(K_aquitard, Ss_aquitard, b_aquitard, t_min, tol, C, form)
    K_aquitard   vertical hydraulic conductivity of the aquitard K', m/d
    Ss_aquitard  specific storage S'_s, 1/m
    b_aquitard   thickness b', m
    t_min        earliest time of interest, d
    tol          tolerance as a share of U_ij (0.01 = 1 %)
    C            constant of rule (29) (0.0613 computed, 0.352 proved)
    form         'equal' (rule (29), M = ceil(b' sqrt(C S'_s/(K' tol t_min)))) or 'refined' (rule (35):
                 delta1 = a sqrt(tol) sqrt(K' t_min/S'_s), rho = exp(c sqrt(tol)), from both faces)
    returns dict: t_c (d), number of sublayers, thicknesses (m), C eps/t_min (eps = largest delta^2 S'_s/K'),
                 inside_proved_range (the proved estimate does not exceed tol: equal 0.352 eps/t_min; refined
                 1.36 eps1/t + 1.05 omega^2 + 4.7 (eps1^2/t^2 + omega^4), eps1 = delta1^2 S'_s/K', omega = rho - 1)

step_rule(t_min, t_end, tol, marks, n0=None, f=None)
    n0 = ceil(n_min), n_min = 1/(2 tol) + 1/6; f = 1 + (2/(n_min - 1) rounded down to one significant digit)
    [0.5 %: (101; 1.02), 1 %: (51; 1.04), 2 %: (26; 1.08), 5 %: (11; 1.2)]; n0 and f can be given instead.
    returns dict: equal steps n0, growth f, all steps tau (d), their count, n_e at the marks

extrapolate_two_runs(s_coarse, s_fine, ne_coarse, ne_fine)
    s' (coarse) and s'' (fine) of the same column, n_e of both at the same time;
    r = ne_fine/ne_coarse, e = (s' - s'')/(r - 1) (estimate of the error of s''), s* = s'' - e.
    returns (s_star, e)
"""
import math
import sys
from pathlib import Path

import numpy as np

_EX = Path(__file__).resolve().parents[1] / "experiments" / "example"
# the example stage, common.py (graded_fracs, local_M, steps); experiments/refresh/common.py has the same module name,
# so a "common" of another folder is put aside and given back
_prev = sys.modules.get("common")
if _prev is not None and Path(getattr(_prev, "__file__", "") or ".").resolve() == _EX / "common.py":
    _X = _prev
else:
    sys.modules.pop("common", None)
    _added = str(_EX) not in sys.path
    if _added:
        sys.path.insert(0, str(_EX))
    import common as _X  # noqa: E402
    sys.modules.pop("common", None)
    if _added:
        sys.path.remove(str(_EX))
    if _prev is not None:
        sys.modules["common"] = _prev

PROVED_C_EQUAL = 0.352


def aquitard_rule(K_aquitard, Ss_aquitard, b_aquitard, t_min, tol, C, form, delta1_coefficient=2.48,
                  rho_coefficient=2.62, proved=(1.36, 1.05, 4.7)):
    K, Ss, b = float(K_aquitard), float(Ss_aquitard), float(b_aquitard)
    tc = b * b * Ss / K
    if form == "equal":
        M = int(_X.local_M(b, K, Ss, tol, t_min, C=C))
        d = np.full(M, b / M)
        eps = float(d.max() ** 2 * Ss / K)
        proved_est = PROVED_C_EQUAL * eps / t_min
    elif form == "refined":
        if (delta1_coefficient, rho_coefficient) != (_X.RC["delta1_coefficient"], _X.RC["rho_coefficient"]):
            raise ValueError("graded_fracs of the example stage uses the coefficients of configs/bounds.json")
        fr = _X.graded_fracs(b, K, Ss, tol, t_min)
        M = len(fr)
        d = fr * b
        eps = float(d.max() ** 2 * Ss / K)
        d1 = delta1_coefficient * math.sqrt(tol) * math.sqrt(K * t_min / Ss)
        e1 = d1 * d1 * Ss / K / t_min
        om = math.exp(rho_coefficient * math.sqrt(tol)) - 1.0
        a, bb, c = proved
        proved_est = a * e1 + bb * om ** 2 + c * (e1 ** 2 + om ** 4)
    else:
        raise ValueError(form)
    return {"t_c_d": tc, "sublayers": M, "thicknesses_m": d.tolist(), "C_eps_over_t_min": C * eps / t_min,
            "proved_estimate": proved_est, "inside_proved_range": bool(proved_est <= tol)}


def _floor_one_digit(x):
    p = 10.0 ** math.floor(math.log10(x))
    return math.floor(x / p + 1e-12) * p


def step_rule(t_min, t_end, tol, marks, n0=None, f=None):
    n_min = 1.0 / (2.0 * tol) + 1.0 / 6.0
    if n0 is None:
        n0 = int(math.ceil(n_min))
    if f is None:
        f = round(1.0 + _floor_one_digit(2.0 / (n_min - 1.0)), 12)
    taus = np.asarray(_X.steps(t_min, t_end, n0, f, list(marks)), float)
    t = np.cumsum(taus)
    ne = []
    for m in marks:
        k = int(np.argmin(np.abs(t - m)))
        ne.append(float(t[k] ** 2 / np.sum(taus[:k + 1] ** 2)))
    return {"n0": n0, "f": f, "n_min": n_min, "taus": taus, "n_steps": int(len(taus)), "n_e_at_marks": ne}


def extrapolate_two_runs(s_coarse, s_fine, ne_coarse, ne_fine):
    r = np.asarray(ne_fine, float) / np.asarray(ne_coarse, float)
    e = (np.asarray(s_coarse, float) - np.asarray(s_fine, float)) / (r - 1.0)
    return np.asarray(s_fine, float) - e, e
