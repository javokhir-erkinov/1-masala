"""Constants of the text that follow from a formula, not from a computation of the model (the final-check stage, section 3.2,
kind proved): every value is recomputed here with mpmath at 50 digits (the majorant grid of A.10 and the disc
kernel of (A.70) at 20-25 digits). A printed upper bound is compared with the rule ceil (rounded up), a lower bound
with floor. Groups: C3, D5, Appendix A (A.C*, A5, A46, A67, A10, A69, A70), Theorem 3 (T3), Eq. (29), Section 4.1
(A41), Section D.9 (D10). Two items (E2.*) only read a stored result whose value is a label ('B10'), so that the
checker, which takes numbers only, can compare it. The three majorant constants of A.10 are returned only after
the majorant itself is checked (A10.majorant_margin > 0).

Output: results/check_final/derived_constants.json  results.<name> = {"value", "formula", "where"}
Usage: python experiments/check/derived_constants.py
"""
import json
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
mp.mp.dps = 50

ITEMS = {}


def item(name, formula, where):
    def deco(fn):
        ITEMS[name] = (fn, formula, where)
        return fn
    return deco


@item("C3.leading_ratio_limit", "e/L -> 1 as eps -> 0 (L is the leading term of e)", "C.3, error law")
def _c3_limit():
    return mp.mpf(1)


@item("C3.doubling_factor", "eps = t_c/n^2, remainder O(eps^2) relative to L = O(eps): deviation ratio (2n/n)^2",
      "C.3, error law")
def _c3_doubling():
    return (mp.mpf(2 * 64) / 64) ** 2


@item("D5.indicator_inside", "1_E(x) = 1 for x in E", "D.5, Table D.4")
def _d5_in():
    return mp.mpf(1)


@item("D5.indicator_outside", "1_E(x) = 0 for x outside E", "D.5, Table D.4")
def _d5_out():
    return mp.mpf(0)


PHI0 = mp.mpf("0.65") * mp.pi   # Lemma A.2


@item("A.C1", "C_1 = 1/(12 cos(phi0/2) |cos phi0|), phi0 = 0.65 pi", "Appendix A, (A.23); Eq. (13)")
def _a_c1():
    return 1 / (12 * mp.cos(PHI0 / 2) * abs(mp.cos(PHI0)))


@item("A.C5", "1/(12 cos^2(phi0/2) |cos phi0|), phi0 = 0.65 pi", "Appendix A, (A.52); Eq. (22)")
def _a_c5():
    return 1 / (12 * mp.cos(PHI0 / 2) ** 2 * abs(mp.cos(PHI0)))


def _xi(phi):
    """Xi(phi) of (A.30)."""
    return (mp.pi / (2 * mp.cos(phi / 2)) * mp.sqrt(1 - phi ** 2 / mp.pi ** 2)
            * ((mp.pi + phi) / (mp.pi - phi)) ** (phi / (2 * mp.pi)))


@item("A.C2", "C_2 = [0.0375 pi/(2 cos(phi0/2)) + Xi(phi0)/(36 cos(phi0/2))]/(pi cos^2 phi0), 0.0375 of (A.15), "
      "Xi of (A.30)", "Appendix A, (A.32)-(A.33); Eq. (15)")
def _a_c2():
    c = mp.cos(PHI0 / 2)
    return (mp.mpf("0.0375") * mp.pi / (2 * c) + _xi(PHI0) / (36 * c)) / (mp.pi * mp.cos(PHI0) ** 2)


@item("A.CV", "C_V = (1/(24 pi)) [E1(x1 |cos phi1|)/cos^2(phi1/2) + int_0^phi1 exp(x1 cos phi)/cos^2(phi/2) dphi], "
      "phi1 = 1.92, x1 = 0.95: (A.49) inserted in (A.50)", "Appendix A, (A.47)-(A.50); Table C.1")
def _a_cv():
    p1, x1 = mp.mpf("1.92"), mp.mpf("0.95")
    ray = mp.e1(x1 * abs(mp.cos(p1))) / mp.cos(p1 / 2) ** 2
    arc = mp.quad(lambda f: mp.exp(x1 * mp.cos(f)) / mp.cos(f / 2) ** 2, [0, p1])
    return (ray + arc) / (24 * mp.pi)


@item("A5.leading_limit", "1/(6e)", "Proposition 1, (A.35)")
def _a5_lead():
    return 1 / (6 * mp.e)


@item("A5.remainder_limit", "max over x > 0 of exp(-x) (x^3/72 - x^2/120), at x = (9 + sqrt 51)/5",
      "Proposition 1, (A.38)")
def _a5_rem():
    x = (9 + mp.sqrt(51)) / 5
    return mp.exp(-x) * (x ** 3 / 72 - x ** 2 / 120)


@item("T3.ctau_coefficient", "the bound (17) is c_tau U_ij itself: coefficient 1", "Theorem 3, Eq. (17); Table C.1")
def _t3_coef():
    return mp.mpf(1)


@item("T29.coefficient", "the bound (29) is its right-hand side itself: coefficient 1", "Eq. (29); Table C.1")
def _t29_coef():
    return mp.mpf(1)


@item("A46.kappa_limit", "kappa = t^2 |d2s/dt2| / U <= U t^2 int lambda exp(-lambda t) dlambda / U = 1 (homogeneous "
      "plane)", "(A.46), (35); Appendix D.3")
def _a46_kappa():
    return mp.mpf(1)


def _ctau_equal(n):
    return lambda: mp.log(n) - mp.digamma(n)


for _n in (1, 2, 3, 5, 10):
    item(f"T3.ctau_equal_n{_n}", f"c_tau of {_n} equal steps = ln n - psi(n), n = {_n}",
         "Theorem 3, Eq. (18); Section 4.3")(_ctau_equal(_n))


@item("A41.example_tc", "t_c = b'^2 S'_s/K' with b' = 10 m, K' = 1e-4 m/d, S'_s = 1e-4 1/m (example of Section 4.1)",
      "Section 4.1, Eq. (11)")
def _a41_tc():
    return mp.mpf(10) ** 2 * mp.mpf("1e-4") / mp.mpf("1e-4")


def _invariance_km(model):
    """Smallest outward shift of domain B after which the 1 cm times and the declines after one year at the five
    points change by less than 2 % in every larger domain (stored as the label 'B<km>'); largest over the ten keys."""
    with open(ROOT / "results" / "refresh" / "e2_domains.json", encoding="utf-8") as f:
        inv = json.load(f)["results"]["invariance_B"]
    keys = [k for k in inv if k.split("|")[0] in ("t_10mm", "s365_cm") and k.endswith("|" + model)]
    assert len(keys) == 10, keys
    return mp.mpf(max(int(inv[k]["domain"][1:]) for k in keys))


@item("E2.invariance_with_km", "max over t_10mm|<point>|with and s365_cm|<point>|with of the km in "
      "results/refresh/e2_domains.json results.invariance_B.<key>.domain ('B<km>')", "Section 8, threshold and domain")
def _e2_with():
    return _invariance_km("with")


@item("E2.invariance_without_km", "same, keys ending in |without", "Section 8, threshold and domain")
def _e2_without():
    return _invariance_km("without")


def _sum_ratio(n_aquitards):
    """Sum S'/S_j (r/B)^2 / beta_H^2 for n equal aquitards, beta_H of (D.9), B^-2 = sum K'/(b' T_j)."""
    r, Kp, bp, Sp, T, S = mp.mpf(37), mp.mpf("2e-4"), mp.mpf(7), mp.mpf("3e-5"), mp.mpf(120), mp.mpf("4e-4")
    beta = r / 4 * n_aquitards * mp.sqrt(Kp * Sp / (bp * T * S))
    rB2 = r ** 2 * n_aquitards * Kp / (bp * T)
    return n_aquitards * Sp / S * rB2 / beta ** 2


@item("D10.sum_ratio_coefficient", "sum S'/S_j = c beta_H^2/(r/B)^2 for one aquitard and for two equal ones, beta_H of "
      "(D.9), B^-2 = sum K'/(b' T_j); c computed with arbitrary parameters, both cases equal", "Section D.9, after (D.9)")
def _d10_c():
    one, two = _sum_ratio(1), _sum_ratio(2)
    assert abs(one - two) < mp.mpf(10) ** -40, (one, two)
    return one


@item("D10.bound_yeh_pct", "100 ln(1 + S'/S) of (37) at the criterion S'/S = 1e-3 of Yeh and Huang (2005, p. 43)",
      "Table D.8, row 1")
def _d10_yeh():
    return 100 * mp.log(1 + mp.mpf("1e-3"))


@item("D10.bound_hantush_pct", "100 ln(1 + S'/S) of (37) at the criterion S'/S = 0.01 of Hantush (1960, p. 3718)",
      "Table D.8, row 2")
def _d10_hantush():
    return 100 * mp.log(1 + mp.mpf("0.01"))


@item("A67.coefficient", "d2s/d(ln t)^2 = U theta d/dtheta[4 pi theta H] = 4 pi theta U ...: the factor 4 of the "
      "normalisation 4 pi theta H = 1 of the plane kernel", "Appendix A, (A.67)")
def _a67_coef():
    return mp.mpf(4)


THETA_STAR = (3 - mp.sqrt(5)) / 2


@item("A10.neg_curvature_bound", "e^(v-2)/(v(1-v)) at the best v = (3 - sqrt 5)/2; equal to e max_y y(y-1)e^-y "
      "(at y = (3 + sqrt 5)/2)", "Appendix A.10, after (A.67)")
def _a10_neg():
    a = mp.exp(THETA_STAR - 2) / (THETA_STAR * (1 - THETA_STAR))
    y = (3 + mp.sqrt(5)) / 2
    b = mp.e * y * (y - 1) * mp.exp(-y)
    assert abs(a - b) < mp.mpf(10) ** -40, (a, b)
    return a


@item("A10.error_coefficient", "max(0.83996..., 1/2)/6: the larger of the two directions of the curvature, by (A.65)",
      "Appendix A.10; Table 2")
def _a10_err():
    return max(_a10_neg(), mp.mpf(1) / 2) / 6


MAJ = (mp.mpf("0.395"), mp.mpf("-0.455"), mp.mpf("0.76"), mp.mpf("-4.6"))


_MARGIN = []


def _majorant_margin():
    """Smallest value over y >= 0, y != 1, of [0.395 e^(-0.455 y) + 0.76 e^(-4.6 y)] / (|y - 1| e^-y), minus 1: a
    grid of step 0.001 on [0, 20], the smallest grid value refined by a root of the derivative; beyond y = 20 the
    ratio grows (0.395 e^(0.545 y)/(y - 1) is increasing there, checked at 20, 40, 100)."""
    if _MARGIN:
        return _MARGIN[0]
    a, p, b, q = MAJ
    ratio = lambda y: (a * mp.exp(p * y) + b * mp.exp(q * y)) / (abs(y - 1) * mp.exp(-y))
    with mp.workdps(20):
        ys = [mp.mpf(k) / 1000 for k in range(0, 20001) if k != 1000]
        k = min(range(len(ys)), key=lambda i: ratio(ys[i]))
        y0 = ys[k]
    assert 0 < y0 < 20 and abs(y0 - 1) > mp.mpf("0.01"), y0
    ym = mp.findroot(lambda y: mp.diff(ratio, y), y0)
    assert abs(ym - y0) < mp.mpf("0.002"), (ym, y0)
    assert ratio(mp.mpf(20)) < ratio(mp.mpf(40)) < ratio(mp.mpf(100))
    _MARGIN.append(ratio(ym) - 1)
    return _MARGIN[0]


@item("A10.majorant_margin", "min over y >= 0 of [0.395 e^(-0.455 y) + 0.76 e^(-4.6 y)]/(|y - 1| e^-y) - 1 (> 0: the "
      "majorant of the two-point proof holds; the minimum lies at y = 2.83)", "Appendix A.10")
def _a10_margin():
    m = _majorant_margin()
    assert m > 0, m
    return m


def _maj_const(i):
    def fn():
        assert _majorant_margin() > 0
        return MAJ[i]
    return fn


for _i, _nm in ((1, "rate1"), (2, "coef2"), (3, "rate2")):
    item(f"A10.majorant_{_nm}", f"constant {_i + 1} of the majorant |y - 1| e^-y <= 0.395 e^(-0.455 y) + 0.76 "
         "e^(-4.6 y); returned only after A10.majorant_margin > 0 is checked", "Appendix A.10")(_maj_const(_i))


@item("A10.two_point_coefficient", "(0.395/0.455 + 0.76/4.6)/6: Cauchy-Schwarz with the majorant, by (A.65)",
      "Appendix A.10")
def _a10_two():
    a, p, b, q = MAJ
    return (a / -p + b / -q) / 6


@item("A10.y2_max_scaled", "e^2 max_y y^2 e^-y (at y = 2) = 4: Phi(inf) = 4/e of (23)", "Appendix A.10; Eq. (23)")
def _a10_y2():
    y = mp.mpf(2)
    return mp.e ** 2 * y ** 2 * mp.exp(-y)


@item("A69.diag_at_p0_bound", "diagonal elements of the second factor at p = 0 are at most 1", "Appendix A.10, (A.69)")
def _a69_diag():
    return mp.mpf(1)


@item("A69.step_lower", "the function of time is between 0 and 1: lower value 0", "Appendix A.10, (A.69)")
def _a69_lo():
    return mp.mpf(0)


@item("A69.step_upper", "the function of time is between 0 and 1: upper value 1", "Appendix A.10, (A.69)")
def _a69_hi():
    return mp.mpf(1)


A70_TARGET = mp.mpf("0.005")


def _disc_terms(n=120):
    """j_n zeros of J0 and weights 1/J1(j_n)^2 of the disc of unit radius."""
    js = [mp.besseljzero(0, k) for k in range(1, n + 1)]
    return js, [1 / mp.besselj(1, j) ** 2 for j in js]


def _a70_integral(x, js, ws):
    """int_0^x [1 - 4 pi theta H_d(theta)] dtheta/theta at the centre of the disc of unit radius, 4 pi theta H_d =
    4 theta sum_n e^(-j_n^2 theta)/J1(j_n)^2; the integrand is below 1e-20 for theta < 0.01 and is left out there."""
    g = lambda th: 1 - 4 * th * mp.fsum(w * mp.exp(-j * j * th) for j, w in zip(js, ws))
    assert abs(g(mp.mpf("0.01"))) < mp.mpf(10) ** -20
    return mp.quad(lambda th: g(th) / th, [mp.mpf("0.01"), mp.mpf("0.05"), mp.mpf("0.1"), x])


def _a70_limit():
    with mp.workdps(25):
        js, ws = _disc_terms()
        x = mp.findroot(lambda x: _a70_integral(x, js, ws) - A70_TARGET, (mp.mpf("0.17"), mp.mpf("0.19")),
                        solver="secant")
        return x, _a70_integral(mp.mpf("0.1789"), js, ws)


_A70 = []


def _a70_limit_cached():
    if not _A70:
        _A70.append(_a70_limit())
    return _A70[0]


@item("A70.upper_limit", "x with int_0^x [1 - 4 pi theta H_d] dtheta/theta = 0.005 (disc of unit radius, centre; "
      "unit d_b^2); a largest time: rounded down (bound=lower)", "Appendix A.10, (A.70)")
def _a70_x():
    return _a70_limit_cached()[0]


@item("A70.integral_at_printed_limit", "int_0^0.1789 [1 - 4 pi theta H_d] dtheta/theta (disc of unit radius, centre)",
      "Appendix A.10, (A.70)")
def _a70_i():
    return _a70_limit_cached()[1]


@item("A73.coefficient", "int_0^x0 (x0 - xi)^4 cosh xi dxi / (sinh x0 - x0 - x0^3/6), equal at x0 = 0.7, 1.7 and 3.5",
      "Appendix A.11, (A.73)")
def _a73():
    vals = []
    for x0 in (mp.mpf("0.7"), mp.mpf("1.7"), mp.mpf("3.5")):
        i = mp.quad(lambda xi: (x0 - xi) ** 4 * mp.cosh(xi), [0, x0])
        vals.append(i / (mp.sinh(x0) - x0 - x0 ** 3 / 6))
    assert max(vals) - min(vals) < mp.mpf(10) ** -30, vals
    return vals[0]


A75_PHI1, A75_X1 = mp.mpf("1.92"), mp.mpf("1.1")   # contour of (A.50) chosen in Section A.11


def _cal_s(phi):
    """S(phi) of Section A.9: 1 for |phi| <= pi/2, |sin phi| for larger angles."""
    return mp.mpf(1) if abs(phi) <= mp.pi / 2 else abs(mp.sin(phi))


def _a74_g(part, m, phi):
    """Coefficient of x^m omega^(n-m) (n = 2 for part 'q', 4 for part '4') in the bracket of (A.74) divided by
    (sqrt y1)^m, at the angle phi."""
    c = mp.cos(phi / 2)
    if part == "q":
        a = [1 / (2 * c ** 2), 2 / (mp.sqrt(2) * c), mp.mpf(1)][m]
        return a / (6 * _cal_s(phi))
    k = mp.mpf("1.5") ** mp.mpf("0.25")
    return mp.binomial(4, m) * (k / c) ** (4 - m) / (36 * c)


def _a75(part, m):
    """(A.50) applied to Xi(phi) U/|p| times one term of (A.74): with u = |p| t and y1 = u x^2 the ray gives
    (1/pi) Xi(phi1) g(phi1) int_x1^inf e^(-u |cos phi1|) u^(m/2 - 1) du and the arc (1/pi) x1^(m/2) int_0^phi1
    e^(x1 cos phi) Xi(phi) g(phi) dphi."""
    with mp.workdps(30):
        ray = (mp.quad(lambda u: mp.exp(-u * abs(mp.cos(A75_PHI1))) * u ** (mp.mpf(m) / 2 - 1), [A75_X1, mp.inf])
               * _xi(A75_PHI1) * _a74_g(part, m, A75_PHI1) / mp.pi)
        arc = (mp.quad(lambda f: mp.exp(A75_X1 * mp.cos(f)) * _xi(f) * _a74_g(part, m, f), [0, mp.pi / 2, A75_PHI1])
               * A75_X1 ** (mp.mpf(m) / 2) / mp.pi)
        return ray + arc


A75_TERMS = (("x2", "q", 2), ("xw", "q", 1), ("w2", "q", 0), ("x4", "4", 4), ("x3w", "4", 3), ("x2w2", "4", 2),
             ("xw3", "4", 1), ("w4", "4", 0))
for _nm, _part, _m in A75_TERMS:
    item(f"A75.c_{_nm}", f"coefficient of {_nm} (x = sqrt(eps1/t), w = omega) in (A.75): (A.50) with phi1 = 1.92, "
         f"x1 = 1.1 applied to (A.74); an upper bound", "Appendix A.11, (A.75)")(
        (lambda part, m: (lambda: _a75(part, m)))(_part, _m))


def _ceil_to(v, digits):
    q = mp.mpf(10) ** digits
    return mp.ceil(v * q - mp.mpf(10) ** -30) / q


def _a75_printed():
    """Coefficients of (A.75) rounded up to three decimals, as printed."""
    return {nm: _ceil_to(_a75(part, m), 3) for nm, part, m in A75_TERMS}


@item("A75.quad_x2", "c_x2 + c_xw/2 with the coefficients of (A.75) as printed (rounded up to 3 decimals), by "
      "2 x w <= x^2 + w^2", "Appendix A.11")
def _a75_qx():
    c = _a75_printed()
    return c["x2"] + c["xw"] / 2


@item("A75.quad_w2", "c_w2 + c_xw/2 with the printed coefficients of (A.75)", "Appendix A.11")
def _a75_qw():
    c = _a75_printed()
    return c["w2"] + c["xw"] / 2


@item("A75.quart_x4", "c_x4 + 3/4 c_x3w + 1/2 c_x2w2 + 1/4 c_xw3 with the printed coefficients of (A.75), by "
      "4x^3w <= 3x^4 + w^4, 2x^2w^2 <= x^4 + w^4, 4xw^3 <= x^4 + 3w^4", "Appendix A.11")
def _a75_q4x():
    c = _a75_printed()
    return c["x4"] + 3 * c["x3w"] / 4 + c["x2w2"] / 2 + c["xw3"] / 4


@item("A75.quart_w4", "c_w4 + 1/4 c_x3w + 1/2 c_x2w2 + 3/4 c_xw3 with the printed coefficients of (A.75)",
      "Appendix A.11")
def _a75_q4w():
    c = _a75_printed()
    return c["w4"] + c["x3w"] / 4 + c["x2w2"] / 2 + 3 * c["xw3"] / 4


@item("T6.c_eps", "constant of eps1/t in (29) = A75.quad_x2", "Theorem 6, Eq. (29)")
def _t6_eps():
    return _a75_qx()


@item("T6.c_omega2", "constant of omega^2 in (29) = A75.quad_w2", "Theorem 6, Eq. (29)")
def _t6_om():
    return _a75_qw()


@item("T6.c_fourth", "constant of the fourth-order terms in (29) = max(A75.quart_x4, A75.quart_w4)", "Theorem 6, Eq. (29)")
def _t6_4():
    return max(_a75_q4x(), _a75_q4w())


_A11F = []


def _a11_factor():
    """max over the contour (arc |phi| <= phi1 and the rays at phi1) of pi/(2 cos^2(phi/2) Xi(phi)): grid of 2001
    angles, refined at the largest grid value (end point or root of the derivative)."""
    if _A11F:
        return _A11F[0]
    f = lambda p: mp.pi / (2 * mp.cos(p / 2) ** 2 * _xi(p))
    with mp.workdps(30):
        grid = [A75_PHI1 * k / 2000 for k in range(2001)]
        k = max(range(len(grid)), key=lambda i: f(grid[i]))
        if 0 < k < 2000:
            pm = mp.findroot(lambda p: mp.diff(f, p), grid[k])
            v = f(pm)
        else:
            v = f(grid[k])
    _A11F.append(v)
    return v


@item("A11.bounded_factor", "max over the contour of pi/(2 cos^2(phi/2) Xi(phi)) (factor chi pi/[2 cos^2 Xi] of (A.53) "
      "against (A.30)), unit chi", "Appendix A.11")
def _a11_f():
    return _a11_factor()


@item("A11.bounded_c_x2", "A11.bounded_factor times A75.quad_x2, unit chi", "Appendix A.11")
def _a11_bx():
    return _a11_factor() * _a75_qx()


@item("A11.bounded_c_w2", "A11.bounded_factor times A75.quad_w2, unit chi", "Appendix A.11")
def _a11_bw():
    return _a11_factor() * _a75_qw()


@item("A11.bounded_c_fourth", "A11.bounded_factor times max(A75.quart_x4, A75.quart_w4), unit chi", "Appendix A.11")
def _a11_b4():
    return _a11_factor() * max(_a75_q4x(), _a75_q4w())


@item("T6.bounded_c_eps", "A11.bounded_factor times the constant 1.36 of (29) as printed (T6.c_eps rounded up to two "
      "decimals), unit chi", "Theorem 6, bounded domain")
def _t6_beps():
    return _a11_factor() * _ceil_to(_a75_qx(), 2)


@item("T6.bounded_c_omega2", "A11.bounded_factor times the printed 1.05 of (29) (T6.c_omega2 rounded up to two "
      "decimals), unit chi", "Theorem 6, bounded domain")
def _t6_bom():
    return _a11_factor() * _ceil_to(_a75_qw(), 2)


@item("T6.bounded_c_fourth", "A11.bounded_factor times the printed 4.7 of (29) (T6.c_fourth rounded up to one "
      "decimal), unit chi", "Theorem 6, bounded domain")
def _t6_b4():
    return _a11_factor() * _ceil_to(max(_a75_q4x(), _a75_q4w()), 1)


@item("A2.elements", "number of the 2x2 transfer matrices (resistance delta/(2K'), storage S'_s delta, resistance) whose "
      "product equals (A.4); the product is checked at y = 0.7 + 0.4i", "Appendix A.2, Lemma A.1")
def _a2_elements():
    d, K, S, p = mp.mpf("0.3"), mp.mpf("2e-3"), mp.mpf("1e-4"), mp.mpc("0.7", "0.4")
    y = p * d ** 2 * S / K
    res_ = mp.matrix([[1, d / (2 * K)], [0, 1]])
    sto = mp.matrix([[1, 0], [p * S * d, 1]])
    factors = [res_, sto, res_]
    prod = factors[0] * factors[1] * factors[2]
    a4 = mp.matrix([[1 + y / 2, d / K * (1 + y / 4)], [p * S * d, 1 + y / 2]])
    assert mp.mnorm(prod - a4, 1) < mp.mpf(10) ** -40
    return mp.mpf(len(factors))


_G = lambda x: (1 - x ** 2) / 4
for _nm, _f, _txt in (("int_g", lambda x: _G(x), "g"), ("int_quarter_minus_g", lambda x: mp.mpf(1) / 4 - _G(x), "1/4 - g"),
                      ("int_g2", lambda x: _G(x) ** 2, "g^2"),
                      ("int_quarter_minus_g_times_g", lambda x: (mp.mpf(1) / 4 - _G(x)) * _G(x), "(1/4 - g) g")):
    item(f"A2.{_nm}_reciprocal", f"1 / int_0^1 {_txt} dx, g = (1 - x^2)/4", "Appendix A.2, after (A.6)")(
        (lambda f: (lambda: 1 / mp.quad(f, [0, 1])))(_f))


@item("A2.identity_coefficient", "factor of int (g - 1/6)[s(g) - s(1/6)] dx in int (1 - 6g) s dx (int (g - 1/6) dx = 0); "
      "checked with s = |1 + y g|^-2 at y = 1.5 e^(2i)", "Appendix A.2, (A.10)")
def _a2_id():
    y = mp.mpf("1.5") * mp.expj(2)
    s = lambda g: 1 / abs(1 + y * g) ** 2
    lhs = mp.quad(lambda x: (1 - 6 * _G(x)) * s(_G(x)), [0, 1])
    k = mp.mpf(-6)
    rhs = k * mp.quad(lambda x: (_G(x) - mp.mpf(1) / 6) * (s(_G(x)) - s(mp.mpf(1) / 6)), [0, 1])
    assert abs(lhs - rhs) < mp.mpf(10) ** -30, (lhs, rhs)
    return k


C_A2 = -mp.cos(PHI0)


@item("A2.a10_bound", "c/(15 (1 - c^2)^2), c = -cos phi0, phi0 = 0.65 pi", "Appendix A.2, (A.10)")
def _a2_a10():
    return C_A2 / (15 * (1 - C_A2 ** 2) ** 2)


@item("A2.a12_factor", "(1 + 2c)|y| + 3 at |y| = 1, c = -cos phi0", "Appendix A.2, (A.12)")
def _a2_f():
    return 1 + 2 * C_A2 + 3


@item("A2.a12_sigma_max", "largest s = |1 + y g|^-2 for |y| g <= 1/4, |phi| <= phi0: 1/(1 - c/2 + 1/16)",
      "Appendix A.2, (A.12)")
def _a2_s():
    return 1 / (1 - C_A2 / 2 + mp.mpf(1) / 16)


@item("A2.a12_lower", "1 - A2.a12_factor A2.a12_sigma_max/12 (the integral of 1/4 - g is 1/12); a lower bound",
      "Appendix A.2, (A.12)")
def _a2_lo():
    return 1 - _a2_f() * _a2_s() / 12


@item("A2.root_limit", "sqrt(1 + 4/y) -> 1 as |y| -> inf: the number the root is compared with", "Appendix A.2")
def _a2_rl():
    return mp.mpf(1)


@item("A2.root_dev", "largest |sqrt(1 + w) - 1| = |w|/|sqrt(1 + w) + 1| for |w| = 4/|y| <= 0.04: 0.04/(1 + sqrt(0.96))",
      "Appendix A.2, |y| >= 100")
def _a2_rd():
    w = mp.mpf(4) / 100
    return w / (1 + mp.sqrt(1 - w))


@item("A2.log_dev", "|ln(1 + z)| <= |z|/(1 - |z|) with |z| = A2.root_dev/2: bound of the last logarithm",
      "Appendix A.2, |y| >= 100")
def _a2_ld():
    z = _a2_rd() / 2
    return z / (1 - z)


@item("A2.tan_term", "-(phi0/2) tan(phi0/2): lower bound of the contribution of (1/2) ln y beside (1/2) ln|y|",
      "Appendix A.2, |y| >= 100")
def _a2_tt():
    return -(PHI0 / 2) * mp.tan(PHI0 / 2)


@item("A2.ln_factor", "1 - A2.root_dev/cos(phi0/2): factor of (1/2) ln|y| in the first term of D after the corrections",
      "Appendix A.2, |y| >= 100")
def _a2_lf():
    return 1 - _a2_rd() / mp.cos(PHI0 / 2)


@item("A2.const", "A2.tan_term - [l (1 + r) + r (phi0/2 + l)]/cos(phi0/2), r = A2.root_dev, l = A2.log_dev: "
      "constant of the first term of D (Re(e^(i phi/2) R L)/cos(phi/2), R = 1 + rho, L = (1/2) ln y + l)",
      "Appendix A.2, |y| >= 100")
def _a2_c():
    r_, l_ = _a2_rd(), _a2_ld()
    return _a2_tt() - (l_ * (1 + r_) + r_ * (PHI0 / 2 + l_)) / mp.cos(PHI0 / 2)


@item("A2.first_term_min", "A2.ln_factor (1/2) ln 100 + A2.const: smallest first term of D for |y| >= 100",
      "Appendix A.2, |y| >= 100")
def _a2_ft():
    return _a2_lf() * mp.log(100) / 2 + _a2_c()


@item("A2.second_term_max", "36 (|1/b| + 1)^2/|y|^2 at |y| = 100, |1/b| <= (1 + r)((1/2) ln|y| + phi0/2 + l); "
      "decreasing in |y|", "Appendix A.2, |y| >= 100")
def _a2_st():
    r_, l_ = _a2_rd(), _a2_ld()
    inv_b = (1 + r_) * (mp.log(100) / 2 + PHI0 / 2 + l_)
    return 36 * (inv_b + 1) ** 2 / mp.mpf(100) ** 2


@item("A2.further_estimates", "number of the estimates (A.13), (A.14), (A.15) that follow from (A.6)",
      "Appendix A.2, after Lemma A.2")
def _a2_fe():
    return mp.mpf(len(("A.13", "A.14", "A.15")))


@item("S44.difference_share_quarters", "4 (1 - 2^-2): with error proportional to 1/M^2 the difference of the runs with "
      "M and 2M sublayers is 3/4 of the error with M; the number of quarters", "Section 4.4; Table 5, line 8")
def _s44():
    return 4 * (1 - mp.mpf(2) ** -2)


@item("A41.example_Sprime", "S' = b' S'_s with b' = 10 m, S'_s = 1e-4 1/m (example of Section 4.1)", "Section 7")
def _a41_sp():
    return mp.mpf(10) * mp.mpf("1e-4")


@item("T7.factor_start", "the storage of all aquitards is multiplied by a factor that starts at 0", "Section 7, idea of the "
      "proof of Theorem 7; Appendix A.12")
def _t7_f0():
    return mp.mpf(0)


@item("T7.factor_end", "... and ends at 1 (full storage)", "Section 7, idea of the proof of Theorem 7; Appendix A.12")
def _t7_f1():
    return mp.mpf(1)


@item("T7.log_proved_aquifers", "largest number of aquifers without further aquitards above or below them for which "
      "Appendix A.12 proves the logarithm in (37)", "Theorem 7")
def _t7_n():
    return mp.mpf(3)


@item("T7.bound38_factor", "pi/2 of (38)", "Theorem 7, (38)")
def _t7_pi2():
    return mp.pi / 2


@item("S93.m_factor_for_ten", "sqrt(10): by (26) M is proportional to sqrt(t_c) = b' sqrt(S'_s/K'), so a factor of "
      "10 in S'_s/K' changes M by sqrt(10)", "Section 9.2, first paragraph")
def _s93_m10():
    return mp.sqrt(10)


@item("S93.lab_sublayer_factor", "sqrt(10 x 10): K' about ten times smaller and S'_s about ten times larger for "
      "laboratory samples (Zhuang et al., 2024) multiply S'_s/K' by 100 and M of (26) by 10", "Section 9.2, first "
      "paragraph")
def _s93_lab():
    return mp.sqrt(mp.mpf(10) * 10)


@item("A8.chi_plane", "4 pi theta H(x, x, theta) of the unbounded plane, H = 1/(4 pi theta): the domain factor of the "
      "plane", "Section 3.4, (21); Appendix A.8")
def _a8_chi():
    th = mp.mpf(3)
    return 4 * mp.pi * th / (4 * mp.pi * th)


@item("A8.const_part_remainder", "[0.0375 + 1/(36 cos(phi0/2))] / [4 cos^2(phi0/2)] times (1/pi) int_0^inf "
      "e^{-x |cos phi0|} dx = .../(4 pi cos^2(phi0/2) |cos phi0|), with the printed 0.0375; results/criteria/"
      "a4_bounded.json item1.C9p gives 0.05815; both round up to 0.059", "Section 3.4, law of Theorem 5; Appendix A.8")
def _a8_rem():
    c = mp.cos(PHI0 / 2)
    k = mp.mpf("0.0375") + 1 / (36 * c)
    return k / (4 * c ** 2) / (mp.pi * abs(mp.cos(PHI0)))


def _ab(y):
    s = mp.sqrt(y) / 2
    a = mp.asinh(s) / (s * mp.sqrt(1 + y / 4))
    b = s / (mp.asinh(s) * mp.sqrt(1 + y / 4))
    return a, b


def _a15_ratio(r, phi):
    y = r * mp.expj(phi)
    a, b = _ab(y)
    return max(abs(a - 1 + y / 6), abs(b - 1 + y / 12)) / r ** 2


_A15 = []


@item("A15.sup_ratio", "sup over |arg y| <= phi0 of max(|a - 1 + y/6|, |b - 1 + y/12|)/|y|^2 with a, b of (12); "
      "grid |y| = 10^-2..10^3 (800 points) x 66 angles, then golden section on the ray phi0 where the grid maximum "
      "lies; the printed 0.0375 of (A.15) is a valid but looser bound", "Appendix A.3, (A.15); A.4")
def _a15_sup():
    if _A15:
        return _A15[0]
    with mp.workdps(20):
        best = (mp.mpf(0), None, None)
        for j in range(66):
            ph = PHI0 * j / 65
            for k in range(1, 801):
                r = mp.mpf(10) ** (-2 + mp.mpf(5) * k / 800)
                v = _a15_ratio(r, ph)
                if v > best[0]:
                    best = (v, r, ph)
    assert abs(best[2] - PHI0) < 1e-12, "maximum not on the ray"
    lo, hi = best[1] / mp.mpf("1.1"), best[1] * mp.mpf("1.1")
    g = (mp.sqrt(5) - 1) / 2
    for _ in range(120):
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if _a15_ratio(x1, PHI0) > _a15_ratio(x2, PHI0):
            hi = x2
        else:
            lo = x1
    _A15.append(_a15_ratio((lo + hi) / 2, PHI0))
    return _A15[0]


@item("A4.pi_over_2c", "pi/(2 cos(phi0/2)): norm of the kernel 1/(theta e^{-i phi/2} + theta' e^{i phi/2}) with "
      "equal fields (A.30)", "Appendix A.4, (A.32)")
def _a4_pi2c():
    return mp.pi / (2 * mp.cos(PHI0 / 2))


@item("A4.xi_phi0", "Xi(phi0) of (A.30)", "Appendix A.4, (A.32)")
def _a4_xi():
    return _xi(PHI0)


@item("A4.bracket", "0.0375 x 3.0064 + 3.7816/(36 cos(phi0/2)) with the printed numbers of (A.32)",
      "Appendix A.4, (A.32), (A.33)")
def _a4_br():
    return mp.mpf("0.0375") * mp.mpf("3.0064") + mp.mpf("3.7816") / (36 * mp.cos(PHI0 / 2))


@item("A4.kernel_degree", "degree of homogeneity of 1/(theta e^{-i phi/2} + theta' e^{i phi/2}): k(c theta, c theta') "
      "= c^-1 k(theta, theta')", "Appendix A.4, after (A.30)")
def _a4_deg():
    th, th2, c, ph = mp.mpf(2), mp.mpf(3), mp.mpf(7), mp.mpf("0.4")
    k = lambda x, z: 1 / (x * mp.expj(-ph / 2) + z * mp.expj(ph / 2))
    return mp.re(mp.log(k(c * th, c * th2) / k(th, th2)) / mp.log(c))


@item("A6.exp_mean", "mean of the exponential distribution with density e^{-z}: int_0^inf z e^{-z} dz",
      "Section 3.2, implicit Euler as a mean")
def _a6_mean():
    return mp.quad(lambda z: z * mp.exp(-z), [0, mp.inf])


@item("A12.unit", "normalisation of the proof of Theorem 7: unit impulse / unit drawdown in aquifer j; the steady "
      "drawdown at z and the integrals of F_z are at most this unit", "Appendix A.12")
def _a12_unit():
    return mp.mpf(1)


@item("A12.zero", "lower end of the steady profile (constant head at the outer face) and of the parameter x",
      "Appendix A.12")
def _a12_zero():
    return mp.mpf(0)


@item("A12.crossover", "positive root of x/3 = ln(1 + x): below it Sigma S'/(3 S_j) is smaller than the logarithm "
      "of (37)", "Appendix A.12")
def _a12_cross():
    return mp.findroot(lambda x: x / 3 - mp.log(1 + x), 5.7)


@item("S24.ln10", "ln 10: late Theis drawdown grows by ln(10) U_jj per tenfold time (W(u) ~ -gamma - ln u)",
      "Section 2.4")
def _s24_ln10():
    return mp.log(10)


@item("S24.U_example", "U_jj = Q/(4 pi T) with Q = 2000 m3/d and T = 400 m2/d of the illustration, m",
      "Section 2.4 (Q, T chosen for the illustration)")
def _s24_u():
    return mp.mpf(2000) / (4 * mp.pi * 400)


@item("A6.weights_sum", "sum of the weights w_k = tau_k/t_n, t_n = sum tau_k (checked for a sample of unequal steps)",
      "Appendix A.6, proof of (18)")
def _a6_w():
    tau = [mp.mpf(x) for x in ("0.3", "1.7", "0.05", "2.2", "4.1")]
    tn = sum(tau)
    return sum(x / tn for x in tau)


A9_PHI1, A9_X1 = mp.mpf("2.04"), mp.mpf("0.8")


def _a9_term(n):
    """(A.50) with phi1 = 2.04, x1 = 0.8 applied to term n of (A.64) (n = 1: eps/(6 S(phi)), n = 2: |p| eps^2/
    (36 cos(phi/2))), both times [1 + e^-u/u]/cos^2(phi/2), u = |p| t; result in units of (eps/t)^n."""
    with mp.workdps(30):
        br = lambda u: 1 + mp.exp(-u) / u
        c1 = abs(mp.cos(A9_PHI1))
        if n == 1:
            g = lambda f: 1 / (6 * _cal_s(f) * mp.cos(f / 2) ** 2)
            ray = mp.quad(lambda u: mp.exp(-u * c1) * br(u), [A9_X1, mp.inf]) * g(A9_PHI1) / mp.pi
            arc = A9_X1 / mp.pi * br(A9_X1) * mp.quad(lambda f: mp.exp(A9_X1 * mp.cos(f)) * g(f),
                                                      [0, mp.pi / 2, A9_PHI1])
        else:
            g = lambda f: 1 / (36 * mp.cos(f / 2) ** 3)
            ray = mp.quad(lambda u: mp.exp(-u * c1) * u * br(u), [A9_X1, mp.inf]) * g(A9_PHI1) / mp.pi
            arc = A9_X1 ** 2 / mp.pi * br(A9_X1) * mp.quad(lambda f: mp.exp(A9_X1 * mp.cos(f)) * g(f),
                                                           [0, A9_PHI1])
        return ray + arc


@item("A9.c_eps", "(A.50) with phi1 = 2.04 < phi0, x1 = 0.8 applied to the first term of (A.64); an upper bound",
      "Appendix A.9, (A.60)")
def _a9_c1():
    assert A9_PHI1 < PHI0
    return _a9_term(1)


@item("A9.c_eps2", "(A.50) with phi1 = 2.04, x1 = 0.8 applied to the second term of (A.64); an upper bound",
      "Appendix A.9, (A.60)")
def _a9_c2():
    return _a9_term(2)


@item("A9.c_eps_printed", "0.659 of A.9 rounded up to two decimals, as in (A.60)", "Appendix A.9, (A.60)")
def _a9_p1():
    return _ceil_to(mp.mpf("0.659"), 2)


@item("A9.c_eps2_printed", "0.347 of A.9 rounded up to two decimals, as in (A.60)", "Appendix A.9, (A.60)")
def _a9_p2():
    return _ceil_to(mp.mpf("0.347"), 2)


def main():
    res = {}
    for name, (fn, formula, where) in ITEMS.items():
        v = fn()
        res[name] = {"value": float(v), "value_50_digits": mp.nstr(v, 50), "formula": formula, "where": where}
    dst = ROOT / "results" / "check_final" / "derived_constants.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(dst, "w", encoding="utf-8", newline="\n") as f:
        json.dump({"work_stage": 23, "script": "experiments/check/derived_constants.py", "dps": mp.mp.dps, "results": res}, f,
                  ensure_ascii=False, indent=1)
    print(f"{len(res)} constants -> results/check_final/derived_constants.json")


if __name__ == "__main__":
    main()
