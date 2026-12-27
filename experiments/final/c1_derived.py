"""c1: numbers that follow from the printed formulas (configs/final.json C.c1) and c2: Florida, variant of the text.

Every number: key, formula value, printed value, rule (round / ceil / floor at the printed digits), equal (L34).
Constants as printed: 0.0613; 0.075; 0.14; 0.352; 0.673; 2.48; 2.62; 1.36; 1.05; 4.7.
tools/rule.py is checked against items 1, 2 and 5 and the step counts (L35).
c2: results/numbers/n4_florida.csv with the functions of experiments/numbers/n4_florida.py (rows, t_c, M_rule,
summary): without the Ocala limestone, S'_s of table 4; also without Lakeland.
Usage: python experiments/final/c1_derived.py [--repro]
"""
import sys
import math
from decimal import Decimal, ROUND_HALF_UP, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fcommon as F  # noqa: E402
import numpy as np  # noqa: E402
from scipy import integrate, optimize, special  # noqa: E402

sys.path.insert(0, str(F.ROOT / "tools"))
import rule as RULE  # noqa: E402
import n4_florida as N4  # noqa: E402
import c2_example as C2  # noqa: E402

X = F.X
NAME = "derived"
C0, C075, C14, C352, C673 = 0.0613, 0.075, 0.14, 0.352, 0.673
A248, B262 = 2.48, 2.62
P136, P105, P47 = 1.36, 1.05, 4.7
MODES = {"round": ROUND_HALF_UP, "ceil": ROUND_CEILING, "floor": ROUND_FLOOR}
ITEMS = []


def num(key, value, printed, rule="round", note=""):
    """printed: string as printed ('1.020', '0.0050', '594'); the value is rounded with the rule to its digits.
    Significant-digit form: printed like '8.2e-05'."""
    v = float(value)
    if printed is None:
        rec = {"key": key, "value": v, "printed": None, "rule": rule, "equal": None, "note": note}
        ITEMS.append(rec)
        return rec
    p = Decimal(printed)
    exp = p.as_tuple().exponent
    q = Decimal(v).quantize(Decimal(1).scaleb(exp), rounding=MODES[rule]) if rule != "int" else Decimal(int(v))
    rec = {"key": key, "value": v, "printed": printed, "rule": rule, "at_printed_digits": str(q), "equal": q == p,
           "note": note}
    ITEMS.append(rec)
    return rec


def sig2(x):
    """two significant digits as printed string"""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    return str(Decimal(x).quantize(Decimal(1).scaleb(e - 1), rounding=ROUND_HALF_UP))


# ------------------------------------------------------------------ 1
def item1():
    tol = 0.01
    M = lambda C, tc, tm: math.sqrt(C * tc / (tol * tm))  # noqa: E731
    num("1.tc100_tmin1", math.ceil(M(C0, 100, 1)), "25", "ceil")
    num("1.tc100_tmin30", math.ceil(M(C0, 100, 30)), "5", "ceil")
    num("1.one_sublayer_time_over_tc", C0 / tol, "6.13", "round", "M = 1 when t_min >= C t_c/tol")
    num("1.one_sublayer_time_tc100_d", C0 / tol * 100, "613", "round")
    num("1.tc910.6_tmin1", math.ceil(M(C0, 910.6, 1)), "75", "ceil")
    num("1.tc910.6_tmin30", math.ceil(M(C0, 910.6, 30)), "14", "ceil")
    num("1.tc422.5y_tmin1y", math.ceil(M(C0, 422.5, 1)), "51", "ceil")
    num("1.tc422.5y_tmin25y", math.ceil(M(C0, 422.5, 25)), "11", "ceil")
    num("1.tc422.5y_tmin30d_365", math.ceil(M(C0, 422.5 * 365.0, 30)), "178", "ceil", "1 year = 365 d")
    num("1.tc422.5y_tmin30d_365.25", math.ceil(M(C0, 422.5 * 365.25, 30)), "178", "ceil", "1 year = 365.25 d")
    num("1.C0.352_theta1e-4", math.ceil(math.sqrt(C352 / (tol * 1e-4))), "594", "ceil")
    num("1.C0.352_theta1e-3", math.ceil(math.sqrt(C352 / (tol * 1e-3))), "188", "ceil")
    for C, pr in ((C0, "2.476"), (C075, "2.739"), (C14, "3.742")):
        num(f"1.sqrt_C{C:g}_over_0.01", math.sqrt(C / 0.01), pr, "round")


# ------------------------------------------------------------------ 2
def M_refined(theta, tol):
    """theta = t_min/t_c; delta1/b' = 2.48 sqrt(tol) sqrt(theta); M = 2 ceil(ln[1 + (rho - 1)/(2 delta1/b')]/ln rho)."""
    d = A248 * math.sqrt(tol) * math.sqrt(theta)
    rho = math.exp(B262 * math.sqrt(tol))
    return 2 * math.ceil(math.log(1 + (rho - 1) / (2 * d)) / math.log(rho))


def item2():
    num("2.tc910.6_tmin1", M_refined(1 / 910.6, 0.01), "24", "ceil")
    num("2.tc422.5y_tmin30d_365", M_refined(30 / (422.5 * 365.0), 0.01), "30", "ceil", "1 year = 365 d")
    num("2.tc422.5y_tmin30d_365.25", M_refined(30 / (422.5 * 365.25), 0.01), "30", "ceil", "1 year = 365.25 d")
    exp = F.FCFG["C"]["c1"]["items"]["2"]["expected"]["table4_third"]
    for tol in ("0.005", "0.01", "0.02", "0.05"):
        for th, pr in zip(exp["tmin_over_tc"], exp[tol]):
            num(f"2.table4_tol{tol}_theta{th:g}", M_refined(th, float(tol)), str(pr), "ceil")
            # the same with graded_fracs of the example stage (b' = 1, K' = 1, S'_s = t_c = 1/theta... t_min = theta)
            n = len(X.graded_fracs(1.0, 1.0, 1.0, float(tol), th))
            num(f"2.table4_tol{tol}_theta{th:g}_graded_fracs", n, str(pr), "int", "len(common.graded_fracs)")


# ------------------------------------------------------------------ 3
def bound(e1, om):
    return P136 * e1 + P105 * om ** 2 + P47 * (e1 ** 2 + om ** 4)


def best_M(theta, tol=0.01):
    """Smallest M with the proved bound <= tol at t = t_min, best over delta1 and rho (both free)."""
    best = None
    oms = np.concatenate([[0.0], np.geomspace(1e-5, 0.0975, 6000)])
    for om in oms:
        rest = tol - P105 * om ** 2 - P47 * om ** 4
        if rest <= 0:
            continue
        # largest eps1/t with 1.36 x + 4.7 x^2 <= rest
        x = (-P136 + math.sqrt(P136 ** 2 + 4 * P47 * rest)) / (2 * P47)
        d = math.sqrt(x * theta)                   # delta1/b' (eps1/t_min = (delta1/b')^2 t_c/t_min)
        if om == 0.0:
            M = math.ceil(1 / d)                   # equal sublayers of thickness <= delta1
        else:
            M = 2 * math.ceil(math.log(1 + om / (2 * d)) / math.log(1 + om))
        if best is None or M < best[0]:
            best = (M, om, x)
    return best


def item3():
    tol = 0.01
    e1 = A248 ** 2 * tol                            # eps1/t_min of the refined 1 % column
    om = math.exp(B262 * math.sqrt(tol)) - 1
    num("3.refined_1pct_bound_at_tmin_pct", 100 * bound(e1, om), "23.3", "round")
    for th, pr in ((1e-4, "116"), (1e-3, "88")):
        M, omb, x = best_M(th)
        r = num(f"3.smallest_M_1pct_theta{th:g}", M, pr, "int")
        r["best_omega"], r["best_eps1_over_t"] = omb, x


# ------------------------------------------------------------------ 4
def c_tau_geometric(f, n):
    """c_tau with tau_k = f^(k-1) (k = 1..n), t_n = sum tau, integral over u = ln x."""
    taus = f ** np.arange(n, dtype=float)
    tn = taus.sum()
    taus = taus / tn
    def g(u):
        x = math.exp(u)
        return math.exp(-np.sum(np.log1p(x * taus))) - math.exp(-x)
    val, _ = integrate.quad(g, -40, 60, limit=2000, epsabs=1e-13, epsrel=1e-11)
    return val


def item4():
    for n, pr in zip((1, 2, 3, 5, 6, 10, 51), ("57.72", "27.04", "17.58", "10.33", "8.56", "5.08", "0.9836")):
        num(f"4.ln_n_minus_psi_n{n}_pct", 100 * (math.log(n) - special.digamma(n)), pr, "round")
    v51 = math.log(51) - special.digamma(51)
    num("4.ratio_0.1123_over_n51", 0.1123 / v51, "11.4", "round")
    for f, pr in ((1.2, "4.44"), (1.5, "9.57"), (2.0, "15.67")):
        seq = [(n, c_tau_geometric(f, n)) for n in (50, 100, 200, 400)]
        r = num(f"4.c_tau_limit_f{f:g}_pct", 100 * seq[-1][1], pr, "round", "n = 400 (limit; n = 50, 100, 200 next to it)")
        r["sequence_n_value_pct"] = [(n, 100 * v) for n, v in seq]
        ne = (f + 1) / (f - 1)
        num(f"4.ln_ne_minus_psi_ne_f{f:g}_pct", 100 * (math.log(ne) - special.digamma(ne)),
            {1.2: "4.61", 1.5: "10.33", 2.0: "17.58"}[f], "round", "not the limit; written for comparison")


# ------------------------------------------------------------------ 5
def ne_geometric(f, n):
    if f == 1.0:
        return float(n)
    return ((f ** n - 1) / (f - 1)) ** 2 / ((f ** (2 * n) - 1) / (f * f - 1))


def item5():
    for tol, pr in ((0.005, "1.020"), (0.01, "1.040"), (0.02, "1.082"), (0.05, "1.218")):
        nm = 1 / (2 * tol) + 1 / 6
        num(f"5.growth_tol{tol:g}", (nm + 1) / (nm - 1), pr, "floor", "(n_min + 1)/(n_min - 1)")
    for ne, pr in ((151, "1.3"), (77, "2.6"), (40, "5.1"), (18, "11.7")):
        num(f"5.longest_next_step_ne{ne}_pct", 100 * 2 / (ne - 1), pr, "floor")
    for tol, pr in ((0.01, ("51", "151")), (0.05, ("11", "33"))):
        nm = 1 / (2 * tol) + 1 / 6
        n = math.ceil(nm)
        t, k = 1.0, 0
        while t < 365.0 - 1e-12:
            t = min(365.0, t * (1 + 4 * tol))
            k += 1
        num(f"5.equal_then_4tol_tol{tol:g}_equal", n, pr[0], "int")
        num(f"5.equal_then_4tol_tol{tol:g}_growing", k, pr[1], "int")
    ex = F.FCFG["C"]["c1"]["items"]["5"]["expected"]["table5"]
    tols = ex["tol"]
    for j, tol in enumerate(tols):
        nm = 1 / (2 * tol) + 1 / 6
        num(f"5.table5_equal_tol{tol:g}", math.ceil(nm), str(ex["equal"][j]), "int")
        for fk in ("f1.01", "f1.02", "f1.04", "f1.1", "f1.2"):
            f = float(fk[1:])
            lim = (f + 1) / (f - 1)
            e = ex[fk][j]
            if lim < nm:
                rec = num(f"5.table5_{fk}_tol{tol:g}", float("nan"), None, "int", "none: (f + 1)/(f - 1) < n_min")
                rec["equal"] = e is None
                rec["printed"] = "none" if e is None else str(e)
                continue
            n = 1
            while ne_geometric(f, n) < nm:
                n += 1
            first = (f - 1) / (f ** n - 1)
            rec = num(f"5.table5_{fk}_tol{tol:g}_n", n, str(e[0]) if e else None, "int")
            if e is None:
                rec["equal"] = False
                rec["note"] = "printed 'none' but n exists"
            num(f"5.table5_{fk}_tol{tol:g}_first_over_tmin", first, sig2(first) if e is None else
                format(Decimal(str(e[1])), "f"), "round", "two significant digits")


# ------------------------------------------------------------------ 6
def item6():
    num("6.sqrt_0.01_over_0.0613", math.sqrt(0.01 / C0), "0.404")
    num("6.sqrt_0.05_over_0.0613", math.sqrt(0.05 / C0), "0.903")
    num("6.sqrt_0.352_over_0.0613", math.sqrt(C352 / C0), "2.396")
    num("6.sqrt_0.673_over_0.14", math.sqrt(C673 / C14), "2.193")
    num("6.sqrt_0.673_over_0.075", math.sqrt(C673 / C075), "2.996")
    num("6.sqrt_0.0613_over_0.0025", math.sqrt(C0 / 0.0025), "4.95")
    root = optimize.brentq(lambda x: math.log1p(x) - x / 3, 1.0, 20.0)
    num("6.root_ln1px_eq_x_over_3", root, "5.71")
    num("6.ln3", math.log(3), "1.099")
    num("6.2x0.01_over_pi", 2 * 0.01 / math.pi, "0.00637")
    num("6.0.0001_plus_0.00025_over_3", 0.0001 + 0.00025 / 3, "0.000183")
    for chi, pr in ((1.147, "1.62"), (1.85, "2.06")):
        num(f"6.sqrt_0.14chi_over_0.0613_chi{chi:g}", math.sqrt(C14 * chi / C0), pr)
    num("6.0.0613_over_0.01x19sq", C0 / (0.01 * 19 ** 2), "0.017")


# ------------------------------------------------------------------ rule.py (L35)
def l35():
    out = {"step_counts": {}, "items": {}}
    marks = C2.MARKS
    exp = {"400_1.005": 1265, "0.005": 325, "0.01": 169, "0.02": 91, "0.05": 43}
    r = RULE.step_rule(10.0, 365.0, 0.01, marks, n0=400, f=1.005)
    out["step_counts"]["400_1.005"] = {"n": r["n_steps"], "expected": 1265, "equal": r["n_steps"] == 1265}
    for tol in (0.005, 0.01, 0.02, 0.05):
        r = RULE.step_rule(10.0, 365.0, tol, marks)
        out["step_counts"][f"{tol:g}"] = {"n0": r["n0"], "f": r["f"], "n": r["n_steps"], "expected": exp[f"{tol:g}"],
                                          "equal": r["n_steps"] == exp[f"{tol:g}"]}
    # item 1 (equal) and item 2 (refined) through aquitard_rule; item 5 (n0 and f) through step_rule
    it = {}
    for key, (tc, tm, pr) in {"1.tc100_tmin1": (100, 1, 25), "1.tc100_tmin30": (100, 30, 5), "1.tc910.6_tmin1": (910.6, 1, 75),
                              "1.tc910.6_tmin30": (910.6, 30, 14), "1.tc422.5y_tmin1y": (422.5, 1, 51),
                              "1.tc422.5y_tmin25y": (422.5, 25, 11), "1.tc422.5y_tmin30d": (422.5 * 365, 30, 178)}.items():
        # b' = 1 m, K' = 1 m/d, S'_s = t_c 1/m
        a = RULE.aquitard_rule(1.0, tc, 1.0, tm, 0.01, C0, "equal")
        it[key] = {"M": a["sublayers"], "expected": pr, "equal": a["sublayers"] == pr}
    for key, (tc, tm, pr) in {"2.tc910.6_tmin1": (910.6, 1, 24), "2.tc422.5y_tmin30d": (422.5 * 365, 30, 30)}.items():
        a = RULE.aquitard_rule(1.0, tc, 1.0, tm, 0.01, C0, "refined")
        it[key] = {"M": a["sublayers"], "expected": pr, "equal": a["sublayers"] == pr}
    ex4 = F.FCFG["C"]["c1"]["items"]["2"]["expected"]["table4_third"]
    for tol in ("0.005", "0.01", "0.02", "0.05"):
        for th, pr in zip(ex4["tmin_over_tc"], ex4[tol]):
            a = RULE.aquitard_rule(1.0, 1.0 / th, 1.0, 1.0, float(tol), C0, "refined")
            it[f"2.table4_tol{tol}_theta{th:g}"] = {"M": a["sublayers"], "expected": pr, "equal": a["sublayers"] == pr}
    for tol, (n0, f) in ((0.005, (101, 1.02)), (0.01, (51, 1.04)), (0.02, (26, 1.08)), (0.05, (11, 1.2))):
        r = RULE.step_rule(10.0, 365.0, tol, marks)
        it[f"5.pair_tol{tol:g}"] = {"n0": r["n0"], "f": r["f"], "expected": [n0, f], "equal": (r["n0"], r["f"]) == (n0, f)}
    a = RULE.aquitard_rule(1.0, 1.0, 1.0, 1.0, 0.01, C0, "refined")
    it["3.refined_1pct_proved_estimate_pct"] = {"value": 100 * a["proved_estimate"], "expected": 23.3,
                                                "equal": round(100 * a["proved_estimate"], 1) == 23.3}
    out["items"] = it
    out["passed"] = all(v["equal"] for v in out["step_counts"].values()) and all(v["equal"] for v in it.values())
    return out


# ------------------------------------------------------------------ c2
def c2():
    C = N4.rule_constant()
    R = N4.rows()
    both = [r for r in R if r["kz_rcs_rating"] in N4.GOOD and r["ss_rcs_rating"] in N4.GOOD]
    no_ocala = [r for r in both if r["table4_column"] != "Ocala"]
    main = N4.summary(no_ocala, C, "ss_table4_per_ft")
    site = N4.summary(no_ocala, C, "ss_per_ft")
    no_lake = [r for r in no_ocala if "Lakeland" not in r["site"]]
    lake = N4.summary(no_lake, C, "ss_table4_per_ft")
    romp22 = [d for d in site["layers"] if d["site"] == "ROMP 22" and d["unit"] == "Middle"]
    out = {"C": C, "layers_without_ocala_table4_ss": main, "same_with_site_table_ss": site,
           "without_lakeland_table4_ss": lake, "ROMP22_Middle_site_table": romp22,
           "M_pairs_table4": sorted([(d["M_t_min_1_d"], d["M_t_min_30_d"]) for d in main["layers"]]),
           "expected": F.FCFG["C"]["c2"]["expected"]}
    num("c2.n_layers", main["n"], "9", "int")
    num("c2.t_c_min_d", main["t_c_min_d"], "0.0194")
    num("c2.t_c_median_d", main["t_c_median_d"], "1.749")
    num("c2.t_c_max_d", main["t_c_max_d"], "571")
    num("c2.without_lakeland_t_c_min_d", lake["t_c_min_d"], "0.022")
    big = max(main["layers"], key=lambda d: d["t_c_d"])
    num("c2.largest_layer_M_tmin1", big["M_t_min_1_d"], "60", "int")
    num("c2.largest_layer_M_tmin30", big["M_t_min_30_d"], "11", "int")
    rest = [d for d in main["layers"] if d is not big]
    out["other_eight_M_tmin1_range"] = [min(d["M_t_min_1_d"] for d in rest), max(d["M_t_min_1_d"] for d in rest)]
    out["other_eight_M_tmin30"] = sorted({d["M_t_min_30_d"] for d in rest})
    if romp22:
        num("c2.ROMP22_Middle_site_M_tmin1", romp22[0]["M_t_min_1_d"], "38", "int")
        num("c2.ROMP22_Middle_site_M_tmin30", romp22[0]["M_t_min_30_d"], "7", "int")
    return out


def main(repro=False):
    run = F.Run(__file__, NAME, extra=[F.ROOT / "tools" / "rule.py", Path(N4.__file__), N4.CSV], repro=repro)
    ITEMS.clear()
    item1()
    item2()
    item3()
    item4()
    item5()
    item6()
    fl = c2()
    rl = l35()
    c1_items = [i for i in ITEMS if not i["key"].startswith("c2.")]
    bad = [i for i in c1_items if i["equal"] is False]
    res = {"items": ITEMS, "c2_florida": fl, "L35_rule_py": rl,
           "L34": {"n": len(c1_items), "n_equal": sum(1 for i in c1_items if i["equal"]), "not_equal": bad,
                   "passed": not bad},
           "L35": {"passed": rl["passed"]},
           "c2_not_equal": [i for i in ITEMS if i["key"].startswith("c2.") and i["equal"] is False]}
    run.log(f"L34: {res['L34']['n_equal']}/{res['L34']['n']} equal; not equal {[(i['key'], i['value'], i['printed']) for i in bad]}")
    run.log(f"L35: {rl['passed']}; c2 not equal {[(i['key'], i['value'], i['printed']) for i in res['c2_not_equal']]}")
    run.save(res, workers_used=1)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
