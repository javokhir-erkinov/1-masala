"""n4: confining units of Yobbi and Halford (2006), USGS SIR 2005-5201 (configs/numbers.json n4_florida).

Input: results/numbers/n4_florida.csv, typed by eye from the page images in results/numbers/florida/ (site
confining-unit tables, unnumbered, pages 16-67; thickness b' from Table 4, p. 69). Specific storage is per foot (the
site tables write d^-1 in the header; Table 4 writes 10^-6/ft).
Derived: layers with both K' and S'_s rated fair or high; t_c = b'^2 S'_s/K' (d, b' in ft, K' in ft/d, S'_s in 1/ft);
smallest, median, largest; M = ceil(sqrt(C/(tol theta_min))), theta_min = t_min/t_c, C = 0.0613 (configs/bounds.json
b5.part2), tol = 1 %, t_min = 1 and 30 d. Layers whose K' or S'_s rating is "assigned" are listed, not counted.
Checks: leakance = K'/b' against the printed leakance; site table against Table 4 (K', leakance, S'_s).
Variants added after the main count was seen (marked so in the JSON): without the Ocala Limestone rows; S'_s from
Table 4 instead of the site table.
Usage: python experiments/numbers/n4_florida.py [--repro]
"""
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ncommon as N  # noqa: E402
import numpy as np  # noqa: E402

X = N.X
NAME = "n4_florida"
CSV = N.ROOT / N.NCFG["n4_florida"]["file"]
GOOD = ("fair", "high")
TOL = 0.01
T_MIN = (1.0, 30.0)


def rule_constant():
    import json
    b = json.loads((N.ROOT / "configs" / "bounds.json").read_text(encoding="utf-8"))
    return float(b["b5"]["part2"]["C_values"]["computed"])


def rows():
    with open(CSV, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def t_c(b, ss, k):
    return b * b * ss / k


def M_rule(C, tc, tmin):
    return int(math.ceil(math.sqrt(C / (TOL * (tmin / tc)))))


def summary(sel, C, ss_key):
    tcs = [t_c(float(r["thickness_ft"]), float(r[ss_key]), float(r["kz_ft_per_d"])) for r in sel]
    lay = [{"site": r["site"], "unit": r["unit"], "t_c_d": tc,
            "M_t_min_1_d": M_rule(C, tc, T_MIN[0]), "M_t_min_30_d": M_rule(C, tc, T_MIN[1])}
           for r, tc in zip(sel, tcs)]
    lay.sort(key=lambda d: d["t_c_d"])
    return {"n": len(sel), "t_c_min_d": float(min(tcs)) if tcs else None,
            "t_c_median_d": float(np.median(tcs)) if tcs else None, "t_c_max_d": float(max(tcs)) if tcs else None,
            "layers": lay}


def main(repro=False):
    run = N.Run(__file__, NAME, extra=[CSV, N.ROOT / "configs" / "bounds.json"], repro=repro)
    C = rule_constant()
    R = rows()
    checks, both, listed = [], [], []
    for r in R:
        k, b, lk = float(r["kz_ft_per_d"]), float(r["thickness_ft"]), float(r["leakance_ft_per_d_per_ft"])
        rec = {"site": r["site"], "unit": r["unit"], "printed_page": int(r["printed_page"]),
               "leakance_from_K_over_b": k / b, "leakance_printed": lk,
               "leakance_rel_diff": abs(k / b - lk) / lk,
               "table4_kz_equal": float(r["kz_table4_ft_per_d"]) == k,
               "table4_leakance_equal": float(r["leakance_table4"]) == lk,
               "table4_ss_ratio_site_over_table4": float(r["ss_per_ft"]) / float(r["ss_table4_per_ft"])}
        checks.append(rec)
        kr, sr = r["kz_rcs_rating"], r["ss_rcs_rating"]
        if kr == "assigned" or sr == "assigned":
            listed.append({"site": r["site"], "unit": r["unit"], "kz_rating": kr, "ss_rating": sr})
        elif kr in GOOD and sr in GOOD:
            both.append(r)
    main_sum = summary(both, C, "ss_per_ft")
    no_ocala = [r for r in both if r["table4_column"] != "Ocala"]
    res = {"C": C, "tol": TOL, "t_min_d": list(T_MIN), "n_rows": len(R), "n_sites": len({r["site"] for r in R}),
           "main_site_tables": main_sum,
           "not_counted_assigned_rating": listed,
           "rows_rating_low": [{"site": r["site"], "unit": r["unit"], "kz_rating": r["kz_rcs_rating"],
                                "ss_rating": r["ss_rcs_rating"]} for r in R
                               if r not in both and r["kz_rcs_rating"] != "assigned" and r["ss_rcs_rating"] != "assigned"],
           "checks": {"rows": checks,
                      "leakance_K_over_b_max_rel_diff": max(c["leakance_rel_diff"] for c in checks),
                      "leakance_rows_rel_diff_above_0_1": [c for c in checks if c["leakance_rel_diff"] > 0.1],
                      "table4_kz_all_equal": all(c["table4_kz_equal"] for c in checks),
                      "table4_leakance_unequal": [c for c in checks if not c["table4_leakance_equal"]],
                      "table4_ss_unequal_ratio_outside_0_9_1_15":
                          [c for c in checks if not 0.9 <= c["table4_ss_ratio_site_over_table4"] <= 1.15]},
           "variants_added_after_main_count": {
               "without_ocala": summary(no_ocala, C, "ss_per_ft"),
               "ss_from_table4": summary(both, C, "ss_table4_per_ft"),
               "ss_from_table4_without_ocala": summary(no_ocala, C, "ss_table4_per_ft")},
           "expected": N.NCFG["n4_florida"]["expected"]}
    m = main_sum
    run.log(f"n4: {m['n']} layers; t_c min {m['t_c_min_d']:.4g}, median {m['t_c_median_d']:.4g}, "
            f"max {m['t_c_max_d']:.4g} d; not counted (assigned) {len(listed)}")
    run.save(res, workers_used=1)      # no csv output: results/numbers/n4_florida.csv is the typed input


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
