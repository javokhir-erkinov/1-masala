"""Table 8 and the values in parentheses of Table 9: errors in per cent of U_ij formed with the sum of the four
discharges of a problem, from the stored errors in the unit of a single well of 2500 m3/d.

    value (sum unit) = value (single-well unit) x 2500 / sum(Q) of the problem

sum(Q): group A from results/final/rates_group1.json, group B four wells of configs/example.json (seeds of
configs/final.json B.group2), group C from results/closing/rates_group3.json, the four wells of the fourth field
(Table 9, row 6) from configs/example.json C2b. Errors: results/check/group_reference.json (largest_pct_U of every
problem) and results/numbers/r1_reference_c.json (C2b). No model is run.

Printing of the cells: a range 'a to b' with two decimals; when the smallest value of a group is below 0.005 the cell
is 'below c', c = the largest value rounded up to two decimals (three decimals when it is below 0.001).

Usage: python scripts/sum_of_discharges.py      -> prints the cells, writes results/check/sum_of_discharges.json
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
F_GR = "results/check/group_reference.json"
F_R1 = "results/final/rates_group1.json"
F_R3 = "results/closing/rates_group3.json"
F_FINAL = "configs/final.json"
F_EX = "configs/example.json"
F_RC = "results/numbers/r1_reference_c.json"
OUT = ROOT / "results" / "check" / "sum_of_discharges.json"
GROUPS = {"A": "g1", "B": "g2", "C": "g3"}
ROWS = [("Rules for 1% + 1%, 51 steps: total error", "rule_1_1"),
        ("the same, error of the steps alone", "steps_only_51"),
        ("Two runs (51, 101 steps), extrapolated by (34): total error", "s_star_total"),
        ("the same, error of the steps alone", "s_star_steps_only"),
        ("Three runs, (34) with 101 and 200 steps: error of the steps alone", "s_star_2_steps_only")]


def load(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def ceil_dec(x, d):
    return math.ceil(x * 10 ** d - 1e-9) / 10 ** d


def cell(lo, hi):
    if lo < 0.005:
        d = 2 if hi >= 0.001 else 3
        return f"below {ceil_dec(hi, d):.{d}f}"
    return f"{lo:.2f} to {hi:.2f}"


def thousands(v):
    s = f"{v:.0f}"
    return s if v < 10000 else f"{s[:-3]} {s[-3:]}"


def compute():
    gr = load(F_GR)["results"]
    r1 = load(F_R1)["results"]["rates"]
    r3 = load(F_R3)["results"]["rates"]
    fin = load(F_FINAL)
    ex = load(F_EX)
    q_one = float(ex["example"]["wells"]["Q_m3_d"])
    n_wells = len(ex["example"]["wells"]["xy_m"])
    sum_q = {}
    for p in gr["problems"]:
        g, s = p.split("_s")
        if g == "g1":
            sum_q[p] = float(sum(r1[s]["Q_m3_d"]))
        elif g == "g2":
            assert int(s) in fin["B"]["group2"]["seeds"]
            sum_q[p] = q_one * n_wells
        else:
            sum_q[p] = float(sum(r3[s]["Q_m3_d"]))

    def single(p, q):
        return float(gr["problems"][p]["errors"][q]["largest_pct_U"])

    def summed(p, q):
        return single(p, q) * q_one / sum_q[p]

    members = {gn: [p for p in gr["problems"] if p.startswith(g + "_")] for gn, g in GROUPS.items()}
    values, table8 = {}, []
    for text, q in ROWS:
        row = {"quantity": text, "key": q}
        for gn, ps in members.items():
            vs = [summed(p, q) for p in ps]
            values[f"T8.{gn}.{q}"] = {"min": min(vs), "max": max(vs), "n": len(vs)}
            row[gn] = cell(min(vs), max(vs))
        table8.append(row)
    caption = f"{thousands(min(sum_q.values()))} to {thousands(max(sum_q.values()))} m3/d"

    # Table 9, rows 6 to 9 (single-well unit, sum unit in parentheses)
    rc = load(F_RC)["results"]["groups"]["C2b"]["variants"]
    q_c2b = float(sum(ex["C2b"]["Q_m3_d"]))
    row6 = {v: {"single": rc[v]["largest_pct_Um"], "sum": rc[v]["largest_pct_Um"] * q_one / q_c2b}
            for v in ("rule_1_1", "rule_1_05")}
    t9 = {"6": f"{row6['rule_1_1']['single']:.1f}; {row6['rule_1_05']['single']:.2f} "
               f"({row6['rule_1_1']['sum']:.2f}; {row6['rule_1_05']['sum']:.2f})"}
    for row, q, lim, dec in (("7", "rule_1_1", 2.0, 1), ("8", "rule_1_05", 1.5, 2)):
        a = {gn: max(single(p, q) for p in members[gn]) for gn in ("A", "C")}
        b = {gn: max(summed(p, q) for p in members[gn]) for gn in ("A", "C")}
        n = {gn: sum(single(p, q) > lim for p in members[gn]) for gn in ("A", "C")}
        values[f"T9.{row}"] = {"single_max": a, "sum_max": b, f"n_above_{lim:g}": n}
        t9[row] = f"up to {a['A']:.1f}; {a['C']:.1f} ({b['A']:.{dec}f}; {b['C']:.{dec}f}); problems above {lim:g}: " \
                  f"{n['A']} and {n['C']}"
    acc = sorted({w["problem"] for w in gr["accelerating_wells"]})
    s1 = [single(p, "s_star_steps_only") for p in acc]
    s2 = [summed(p, "s_star_steps_only") for p in acc]
    values["T9.9"] = {"problems": len(acc), "single_min": min(s1), "single_max": max(s1), "sum_max": max(s2),
                      "sum_n_above_0.1": sum(v > 0.1 for v in s2)}
    t9["9"] = f"{min(s1):.2f} to {max(s1):.2f} (up to {max(s2):.2f}, above 0.1 in {sum(v > 0.1 for v in s2)} " \
              f"problems); {len(acc)} problems"
    return {"sum_Q_m3_d": {p: v for p, v in sum_q.items()}, "table8_caption_sum_Q": caption, "table8": table8,
            "table9_rows_6_to_9": t9, "row6_C2b": row6, "values": values}


def main():
    res = compute()
    print("Table 8: sum of the four discharges", res["table8_caption_sum_Q"])
    print(f"{'quantity':66s} | {'A':14s} | {'B':14s} | {'C':14s}")
    for r in res["table8"]:
        print(f"{r['quantity']:66s} | {r['A']:14s} | {r['B']:14s} | {r['C']:14s}")
    print("Table 9 (single-well unit, sum unit in parentheses):")
    for k, v in res["table9_rows_6_to_9"].items():
        print(f"  row {k}: {v}")
    out = {"script": "scripts/sum_of_discharges.py", "inputs": [F_GR, F_R1, F_R3, F_FINAL, F_EX, F_RC],
           "rule": "value x 2500 / sum(Q)", "results": res}
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("written", OUT.relative_to(ROOT).as_posix())


if __name__ == "__main__":
    sys.exit(main())
