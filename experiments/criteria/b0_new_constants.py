"""b0: the two proved constants with the sharper step of the proof (the criteria stage, 0.6), and the largest values of
the bounds stage re-assessed with them.

C1 = 1/(12 cos(phi0/2) |cos phi0|) (B1, instead of 0.4419), C2 = (1/(pi cos^2 phi0)) [W1/(30 sin phi0) +
W/(36 cos(phi0/2))] (B2, instead of 0.529), phi0 = 0.65 pi, W1 = pi/(2 cos(phi0/2)), W from b1.json.
Values: bounds-stage JSONs only (b3, b3_confirm40, b3_recheck, b4); configs/bounds.json and the bounds-stage results are
not changed. A 40-digit value replaces the double value wherever the bounds stage has one (flagged points, accepted points
above the hypothesis or bound, refined points above B2); a 40-digit group maximum rejected at 60 digits is replaced
as in the bounds stage (next 40-digit value). B4: |full| / (C1 eps/t + c_tau) from the raw rows of b4 part 2.

Usage: python experiments/criteria/b0_new_constants.py [--repro]
"""
import argparse
import json
import math

import criteria_common as K

CFG = K.CFG["b0_new_constants"]
BND = K.C15.CFG["bounds"]
VT = 1 + BND["violation_tolerance_rel"]
REJECT_REL = 1e-6          # the bounds stage: 40-digit group maxima rejected when |40 - 60| / 60 > 1e-6


def load(key):
    return json.loads((K.ROOT / CFG["sources"][key]).read_text(encoding="utf-8"))["results"]


def constants(b1):
    phi0 = CFG["phi0_over_pi"] * math.pi
    psi0 = phi0 / 2
    W = float(b1["constants"]["W"])
    W1 = math.pi / (2 * math.cos(psi0))
    C1 = 1.0 / (12 * math.cos(psi0) * abs(math.cos(phi0)))
    C2 = (1.0 / (math.pi * math.cos(phi0) ** 2)) * (W1 / (30 * math.sin(phi0)) + W / (36 * math.cos(psi0)))
    out = dict(phi0_over_pi=CFG["phi0_over_pi"], cos_psi0=math.cos(psi0), cos_phi0=math.cos(phi0),
               sin_phi0=math.sin(phi0), W=W, W1=W1, C1=C1, C2=C2, C1_old=BND["B1"]["C1"], C2_old=BND["B2"]["C2"],
               C1_over_old=C1 / BND["B1"]["C1"], C2_over_old=C2 / BND["B2"]["C2"])
    exp = K.CFG["expected"]["b0"]
    out["expected"] = exp
    out["rel_diff_expected"] = {k: abs(out[k] - exp[k]) / exp[k] for k in ("C1", "C2", "W1")}
    return out


def pkey(p):
    return json.dumps(p, sort_keys=True) if isinstance(p, dict) else None


def group_e_r(case, gk, g3, g40, rec, Cnew):
    """Tasks 1 and 2: every value of the group with its source; 40-digit where it exists."""
    vals = []                        # (value, source, digits)
    p40 = set()
    n_rep = 0                        # 40-digit values that replace a double value of the same point
    for i, cv in enumerate(g3.get("confirmed_values", [])):
        v = cv.get("value_40")
        if v is None:
            continue
        vals.append((float(v), f"b3:cases.{case}.{gk}.confirmed_values[{i}].value_40", 40))
        n_rep += 1                   # flagged (random phase) or refined point: double not used
        if pkey(cv.get("point")):
            p40.add(pkey(cv["point"]))
    for i, nv in enumerate(g40.get("new", [])):
        vals.append((float(nv["value_40"]), f"b3_confirm40:cases.{case}.{gk}.new[{i}].value_40", 40))
        n_rep += 1
        p40.add(pkey(nv["point"]))
    if rec is not None:
        for i, pt in enumerate(rec["points"]):
            vals.append((float(pt["value_40"]), f"b3_recheck:cases.{case}.{gk}.points[{i}].value_40", 40))
            n_rep += 1
    # group maximum of the bounds stage (40 digits, checked at 60 digits)
    m40, m60 = float(g40["max_40_all"]), g40.get("dps60_n48")
    rejected = None
    if m60 is not None and abs(m40 - m60) / abs(m60) > REJECT_REL:
        rejected = dict(value_40=m40, value_60=float(m60), rel_diff=abs(m40 - m60) / abs(m60),
                        ratio_40_to_new=m40 / Cnew, key=f"b3_confirm40:cases.{case}.{gk}.max_40_all")
        vals = [x for x in vals if x[0] != m40]
        vals.append((float(m60), f"b3_confirm40:cases.{case}.{gk}.dps60_n48", 60))
    # accepted double values without a 40-digit value (top 10 of the random phase)
    n_dbl = 0
    for i, tr in enumerate(g3.get("top_random", [])):
        if pkey(tr["point"]) in p40:
            continue
        vals.append((float(tr["value"]), f"b3:cases.{case}.{gk}.top_random[{i}].value", 15))
        n_dbl += 1
    # refined (Nelder-Mead) double value: used only if not flagged, not above the old bound and not confirmed
    ref = g3.get("max_double_refined")
    ref_used = False
    if ref is not None and not g3.get("refined_rounding") and ref <= g3["bound"] * VT and \
            pkey(g3.get("refined_point")) not in p40:
        vals.append((float(ref), f"b3:cases.{case}.{gk}.max_double_refined", 15))
        ref_used = True
    return vals, n_rep, n_dbl, ref_used, rejected


def group_task3(case, gk, g3):
    vals, n_rep = [], 0
    for i, cv in enumerate(g3.get("confirmed_values", [])):
        vals.append((float(cv["value_40"]), f"b3:cases.{case}.{gk}.confirmed_values[{i}].value_40", 40))
        n_rep += 1
    for i, cv in enumerate(g3.get("flagged_confirmed", [])):
        vals.append((float(cv["value_40"]), f"b3:cases.{case}.{gk}.flagged_confirmed[{i}].value_40", 40))
        n_rep += 1
    ref = g3.get("max_double_refined")
    if ref is not None and abs(ref - g3.get("refined_v24", ref)) * 1.0 <= K.C15.CORE["rounding"]["threshold"]:
        vals.append((float(ref), f"b3:cases.{case}.{gk}.max_double_refined", 15))
    return vals, n_rep


def assess_b3(b3, b40, rec, cs):
    rows, groups = [], {}
    tot = dict(n_flagged=0, n_discarded=0, n_40_used=0, n_double_used=0, n_double_above_old_bound=0,
               n_double_above_old_bound_with_40=0, violations_new=0)
    rejected = []
    for case, G in b3["cases"].items():
        for gk, g3 in G.items():
            task = gk.split("|")[0]
            if task == "task4":
                continue
            q = "R" if task == "task2" else "E"
            Cnew, Cold = (cs["C2"], cs["C2_old"]) if q == "R" else (cs["C1"], cs["C1_old"])
            if task == "task3":
                vals, n_rep = group_task3(case, gk, g3)
                n_dbl, ref_used, rej = 0, len(vals) > n_rep, None
                bounds_stage = float(g3["max_confirmed"])
                bounds_stage_key = f"b3:cases.{case}.{gk}.max_confirmed"
                above_old = int(g3.get("violations_bound", 0))
                above_old_40 = above_old if g3.get("bound_violated_confirmed") is False else 0
            else:
                g40 = b40["cases"][case][gk]
                rg = rec["cases"].get(case, {}).get(gk)
                vals, n_rep, n_dbl, ref_used, rej = group_e_r(case, gk, g3, g40, rg, Cnew)
                bounds_stage = float(g40["max_40_all"]) if rej is None else max(v for v, _, d in vals if d == 40)
                bounds_stage_key = f"b3_confirm40:cases.{case}.{gk}.max_40_all" if rej is None else \
                    "next 40-digit value (the bounds stage rule)"
                above_old = int(g40.get("refined_above_bound_b3", 0)) + int(g40.get("n_accepted_above_bound", 0))
                above_old_40 = int(g40.get("refined_above_bound_confirmed_b3", 0)) + \
                    int(g40.get("n_accepted_above_bound", 0)) + (int(rg["n_refined_above_bound_double"]) if rg else 0)
                if rej is not None:
                    rejected.append(dict(case=case, group=gk, **rej))
            vmax, src, dig = max(vals, key=lambda x: x[0])
            viol = sum(v > Cnew * VT for v, _, _ in vals)
            rec_g = dict(case=case, group=gk, quantity=q, C_new=Cnew, C_old=Cold, largest=vmax, largest_source=src,
                         largest_digits=dig, bounds_stage_max=bounds_stage, bounds_stage_key=bounds_stage_key,
                         ratio_new=vmax / Cnew, ratio_old=vmax / Cold, n_values=len(vals), n_40_used=n_rep,
                         n_double_used=n_dbl + int(ref_used), n_flagged=int(g3.get("n_flagged", 0)),
                         n_discarded=int(g3.get("n_discarded", 0)), n_double_above_old_bound=above_old,
                         n_double_above_old_bound_with_40=min(above_old, above_old_40), violations_new=int(viol))
            groups[f"{case}|{gk}"] = rec_g
            rows.append(dict(part="b3", **{k: v for k, v in rec_g.items()}))
            for k in tot:
                tot[k] += rec_g[k]
    summ = {}
    for q in ("E", "R"):
        gs = [g for g in groups.values() if g["quantity"] == q]
        w = max(gs, key=lambda g: g["ratio_new"])
        summ[q] = dict(n_groups=len(gs), largest=w["largest"], largest_where=f"{w['case']}|{w['group']}",
                       largest_source=w["largest_source"], C_new=w["C_new"], ratio_new=w["ratio_new"],
                       violations_new=sum(g["violations_new"] for g in gs),
                       largest_by_group_pumped=max(g["largest"] for g in gs if g["group"].endswith("pumped")),
                       largest_by_group_other=max((g["largest"] for g in gs if g["group"].endswith("other")),
                                                  default=None))
    return groups, summ, tot, rejected, rows


def assess_b4(b4, cs):
    rows4 = b4["part2"]["rows"]
    out, rows = {}, []
    C1, C1o = cs["C1"], cs["C1_old"]
    chk = 0.0
    for grp in ("pumped", "other"):
        R = [r for r in rows4 if r["group"] == grp]
        res = [r for r in R if r["resolved"]]
        best, bval, viol = None, -1.0, 0
        for r in res:
            old = C1o * r["eps_over_t"] + r["c_tau"]
            chk = max(chk, abs(old - r["B4_bound"]) / r["B4_bound"], abs(abs(r["full"]) / old - r["ratio_B4"]))
            new = C1 * r["eps_over_t"] + r["c_tau"]
            ratio = abs(r["full"]) / new
            viol += ratio > VT
            if ratio > bval:
                bval, best = ratio, r
        out[grp] = dict(n_rows=len(R), n_resolved=len(res), n_not_resolved=len(R) - len(res),
                        max_ratio_new=bval, max_ratio_old=b4["part2"]["summary"][grp]["max_ratio_B4"],
                        violations_new=int(viol),
                        worst=dict(system=best["system"], M=best["M"], n=best["n"], f=best["f"], r=best["r"],
                                   full=best["full"], c_tau=best["c_tau"], eps_over_t=best["eps_over_t"],
                                   share_C1_term=C1 * best["eps_over_t"] / (C1 * best["eps_over_t"] + best["c_tau"])))
        rows.append(dict(part="b4", case="b4", group=grp, quantity="B4", C_new=C1, C_old=C1o, largest=bval,
                         ratio_new=bval, ratio_old=out[grp]["max_ratio_old"], violations_new=int(viol)))
    out["check_old_bound_and_ratio_max_rel"] = chk
    out["source"] = "b4:part2.rows (full, c_tau, eps_over_t, resolved); rows with resolved = false not taken"
    return out, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    src = [K.ROOT / v for v in CFG["sources"].values()]
    run = K.Run(__file__, "b0_new_constants", extra=src)
    b1, b3, b40, rec, b4 = load("b1"), load("b3"), load("b3_confirm40"), load("b3_recheck"), load("b4")
    cs = constants(b1)
    run.log(f"C1 = {cs['C1']:.6f} [{cs['expected']['C1']}], C2 = {cs['C2']:.6f} [{cs['expected']['C2']}], "
            f"W1 = {cs['W1']:.5f} [{cs['expected']['W1']}]")
    groups, summ, tot, rejected, rows = assess_b3(b3, b40, rec, cs)
    for q, s in summ.items():
        run.log(f"{q}: largest {s['largest']:.6g} at {s['largest_where']} -> ratio to new constant "
                f"{s['ratio_new']:.4f}; violations {s['violations_new']}")
    run.log(f"counts: {tot}")
    b4r, rows4 = assess_b4(b4, cs)
    for g in ("pumped", "other"):
        run.log(f"B4 {g}: max ratio new {b4r[g]['max_ratio_new']:.6f} (old {b4r[g]['max_ratio_old']:.6f}), "
                f"violations {b4r[g]['violations_new']}, not resolved {b4r[g]['n_not_resolved']}")
    run.log(f"B4 formula check (old bound, old ratio) max rel diff {b4r['check_old_bound_and_ratio_max_rel']:.2e}")
    viol = sum(s["violations_new"] for s in summ.values()) + sum(b4r[g]["violations_new"] for g in ("pumped", "other"))
    res = dict(constants=cs, b3_groups=groups, b3_summary=summ, b3_counts=tot, rejected_at_60_digits=rejected,
               b4=b4r, violations_total=int(viol), passed=viol == 0,
               rule="violation: value > C_new (1 + 1e-9); 40-digit values replace double values where the bounds stage "
                    "has them; flagged points discarded in the bounds stage have no value (counted in n_discarded)")
    run.log(f"violations with the new constants: {viol} -> {'passed' if viol == 0 else 'NOT PASSED'}")
    run.save(res, rows + rows4, suffix="_repro" if a.repro else "", workers=1)
    if a.repro:
        cmp = K.compare(K.OUT / "b0_new_constants.json", K.OUT / "b0_new_constants_repro.json")
        run.log(f"repro comparison: {cmp}")


if __name__ == "__main__":
    main()
