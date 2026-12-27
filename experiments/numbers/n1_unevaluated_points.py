"""n1: points of A1 (the criteria stage) that were not computed in 40 digits (configs/numbers.json n1_unevaluated_points).

The double pass of A1 is repeated with its own functions (sample_main, chunk_task: same seed, same chunks, same
point order), the ill-conditioned and the flagged well-conditioned points are found, and the points already computed
in 40 digits are taken from results/criteria/a1_no_storage.json (mp_points). Then in 40 digits (A1.mp_values):
(1) every remaining ill-conditioned point [4208]; (2) a stratified sample of the 86383 discarded flagged points:
cells j (3) x pair q (10), n_h = max(100, ceil(3000 W_h)) points per cell (all if fewer), numpy.random.default_rng(19011).
For every point the double values (24 and 28 nodes) are written next to the 40-digit value. S1-S4 with the rounding
1e-12 (L24) and with the A1 rule 1e-7. The A1 files are read, never written.
Added after the result (the criteria stage, table counts do not change; this is a separate column next to them).
Usage: python experiments/numbers/n1_unevaluated_points.py [--repro]
  --repro: 400 of the 40-digit points of the main run (numpy.random.default_rng(19012)) again
"""
import sys
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ncommon as N  # noqa: E402
import numpy as np  # noqa: E402
import a1_no_storage as A1  # noqa: E402

X = N.X
NAME = "n1_unevaluated_points"
CFGN = N.NCFG["n1_unevaluated_points"]
A1JSON = X.ROOT / "results" / "criteria" / "a1_no_storage.json"
CHECKS = ("S1", "S2", "S3", "S4")
RK = {"S1": "r1", "S2": "r2", "S3": "r3", "S4": "r4"}


def flags(D, F, X_, jj, tol):
    old = A1.TOLV
    A1.TOLV = tol
    try:
        c = A1.checks_of(D[None, :], np.array([F]), X_, jj)
    finally:
        A1.TOLV = old
    return c


def point_task(args):
    """40-digit and double values of one point of the A1 sample."""
    seed, sid, q, j = args
    t0 = time.time()
    S = A1.sample_main(seed, A1.NS)
    X_, jj, cols = A1.points_of(S, np.array([sid]), np.array([q]), np.array([j]))
    D, F = A1.mp_values(X_, jj, cols)
    D28, _, F28 = A1.values(X_, jj, cols, A1.C.N_MAIN)
    D24, _, F24 = A1.values(X_, jj, cols, A1.C.N_CHECK)
    c12 = flags(D, F, X_, jj, 1e-12)
    c7 = flags(D, F, X_, jj, A1.TOLV)
    d28 = A1.checks_of(D28, F28, X_, jj)
    d24 = A1.checks_of(D24, F24, X_, jj)
    f = lambda c, k: (float(c[k][0]) if np.isfinite(c[k][0]) else None)  # noqa: E731
    out = {"sid": int(sid), "q": int(q), "j": int(j), "D_40": D.tolist(), "F_40": float(F),
           "D_28": D28[0].tolist(), "F_28": float(F28[0]), "D_24": D24[0].tolist(), "F_24": float(F24[0]),
           "i1": int(c12["i1"][0]), "i4": int(c12["i4"][0])}
    for k in ("r1", "r2", "r3", "r4"):
        out[k + "_40"] = f(c12, k)
        out[k + "_28"] = f(d28, k)
        out[k + "_24"] = f(d24, k)
    for k in ("v1", "v2", "v3", "v4"):
        out[k + "_1e-12"] = bool(c12[k][0])
        out[k + "_1e-7"] = bool(c7[k][0])
    out["wall_s"] = round(time.time() - t0, 2)
    return out


def double_pass(ex, run):
    seed = int(A1.SAMP["seed"])
    return A1.run_pass(ex, seed, np.arange(A1.NS), run)


def summarise(points, cls):
    sel = {k: v for k, v in points.items() if v["class"] == cls}
    out = {"n": len(sel)}
    if not sel:
        return out
    for nm in ("1e-12", "1e-7"):
        out[f"violations_{nm}"] = {c: sum(1 for v in sel.values() if v[f"v{c[1]}_{nm}"]) for c in CHECKS}
    vals = lambda k: [(v[k], i) for i, v in sel.items() if v[k] is not None]  # noqa: E731
    mn = min(vals("r1_40"))
    out["S1_min_D"] = {"value": mn[0], "index": mn[1], "aquifer_i": sel[mn[1]]["i1"] + 1, "j": sel[mn[1]]["j"] + 1}
    for c in ("S2", "S3", "S4"):
        mx = max(vals(RK[c] + "_40"))
        out[f"{c}_max"] = {"value": mx[0], "index": mx[1], "j": sel[mx[1]]["j"] + 1}
        if c == "S2":
            out["S2_max"]["one_minus_ratio"] = 1.0 - mx[0]
        if c == "S4":
            out["S4_max"]["aquifer_i"] = sel[mx[1]]["i4"] + 1
    dd = []
    for v in sel.values():
        for k in ("r2", "r3", "r4"):
            if v[k + "_40"] is not None and v[k + "_28"] is not None:
                dd.append(abs(v[k + "_40"] - v[k + "_28"]))
    out["max_abs_ratio_difference_double28_vs_40"] = max(dd) if dd else None
    return out


def main(repro=False):
    run = N.Run(__file__, NAME, extra=[Path(A1.__file__), A1JSON], repro=repro,
                seeds={"a1_sampling": int(A1.SAMP["seed"]), "strata": CFGN["flagged"]["seed"], "repro_subset": 19012})
    nw, info = N.workers(mem_per_process_mb=400)
    run.log(f"n1: workers {nw} {info}")
    seed = int(A1.SAMP["seed"])
    a1 = json.loads(A1JSON.read_text(encoding="utf-8"))["results"]
    if repro:
        main_res = json.loads((N.OUT / f"{NAME}.json").read_text(encoding="utf-8"))["results"]
        keys = sorted(main_res["points"], key=int)
        pick = sorted(np.random.default_rng(19012).choice(len(keys), size=min(400, len(keys)), replace=False).tolist())
        sub = [keys[i] for i in pick]
        with ProcessPoolExecutor(nw) as ex:
            vals = list(ex.map(point_task, [(seed, main_res["points"][k]["sid"], main_res["points"][k]["q"],
                                             main_res["points"][k]["j"]) for k in sub], chunksize=2))
        pts = {k: dict(v, **{"class": main_res["points"][k]["class"]}) for k, v in zip(sub, vals)}
        run.save({"points": pts}, workers_used=nw)
        return
    with ProcessPoolExecutor(nw) as ex:
        t0 = time.time()
        P = double_pass(ex, run)
        run.log(f"double pass repeated: {len(P['j'])} points ({time.time() - t0:.0f} s)")
        npts = len(P["j"])
        ill = P["ill"]
        flag = P["flag"] & ~P["ill"]
        done = {int(m["index"]) for m in a1["mp_points"]}
        # consistency with A1
        chk = {"n_points": [npts, a1["counts"]["n_points"]], "n_ill": [int(ill.sum()), a1["counts"]["n_ill"]],
               "n_flagged": [int(flag.sum()), a1["counts"]["n_flagged"]]}
        for m in a1["mp_points"][:50]:
            i = int(m["index"])
            assert (int(P["sid"][i]), int(P["q"][i]), int(P["j"][i])) == (m["sid"], m["q"], m["j"]), "point order differs from A1"
        ill_rem = [int(i) for i in np.flatnonzero(ill) if int(i) not in done]
        fl_disc = np.array([int(i) for i in np.flatnonzero(flag) if int(i) not in done])
        chk["ill_not_evaluated"] = [len(ill_rem), a1["counts"]["n_ill_not_evaluated"]]
        chk["flagged_discarded"] = [int(len(fl_disc)), a1["counts"]["n_flagged_discarded"]]
        run.log(f"consistency with A1: {chk}")
        assert all(a == b for a, b in chk.values()), "the repeated double pass differs from A1"
        # strata of the discarded flagged points
        rng = np.random.default_rng(CFGN["flagged"]["seed"])
        cells, sample = [], []
        tot = len(fl_disc)
        for jj in range(3):
            for qq in range(A1.NP):
                idx = fl_disc[(P["j"][fl_disc] == jj) & (P["q"][fl_disc] == qq)]
                Wh = len(idx) / tot
                nh = min(len(idx), max(100, int(math.ceil(3000 * Wh)))) if len(idx) else 0
                pick = np.sort(rng.choice(idx, size=nh, replace=False)) if nh < len(idx) else np.sort(idx)
                sample += pick.tolist()
                cells.append({"j": jj + 1, "q": qq, "n_discarded": int(len(idx)), "W_h": Wh, "n_h": int(nh)})
        run.log(f"40 digits: {len(ill_rem)} ill-conditioned + {len(sample)} flagged (stratified)")
        jobs = [(i, "ill") for i in ill_rem] + [(int(i), "flagged") for i in sample]
        t0 = time.time()
        pts = {}
        for (i, cls), v in zip(jobs, ex.map(point_task, [(seed, int(P["sid"][i]), int(P["q"][i]), int(P["j"][i]))
                                                          for i, _ in jobs], chunksize=4)):
            pts[str(i)] = dict(v, **{"class": cls, "double_flag_dif": float(P["dif"][i]), "eig_ratio": float(P["eig"][i]),
                                     "smin": float(P["smin"][i])})
            if len(pts) % 500 == 0:
                run.log(f"   40-digit: {len(pts)}/{len(jobs)} ({time.time() - t0:.0f} s)")
        run.log(f"40-digit evaluation done ({time.time() - t0:.0f} s)")
    # violations per cell and bound
    for c in cells:
        sel = [v for v in pts.values() if v["class"] == "flagged" and v["j"] + 1 == c["j"] and v["q"] == c["q"]]
        c["violations_1e-12"] = sum(1 for v in sel if any(v[f"v{k}_1e-12"] for k in "1234"))
        c["bound_95_share"] = 3.0 / c["n_h"] if c["n_h"] else None
    nviol = sum(c["violations_1e-12"] for c in cells)
    cls_bound = max(3.0 * c["W_h"] / c["n_h"] for c in cells if c["n_h"]) if nviol == 0 else None
    S_ill, S_fl = summarise(pts, "ill"), summarise(pts, "flagged")
    v_all = sum(sum(s.get("violations_1e-12", {}).values()) for s in (S_ill, S_fl))
    # pair of 0.3004 in A1 (Nelder-Mead end point of S4)
    nm4 = a1["nelder_mead"]["S4"]
    wc = [i for i in nm4["top"] if not P["ill"][i]]
    ends = [c for c in nm4["confirmed"] if c["what"] == "end" and c.get("r4") is not None]
    b = max(ends, key=lambda c: c["r4"])
    pair = {"value": b["r4"], "observation_aquifer_i": int(b["i4"]) + 1, "pumped_aquifer_j": int(P["j"][wc[b["index"]]]) + 1,
            "start_point_index": int(wc[b["index"]]), "system": int(P["sid"][wc[b["index"]]]), "pair_q": int(P["q"][wc[b["index"]]])}
    combined = {"accepted_double": {"A1": a1["counts"]["n_accepted"], "n1": 0},
                "ill_conditioned": {"total": a1["counts"]["n_ill"], "A1_40_digits": a1["counts"]["n_ill_40"],
                                    "n1_40_digits": len(ill_rem), "not_computed_after_n1": a1["counts"]["n_ill"] - a1["counts"]["n_ill_40"] - len(ill_rem)},
                "flagged_well_conditioned": {"total": a1["counts"]["n_flagged"], "A1_40_digits": a1["counts"]["n_flagged_40"],
                                             "n1_40_digits_sample": len(sample),
                                             "not_computed_after_n1": a1["counts"]["n_flagged_discarded"] - len(sample)},
                "accepted_with_double_violation_40": {"A1": a1["counts"]["n_violation_40"]}}
    res = {"consistency_with_A1": chk, "ill": S_ill, "flagged": S_fl, "cells": cells, "combined_table": combined,
           "flagged_bound_95_class": cls_bound, "S4_0.3004_pair_in_A1": pair,
           "L24": {"violations_1e-12": v_all, "threshold": "0", "passed": v_all == 0,
                   "violations_1e-7": sum(sum(s.get("violations_1e-7", {}).values()) for s in (S_ill, S_fl))},
           "min_D_vs_A1_expected": {"n1_ill": S_ill.get("S1_min_D", {}).get("value"), "n1_flagged": S_fl.get("S1_min_D", {}).get("value"),
                                    "expected": -2e-9},
           "A1_stats": {k: a1["stats"][k]["best"] for k in CHECKS},
           "points": pts}
    run.log(f"L24: {res['L24']}; ill {S_ill}; flagged {S_fl}; class bound {cls_bound}; pair {pair}")
    run.save(res, workers_used=nw)
    if not res["L24"]["passed"]:
        run.log("STOP: L24 not passed (configs/numbers.json stop_rules)")


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
