"""D: the points of A1 (the criteria stage) still not computed in 40 digits after n1 [83 236] (configs/final.json D).

Functions of experiments/numbers/n1_unevaluated_points.py (double_pass, point_task, summarise) are called; A1 and n1
files are read, never written. The list of points (flagged well-conditioned, not computed by A1 and not in the n1
sample) is made once from the repeated double pass and kept in results/final/cache/n1_rest/points.json; the points
are computed in blocks of 5000 (cache/n1_rest/block_<k>.json, written when the block is complete), so the run can
be stopped and resumed. IDLE_PRIORITY_CLASS, all free logical cores. Before the first block of every start one
point of n1 is computed again and compared with results/numbers/n1_unevaluated_points.json (< 1e-12).
Usage:
  python experiments/final/d_remaining_points.py --resume    (computes the missing blocks)
  python experiments/final/d_remaining_points.py --collect   (table of the 600 000 points from the finished blocks)
  python experiments/final/d_remaining_points.py --repro     (400 computed points, numpy.random.default_rng(20011))
"""
import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fcommon as F  # noqa: E402
import numpy as np  # noqa: E402
import n1_unevaluated_points as N1  # noqa: E402

X = F.X
A1 = N1.A1
NAME = "d_remaining_points"
DC = F.FCFG["D"]
BLOCK = int(DC["blocks"])
DIR = F.CACHE_DIR / "n1_rest"
N1JSON = X.ROOT / "results" / "numbers" / "n1_unevaluated_points.json"
EXPECTED_N = 83236


def idle():
    try:
        import psutil
        psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    except Exception:          # noqa: BLE001  (priority is a courtesy to other programs, not part of the result)
        pass


def task(args):
    return N1.point_task(args)


def point_list(ex, run):
    f = DIR / "points.json"
    if f.exists():
        return json.loads(f.read_text(encoding="utf-8"))
    seed = int(A1.SAMP["seed"])
    a1 = json.loads(N1.A1JSON.read_text(encoding="utf-8"))["results"]
    n1 = json.loads(N1JSON.read_text(encoding="utf-8"))["results"]
    t0 = time.time()
    P = N1.double_pass(ex, run)
    run.log(f"double pass repeated: {len(P['j'])} points ({time.time() - t0:.0f} s)")
    flag = P["flag"] & ~P["ill"]
    done = {int(m["index"]) for m in a1["mp_points"]} | {int(k) for k in n1["points"]}
    rest = [int(i) for i in np.flatnonzero(flag) if int(i) not in done]
    for k in list(n1["points"])[:50]:
        v = n1["points"][k]
        i = int(k)
        assert (int(P["sid"][i]), int(P["q"][i]), int(P["j"][i])) == (v["sid"], v["q"], v["j"]), "point order differs"
    pts = {"seed": seed, "n": len(rest), "expected": EXPECTED_N, "block": BLOCK,
           "points": [[i, int(P["sid"][i]), int(P["q"][i]), int(P["j"][i]), float(P["dif"][i]), float(P["eig"][i]),
                       float(P["smin"][i])] for i in rest]}
    DIR.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(pts), encoding="utf-8")
    tmp.replace(f)
    return pts


def control(run):
    """One n1 point again (first computation of the script), and memory of one process."""
    n1 = json.loads(N1JSON.read_text(encoding="utf-8"))["results"]["points"]
    k = sorted(n1, key=int)[0]
    v = n1[k]
    t0 = time.time()
    r = task((int(A1.SAMP["seed"]), v["sid"], v["q"], v["j"]))
    cmp = F.compare_obj({kk: v[kk] for kk in r}, json.loads(json.dumps(X.jsonable(r))))
    rel = float(cmp["max_rel_difference"])
    flags_equal = all(r[kk] == v[kk] for kk in r if isinstance(r[kk], bool))
    out = {"index": int(k), "max_rel_difference": rel, "flags_equal": flags_equal,
           "passed": rel < 1e-12 and flags_equal, "seconds": round(time.time() - t0, 2), "peak_mb": F.peak_mb()}
    run.log(f"control (n1 point {k}): {out}")
    return out


def resume():
    idle()
    run = F.Run(__file__, NAME, extra=[Path(N1.__file__), Path(A1.__file__), N1.A1JSON, N1JSON])
    c = control(run)
    if not c["passed"]:
        run.log("STOP: the n1 point was not repeated")
        return
    nw, info = F.workers_all(max(c["peak_mb"], 150.0))
    run.log(f"workers {nw} {info}")
    with ProcessPoolExecutor(nw, initializer=idle) as ex:
        L = point_list(ex, run)
        pts = L["points"]
        nb = (len(pts) + BLOCK - 1) // BLOCK
        run.log(f"{len(pts)} points (expected {EXPECTED_N}), {nb} blocks of {BLOCK}")
        for b in range(nb):
            f = DIR / f"block_{b}.json"
            if f.exists():
                continue
            t0 = time.time()
            sub = pts[b * BLOCK:(b + 1) * BLOCK]
            vals = list(ex.map(task, [(L["seed"], p[1], p[2], p[3]) for p in sub], chunksize=4))
            out = {str(p[0]): dict(v, **{"class": "flagged_rest", "double_flag_dif": p[4], "eig_ratio": p[5],
                                         "smin": p[6]}) for p, v in zip(sub, vals)}
            tmp = f.with_suffix(".tmp")
            tmp.write_text(json.dumps({"block": b, "n": len(out), "seconds": round(time.time() - t0, 1),
                                       "workers": nw, "points": out}), encoding="utf-8")
            tmp.replace(f)
            run.log(f"block {b + 1}/{nb} done ({len(out)} points, {time.time() - t0:.0f} s)")
    run.log("all blocks done; next: --collect")


def blocks():
    L = json.loads((DIR / "points.json").read_text(encoding="utf-8"))
    nb = (L["n"] + BLOCK - 1) // BLOCK
    got = {}
    done = []
    for b in range(nb):
        f = DIR / f"block_{b}.json"
        if f.exists():
            got.update(json.loads(f.read_text(encoding="utf-8"))["points"])
            done.append(b)
    return L, nb, done, got


def collect():
    run = F.Run(__file__, NAME, extra=[Path(N1.__file__), N1.A1JSON, N1JSON])
    L, nb, done, pts = blocks()
    a1 = json.loads(N1.A1JSON.read_text(encoding="utf-8"))["results"]
    n1 = json.loads(N1JSON.read_text(encoding="utf-8"))["results"]
    S = N1.summarise(pts, "flagged_rest")
    ct = a1["counts"]
    table = {"n_points": ct["n_points"],
             "accepted_double": ct["n_accepted"],
             "ill_conditioned": {"total": ct["n_ill"], "A1_40_digits": ct["n_ill_40"], "n1_40_digits":
                                 n1["combined_table"]["ill_conditioned"]["n1_40_digits"],
                                 "not_computed": n1["combined_table"]["ill_conditioned"]["not_computed_after_n1"]},
             "flagged_well_conditioned": {"total": ct["n_flagged"], "A1_40_digits": ct["n_flagged_40"],
                                          "n1_40_digits_sample": n1["combined_table"]["flagged_well_conditioned"][
                                              "n1_40_digits_sample"],
                                          "d_40_digits": len(pts), "not_computed": L["n"] - len(pts)}}
    viol = {}
    for nm in ("1e-12", "1e-7"):
        viol[nm] = {"A1_accepted_with_double_violation_40": ct["n_violation_40"],
                    "n1_ill": n1["ill"].get(f"violations_{nm}"), "n1_flagged": n1["flagged"].get(f"violations_{nm}"),
                    "d": S.get(f"violations_{nm}")}
    largest = {"d": {k: S.get(k) for k in ("S1_min_D", "S2_max", "S3_max", "S4_max")},
               "n1_ill": {k: n1["ill"].get(k) for k in ("S1_min_D", "S2_max", "S3_max", "S4_max")},
               "n1_flagged": {k: n1["flagged"].get(k) for k in ("S1_min_D", "S2_max", "S3_max", "S4_max")},
               "A1_stats_best": n1["A1_stats"]}
    nviol = sum((S.get("violations_1e-12") or {}).values())
    res = {"blocks_total": nb, "blocks_done": done, "complete": len(done) == nb, "n_points_list": L["n"],
           "expected_n": EXPECTED_N, "table_600000": table, "violations": viol, "largest": largest, "summary_d": S,
           "L24_like": {"violations_1e-12_d": nviol, "passed": nviol == 0},
           "block_seconds": {}, "points_file": X.rel(DIR / "points.json")}
    for b in done:
        d = json.loads((DIR / f"block_{b}.json").read_text(encoding="utf-8"))
        res["block_seconds"][str(b)] = d["seconds"]
    run.log(f"collect: {len(done)}/{nb} blocks, {len(pts)} points; violations 1e-12 {nviol}; S {S}")
    run.save(res)


def repro():
    idle()
    run = F.Run(__file__, NAME, extra=[Path(N1.__file__), N1.A1JSON, N1JSON], seeds={"repro": DC["repro_seed"]})
    L, nb, done, pts = blocks()
    keys = sorted(pts, key=int)
    pick = sorted(np.random.default_rng(int(DC["repro_seed"])).choice(len(keys), size=min(int(DC["repro_points"]),
                                                                                         len(keys)),
                                                                     replace=False).tolist())
    sub = [keys[i] for i in pick]
    nw, info = F.workers_all(150.0)
    with ProcessPoolExecutor(nw, initializer=idle) as ex:
        vals = list(ex.map(task, [(L["seed"], pts[k]["sid"], pts[k]["q"], pts[k]["j"]) for k in sub], chunksize=2))
    new = {k: v for k, v in zip(sub, vals)}
    old = {k: {kk: pts[k][kk] for kk in v} for k, v in new.items()}
    cmp = F.compare_obj(old, json.loads(json.dumps(X.jsonable(new))))
    cmp["passed"] = bool(cmp["max_rel_difference"] < 1e-12)
    run.log(f"repro: {len(sub)} points from {len(done)} blocks: {cmp}")
    run.save({"blocks_done": done, "n_points": len(sub), "comparison_with_blocks": cmp}, suffix="_repro",
             workers_used=nw)


if __name__ == "__main__":
    if "--collect" in sys.argv:
        collect()
    elif "--repro" in sys.argv:
        repro()
    else:
        resume()
