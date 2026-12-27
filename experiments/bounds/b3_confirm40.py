"""b3 supplement, written AFTER the b3 results (listed in check_bounds.md, section 6).

b3 confirmed in 40 digits only the flagged random points of the top ten and the three largest Nelder-Mead
points of every group. The accepted random points (|n28 - n24| below the rounding threshold) were not
recomputed, and some of them exceed a bound or a hypothesis in double precision. This script, with rules fixed
before it was run (RULES below):
  1. regenerates the b3 random phase (same seeds, same functions of b3_suprema.py) and checks that the
     accepted top values agree with b3.json;
  2. recomputes in 40 digits every accepted point whose double value exceeds the bound (times the violation
     tolerance) or the hypothesis, and the ten largest accepted points of every group whose largest accepted
     value exceeds the confirmed maximum of b3.json by more than 0.5 %;
  3. checks that every refined point whose double value exceeded the bound is among the confirmed ones;
  4. recomputes the largest 40-digit value of every group again in 40 digits and in 60 digits with 48 nodes.
Uniform-column tasks 1, 2, 4 only (task 3 had no accepted value above its bound or hypothesis).

Usage: python experiments/bounds/b3_confirm40.py [--repro]
"""
import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import core as C
import b3_suprema as B3S

B3 = C.CFG["b3"]
THR = C.CORE["rounding"]["threshold"]
TOP = C.CORE["rounding"]["top"]
RULES = dict(extra_top=10, excess_rel=0.005, hi_dps=60, hi_nodes=48,
             selection="accepted double value > bound * (1 + violation tolerance) or > hypothesis; plus the "
                       "extra_top largest accepted values when the largest accepted value exceeds the b3 "
                       "confirmed maximum by more than excess_rel")
GN = ("pumped", "other")
B3_JSON = C.OUT / "b3.json"


def mp_hi(args):
    """b3_suprema.mp_job with 60 digits and 48 Talbot nodes."""
    C.MP_DPS, C.MP_N = RULES["hi_dps"], RULES["hi_nodes"]
    try:
        return B3S.mp_job(args)
    finally:
        C.MP_DPS, C.MP_N = C.CORE["inversion"]["mp"]["dps"], C.CORE["inversion"]["mp"]["n"]


def random_phase(case, pool):
    rng = np.random.default_rng(B3["seeds"][case])
    N = B3["n_points_per_case"]
    L, well = C.sample(case, N, rng)
    ch = C.CFG["workers"]["chunk_points"]
    jobs = [(case, L[i:i + ch], None if well is None else well[i:i + ch]) for i in range(0, N, ch)]
    parts = list(pool.map(B3S.chunk_uniform, jobs))
    A28 = np.concatenate([p[C.N_MAIN] for p in parts], axis=2)
    A24 = np.concatenate([p[C.N_CHECK] for p in parts], axis=2)
    mask = np.concatenate([p["mask"] for p in parts], axis=1)
    return L, well, A28, A24, mask


def L_of_point(case, pt):
    L = np.array([np.log10(pt[n]) for n in C.CASE_PARAMS[case]])
    w = None if "pumped_aquifer" not in pt else int(pt["pumped_aquifer"]) - 1
    return L, w


def run_case(case, pool, b3c, b3bins, log):
    t0 = time.time()
    L, well, A28, A24, mask = random_phase(case, pool)
    log(f"{case}: random phase regenerated ({time.time() - t0:.0f} s)")
    ng = 1 if case in ("a", "a_prime") else 2
    groups, jobs, jkeys = {}, [], []
    for qi, qn in enumerate(B3S.QN):
        if qn == "RN":
            continue
        for m, M in enumerate(B3S.MS):
            for g in range(ng):
                key = f"{B3S.TASK_OF[qn]}|M={M}|{GN[g]}"
                rec = b3c[key]
                v28, v24 = A28[qi, m, :, g], A24[qi, m, :, g]
                ok = np.isfinite(v28) & np.isfinite(v24)
                if qn == "R":
                    ok &= mask[m]
                flag = ok & (np.abs(v28 - v24) > THR)
                acc = ok & ~flag
                av = np.abs(v28)
                bnd = B3S.BOUND_OF[qn] * B3S.VT
                hyp = B3S.HYP_OF[qn][GN[g]]
                ia = np.flatnonzero(acc)
                ia = ia[np.argsort(-av[ia])]
                # reproduction of the b3 random phase: accepted entries of top_random
                acc_json = [t["value"] for t in rec["top_random"] if not t["confirmed_40"]]
                k = min(len(acc_json), len(ia))
                rep = float(np.max(np.abs(av[ia[:k]] - np.array(acc_json[:k])) / np.abs(np.array(acc_json[:k])))) if k else 0.0
                # b3 flagged candidates, in b3 order (to locate the random flagged points of confirmed_values)
                va = np.sort(av[acc])[::-1]
                kth = va[TOP - 1] if va.size >= TOP else -np.inf
                cand = np.flatnonzero(flag & (av > kth))
                cand = cand[np.argsort(av[cand])[::-1]][:TOP]
                sel_b = set(np.flatnonzero(acc & (av > bnd)).tolist())
                sel_h = set(np.flatnonzero(acc & (av > hyp)).tolist())
                excess = bool(ia.size and av[ia[0]] > rec["max_confirmed"] * (1 + RULES["excess_rel"]))
                sel_t = set(ia[:RULES["extra_top"]].tolist()) if excess else set()
                sel = sorted(sel_b | sel_h | sel_t, key=lambda i: -av[i])
                refined_json = [c for c in rec["confirmed_values"] if c["value_double"] is not None]
                flagged_json = [c for c in rec["confirmed_values"] if c["value_double"] is None]
                n_ref_viol = int(rec["violations_bound"] - len(sel_b))
                n_ref_viol_conf = int(sum(c["value_double"] > bnd for c in refined_json))
                groups[key] = dict(qn=qn, M=M, g=g, bound=B3S.BOUND_OF[qn], hypothesis=hyp,
                                   n_accepted=int(acc.sum()), n_flagged=int(flag.sum()),
                                   n_accepted_above_bound=len(sel_b), n_accepted_above_hypothesis=len(sel_h),
                                   top_exceeds_confirmed=excess, n_selected=len(sel),
                                   reproduction_max_rel_diff=rep,
                                   refined_above_bound_b3=n_ref_viol, refined_above_bound_confirmed_b3=n_ref_viol_conf,
                                   all_refined_violations_confirmed=bool(n_ref_viol <= n_ref_viol_conf),
                                   max_confirmed_b3=rec["max_confirmed"], new=[],
                                   b3_points=[(c["value_40"], L_of_point(case, c["point"])) for c in refined_json] +
                                   [(c["value_40"], (L[i], None if well is None else int(well[i])))
                                    for c, i in zip(flagged_json, cand)])
                if qn == "E":
                    groups[key]["_acc"] = np.flatnonzero(acc)
                    groups[key]["_av"] = av
                for i in sel:
                    jobs.append((case, L[i], None if well is None else int(well[i]), M, qn, g, None))
                    jkeys.append((key, i, float(av[i]), float(abs(v24[i])), i in sel_b, i in sel_h))
    t1 = time.time()
    vals = list(pool.map(B3S.mp_job, jobs, chunksize=1)) if jobs else []
    log(f"{case}: {len(jobs)} accepted points recomputed in 40 digits ({time.time() - t1:.0f} s)")
    repl = {}
    for (key, i, d28, d24, ab, ah), v in zip(jkeys, vals):
        groups[key]["new"].append(dict(value_40=v, value_double=d28, value_double_n24=d24, above_bound_double=ab,
                                       above_hypothesis_double=ah,
                                       point=B3S.point_dict(case, L[i], None if well is None else int(well[i])),
                                       _L=L[i], _w=None if well is None else int(well[i])))
        repl.setdefault(key, {})[i] = v
    # task-1 figure bins as in b3_suprema.run_case, with every recomputed accepted value replaced by its 40-digit value
    X = 10 ** L
    tc = X[:, 2] / X[:, 1]
    tcm = np.maximum(tc, X[:, 8] / X[:, 7]) if case == "c" else tc
    edges = np.arange(-7.0, 5.0001, 0.1)
    bins = {}
    for g in range(ng):
        xs, ys, yd, n_rep = [], [], [], 0
        for M in B3S.MS:
            key = f"task1|M={M}|{GN[g]}"
            i = groups[key]["_acc"]
            y = groups[key]["_av"][i].copy()
            yd.append(y.copy())
            for ii, v in repl.get(key, {}).items():
                y[np.searchsorted(i, ii)] = v
                n_rep += 1
            xs.append(np.log10((tcm[i] / float(M) ** 2) / (X[i, 0] * tc[i])))
            ys.append(y)
        xs, ys, yd = np.concatenate(xs), np.concatenate(ys), np.concatenate(yd)
        b = np.digitize(xs, edges) - 1
        mx, md = np.full(len(edges) - 1, np.nan), np.full(len(edges) - 1, np.nan)
        for k in np.unique(b[(b >= 0) & (b < len(mx))]):
            mx[k] = ys[b == k].max()
            md[k] = yd[b == k].max()
        b3b = np.array(b3bins[GN[g]]["max_value"], float)
        okb = np.isfinite(b3b) & np.isfinite(md)
        bins[GN[g]] = dict(log10_eps_over_t_left=edges[:-1], max_value=mx, max_value_double=md, n_replaced=n_rep,
                           reproduction_of_b3_bins_max_rel_diff=float(np.max(np.abs(md[okb] - b3b[okb]) / b3b[okb]))
                           if okb.any() else None)
    # largest 40-digit value per group -> repeat in 40 digits and 60 digits / 48 nodes
    hi_jobs, hi_keys = [], []
    for key, gr in groups.items():
        cands = [(v, Lw) for v, Lw in gr["b3_points"]] + [(n["value_40"], (n["_L"], n["_w"])) for n in gr["new"]]
        v, (Lr, w) = max(cands, key=lambda x: x[0] if np.isfinite(x[0]) else -1)
        gr["max_40_all"] = float(v)
        gr["max_point"] = B3S.point_dict(case, Lr, w)
        a = (case, Lr, w, gr["M"], gr["qn"], gr["g"], None)
        hi_jobs += [a, a]
        hi_keys += [(key, "repeat_40"), (key, "dps60_n48")]
    t1 = time.time()
    fns = [B3S.mp_job if k[1] == "repeat_40" else mp_hi for k in hi_keys]
    hv = list(pool.map(_call, zip(fns, hi_jobs), chunksize=1))
    log(f"{case}: {len(groups)} group maxima recomputed in 40 and 60 digits ({time.time() - t1:.0f} s)")
    for (key, kind), v in zip(hi_keys, hv):
        groups[key][kind] = v
    out = {}
    for key, gr in groups.items():
        new40 = [n["value_40"] for n in gr["new"]]
        bnd = gr["bound"] * B3S.VT
        rel = abs(gr["dps60_n48"] - gr["max_40_all"]) / abs(gr["dps60_n48"]) if gr["dps60_n48"] else float("nan")
        rec = {k: v for k, v in gr.items() if k not in ("b3_points", "new", "qn", "g", "_acc", "_av")}
        rec.update(new=[{k: v for k, v in n.items() if not k.startswith("_")} for n in gr["new"]],
                   max_40_new=(max(new40) if new40 else None),
                   n_new_40_above_bound=int(sum(x > bnd for x in new40)),
                   n_new_40_above_hypothesis=int(sum(x > gr["hypothesis"] for x in new40)),
                   rel_diff_40_vs_60=rel, ratio_to_bound=gr["max_40_all"] / gr["bound"],
                   ratio_to_hypothesis=gr["max_40_all"] / gr["hypothesis"],
                   bound_violated_confirmed=bool(gr["max_40_all"] > bnd and gr["dps60_n48"] > bnd),
                   finding=bool(gr["max_40_all"] > gr["hypothesis"] and gr["dps60_n48"] > gr["hypothesis"]))
        out[key] = rec
    return out, bins


def _call(fa):
    f, a = fa
    return f(a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--cases", default="a,a_prime,b,c")
    a = ap.parse_args()
    run = C.Run(__file__, "b3_confirm40", extra=[C.HERE / "b3_suprema.py", C.HERE / "core_checks.py",
                                                 C.ROOT / "experiments" / "revision" / "r11_contours_fast.py", B3_JSON])
    W, winfo = C.workers()
    run.log(f"workers {W} ({winfo}); rules {RULES}")
    b3 = json.loads(B3_JSON.read_text(encoding="utf-8"))
    t0 = time.time()
    res = dict(rules=RULES, b3_json_sha256=C.AP.sha256(B3_JSON), b3_git=b3["git"], cases={}, bins_task1={})
    with ProcessPoolExecutor(W) as pool:
        for case in a.cases.split(","):
            res["cases"][case], res["bins_task1"][case] = run_case(
                case, pool, b3["results"]["cases"][case], b3["results"]["bins"][case]["task1"], run.log)
    rows, stop = [], []
    for case, cc in res["cases"].items():
        for key, r in cc.items():
            rows.append(dict(case=case, group=key, **{k: v for k, v in r.items() if k not in ("new", "max_point")}))
            if r["bound_violated_confirmed"]:
                stop.append(f"{case} {key} {r['max_40_all']} at {r['max_point']}")
            if r["finding"]:
                run.log(f"finding: {case} {key} {r['max_40_all']:.6g} (60 digits {r['dps60_n48']:.6g}, "
                        f"hypothesis {r['hypothesis']}) at {r['max_point']}")
    res["summary"] = dict(
        n_groups=len(rows),
        n_new_40=int(sum(r["n_selected"] for r in rows)),
        n_accepted_above_bound=int(sum(r["n_accepted_above_bound"] for r in rows)),
        n_new_40_above_bound=int(sum(r["n_new_40_above_bound"] for r in rows)),
        n_accepted_above_hypothesis=int(sum(r["n_accepted_above_hypothesis"] for r in rows)),
        n_new_40_above_hypothesis=int(sum(r["n_new_40_above_hypothesis"] for r in rows)),
        all_refined_violations_confirmed=bool(all(r["all_refined_violations_confirmed"] for r in rows)),
        max_reproduction_rel_diff=float(max(r["reproduction_max_rel_diff"] for r in rows)),
        max_rel_diff_40_vs_60=float(np.nanmax([r["rel_diff_40_vs_60"] for r in rows])),
        bound_violations_confirmed=stop,
        findings=[f"{r['case']} {r['group']}" for r in rows if r["finding"]])
    res["compute_time_s"] = round(time.time() - t0, 1)
    run.log(f"summary: {res['summary']}")
    if stop:
        run.log("STOP: bound violated in 40 and 60 digits: " + "; ".join(stop))
    run.save(res, rows=rows, suffix="_repro" if a.repro else "", workers=W, seeds=dict(b3_seeds=B3["seeds"]))
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b3_confirm40.json', C.OUT / 'b3_confirm40_repro.json')}")


if __name__ == "__main__":
    main()
