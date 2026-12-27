"""A4 item 6, bound B9: 40-digit confirmation of the points not resolved in double. ADDED AFTER THE RESULTS of
a4_bounded.py: at the largest B9 ratio of the head-given and the mixed class, Talbot 24 and 28 differed by 85 %
(a4_bounded.json: results.item6["dirichlet|B9"].argmax_talbot24_rel_diff); the ratio grew with the node count
(round-off in e - L at large t/eps, where the bound (eps/t)^2 is small). Thresholds, seeds and times unchanged.

Every B9 record of the three classes is generated again by a4_bounded.item6_task (same seeds, so the same
systems, points and times). At every (aquifer i, time t_k) the double ratio |e - L|/B9 is taken with Talbot 24 and
28 nodes. A point is resolved when |r24 - r28| <= 1e-3 r28. Unresolved points whose double value (24 or 28) is
above the largest resolved ratio of the class are recomputed in 40 digits: the same mode functional
(bounded.Functional nodes and weights), B(p) from core.mp_B (law perturbation by the central difference of core,
h = 1e-10), eigen-decomposition in mpmath, inversion by r11_contours_fast.talbot_mp (dps 40, n 36). The largest
B9 ratio of a class is the largest of the resolved double values and the 40-digit values.
Check of the 40-digit code: the largest point of the closed class (resolved in double) is recomputed in 40 digits.

Usage: python experiments/criteria/a4_b9_confirm40.py [--repro]
  --repro: the whole computation again (it takes under 30 min), saved as a4_b9_confirm40_repro.json and compared.
"""
import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor

import mpmath as mp
import numpy as np

import a4_bounded as A
import criteria_common as K

BD = A.BD
C = K.C15
CFG = A.CFG
RES_TOL = 1e-3


def rebuild(rec, cls):
    dom = BD.Rect(rec["a"], CFG["item6"]["rectangle"]["short"], rec["bc"], cls=cls)
    pr = {k: (np.array(v) if k != "decoupled" else v) for k, v in rec["params"].items()}
    sysd = A.build(rec["struct"], pr)
    f = BD.Functional(dom, rec["x"], rec["x0"])
    return sysd, f


def ratios(sysd, rec, d):
    """d: (N, nt) residual e - L; ratio to B9 at every point."""
    t = np.array(rec["t"])
    return np.array([[abs(d[i, k]) / BD.bound9(sysd, rec["c"], rec["eps"], t[k], rec["h0"], i) for k in range(t.size)]
                     for i in range(sysd.N)])


def scan_task(args):
    cls, idxs = args
    out = []
    for idx in idxs:
        rec = A.item6_task((cls, "B9", int(idx), int(idx) + 1))["rows"][0]
        sysd, f = rebuild(rec, cls)
        t = np.array(rec["t"])
        r = {}
        for n in (24, 28):
            e, L = BD.space_error(sysd, [f], t, law=True, n=n)
            r[n] = ratios(sysd, rec, e[0] - L[0])
        out.append(dict(cls=cls, index=int(idx), rec=rec, r24=r[24].tolist(), r28=r[28].tolist(),
                        ratio_max_item6=rec["ratio_max"], r28_max=float(r[28].max())))
    return out


def mp_res(sysd, f, tk):
    """40-digit e - L (U units) at one time for every aquifer."""
    tal = C._talbot_mp()
    hstep = mp.mpf(C.CORE["law"]["mpmath"].split("h = ")[1].split(",")[0])
    law = C.LAWC["cell"]
    N, j = sysd.N, sysd.j
    with mp.workdps(C.MP_DPS):
        sp = dict(T=[mp.mpf(float(x)) for x in sysd.T], S=[mp.mpf(float(x)) for x in sysd.S], j=j,
                  pos=[a["pos"] for a in sysd.aq])
        cols_M, cols_ex = [], []
        for a in sysd.aq:
            G = mp.mpf(float(a["G"]))
            tc = mp.mpf(float(a["Sp"])) / G
            Mi = int(a["M"])
            cols_M.append(dict(kind="cells", scheme="cell", cells=[(G * Mi, tc / Mi ** 2)] * Mi))
            cols_ex.append(dict(kind="layers", layers=[(G, tc, tc / Mi ** 2)]))
        nodes = [mp.mpf(float(x)) for x in f.nodes]
        w = [mp.mpf(float(x)) for x in f.weights]
        rho = mp.mpf(float(f.rho))
        Dh = [1 / mp.sqrt(x) for x in sp["T"]]

        def part(B):
            Am = mp.matrix(N, N)
            for i in range(N):
                for k in range(N):
                    Am[i, k] = Dh[i] * B[i, k] * Dh[k]
            if N == 1:
                lam, V = [Am[0, 0]], mp.matrix([[1]])
            else:
                lam, V = mp.eig(Am)
            Vi = mp.inverse(V)
            g = []
            for lk in lam:
                v = 4 * mp.pi * mp.fsum(ws / (s + lk) for s, ws in zip(nodes, w))
                if not f.same:
                    v += 2 * mp.besselk(0, rho * mp.sqrt(lk))
                g.append(v)
            return [mp.fsum(V[i, k] * g[k] * Vi[k, j] for k in range(N)) for i in range(N)]

        def F(p):
            HM = part(C.mp_B(sp, p, cols_M))
            Hx = part(C.mp_B(sp, p, cols_ex))
            Hp = part(C.mp_B(sp, p, cols_ex, hstep, law))
            Hm = part(C.mp_B(sp, p, cols_ex, -hstep, law))
            return tuple(((a - b) - (c - d) / (2 * hstep)) / p for a, b, c, d in zip(HM, Hx, Hp, Hm))
        return [float(v) for v in tal(F, mp.mpf(float(tk)), C.MP_N)]


def mp_task(args):
    cls, rec, k = args
    sysd, f = rebuild(rec, cls)
    t = np.array(rec["t"])
    d = mp_res(sysd, f, t[k])
    r = [abs(d[i]) / BD.bound9(sysd, rec["c"], rec["eps"], t[k], rec["h0"], i) for i in range(sysd.N)]
    return dict(cls=cls, index=rec["index"], k=int(k), t_over_eps=float(t[k] / rec["eps"]), res_40=d, ratio_40=r)


def subset():
    rng = np.random.default_rng(K.CFG["reproducibility"]["subset_seed"])
    return {cls: sorted(int(i) for i in rng.choice(CFG["item6"]["B9"]["n_systems"], 20, replace=False))
            for cls in ("dirichlet", "mixed", "closed")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = K.Run(__file__, "a4_b9_confirm40", extra=[K.ROOT / "experiments" / "criteria" / "a4_bounded.py",
                                                     K.ROOT / "experiments" / "criteria" / "bounded.py"])
    nw, info = K.workers()
    run.log(f"A4 B9 40-digit confirmation: workers {nw} ({info})")
    nB9 = CFG["item6"]["B9"]["n_systems"]
    with ProcessPoolExecutor(nw) as ex:
        t0 = time.time()
        jobs = [(cls, list(range(i0, min(i0 + 10, nB9)))) for cls in ("dirichlet", "mixed", "closed")
                for i0 in range(0, nB9, 10)]
        scan = [x for o in ex.map(scan_task, jobs) for x in o]
        run.log(f"double scan of {len(scan)} records ({time.time() - t0:.0f} s)")
        summ, cand = {}, []
        for cls in ("dirichlet", "mixed", "closed"):
            xs = [x for x in scan if x["cls"] == cls]
            same_as_item6 = max(abs(x["r28_max"] - x["ratio_max_item6"]) / max(x["ratio_max_item6"], 1e-300) for x in xs)
            res_max, n_pts, n_unres = 0.0, 0, 0
            where = None
            for x in xs:
                r24, r28 = np.array(x["r24"]), np.array(x["r28"])
                ok = np.abs(r24 - r28) <= RES_TOL * r28
                n_pts += ok.size
                n_unres += int((~ok).sum())
                if ok.any() and r28[ok].max() > res_max:
                    res_max = float(r28[ok].max())
                    q = np.argwhere(ok & (r28 == r28[ok].max()))[0]
                    where = dict(index=x["index"], i=int(q[0]), k=int(q[1]))
            for x in xs:
                r24, r28 = np.array(x["r24"]), np.array(x["r28"])
                ok = np.abs(r24 - r28) <= RES_TOL * r28
                bad = (~ok) & (np.maximum(r24, r28) > res_max)
                for k in sorted(set(int(q[1]) for q in np.argwhere(bad))):
                    cand.append(dict(cls=cls, index=x["index"], k=k, rec=x["rec"],
                                     r24=[float(v) for v in r24[:, k]], r28=[float(v) for v in r28[:, k]]))
            summ[cls] = dict(n_records=len(xs), n_points=n_pts, n_unresolved=n_unres, resolved_max=res_max,
                             resolved_max_where=where, double_max_28=float(max(x["r28_max"] for x in xs)),
                             item6_regenerated_max_rel_diff=float(same_as_item6))
            run.log(f"{cls}: {summ[cls]}")
        cand.sort(key=lambda c: -max(max(c["r24"]), max(c["r28"])))
        # check of the 40-digit code on the largest resolved point of the closed class
        w = summ["closed"]["resolved_max_where"]
        rc = [x for x in scan if x["cls"] == "closed" and x["index"] == w["index"]][0]
        chk_jobs = [("closed", rc["rec"], w["k"])]
        run.log(f"40-digit points: {len(cand)} (+1 check)")
        t0 = time.time()
        allmp = list(ex.map(mp_task, chk_jobs + [(c["cls"], c["rec"], c["k"]) for c in cand]))
        run.log(f"40-digit done ({time.time() - t0:.0f} s)")
    chk = allmp[0]
    chk_d = abs(chk["ratio_40"][w["i"]] / rc["r28"][w["i"]][w["k"]] - 1)
    pts = []
    for c, m in zip(cand, allmp[1:]):
        pts.append(dict(cls=c["cls"], index=c["index"], k=c["k"], t_over_eps=m["t_over_eps"], r24=c["r24"],
                        r28=c["r28"], ratio_40=m["ratio_40"], res_40=m["res_40"]))
    viol_tol = float(K.CFG["thresholds"]["L13"]["a"]["violation_tolerance_rel"])
    for cls in summ:
        p = [q for q in pts if q["cls"] == cls]
        m40 = max((max(q["ratio_40"]) for q in p), default=None)
        summ[cls].update(n_points_40=len(p), max_40=m40,
                         violations_40=int(sum(1 for q in p for v in q["ratio_40"] if v > 1 + viol_tol)),
                         B9_max=max(summ[cls]["resolved_max"], m40 if m40 is not None else 0.0))
        run.log(f"{cls}: B9 max {summ[cls]['B9_max']:.6g} (resolved double {summ[cls]['resolved_max']:.6g}, 40 digits "
                f"{m40}); 40-digit violations {summ[cls]['violations_40']}")
    sub = subset()
    res = dict(summary=summ, check_40_closed=dict(where=w, ratio_40=chk["ratio_40"][w["i"]],
                                                  ratio_double_28=rc["r28"][w["i"]][w["k"]], rel_diff=chk_d),
               points_40=pts, resolution_rule=f"|r24 - r28| <= {RES_TOL} r28",
               subset_for_repro=[dict(cls=x["cls"], index=x["index"], r24=x["r24"], r28=x["r28"]) for x in scan
                                 if x["index"] in sub[x["cls"]]],
               added_after_results=True)
    run.log(f"check of the 40-digit code (closed, resolved point): rel diff {chk_d:.2e}")
    fn = run.save(res, suffix="_repro" if a.repro else "", workers=nw)
    if a.repro:
        run.log(f"repro comparison (full second run): {K.compare(K.OUT / 'a4_b9_confirm40.json', fn)}")


if __name__ == "__main__":
    main()
