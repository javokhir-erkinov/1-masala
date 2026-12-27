"""A3: the NUMBERS of sublayers used in published examples, applied to the cell-centred column of this paper
(the criteria stage, A3). Only the number of layers and the parameters are taken from the published work; the authors' own
schemes differ and are not recomputed. The table says nothing about the accuracy of the published models.

Dimensionless form: T = S = 1 (pumped aquifer), K'/b' = 1 (B = 1, r = r/B), S' = S'/S, t_c = S'/S; physical time =
(t/t_c) t_c(physical). Schemes (configs/criteria.json a3_published.schemes): two identical aquifers with the
aquitard between and closed outer faces (core 'between'), one aquifer with zero drawdown at the far face (core
'top const'), one aquifer with a water table at the far face (storage S_y, no horizontal flow): core 'top closed'
face term with the port (u + p S_y, v, c), i.e. v + c (u + p S_y)/(c + u + p S_y).

Per row and tol (5 %, 1 %):
  t_q = C t_c/(M^2 tol), C = 0.0613 (configs/bounds.json) and C = 0.3513 (proved);
  t_h: earliest time after which |s_M - s| <= tol U at every later time, in every aquifer and at every r/B in
       [1e-5, 30] (t/t_c = 1e-5..100, 40 per decade, then 40 bisection steps in ln t; r/B: 500 ln points and 101
       more around the largest; Talbot 28, checked with 22 and 34); '-' if the error never exceeds tol;
  t_o: the same at the authors' own distance only;  t_q/t_h with C = 0.0613;  L11: t_h <= t_q.

Usage: python experiments/criteria/a3_published.py [--repro]
"""
import argparse
import math
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import criteria_common as K

C = K.C15
CFG = K.CFG["a3_published"]
L11 = K.CFG["thresholds"]["L11"]
EXP = K.CFG["expected"]["A3"]
TOLS = [float(x) for x in CFG["tol"]]
TH = CFG["t_h"]
N_MAIN = int(TH["talbot"]["n"])
N_CHECK = [int(n) for n in TH["talbot"]["check"]]
R_LO, R_HI, N_R, N_REF = 1e-5, 30.0, 500, 101
T_LO, T_HI, PER_DEC, BISECT = 1e-5, 100.0, 40, 40
R0 = np.exp(np.linspace(math.log(R_LO), math.log(R_HI), N_R))
TQ = 10.0 ** np.linspace(math.log10(T_LO), math.log10(T_HI), int(round(math.log10(T_HI / T_LO) * PER_DEC)) + 1)
CHUNK_T = 20
AQ_NAMES = {"two_identical_aquifers_closed": ["neighbour", "pumped"]}


def all_rows():
    return [dict(r, note_row=False) for r in CFG["rows"]] + [dict(r, note_row=True) for r in CFG["note_rows"]]


def build(row, r, t):
    n = len(r)
    one = np.ones(n)
    sp = dict(kind="uniform", G=one, tc=float(row["Sp_over_S"]) * one)
    sch = row["scheme"]
    if sch == "two_identical_aquifers_closed":
        sy = C.System(np.ones((n, 2)), np.ones((n, 2)), np.ones(n, int), r, [(("between", 0), sp)])
    elif sch == "one_aquifer_zero_drawdown":
        sy = C.System(one[:, None], one[:, None], np.zeros(n, int), r, [(("top", "const"), sp)])
    elif sch == "one_aquifer_water_table":
        sy = C.System(one[:, None], one[:, None], np.zeros(n, int), r, [(("top", "closed"), sp)])
    else:
        raise ValueError(sch)
    sy.t = t
    return sy


def evaluate_wt(sy, n, M, Sy, t):
    """e = (s_M - s)/U for one aquifer with a water table at the far face of the aquitard: core.ports_of,
    core.assemble ('top closed' face term with u + p S_y), core.eig_data, core.H_of, core.invert."""
    sp = sy.aq[0][1]

    def F(p):
        u, v, c = C.ports_of(sp, p, "exact")
        B, _ = C.assemble(sy, p, [(u + p * Sy, v, c)])
        H = C.H_of(sy, C.eig_data(sy, B))
        u, v, c = C.ports_of(sp, p, "discrete", M, "cell")
        BM, _ = C.assemble(sy, p, [(u + p * Sy, v, c)])
        arr = (C.H_of(sy, C.eig_data(sy, BM)) - H)[None]
        return np.moveaxis(arr, -1, 1) / p
    vals = C.invert(F, t, n)
    return np.moveaxis(vals, 1, -1)[0]


def e_of(row, M, r, t, n):
    """e (npts, N) at points (r, t) (dimensionless t)."""
    r, t = np.asarray(r, float), np.asarray(t, float)
    sy = build(row, r, t)
    if row["scheme"] == "one_aquifer_water_table":
        return evaluate_wt(sy, n, M, float(row["Sy_over_Sp"]) * float(row["Sp_over_S"]), t)
    return C.evaluate(sy, n, Ms=[M], t=t)["e"][0]


def max_err(row, M, tq, n):
    """Largest |e| over r/B (500 ln points + 101 around the largest) and over aquifers at every t/t_c of tq:
    (emax, r/B at it, aquifer index at it)."""
    tq = np.atleast_1d(np.asarray(tq, float))
    tc = float(row["Sp_over_S"])
    em_all, r_all, a_all = [], [], []
    for k0 in range(0, len(tq), CHUNK_T):
        ts = tq[k0:k0 + CHUNK_T] * tc
        nt = len(ts)
        e = np.abs(e_of(row, M, np.tile(R0, nt), np.repeat(ts, N_R), n)).reshape(nt, N_R, -1)
        em = e.max(axis=2)
        i = em.argmax(axis=1)
        lo, hi = R0[np.maximum(i - 1, 0)], R0[np.minimum(i + 1, N_R - 1)]
        r1 = np.exp(np.linspace(np.log(lo), np.log(hi), N_REF).T)              # (nt, 101)
        e1 = np.abs(e_of(row, M, r1.ravel(), np.repeat(ts, N_REF), n)).reshape(nt, N_REF, -1)
        ee = np.concatenate([e, e1], axis=1)                                   # (nt, 601, N)
        rr = np.concatenate([np.broadcast_to(R0, (nt, N_R)), r1], axis=1)
        flat = ee.reshape(nt, -1)
        kk = flat.argmax(axis=1)
        N = ee.shape[2]
        em_all.append(flat[np.arange(nt), kk])
        r_all.append(rr[np.arange(nt), kk // N])
        a_all.append(kk % N)
    return np.concatenate(em_all), np.concatenate(r_all), np.concatenate(a_all)


def err_at(row, M, tq, r, n):
    """|e| (nt, N) at one distance r/B for every t/t_c of tq."""
    tq = np.atleast_1d(np.asarray(tq, float))
    tc = float(row["Sp_over_S"])
    return np.abs(e_of(row, M, np.full(len(tq), float(r)), tq * tc, n))


def last_crossing(curve, tol, single):
    """t/t_c after which the error stays <= tol: last grid node above tol, then BISECT bisection steps in ln t
    on single(t/t_c) -> (value, r/B, aquifer)."""
    above = np.flatnonzero(curve > tol)
    if above.size == 0:
        return dict(value=None, text="-", never=True)
    k = int(above[-1])
    if k == len(TQ) - 1:
        return dict(value=None, text="> 100 t_c", never=False, beyond=True)
    lo, hi = math.log(TQ[k]), math.log(TQ[k + 1])
    loc = single(TQ[k])
    for _ in range(BISECT):
        mid = 0.5 * (lo + hi)
        v = single(math.exp(mid))
        if v[0] > tol:
            lo, loc = mid, v
        else:
            hi = mid
    return dict(value=math.exp(hi), last_above=math.exp(lo), grid_index=k, never=False,
                error_at_last_above=float(loc[0]), r_over_B_at_last_above=None if loc[1] is None else float(loc[1]),
                aquifer_at_last_above=None if loc[2] is None else int(loc[2]))


def task(args):
    """One (row, M, Talbot n): the error curve over the time grid, t_h and t_o for both tol."""
    rid, M, n = args
    row = next(r for r in all_rows() if r["id"] == rid)
    em, ra, aa = max_err(row, M, TQ, n)

    def single_h(tq):
        e, r, a = max_err(row, M, [tq], n)
        return float(e[0]), float(r[0]), int(a[0])
    out = dict(id=rid, M=M, n=n, curve=dict(t_over_tc=TQ, emax=em, r_over_B=ra, aquifer=aa), t_h={}, t_o={})
    for tol in TOLS:
        out["t_h"][f"{tol:g}"] = last_crossing(em, tol, single_h)
    rb = row.get("r_over_B_authors")
    if rb is not None:
        ea = err_at(row, M, TQ, rb, n)
        N = ea.shape[1]
        names = AQ_NAMES.get(row["scheme"], ["pumped"])
        for i in range(N):
            def single_o(tq, i=i):
                return float(err_at(row, M, [tq], rb, n)[0, i]), float(rb), i
            out["t_o"][names[i]] = {f"{tol:g}": last_crossing(ea[:, i], tol, single_o) for tol in TOLS}
            out["curve"][f"e_authors_{names[i]}"] = ea[:, i]
    return out


def exp_key(rid, M):
    return f"1_M{M}" if rid == "1" else rid


def rel_or_text(v, e):
    if e is None:
        return None
    if isinstance(e, str) or v is None:
        return None
    return abs(v - e) / abs(e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = K.Run(__file__, "a3_published")
    rc = K.rule_constants()
    Cc, Cp = rc["C_computed"], float(CFG["t_q"]["C"]["proved"])
    run.log(f"A3: C computed {Cc} (configs/bounds.json), C proved {Cp}; t/t_c grid {len(TQ)} points "
            f"[{T_LO}, {T_HI}], r/B {N_R} + {N_REF}, Talbot {N_MAIN} (check {N_CHECK})")
    rows = all_rows()
    jobs = [(r["id"], M, n) for r in rows for M in r["M"] for n in [N_MAIN] + N_CHECK]
    nw, info = K.workers()
    run.log(f"{len(jobs)} tasks on {nw} workers ({info})")
    with ProcessPoolExecutor(nw) as ex:
        outs = list(ex.map(task, jobs))
    got = {(o["id"], o["M"], o["n"]): o for o in outs}
    res, csv_rows, l11 = {}, [], []
    for row in rows:
        rid, tcp, unit = row["id"], float(row["tc"]), row["time_unit"]
        res[rid] = dict(row=row, M={})
        for M in row["M"]:
            o = got[(rid, M, N_MAIN)]
            ek = exp_key(rid, M)
            rec = dict(curve=o["curve"], tol={})
            for tol in TOLS:
                tk = f"{tol:g}"
                tq_c = Cc * tcp / (M ** 2 * tol)
                tq_p = Cp * tcp / (M ** 2 * tol)
                th = dict(o["t_h"][tk])
                th_phys = None if th["value"] is None else th["value"] * tcp
                th["value_phys"] = th_phys
                if th.get("last_above") is not None:
                    th["last_above_phys"] = th["last_above"] * tcp
                    if th.get("aquifer_at_last_above") is not None:
                        th["aquifer_name"] = AQ_NAMES.get(row["scheme"], ["pumped"])[th["aquifer_at_last_above"]]
                chk = {}
                for n in N_CHECK:
                    v = got[(rid, M, n)]["t_h"][tk]["value"]
                    chk[str(n)] = dict(value=v, rel_diff=None if (v is None or th["value"] is None)
                                       else abs(v - th["value"]) / th["value"],
                                       text=got[(rid, M, n)]["t_h"][tk].get("text"))
                th["talbot_check"] = chk
                tos = {}
                for name, d in o["t_o"].items():
                    x = dict(d[tk])
                    x["value_phys"] = None if x["value"] is None else x["value"] * tcp
                    x["talbot_check"] = {str(n): got[(rid, M, n)]["t_o"][name][tk]["value"] for n in N_CHECK}
                    tos[name] = x
                passed = th["value"] is None and th.get("never", False) or (th_phys is not None and th_phys <= tq_c)
                ratio = None if th_phys is None else tq_c / th_phys
                dur = float(row["duration"])
                ent = dict(t_q_computed=tq_c, t_q_proved=tq_p, t_h=th, t_o=tos if row.get("r_over_B_authors") is not None
                           else "distance not given", t_q_over_t_h=ratio, L11_passed=bool(passed),
                           proved_guarantees_within_duration=bool(tq_p <= dur), duration=dur, unit=unit)
                if rid == "4":
                    ent["duration_after_last_rate_change"] = dur - 5.0
                    ent["proved_guarantees_after_last_rate_change"] = bool(tq_p <= dur - 5.0)
                ex_ = EXP.get(ek, {}).get(tk)
                if ex_ is not None:
                    e_to = ex_[3]
                    comp = dict(t_q_computed=[tq_c, ex_[0], rel_or_text(tq_c, ex_[0])],
                                t_q_proved=[tq_p, ex_[1], rel_or_text(tq_p, ex_[1])],
                                t_h=[th_phys if th_phys is not None else th.get("text"), ex_[2],
                                     rel_or_text(th_phys, ex_[2])])
                    if isinstance(e_to, dict):
                        for name, ev in e_to.items():
                            v = tos.get(name, {}).get("value_phys") if isinstance(tos, dict) else None
                            txt = tos.get(name, {}).get("text") if isinstance(tos, dict) else None
                            comp[f"t_o_{name}"] = [v if v is not None else txt, ev, rel_or_text(v, ev)]
                    elif e_to is not None:
                        v = tos.get("pumped", {}).get("value_phys") if isinstance(tos, dict) else None
                        txt = tos.get("pumped", {}).get("text") if isinstance(tos, dict) else None
                        comp["t_o"] = [v if v is not None else txt, e_to, rel_or_text(v, e_to)]
                    ent["expected"] = comp
                rec["tol"][tk] = ent
                l11.append(dict(row=rid, M=M, tol=tol, t_h=th_phys, t_h_text=th.get("text"), t_q=tq_c, passed=bool(passed),
                                unit=unit, r_over_B_at_last_above=th.get("r_over_B_at_last_above"),
                                aquifer=th.get("aquifer_name"), last_above=th.get("last_above_phys")))
                tos_txt = ""
                if isinstance(tos, dict):
                    tos_txt = "; ".join(f"t_o[{k_}] = " + (f"{v_['value_phys']:.4g}" if v_["value_phys"] is not None
                                                          else v_["text"]) for k_, v_ in tos.items())
                run.log(f"row {rid} M={M} tol={tk}: t_q {tq_c:.4g} / {tq_p:.4g} {unit}; t_h "
                        f"{th_phys if th_phys is None else round(th_phys, 6)} {th.get('text', '')} "
                        f"(r/B {th.get('r_over_B_at_last_above')}); {tos_txt}; L11 {'ok' if passed else 'NOT PASSED'}")
                csv_rows.append(dict(row=rid, note_row=row["note_row"], M=M, tol=tol, unit=unit, t_c=tcp,
                                     t_q_computed=tq_c, t_q_proved=tq_p, t_h=th_phys, t_h_text=th.get("text"),
                                     t_h_over_tc=th["value"], r_over_B_at_last_above=th.get("r_over_B_at_last_above"),
                                     aquifer_at_last_above=th.get("aquifer_name"),
                                     t_o_pumped=(tos.get("pumped", {}).get("value_phys") if isinstance(tos, dict) else None),
                                     t_o_pumped_text=(tos.get("pumped", {}).get("text") if isinstance(tos, dict) else
                                                      "distance not given"),
                                     t_o_neighbour=(tos.get("neighbour", {}).get("value_phys") if isinstance(tos, dict)
                                                    else None),
                                     t_o_neighbour_text=(tos.get("neighbour", {}).get("text") if isinstance(tos, dict)
                                                         else None),
                                     t_q_over_t_h=ratio, L11_passed=bool(passed),
                                     proved_within_duration=bool(tq_p <= dur), duration=dur,
                                     talbot22_rel=chk["22"]["rel_diff"], talbot34_rel=chk["34"]["rel_diff"]))
            res[rid]["M"][str(M)] = rec
    allp = all(x["passed"] for x in l11)
    ratios = [r["t_q_over_t_h"] for r in csv_rows if r["t_q_over_t_h"] is not None]
    locs = [r["r_over_B_at_last_above"] for r in csv_rows if r["r_over_B_at_last_above"] is not None]
    tal = [x for r in csv_rows for x in (r["talbot22_rel"], r["talbot34_rel"]) if x is not None]
    off = []
    for rid, d in res.items():
        for M, rec in d["M"].items():
            for tk, ent in rec["tol"].items():
                for q, v in ent.get("expected", {}).items():
                    if v[2] is not None and v[2] > 0.05:
                        off.append(dict(row=rid, M=int(M), tol=float(tk), quantity=q, value=v[0], expected=v[1],
                                        rel_diff=v[2]))
                    elif v[2] is None and str(v[0]) != str(v[1]):
                        off.append(dict(row=rid, M=int(M), tol=float(tk), quantity=q, value=v[0], expected=v[1],
                                        rel_diff=None))
    # row 5: difference between the water table (5a) and zero drawdown (5b) far faces
    d5 = {}
    for tk in (f"{t:g}" for t in TOLS):
        a5, b5 = res["5a"]["M"]["20"]["tol"][tk]["t_h"], res["5b"]["M"]["20"]["tol"][tk]["t_h"]
        d5[tk] = dict(t_h_5a=a5["value_phys"], t_h_5b=b5["value_phys"],
                      rel_diff=None if a5["value_phys"] is None or b5["value_phys"] is None
                      else abs(a5["value_phys"] - b5["value_phys"]) / b5["value_phys"])
    em5 = res["5a"]["M"]["20"]["curve"]["emax"]
    em5b = res["5b"]["M"]["20"]["curve"]["emax"]
    d5["max_abs_curve_difference_U"] = float(np.max(np.abs(np.asarray(em5) - np.asarray(em5b))))
    run.log(f"L11: {'passed' if allp else 'NOT PASSED'} ({sum(x['passed'] for x in l11)}/{len(l11)}); "
            f"t_q/t_h {min(ratios):.3f}-{max(ratios):.3f}; r/B at the last exceedance {min(locs):.3g}-{max(locs):.3g}")
    run.log(f"Talbot 22/34 vs 28: largest relative change of t_h {max(tal) if tal else 0:.2e}")
    run.log(f"row 5a vs 5b: {d5}")
    run.log(f"expected values off by more than 5 % (or text differs): {len(off)}")
    for x in off:
        run.log(f"   {x}")
    out = dict(rule_constants=rc, C_proved=Cp, tol=TOLS,
               grids=dict(t_over_tc=dict(lo=T_LO, hi=T_HI, per_decade=PER_DEC, n=len(TQ), bisection=BISECT),
                          r_over_B=dict(lo=R_LO, hi=R_HI, n=N_R, refine=N_REF), talbot=dict(n=N_MAIN, check=N_CHECK)),
               rows=res, L11=dict(threshold=L11["threshold"], values=l11, passed=bool(allp)),
               t_q_over_t_h_range=[min(ratios), max(ratios)], r_over_B_last_above_range=[min(locs), max(locs)],
               talbot_largest_rel_change_t_h=max(tal) if tal else 0.0, row5_far_face_difference=d5,
               expected_off=off, words=CFG["t_q"]["words"], sentences=CFG["sentences"], excluded=CFG["excluded"],
               selection_rule=CFG["selection_rule"], table_title_note=CFG["what"])
    run.save(out, csv_rows, suffix="_repro" if a.repro else "", workers=nw)
    if a.repro:
        cmp = K.compare(K.OUT / "a3_published.json", K.OUT / "a3_published_repro.json")
        run.log(f"repro comparison: {cmp}")
    if not allp:
        run.log("L11 NOT PASSED: STOP (the criteria stage, section 2)")


if __name__ == "__main__":
    main()
