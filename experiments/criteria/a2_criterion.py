"""A2: relative error of the model without aquitard storage, one example (continuation of r11; the criteria stage, A2).

Quantity: max over time of (s0 - s)/s, only where s >= 0.0025 U (Q = 500, T2 = 100: 1 mm).
  1. case-a contours (r11_contours_fast.scan / contour, imported and called): 5 % and 1 %, 1 mm, r/B = 10^(-k/12),
     k = 0..24;
  2. approximate curve beta*(r/B) (appendix only): p^ = p r^2 S2/T2, s = U L^-1{2 K0(sqrt(p^ + 4 beta sqrt(p^)))/p^},
     s0 = U L^-1{2 K0(sqrt(p^ + (r/B)^2))/p^}; beta* = beta at which the largest (s0 - s)/s before the difference
     first changes sign equals tol; tol = 1, 2, 5, 10 %;
  3. test on 960 random three-aquifer systems with beta = beta*(r/B, tol): true largest relative error / tol;
  4. classical bounds: exact case a (r11_contours_fast.point, time_max) and the curve model;
  5. two identical aquifers and one aquifer with zero drawdown beyond the aquitard: D, D/s, D/s0.
Inversion: core.invert (fixed Talbot, n = 28; part 2 checked with n = 24 and against r1_classical_criterion.hantush_H).

Usage: python experiments/criteria/a2_criterion.py [--repro]
"""
import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy.special as sps
from scipy.optimize import brentq

import criteria_common as K
import r11_contours_fast as R11F
import r1_classical_criterion as R1

C = K.C15
CFG = K.CFG["a2_criterion"]
EXP = K.CFG["expected"]
SMIN = float(CFG["s_min_over_U"])
N_MAIN, N_CHECK = 28, 24
BETAS = 10.0 ** (-6 + np.arange(25) / 4)           # 1e-6 .. 1
P1 = CFG["part1_contours"]
P2 = CFG["part2_curve"]
P3 = CFG["part3_test"]
P4 = CFG["part4_classical"]
P5 = CFG["part5_two_aquifers"]
RB1 = [10.0 ** (-k / 12) for k in range(25)]
RB2 = sorted(set([10.0 ** (-k / 12) for k in range(31)] + [0.003, 0.03, 0.3]), reverse=True)
TOL2 = [float(x) for x in P2["tol"]]


# ------------------------------------------------------------------ time-window maximum
def window_max(fun, tau, signchange, gold_it=30, bis_it=40):
    """fun(t array) -> (s/U, (s0 - s)/U). Largest (s0 - s)/s over the nodes with s >= SMIN (the first such time found
    by bisection in ln t), before the first sign change of s0 - s if signchange; the largest node refined by
    golden-section in ln t between its neighbours."""
    s, d = fun(tau)
    ok = s >= SMIN
    rec = dict(n_window=int(len(tau)), t_window=[float(tau[0]), float(tau[-1])])
    if not ok.any():
        rec.update(value=None, reached=False)
        return rec
    i = int(np.argmax(ok))
    if i > 0:
        lo, hi = math.log(tau[i - 1]), math.log(tau[i])
        for _ in range(bis_it):
            mid = 0.5 * (lo + hi)
            if fun(np.array([math.exp(mid)]))[0][0] >= SMIN:
                hi = mid
            else:
                lo = mid
        ts = math.exp(hi)
        ss, ds = fun(np.array([ts]))
        tn, sn, dn = np.concatenate([[ts], tau[i:]]), np.concatenate([ss, s[i:]]), np.concatenate([ds, d[i:]])
    else:
        ts = None
        tn, sn, dn = tau, s, d
    rel = dn / sn
    m = len(tn)
    if signchange:
        neg = np.flatnonzero(dn <= 0)
        m = int(neg[0]) if neg.size else len(tn)
        rec["t_sign_change_node"] = None if not neg.size else float(tn[m])
        if m == 0:
            rec.update(value=0.0, reached=True, t_s=ts, sign_change_before_s_min=True, t_at_max=None)
            return rec
    k = int(np.argmax(rel[:m]))
    a, b = tn[max(k - 1, 0)], tn[min(k + 1, len(tn) - 1)]

    def f(x):
        s1, d1 = fun(np.array([math.exp(x)]))
        if s1[0] < SMIN or (signchange and d1[0] <= 0):
            return -np.inf
        return float(d1[0] / s1[0])
    xg, fg = K.golden_max(f, math.log(a), math.log(b), gold_it)
    if fg > rel[k]:
        val, tmax = fg, math.exp(xg)
    else:
        val, tmax = float(rel[k]), float(tn[k])
    rec.update(value=float(val), reached=True, t_s=ts, t_at_max=tmax, largest_node=k,
               sign_change_before_s_min=False, max_at_s_min=bool(k == 0 and ts is not None and tmax == ts),
               max_at_window_end=bool(tmax == float(tau[-1])),
               n_negative_after=int(np.sum(dn < 0)) if not signchange else None)
    return rec


# ------------------------------------------------------------------ curve model (part 2)
def curve_vals(beta, rb, tau, n=N_MAIN):
    """s/U and s0/U of the curve model at dimensionless times tau = t T2/(r^2 S2) (core.invert)."""
    tau = np.atleast_1d(np.asarray(tau, float))

    def F(p):
        a = 2 * sps.kv(0, np.sqrt(p + 4 * beta * np.sqrt(p))) / p
        a0 = 2 * sps.kv(0, np.sqrt(p + rb * rb)) / p
        return np.stack([a, a0], 0)
    v = C.invert(F, tau, n)
    return v[0], v[1]


def curve_window(beta, rb):
    hi = 1e3 * max(1.0, (4 * beta / rb ** 2) ** 2)
    nd = math.log10(hi / 1e-3)
    return np.logspace(-3, math.log10(hi), int(round(nd * 20)) + 1)


def curve_max(beta, rb, n=N_MAIN):
    def fun(tt):
        s, s0 = curve_vals(beta, rb, tt, n)
        return s, s0 - s
    return window_max(fun, curve_window(beta, rb), signchange=True)


def beta_star(rb, tols):
    vals = np.array([curve_max(b, rb)["value"] or 0.0 for b in BETAS])
    out = {}
    for tol in tols:
        above = np.flatnonzero(vals >= tol)
        if not above.size:
            out[f"{tol:g}"] = dict(beta=None, note="not reached up to beta = 1")
            continue
        k = int(above[0])
        if k == 0:
            out[f"{tol:g}"] = dict(beta=None, note="above tol already at beta = 1e-6")
            continue
        x = brentq(lambda z: (curve_max(math.exp(z), rb)["value"] or 0.0) - tol, math.log(BETAS[k - 1]),
                   math.log(BETAS[k]), xtol=1e-10)
        b = math.exp(x)
        cm = curve_max(b, rb)
        out[f"{tol:g}"] = dict(beta=b, value_at_beta=cm["value"], t_at_max=cm.get("t_at_max"),
                               bracket=[float(BETAS[k - 1]), float(BETAS[k])])
    return out


def task_part2(rb):
    bs = beta_star(rb, TOL2)
    chk = {}
    for tk, d in bs.items():
        if d["beta"] is not None:
            chk[tk] = curve_max(d["beta"], rb, N_CHECK)["value"]
    return dict(rb=rb, beta_star=bs, value_n24_at_beta_star=chk)


# ------------------------------------------------------------------ part 1
def task_part1(rb):
    rows = R11F.scan(P1["case"], P1["kind"], rb)
    out = []
    for level in P1["levels"]:
        c = R11F.contour(P1["case"], P1["kind"], rb, level, P1["limit"], rows, "A2")
        out.append({k: c.get(k) for k in ("id", "rb", "level", "limit", "found", "n_crossings", "S1p_over_S2",
                                          "S2p_over_S2", "beta", "max_rel", "deviation_from_level", "t_at_max_d",
                                          "t_over_tc1", "max_at_limit_time", "max_at_window_end", "within_tolerance",
                                          "S1_over_S2_smallest_grid", "max_rel_at_smallest_grid")})
    return out


# ------------------------------------------------------------------ part 3
def y_none(P):
    return np.ones_like(P), np.ones_like(P)


def sys3(par, t):
    t = np.atleast_1d(np.asarray(t, float))
    n = len(t)
    one = np.ones(n)
    g = par["rb"] ** 2 / 2
    T = np.tile([par["T1"], 1.0, par["T3"]], (n, 1))
    S = np.tile([par["S1"], 1.0, par["S3"]], (n, 1))
    sp1 = dict(kind="kernel", G=g * one, tc=par["S1p"] / g * one, Y=y_none)
    sp2 = dict(kind="kernel", G=g * one, tc=par["S2p"] / g * one, Y=y_none)
    return C.System(T, S, np.ones(n, int), one, [(("between", 0), sp1), (("between", 1), sp2)])


def exact3(par, t, n=N_MAIN):
    """s/U and (s0 - s)/U in the pumped aquifer 2 (core.evaluate, kernel specs Y = (1, 1) for s0)."""
    t = np.atleast_1d(np.asarray(t, float))
    res = C.evaluate(sys3(par, t), n, discrete=True, t=t)
    return res["H"][:, 1], res["e"][0, :, 1]


def task_part3(item):
    idx, x = item
    rb, tcr, T1, T3, S1, S3 = x
    bs = beta_star(rb, P3["tol"])
    out = dict(system=idx, rb=rb, tc_ratio=tcr, T1=T1, T3=T3, S1=S1, S3=S3, tol={})
    for tol in P3["tol"]:
        tk = f"{tol:g}"
        b = bs[tk]["beta"]
        if b is None:
            out["tol"][tk] = dict(beta=None, note=bs[tk].get("note"))
            continue
        S2p = (4 * math.sqrt(2) * b / (rb * (1 + math.sqrt(tcr)))) ** 2
        par = dict(rb=rb, T1=T1, T3=T3, S1=S1, S3=S3, S1p=tcr * S2p, S2p=S2p)
        g = rb ** 2 / 2
        tcs = [par["S1p"] / g, S2p / g, 1.0]
        tau = np.logspace(math.log10(1e-3 * min(tcs)), math.log10(1e3 * max(tcs)),
                          int(round(math.log10(1e6 * max(tcs) / min(tcs)) * 10)) + 1)
        wm = window_max(lambda tt: exact3(par, tt), tau, signchange=False)
        beta_chk = sum(rb / (4 * math.sqrt(2)) * math.sqrt(s) for s in (par["S1p"], S2p))
        out["tol"][tk] = dict(beta=b, S1p=par["S1p"], S2p=S2p, beta_check=beta_chk, true_max_rel=wm["value"],
                              ratio=None if wm["value"] is None else wm["value"] / tol, t_at_max=wm.get("t_at_max"),
                              n_negative=wm.get("n_negative_after"), curve_value_at_beta=bs[tk]["value_at_beta"])
    return out


# ------------------------------------------------------------------ part 5
def sys5(kind, Sp, rb, t):
    t = np.atleast_1d(np.asarray(t, float))
    n = len(t)
    one = np.ones(n)
    sp = dict(kind="kernel", G=one, tc=Sp * one, Y=y_none)
    r = rb * one
    if kind == "two":
        return C.System(np.ones((n, 2)), np.ones((n, 2)), np.ones(n, int), r, [(("between", 0), sp)])
    return C.System(one[:, None], one[:, None], np.zeros(n, int), r, [(("top", "const"), sp)])


def part5():
    out, rows = {}, []
    for kind in ("two", "one"):
        out[kind] = {}
        for rb in P5["r_over_B"]:
            for Sp in P5["Sp_over_S"]:
                tq = np.array(P5["t_over_tc"], float)
                res = C.evaluate(sys5(kind, Sp, rb, tq * Sp), N_MAIN, discrete=True, t=tq * Sp)
                chk = C.evaluate(sys5(kind, Sp, rb, tq * Sp), N_CHECK, discrete=True, t=tq * Sp)
                H, D = res["H"], res["e"][0]
                names = ["neighbour", "pumped"] if kind == "two" else ["pumped"]
                for ia, name in enumerate(names):
                    lst = []
                    for it, tv in enumerate(tq):
                        s, d = float(H[it, ia]), float(D[it, ia])
                        s0 = s + d
                        small = s < SMIN
                        e = dict(t_over_tc=float(tv), D=d, s=s, s0=s0, small=bool(small),
                                 D_over_s_pct=None if small else 100 * d / s,
                                 D_over_s0_pct=None if small else 100 * d / s0,
                                 talbot24_abs_diff=float(abs(chk["e"][0][it, ia] - d)))
                        lst.append(e)
                        rows.append(dict(part=5, model=kind, aquifer=name, r_over_B=rb, Sp_over_S=Sp, **e))
                    out[kind][f"rb={rb:g}|Sp={Sp:g}|{name}"] = lst
    return out, rows


# ------------------------------------------------------------------ part 4
def part4():
    out = dict(exact_case_a={}, curve_model={})
    for b in P4["exact_case_a"]["beta"]:
        lst = []
        for rb in P4["r_over_B"]:
            ratio = (2 * math.sqrt(2) * b / rb) ** 2
            P = R11F.point("a", ratio, rb)
            tm = R11F.time_max(P, R11F.LIMITS["1mm"])
            lst.append(dict(r_over_B=rb, S1p_over_S2=ratio, beta_setup=P["setup"]["beta"], max_rel=tm["max_rel"],
                            max_pct=None if tm["max_rel"] is None else 100 * tm["max_rel"],
                            t_over_tc1=tm.get("t_over_tc1"), max_at_limit_time=tm.get("max_at_limit_time")))
        out["exact_case_a"][f"{b:g}"] = lst
    for lab, bf in (("beta=0.01", lambda rb: 0.01), ("beta=0.1", lambda rb: 0.1),
                    ("Sp_over_S=0.01", lambda rb: rb * 0.1 / 4)):
        lst = []
        for rb in P4["r_over_B"]:
            cm = curve_max(bf(rb), rb)
            lst.append(dict(r_over_B=rb, beta=bf(rb), max_rel=cm["value"],
                            max_pct=None if cm["value"] is None else 100 * cm["value"], t_at_max=cm.get("t_at_max"),
                            sign_change_before_s_min=cm.get("sign_change_before_s_min")))
        out["curve_model"][lab] = lst
    return out


# ------------------------------------------------------------------ checks
def hantush_check():
    """curve model s/U against r1_classical_criterion.hantush_H (u = 1/(4 tau))."""
    rows = []
    for beta in (0.001, 0.01, 0.1, 1.0):
        for tau in (0.03, 0.3, 3.0, 30.0):
            s, _ = curve_vals(beta, 1.0, [tau])
            h = R1.hantush_H(1.0 / (4 * tau), beta)
            rows.append(dict(beta=beta, tau=tau, talbot=float(s[0]), hantush_H=h, rel_diff=abs(s[0] - h) / h))
    return dict(rows=rows, max_rel_diff=max(r["rel_diff"] for r in rows))


def compare_expected(p2, p3s, p4, p5):
    off, rows = [], []

    def add(item, v, e):
        if e is None:
            return
        if isinstance(e, str) or v is None or isinstance(v, str):
            d = None
            bad = str(v) != str(e)
        else:
            d = abs(v - e) / abs(e) if e != 0 else abs(v)
            bad = d > 0.05 if e != 0 else abs(v) > 0.0005
        rows.append(dict(item=item, value=v, expected=e, rel_diff=d, off_more_5pct=bool(bad)))
        if bad:
            off.append(rows[-1])
    e2 = EXP["A2_2"]
    for tk in ("0.01", "0.02", "0.05", "0.1"):
        for rb, ev in zip(e2["r_over_B"], e2[tk]):
            rec = next(x for x in p2 if abs(x["rb"] - rb) < 1e-12)
            add(f"A2.2 tol={tk} r/B={rb:g} beta*", rec["beta_star"][f"{float(tk):g}"]["beta"], ev)
    e3 = EXP["A2_3"]
    for tk in ("0.01", "0.05"):
        for q in ("median", "q95", "max"):
            add(f"A2.3 tol={tk} {q}", p3s[f"{float(tk):g}"][q], e3[tk][q])
        add(f"A2.3 tol={tk} below_1", p3s[f"{float(tk):g}"]["n_below_1"], e3["below_1"])
    e4 = EXP["A2_4"]
    for key, src, lab in (("exact_beta_0.01_pct", p4["exact_case_a"]["0.01"], "exact beta=0.01"),
                          ("exact_beta_0.1_pct", p4["exact_case_a"]["0.1"], "exact beta=0.1"),
                          ("curve_beta_0.01_pct", p4["curve_model"]["beta=0.01"], "curve beta=0.01"),
                          ("curve_beta_0.1_pct", p4["curve_model"]["beta=0.1"], "curve beta=0.1"),
                          ("curve_Sp_over_S_0.01_pct", p4["curve_model"]["Sp_over_S=0.01"], "curve S'/S=0.01")):
        for rec, ev in zip(src, e4[key]):
            add(f"A2.4 {lab} r/B={rec['r_over_B']:g} %", rec["max_pct"], ev)
    e5 = EXP["A2_5"]
    tq = e5["t_over_tc"]
    for aq in ("pumped", "neighbour"):
        for Sp, lst in e5["two_aquifers_rB_0.1"][aq].items():
            got = p5["two"][f"rb=0.1|Sp={float(Sp):g}|{aq}"]
            for it, ev in enumerate(lst):
                g = got[it]
                add(f"A2.5 two r/B=0.1 {aq} S'/S={Sp} t/tc={tq[it]:g} D", g["D"], ev[0])
                add(f"A2.5 two r/B=0.1 {aq} S'/S={Sp} t/tc={tq[it]:g} D/s %",
                    "s small" if g["small"] else g["D_over_s_pct"], ev[1])
                add(f"A2.5 two r/B=0.1 {aq} S'/S={Sp} t/tc={tq[it]:g} D/s0 %",
                    "s small" if g["small"] else g["D_over_s0_pct"], ev[2])
    for aq in ("pumped", "neighbour"):
        for Sp, ev in e5["two_aquifers_rB_0.5_t_0.5tc"][aq].items():
            g = p5["two"][f"rb=0.5|Sp={float(Sp):g}|{aq}"][1]
            add(f"A2.5 two r/B=0.5 {aq} S'/S={Sp} t/tc=0.5 D", g["D"], ev)
    for Sp, lst in e5["one_aquifer_rB_0.1"].items():
        got = p5["one"][f"rb=0.1|Sp={float(Sp):g}|pumped"]
        for it, ev in enumerate(lst):
            add(f"A2.5 one r/B=0.1 S'/S={Sp} t/tc={tq[it]:g} D", got[it]["D"], ev)
    return rows, off


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    extra = [K.ROOT / "experiments" / "revision" / f for f in ("r11_contours_fast.py", "r11_h1_contours.py",
                                                               "r1_classical_criterion.py")]
    extra += [K.ROOT / "configs" / "r11_fast.json", K.ROOT / "configs" / "r11_h1_contours.json"]
    run = K.Run(__file__, "a2_criterion", extra=extra)
    nw, info = K.workers()
    run.log(f"A2: s_min/U = {SMIN}; workers {nw} ({info})")
    hc = hantush_check()
    run.log(f"curve model vs r1 hantush_H: largest rel diff {hc['max_rel_diff']:.2e}")
    rng = np.random.default_rng(P3["seed"])
    R = P3["ranges"]
    keys = [("r_over_B", "rb"), ("tc_ratio", "tc"), ("T1_T3_over_T2", "T1"), ("T1_T3_over_T2", "T3"),
            ("S1_S3_over_S2", "S1"), ("S1_S3_over_S2", "S3")]
    lo = np.array([math.log10(R[k][0]) for k, _ in keys])
    hi = np.array([math.log10(R[k][1]) for k, _ in keys])
    X = 10.0 ** (lo + (hi - lo) * rng.random((P3["n_systems"], len(keys))))
    with ProcessPoolExecutor(nw) as ex:
        f1 = ex.map(task_part1, RB1)
        f2 = ex.map(task_part2, RB2)
        f3 = ex.map(task_part3, list(enumerate(X.tolist())), chunksize=8)
        p1 = [c for lst in f1 for c in lst]
        run.log(f"part 1: {len(p1)} contours, found {sum(bool(c['found']) for c in p1)}")
        p2 = list(f2)
        run.log("part 2: beta* at r/B = 0.01, 0.03, 0.1, 0.3, 1: " + "; ".join(
            f"{tk}: " + ", ".join(f"{next(x for x in p2 if abs(x['rb'] - rb) < 1e-12)['beta_star'][tk]['beta']:.5f}"
                                  for rb in (0.01, 0.03, 0.1, 0.3, 1.0)) for tk in ("0.01", "0.02", "0.05", "0.1")))
        p3 = list(f3)
    p3s = {}
    for tol in P3["tol"]:
        tk = f"{tol:g}"
        rr = np.array([x["tol"][tk]["ratio"] for x in p3 if x["tol"][tk].get("ratio") is not None])
        nn = sum(1 for x in p3 if x["tol"][tk].get("ratio") is None)
        worst = max(p3, key=lambda x: x["tol"][tk].get("ratio") or -1)
        p3s[tk] = dict(n=int(len(rr)), n_none=int(nn), median=float(np.median(rr)), q95=float(np.quantile(rr, 0.95)),
                       max=float(rr.max()), min=float(rr.min()), n_below_1=int(np.sum(rr < 1)),
                       worst_system=dict(system=worst["system"], rb=worst["rb"], tc_ratio=worst["tc_ratio"],
                                         T1=worst["T1"], T3=worst["T3"], S1=worst["S1"], S3=worst["S3"],
                                         beta=worst["tol"][tk]["beta"]),
                       max_beta_check_rel=max(abs(x["tol"][tk]["beta_check"] - x["tol"][tk]["beta"]) / x["tol"][tk]["beta"]
                                              for x in p3 if x["tol"][tk].get("beta") is not None),
                       n_negative_any=int(sum(1 for x in p3 if (x["tol"][tk].get("n_negative") or 0) > 0)))
        run.log(f"part 3 tol {tk}: median {p3s[tk]['median']:.4f}, q95 {p3s[tk]['q95']:.4f}, max {p3s[tk]['max']:.4f}, "
                f"min {p3s[tk]['min']:.4f}, below 1: {p3s[tk]['n_below_1']}, none {nn}")
    p4 = part4()
    for b, lst in p4["exact_case_a"].items():
        run.log(f"part 4 exact beta={b}: " + ", ".join(f"{x['max_pct']:.3g}" for x in lst) + " %")
    for lab, lst in p4["curve_model"].items():
        run.log(f"part 4 curve {lab}: " + ", ".join(f"{x['max_pct']:.3g}" for x in lst) + " %")
    p5, rows5 = part5()
    run.log("part 5 done")
    # part 1 against the stored r11 contours (same functions, same configs)
    st = json.loads((K.ROOT / "results/revision/r11_h1_contours.json").read_text(encoding="utf-8"))
    stc = {(c["rb"], c["level"]): c for c in st["results"]["contours"]
           if c["case"] == "a" and c["kind"] == "general" and c["limit"] == "1mm"}
    cmp1 = []
    for c in p1:
        s = stc.get((c["rb"], c["level"]))
        if s is not None and c.get("S1p_over_S2") is not None:
            cmp1.append(dict(rb=c["rb"], level=c["level"], S1p_over_S2=c["S1p_over_S2"], r11=s["S1p_over_S2"],
                             rel_diff=abs(c["S1p_over_S2"] - s["S1p_over_S2"]) / s["S1p_over_S2"]))
    run.log(f"part 1 vs stored r11 contours: {len(cmp1)} points, largest rel diff "
            f"{max((x['rel_diff'] for x in cmp1), default=0):.2e}")
    n24 = max(abs(x["value_n24_at_beta_star"][tk] - x["beta_star"][tk]["value_at_beta"])
              for x in p2 for tk in x["value_n24_at_beta_star"])
    run.log(f"part 2 Talbot 24 vs 28 at beta*: largest abs diff of the relative error {n24:.2e}")
    erows, off = compare_expected(p2, p3s, p4, p5)
    run.log(f"expected values: {len(erows)} compared, {len(off)} off by more than 5 % (or text differs)")
    for x in off:
        run.log(f"   {x}")
    factor = max(p3s[tk]["max"] for tk in p3s)
    rows = [dict(part=1, **{k: c.get(k) for k in ("rb", "level", "S1p_over_S2", "beta", "max_rel", "found")}) for c in p1]
    rows += [dict(part=2, rb=x["rb"], tol=float(tk), beta_star=d["beta"]) for x in p2 for tk, d in x["beta_star"].items()]
    rows += [dict(part=3, system=x["system"], rb=x["rb"], tc_ratio=x["tc_ratio"], T1=x["T1"], T3=x["T3"], S1=x["S1"],
                  S3=x["S3"], tol=float(tk), beta=d.get("beta"), true_max_rel=d.get("true_max_rel"), ratio=d.get("ratio"))
             for x in p3 for tk, d in x["tol"].items()]
    rows += rows5
    out = dict(s_min_over_U=SMIN, part1=dict(contours=p1, comparison_r11=cmp1), part2=p2,
               part3=dict(systems=p3, summary=p3s, factor_largest=factor), part4=p4, part5=p5,
               checks=dict(hantush=hc, talbot24_part2_max_abs=n24), expected_rows=erows, expected_off=off,
               notes=dict(part3=P3["note"], part5=P5["rules"], part4=P4["table_note"]))
    run.save(out, rows, seeds=dict(part3=P3["seed"]), suffix="_repro" if a.repro else "", workers=nw)
    if a.repro:
        cmp = K.compare(K.OUT / "a2_criterion.json", K.OUT / "a2_criterion_repro.json")
        run.log(f"repro comparison: {cmp}")


if __name__ == "__main__":
    main()
