"""The fast-contour stage: storage criterion contours of the pilot stage, part A by a fast method.

Quantity: max over the time window of |s - s0|/s in the pumped aquifer 2 (s: aquitards with elastic yield,
s0: without). Laplace image: closed-form 3x3 system (configs/r11_fast.json, key "image"); inversion in double
precision with the fixed Talbot contour (experiments/aplus/columns.talbot_fixed_multi, n = 28); every contour is
confirmed with a 34-digit mpmath reference (same image, fixed Talbot contour, 44 nodes). Grid, cases, levels,
drawdown limits and the time window come from configs/r11_h1_contours.json through r11_h1_contours (imported; the
import reads the config and hashes files only).

Usage:
  python experiments/revision/r11_contours_fast.py              checks (section 2), contours, confirmations
  python experiments/revision/r11_contours_fast.py --repro      second run without the 34-digit work, compared
  python experiments/revision/r11_contours_fast.py --plot-only  figure from the JSON
"""
import argparse
import glob
import hashlib
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import kv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "aplus"))
import r11_h1_contours as R11  # noqa: E402
import r1_classical_criterion as R1  # noqa: E402
import rcommon as RC  # noqa: E402
import columns as AP  # noqa: E402
from multiaquifer import analytical  # noqa: E402

NAME = "r11_contours_fast"
ROOT = R11.ROOT
CFG_PATH = ROOT / "configs" / "r11_fast.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
BASE = R11.CFG
NUM = CFG["numeric"]
N_D = CFG["inversion"]["double"]["n"]
REF = CFG["inversion"]["reference"]
CHK = CFG["checks"]
OUTS = CFG["outputs"]
LIMITS = R11.LIMITS
LEVELS = R11.LEVELS
RATIOS = R11.RATIOS
LOGF = ROOT / OUTS["log"]
HASHED = [Path(__file__).resolve(), Path(AP.__file__).resolve(), Path(R11.__file__).resolve(),
          Path(RC.__file__).resolve(), Path(R1.__file__).resolve(), Path(analytical.__file__).resolve(),
          CFG_PATH, R11.CFG_PATH]


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def hashes():
    return {str(p.relative_to(ROOT)).replace("\\", "/"): sha256(p) for p in HASHED}


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOGF.parent.mkdir(parents=True, exist_ok=True)
    with open(LOGF, "a", encoding="utf-8") as f:
        f.write(line + "\n")


# ------------------------------------------------------------------ parameters
def point(case, ratio, rb, kind="general"):
    """Parameters of one point; r, S'_s, t_c and beta from r11_h1_contours.setup."""
    v = R11.CASES[case]
    st = R11.setup(case, float(ratio), rb, kind)
    return dict(case=case, kind=kind, rb=rb, ratio=float(ratio), T=list(v["T"]), S=list(v["S"]),
                Kv=list(v["Kv"]), bq=list(v["bq"]), Ss=list(st["Ss"]), tc=list(st["tc"]), r=st["r"],
                Q=R11.Q, setup=st)


def retc(P):
    P["tc"] = [P["bq"][j] ** 2 * P["Ss"][j] / P["Kv"][j] for j in range(2)]
    return P


# ------------------------------------------------------------------ double-precision image and inversion
def _Y(p, tc, swap):
    w = np.sqrt(p * tc)
    den = -np.expm1(-2.0 * w)
    y11 = w * (1.0 + np.exp(-2.0 * w)) / den
    y12 = 2.0 * w * np.exp(-w) / den
    return (y12, y11) if swap else (y11, y12)


def image(P, p, swap=False):
    """s2(p) with (key 's') and without (key 's0') aquitard storage; p: complex array of any shape."""
    p = np.asarray(p, complex)
    T, S = np.asarray(P["T"], float), np.asarray(P["S"], float)
    D = 1.0 / np.sqrt(T)
    out = {}
    for key, storage in (("s", True), ("s0", False)):
        a, d = [], []
        for j in range(2):
            C = P["Kv"][j] / P["bq"][j]
            y11, y12 = _Y(p, P["tc"][j], swap) if storage else (np.ones_like(p), np.ones_like(p))
            a.append(C * y11)
            d.append(C * y12)
        H = np.zeros(p.shape + (3, 3), complex)
        H[..., 0, 0] = p * S[0] + a[0]
        H[..., 1, 1] = p * S[1] + a[0] + a[1]
        H[..., 2, 2] = p * S[2] + a[1]
        H[..., 0, 1] = -d[0]
        H[..., 1, 0] = -d[0]
        H[..., 1, 2] = -d[1]
        H[..., 2, 1] = -d[1]
        Am = D[:, None] * H * D[None, :]
        lam, V = np.linalg.eig(Am)
        Vi = np.linalg.inv(V)
        K = kv(0, P["r"] * np.sqrt(lam))
        out[key] = P["Q"] / (2.0 * np.pi * p * T[1]) * np.sum(V[..., 1, :] * K * Vi[..., :, 1], axis=-1)
    return out


def series(P, t, n=N_D, swap=False):
    t = np.atleast_1d(np.asarray(t, float))
    r = AP.talbot_fixed_multi(lambda p: image(P, p, swap), t, ("s", "s0"), n=n)
    return r["s"], r["s0"]


def e_at(P, t):
    s, s0 = series(P, [t])
    return abs(s[0] - s0[0]) / s[0], float(s[0]), float(s0[0])


# ------------------------------------------------------------------ 34-digit reference
def image_mp(P, p, storage):
    T = [mp.mpf(x) for x in P["T"]]
    S = [mp.mpf(x) for x in P["S"]]
    a, d = [], []
    for j in range(2):
        C = mp.mpf(P["Kv"][j]) / mp.mpf(P["bq"][j])
        if storage:
            w = mp.sqrt(p * mp.mpf(P["tc"][j]))
            e2 = mp.exp(-2 * w)
            a.append(C * w * (1 + e2) / (1 - e2))
            d.append(C * 2 * w * mp.exp(-w) / (1 - e2))
        else:
            a.append(C)
            d.append(C)
    H = mp.matrix(3, 3)
    H[0, 0] = p * S[0] + a[0]
    H[1, 1] = p * S[1] + a[0] + a[1]
    H[2, 2] = p * S[2] + a[1]
    H[0, 1] = -d[0]
    H[1, 0] = -d[0]
    H[1, 2] = -d[1]
    H[2, 1] = -d[1]
    Dm = [1 / mp.sqrt(x) for x in T]
    Am = mp.matrix(3, 3)
    for i in range(3):
        for k in range(3):
            Am[i, k] = Dm[i] * H[i, k] * Dm[k]
    E, ER = mp.eig(Am)
    ERi = mp.inverse(ER)
    r = mp.mpf(P["r"])
    tot = sum(ER[1, k] * mp.besselk(0, r * mp.sqrt(E[k])) * ERi[k, 1] for k in range(3))
    return mp.mpf(P["Q"]) / (2 * mp.pi * p * T[1]) * tot


def talbot_mp(F, t, n):
    """Fixed Talbot contour in mpmath, same formula as columns.talbot_fixed; F returns a tuple."""
    t = mp.mpf(t)
    r = mp.mpf(2 * n) / (5 * t)
    acc = [mp.mpf(0.5) * mp.exp(r * t) * v for v in F(r)]
    for k in range(1, n):
        th = mp.mpf(k) * mp.pi / n
        cot = mp.cos(th) / mp.sin(th)
        sk = mp.mpc(r * th * cot, r * th)
        sig = th + (th * cot - 1) * cot
        wk = mp.exp(t * sk) * mp.mpc(1, sig)
        acc = [a + wk * v for a, v in zip(acc, F(sk))]
    return [mp.re(a) * r / n for a in acc]


def ref_pair(P, t):
    with mp.workdps(REF["dps"]):
        s, s0 = talbot_mp(lambda p: (image_mp(P, p, True), image_mp(P, p, False)), t, REF["n"])
        return float(s), float(s0), float(abs(s - s0) / s)


def dehoog_pair(P, t):
    with mp.workdps(REF["dps"]):
        s = mp.re(mp.invertlaplace(lambda p: image_mp(P, p, True), mp.mpf(t), method="dehoog"))
        s0 = mp.re(mp.invertlaplace(lambda p: image_mp(P, p, False), mp.mpf(t), method="dehoog"))
        return float(s), float(s0), float(abs(s - s0) / s)


# ------------------------------------------------------------------ time maximum
def window(P):
    t = R11.times(P["tc"])
    s, s0 = series(P, t)
    return t, s, s0


def time_max(P, lim, win=None):
    """Refined maximum of |s - s0|/s over the window nodes with s >= lim (configs/r11_fast.json, time_maximum)."""
    t, s, s0 = window(P) if win is None else win
    ok = s >= lim
    rec = dict(limit_m=lim, reached=bool(ok.any()), n_window=int(len(t)))
    if not ok.any():
        rec["max_rel"] = None
        return rec
    i = int(np.argmax(ok))
    if i > 0:
        x = brentq(lambda x: series(P, [np.exp(x)])[0][0] - lim, np.log(t[i - 1]), np.log(t[i]),
                   xtol=NUM["limit_time_xtol_ln_t"])
        tl = float(np.exp(x))
        sl, s0l = series(P, [tl])
        tn = np.concatenate([[tl], t[i:]])
        sn = np.concatenate([sl, s[i:]])
        s0n = np.concatenate([s0l, s0[i:]])
    else:
        tl = None
        tn, sn, s0n = t, s, s0
    e = np.abs(sn - s0n) / sn
    k = int(np.argmax(e))
    lo, hi = tn[max(k - 1, 0)], tn[min(k + 1, len(tn) - 1)]
    res = minimize_scalar(lambda x: -e_at(P, np.exp(x))[0], bounds=(np.log(lo), np.log(hi)), method="bounded",
                          options=dict(xatol=NUM["refine_xatol_ln_t"]))
    if -float(res.fun) > e[k]:
        tmax = float(np.exp(res.x))
        emax, smax, s0max = e_at(P, tmax)
    else:
        tmax, emax, smax, s0max = float(tn[k]), float(e[k]), float(sn[k]), float(s0n[k])
    rec.update(max_rel=float(emax), signed=(smax - s0max) / smax, t_at_max_d=tmax,
               t_over_tc1=tmax / P["tc"][0], t_over_tc_max=tmax / max(P["tc"]), s_at_max=smax, s0_at_max=s0max,
               t_limit_d=tl, limit_reached_before_window=bool(i == 0),
               max_at_limit_time=bool(tl is not None and tmax == tl),
               max_at_window_start=bool(tl is None and tmax == float(t[0])),
               max_at_window_end=bool(tmax == float(t[-1])), largest_node=k)
    return rec


# ------------------------------------------------------------------ section 2 checks
def draw_points():
    c = CHK["c1_random_vs_reference"]
    rng = np.random.default_rng(c["seed"])
    lg = np.log10
    pts, draws = [], 0
    while len(pts) < c["n_points"]:
        case = c["cases_cycle"][len(pts) % len(c["cases_cycle"])]
        rb = 10 ** rng.uniform(lg(c["r_over_B_general"][0]), lg(c["r_over_B_general"][1]))
        ratio = 10 ** rng.uniform(lg(c["S1_over_S2"][0]), lg(c["S1_over_S2"][1]))
        tt = 10 ** rng.uniform(lg(c["t_over_tc1"][0]), lg(c["t_over_tc1"][1]))
        draws += 1
        P = point(case, ratio, rb)
        t = tt * P["tc"][0]
        s, s0 = series(P, [t])
        if s[0] < LIMITS["1mm"]:
            continue
        pts.append(dict(case=case, r_over_B_general=rb, S1_over_S2=ratio, t_over_tc1=tt, t_d=t,
                        s=float(s[0]), s0=float(s0[0])))
    return pts, draws


def rel(a, b):
    return (a - b) / b


def checks():
    out = {}
    tol1 = CHK["c1_random_vs_reference"]["tolerance_rel"]
    pts, draws = draw_points()
    log(f"c1: {len(pts)} points from {draws} draws; 34-digit reference ...")
    for q in pts:
        P = point(q["case"], q["S1_over_S2"], q["r_over_B_general"])
        q["ref_s"], q["ref_s0"], _ = ref_pair(P, q["t_d"])
        q["rel_s"], q["rel_s0"] = rel(q["s"], q["ref_s"]), rel(q["s0"], q["ref_s0"])
        sw_s, sw_s0 = series(P, [q["t_d"]], swap=True)
        q["swapped_rel_s"], q["swapped_rel_s0"] = rel(float(sw_s[0]), q["ref_s"]), rel(float(sw_s0[0]), q["ref_s0"])
        vals = {n: series(P, [q["t_d"]], n=n) for n in CHK["c2_node_count"]["n"]}
        ns = list(vals)
        q["node_count_max_rel"] = max(abs(rel(float(vals[a][j][0]), float(vals[b][j][0])))
                                      for a in ns for b in ns if a != b for j in (0, 1))
    m1s = max(abs(q["rel_s"]) for q in pts)
    m1s0 = max(abs(q["rel_s0"]) for q in pts)
    out["c1_random_vs_reference"] = dict(points=pts, n_draws=draws, max_abs_rel_s=m1s, max_abs_rel_s0=m1s0,
                                         tolerance_rel=tol1, passed=bool(max(m1s, m1s0) <= tol1))
    m2 = max(q["node_count_max_rel"] for q in pts)
    out["c2_node_count"] = dict(n=CHK["c2_node_count"]["n"], max_abs_rel=m2,
                                tolerance_rel=CHK["c2_node_count"]["tolerance_rel"],
                                passed=bool(m2 <= CHK["c2_node_count"]["tolerance_rel"]))
    m6 = max(max(abs(q["swapped_rel_s"]), abs(q["swapped_rel_s0"])) for q in pts)
    out["c6_deliberate_error"] = dict(error=CHK["c6_deliberate_error"]["error"], max_abs_rel_s_swapped=m6,
                                      max_abs_rel_s_only=max(abs(q["swapped_rel_s"]) for q in pts),
                                      c1_would_pass=bool(m6 <= tol1), passed=bool(m6 > tol1),
                                      note="passed = check c1 fails with the error (the error is detected)")
    log(f"c1 max rel s {m1s:.3e}, s0 {m1s0:.3e}; c2 {m2:.3e}; c6 swapped {m6:.3e}")

    # c3: Laplace image against multiaquifer.analytical.multi_aquifer_laplace at real p
    c3 = CHK["c3_analytical_laplace"]
    rows3 = []
    for case in c3["cases"]:
        P = point(case, 1.0, 0.1)
        dec = NUM["c3_decades_beyond_tc"]
        ps = np.logspace(np.log10(10.0 ** -dec / max(P["tc"])), np.log10(10.0 ** dec / min(P["tc"])), c3["n_p"])
        mine = image(P, ps.astype(complex))
        for j, pv in enumerate(ps):
            e1 = analytical.multi_aquifer_laplace(P["r"], pv, P["T"], P["S"], P["Kv"], P["bq"], P["Ss"], [0, P["Q"], 0])[1]
            e0 = analytical.multi_aquifer_laplace(P["r"], pv, P["T"], P["S"], P["Kv"], P["bq"], [0.0, 0.0], [0, P["Q"], 0])[1]
            rows3.append(dict(case=case, p=float(pv), rel_s=float(rel(mine["s"][j].real, e1)),
                              rel_s0=float(rel(mine["s0"][j].real, e0)),
                              imag_over_real=float(abs(mine["s"][j].imag) / abs(mine["s"][j].real))))
    m3 = max(max(abs(r["rel_s"]), abs(r["rel_s0"])) for r in rows3)
    out["c3_analytical_laplace"] = dict(rows=rows3, max_abs_rel=m3, tolerance_rel=c3["tolerance_rel"],
                                    passed=bool(m3 <= c3["tolerance_rel"]))

    # c4: Theis limit
    c4 = CHK["c4_theis"]
    P = point(c4["case"], c4["S1_over_S2"], 0.1)
    P["Kv"] = list(c4["Kv_m_d"])
    P["r"] = c4["r_m"]
    retc(P)
    lo, hi = NUM["c4_log10_t_range_d"]
    tt = np.logspace(lo, hi, int(round((hi - lo) * NUM["c4_times_per_decade"])) + 1)
    s, s0 = series(P, tt)
    th = analytical.theis(P["r"], tt, P["T"][1], P["S"][1], P["Q"])
    m = th >= LIMITS["1mm"]
    r4 = np.abs(s[m] - th[m]) / th[m]
    r40 = np.abs(s0[m] - th[m]) / th[m]
    out["c4_theis"] = dict(t_d=tt[m], rel_s=r4, rel_s0_Kv_tiny=r40, max_abs_rel=float(r4.max()), n_times=int(m.sum()),
                           tolerance_rel=c4["tolerance_rel"], passed=bool(r4.max() <= c4["tolerance_rel"]),
                           note="s0 has no aquitard storage but K' = 1e-30 leakage; recorded only")

    # c5: finished points of r11 run2 (stopped run)
    rows5 = []
    for f in sorted(glob.glob(str(ROOT / "results/revision/r11_run2/r11_cache/*.json"))):
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        if "talbot" not in d.get("task", [None] * 5)[4]:
            continue
        P = point(d["case"], d["ratio"], d["rb"], d["kind"])
        win = window(P)
        for lim in LIMITS:
            old = d["talbot"][lim]
            new = time_max(P, LIMITS[lim], win)
            rows5.append(dict(file=Path(f).name, case=d["case"], kind=d["kind"], rb=d["rb"], S1_over_S2=d["ratio"],
                              limit=lim, run2_max_rel=old["max_rel"], new_max_rel=new["max_rel"],
                              diff_abs=new["max_rel"] - old["max_rel"], run2_t_d=old["t_at_max"],
                              new_t_d=new["t_at_max_d"], t_rel_diff=rel(new["t_at_max_d"], old["t_at_max"]),
                              run2_left_end_is_limit_time=old.get("left_end_is_limit_time"),
                              new_max_at_limit_time=new["max_at_limit_time"]))
    m5 = max(abs(r["diff_abs"]) for r in rows5)
    out["c5_run2_points"] = dict(rows=rows5, n_points=len(rows5) // 2, n_values=len(rows5), max_abs_diff=m5,
                                 max_abs_t_rel_diff=max(abs(r["t_rel_diff"]) for r in rows5),
                                 tolerance_abs=CHK["c5_run2_points"]["tolerance_abs"],
                                 passed=bool(m5 <= CHK["c5_run2_points"]["tolerance_abs"]))

    # c7: epsilon = 0.083 case of r10 (same parameters and nodes)
    ep = BASE["epsilon_check"]["parameters"]
    P = dict(case="epsilon", T=ep["T_m2_d"], S=ep["S"], Kv=ep["Kv_m_d"], bq=ep["bq_m"], Ss=ep["Ss_1_m"],
             Q=ep["Q_m3_d"], r=ep["r_m"])
    retc(P)
    tc = P["tc"][0]
    tn = tc * np.logspace(-NUM["c7_decades"], NUM["c7_decades"], NUM["c7_n_nodes"])
    s, s0 = series(P, tn)
    e = np.abs(s - s0) / s
    k = int(np.argmax(e))
    last = {}
    for thr in (0.05, 0.01):
        ab = np.flatnonzero(e > thr)
        last[f"{thr:g}"] = float(tn[ab[-1]] / tc) if ab.size else None
    r10 = json.loads((ROOT / BASE["epsilon_check"]["reference_file"]).read_text(encoding="utf-8"))
    r10c = next(c for c in r10["results"]["t2_tc_criterion"]["cases"] if c["summary"]["S_multiplier"] == 10.0)
    r10s = r10c["summary"]
    r10curve = np.array([row[1] for row in r10c["rel_diff"]], float)
    ex = CFG["expected"]["c7"]
    same = lambda v, w: v is not None and w is not None and abs(v / w - 1) <= 1e-12  # noqa: E731
    ok7 = (abs(e[k] / ex["max_rel"] - 1) <= NUM["c7_tolerance_rel_max"]
           and same(float(tn[k] / tc), r10s["aquifer2_pumped_t_over_tc_at_max"])
           and same(last["0.05"], r10s["aquifer2_pumped_last_t_over_tc_above_5pct"])
           and same(last["0.01"], r10s["aquifer2_pumped_last_t_over_tc_above_1pct"]))
    out["c7_epsilon"] = dict(t_c_d=tc, max_rel=float(e[k]), t_over_tc_at_max=float(tn[k] / tc),
                             last_t_over_tc_above_5pct=last["0.05"], last_t_over_tc_above_1pct=last["0.01"],
                             rel_diff=e, r10=dict(max_rel=r10s["aquifer2_pumped_max_rel_diff"],
                                                  t_over_tc_at_max=r10s["aquifer2_pumped_t_over_tc_at_max"],
                                                  last_above_5pct=r10s["aquifer2_pumped_last_t_over_tc_above_5pct"],
                                                  last_above_1pct=r10s["aquifer2_pumped_last_t_over_tc_above_1pct"]),
                             max_rel_minus_r10=float(e[k]) - r10s["aquifer2_pumped_max_rel_diff"],
                             max_abs_curve_minus_r10=float(np.nanmax(np.abs(e - r10curve))),
                             passed=bool(ok7))
    return out


# ------------------------------------------------------------------ contours
def cid(case, kind, rb, level, lim):
    return f"{case}|{kind}|rb={rb:g}|{round(level * 100)}%|{lim}"


def scan(case, kind, rb):
    rows = []
    for x in RATIOS:
        P = point(case, x, rb, kind)
        win = window(P)
        rows.append({lim: time_max(P, LIMITS[lim], win) for lim in LIMITS})
    return rows


def contour(case, kind, rb, level, lim, scan_rows, part):
    vals = [r[lim]["max_rel"] for r in scan_rows]
    f = [None if v is None else v - level for v in vals]
    cross = [i for i in range(len(f) - 1)
             if f[i] is not None and f[i + 1] is not None and (f[i] < 0) != (f[i + 1] < 0)]
    rec = dict(id=cid(case, kind, rb, level, lim), part=part, case=case, kind=kind, rb=rb, level=level, limit=lim,
               n_crossings=len(cross), crossings=[])
    if not cross:
        rec.update(found=False, S1_over_S2_smallest_grid=float(RATIOS[0]), max_rel_at_smallest_grid=vals[0])
        return rec
    for i in cross:
        ev = []

        def fx(x):
            tm = time_max(point(case, np.exp(x), rb, kind), LIMITS[lim])
            ev.append((float(np.exp(x)), tm["max_rel"] - level))
            return tm["max_rel"] - level

        x = brentq(fx, np.log(RATIOS[i]), np.log(RATIOS[i + 1]), xtol=NUM["contour_xtol_ln_ratio"])
        ratio = float(np.exp(x))
        P = point(case, ratio, rb, kind)
        tm = time_max(P, LIMITS[lim])
        lp = min((e for e in ev if e[1] < 0), key=lambda e: abs(np.log(e[0]) - x))
        fv = min((e for e in ev if e[1] >= 0), key=lambda e: abs(np.log(e[0]) - x))
        rec["crossings"].append(dict(grid_interval=[float(RATIOS[i]), float(RATIOS[i + 1])],
                                     grid_max_rel=[vals[i], vals[i + 1]], S1_over_S2=ratio, time_max=tm,
                                     setup=P["setup"], deviation_from_level=tm["max_rel"] - level,
                                     last_passing=dict(S1_over_S2=lp[0], max_rel=lp[1] + level),
                                     first_violating=dict(S1_over_S2=fv[0], max_rel=fv[1] + level),
                                     n_evaluations=len(ev)))
    c0 = rec["crossings"][0]
    st, tm = c0["setup"], c0["time_max"]
    rec.update(found=True, S1p_over_S2=st["S1p_over_S2"], S2p_over_S2=st["S2p_over_S2"],
               r_over_B_general=st["r_over_B_general"], r_over_B1=st["r_over_B1"], beta=st["beta"],
               max_rel=tm["max_rel"], signed=tm["signed"], deviation_from_level=c0["deviation_from_level"],
               t_at_max_d=tm["t_at_max_d"], t_over_tc1=tm["t_over_tc1"], t_over_tc_max=tm["t_over_tc_max"],
               max_at_limit_time=tm["max_at_limit_time"], max_at_window_start=tm["max_at_window_start"],
               max_at_window_end=tm["max_at_window_end"], s_at_max=tm["s_at_max"], s0_at_max=tm["s0_at_max"],
               last_passing_S1_over_S2=c0["last_passing"]["S1_over_S2"],
               first_violating_S1_over_S2=c0["first_violating"]["S1_over_S2"],
               within_tolerance=bool(abs(c0["deviation_from_level"]) <= CFG["contour"]["tolerance_abs"]))
    return rec


def contour_specs():
    p1, p2 = BASE["part1"], BASE["part2"]
    specs = [("part1", p1["case"], "general", rb) for rb in p1["r_over_B_general"]]
    specs += [("r1_check", p1["case"], "B1", rb) for rb in p1["r_over_B1_check"]]
    specs += [("part2", c, "general", rb) for c in p2["cases"] for rb in p2["r_over_B_general"]]
    specs += [("part2_B1", "e1", "B1", rb) for rb in p2["r_over_B1_check_case_e1"]]
    return specs


def part3():
    c3, nper = BASE["part3"], CFG["part3"]["nodes_per_decade"]
    lim = LIMITS[c3["drawdown_limit"]]
    rows = []
    for rb in c3["r_over_B_general"]:
        for x in c3["S1_over_S2"]:
            P = point(c3["case"], x, rb)
            tm = time_max(P, lim)
            tc = P["tc"][0]
            lo = np.log10(min(P["tc"])) - BASE["grid"]["window_decades_below_min_tc"]
            hi = np.log10(max(P["tc"])) + BASE["grid"]["window_decades_above_max_tc"]
            tn = np.logspace(lo, hi, int(round((hi - lo) * nper)) + 1)
            s, s0 = series(P, tn)
            keep = s >= lim
            tv, sv, s0v = tn[keep], s[keep], s0[keep]
            if tm["t_limit_d"] is not None:
                _, sl, s0l = e_at(P, tm["t_limit_d"])
                tv = np.concatenate([[tm["t_limit_d"]], tv])
                sv = np.concatenate([[sl], sv])
                s0v = np.concatenate([[s0l], s0v])
            e = np.abs(sv - s0v) / sv
            last = {}
            for thr in c3["thresholds"]:
                ab = np.flatnonzero(e > thr)
                if not ab.size:
                    last[f"{thr:g}"] = dict(value=None, text=CFG["part3"]["never_text"])
                elif ab[-1] == len(tv) - 1:
                    last[f"{thr:g}"] = dict(value=None, text=c3["beyond_window_text"])
                else:
                    j = ab[-1]
                    xr = brentq(lambda z: e_at(P, np.exp(z))[0] - thr, np.log(tv[j]), np.log(tv[j + 1]),
                                xtol=NUM["part3_xtol_ln_t"])
                    v = float(np.exp(xr)) / tc
                    last[f"{thr:g}"] = dict(value=v, text=f"{v:.3g}")
            rows.append(dict(case=c3["case"], r_over_B_general=rb, S1_over_S2=float(x), beta=P["setup"]["beta"],
                             r_over_B1=P["setup"]["r_over_B1"], max_rel=tm["max_rel"], max_percent=100 * tm["max_rel"],
                             t_over_tc_at_max=tm["t_over_tc1"], max_at_limit_time=tm["max_at_limit_time"],
                             max_at_window_end=tm["max_at_window_end"], last_above_5pct=last["0.05"],
                             last_above_1pct=last["0.01"], n_nodes=int(len(tn))))
    return rows


def r1_comparison(contours):
    """R1 values against the new contours, with the diagnosis of configs/r11_fast.json r1_difference_diagnosis."""
    r1 = json.loads((ROOT / "results/revision/r1_classical_criterion.json").read_text(encoding="utf-8"))
    stored = r1["results"]["contours"]["a_paper"]
    lim = "1mm"
    rows = []
    for rb in BASE["part1"]["r_over_B1_check"]:
        refined, discrete = [], []
        for x in R1.RATIOS:
            P = point("a", x, rb, "B1")
            tm = time_max(P, LIMITS[lim])
            refined.append(np.nan if tm["max_rel"] is None else tm["max_rel"])
            tn = R1.times(min(P["tc"]), max(P["tc"]))
            s, s0 = series(P, tn)
            m = s >= LIMITS[lim]
            discrete.append(float(np.max(np.abs(s[m] - s0[m]) / s[m])) if m.any() else np.nan)
        for level in LEVELS:
            key = f"{lim}_{round(level * 100)}pct"
            st = next(e for e in stored[key] if abs(e["r_over_B"] - rb) < 1e-12)
            new = contours[cid("a", "B1", rb, level, lim)]
            a = R1.crossing(R1.RATIOS, refined, level)
            b = R1.crossing(R1.RATIOS, discrete, level)
            rows.append(dict(r_over_B1=rb, level=level, limit=lim, new_contour=new.get("S1p_over_S2"),
                             r1_interpolation_refined_max=a, r1_interpolation_node_max=b,
                             r1_stored=st["S_prime_over_S2"], r1_stored_beta=st["beta"],
                             rel_new_vs_r1_stored=None if st["S_prime_over_S2"] is None or new.get("S1p_over_S2") is None
                             else rel(st["S_prime_over_S2"], new["S1p_over_S2"]),
                             rel_interpolation_effect=None if a is None or new.get("S1p_over_S2") is None
                             else rel(a, new["S1p_over_S2"]),
                             rel_node_max_effect=None if a is None or b is None else rel(b, a),
                             rel_stehfest_effect=None if b is None or st["S_prime_over_S2"] is None
                             else rel(st["S_prime_over_S2"], b)))
    return rows


def part2_table(contours):
    p2 = BASE["part2"]
    rows, worst = [], {}
    for rb in p2["r_over_B_general"]:
        for level in LEVELS:
            for lim in LIMITS:
                a = contours[cid(p2["comparison_case"], "general", rb, level, lim)]
                for c in p2["cases"]:
                    e = contours[cid(c, "general", rb, level, lim)]
                    d = None if not (a.get("found") and e.get("found")) else rel(e["beta"], a["beta"])
                    rows.append(dict(case=c, r_over_B_general=rb, level=level, limit=lim,
                                     S1p_over_S2=e.get("S1p_over_S2"), beta=e.get("beta"),
                                     a_S1p_over_S2=a.get("S1p_over_S2"), a_beta=a.get("beta"), rel_beta_diff=d))
                    if d is not None:
                        k = f"{lim}"
                        worst[k] = max(worst.get(k, 0.0), abs(d))
    rt = p2["rejection_test"]
    viol = [r for r in rows if r["level"] == rt["level"] and r["rel_beta_diff"] is not None
            and abs(r["rel_beta_diff"]) > rt["max_abs_rel_beta_difference"]]
    test = dict(level=rt["level"], max_abs_rel_beta_difference_allowed=rt["max_abs_rel_beta_difference"],
                largest_abs_rel_beta_difference_at_level=max(abs(r["rel_beta_diff"]) for r in rows
                                                             if r["level"] == rt["level"]),
                violations=viol, failed=bool(viol),
                statement=rt["statement_if_failed"] if viol else None)
    return rows, dict(max_abs_rel_beta_diff_by_limit=worst), test


def expected_comparison(contours, p3rows):
    ex = CFG["expected"]
    tol = ex["tolerance_rel"]
    rows = []

    def add(what, computed, expected):
        if isinstance(expected, str) or computed is None or isinstance(computed, str):
            rows.append(dict(item=what, computed=computed, expected=expected, rel_diff=None,
                             above_tolerance=(str(computed) != str(expected))))
            return
        d = rel(computed, expected)
        rows.append(dict(item=what, computed=computed, expected=expected, rel_diff=d, above_tolerance=bool(abs(d) > tol)))

    for rb, lv in ex["part1_a_general_1mm"].items():
        for level, (sp, beta) in lv.items():
            c = contours[cid("a", "general", float(rb), float(level), "1mm")]
            add(f"part1 a general r/B={rb} {level} 1mm S'1/S2", c.get("S1p_over_S2"), sp)
            add(f"part1 a general r/B={rb} {level} 1mm beta", c.get("beta"), beta)
    for rb, lv in ex["part1_a_general_1mm"].items():
        for level, (sp, beta) in lv.items():
            spx = ex["part1_a_general_1cm_differences_only"].get(rb, {}).get(level, sp)
            c = contours[cid("a", "general", float(rb), float(level), "1cm")]
            add(f"part1 a general r/B={rb} {level} 1cm S'1/S2", c.get("S1p_over_S2"), spx)
    for level, d in ex["r1_check_a_B1_1mm"].items():
        for rb, v in d.items():
            c = contours[cid("a", "B1", float(rb), float(level), "1mm")]
            add(f"r1_check a r/B1={rb} {level} 1mm S'1/S2", c.get("S1p_over_S2"), v)
    for case, dd in ex["part2_general_1mm"].items():
        for level, d in dd.items():
            for rb, v in d.items():
                c = contours[cid(case, "general", float(rb), float(level), "1mm")]
                add(f"part2 {case} general r/B={rb} {level} 1mm S'1/S2", c.get("S1p_over_S2"), v)
    for level, (sp, beta) in ex["part2_e1_B1_0.1_1mm"].items():
        c = contours[cid("e1", "B1", 0.1, float(level), "1mm")]
        add(f"part2_B1 e1 r/B1=0.1 {level} 1mm S'1/S2", c.get("S1p_over_S2"), sp)
        add(f"part2_B1 e1 r/B1=0.1 {level} 1mm beta", c.get("beta"), beta)
    for r in p3rows:
        e = ex["part3_a_1mm"].get(f"{r['r_over_B_general']:g}", {}).get(str(float(r["S1_over_S2"])))
        if e is None:
            continue
        tag = f"part3 r/B={r['r_over_B_general']:g} S'1/S2={r['S1_over_S2']:g}"
        add(tag + " max %", r["max_percent"], e[0])
        add(tag + " t/tc at max", r["t_over_tc_at_max"], e[1])
        for k, key in ((2, "last_above_5pct"), (3, "last_above_1pct")):
            v = r[key]["value"] if r[key]["value"] is not None else r[key]["text"]
            add(tag + " " + key, v, e[k])
    return rows


def compute(with_mp=True):
    t0 = time.time()
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    h0 = hashes()
    res = {}
    log(f"start {started}, mode {'main' if with_mp else 'repro'}")
    if with_mp:
        P = point("a", 0.3, 0.1)
        tt = P["tc"][0]
        c = time.perf_counter()
        with mp.workdps(REF["dps"]):
            talbot_mp(lambda p: (image_mp(P, p, True),), tt, REF["n"])
        one = time.perf_counter() - c
        c = time.perf_counter()
        series(P, [tt])
        dbl = time.perf_counter() - c
        res["timing"] = dict(one_reference_inversion_s=one, one_double_inversion_pair_s=dbl,
                             point="a, general r/B 0.1, S'1/S2 0.3, t = t_c")
        log(f"one 34-digit inversion {one:.2f} s (44 nodes); one double inversion of s and s0 {dbl * 1e3:.2f} ms")
        res["checks"] = checks()
        failed = [k for k, v in res["checks"].items() if not v["passed"]]
        res["checks_passed"] = not failed
        log(f"checks: {'all passed' if not failed else 'FAILED ' + ', '.join(failed)}")
        if failed:
            save(res, started, t0, h0, with_mp)
            sys.exit(1)
    specs = contour_specs()
    scans, contours = {}, {}
    for part, case, kind, rb in specs:
        key = f"{case}|{kind}|rb={rb:g}"
        if key not in scans:
            scans[key] = scan(case, kind, rb)
        for level in LEVELS:
            for lim in LIMITS:
                c = contour(case, kind, rb, level, lim, scans[key], part)
                contours[c["id"]] = c
        log(f"{key}: contours done ({time.time() - t0:.0f} s)")
    res["scans"] = {k: dict(S1_over_S2=RATIOS, rows=[{lim: r[lim] for lim in LIMITS} for r in v])
                    for k, v in scans.items()}
    res["contours"] = list(contours.values())
    res["contours_summary"] = dict(
        n=len(contours), n_found=sum(c["found"] for c in contours.values()),
        max_abs_deviation_from_level=max(abs(c["deviation_from_level"]) for c in contours.values() if c["found"]),
        n_with_more_than_one_crossing=sum(c["n_crossings"] > 1 for c in contours.values()),
        n_max_at_limit_time=sum(bool(c.get("max_at_limit_time")) for c in contours.values()),
        n_max_at_window_start=sum(bool(c.get("max_at_window_start")) for c in contours.values()),
        n_max_at_window_end=sum(bool(c.get("max_at_window_end")) for c in contours.values()))
    res["part2_table"], res["part2_beta_summary"], res["part2_rejection_test"] = part2_table(contours)
    res["part3"] = part3()
    log(f"part 3 done ({time.time() - t0:.0f} s)")
    res["r1_comparison"] = r1_comparison(contours)
    log(f"R1 comparison done ({time.time() - t0:.0f} s)")
    res["expected_comparison"] = expected_comparison(contours, res["part3"])
    # Stehfest 12 at every contour (information only)
    st_rows = []
    for c in contours.values():
        if not c["found"]:
            continue
        P = point(c["case"], c["S1p_over_S2"], c["rb"], c["kind"])
        s, s0 = R11.stehfest(c["case"], P["Ss"], P["r"], np.array([c["t_at_max_d"]]))
        e = abs(s[0] - s0[0]) / s[0]
        st_rows.append(dict(id=c["id"], stehfest_max_rel=float(e), diff_abs_double_minus_stehfest=c["max_rel"] - float(e),
                            rel_diff_s_double_vs_stehfest=rel(c["s_at_max"], float(s[0]))))
    res["stehfest_info"] = dict(rows=st_rows, max_abs_diff=max(abs(r["diff_abs_double_minus_stehfest"]) for r in st_rows))
    if with_mp:
        tolc = CFG["confirmation"]["tolerance_abs"]
        conf = []
        for c in contours.values():
            if not c["found"]:
                continue
            P = point(c["case"], c["S1p_over_S2"], c["rb"], c["kind"])
            s, s0, e = ref_pair(P, c["t_at_max_d"])
            conf.append(dict(id=c["id"], ref_s=s, ref_s0=s0, ref_max_rel=e, double_max_rel=c["max_rel"],
                             diff_abs=c["max_rel"] - e, passed=bool(abs(c["max_rel"] - e) <= tolc)))
        res["confirmation"] = dict(rows=conf, n=len(conf), max_abs_diff=max(abs(r["diff_abs"]) for r in conf),
                                   tolerance_abs=tolc, all_passed=all(r["passed"] for r in conf))
        log(f"34-digit confirmation of {len(conf)} contours: max |diff| {res['confirmation']['max_abs_diff']:.3e} "
            f"({time.time() - t0:.0f} s)")
        dh = []
        for q in CFG["inversion"]["dehoog"]["points"]:
            c = contours[cid(q["case"], q["kind"], q["rb"], q["level"], q["limit"])]
            P = point(c["case"], c["S1p_over_S2"], c["rb"], c["kind"])
            s, s0, e = dehoog_pair(P, c["t_at_max_d"])
            dh.append(dict(id=c["id"], dehoog_s=s, dehoog_s0=s0, dehoog_max_rel=e, double_max_rel=c["max_rel"],
                           diff_abs=c["max_rel"] - e,
                           passed=bool(abs(c["max_rel"] - e) <= CFG["inversion"]["dehoog"]["tolerance_abs"])))
        res["dehoog_check"] = dict(rows=dh, max_abs_diff=max(abs(r["diff_abs"]) for r in dh),
                                   all_passed=all(r["passed"] for r in dh))
        log(f"de Hoog at {len(dh)} points: max |diff| {res['dehoog_check']['max_abs_diff']:.3e}")
    return save(res, started, t0, h0, with_mp)


def strip_mp(r):
    return {k: v for k, v in r.items() if k not in ("timing", "checks", "checks_passed", "confirmation", "dehoog_check")}


def save(res, started, t0, h0, with_mp):
    h1 = hashes()
    data = dict(script=NAME, work_stage=CFG["work_stage"], mode="main" if with_mp else "repro", config=CFG, base_config=BASE,
                config_files=["configs/r11_fast.json", "configs/r11_h1_contours.json"], git=R11.git_commit(),
                hashes_start=h0, hashes_end=h1, hashes_equal=h0 == h1, run_valid=h0 == h1, versions=AP.versions(),
                started=started, wall_time_s=round(time.time() - t0, 2),
                seeds=dict(c1_random_points=CHK["c1_random_vs_reference"]["seed"]), results=res)
    fn = ROOT / (OUTS["json"] if with_mp else OUTS["repro"])
    if not with_mp:
        main = json.loads((ROOT / OUTS["json"]).read_text(encoding="utf-8"))
        cmp = AP.compare_obj(strip_mp(main["results"]), strip_mp(res))
        data["comparison_with_main_run"] = dict(main_started=main["started"], **cmp,
                                                passed=bool(cmp["max_rel_difference"] < 1e-12))
        log(f"repro vs main: max rel difference {cmp['max_rel_difference']:.3e} at {cmp['where']} "
            f"({cmp['n_numbers']} numbers)")
    fn.write_text(json.dumps(AP.jsonable(data), indent=1), encoding="utf-8")
    if with_mp and "contours" in res:
        keys = ["id", "part", "case", "kind", "rb", "level", "limit", "found", "S1p_over_S2", "S2p_over_S2",
                "r_over_B_general", "r_over_B1", "beta", "max_rel", "signed", "deviation_from_level", "t_at_max_d",
                "t_over_tc1", "t_over_tc_max", "max_at_limit_time", "max_at_window_start", "max_at_window_end",
                "n_crossings", "last_passing_S1_over_S2", "first_violating_S1_over_S2", "max_rel_at_smallest_grid"]
        conf = {r["id"]: r for r in res.get("confirmation", {}).get("rows", [])}
        rows = [dict({k: c.get(k) for k in keys}, confirmation_diff_abs=conf.get(c["id"], {}).get("diff_abs"))
                for c in res["contours"]]
        RC.write_csv(ROOT / OUTS["csv"], rows)
    log(f"saved {fn.relative_to(ROOT)}; hashes equal {h0 == h1}; wall {data['wall_time_s']} s")
    return data


# ------------------------------------------------------------------ figure (from the JSON only)
def plot():
    d = json.loads((ROOT / OUTS["json"]).read_text(encoding="utf-8"))
    cons = [c for c in d["results"]["contours"] if c["kind"] == "general" and c["limit"] == "1mm" and c["found"]]
    plt, U, series_style, logaxes = AP.figure_tools()
    import matplotlib.ticker as mt
    from matplotlib.lines import Line2D
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.95), layout="constrained")
    cases = ["a", "e1", "e2"]
    # overlapping curves: nested markers so that all three cases stay visible
    # a: large hollow circle (bottom), e2: medium hollow triangle, e1: small filled square (top)
    look = {"a": dict(ms=8.5, hollow=True, lw=2.2, z=2), "e2": dict(ms=6.0, hollow=True, lw=1.2, z=3),
            "e1": dict(ms=2.4, hollow=False, lw=0.8, z=4)}
    labels = {"a": "a: equal aquitards", "e1": "e1: unequal", "e2": "e2: e1 swapped"}
    rows = []
    for ci, case in enumerate(cases):
        st, lk = series_style(ci), look[case]
        mfc = "none" if lk["hollow"] else st["color"]
        for level, ls in ((0.05, "-"), (0.01, "--")):
            cc = sorted((c for c in cons if c["case"] == case and abs(c["level"] - level) < 1e-12), key=lambda c: c["rb"])
            x = [c["r_over_B_general"] for c in cc]
            for ax, key in ((axs[0], "S1p_over_S2"), (axs[1], "beta")):
                ax.plot(x, [c[key] for c in cc], color=st["color"], ls=ls, marker=st["marker"], mfc=mfc,
                        mec=st["color"], mew=1.0, ms=lk["ms"], lw=lk["lw"], zorder=lk["z"])
            rows += [dict(case=case, level=level, limit="1mm", r_over_B_general=c["r_over_B_general"],
                          S1p_over_S2=c["S1p_over_S2"], beta=c["beta"], contour_id=c["id"]) for c in cc]
    for ax, lab in ((axs[0], r"$S'_1/S_2$ at the contour"), (axs[1], r"$\beta$ at the contour")):
        logaxes(ax)
        ax.set_xlabel(r"general $r/B$ (–)")
        ax.set_ylabel(lab + " (–)")
    for ax, ticks in ((axs[0], [0.003, 0.01, 0.03, 0.1, 0.3, 1.0]), (axs[1], [0.001, 0.002, 0.005, 0.01, 0.02, 0.05])):
        ax.yaxis.set_major_locator(mt.FixedLocator(ticks))
        ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    hs = [Line2D([], [], color=series_style(i)["color"], marker=series_style(i)["marker"], ls="none", mew=1.0,
                 ms={"a": 6.0, "e2": 5.0, "e1": 3.5}[c], mfc="none" if look[c]["hollow"] else series_style(i)["color"],
                 mec=series_style(i)["color"], label=labels[c]) for i, c in enumerate(cases)]
    hs += [Line2D([], [], color="0.25", ls="-", label=r"5% level"), Line2D([], [], color="0.25", ls="--", label=r"1% level")]
    fig.legend(handles=hs, loc="outside upper center", ncol=5, fontsize=7.5, handlelength=2.0, columnspacing=1.2)
    U.panel_letter(axs[0], "(a)")
    U.panel_letter(axs[1], "(b)")
    fig_png = ROOT / CFG["outputs"]["figure_png"]
    fig_png.parent.mkdir(parents=True, exist_ok=True)
    U.save_figure(fig, str(fig_png))
    RC.write_csv(ROOT / OUTS["figure_csv"], rows)
    (ROOT / OUTS["figure_sources"]).write_text(json.dumps(dict(
        figure=OUTS["figure_png"], figure_pdf=OUTS["figure_pdf"], source_json=OUTS["json"],
        source_sha256=sha256(ROOT / OUTS["json"]), data_csv=OUTS["figure_csv"], script=f"experiments/revision/{NAME}.py",
        git=R11.git_commit(), selection="contours with general r/B, 1 mm limit, levels 5% and 1%"), indent=1),
        encoding="utf-8")
    log(f"figure {OUTS['figure_png']} ({len(rows)} points)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args()
    if a.plot_only:
        plot()
    elif a.repro:
        compute(with_mp=False)
    else:
        compute(with_mp=True)
