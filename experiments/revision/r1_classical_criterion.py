"""R1 (audit H1): the storage criterion in classical variables S'/S2 and r/B (Hantush 1960 beta).

Quantity: max over the time window of |s - s0| / s in the pumped aquifer 2, where s includes
aquitard storage and s0 does not (Laplace reference, Stehfest 12). Window t = t_c 10^[-3, 3],
10 points per decade, t_c recomputed from each case's own S'_s. Times with s below a drawdown
limit (1 mm or 1 cm, separately) are excluded.
Usage: python experiments/revision/r1_classical_criterion.py [--plot-only]
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import erfc, exp1

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rcommon as C  # noqa: E402
from multiaquifer import analytical  # noqa: E402

NAME = "r1_classical_criterion"
T_BASE = [200.0, 100.0, 300.0]
S_BASE = [2e-4, 1e-4, 3e-4]
KV_BASE = [1e-3, 1e-3]
BQ_BASE = [5.0, 5.0]
Q = 500.0
RATIOS = np.logspace(-2, 2, 25)          # S'/S2, 6 points per decade
RB = [0.01, 0.03, 0.1, 0.3, 1.0]
LIMITS = {"1mm": 1e-3, "1cm": 1e-2}
PTS_PER_DECADE = 10

# variants: T, S, K', b', ratio S's2/S's1 (aquitard 2 relative to aquitard 1)
VARIANTS = {
    "a_paper": dict(T=T_BASE, S=S_BASE, Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "b_S13_x0.1": dict(T=T_BASE, S=[2e-5, 1e-4, 3e-5], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "b_S13_x10": dict(T=T_BASE, S=[2e-3, 1e-4, 3e-3], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "b_S13_x1000": dict(T=T_BASE, S=[2e-1, 1e-4, 3e-1], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "c_S1_0.1": dict(T=T_BASE, S=[0.1, 1e-4, 3e-4], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "d_T13_10": dict(T=[10.0, 100.0, 10.0], S=S_BASE, Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    "d_T13_1000": dict(T=[1000.0, 100.0, 1000.0], S=S_BASE, Kv=KV_BASE, bq=BQ_BASE, ss2=1.0),
    # two different aquitards: aquitard 2 has K' x0.2, b' x2, S'_s x0.5 (same S' = S'_s b')
    "e_two_aquitards": dict(T=T_BASE, S=S_BASE, Kv=[1e-3, 2e-4], bq=[5.0, 10.0], ss2=0.5),
}


def times(tc_min, tc_max):
    lo, hi = np.log10(tc_min) - 3, np.log10(tc_max) + 3
    n = int(round((hi - lo) * PTS_PER_DECADE)) + 1
    return np.logspace(lo, hi, n)


def setup(v, ratio, rb):
    """Aquitard properties for S'_1/S2 = ratio; r from r/B with B = sqrt(T2 b'_1 / K'_1)."""
    S2 = v["S"][1]
    Ss1 = ratio * S2 / v["bq"][0]
    Ss = [Ss1, Ss1 * v["ss2"]]
    tc = [v["bq"][k] ** 2 * Ss[k] / v["Kv"][k] for k in range(2)]
    B = [np.sqrt(v["T"][1] * v["bq"][k] / v["Kv"][k]) for k in range(2)]
    r = rb * B[0]
    Sp = [Ss[k] * v["bq"][k] for k in range(2)]
    beta = sum(r / (4 * B[k]) * np.sqrt(Sp[k] / S2) for k in range(2))
    beta_eps = sum(r / (4 * B[k]) * np.sqrt(Sp[k] / sum(v["S"])) for k in range(2))
    return Ss, tc, B, r, beta, beta_eps


def max_rel_diff(v, Ss, r, t, layer=1):
    s = analytical.multi_aquifer(r, t, v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0])[:, layer]
    s0 = analytical.multi_aquifer(r, t, v["T"], v["S"], v["Kv"], v["bq"], [0.0, 0.0], [0, Q, 0])[:, layer]
    out = {}
    for key, lim in LIMITS.items():
        m = s >= lim
        if m.any():
            e = np.abs(s[m] - s0[m]) / s[m]
            k = int(np.argmax(e))
            out[key] = {"max_rel": float(e[k]), "t_at_max": float(t[m][k]), "n_times": int(m.sum())}
        else:
            out[key] = {"max_rel": None, "t_at_max": None, "n_times": 0}
    return out


def crossing(x, y, level):
    """First x (log interpolation) where y crosses `level` going up; None if never."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    for i in range(1, len(x)):
        if np.isfinite(y[i - 1]) and np.isfinite(y[i]) and y[i - 1] < level <= y[i]:
            f = (np.log(level) - np.log(y[i - 1])) / (np.log(y[i]) - np.log(y[i - 1]))
            return float(np.exp(np.log(x[i - 1]) + f * (np.log(x[i]) - np.log(x[i - 1]))))
    return None


def hantush_H(u, beta):
    """Hantush (1960) H(u, beta), early-time solution with aquitard storage, numerical integral."""
    if beta == 0:
        return float(exp1(u))
    f = lambda y: np.exp(-y) / y * erfc(beta * np.sqrt(u) / np.sqrt(y * (y - u)))
    a = quad(f, u, u + 1.0, limit=400)[0]
    b = quad(f, u + 1.0, np.inf, limit=400)[0]
    return a + b


def compute():
    t_start = time.time()
    res = {"variants": {}, "contours": {}}
    rows = []
    # ---- 1. maps and contours
    for vn, v in VARIANTS.items():
        grid = []
        for rb in RB:
            for ratio in RATIOS:
                Ss, tc, B, r, beta, beta_eps = setup(v, ratio, rb)
                t = times(min(tc), max(tc))
                d = max_rel_diff(v, Ss, r, t)
                rec = {"variant": vn, "S_prime_over_S2": float(ratio), "r_over_B": rb, "r_m": r,
                       "t_c_d": tc, "beta": beta, "beta_eps": beta_eps,
                       "epsilon": float(ratio * v["S"][1] / sum(v["S"]))}
                for key in LIMITS:
                    rec[f"max_rel_{key}"] = d[key]["max_rel"]
                    rec[f"t_over_tc_at_max_{key}"] = (d[key]["t_at_max"] / max(tc)) if d[key]["t_at_max"] else None
                grid.append(rec)
                rows.append({k: (val if not isinstance(val, list) else ";".join(f"{x:.6g}" for x in val))
                             for k, val in rec.items()})
        res["variants"][vn] = {"params": v, "grid": grid}
        cont = {}
        for key in LIMITS:
            for level in (0.05, 0.01):
                pts = []
                for rb in RB:
                    g = [x for x in grid if x["r_over_B"] == rb]
                    y = [x[f"max_rel_{key}"] if x[f"max_rel_{key}"] is not None else np.nan for x in g]
                    xc = crossing([x["S_prime_over_S2"] for x in g], y, level)
                    bet = None
                    if xc is not None:
                        bet = setup(v, xc, rb)[4]
                    pts.append({"r_over_B": rb, "S_prime_over_S2": xc, "beta": bet})
                cont[f"{key}_{int(level * 100)}pct"] = pts
        res["contours"][vn] = cont
        print(vn, "done", round(time.time() - t_start), "s", flush=True)

    # ---- 2. early time: exact vs Hantush H(u, beta) with S'/S2 and with epsilon, and Theis
    v = VARIANTS["a_paper"]
    hant = []
    for ratio in (0.18, 1.0, 10.0):
        for rb in (0.03, 0.1, 0.3):
            Ss, tc, B, r, beta, beta_eps = setup(v, ratio, rb)
            for ttc in (0.001, 0.01, 0.056, 0.1):
                tt = ttc * tc[0]
                ex = analytical.multi_aquifer(r, [tt], v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0])[0, 1]
                u = r * r * v["S"][1] / (4 * v["T"][1] * tt)
                pre = Q / (4 * np.pi * v["T"][1])
                h1, h2, th = pre * hantush_H(u, beta), pre * hantush_H(u, beta_eps), pre * exp1(u)
                hant.append({"S_prime_over_S2": ratio, "r_over_B": rb, "t_over_tc": ttc, "r_m": r, "u": u,
                             "beta_S2": beta, "beta_eps": beta_eps, "exact_m": ex, "hantush_S2_m": h1,
                             "hantush_eps_m": h2, "theis_m": th,
                             "rel_hantush_S2": (h1 - ex) / ex if ex > 0 else None,
                             "rel_hantush_eps": (h2 - ex) / ex if ex > 0 else None})
    res["hantush_comparison"] = hant
    print("hantush done", flush=True)

    # Laplace inversion check (Stehfest 12 vs Talbot vs de Hoog, mpmath dps 30) at the same points
    inv = []
    for ratio, rb, ttc in ((0.18, 0.1, 0.056), (0.18, 0.1, 1.0), (0.18, 0.1, 100.0), (10.0, 0.3, 0.01)):
        Ss, tc, B, r, beta, beta_eps = setup(v, ratio, rb)
        tt = ttc * tc[0]
        st = analytical.multi_aquifer(r, [tt], v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0])[0, 1]
        ta = C.invert_mp(v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0], r, tt, 1, "talbot")[0]
        dh = C.invert_mp(v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0], r, tt, 1, "dehoog")[0]
        inv.append({"S_prime_over_S2": ratio, "r_over_B": rb, "t_over_tc": ttc, "stehfest12_m": st,
                    "talbot_m": ta, "dehoog_m": dh, "rel_stehfest_vs_talbot": (st - ta) / ta,
                    "rel_dehoog_vs_talbot": (dh - ta) / ta})
    res["inversion_check"] = inv
    print("inversion done", flush=True)

    # ---- 3. late-time shift (t2 case m=10: S x10, closed system), at 10^3 t_c
    S10 = [2e-3, 1e-3, 3e-3]; Ss = 1e-4; tc = 25 * Ss / 1e-3
    tl = [1e3 * tc]
    s1 = analytical.multi_aquifer(30.0, tl, T_BASE, S10, KV_BASE, BQ_BASE, [Ss, Ss], [0, Q, 0])[0]
    s0 = analytical.multi_aquifer(30.0, tl, T_BASE, S10, KV_BASE, BQ_BASE, [0.0, 0.0], [0, Q, 0])[0]
    eps = Ss * 5.0 / sum(S10)
    res["late_time_shift"] = {"epsilon_per_aquitard": eps, "t_over_tc": 1e3, "r_m": 30.0,
                              "shift_m_by_layer": (s1 - s0).tolist(),
                              "formula_m": Q / (4 * np.pi * sum(T_BASE)) * np.log(1 + 2 * Ss * 5.0 / sum(S10))}

    # ---- 4. parameters of Table 5 of the first version of the article, homogeneous
    v5 = dict(T=[136.0, 180.0, 500.0], S=[0.10, 3e-4, 4e-4], Kv=[1e-4, 5e-5], bq=[15.0, 20.0], ss2=1.0)
    Ss5 = [4e-4, 4e-4]
    tc5 = [v5["bq"][k] ** 2 * Ss5[k] / v5["Kv"][k] for k in range(2)]
    B5 = np.sqrt(v5["T"][1] * v5["bq"][0] / v5["Kv"][0])
    t5 = []
    for rb in (0.01, 0.03, 0.1):
        r = rb * B5
        row = {"r_over_B1": rb, "r_m": r, "B1_m": B5, "t_c_d": tc5}
        for wn, (a, b) in {"window_tc1": (tc5[0], tc5[0]), "window_tc1_tc2": (min(tc5), max(tc5))}.items():
            d = max_rel_diff(v5, Ss5, r, times(a, b))
            for key in LIMITS:
                row[f"{wn}_max_rel_{key}"] = d[key]["max_rel"]
                row[f"{wn}_t_at_max_{key}"] = d[key]["t_at_max"]
        t5.append(row)
    res["table5_homogeneous"] = {"params": {**v5, "Ss": Ss5, "Q_m3_d": Q}, "rows": t5}
    print("table 5 of the first version done", flush=True)

    # ---- rejection test: S'/S2 = 0.18, r/B = 0.1, vary S1, S3, T1, T3
    rej = []
    fac = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
    for f1 in fac:
        for f3 in fac:
            for g1 in (0.1, 1.0, 10.0):
                for g3 in (0.1, 1.0, 10.0):
                    vv = dict(T=[T_BASE[1] * g1, T_BASE[1], T_BASE[1] * g3],
                              S=[S_BASE[1] * f1, S_BASE[1], S_BASE[1] * f3], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0)
                    Ss, tc, B, r, beta, beta_eps = setup(vv, 0.18, 0.1)
                    d = max_rel_diff(vv, Ss, r, times(min(tc), max(tc)))
                    rej.append({"S1_over_S2": f1, "S3_over_S2": f3, "T1_over_T2": g1, "T3_over_T2": g3,
                                "S2_over_sumS": vv["S"][1] / sum(vv["S"]),
                                "max_rel_1mm": d["1mm"]["max_rel"], "max_rel_1cm": d["1cm"]["max_rel"],
                                "t_at_max_1mm": d["1mm"]["t_at_max"]})
    v1mm = [x["max_rel_1mm"] for x in rej if x["max_rel_1mm"] is not None]
    v1cm = [x["max_rel_1cm"] for x in rej if x["max_rel_1cm"] is not None]
    outside = [x for x in rej if x["max_rel_1mm"] is not None and not (0.046 <= x["max_rel_1mm"] <= 0.048)]
    # fixed epsilon (= 0.03, the value of the base case at S'/S2 = 0.18), varying S2/sum(S)
    fe = []
    eps0 = 0.18 * S_BASE[1] / sum(S_BASE)
    for share in (0.667, 1 / 6, 0.033, 0.0083, 0.0033):
        sumS = S_BASE[1] / share
        S13 = (sumS - S_BASE[1]) / 2
        vv = dict(T=T_BASE, S=[S13, S_BASE[1], S13], Kv=KV_BASE, bq=BQ_BASE, ss2=1.0)
        ratio = eps0 * sumS / S_BASE[1]
        Ss, tc, B, r, beta, beta_eps = setup(vv, ratio, 0.1)
        d = max_rel_diff(vv, Ss, r, times(min(tc), max(tc)))
        fe.append({"S2_over_sumS": share, "epsilon": eps0, "S_prime_over_S2": ratio,
                   "max_rel_1mm": d["1mm"]["max_rel"], "max_rel_1cm": d["1cm"]["max_rel"]})
    res["rejection_test"] = {"S_prime_over_S2": 0.18, "r_over_B": 0.1, "n_cases": len(rej),
                             "range_1mm": [min(v1mm), max(v1mm)], "range_1cm": [min(v1cm), max(v1cm)],
                             "n_outside_4.6_4.8pct_1mm": len(outside), "outside_examples": outside[:20],
                             "cases": rej, "fixed_epsilon_series": fe}
    params = {"T_base": T_BASE, "S_base": S_BASE, "Kv_base": KV_BASE, "bq_base": BQ_BASE, "Q_m3_d": Q,
              "pumped_aquifer": 2, "ratios_S_prime_over_S2": RATIOS, "r_over_B": RB,
              "drawdown_limits_m": LIMITS, "points_per_decade": PTS_PER_DECADE,
              "window": "t = 10^[-3,3] x t_c; for two different aquitards from 1e-3 min(t_c) to 1e3 max(t_c)",
              "B_definition": "B_j = sqrt(T2 b'_j / K'_j); r/B uses aquitard 1",
              "beta_definition": "beta = sum_j (r / 4 B_j) sqrt(S'_j / S2); beta_eps uses S'_j / sum(S)",
              "laplace_inversion": "Stehfest 12 terms (multiaquifer.analytical); check with mpmath talbot/dehoog dps=30",
              "variants": VARIANTS}
    C.save(NAME, res, params, t_start, rows=rows)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import rstyle as Rs
    d = C.load(NAME)["results"]
    Rs.apply()
    fig, axs = plt.subplots(2, 2, figsize=(Rs.W2, 4.6), sharex=True, sharey=True)
    for i, key in enumerate(("1mm", "1cm")):
        for j, lev in enumerate(("5pct", "1pct")):
            ax = axs[i, j]
            for n, (vn, c) in enumerate(d["contours"].items()):
                pts = [p for p in c[f"{key}_{lev}"] if p["S_prime_over_S2"] is not None]
                if pts:
                    ax.plot([p["S_prime_over_S2"] for p in pts], [p["r_over_B"] for p in pts],
                            label=vn, ms=3.5, **Rs.series(n))
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_title(f"{lev.replace('pct', '%')} contour, drawdown limit {key.replace('mm', ' mm').replace('cm', ' cm')}",
                         loc="left")
            Rs.panel(ax, "(" + "abcd"[2 * i + j] + ")")
    for ax in axs[1]:
        ax.set_xlabel(r"$S'/S_2$")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$r/B$")
    axs[0, 0].set_xlim(1e-2, 1e2)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=4)
    Rs.save(fig, C.FIG / "r1_contours.png")


if __name__ == "__main__":
    if "--plot-only" not in sys.argv:
        compute()
    plot()
