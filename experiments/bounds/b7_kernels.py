"""b7: published aquitard kernels against cell and fe columns with the same number of stored values per plan
node: largest |e| for t >= t_min (case b ranges, both aquifers), refined by Nelder-Mead, confirmed in 40 digits.

Usage: python experiments/bounds/b7_kernels.py [--repro]
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import mpmath as mp
import numpy as np

import core as C
import b3_suprema as B3S

B7 = C.CFG["b7"]
KER = B7["kernels"]
THR_ABS = C.CORE["rounding"]["threshold_absolute_error"]
TOP = C.CORE["rounding"]["top"]
CASE = B7["case"]
GN = ("pumped", "other")


# ------------------------------------------------------------------ kernels in the general form
def hy_coefficients(N):
    """Herrera and Yates (1977): A_n alpha_n = 2, alpha_n = n^2 pi^2, A0 = 1/3 - (2/pi^2) sum 1/n^2; Y12 from
    h_N = a p_{N-1} + (1 - a) p_N with int_0^inf (1 - h_N) dt = 1/6."""
    n = np.arange(1, N + 1)
    al = n ** 2 * np.pi ** 2
    A0 = 1 / 3 - (2 / np.pi ** 2) * np.sum(1.0 / n ** 2)

    def I(K):                                   # int_0^inf (1 - p_K) dt
        m = np.arange(1, K)
        return -(2 * np.sum((-1.0) ** m / (m ** 2 * np.pi ** 2)) + (-1.0) ** K / (K ** 2 * np.pi ** 2))
    a = (1 / 6 - I(N)) / (I(N - 1) - I(N))
    return dict(A0=A0, A=2.0 / al, alpha=al, a=a)


def kernel_Y(name):
    """Function P -> (Y11, Y12) (double, complex arrays) for a published kernel."""
    if name.startswith("herrera_yates_"):
        N = int(name.rsplit("_", 1)[1])
        h = hy_coefficients(N)

        def pl(P, K):                           # P L{p_K}(P)
            out = np.ones_like(P)
            for m in range(1, K):
                out = out + 2 * (-1.0) ** m * P / (P + m ** 2 * np.pi ** 2)
            return out + (-1.0) ** K * P / (P + K ** 2 * np.pi ** 2)

        def Y(P):
            P = np.asarray(P, complex)
            y11 = 1 + P * h["A0"] + sum(Am * am * P / (P + am) for Am, am in zip(h["A"], h["alpha"]))
            y12 = h["a"] * pl(P, N - 1) + (1 - h["a"]) * pl(P, N)
            return y11, y12
        return Y
    k = KER[name]

    def Y(P):
        P = np.asarray(P, complex)
        y11 = 1 + P * k["A0"] + sum(Am * am * P / (P + am) for Am, am in zip(k["A"], k["alpha"]))
        y12 = 1 + sum(Bm * bm * P / (P + bm) for Bm, bm in zip(k["B"], k["beta"]))
        return y11, y12
    return Y


def kernel_Y_mp(name):
    if name.startswith("herrera_yates_"):
        N = int(name.rsplit("_", 1)[1])
        with mp.workdps(C.MP_DPS):
            pi2 = mp.pi ** 2
            A0 = mp.mpf(1) / 3 - (2 / pi2) * mp.fsum(mp.mpf(1) / n ** 2 for n in range(1, N + 1))

            def I(K):
                return -(2 * mp.fsum((-1) ** m / (m ** 2 * pi2) for m in range(1, K)) + mp.mpf((-1) ** K) / (K ** 2 * pi2))
            a = (mp.mpf(1) / 6 - I(N)) / (I(N - 1) - I(N))

        def pl(P, K):
            return 1 + mp.fsum(2 * (-1) ** m * P / (P + m ** 2 * mp.pi ** 2) for m in range(1, K)) + \
                (-1) ** K * P / (P + K ** 2 * mp.pi ** 2)

        def Y(P):
            y11 = 1 + P * A0 + mp.fsum(2 * P / (P + n ** 2 * mp.pi ** 2) for n in range(1, N + 1))
            return y11, a * pl(P, N - 1) + (1 - a) * pl(P, N)
        return Y
    k = KER[name]
    A = [mp.mpf(repr(x)) for x in k["A"]]
    al = [mp.mpf(repr(x)) for x in k["alpha"]]
    Bc = [mp.mpf(repr(x)) for x in k["B"]]
    be = [mp.mpf(repr(x)) for x in k["beta"]]
    A0 = mp.mpf(repr(k["A0"]))

    def Y(P):
        y11 = 1 + P * A0 + mp.fsum(a_ * b_ * P / (P + b_) for a_, b_ in zip(A, al))
        y12 = 1 + mp.fsum(a_ * b_ * P / (P + b_) for a_, b_ in zip(Bc, be))
        return y11, y12
    return Y


# ------------------------------------------------------------------ cell and fe columns
def fe_graded(E, rho):
    """(E - 1)/2 elements delta1 rho^(i-1) from each face and one middle element delta1 rho^((E-1)/2), scaled."""
    h = (E - 1) // 2
    half = rho ** np.arange(h, dtype=float)
    d = np.r_[half, rho ** h, half[::-1]]
    return d / d.sum()


def variants():
    """name -> dict(kind 'kernel' | 'cells', scheme, d, stored)."""
    v = {}
    for name in ("cooley1992", "tlk1_3_2", "tlk1_5_2"):
        v[name] = dict(kind="kernel", stored=KER[name]["stored"])
    for N in KER["herrera_yates"]["N"]:
        v[f"herrera_yates_{N}"] = dict(kind="kernel", stored=KER["herrera_yates"]["stored"][str(N)])
    cc = KER["cell_columns"]
    for M in cc["uniform"]:
        v[f"cell_U{M}"] = dict(kind="cells", scheme="cell", d=C.AP.uniform(M), stored=M)
    for M, rho in cc["graded_both_faces"]:
        v[f"cell_G{M}_{rho:g}"] = dict(kind="cells", scheme="cell", d=C.AP.geometric(M, rho), stored=M)
    fc = KER["fe_columns"]
    for E, st in zip(fc["elements"], fc["stored_interior_nodes"]):
        v[f"fe_U{E}"] = dict(kind="cells", scheme="fe", d=C.AP.uniform(E), stored=st)
        v[f"fe_G{E}_{fc['graded_both_faces_rho']:g}"] = dict(kind="cells", scheme="fe",
                                                              d=fe_graded(E, fc["graded_both_faces_rho"]), stored=st)
    return v


VAR = variants()


def colset(d, npts):
    n = len(d)
    return [dict(d=np.tile(np.asarray(d, float), (npts, 1)), kap=np.ones((npts, n)), sig=np.ones((npts, n)),
                 n=np.full(npts, n), md=np.ones((npts, 1)), mkap=np.ones((npts, 1)), msig=np.ones((npts, 1)),
                 nm=np.ones(npts, int))]


def system(name, L):
    X = 10 ** np.atleast_2d(L)
    v = VAR[name]
    if v["kind"] == "kernel":
        sy = C.build_case(CASE, X)
        pos, sp = sy.aq[0]
        sy.aq = [(pos, dict(kind="kernel", G=sp["G"], tc=sp["tc"], Y=kernel_Y(name)))]
        return sy
    return C.build_case(CASE, X, None, colset(v["d"], X.shape[0]))


def abs_values(name, L, n):
    sy = system(name, L)
    r = C.evaluate(sy, n, discrete=True, scheme=VAR[name].get("scheme", "cell"))
    p, o, _ = B3S.group_values(r["e"][0], sy.j)
    return np.abs(np.stack([p, o]))


def small_P_check(name):
    P = np.array([B7["check_small_P"]["P"]], complex)
    v = VAR[name]
    if v["kind"] == "kernel":
        y11, y12 = kernel_Y(name)(P)
    else:
        d = np.asarray(v["d"])
        k = 1.0 / d[None, None, :]
        x = P[:, None, None] * (d ** 2)[None, None, :]
        u, _, c = C.stack_cells(v["scheme"], k, x, len(d))
        y11, y12 = u + c, c
    s11 = float(np.real((y11[..., 0] if np.ndim(y11) > 1 else y11)[0] - 1) / P[0].real)
    s12 = float(np.real((y12[..., 0] if np.ndim(y12) > 1 else y12)[0] - 1) / P[0].real)
    tol = B7["check_small_P"]["tolerance_abs"]
    out = dict(Y11_slope=s11, Y12_slope=s12, passed=bool(abs(s11 - 1 / 3) <= tol and abs(s12 + 1 / 6) <= tol))
    if v["kind"] == "cells" and v["scheme"] == "cell":
        # added after the first look: the cell scheme stores S'_s delta at the cell centre, so its slopes are
        # 1/3 - sum(delta^3)/12 and -1/6 - sum(delta^3)/12 exactly (b' = 1)
        m3 = float(np.sum(np.asarray(v["d"]) ** 3) / 12)
        out.update(cell_formula_Y11=1 / 3 - m3, cell_formula_Y12=-1 / 6 - m3,
                   passed_cell_formula=bool(abs(s11 - (1 / 3 - m3)) <= tol and abs(s12 - (-1 / 6 - m3)) <= tol))
    return out


# ------------------------------------------------------------------ search
def job(args):
    name, i_th, th = args
    rng = np.random.default_rng([B7["seed"], i_th])
    t_hi = C.CFG["b3"]["ranges"]["t_over_tc"][1]
    L, _ = C.sample(CASE, B7["n_points"], rng, t_lo=th, t_hi=t_hi)
    lo, hi = C.case_box(CASE, t_lo=th)
    v28 = abs_values(name, L, C.N_MAIN)
    v24 = abs_values(name, L, C.N_CHECK)
    out = {}
    for g in range(2):
        a, b = v28[g], v24[g]
        ok = np.isfinite(a) & np.isfinite(b)
        flag = ok & (np.abs(a - b) > THR_ABS)
        idx = np.flatnonzero(ok & ~flag)
        srt = idx[np.argsort(-a[idx])]
        kth = a[srt[TOP - 1]] if srt.size >= TOP else -np.inf
        fc = np.flatnonzero(flag & (a > kth))
        fc = fc[np.argsort(-a[fc])][:TOP]
        X0 = L[srt[:B7["refine_top"]]]

        def fun(Xl, rows, g=g):
            return -abs_values(name, Xl, C.N_MAIN)[g]
        Xr, fr = B3S._nm_tracked(fun, X0, np.tile(lo, (len(X0), 1)), np.tile(hi, (len(X0), 1)),
                                 C.CORE["nelder_mead"]["iterations"]["b7"])
        fr = -fr
        r24 = abs_values(name, Xr, C.N_CHECK)[g]
        k = int(np.nanargmax(fr))
        out[g] = dict(max_double=float(fr[k]), point_L=Xr[k], v24=float(r24[k]), rounding=bool(abs(fr[k] - r24[k]) > THR_ABS),
                      n_points=int(ok.sum()), n_flagged=int(flag.sum()), n_recomputed=int(fc.size),
                      n_discarded=int(flag.sum() - fc.size), max_random=float(a[srt[0]]), flag_cand=L[fc])
    return name, i_th, th, out


# ------------------------------------------------------------------ 40 digits
def mp_abs(args):
    name, Lrow, g = args
    sy = system(name, Lrow)
    v = VAR[name]
    tal = C._talbot_mp()
    t = float(sy.t[0])
    sp = dict(T=[float(x) for x in sy.T[0]], S=[float(x) for x in sy.S[0]], j=int(sy.j[0]), r=float(sy.r[0]),
              pos=[pos for pos, _ in sy.aq])
    if v["kind"] == "cells":
        sp2, cM, cx = C.mp_case(sy, 0)
        cM[0]["scheme"] = v["scheme"]
        vals = C.mp_quantity(sp2, cM, cx, t, "e")
    else:
        Ymp = kernel_Y_mp(name)
        with mp.workdps(C.MP_DPS):
            G = mp.mpf(float(sy.aq[0][1]["G"][0]))
            tc = mp.mpf(float(sy.aq[0][1]["tc"][0]))
            spm = dict(sp, T=[mp.mpf(x) for x in sp["T"]], S=[mp.mpf(x) for x in sp["S"]], r=mp.mpf(sp["r"]))
            ex = [dict(kind="layers", layers=[(G, tc, tc)])]

            def F(p):
                Bx = C.mp_B(spm, p, ex)
                y11, y12 = Ymp(p * tc)
                BK = mp.matrix(2, 2)
                BK[0, 0] = p * spm["S"][0] + G * y11
                BK[1, 1] = p * spm["S"][1] + G * y11
                BK[0, 1] = BK[1, 0] = -G * y12
                HK, Hx = C.mp_H(spm, BK), C.mp_H(spm, Bx)
                return tuple((a - b) / p for a, b in zip(HK, Hx))
            vals = [float(x) for x in tal(F, mp.mpf(t), C.MP_N)]
    j = int(sy.j[0])
    return abs(vals[j]) if g == 0 else max(abs(x) for i, x in enumerate(vals) if i != j)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = C.Run(__file__, "b7", extra=[C.HERE / "b3_suprema.py", C.ROOT / "experiments" / "revision" / "r11_contours_fast.py"])
    W, winfo = C.workers()
    run.log(f"workers {W} ({winfo})")
    t0 = time.time()
    res = dict(small_P={n: small_P_check(n) for n in VAR}, variants={n: dict(kind=v["kind"], scheme=v.get("scheme"),
                                                                            stored=v["stored"], d=v.get("d"))
                                                                     for n, v in VAR.items()},
               herrera_yates={str(N): hy_coefficients(N) for N in KER["herrera_yates"]["N"]}, table={})
    run.log("small-P check: " + ", ".join(f"{n} {'ok' if c['passed'] else 'FAIL'}" for n, c in res["small_P"].items()))
    ths = B7["t_min_over_tc"]
    with ProcessPoolExecutor(W) as pool:
        outs = list(pool.map(job, [(n, i, th) for n in VAR for i, th in enumerate(ths)], chunksize=1))
        jobs, keys = [], []
        for name, i_th, th, out in outs:
            for g, rec in out.items():
                jobs.append((name, rec["point_L"], g))
                keys.append((name, th, g, "refined"))
                for Lr in rec["flag_cand"]:
                    jobs.append((name, Lr, g))
                    keys.append((name, th, g, "flagged"))
        vals = list(pool.map(mp_abs, jobs, chunksize=1))
    conf = {}
    for (name, th, g, kind), v in zip(keys, vals):
        c = conf.setdefault((name, th, g), dict(value_40=None, flagged_40=[]))
        if kind == "refined":
            c["value_40"] = v
        else:
            c["flagged_40"].append(v)
    rows = []
    for name, i_th, th, out in outs:
        for g, rec in out.items():
            c = conf[(name, th, g)]
            mx = max([c["value_40"]] + c["flagged_40"])
            r = dict(variant=name, stored=VAR[name]["stored"], t_min_over_tc=th, group=GN[g], max_confirmed=mx,
                     max_confirmed_pct=100 * mx, value_40_refined=c["value_40"], max_double=rec["max_double"],
                     v24=rec["v24"], rounding=rec["rounding"], n_points=rec["n_points"], n_flagged=rec["n_flagged"],
                     n_recomputed=rec["n_recomputed"], n_discarded=rec["n_discarded"], flagged_40=c["flagged_40"],
                     point={k: float(10 ** x) for k, x in zip(C.CASE_PARAMS[CASE], rec["point_L"])})
            res["table"][f"{name}|tmin{th:g}|{GN[g]}"] = r
            rows.append(r)
    for name in VAR:
        run.log(f"{name:22s} pumped % " + ", ".join(f"{res['table'][f'{name}|tmin{th:g}|pumped']['max_confirmed_pct']:.3g}"
                                                    for th in ths))
    res["compute_time_s"] = round(time.time() - t0, 1)
    run.save(res, rows=[{k: v for k, v in r.items() if k not in ("flagged_40", "point")} for r in rows],
             suffix="_repro" if a.repro else "", workers=W, seeds=dict(seed=B7["seed"]))
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b7.json', C.OUT / 'b7_repro.json')}")


if __name__ == "__main__":
    main()
