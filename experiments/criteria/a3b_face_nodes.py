"""A3b: for which aquitard column the constants hold (the criteria stage, A3b). Laplace only.

One aquifer (T = S = 1), aquitard above it with zero drawdown at its far face, K'/b' = 1 (B = 1, so r = r/B),
S'/S = 86 (t_c = 86 in units S B^2/T), t/t_c = 0.015320 and 0.032946, M = 10, 20, 40, 80.
  (a) nodes on the faces: M intervals, interior nodes with storage p/M, conductance M between nodes, far node
      zero; the storage of the half interval next to the aquifer NOT counted;
  (b) the same with that half interval counted (p/(2M) at the aquifer node) = M 'node' elements of core.cell_port;
  (c) the cell-centred column of this paper (core 'cell', M equal cells).
All through core.evaluate (fixed Talbot, n = 28; checked with 22 and 34): (b) and (c) as 'uniform' specs with
scheme 'node' / 'cell'; (a) as a 'kernel' spec whose self term is the (b) stack minus p t_c/(2M).
Largest |s_M - s| over r/B (500 ln points in [1e-5, 30] plus 101 points around the largest), in % U; order
log2(err_M/err_2M); for (a) the ratio to U sqrt(eps/t)/(2 sqrt(pi)), eps = t_c/M^2. Spot check in 40 digits
(mpmath, core.mp_port / core.mp_stack, r11_contours_fast.talbot_mp) at the largest point of M = 10 and 80.

Usage: python experiments/criteria/a3b_face_nodes.py [--repro]
"""
import argparse
import math

import numpy as np
import mpmath as mp

import criteria_common as K

C = K.C15
CFG = K.CFG["a3b_face_nodes"]
TH = K.CFG["a3_published"]["t_h"]
L12 = K.CFG["thresholds"]["L12"]
EXP = K.CFG["expected"]["A3b"]
TC = float(CFG["Sp_over_S"])            # t_c = S'/S with S = 1, K'/b' = 1
MS = [int(m) for m in CFG["M"]]
TS = [float(t) for t in CFG["t_over_tc"]]
N_MAIN = int(CFG["talbot"]["n"])
N_CHECK = [int(n) for n in CFG["talbot"]["check"]]
VARIANTS = ("a", "b", "c")
R_LO, R_HI, N_R, N_REF = 1e-5, 30.0, 500, 101   # A3 t_h: 500 ln points in [1e-5, 30], 101 around the largest


def make_Ya(M):
    """Kernel of variant (a) in units of K'/b': y11 = self term of M 'node' elements minus P/(2M) (the storage
    of the half interval next to the aquifer removed); y12 = coupling c (not used for a far face with zero
    drawdown, where only G y11 enters B)."""
    def Y(P):
        k = np.full(P.shape + (M,), float(M))
        x = np.broadcast_to((P / M ** 2)[..., None], P.shape + (M,))
        u, v, c = C.stack_cells("node", k, x, M)
        return c + v - P / (2 * M), c
    return Y


def system(r, variant, M=None):
    n = len(r)
    one = np.ones(n)
    if variant == "a":
        sp = dict(kind="kernel", G=one, tc=TC * one, Y=make_Ya(M))
    else:
        sp = dict(kind="uniform", G=one, tc=TC * one)
    return C.System(one[:, None], one[:, None], np.zeros(n, int), np.asarray(r, float), [(("top", "const"), sp)])


def errors(variant, Ms, r, t, n):
    """e = (s_M - s)/U, shape (len(Ms), len(r))."""
    tt = np.full(len(r), t)
    if variant == "a":
        out = []
        for M in Ms:
            res = C.evaluate(system(r, "a", M), n, discrete=True, t=tt)
            out.append(res["e"][0, :, 0])
        return np.array(out)
    res = C.evaluate(system(r, variant), n, Ms=list(Ms), t=tt, scheme="cell" if variant == "c" else "node")
    return res["e"][:, :, 0]


def mp_e(variant, M, r, t):
    """40-digit e at one point (one aquifer, top face const): F(p) = [2K0(r sqrt(p + y_M)) - 2K0(r sqrt(p +
    y))]/p with T = S = 1, y the exact self term, y_M the column's lower-face literal (core.mp_stack)."""
    tal = C._talbot_mp()
    with mp.workdps(C.MP_DPS):
        rr, G = mp.mpf(r), mp.mpf(1)

        def F(p):
            P = p * TC
            yex = C.mp_port("exact", G, P)[1]
            sch = "cell" if variant == "c" else "node"
            yM = C.mp_stack([C.mp_port(sch, G * M, P / M ** 2)] * M)[1]
            if variant == "a":
                yM = yM - G * P / (2 * M)
            return ((2 * mp.besselk(0, rr * mp.sqrt(p + yM)) - 2 * mp.besselk(0, rr * mp.sqrt(p + yex))) / p,)
        return float(tal(F, mp.mpf(t), C.MP_N)[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = K.Run(__file__, "a3b_face_nodes")
    r0 = np.exp(np.linspace(math.log(R_LO), math.log(R_HI), N_R))
    run.log(f"A3b: S'/S = {TC}, M = {MS}, t/t_c = {TS}, r/B {N_R} ln points in [{R_LO}, {R_HI}] + {N_REF}, "
            f"Talbot {N_MAIN} (check {N_CHECK})")
    res, rows = {}, []
    for tq in TS:
        t = tq * TC
        key_t = f"{tq:g}"
        res[key_t] = {}
        for var in VARIANTS:
            e0 = {n: errors(var, MS, r0, t, n) for n in [N_MAIN] + N_CHECK}
            out = {}
            for im, M in enumerate(MS):
                i = int(np.argmax(np.abs(e0[N_MAIN][im])))
                lo, hi = r0[max(i - 1, 0)], r0[min(i + 1, N_R - 1)]
                r1 = np.exp(np.linspace(math.log(lo), math.log(hi), N_REF))
                rr = np.concatenate([r0, r1])
                ee = {n: np.concatenate([e0[n][im], errors(var, [M], r1, t, n)[0]]) for n in [N_MAIN] + N_CHECK}
                k = int(np.argmax(np.abs(ee[N_MAIN])))
                emax = float(abs(ee[N_MAIN][k]))
                tal = {}
                for n in N_CHECK:
                    tal[str(n)] = dict(max_abs_diff_U=float(np.max(np.abs(ee[n] - ee[N_MAIN]))),
                                       largest_pct_U=100 * float(np.max(np.abs(ee[n]))),
                                       rel_diff_largest=float(abs(np.max(np.abs(ee[n])) - emax) / emax))
                eps_over_t = 1.0 / (M ** 2 * tq)
                o = dict(M=M, largest_pct_U=100 * emax, sign=int(np.sign(ee[N_MAIN][k])), r_over_B_at_largest=float(rr[k]),
                         r_over_B_grid_index=i, eps_over_t=eps_over_t, talbot_check=tal)
                if var == "a":
                    ref = math.sqrt(eps_over_t) / (2 * math.sqrt(math.pi))
                    o["ratio_to_sqrt_eps_over_t_over_2sqrtpi"] = emax / ref
                    o["sqrt_eps_over_t_over_2sqrtpi_pct_U"] = 100 * ref
                expv = EXP[key_t if key_t in EXP else f"{tq}"][var][im]
                o["expected_pct_U"] = expv
                o["rel_diff_expected"] = abs(100 * emax - expv) / expv
                out[str(M)] = o
            for M, M2 in zip(MS[:-1], MS[1:]):
                out[str(M)]["order_to_next"] = math.log2(out[str(M)]["largest_pct_U"] / out[str(M2)]["largest_pct_U"])
            res[key_t][var] = out
            s = "; ".join(f"M={M}: {out[str(M)]['largest_pct_U']:.5g} % at r/B={out[str(M)]['r_over_B_at_largest']:.4g}"
                          for M in MS)
            run.log(f"t/t_c={key_t} ({var}): {s}")
            run.log("   orders: " + ", ".join(f"{M}->{2 * M}: {out[str(M)]['order_to_next']:.4f}" for M in MS[:-1]))
            if var == "a":
                run.log("   ratio to sqrt(eps/t)/(2 sqrt pi): " +
                        ", ".join(f"{out[str(M)]['ratio_to_sqrt_eps_over_t_over_2sqrtpi']:.4f}" for M in MS))
            for M in MS:
                o = out[str(M)]
                rows.append(dict(t_over_tc=tq, variant=var, M=M, largest_pct_U=o["largest_pct_U"],
                                 r_over_B_at_largest=o["r_over_B_at_largest"], sign=o["sign"],
                                 order_to_next=o.get("order_to_next"),
                                 ratio_a=o.get("ratio_to_sqrt_eps_over_t_over_2sqrtpi"),
                                 talbot22_rel=o["talbot_check"]["22"]["rel_diff_largest"],
                                 talbot34_rel=o["talbot_check"]["34"]["rel_diff_largest"],
                                 expected_pct_U=o["expected_pct_U"], rel_diff_expected=o["rel_diff_expected"]))
    # 40-digit spot check at the largest point of M = 10 and 80
    spot = []
    for tq in TS:
        key_t = f"{tq:g}"
        for var in VARIANTS:
            for M in (MS[0], MS[-1]):
                o = res[key_t][var][str(M)]
                v40 = mp_e(var, M, o["r_over_B_at_largest"], tq * TC)
                v28 = o["sign"] * o["largest_pct_U"] / 100
                spot.append(dict(t_over_tc=tq, variant=var, M=M, r_over_B=o["r_over_B_at_largest"], e_double=v28,
                                 e_40=v40, rel_diff=abs(v28 - v40) / abs(v40)))
    run.log(f"40-digit spot check: largest rel diff {max(s['rel_diff'] for s in spot):.2e} over {len(spot)} points")
    # L12
    th = L12["threshold"]
    l12 = {}
    ok = True
    for tq in TS:
        key_t = f"{tq:g}"
        for var in VARIANTS:
            v = res[key_t][var]["40"]["order_to_next"]
            lo, hi = th[var]
            p = lo <= v <= hi
            ok &= p
            l12[f"{key_t}|{var}"] = dict(order_40_80=v, range=[lo, hi], passed=p,
                                         where=f"t/t_c = {key_t}, variant ({var}), M = 40 -> 80, largest over r/B")
    ctrl_key = f"{TS[0]:g}"
    ctrl = {var: res[ctrl_key][var]["20"]["largest_pct_U"] for var in VARIANTS}
    ctrl_pass = ctrl["a"] > 1.0
    l12_res = dict(threshold=th, values=l12, orders_passed=bool(ok), control=dict(
        what=L12["control"], t_over_tc=TS[0], M=20, largest_pct_U=ctrl, a_above_1pct=ctrl_pass,
        r_over_B_at_largest={var: res[ctrl_key][var]["20"]["r_over_B_at_largest"] for var in VARIANTS}),
        passed=bool(ok and ctrl_pass))
    run.log("L12: " + "; ".join(f"{k}: {v['order_40_80']:.4f} {'ok' if v['passed'] else 'NOT PASSED'}"
                                for k, v in l12.items()))
    run.log(f"L12 control: (a) at M = 20, t/t_c = {TS[0]}: {ctrl['a']:.4f} % U (> 1 %: {ctrl_pass}); "
            f"(b) {ctrl['b']:.4f} %, (c) {ctrl['c']:.4f} %")
    run.log(f"L12 {'passed' if l12_res['passed'] else 'NOT PASSED'}")
    big = [r for r in rows if r["rel_diff_expected"] > 0.05]
    run.log(f"expected values off by more than 5 %: {len(big)}; largest rel diff "
            f"{max(r['rel_diff_expected'] for r in rows):.3e}")
    tal_max = max(max(r["talbot22_rel"], r["talbot34_rel"]) for r in rows)
    run.log(f"Talbot check (22, 34 vs 28): largest relative change of a reported maximum {tal_max:.2e}")
    out = dict(parameters=dict(Sp_over_S=TC, K_over_b=1.0, T=1.0, S=1.0, t_c=TC, M=MS, t_over_tc=TS,
                               r_over_B=dict(lo=R_LO, hi=R_HI, n=N_R, refine=N_REF), talbot=dict(n=N_MAIN, check=N_CHECK),
                               position="aquitard above the aquifer, zero drawdown at the far face"),
               variants=CFG["variants"], results=res, spot_check_40=spot, L12=l12_res,
               expected_off_more_5pct=[dict(t_over_tc=r["t_over_tc"], variant=r["variant"], M=r["M"],
                                            value=r["largest_pct_U"], expected=r["expected_pct_U"]) for r in big],
               talbot_largest_rel_change=tal_max, report_rule=CFG["report_rule"])
    run.save(out, rows, suffix="_repro" if a.repro else "", workers=1)
    if a.repro:
        cmp = K.compare(K.OUT / "a3b_face_nodes.json", K.OUT / "a3b_face_nodes_repro.json")
        run.log(f"repro comparison: {cmp}")


if __name__ == "__main__":
    main()
