"""b2: the law L against the cell error e in a three-aquifer system with layered aquitards (40 digits).

Usage: python experiments/bounds/b2_law.py [--repro]
"""
import argparse
import time

import mpmath as mp
import numpy as np

import core as C

B2 = C.CFG["b2"]
FIG_T = np.logspace(-2, 2, 21)        # figure time grid t/t_ref (not in the config; listed in the check)
FIG_N = [2, 8, 32]


def columns(n, scheme):
    """mp column dicts of both aquitards: discrete (n cells per layer) and exact layers (law on the cells)."""
    out_M, out_x = [], []
    for key in ("aquitard1_layers_top_down", "aquitard2_layers_top_down"):
        cells, layers = [], []
        for d, K, Ss in B2[key]:
            d, K, Ss = mp.mpf(d), mp.mpf(K), mp.mpf(Ss)
            k = K * n / d
            ec = (d / n) ** 2 * Ss / K
            cells += [(k, ec)] * n
            layers.append((K / d, d * d * Ss / K, ec))
        out_M.append(dict(kind="cells", scheme=scheme, cells=cells))
        out_x.append(dict(kind="layers", layers=layers))
    return out_M, out_x


def t_ref():
    return float(sum(d * np.sqrt(Ss / K) for d, K, Ss in B2["aquitard1_layers_top_down"]) ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro", action="store_true")
    a = ap.parse_args()
    run = C.Run(__file__, "b2")
    t0 = time.time()
    aq = B2["aquifers"]
    sp = dict(T=aq["T_m2_d"], S=aq["S"], j=B2["well_aquifer"] - 1, r=B2["r_m"],
              pos=[("between", 0), ("between", 1)])
    tr = t_ref()
    run.log(f"t_ref = {tr:.6f} d")
    rows, table = [], {}
    _, cx1 = columns(1, "cell")
    sU = {}
    for tt in B2["t_over_tref"]:
        sU[tt] = C.mp_quantity(sp, cx1, cx1, tt * tr, "H")
    for scheme in B2["schemes"]:
        table[scheme] = {}
        for n in B2["cells_per_layer"]:
            cM, cx = columns(n, scheme)
            for tt in B2["t_over_tref"]:
                e = C.mp_quantity(sp, cM, cx, tt * tr, "e")
                L = C.mp_quantity(sp, cM, cx, tt * tr, "law", law=C.LAWC[scheme])
                Ln = C.mp_quantity(sp, cM, cx, tt * tr, "law", law=C.LAWC["node"]) if scheme == "cell" else None
                rec = dict(e=e, L_over_U=L, e_over_L=[x / y if y != 0 else None for x, y in zip(e, L)], s_over_U=sU[tt])
                if Ln is not None:
                    rec["L_node_over_U"] = Ln
                    rec["e_over_L_node"] = [x / y if y != 0 else None for x, y in zip(e, Ln)]
                table[scheme][f"n{n}_t{tt:g}"] = rec
                for i in range(3):
                    rows.append(dict(scheme=scheme, n=n, t_over_tref=tt, aquifer=i + 1, s_over_U=sU[tt][i], e=e[i],
                                     L_over_U=L[i], e_over_L=rec["e_over_L"][i]))
            run.log(f"{scheme} n={n} done ({time.time() - t0:.0f} s)")
    # test n = 32 -> 64
    test = []
    tcfg = B2["test"]
    for scheme in B2["schemes"]:
        for tt in B2["t_over_tref"]:
            r32, r64 = table[scheme][f"n32_t{tt:g}"], table[scheme][f"n64_t{tt:g}"]
            for i in range(3):
                if abs(sU[tt][i]) < tcfg["only_where_s_over_U_ge"]:
                    continue
                d32 = abs(r32["e_over_L"][i] - 1)
                d64 = abs(r64["e_over_L"][i] - 1)
                test.append(dict(scheme=scheme, t_over_tref=tt, aquifer=i + 1, dev32=d32, dev64=d64,
                                 ratio=d32 / d64 if d64 > 0 else None,
                                 sign_change=bool(np.sign(r32["e_over_L"][i] - 1) != np.sign(r64["e_over_L"][i] - 1)),
                                 passed=bool(d64 > 0 and d32 / d64 >= tcfg["min_ratio"])))
    n_fail = sum(not x["passed"] for x in test)
    run.log(f"test 32->64: {len(test) - n_fail}/{len(test)} passed")
    # deliberate error: cell error over the node-coefficient law
    dev_node = [abs(table["cell"][f"n64_t{tt:g}"]["e_over_L_node"][i] - 1)
                for tt in B2["t_over_tref"] for i in range(3) if abs(sU[tt][i]) >= tcfg["only_where_s_over_U_ge"]]
    deliberate = dict(max_dev_n64=max(dev_node), detected=bool(max(dev_node) >= 0.1))
    run.log(f"deliberate (cell / node law): max |ratio - 1| at n=64 {max(dev_node):.4f}, detected {deliberate['detected']}")
    # figure series: cell, |e| and |L/U| against t
    fig = {}
    for n in FIG_N:
        cM, cx = columns(n, "cell")
        fig[n] = dict(t_over_tref=FIG_T, e=[], L=[])
        for tt in FIG_T:
            fig[n]["e"].append(C.mp_quantity(sp, cM, cx, tt * tr, "e"))
            fig[n]["L"].append(C.mp_quantity(sp, cM, cx, tt * tr, "law", law=C.LAWC["cell"]))
    run.log(f"figure series done ({time.time() - t0:.0f} s)")
    exp = C.CFG["expected"]["b2"]
    res = dict(t_ref_d=tr, s_over_U=sU, table=table, test=dict(rows=test, n_failed=n_fail, min_ratio=tcfg["min_ratio"]),
               deliberate_node_law=deliberate, figure=fig, expected=exp, compute_time_s=round(time.time() - t0, 1))
    run.save(res, rows=rows, suffix="_repro" if a.repro else "")
    if a.repro:
        run.log(f"repro difference: {C.compare_json(C.OUT / 'b2.json', C.OUT / 'b2_repro.json')}")


if __name__ == "__main__":
    main()
