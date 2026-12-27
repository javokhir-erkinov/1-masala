"""v2 (replaces t0): one aquitard column, flux at BOTH faces against the series solution.

Column of t0 (one aquitard column) (K' = 1e-2 m/d, b' = 2 m, S's = 1e-2 1/m, head at the top raised to 1 m at t = 0,
bottom kept at 0), M = 4, 8, 16, 32, 64, tau = 1e-4 and 1e-5 d, t = 0.5 d. Flux downward positive:
q_top = 2K'/delta (1 - u_1), q_bot = 2K'/delta (u_M - 0); series: q_top = K'/b' (1 + 2 sum exp(-n^2 pi^2 D t/b'^2)),
q_bot = K'/b' (1 + 2 sum (-1)^n exp(-n^2 pi^2 D t/b'^2)), D = K'/S's.
t0's own function single_column() is called (exec of the part before its top-level loop) and must give the same top-face
flux as this script at tau = 1e-4.
Usage: python experiments/refresh/v2_column.py [--repro]
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402
import multiaquifer as m1  # noqa: E402

NAME = "v2_column"
RCFG = C.CFG["runs"][NAME]
T0 = C.ROOT / "experiments" / RCFG["source"]
KV, BQ, SS, T_END = RCFG["Kv"], RCFG["bq"], RCFG["Ss"], RCFG["t_d"]


def t0_namespace():
    src = T0.read_text(encoding="utf-8")
    ns = {"__name__": "t0_prefix"}
    exec(compile(src.split("\nMs = [4, 8, 16, 32]")[0], str(T0), "exec"), ns)
    return ns


def column(M, tau):
    """Same set-up as t0 single_column(); returns both face fluxes and the step budgets."""
    g = m1.Grid([1.0], [1.0])
    y = m1.Solver(m1.Model(g, N=2, unconfined=False, Kv=[KV], bq=[BQ], Ss=[SS], M=[M], hD=[1.0, 0.0]))
    y.u[0] = np.zeros((M, 1))
    H = [np.array([1.0]), np.array([0.0])]
    t = 0.0
    rel, ok = [], []
    for _ in range(int(round(T_END / tau))):
        H, b = y.advance(H, t, tau)
        rel.append(abs(y.balance_error(b)[1]))
        ok.append(bool(b.get("picard_converged", True)))
        t += tau
    ce = 2 * KV / (BQ / M)
    return {"q_top": float(ce * (H[0][0] - y.u[0][0, 0])), "q_bot": float(ce * (y.u[0][-1, 0] - H[1][0])), "t": t,
            "balance_max": float(max(rel)), "picard_all": all(ok)}


def exact(t):
    n = np.arange(1, 400)
    ex = np.exp(-n ** 2 * np.pi ** 2 * (KV / SS) * t / BQ ** 2)
    return {"q_top": float(KV / BQ * (1 + 2 * np.sum(ex))),
            "q_bot": float(KV / BQ * (1 + 2 * np.sum((-1.0) ** n * ex)))}


def job(spec):
    M, tau = spec
    return M, tau, column(M, tau)


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[T0], repro=repro)
    jobs = [(M, tau) for tau in RCFG["tau_d"] for M in RCFG["M"]]
    nw, info = C.workers()
    raw = C.parallel(job, jobs, nw)
    ex = exact(T_END)
    res = {"exact": ex, "cases": {}, "orders": {}}
    rows, bal = [], []
    for tau in RCFG["tau_d"]:
        key = f"tau_{tau:g}"
        cs = [(M, r) for (M, t, r) in raw if t == tau]
        cs.sort()
        res["cases"][key] = []
        for M, r in cs:
            e = {f: (r[f] - ex[f]) / ex[f] for f in ("q_top", "q_bot")}
            res["cases"][key].append({"M": M, **r, "rel_error_top_signed": e["q_top"],
                                      "rel_error_bot_signed": e["q_bot"]})
            rows.append({"tau_d": tau, "M": M, **r, "rel_error_top_signed": e["q_top"],
                         "rel_error_bot_signed": e["q_bot"]})
            bal.append(r["balance_max"])
        c = res["cases"][key]
        res["orders"][key] = {
            "top": [float(np.log2(abs(c[i]["rel_error_top_signed"] / c[i + 1]["rel_error_top_signed"])))
                    for i in range(len(c) - 1)],
            "bot": [float(np.log2(abs(c[i]["rel_error_bot_signed"] / c[i + 1]["rel_error_bot_signed"])))
                    for i in range(len(c) - 1)],
            "pairs_M": [[c[i]["M"], c[i + 1]["M"]] for i in range(len(c) - 1)]}
    # t0's own function at tau = 1e-4 (top face)
    ns = t0_namespace()
    chk = []
    for d in res["cases"]["tau_0.0001"]:
        if d["M"] in (4, 8, 16, 32):
            q, q_ex = ns["single_column"](d["M"])
            chk.append({"M": d["M"], "t0_column_q_top": float(q), "t0_exact": float(q_ex), "this_q_top": d["q_top"],
                        "abs_diff": abs(float(q) - d["q_top"]), "exact_abs_diff": abs(float(q_ex) - ex["q_top"])})
    res["t0_function_check"] = {"rows": chk, "identical": all(r["abs_diff"] == 0.0 for r in chk)}
    o = res["orders"]["tau_1e-05"]
    sel = [i for i, pr in enumerate(o["pairs_M"]) if pr[0] >= 8]
    lo, hi = C.CFG["thresholds"]["P2"]["order_range"]
    vals = [o["top"][i] for i in sel] + [o["bot"][i] for i in sel]
    res["P2_v2"] = {"orders_used": {"top": [o["top"][i] for i in sel], "bot": [o["bot"][i] for i in sel],
                                    "pairs_M": [o["pairs_M"][i] for i in sel]},
                    "range": [lo, hi], "passed": bool(all(lo <= v <= hi for v in vals))}
    if not repro:
        f0 = "results/json/t0_aquitard_column.json"
        old = C.old_value(f0, [])
        rr = []
        for n, M in enumerate(old["M"]):
            d = [x for x in res["cases"]["tau_0.0001"] if x["M"] == M][0]
            rr.append(C.on_row(f"t0_rel_error_top_M{M}", old["rel_error"][n], f0, f"rel_error[{n}]",
                               abs(d["rel_error_top_signed"]), f"results/refresh/{NAME}.json",
                               f"results.cases.tau_0.0001[M={M}].rel_error_top_signed (abs)",
                               "same column, step and series"))
        C.old_new_rows(NAME, rr)
    run.save(res, rows=rows, balance={"max_relative": max(bal), "picard_all": all(r["picard_all"] for _, _, r in raw)})
    C.log(NAME, f"orders {res['orders']}  P2 {res['P2_v2']['passed']}  t0 check {res['t0_function_check']['identical']}")


if __name__ == "__main__":
    main("--repro" in sys.argv)
