"""v3: convergence of the coupled scheme (t8, t9, t14, t20), configs/refresh.json runs.v3_convergence.

dx, delta, tau separately (t9 settings) and together (t14 stages plus 160 x 160) for the smooth K' (t8.solve) and
the K' that jumps x20 on a square (t20._solve_jump). Orders (1) against the finest-grid reference of the old
scripts and (2) without reference, p = log2(||u_4h - u_2h|| / ||u_2h - u_h||), everything averaged to the coarsest
grid of the triple. GCI (Roache, Fs = 1.25) at the points of t20.
Usage: python experiments/refresh/v3_convergence.py [--repro]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(C.ROOT / "experiments"))
import t8_convergence as T8  # noqa: E402
import t20_gci as T20  # noqa: E402

NAME = "v3_convergence"
R = C.CFG["runs"]["v3_convergence"]
PTS = T20.POINTS


class StepBalance(C.BalanceRecorder):
    """Balance of every Solver.advance call inside the block (the original method is called unchanged).

    multiaquifer's balance_error divides the residual by |W| + |E| + |Q| + |boundary flow| with a floor of 1e-300. The
    v3 problems (t8.solve, t20._solve_jump) are closed and confined: no wells, recharge, evaporation or
    fixed heads, so that sum is exactly 0 and the ratio is residual / 1e-300 (first run of the recomputation stage: 1e286-1e287
    for residuals of 1e-14-6e-13 m3). Here the relative residual is multiaquifer's ratio when the external flows are not
    all zero, otherwise the residual over |dV_aquifers| + |dV_aquitards| of the step (water moved between the
    storages); the absolute residual and multiaquifer's ratio are kept as well."""

    def __enter__(self):
        self.orig = C.m1.Solver.advance
        self.rel, self.ok, self.it = [], [], []
        self.absres, self.m1ratio, self.n_closed = [], [], 0
        orig, rec = self.orig, self

        def wrapped(s, *a, **k):
            H, bal = orig(s, *a, **k)
            res_m3, r_m1 = s.balance_error(bal)
            ext = abs(bal["W"]) + abs(bal["E"]) + abs(bal["Q"]) + abs(bal["boundary"])
            sto = abs(bal["dV_aquifer"]) + abs(bal["dV_aquitard"])
            if ext > 0:
                r = r_m1
            else:
                rec.n_closed += 1
                r = res_m3 / sto if sto > 0 else 0.0
            rec.rel.append(abs(r))
            rec.absres.append(abs(res_m3))
            rec.m1ratio.append(abs(r_m1))
            rec.ok.append(bool(bal.get("picard_converged", True)))
            rec.it.append(int(bal.get("iter", 0)))
            return H, bal
        C.m1.Solver.advance = wrapped
        return self

    def summary(self):
        out = super().summary()
        out.update({"max_abs_residual_m3": float(max(self.absres)) if self.absres else 0.0,
                    "steps_without_external_flow": self.n_closed,
                    "multiaquifer_ratio_max": float(max(self.m1ratio)) if self.m1ratio else 0.0})
        return out


def solve(args):
    field, n, tau, M = args
    with StepBalance() as rec:
        if field == "smooth":
            A, _ = T8.solve(n, tau, M)
        else:
            A = T20._solve_jump(n, tau, M)
    sm = rec.summary()
    C.log(NAME, f"{field} n={n} tau={tau} M={M} balance={rec.max_rel:.2e} (abs {sm['max_abs_residual_m3']:.1e} m3)")
    return (field, n, tau, M), (A, sm)


def jobs(repro=False):
    J = set()
    d = R["dx"]
    for n in (d["n"] if not repro else d["n"][:3]):
        J.add(("smooth", n, d["tau"], d["M"]))
    e = R["delta"]
    for M in (e["M"] if not repro else e["M"][:3]):
        J.add(("smooth", e["n"], e["tau"], M))
    if not repro:
        J.add(("smooth", e["n"], e["tau"], 128))
    t = R["tau"]
    for tau in (t["tau"] if not repro else t["tau"][:3]):
        J.add(("smooth", t["n"], tau, t["M"]))
    if not repro:
        J.add(("smooth", t["n"], 1 / 256, t["M"]))
    st = R["together"]["stages_n_M_tau"]
    for f in (R["together"]["fields"] if not repro else ["smooth"]):
        for (n, M, tau) in (st if not repro else st[:3]):
            J.add((f, n, tau, M))
    return sorted(J, key=lambda x: -x[1] ** 2 / x[2])


def to(A, n):
    return T8.coarsen(A, n) if A.shape[1] != n else A


def rms(x):
    return float(np.sqrt(np.mean(x ** 2)))


def orders_ref(sol, keys, ref):
    """Method (1): errors against the reference (each on its own grid, the reference averaged)."""
    e = [rms(sol[k] - to(sol[ref], sol[k].shape[1])) for k in keys]
    emax = [float(np.max(np.abs(sol[k] - to(sol[ref], sol[k].shape[1])))) for k in keys]
    return {"rms_m": e, "max_m": emax, "order": [float(np.log2(e[i] / e[i + 1])) for i in range(len(e) - 1)]}


def orders_noref(sol, keys):
    """Method (2): consecutive triples, all averaged to the coarsest grid of the triple."""
    out = []
    for i in range(len(keys) - 2):
        a, b, c = (sol[k] for k in keys[i:i + 3])
        n = a.shape[1]
        d1 = rms(to(a, n) - to(b, n))
        d2 = rms(to(b, n) - to(c, n))
        out.append({"triple": [list(k) for k in keys[i:i + 3]], "norm_4h_2h": d1, "norm_2h_h": d2,
                    "p": float(np.log2(d1 / d2))})
    return out


def gci(sol, keys):
    """Roache GCI, Fs = 1.25, at the points of t20, three finest stages (r = 2)."""
    f, m, c = (sol[k] for k in keys[-1:-4:-1])
    out = []
    for (x, y) in PTS:
        vf, vm, vc = (np.array([T20._value_at_point(A[k], A.shape[1], x, y) for k in range(3)]) for A in (f, m, c))
        for k in range(3):
            e21, e32 = vm[k] - vf[k], vc[k] - vm[k]
            rec = {"x": x, "y": y, "aquifer": k + 1, "fine": float(vf[k]), "medium": float(vm[k]), "coarse": float(vc[k])}
            if e21 != 0 and e32 != 0 and np.sign(e21) == np.sign(e32):
                p = float(np.log(abs(e32 / e21)) / np.log(2.0))
                rec.update(p=p, gci_fine_pct=float(100 * 1.25 * abs(e21 / vf[k]) / (2 ** p - 1)))
            else:
                rec.update(p=None, gci_fine_pct=None, note="oscillatory or zero difference")
            out.append(rec)
    return out


def main(repro=False):
    run = C.Run(__file__, NAME, extra=[Path(T8.__file__), Path(T20.__file__)], repro=repro)
    nw, info = C.workers()
    J = jobs(repro)
    C.log(NAME, f"{len(J)} solutions, workers {nw}")
    out = dict(C.parallel(solve, J, nw))
    sol = {k: v[0] for k, v in out.items()}
    res = {"balance_per_solution": {"|".join(map(str, k)): v[1] for k, v in out.items()}}
    d, e, t, tg = R["dx"], R["delta"], R["tau"], R["together"]
    kd = [("smooth", n, d["tau"], d["M"]) for n in d["n"] if ("smooth", n, d["tau"], d["M"]) in sol]
    ke = [("smooth", e["n"], e["tau"], M) for M in e["M"] if ("smooth", e["n"], e["tau"], M) in sol]
    kt = [("smooth", t["n"], tau, t["M"]) for tau in t["tau"] if ("smooth", t["n"], tau, t["M"]) in sol]
    res["dx"] = {"keys": kd, "without_reference": orders_noref(sol, kd)}
    res["delta"] = {"keys": ke, "without_reference": orders_noref(sol, ke)}
    res["tau"] = {"keys": kt, "without_reference": orders_noref(sol, kt)}
    if not repro:
        res["dx"]["with_reference"] = orders_ref(sol, kd[:3], kd[3])
        res["delta"]["with_reference"] = orders_ref(sol, ke, ("smooth", e["n"], e["tau"], 128))
        res["tau"]["with_reference"] = orders_ref(sol, kt, ("smooth", t["n"], 1 / 256, t["M"]))
    res["together"] = {}
    for f in tg["fields"]:
        kk = [(f, n, tau, M) for (n, M, tau) in tg["stages_n_M_tau"] if (f, n, tau, M) in sol]
        if not kk:
            continue
        rec = {"keys": kk, "without_reference": orders_noref(sol, kk)}
        if len(kk) == 4:
            rec["with_reference"] = orders_ref(sol, kk[:3], kk[3])
            rec["per_aquifer_rms_m"] = [[rms(sol[k][L] - to(sol[kk[3]], sol[k].shape[1])[L]) for L in range(3)]
                                        for k in kk[:3]]
            rec["gci"] = gci(sol, kk)
        res["together"][f] = rec
    p2 = C.CFG["thresholds"]["P2"]["order_range"]
    p3 = C.CFG["thresholds"]["P3"]["order_range"]
    chk = {}
    for k in ("dx", "delta"):
        ps = [x["p"] for x in res[k]["without_reference"]]
        chk[k] = {"p": ps, "passed": all(p2[0] <= p <= p2[1] for p in ps)}
    for f, rec in res["together"].items():
        ps = [x["p"] for x in rec["without_reference"]]
        chk[f"together_{f}"] = {"p": ps, "passed": all(p2[0] <= p <= p2[1] for p in ps)}
    ps = [x["p"] for x in res["tau"]["without_reference"]]
    chk["tau_P3"] = {"p": ps, "passed": all(p3[0] <= p <= p3[1] for p in ps)}
    res["P2_P3"] = chk
    if not repro:
        rows = []
        f9, f14 = "results/json/t9_separate_convergence.json", "results/json/t14_joint_convergence.json"
        for k, ok in (("dx", "dx"), ("delta", "delta"), ("tau", "tau")):
            o = C.old_value(f9, [ok, "order"])
            nn = res[k]["with_reference"]["order"]
            for i, (a, b) in enumerate(zip(o, nn)):
                rows.append(C.on_row(f"{k}|order_ref|{i}", a, f9, f"{ok}.order[{i}]", b, f"results/refresh/{NAME}.json",
                                     f"results.{k}.with_reference.order[{i}]", "same computation: must agree (code)"))
        o = C.old_value(f14, ["order_rmse"])
        nn = res["together"]["smooth"]["with_reference"]["order"]
        for i, (a, b) in enumerate(zip(o, nn)):
            rows.append(C.on_row(f"together|order_ref|{i}", a, f14, f"order_rmse[{i}]", b, f"results/refresh/{NAME}.json",
                                 f"results.together.smooth.with_reference.order[{i}]", "same computation: must agree (code)"))
        C.old_new_rows(NAME, rows)
    bals = list(res["balance_per_solution"].values())
    run.save(res, balance={"max_relative": max(b["max_rel"] for b in bals),
                           "max_abs_residual_m3": max(b["max_abs_residual_m3"] for b in bals),
                           "multiaquifer_ratio_max": max(b["multiaquifer_ratio_max"] for b in bals),
                           "picard_all_converged": all(b["picard_all"] for b in bals),
                           "definition": "closed problems (no external flow): residual / (|dV_aquifers| + "
                                         "|dV_aquitards|) of the step; otherwise multiaquifer balance_error",
                           "note": "recorded by wrapping Solver.advance (StepBalance, a subclass of "
                                   "common.BalanceRecorder)"})


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
