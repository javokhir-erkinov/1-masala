"""B: unconfined aquifer and evaporation, homogeneous plan (the example stage, section 4; configs/example.json B).

Quarter plane, well in the corner cell (well cell 5 m, corner 2.5 x 2.5 m, rate Q/4), cells growing by 1.3 up to
20 km [28 x 28]. Cases B1-B4; reference: graded column of the 0.5 % rule 2.5 times finer, steps (400; 1.005)
(B3: second reference (200; 1.01)); variants: rule 0.5 + 0.5 %, rule 1 + 1 %, column only, steps only, M = 10 and
M = 1 with (5; 1.2). Errors in % U (initial T), all cells, three aquifers, output times t >= 1 d. L0 (B2, B3, B4), L2.
Usage: python experiments/example/b1_water_table.py [--repro]
"""
import sys
import time
import pickle
import hashlib
import inspect
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as X  # noqa: E402
import numpy as np  # noqa: E402
import multiaquifer as m1  # noqa: E402
from graded_solver import GradedSolver  # noqa: E402

NAME = "b1_water_table"
B = X.CFG["B"]
A1 = X.EX["aquifer1"]
MARKS = [float(m) for m in B["output_times_d"]]
TMIN = B["t_min_d"]


def grid():
    G = B["grid"]
    d, s, h = [G["corner_cell_m"][0]], G["corner_cell_m"][0], G["well_cell_m"]
    while s <= G["extent_m"]:
        h *= G["growth"]
        d.append(h)
        s += h
    d = np.array(d)
    return m1.Grid(d, d.copy())


def params(case):
    c = B["cases"][case]
    Kv = list(B["Kprime"])
    Ss = list(B["Ss_prime"])
    Sy = B["Sy"]
    if "Kprime1" in c:
        Kv[0] = c["Kprime1"]
    if "Ss_prime1" in c:
        Ss[0] = c["Ss_prime1"]
    if "Sy" in c:
        Sy = c["Sy"]
    return dict(Kv=Kv, Ss=Ss, Sy=Sy, layer=c["aquifer"] - 1, Q=c["Q"])


def fracs(case, tol, fine=1.0):
    p = params(case)
    return [X.graded_fracs(B["bprime_m"][k], p["Kv"][k], p["Ss"][k], tol, TMIN, fine) for k in range(2)]


def column(case, spec):
    if spec == "ref":
        return fracs(case, 0.005, 2.5)
    if spec.startswith("graded"):
        return fracs(case, float(spec[6:]))
    if spec.startswith("M"):
        M = int(spec[1:])
        return [np.full(M, 1.0 / M)] * 2
    raise ValueError(spec)


def step_seq(spec):
    if spec == "ref":
        n0, f = X.CFG["steps"]["reference"]
        return X.steps(TMIN, MARKS[-1], n0, f, MARKS)
    if spec == "ref2":
        n0, f = X.CFG["steps"]["reference_2"]
        return X.steps(TMIN, MARKS[-1], n0, f, MARKS)
    if spec == "f12":
        return X.steps(TMIN, MARKS[-1], 5, 1.2, MARKS)
    return X.pair_steps(float(spec), TMIN, MARKS[-1], MARKS)


VARIANTS = {"reference": ("ref", "ref"), "rule_05_05": ("graded0.005", "0.005"), "rule_1_1": ("graded0.01", "0.01"),
            "column_only": ("graded0.005", "ref"), "steps_only": ("ref", "0.005"), "M10": ("M10", "f12"),
            "M1": ("M1", "f12")}


def specs():
    out = []
    for case in B["cases"]:
        for v, (col, st) in VARIANTS.items():
            out.append(dict(case=case, variant=v, column=col, steps=st))
        if case == "B3":
            out.append(dict(case=case, variant="reference_2", column="ref", steps="ref2"))
    return out


def job(spec):
    t0 = time.time()
    g = grid()
    p = params(spec["case"])
    fr = column(spec["case"], spec["column"])
    taus = step_seq(spec["steps"])
    model = m1.Model(g, N=3, K=[B["K1"], B["T2"], B["T3"]], b=[1.0, 1.0, 1.0], S=[p["Sy"], B["S2"], B["S3"]],
                     unconfined=True, z_bottom=A1["bottom_z_m"], z_surface=A1["ground_z_m"], E0=A1["E0_m_d"],
                     Delta=A1["Delta_m"], nE=A1["nE"], W=A1["W_m_d"], Kv=p["Kv"], bq=list(B["bprime_m"]), Ss=p["Ss"],
                     M=[len(f) for f in fr],
                     well_list=[m1.Well(p["layer"], 0, 0, p["Q"] * B["grid"]["well_rate_factor"])])
    y = GradedSolver(model, fr)
    H0 = [np.full(g.nc, X.EX["initial_head_all_m"]) for _ in range(3)]
    r = X.RF.march(y, H0, taus, obs={"corner_l1": [(0, 0)]}, field_times=MARKS)
    fields = np.array([[H0[k] - r["fields"][m][k] for k in range(3)] for m in MARKS])   # drawdown (nt, 3, nc)
    h1 = np.array([r["fields"][m][0] for m in MARKS])
    A = g.A.ravel()
    stopped = [(4.0 * float(np.sum(A[(A1["ground_z_m"] - hh) >= A1["Delta_m"] - 1e-12])) / 1e6) for hh in h1]
    out = dict(spec=spec, n_steps=len(taus), cells=[len(f) for f in fr], fields=fields,
               min_thickness_m=float(np.min(r["obs"][:, 0]) - A1["bottom_z_m"]),
               min_thickness_t_d=float(r["t"][int(np.argmin(r["obs"][:, 0]))]),
               evaporation_stopped_km2_full_plane=stopped, balance_max=r["balance_max"], picard_all=r["picard_all"],
               iter_max=r["iter_max"],
               n_e=X.n_e_check(taus, MARKS, tol=(None if spec["steps"] in ("ref", "ref2", "f12") else float(spec["steps"]))),
               aquitard_water_m3=[float(np.sum(w)) for w in y.water], wall_s=round(time.time() - t0, 1))
    return out


def _cache_dir():
    """Finished runs of a main run are cached; key: source of the run functions, configs/example.json and the
    common files (the repro run never uses the cache)."""
    h = hashlib.sha256()
    for f in (grid, params, fracs, column, step_seq, job):
        h.update(inspect.getsource(f).encode())
    for f in X.COMMON_FILES:
        h.update(X.sha256(f).encode())
    return X.OUT / "cache" / "b1" / h.hexdigest()[:12]


def _dispatch(arg):
    spec, use_cache = arg
    if not use_cache:
        return job(spec)
    d = _cache_dir()
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{spec['case']}_{spec['variant']}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    r = job(spec)
    f.write_bytes(pickle.dumps(r))
    return r


def U(case):
    p = params(case)
    Q = p["Q"]
    T = [B["K1"] * (A1["initial_head_m"] - A1["bottom_z_m"]), B["T2"], B["T3"]]
    j = p["layer"]
    return [Q / (4 * np.pi * np.sqrt(T[i] * T[j])) for i in range(3)]


def errors(run, ref, case, nc_x):
    """Largest |error| per aquifer over all cells and output times, in % U, with time and cell."""
    e = run["fields"] - ref["fields"]
    Uc = U(case)
    out = []
    for k in range(3):
        ek = e[:, k, :]
        it, ic = np.unravel_index(int(np.argmax(np.abs(ek))), ek.shape)
        out.append({"pct_U": float(100 * abs(ek[it, ic]) / Uc[k]), "signed_pct_U": float(100 * ek[it, ic] / Uc[k]),
                    "cm": float(100 * ek[it, ic]), "t_d": MARKS[it], "cell_j_i": [int(ic // nc_x), int(ic % nc_x)],
                    "U_m": Uc[k]})
    return out


def main(repro=False):
    run = X.Run(__file__, NAME, repro=repro)
    nw, info = X.workers()
    sp = specs()
    run.log(f"B: {len(sp)} runs, workers {nw} {info}")
    recs = X.parallel(_dispatch, [(s, not repro) for s in sorted(sp, key=lambda s: s["column"] != "ref")], nw)
    R = {(r["spec"]["case"], r["spec"]["variant"]): r for r in recs}
    g = grid()
    res = {"grid": {"nx": g.nx, "ny": g.ny, "dx_m": g.dx}, "cases": {}}
    rows = []
    for case in B["cases"]:
        ref = R[(case, "reference")]
        c = {"U_m": U(case), "reference": {k: ref[k] for k in ("n_steps", "cells", "min_thickness_m", "min_thickness_t_d",
                                                               "evaporation_stopped_km2_full_plane", "balance_max",
                                                               "picard_all", "iter_max", "aquitard_water_m3")},
             "variants": {}}
        for v in list(VARIANTS) + (["reference_2"] if case == "B3" else []):
            if v == "reference":
                continue
            rv = R[(case, v)]
            err = errors(rv, ref, case, g.nx)
            c["variants"][v] = {"errors": err, "largest_pct_U": max(x["pct_U"] for x in err), "n_steps": rv["n_steps"],
                                "cells": rv["cells"], "min_thickness_m": rv["min_thickness_m"],
                                "evaporation_stopped_km2_full_plane": rv["evaporation_stopped_km2_full_plane"],
                                "balance_max": rv["balance_max"], "picard_all": rv["picard_all"], "n_e": rv["n_e"]}
            rows.append(dict(case=case, variant=v, n_steps=rv["n_steps"], cells=rv["cells"],
                             err1_pct_U=err[0]["pct_U"], err2_pct_U=err[1]["pct_U"], err3_pct_U=err[2]["pct_U"],
                             min_thickness_m=rv["min_thickness_m"]))
        if case == "B3":
            r2 = R[(case, "reference_2")]
            d = r2["fields"] - ref["fields"]
            c["reference_difference_cm"] = float(100 * np.max(np.abs(d)))
        res["cases"][case] = c
    # L0 and L2
    th = X.CFG["thresholds"]
    h0 = th["L0"]["initial_thickness_m"]
    drop = {cs: (h0 - res["cases"][cs]["reference"]["min_thickness_m"]) / h0 for cs in B["cases"]}
    res["L0"] = {"B2_drop_fraction": drop["B2"], "B2_passed": drop["B2"] >= th["L0"]["B2_water_table_drop_min_fraction"],
                 "B3_drop_fraction": drop["B3"], "B3_passed": drop["B3"] >= th["L0"]["B3_water_table_drop_min_fraction"],
                 "B4_stopped_km2_365": res["cases"]["B4"]["reference"]["evaporation_stopped_km2_full_plane"][-1],
                 "B4_passed": res["cases"]["B4"]["reference"]["evaporation_stopped_km2_full_plane"][-1] > 0.0}
    L2 = {}
    for v, lim in (("rule_05_05", th["L2"]["rule_05_05_pct_U"]), ("rule_1_1", th["L2"]["rule_1_1_pct_U"])):
        worst = max(((res["cases"][cs]["variants"][v]["largest_pct_U"], cs) for cs in B["cases"]))
        k = int(np.argmax([x["pct_U"] for x in res["cases"][worst[1]]["variants"][v]["errors"]]))
        e = res["cases"][worst[1]]["variants"][v]["errors"][k]
        L2[v] = {"threshold_pct_U": lim, "value_pct_U": worst[0], "case": worst[1], "aquifer": k + 1, "t_d": e["t_d"],
                 "cell_j_i": e["cell_j_i"], "passed": worst[0] <= lim}
    res["L2"] = L2
    bal = {"max_relative": max(r["balance_max"] for r in recs), "picard_all": all(r["picard_all"] for r in recs)}
    run.save(res, rows=rows, workers_used=nw, balance=bal)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
