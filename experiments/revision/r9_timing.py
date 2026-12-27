"""R9: wall time, peak memory and iteration counts of
  * the condensed scheme (multiaquifer, aquitards eliminated column by column),
  * the full system (same discretisation, every aquitard sub-cell an explicit unknown in one
    sparse system; multiaquifer with N = 3 + 2M layers, M = 0 links),
  * MODFLOW 6 (each aquitard sub-cell a model layer, as in t3_modflow.py),
for M = 8, 16, 32, 64 in the setting of t3 (three confined aquifers, two storative aquitards,
one well in aquifer 2, 175 steps growing by 1.05 to t = 10 d).

Every measurement runs in its own subprocess (median of 3 repeats). Peak memory is the peak
working set of the process that does the work (for MODFLOW 6: of the mf6 process, sampled
every 20 ms). A measurement that exceeds the time or memory limit is recorded as failed and
larger M are skipped for that method.

usage: python r9_timing.py [--repeats 3] [--timeout 1800] [--mem-gb 8]
       python r9_timing.py worker <method> <M> <out.json>     (internal)
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rcommon as rc  # noqa: E402
import multiaquifer as m1  # noqa: E402

T = [200.0, 100.0, 300.0]
S = [2e-4, 1e-4, 3e-4]
B = [10.0] * 3
KV = [2e-3, 1e-3]
BQ = [5.0, 8.0]
SS = [1e-4, 1e-4]
Q = 500.0
T_END, NSTP, TSM = 10.0, 175, 1.05
RR = [10.0, 30.0, 100.0]
MF6 = rc.ROOT / ".venv" / "Scripts" / "mf6.exe"


def grid():
    dx = m1.Grid.telescopic(20000.0, 2.0, 1.15)
    g = m1.Grid(dx, dx)
    c = g.nx // 2
    obs = [int(np.argmin(abs(g.xc - (g.xc[c] + r)))) for r in RR]
    return g, c, obs


def tau0():
    return T_END * (TSM - 1) / (TSM ** NSTP - 1)


# ------------------------------------------------------------------ workers
def work_condensed(M):
    g, c, obs = grid()
    t0 = time.perf_counter()
    mo = m1.Model(g, N=3, K=[T[k] / B[k] for k in range(3)], b=B, S=S, unconfined=False,
                  Kv=KV, bq=BQ, Ss=SS, M=[M, M], well_list=[m1.Well(1, c, c, Q)])
    y = m1.Solver(mo)
    t_setup = time.perf_counter() - t0
    t1 = time.perf_counter()
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * 3, T_END, tau0(), TSM,
                             obs_points=[(k, c, i) for k in range(3) for i in obs])
    t_solve = time.perf_counter() - t1
    bal = max(abs(y.balance_error(b)[1]) for b in bals)
    return dict(t_setup_s=t_setup, t_solve_s=t_solve, n_steps=len(bals),
                iterations=int(sum(b["iter"] for b in bals)), unknowns_global=3 * g.nc,
                unknowns_total=(3 + 2 * M) * g.nc, balance_max_relative=bal,
                heads_obs_end=o[-1].tolist(), times=tl.tolist(), obs=o.tolist())


def full_layers(M):
    """Layer list of the full system: aquifer, M sub-cells, aquifer, M sub-cells, aquifer.
    Link resistances reproduce the condensed scheme exactly: half sub-cell between an aquifer
    and the first/last sub-cell, a whole sub-cell between neighbouring sub-cells."""
    K, b, Sv, Kv, bq, aq = [], [], [], [], [], []
    for k in range(3):
        K.append(T[k] / B[k]); b.append(B[k]); Sv.append(S[k]); aq.append(len(K) - 1)
        if k < 2:
            h = BQ[k] / M
            for m in range(M):
                Kv.append(KV[k]); bq.append(h / 2 if m == 0 else h)
                K.append(0.0); b.append(h); Sv.append(SS[k] * h)
            Kv.append(KV[k]); bq.append(h / 2)
    return K, b, Sv, Kv, bq, aq


def work_full(M):
    g, c, obs = grid()
    t0 = time.perf_counter()
    K, b, Sv, Kv, bq, aq = full_layers(M)
    N = len(K)
    mo = m1.Model(g, N=N, K=K, b=b, S=Sv, unconfined=False, Kv=Kv, bq=bq, Ss=[0.0] * (N - 1),
                  M=[0] * (N - 1), well_list=[m1.Well(aq[1], c, c, Q)])
    y = m1.Solver(mo)
    t_setup = time.perf_counter() - t0
    t1 = time.perf_counter()
    H, tl, o, bals = y.simulate([np.zeros(g.nc)] * N, T_END, tau0(), TSM,
                             obs_points=[(aq[k], c, i) for k in range(3) for i in obs])
    t_solve = time.perf_counter() - t1
    bal = max(abs(y.balance_error(b_)[1]) for b_ in bals)
    return dict(t_setup_s=t_setup, t_solve_s=t_solve, n_steps=len(bals),
                iterations=int(sum(b_["iter"] for b_ in bals)), unknowns_global=N * g.nc,
                unknowns_total=N * g.nc, balance_max_relative=bal,
                heads_obs_end=o[-1].tolist(), times=tl.tolist(), obs=o.tolist())


def work_mf6(M, ws):
    import flopy
    import psutil
    g, c, obs = grid()
    t0 = time.perf_counter()
    th, kh, k33, ss, kind = [], [], [], [], []
    for k in range(3):
        th.append(B[k]); kh.append(T[k] / B[k]); k33.append(1e6); ss.append(S[k] / B[k]); kind.append(("q", k))
        if k < 2:
            for m in range(M):
                th.append(BQ[k] / M); kh.append(1e-12); k33.append(KV[k]); ss.append(SS[k]); kind.append(("a", k))
    nl = len(th)
    botm = -np.cumsum(th)
    sim = flopy.mf6.MFSimulation(sim_name="r9", sim_ws=ws, exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(T_END, NSTP, TSM)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-10, inner_dvclose=1e-12,
                         inner_maximum=1000, linear_acceleration="bicgstab",
                         csv_outer_output_filerecord="ims_outer.csv",
                         csv_inner_output_filerecord="ims_inner.csv")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="r9")
    flopy.mf6.ModflowGwfdis(gwf, nlay=nl, nrow=g.ny, ncol=g.nx, delr=g.dx, delc=g.dy, top=0.0,
                            botm=[np.full((g.ny, g.nx), z) for z in botm])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=k33)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    qlay = [i for i, t in enumerate(kind) if t[0] == "q"]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((qlay[1], c, c), -Q)]})
    rec = [(f"q{k + 1}_{n}", "HEAD", (qlay[k], c, i)) for k in range(3) for n, i in enumerate(obs)]
    flopy.mf6.ModflowUtlobs(gwf, continuous={"r9.obs.csv": rec}, digits=12)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="r9.cbc", saverecord=[("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    t_setup = time.perf_counter() - t0
    t1 = time.perf_counter()
    p = subprocess.Popen([str(MF6)], cwd=ws, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    pp = psutil.Process(p.pid)
    peak = 0
    while p.poll() is None:
        try:
            mi = pp.memory_info()
            peak = max(peak, getattr(mi, "peak_wset", mi.rss))
        except psutil.Error:
            break
        time.sleep(0.02)
    t_solve = time.perf_counter() - t1
    if p.returncode != 0:
        raise RuntimeError(f"mf6 exit code {p.returncode}")
    d = np.genfromtxt(os.path.join(ws, "r9.obs.csv"), delimiter=",", names=True)
    names = [f"Q{k + 1}_{n}" for k in range(3) for n in range(3)]
    o = np.column_stack([d[nm] for nm in names])
    outer = np.genfromtxt(os.path.join(ws, "ims_outer.csv"), delimiter=",", names=True)
    inner = np.genfromtxt(os.path.join(ws, "ims_inner.csv"), delimiter=",", names=True)
    # budget residual from the listing file: percent discrepancy (cumulative and rate) of the last step
    pct = None
    with open(os.path.join(ws, "r9.lst"), encoding="utf-8", errors="ignore") as f:
        for line in f:
            if "PERCENT DISCREPANCY" in line:
                try:
                    vals = [float(p.split()[0]) for p in line.split("=")[1:]]
                    pct = max(abs(v) for v in vals)
                except (ValueError, IndexError):
                    pass
    return dict(t_setup_s=t_setup, t_solve_s=t_solve, n_steps=NSTP,
                outer_iterations=int(np.atleast_1d(outer).size),
                inner_iterations=int(np.atleast_1d(inner).size),
                iterations=int(np.atleast_1d(inner).size),
                unknowns_global=nl * g.nc, unknowns_total=nl * g.nc, mf6_peak_wset_bytes=int(peak),
                balance_percent_difference_last_step=pct,
                heads_obs_end=o[-1].tolist(), times=np.r_[0.0, d["time"]].tolist(),
                obs=np.vstack([np.zeros(9), o]).tolist())


def worker(method, M, out):
    import psutil
    ws = None
    try:
        if method == "condensed":
            r = work_condensed(M)
        elif method == "full":
            r = work_full(M)
        else:
            ws = tempfile.mkdtemp(prefix=f"r9_mf6_M{M}_")
            r = work_mf6(M, ws)
        mi = psutil.Process().memory_info()
        r["python_peak_wset_bytes"] = int(getattr(mi, "peak_wset", mi.rss))
        r["peak_memory_bytes"] = r.get("mf6_peak_wset_bytes", r["python_peak_wset_bytes"])
        r["ok"] = True
    except MemoryError as e:
        r = dict(ok=False, error=f"MemoryError: {e}")
    finally:
        if ws:
            shutil.rmtree(ws, ignore_errors=True)
    with open(out, "w") as f:
        json.dump(rc.jsonable(r), f)


# ------------------------------------------------------------------ driver
def measure(method, M, timeout, mem_limit):
    import psutil
    fd, name = tempfile.mkstemp(suffix=".json", prefix="r9_")
    os.close(fd)
    out = Path(name)
    cmd = [sys.executable, __file__, "worker", method, str(M), str(out)]
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, cwd=rc.ROOT)
    pp = psutil.Process(p.pid)
    status = None
    while p.poll() is None:
        el = time.perf_counter() - t0
        try:
            mem = sum(q.memory_info().rss for q in [pp] + pp.children(recursive=True))
        except psutil.Error:
            mem = 0
        if el > timeout:
            status = f"timeout after {timeout} s"
        elif mem > mem_limit:
            status = f"memory limit {mem_limit / 2**30:.1f} GB exceeded"
        if status:
            for q in pp.children(recursive=True) + [pp]:
                try:
                    q.kill()
                except psutil.Error:
                    pass
            p.wait()
            break
        time.sleep(0.5)
    wall = time.perf_counter() - t0
    if status:
        return dict(ok=False, error=status, process_wall_s=wall)
    try:
        r = json.loads(out.read_text())
    except Exception as e:
        r = dict(ok=False, error=f"no worker output (exit {p.returncode}): {e}")
    try:
        out.unlink(missing_ok=True)
    except OSError:
        pass
    r["process_wall_s"] = wall
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--timeout", type=float, default=1800.0)
    ap.add_argument("--mem-gb", type=float, default=8.0)
    ap.add_argument("--Ms", default="8,16,32,64")
    ap.add_argument("--methods", default="condensed,full,mf6")
    ap.add_argument("--out", default="r9_timing", help="output name (JSON/CSV) in results/revision")
    a = ap.parse_args()
    import psutil
    t_start = time.time()
    Ms = [int(x) for x in a.Ms.split(",")]
    methods = a.methods.split(",")
    g, c, obs = grid()
    load_before = psutil.cpu_percent(interval=2.0)
    runs, summary, rows = {}, [], []
    failed = set()
    for M in Ms:
        for meth in methods:
            key = f"{meth}_M{M}"
            if meth in failed:
                summary.append(dict(method=meth, M=M, ok=False, error="skipped: failed at smaller M"))
                rows.append(summary[-1])
                continue
            reps = []
            for rep in range(a.repeats):
                r = measure(meth, M, a.timeout, a.mem_gb * 2**30)
                r["cpu_load_percent_other"] = psutil.cpu_percent(interval=0.5)
                reps.append(r)
                print(key, rep, r.get("ok"), round(r.get("t_solve_s", r["process_wall_s"]), 2), flush=True)
                if not r.get("ok"):
                    break
            runs[key] = [{k: v for k, v in r.items() if k not in ("times", "obs")} for r in reps]
            ok = [r for r in reps if r.get("ok")]
            if len(ok) < len(reps) or not ok:
                failed.add(meth)
                summary.append(dict(method=meth, M=M, ok=False, error=reps[-1].get("error")))
            else:
                med = lambda q: float(np.median([r[q] for r in ok]))
                summary.append(dict(method=meth, M=M, ok=True, n_repeats=len(ok),
                                    solve_wall_s_median=med("t_solve_s"),
                                    setup_wall_s_median=med("t_setup_s"),
                                    process_wall_s_median=med("process_wall_s"),
                                    peak_memory_MB_median=med("peak_memory_bytes") / 2**20,
                                    iterations=ok[0]["iterations"],
                                    outer_iterations=ok[0].get("outer_iterations"),
                                    unknowns_in_linear_system=ok[0]["unknowns_global"],
                                    unknowns_total=ok[0]["unknowns_total"],
                                    balance=ok[0].get("balance_max_relative",
                                                      ok[0].get("balance_percent_difference_last_step")),
                                    heads_obs_end=ok[0]["heads_obs_end"],
                                    _series=(ok[0]["times"], ok[0]["obs"])))
            rows.append({k: v for k, v in summary[-1].items() if k not in ("heads_obs_end", "_series")})
    # agreement between the methods at the observation points (whole series, common times)
    agree = []
    for M in Ms:
        ser = {s["method"]: s["_series"] for s in summary if s["M"] == M and s.get("ok")}
        if "condensed" not in ser:
            continue
        tc, oc = np.array(ser["condensed"][0]), np.array(ser["condensed"][1])
        for meth in ("full", "mf6"):
            if meth in ser:
                tm, om = np.array(ser[meth][0]), np.array(ser[meth][1])
                oi = np.column_stack([np.interp(tc, tm, om[:, j]) for j in range(om.shape[1])])
                agree.append(dict(M=M, method=meth, max_abs_head_diff_m=float(np.max(abs(oi - oc))),
                                  max_drawdown_m=float(np.max(abs(oc)))))
    for s in summary:
        s.pop("_series", None)
    bal_vals = [s["balance"] for s in summary if s.get("ok") and s["method"] != "mf6"]
    params = dict(T=T, S=S, b=B, Kv=KV, bq=BQ, Ss=SS, Q=Q, t_end=T_END, nstp=NSTP, tsm=TSM, tau0=tau0(),
                  grid_nx=g.nx, grid_ny=g.ny, obs_r=RR, Ms=Ms, repeats=a.repeats, timeout_s=a.timeout,
                  mem_limit_GB=a.mem_gb, methods=methods, mf6=str(MF6), cpu_count=os.cpu_count(),
                  ram_GB=psutil.virtual_memory().total / 2**30,
                  cpu_load_percent_before=load_before,
                  note=("timings were taken on a shared workstation; cpu_load_percent_other records the "
                        "system-wide CPU load right after each measurement"))
    rc.save(a.out, dict(summary=summary, agreement=agree, runs=runs), params, t_start, rows=rows,
            balance=dict(max_relative=max(bal_vals) if bal_vals else None,
                         note="multiaquifer runs (condensed and full); MODFLOW 6 percent discrepancy in summary"))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        worker(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    else:
        main()
