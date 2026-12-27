"""Shared helpers for the revision checks R1-R10.

* run metadata (versions, git commit, wall time) and JSON/CSV writers;
* the heterogeneous example of the first version of the article (its Table 5) on the original 80x40 grid,
  on a refined 160x80 grid, and on laterally extended domains;
* a time-stepping loop identical to ``Solver.simulate`` that also records
  aquitard face fluxes and water budgets after every step;
* Laplace-domain multilayer solution in mpmath (complex p) for Talbot / de Hoog.
"""
import csv
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import multiaquifer as m1  # noqa: E402

OUT = ROOT / "results" / "revision"
FIG = OUT / "fig"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------- metadata / output
def git_commit():
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, timeout=10)
        return r.stdout.strip() if r.returncode == 0 else None
    except Exception:
        return None


def versions():
    import scipy
    v = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
         "platform": platform.platform()}
    try:
        import mpmath
        v["mpmath"] = mpmath.__version__
    except ImportError:
        pass
    return v


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def save(name, results, params, t_start, rows=None, balance=None):
    """Write results/revision/<name>.json (+ .csv if rows are given).
    balance: dict with the maximum relative balance residual of all FV runs, or a note."""
    data = {"script": name, "parameters": params, "versions": versions(), "git_commit": git_commit(),
            "wall_time_s": round(time.time() - t_start, 2),
            "balance_residual": balance if balance is not None else
            {"max_relative": None, "note": "not applicable: no finite-volume run in this script"},
            "results": results}
    with open(OUT / f"{name}.json", "w", encoding="utf-8") as f:
        json.dump(jsonable(data), f, indent=1, ensure_ascii=True)
    if rows:
        write_csv(OUT / f"{name}.csv", rows)
    return data


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: jsonable(r.get(k)) for k in keys})


def load(name):
    with open(OUT / f"{name}.json", encoding="utf-8") as f:
        return json.load(f)


# ---------------------------------------------------------------- heterogeneous example
def t5_namespace():
    """Execute the parameter part of experiments/t5_heterogeneous.py exactly as t6/t12/t15 do."""
    src = open(ROOT / "experiments" / "t5_heterogeneous.py", encoding="utf-8").read().split("\nresults_out, R = {}, {}")[0]
    ns = {}
    exec(compile(src, "t5", "exec"), ns)
    return ns


KV0_THICK = [1e-4, 5e-5]
BQ_THICK = [15.0, 20.0]
SS_THICK = [4e-4, 4e-4]
HL, HR = [18.0, 17.0, 16.5], [16.0, 15.5, 15.0]
WELLS = [(1, 20, 30, 800.0), (1, 20, 50, 800.0), (1, 12, 40, 600.0), (2, 28, 40, 1000.0)]
POINTS = {"window": (26, 56), "well_762": (20, 30), "well_1262": (20, 50), "west": (32, 10),
          "centre_1012": (20, 40)}


def pad_cells(L):
    """Extra columns as in t15: 25 m growing by 1.2 away from the domain."""
    d, s = [], 0.0
    while s < L:
        d.append(25.0 * 1.2 ** (len(d) + 1))
        s += d[-1]
    return d[::-1]


class Case:
    """Thick- or thin-aquitard heterogeneous example.

    refine: 1 (80x40, 25 m) or 2 (160x80, 12.5 m). With refine=2 every original cell is split
    into 2x2 cells; a well is spread equally over the four sub-cells and an observation point
    (original cell centre = common corner of the four sub-cells) is the mean of the four.
    ext: lateral extension (m) of the west and east boundaries, as in t15 (refine=1 only).
    window: False removes the window in aquitard 1 (K'_1 uniform).
    thick: True = thick aquitards of t6/t12, False = thin aquitards of t5.
    heterogeneous: False = homogeneous fields of t5 (K = 8, 12, 20; K' = 1e-3, 5e-4)."""

    def __init__(s, refine=1, ext=0.0, window=True, thick=True, heterogeneous=True):
        ns = t5_namespace()
        s.ns = ns
        s.refine, s.ext, s.window, s.thick, s.het = refine, ext, window, thick, heterogeneous
        nx0, ny0 = ns["nx"], ns["ny"]
        Lx = ns["Lx"]
        if refine == 1:
            g5 = ns["g"]
            pad = pad_cells(ext) if ext > 0 else []
            p = len(pad)
            dx = np.array(pad + list(g5.dx) + pad[::-1])
            s.g = m1.Grid(dx, g5.dy, x0=-sum(pad)) if p else g5
            K, Kv = ns["k_fields"](heterogeneous)
            ed = (lambda a: np.pad(np.broadcast_to(a, (ny0, nx0)), ((0, 0), (p, p)), mode="edge")) if p else \
                (lambda a: a)
            s.p = p
        else:
            if ext:
                raise ValueError("extension only for refine=1")
            n = refine
            s.g = m1.Grid(np.full(nx0 * n, Lx / (nx0 * n)), np.full(ny0 * n, ns["Ly"] / (ny0 * n)))
            ns["X"], ns["Y"] = np.meshgrid(s.g.xc, s.g.yc)
            K, Kv = ns["k_fields"](heterogeneous)
            ed = lambda a: a
            s.p = 0
        g = s.g
        s.nx, s.ny = g.nx, g.ny
        if heterogeneous:
            K = [ed(k) for k in K]
            Kv = [ed(k) for k in Kv]
        if thick:
            if heterogeneous:
                Kv = [Kv[0] / 1e-3 * KV0_THICK[0], Kv[1] / 5e-4 * KV0_THICK[1]]
            else:
                Kv = [KV0_THICK[0], KV0_THICK[1]]
            if not window:
                Kv = [np.full((g.ny, g.nx), KV0_THICK[0]), Kv[1]]
            s.bq, s.Ss_on = list(BQ_THICK), list(SS_THICK)
        else:
            if not window:
                Kv = [np.full((g.ny, g.nx), 1e-3), Kv[1]]
            s.bq, s.Ss_on = [6.0, 8.0], [3e-4, 2e-4]
        s.K, s.Kv = K, Kv
        X = np.broadcast_to(g.xc, (g.ny, g.nx))
        if refine == 1 and not ext:
            s.hd = ns["hd"]
        elif refine == 1:
            s.hd = []
            for k in range(3):
                h = np.where(X < Lx / 2, HL[k], HR[k])
                s.hd.append(np.where((np.arange(g.nx) == 0) | (np.arange(g.nx) == g.nx - 1), h, np.nan))
        else:
            dx0 = Lx / nx0
            s.hd = [np.where(X < dx0, HL[k], np.where(X > Lx - dx0, HR[k], np.nan)) for k in range(3)]

    # cells of an original (j, i) location on the current grid
    def cells(s, j, i):
        if s.refine == 1:
            return [(j, i + s.p)]
        n = s.refine
        return [(n * j + a, n * i + b) for a in range(n) for b in range(n)]

    def wells(s, scale=1.0):
        out = []
        for (k, j, i, Q) in WELLS:
            cc = s.cells(j, i)
            out += [m1.Well(k, jj, ii, scale * Q / len(cc)) for (jj, ii) in cc]
        return out

    def base(s, storage=True, M=16, W=None):
        if W is None:
            W = 6e-4 if s.thick else (lambda t: 6e-4 * (1 + np.cos(2 * np.pi * (t - 60) / 365)))
        return dict(N=3, K=s.K, b=[0.0, 15.0, 25.0], S=[0.10, 3e-4, 4e-4], unconfined=True, z_bottom=0.0,
                    z_surface=20.0, E0=1.5e-3, Delta=3.0, nE=1.5, W=W, Kv=s.Kv, bq=s.bq,
                    Ss=s.Ss_on if storage else [0.0, 0.0], M=[M, M] if storage else [0, 0], hD=s.hd)

    def guess(s):
        nc = s.g.nc
        return [np.full(nc, 17.0), np.full(nc, 16.5), np.full(nc, 16.0)]


def run(y, H0, t_end, tau0, growth, tau_max, obs=(), flux_cols=(), maxit=50, tol=1e-8, keep_u_cols=()):
    """Same stepping as Solver.simulate. obs: list of lists of (layer, j, i) averaged per entry.
    flux_cols: list of (aquitard k, [cells]) -> mean face fluxes q_top, q_bot [m/d] after each step."""
    g = y.g
    nx = g.nx
    H = [np.asarray(h, float).ravel().copy() for h in H0]

    def observe(H):
        return [float(np.mean([H[k][j * nx + i] for (k, j, i) in grp])) for grp in obs]

    def fluxes(H):
        out = []
        for (k, cc) in flux_cols:
            M = y.m.M[k]
            qt, qb = [], []
            for (j, i) in cc:
                c = j * nx + i
                Kv, bq = y.m.Kv[k].ravel()[c], y.m.bq[k].ravel()[c]
                if M == 0:
                    q = Kv / bq * (H[k][c] - H[k + 1][c])
                    qt.append(q); qb.append(q)
                else:
                    ce = 2 * Kv / (bq / M)
                    qt.append(ce * (H[k][c] - y.u[k][0, c]))
                    qb.append(ce * (y.u[k][-1, c] - H[k + 1][c]))
            out.append((float(np.mean(qt)), float(np.mean(qb))))
        return out

    if any(Mk > 0 for Mk in y.m.M) and y.u[0] is None:
        y._aquitard_initial(H)
    t, tau = 0.0, tau0
    tl, ob, fl, bals = [0.0], [observe(H)], [fluxes(H)], []
    while t < t_end * (1 - 1e-12):
        tau = min(tau, t_end - t)
        H, bal = y.advance(H, t, tau, maxit, tol)
        t += tau
        tl.append(t)
        ob.append(observe(H))
        fl.append(fluxes(H))
        bals.append(bal)
        tau *= growth
        if tau_max:
            tau = min(tau, tau_max)
    rel = [abs(y.balance_error(b)[1]) for b in bals]
    return dict(H=H, t=np.array(tl), obs=np.array(ob), flux=np.array(fl) if flux_cols else None,
                bals=bals, balance_max=float(max(rel)) if rel else 0.0,
                iter_max=int(max(b["iter"] for b in bals)) if bals else 0)


def reach_time(t, s, d):
    """First time at which s reaches d (linear interpolation), None if never."""
    s = np.asarray(s)
    k = int(np.argmax(s >= d))
    if s[k] < d:
        return None
    if k == 0:
        return float(t[0])
    return float(np.interp(d, [s[k - 1], s[k]], [t[k - 1], t[k]]))


def budget_totals(bals):
    return {q: float(sum(b[q] for b in bals)) for q in ("dV_aquifer", "dV_aquitard", "W", "E", "Q", "boundary")}


def budget_rates(bals):
    """Rates per step [m3/d] and step end times."""
    tt = np.array([b["t"] for b in bals])
    dt = np.diff(np.r_[0.0, tt])
    r = {q: np.array([b[q] for b in bals]) / dt for q in ("dV_aquifer", "dV_aquitard", "W", "E", "Q", "boundary")}
    return tt, r


# ---------------------------------------------------------------- Laplace reference (mpmath)
def laplace_multilayer_mp(r, p, T, S, Kv, bq, Ss, Q, top=None, bottom=None):
    """Drawdown in the Laplace domain for complex p (same model as multiaquifer.analytical.multi_aquifer_laplace).
    Returns a list of mpc, one value per aquifer."""
    import mpmath as mp
    N = len(T)
    p = mp.mpmathify(p)

    def edge(Kv_, bq_, Ss_):
        c = mp.mpf(Kv_) / bq_
        if Ss_ == 0:
            return c
        lam = bq_ * mp.sqrt(p * Ss_ / Kv_)
        return c * lam * mp.coth(lam)

    B = mp.matrix(N, N)
    if top is not None:
        B[0, 0] += edge(*top)
    if bottom is not None:
        B[N - 1, N - 1] += edge(*bottom)
    for k in range(N - 1):
        c = mp.mpf(Kv[k]) / bq[k]
        if Ss[k] == 0:
            a = d = c
        else:
            lam = bq[k] * mp.sqrt(p * Ss[k] / Kv[k])
            a = c * lam * mp.coth(lam)
            d = c * lam * mp.csch(lam)
        B[k, k] += a
        B[k + 1, k + 1] += a
        B[k, k + 1] -= d
        B[k + 1, k] -= d
    Dm = [1 / mp.sqrt(mp.mpf(t)) for t in T]
    A = mp.matrix(N, N)
    for i in range(N):
        for j in range(N):
            A[i, j] = Dm[i] * ((S[i] * p if i == j else 0) + B[i, j]) * Dm[j]
    q = mp.matrix([Dm[i] * Q[i] for i in range(N)])
    if N == 1:
        lam = A[0, 0]
        return [Dm[0] * mp.besselk(0, r * mp.sqrt(lam)) * q[0] / (2 * mp.pi * p)]
    E, ER = mp.eig(A)
    ERi = mp.inverse(ER)
    w = ERi * q
    for i in range(N):
        w[i] *= mp.besselk(0, r * mp.sqrt(E[i]))
    v = ER * w
    return [Dm[i] * v[i] / (2 * mp.pi * p) for i in range(N)]


def invert_mp(T, S, Kv, bq, Ss, Q, r, t, layer, method="talbot", dps=30, top=None, bottom=None):
    """Time-domain drawdown of one aquifer by mpmath.invertlaplace."""
    import mpmath as mp
    with mp.workdps(dps):
        f = lambda p: laplace_multilayer_mp(r, p, T, S, Kv, bq, Ss, Q, top, bottom)[layer]
        return [float(mp.re(mp.invertlaplace(f, tt, method=method))) for tt in np.atleast_1d(t)]
