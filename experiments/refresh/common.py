"""Shared definitions of the recomputation stage (configs/refresh.json).

* run metadata (config copy and hash, git commit, SHA-256 of the script, this module and multiaquifer/*.py at start
  and end, versions, start time, wall time, seed) and the second-run comparison;
* error measures (i), (ii), (iii);
* time steps: steps() (rule settings) and legacy_steps() (Solver.simulate stepping), n_e, ln n_e - psi(n_e);
* the paper's rule M_j = ceil(sqrt(C t_c / (tol t_min)));
* numerical uncertainty u_num = u_ct + u_xy and print_value;
* the heterogeneous example on refined(n) grids and on the extended domains A and B;
* a time-marching loop that calls Solver.advance and records points, budgets, aquitard columns and fields;
* old_new.csv rows.
Existing functions of multiaquifer, rcommon and the revision scripts are called, not rewritten.
"""
import csv
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from scipy.special import digamma  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (ROOT, ROOT / "experiments" / "revision", ROOT / "experiments" / "aplus"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import multiaquifer as m1  # noqa: E402
import rcommon as RC  # noqa: E402

CFG_PATH = ROOT / "configs" / "refresh.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CFG["outputs"]["results_dir"]
FIG = ROOT / CFG["outputs"]["fig_dir"]
CSVD = ROOT / CFG["outputs"]["csv_dir"]
LOGD = ROOT / CFG["outputs"]["log_dir"]
for _d in (OUT, FIG, CSVD, LOGD):
    _d.mkdir(parents=True, exist_ok=True)
GEN = CFG["general"]
C_RULE = GEN["C_rule"]["value"]
SKIP = tuple(GEN["repeat"]["skip_keys"])
PACKAGE_FILES = sorted((ROOT / "multiaquifer").glob("*.py"))
EX = CFG["examples"]
S2D = CFG["settings_2d"]
MARKS_2D = [float(x) for x in S2D["output_times_d"]]
POINTS = {k: tuple(v) for k, v in EX["heterogeneous"]["points_j_i"].items()}
POINTS_XY = {k: tuple(v) for k, v in EX["heterogeneous"]["points_xy_m"].items()}


# ================================================================== metadata
def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rel(p):
    return str(Path(p).resolve().relative_to(ROOT)).replace("\\", "/")


def git_commit():
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, timeout=20)
        s = subprocess.run(["git", "status", "--porcelain", "--", "experiments", "configs", "multiaquifer"], cwd=ROOT,
                           capture_output=True, text=True, timeout=20)
        return {"commit": r.stdout.strip() or None, "tracked_code_clean": s.stdout.strip() == ""}
    except Exception:
        return {"commit": None, "tracked_code_clean": None}


def versions():
    import scipy
    v = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
         "platform": platform.platform()}
    for mod in ("mpmath", "flopy", "ttim", "matplotlib"):
        if mod in sys.modules:
            v[mod] = getattr(sys.modules[mod], "__version__", None)
    return v


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, np.floating):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, float):
        return None if not math.isfinite(o) else o
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def compare_obj(a, b, skip=SKIP):
    """Largest relative difference of all numbers of two JSON-like objects (columns.compare_obj)."""
    import columns as AP
    return AP.compare_obj(a, b, skip=skip)


def workers():
    """Free logical cores minus one (experiments/bounds/core.py workers())."""
    sys.path.insert(0, str(ROOT / "experiments" / "bounds"))
    import core
    return core.workers()


def log(name, msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOGD / f"refresh_{name}.log", "a", encoding="utf-8") as f:
        f.write(line + "\n")


class Run:
    """Metadata of one script run. save() writes results/refresh/<name>[_repro].json (+ csv rows)."""

    def __init__(self, script, name, extra=(), seed=None, repro=False):
        self.script = Path(script).resolve()
        self.name = name
        self.repro = repro
        self.seed = seed
        self.files = [self.script, Path(__file__).resolve(), CFG_PATH] + PACKAGE_FILES + [Path(e).resolve() for e in extra]
        self.h0 = {rel(f): sha256(f) for f in self.files}
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.t0 = time.time()
        log(name, f"start {'repro' if repro else 'main'} run")

    def save(self, results, rows=None, balance=None, suffix=None, npz=None):
        h1 = {rel(f): sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": rel(self.script), "name": self.name, "config_file": rel(CFG_PATH),
                "config_sha256": sha256(CFG_PATH), "config": CFG, "git": git_commit(),
                "hashes_start": self.h0, "hashes_end": h1, "hashes_equal": self.h0 == h1,
                "versions": versions(), "started": self.started,
                "wall_time_s": round(time.time() - self.t0, 2), "seed": self.seed,
                "balance": balance, "results": results}
        path = OUT / f"{self.name}{sfx}.json"
        path.write_text(json.dumps(jsonable(data), indent=1, ensure_ascii=True), encoding="utf-8")
        if rows:
            write_csv(OUT / f"{self.name}{sfx}.csv", rows)
        if npz:
            np.savez_compressed(OUT / f"{self.name}{sfx}.npz", **npz)
        if not data["hashes_equal"]:
            log(self.name, "WARNING: hashes changed during the run -> run invalid")
        if self.repro:
            main = OUT / f"{self.name}.json"
            if main.exists():
                a = json.loads(main.read_text(encoding="utf-8"))["results"]
                b = json.loads(json.dumps(jsonable(results)))
                a = restrict(a, b)                # second run on the subset of configs/refresh.json
                cmp = compare_obj(a, b)
                cmp["keys_compared"] = sorted(b) if isinstance(b, dict) else None
                cmp["passed"] = bool(cmp["max_rel_difference"] < 1e-12)
                data["comparison_with_main_run"] = cmp
                path.write_text(json.dumps(jsonable(data), indent=1, ensure_ascii=True), encoding="utf-8")
                log(self.name, f"repro comparison: {cmp}")
        log(self.name, f"saved {rel(path)} ({data['wall_time_s']} s)")
        return data


def restrict(a, b):
    """a restricted to the keys of b (recursively) when b holds a subset of a's keys."""
    if isinstance(a, dict) and isinstance(b, dict) and set(b) <= set(a):
        return {k: restrict(a[k], b[k]) for k in b}
    return a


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
    return json.loads((OUT / f"{name}.json").read_text(encoding="utf-8"))


# ================================================================== error measures
def measures(t, s_num, s_ref, U=None, t_min=0.0, fracs=tuple(GEN["error_measures"]["fractions_ii"])):
    """(i) max|e|/max s, (ii) pointwise |e|/s where s > f max s, (iii) max|e|/U; e = computed - reference."""
    t, sn, se = (np.asarray(x, float) for x in (t, s_num, s_ref))
    m = t >= t_min * (1 - 1e-12)
    t, sn, se = t[m], sn[m], se[m]
    e = sn - se
    k = int(np.argmax(np.abs(e)))
    out = {"t_min_d": t_min, "n_times": int(len(t)), "max_s_ref_m": float(se.max()),
           "max_abs_e_m": float(abs(e[k])), "e_at_max_m": float(e[k]), "t_at_max_abs_e_d": float(t[k]),
           "i": float(abs(e[k]) / se.max())}
    for f in fracs:
        mm = se > f * se.max()
        r = np.abs(e[mm]) / se[mm]
        j = int(np.argmax(r))
        out[f"ii_{int(round(f * 100))}pct"] = float(r[j])
        out[f"ii_{int(round(f * 100))}pct_t_d"] = float(t[mm][j])
        out[f"ii_{int(round(f * 100))}pct_signed"] = float(e[mm][j] / se[mm][j])
    if U is not None:
        out["U_m"] = float(U)
        out["iii"] = float(abs(e[k]) / U)
        out["iii_signed"] = float(e[k] / U)
    return out


def U_ij(Q, Ti, Tj):
    return Q / (4 * np.pi * np.sqrt(Ti * Tj))


# ================================================================== time steps
def steps(t_min, t_end, n0, f, marks=(), tau_max=None):
    """Rule stepping of configs/refresh.json general.steps. Returns the array of steps."""
    marks = sorted(set([float(m) for m in marks if 0 < m <= t_end] + [float(t_end)]))
    taus = [t_min / n0] * n0
    t = float(t_min)
    h = t_min / n0 * f
    mi = 0
    while t < t_end * (1 - 1e-12):
        while marks[mi] <= t + 1e-9 * max(1.0, t):
            mi += 1
        R = marks[mi] - t
        hh = min(h, tau_max) if tau_max else h
        if hh >= R * (1 - 1e-12):
            tau, short = R, True
        elif hh * (1 + f) > R:
            tau, short = R / 2, True
            if tau_max and tau > tau_max:
                tau = tau_max
        else:
            tau, short = hh, False
        taus.append(tau)
        t += tau
        if abs(t - marks[mi]) < 1e-9 * max(1.0, marks[mi]):
            t = marks[mi]
        h = hh if short else hh * f
    return np.array(taus)


def legacy_steps(tau0, f, tau_max, t_end):
    """Solver.simulate stepping."""
    t, tau, out = 0.0, float(tau0), []
    while t < t_end * (1 - 1e-12):
        tau = min(tau, t_end - t)
        out.append(tau)
        t += tau
        tau *= f
        if tau_max:
            tau = min(tau, tau_max)
    return np.array(out)


def step_times(taus):
    return np.concatenate([[0.0], np.cumsum(taus)])


def n_e_table(taus, marks):
    """n_e = t^2/sum tau^2 and ln n_e - psi(n_e) at the last step ending at or before every mark."""
    t = np.cumsum(taus)
    out = []
    for m in marks:
        k = int(np.searchsorted(t, m * (1 + 1e-12), side="right")) - 1
        if k < 0:
            out.append({"t_mark_d": m, "t_step_d": None, "n_e": None, "c_tau": None})
            continue
        ne = t[k] ** 2 / float(np.sum(taus[:k + 1] ** 2))
        out.append({"t_mark_d": m, "t_step_d": float(t[k]), "n_e": float(ne),
                    "c_tau": float(np.log(ne) - digamma(ne)), "exact_mark": bool(abs(t[k] - m) < 1e-9 * max(1, m))})
    return out


def setting_steps(name, kind="thick", t_end=365.0, marks=None):
    """Steps of a named 2D setting: rule1, rule05 (steps()), old (legacy)."""
    marks = MARKS_2D if marks is None else marks
    if name == "rule1":
        s = S2D["rule1"]
        r = GEN["rule_steps"]["tol_0.01"]
        return steps(s["t_min_d"], t_end, r["n0"], r["f"], marks, s["tau_max_d"])
    if name == "rule05":
        s = S2D["rule05"]
        r = GEN["rule_steps"]["tol_0.005"]
        return steps(s["t_min_d"], t_end, r["n0"], r["f"], marks, s["tau_max_d"])
    if name == "old":
        L = S2D["old"]["legacy_steps"] if kind == "thick" else CFG["runs"]["e3_thin"]["old"]["legacy_steps"]
        return legacy_steps(L["tau0"], L["f"], L["tau_max"], t_end)
    if name == "grid29":
        L = GEN["plan_grid"]["cheap_setting_365"]["legacy_steps"]
        return legacy_steps(L["tau0"], L["f"], L["tau_max"], t_end)
    raise ValueError(name)


# ================================================================== the paper's rule
def rule_M(tc, tol, t_min, C=C_RULE):
    return int(math.ceil(math.sqrt(C * tc / (tol * t_min))))


# ================================================================== numerical uncertainty
def u_xy(values, p_two=1.4):
    """values on 25, 12.5 (and 6.25) m grids. Returns dict with u_xy (signed if the fallback is used), p."""
    v = [float(x) for x in values]
    if len(v) == 2:
        p = p_two
        u = abs(v[0] - v[1]) / (1 - 2.0 ** (-p))
        return {"u_xy": u, "p": p, "rule": "two grids, p = 1.4", "values": v}
    d1, d2 = v[0] - v[1], v[1] - v[2]
    mono = d1 != 0 and d2 != 0 and np.sign(d1) == np.sign(d2)
    p = float(np.log2(abs(d1 / d2))) if mono else None
    if mono and 1.0 <= p <= 2.5:
        return {"u_xy": abs(v[0] - v[1]) / (1 - 2.0 ** (-p)), "p": p, "rule": "three grids", "values": v}
    big = d1 if abs(d1) >= abs(d2) else d2
    return {"u_xy": 3 * abs(big), "u_xy_signed": 3 * big, "p": p,
            "rule": "fallback: not monotone or p outside [1, 2.5]: 3 x largest difference", "values": v}


def print_value(x, u):
    """Last printed digit at the position of the first significant digit of u."""
    if x is None:
        return None
    if u is None or u == 0 or not np.isfinite(u):
        return f"{x:.6g}"
    e = int(math.floor(math.log10(abs(u))))
    nd = max(0, -e)
    ur = round(u, -e)
    if ur >= 10 ** (e + 1):
        e += 1
        nd = max(0, -e)
        ur = round(u, -e)
    xr = round(x, -e)
    return f"{xr:.{nd}f} ± {ur:.{nd}f}"


# ================================================================== heterogeneous example
HL = EX["heterogeneous"]["fixed_heads_m"]["west_column_i0"]
HR = EX["heterogeneous"]["fixed_heads_m"]["east_column_i79"]
WELLS = [tuple(w) for w in EX["heterogeneous"]["wells"]["list_k_j_i_Q"]]


def base_fields(kind="thick", het=True, window=True):
    """80 x 40 arrays of K (3) and K' (2) from t5 k_fields, scaled as t6/t12 (thick) or as t5 (thin)."""
    ns = RC.t5_namespace()
    ny, nx = ns["ny"], ns["nx"]
    K, Kv = ns["k_fields"](het)
    K = [np.broadcast_to(np.asarray(k, float), (ny, nx)).copy() for k in K]
    Kv = [np.broadcast_to(np.asarray(k, float), (ny, nx)).copy() for k in Kv]
    if kind == "thick":
        Kv = [Kv[0] / 1e-3 * RC.KV0_THICK[0], Kv[1] / 5e-4 * RC.KV0_THICK[1]]
        if not window:
            Kv[0] = np.full((ny, nx), RC.KV0_THICK[0])
    elif not window:
        Kv[0] = np.full((ny, nx), 1e-3)
    return ns, K, Kv


class Case:
    """Heterogeneous example on refined(n) and on the extended domains.

    kind: 'thick' (t6/t12) or 'thin' (t5); n: refinement (1, 2, 4); dom: ('A', km) x only, ('B', km) all sides,
    or None (main domain). In the main domain the two fixed-head columns are not split in x; in B every cell is
    split by n except the two new outer columns."""

    def __init__(self, kind="thick", n=1, dom=None, het=True, window=True):
        self.kind, self.n, self.dom, self.het, self.window = kind, n, dom, het, window
        ns, K, Kv = base_fields(kind, het, window)
        self.ns = ns
        ny0, nx0 = ns["ny"], ns["nx"]
        dx0, dy0 = np.full(nx0, 25.0), np.full(ny0, 25.0)
        px = py = []
        if dom is not None:
            L = 1000.0 * dom[1]
            pad = RC.pad_cells(L) if L > 0 else []
            px = pad
            py = pad if dom[0] == "B" else []
            if dom[0] == "A" and n != 1:
                raise ValueError("domain A only on the 25 m grid")
        self.px, self.py = len(px), len(py)
        dx = np.array(list(px) + list(dx0) + list(px)[::-1])
        dy = np.array(list(py) + list(dy0) + list(py)[::-1])
        pad2 = lambda a: np.pad(a, ((self.py, self.py), (self.px, self.px)), mode="edge")
        K = [pad2(k) for k in K]
        Kv = [pad2(k) for k in Kv]
        nxe, nye = len(dx), len(dy)
        # repeat counts: fixed-head columns (outermost x) whole in x
        rx = np.full(nxe, n)
        rx[0] = rx[-1] = 1
        ry = np.full(nye, n)
        self.rx, self.ry = rx, ry
        rep = lambda a: np.repeat(np.repeat(a, ry, axis=0), rx, axis=1)
        self.K = [rep(k) for k in K]
        self.Kv = [rep(k) for k in Kv]
        dxr = np.repeat(dx / rx, rx)
        dyr = np.repeat(dy / ry, ry)
        x0 = -float(np.sum(px)) if self.px else 0.0
        y0 = -float(np.sum(py)) if self.py else 0.0
        self.g = m1.Grid(dxr, dyr, x0=x0, y0=y0)
        g = self.g
        self.nx, self.ny = g.nx, g.ny
        # column/row start index of every extended-grid cell on the refined grid
        self.cx = np.concatenate([[0], np.cumsum(rx)[:-1]])
        self.cy = np.concatenate([[0], np.cumsum(ry)[:-1]])
        cols = np.arange(g.nx)
        self.hd = [np.where(np.broadcast_to(cols == 0, (g.ny, g.nx)), HL[k],
                            np.where(np.broadcast_to(cols == g.nx - 1, (g.ny, g.nx)), HR[k], np.nan))
                   for k in range(3)]
        if kind == "thick":
            self.bq, self.Ss_on = list(RC.BQ_THICK), list(RC.SS_THICK)
        else:
            self.bq, self.Ss_on = [6.0, 8.0], [3e-4, 2e-4]
        self.tc_max = [float(np.max(self.bq[k] ** 2 * self.Ss_on[k] / self.Kv[k])) for k in range(2)]

    def cells(self, j, i):
        """Cells of the original (j, i) 25 m cell on the current grid."""
        jj, ii = j + self.py, i + self.px
        return [(self.cy[jj] + a, self.cx[ii] + b) for a in range(self.ry[jj]) for b in range(self.rx[ii])]

    def flat(self, j, i):
        return [jj * self.nx + ii for (jj, ii) in self.cells(j, i)]

    def wells(self, scale=1.0):
        out = []
        for (k, j, i, Q) in WELLS:
            cc = self.cells(j, i)
            out += [m1.Well(k, jj, ii, scale * Q / len(cc)) for (jj, ii) in cc]
        return out

    def W(self):
        if self.kind == "thick":
            return EX["thick"]["W_m_d"]
        return lambda t: 6e-4 * (1 + np.cos(2 * np.pi * (t - 60) / 365))

    def base(self, M=None, storage=True):
        """Model keyword arguments; M = [M1, M2] (storage) or None/0 (storage-free)."""
        h = EX["heterogeneous"]
        st = storage and M is not None and any(M)
        return dict(N=3, K=self.K, b=list(h["b"]), S=list(h["S"]), unconfined=True, z_bottom=h["z_bottom_m"],
                    z_surface=h["z_ground_m"], E0=h["E0_m_d"], Delta=h["Delta_m"], nE=h["nE"], W=self.W(), Kv=self.Kv,
                    bq=self.bq, Ss=self.Ss_on if st else [0.0, 0.0], M=list(M) if st else [0, 0], hD=self.hd)

    def guess(self):
        nc = self.g.nc
        return [np.full(nc, v) for v in EX["heterogeneous"]["initial_guess_m"]]

    def to_base_grid(self, field):
        """Mean of the sub-cells of every original 80 x 40 cell (main-domain part)."""
        F = np.asarray(field).reshape(self.ny, self.nx)
        out = np.empty((40, 80))
        for j in range(40):
            for i in range(80):
                out[j, i] = np.mean([F[a, b] for (a, b) in self.cells(j, i)])
        return out


# ================================================================== time marching
def march(y, H0, taus, obs=None, flux=None, prof=None, prof_times=(), field_times=(), maxit=None, tol=None,
          u0=None):
    """Steps of Solver.advance with the given steps.
    obs: {name: [(layer, flat cell), ...]} -> mean head after every step;
    flux: {name: (aquitard k, [flat cells])} -> mean face fluxes q_top, q_bot [m/d] (downward positive);
    prof: {name: (aquitard k, [flat cells])} -> mean aquitard heads at prof_times; fields at field_times."""
    maxit = GEN["picard"]["maxit"] if maxit is None else maxit
    tol = GEN["picard"]["tol_m"] if tol is None else tol
    H = [np.asarray(h, float).ravel().copy() for h in H0]
    if u0 is not None:
        y.u = [None if u is None else np.array(u, float).copy() for u in u0]
    elif any(Mk > 0 for Mk in y.m.M) and y.u[0] is None:
        y._aquitard_initial(H)
    obs = obs or {}
    flux = flux or {}
    prof = prof or {}

    def o_now():
        return [float(np.mean([H[k][c] for (k, c) in v])) for v in obs.values()]

    def f_now():
        out = []
        for (k, cc) in flux.values():
            M = y.m.M[k]
            Kv, bq = y.m.Kv[k].ravel(), y.m.bq[k].ravel()
            qt, qb = [], []
            for c in cc:
                if M == 0:
                    q = Kv[c] / bq[c] * (H[k][c] - H[k + 1][c])
                    qt.append(q)
                    qb.append(q)
                else:
                    ce = 2 * Kv[c] / (bq[c] / M)
                    qt.append(ce * (H[k][c] - y.u[k][0, c]))
                    qb.append(ce * (y.u[k][-1, c] - H[k + 1][c]))
            out.append((float(np.mean(qt)), float(np.mean(qb))))
        return out

    def p_now():
        return {nm: (np.mean(y.u[k][:, cc], axis=1).tolist() if y.u[k] is not None else None)
                for nm, (k, cc) in prof.items()}

    t = 0.0
    tl, ob, fl, bals = [0.0], [o_now()], [f_now()], []
    profiles = {0.0: p_now()} if prof else {}
    fields = {}
    pt = sorted(float(x) for x in prof_times)
    ft = sorted(float(x) for x in field_times)
    p_prev = p_now() if prof else None
    for tau in taus:
        t_prev, H_prev = t, ([h.copy() for h in H] if ft else None)
        H, bal = y.advance(H, t, float(tau), maxit, tol)
        t += float(tau)
        tl.append(t)
        ob.append(o_now())
        fl.append(f_now())
        bals.append(bal)
        # values at prof_times / field_times: exact when a step ends there, otherwise linear in time
        if prof:
            p_cur = p_now()
            for x in pt:
                if x not in profiles and t_prev < x * (1 - 1e-12) and x <= t * (1 + 1e-12):
                    w = 1.0 if abs(t - x) < 1e-9 * max(1, x) else (x - t_prev) / (t - t_prev)
                    profiles[x] = {nm: (None if p_cur[nm] is None else
                                        ((1 - w) * np.asarray(p_prev[nm]) + w * np.asarray(p_cur[nm])).tolist())
                                   for nm in p_cur}
            p_prev = p_cur
        for x in ft:
            if x not in fields and t_prev < x * (1 - 1e-12) and x <= t * (1 + 1e-12):
                w = 1.0 if abs(t - x) < 1e-9 * max(1, x) else (x - t_prev) / (t - t_prev)
                fields[x] = [(1 - w) * hp + w * h for hp, h in zip(H_prev, H)]
    rel = [abs(y.balance_error(b)[1]) for b in bals]
    return dict(H=H, t=np.array(tl), obs=np.array(ob), obs_names=list(obs), flux=np.array(fl),
                flux_names=list(flux), bals=bals, balance_max=float(max(rel)) if rel else 0.0,
                picard_all=all(b.get("picard_converged", True) for b in bals),
                iter_max=int(max(b["iter"] for b in bals)) if bals else 0,
                profiles=profiles, fields=fields, u_end=[None if u is None else u.copy() for u in y.u])


def at_marks(t, x, marks):
    """Values at output times; exact if a step ends there, otherwise linear interpolation (legacy steps)."""
    t = np.asarray(t)
    x = np.asarray(x)
    return [float(np.interp(m, t, x)) for m in marks]


def reach_time(t, s, d):
    return RC.reach_time(t, s, d)


def pre_pumping_rates(model, y, H0):
    """Evaporation and recharge [m3/d] at the initial state (as rfv.run_case)."""
    g = model.mesh
    nc = g.nc
    E0, _ = model.evaporation_at(np.asarray(H0[0]).reshape(g.ny, g.nx))
    free0 = y.free_idx[y.free_idx < nc]
    W0 = model.recharge_at(1e-9).ravel()
    E_pre = float(np.sum((E0.ravel() * g.A.ravel())[free0]))
    W_pre = float(np.sum((W0 * g.A.ravel())[free0]))
    return E_pre, W_pre


def sources(bals, E_pre, B_pre, marks=(1.0, 30.0, 365.0)):
    """Per-step shares of pumping (r2 definitions) and cumulative shares 0-t for t in marks."""
    tt = np.array([b["t"] for b in bals])
    dt = np.diff(np.r_[0.0, tt])
    Q = np.array([b["Q"] for b in bals])
    parts = {"aquitards": -np.array([b["dV_aquitard"] for b in bals]),
             "aquifers": -np.array([b["dV_aquifer"] for b in bals]),
             "boundaries": np.array([b["boundary"] for b in bals]) - B_pre * dt,
             "evaporation_reduction": E_pre * dt - np.array([b["E"] for b in bals])}
    rate = {k: v / Q for k, v in parts.items()}
    cum = {}
    cQ = np.concatenate([[0.0], np.cumsum(Q)])
    t0 = np.concatenate([[0.0], tt])
    for m in marks:
        qm = float(np.interp(m, t0, cQ))
        cum[f"0_{int(m)}d"] = {k: float(np.interp(m, t0, np.concatenate([[0.0], np.cumsum(v)])) / qm)
                               for k, v in parts.items()}
        cum[f"0_{int(m)}d"]["Q_m3"] = qm
    at1 = {k: float(np.interp(1.0, tt, v)) for k, v in rate.items()}
    annual = {"Q_total_m3": float(Q.sum()), "E_total_m3": float(sum(b["E"] for b in bals)),
              "evaporation_reduction_m3": float(parts["evaporation_reduction"].sum()),
              "boundary_inflow_change_m3": float(parts["boundaries"].sum()),
              "aquitard_storage_m3": float(parts["aquitards"].sum()),
              "aquifer_storage_m3": float(parts["aquifers"].sum())}
    return {"t": tt, "rate_share": rate, "share_at_1d": at1, "cumulative": cum, "annual": annual}


# ================================================================== old and new values
OLD_NEW = OUT / "old_new.csv"
OLD_NEW_KEYS = ["key", "old_value", "old_file", "old_key", "new_value", "new_file", "new_key", "rel_diff", "reason"]


def old_value(file, path):
    """Value from an old JSON file; path is a list of keys/indices."""
    d = json.loads((ROOT / file).read_text(encoding="utf-8"))
    for p in path:
        d = d[p]
    return d


def old_new_rows(script, rows):
    """Replace the rows of one script in old_new.csv (rows: dicts with OLD_NEW_KEYS)."""
    old = []
    if OLD_NEW.exists():
        with open(OLD_NEW, newline="", encoding="utf-8") as f:
            old = [r for r in csv.DictReader(f) if r.get("script") != script]
    out = old + [{"script": script, **{k: jsonable(r.get(k)) for k in OLD_NEW_KEYS}} for r in rows]
    with open(OLD_NEW, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["script"] + OLD_NEW_KEYS)
        w.writeheader()
        for r in out:
            w.writerow(r)


def on_row(key, old, old_file, old_key, new, new_file, new_key, reason=""):
    rd = None
    try:
        if old not in (None, 0) and new is not None:
            rd = (float(new) - float(old)) / abs(float(old))
    except (TypeError, ValueError):
        rd = None
    return dict(key=key, old_value=old, old_file=old_file, old_key=old_key, new_value=new, new_file=new_file,
                new_key=new_key, rel_diff=rd, reason=reason)


class BalanceRecorder:
    """Records the relative balance residual and the Picard flag of every Solver.advance call made inside the
    block (the original method is called unchanged; used for functions of old scripts that drop the budgets)."""

    def __enter__(self):
        self.orig = m1.Solver.advance
        self.rel, self.ok, self.it = [], [], []
        orig, rec = self.orig, self

        def wrapped(s, *a, **k):
            H, bal = orig(s, *a, **k)
            rec.rel.append(abs(s.balance_error(bal)[1]))
            rec.ok.append(bool(bal.get("picard_converged", True)))
            rec.it.append(int(bal.get("iter", 0)))
            return H, bal
        m1.Solver.advance = wrapped
        return self

    def __exit__(self, *exc):
        m1.Solver.advance = self.orig
        return False

    @property
    def max_rel(self):
        return float(max(self.rel)) if self.rel else 0.0

    def summary(self):
        return {"n_steps": len(self.rel), "max_rel": self.max_rel, "picard_all": all(self.ok),
                "iter_max": max(self.it) if self.it else 0}


def parallel(fn, jobs, nw=None):
    """Run fn over jobs with a process pool (workers = free cores - 1)."""
    from concurrent.futures import ProcessPoolExecutor
    if nw is None:
        nw, _ = workers()
    if nw <= 1 or len(jobs) <= 1:
        return [fn(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=nw) as ex:
        return list(ex.map(fn, jobs))
