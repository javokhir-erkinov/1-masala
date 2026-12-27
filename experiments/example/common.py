"""Shared definitions of the example stage (configs/example.json), section 1.

* run metadata (config copy and hash, git, SHA-256 of the script, common modules and multiaquifer/*.py at start and end,
  versions, start time, wall time, seeds, workers) and the second-run comparison;
* the synthetic example (section 1.1): grid, the seven random fields, parameters, wells and points;
* units U^m and U^w (1.2); aquitard columns none / uniform / local / graded (1.3);
* time steps (1.4): steps() of experiments/refresh/common.py (called, without tau_max), mf_steps, n_e;
* model builders for multiaquifer (linear variant and unconfined example).
Existing functions of multiaquifer, experiments/refresh/common.py, experiments/bounds/core.py and
experiments/criteria/criteria_common.py are called, not rewritten. Every process runs with OMP_NUM_THREADS = 1.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for _p in (ROOT, ROOT / "experiments" / "bounds", ROOT / "experiments" / "aplus", ROOT / "experiments" / "revision",
           ROOT / "experiments" / "criteria"):
    if str(_p) not in sys.path:
        sys.path.append(str(_p))
if str(HERE) in sys.path:
    sys.path.remove(str(HERE))
sys.path.insert(0, str(HERE))

import importlib.util  # noqa: E402

import numpy as np  # noqa: E402

import multiaquifer as m1  # noqa: E402
import core as C15  # noqa: E402  (the bounds stage, experiments/bounds/core.py)
import criteria_common as K17  # noqa: E402  (the criteria stage, rule constants from configs/bounds.json)


def load_module(name, path):
    """Import a module from its file under another name (experiments/refresh/common.py has the same file name as
    this module)."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


RF = load_module("refresh_common", ROOT / "experiments" / "refresh" / "common.py")   # the recomputation stage

AP = C15.AP
CFG_PATH = ROOT / "configs" / "example.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CFG["outputs"]["dir"]
FIG = ROOT / CFG["outputs"]["fig_dir"]
CSVF = ROOT / CFG["outputs"]["csv_dir_figures"]
LOG = ROOT / CFG["outputs"]["log_dir"]
EX = CFG["example"]
RC = K17.rule_constants()            # C = 0.0613, 2.48, 2.62 from configs/bounds.json
C_RULE = RC["C_computed"]
SKIP = tuple(CFG["reproducibility"]["skip_keys"])
PACKAGE_FILES = sorted((ROOT / "multiaquifer").glob("*.py"))
COMMON_FILES = [HERE / "common.py", HERE / "graded_solver.py", HERE / "exact.py", CFG_PATH,
                ROOT / "experiments" / "refresh" / "common.py", ROOT / "experiments" / "bounds" / "core.py",
                ROOT / "experiments" / "aplus" / "columns.py", ROOT / "experiments" / "criteria" / "criteria_common.py",
                ROOT / "configs" / "bounds.json", ROOT / "configs" / "refresh.json"] + PACKAGE_FILES


# ================================================================== metadata
def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rel(p):
    return str(Path(p).resolve().relative_to(ROOT)).replace("\\", "/")


def workers():
    """Free logical cores minus one (configs/example.json workers), at least 1."""
    n, info = AP.free_workers(lo=2, hi=os.cpu_count() or 2)
    return max(1, n - 1), info


def jsonable(o):
    return RF.jsonable(o)


def compare_obj(a, b):
    return AP.compare_obj(a, b, skip=SKIP)


def restrict(a, b):
    return RF.restrict(a, b)


class Run:
    """Metadata of one run; save() writes results/example/<name>[suffix].json (+ csv)."""

    def __init__(self, script, name, extra=(), repro=False, seeds=None):
        self.script, self.name, self.repro, self.seeds = Path(script).resolve(), name, repro, seeds
        self.files = [self.script] + COMMON_FILES + [Path(e).resolve() for e in extra]
        self.h0 = {rel(f): sha256(f) for f in self.files}
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.t0 = time.time()
        for d in (OUT, FIG, CSVF, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.log(f"start {'repro' if repro else 'main'} run")

    def log(self, msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(LOG / f"example_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, suffix=None, workers_used=None, balance=None, compare_with=None):
        h1 = {rel(f): sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": rel(self.script), "name": self.name, "config_file": rel(CFG_PATH),
                "config_sha256": sha256(CFG_PATH), "config": CFG, "git": RF.git_commit(),
                "hashes_start": self.h0, "hashes_end": h1, "hashes_equal": self.h0 == h1,
                "versions": RF.versions(), "started": self.started, "wall_time_s": round(time.time() - self.t0, 2),
                "seeds": self.seeds, "workers": workers_used, "rule_constants": RC, "balance": balance,
                "results": results}
        path = OUT / f"{self.name}{sfx}.json"
        main = OUT / f"{compare_with or self.name}.json"
        if self.repro and main.exists():
            a = json.loads(main.read_text(encoding="utf-8"))["results"]
            b = json.loads(json.dumps(jsonable(results)))
            cmp = compare_obj(restrict(a, b), b)
            cmp["keys_compared"] = sorted(b) if isinstance(b, dict) else None
            cmp["passed"] = bool(cmp["max_rel_difference"] < 1e-12)
            data["comparison_with_main_run"] = cmp
            self.log(f"repro comparison: {cmp['max_rel_difference']} over {cmp.get('n_numbers')} numbers, where "
                     f"{cmp.get('where')}")
        path.write_text(json.dumps(jsonable(data), indent=1, ensure_ascii=True), encoding="utf-8")
        if rows:
            RF.write_csv(OUT / f"{self.name}{sfx}.csv", rows)
        if not data["hashes_equal"]:
            self.log("WARNING: hashes changed during the run -> run invalid")
        self.log(f"saved {rel(path)}; hashes equal: {data['hashes_equal']}; wall {data['wall_time_s']} s")
        return data


def parallel(fn, jobs, nw):
    from concurrent.futures import ProcessPoolExecutor
    if nw <= 1 or len(jobs) <= 1:
        return [fn(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=nw) as ex:
        return list(ex.map(fn, jobs))


def repro_subset(jobs, key=None):
    """Seeded subset (seed 18099, at least 25 % and at least 2 jobs) for scripts longer than 30 min."""
    n = len(jobs)
    k = min(n, max(2, int(math.ceil(0.25 * n))))
    idx = sorted(np.random.default_rng(18099).choice(n, size=k, replace=False).tolist())
    return [jobs[i] for i in idx]


# ================================================================== grid and fields (1.1)
def axis(n_in, d, q, L):
    """Inner cells d, outside cells growing by q (first q d) until the outer cells of a side exceed L."""
    out, s, h = [], 0.0, d
    while s <= L:
        h *= q
        out.append(h)
        s += h
    return np.array(out[::-1] + [d] * n_in + out), len(out)


def random_field(seed, i, ell, X, Y):
    """Field f_i of section 1.1 at the points (X, Y)."""
    r = np.random.default_rng(100 * seed + i)
    u = r.random(400)
    a = r.uniform(0, 2 * np.pi, 400)
    ph = r.uniform(0, 2 * np.pi, 400)
    k = np.minimum(np.sqrt(1.0 / (1.0 - u) ** 2 - 1.0) / ell, 2 * np.pi / 300)
    kx, ky = k * np.cos(a), k * np.sin(a)
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    f = np.zeros(X.shape)
    for c in range(0, 400, 50):        # chunks: memory
        f += np.cos(np.multiply.outer(X, kx[c:c + 50]) + np.multiply.outer(Y, ky[c:c + 50]) + ph[c:c + 50]).sum(-1)
    return np.clip(np.sqrt(2.0 / 400) * f, -2.5, 2.5)


class Example:
    """The synthetic example of section 1.1 for one seed; d: inner cell (250 m; C5: 83.3 m)."""

    def __init__(self, seed, d=None):
        G = EX["grid"]
        d = G["d_m"] if d is None else d
        self.seed, self.d = seed, d
        nx_in, ny_in = int(round(G["inner_x_m"] / d)), int(round(G["inner_y_m"] / d))
        dx, px = axis(nx_in, d, G["outer_growth"], 30000.0)
        dy, py = axis(ny_in, d, G["outer_growth"], 30000.0)
        self.px, self.py = px, py
        self.g = m1.Grid(dx, dy, x0=-float(dx[:px].sum()), y0=-float(dy[:py].sum()))
        g = self.g
        self.nx, self.ny, self.nc = g.nx, g.ny, g.nc
        X, Y = np.meshgrid(g.xc, g.yc)
        self.X, self.Y = X, Y
        self.inner = (X > 0) & (X < G["inner_x_m"]) & (Y > 0) & (Y < G["inner_y_m"])
        F = [random_field(seed, i + 1, EX["fields"]["ell_m"][i], X, Y) for i in range(7)]
        self.f = F
        self.K1 = 6.0 * np.exp(0.8 * F[0])
        self.T2 = 250.0 * np.exp(0.7 * F[1])
        self.T3 = 450.0 * np.exp(0.6 * F[2])
        self.bq = [np.clip(12.0 + 4.0 * F[3], 4.0, 25.0), np.clip(18.0 + 5.0 * F[4], 6.0, 32.0)]
        self.Kv = [1.5e-4 * np.exp(1.2 * F[5]), 6e-5 * np.exp(1.2 * F[6])]
        P = EX["parameters"]
        self.Ss = [np.full((g.ny, g.nx), P["Ss_prime_1_m"][0]), np.full((g.ny, g.nx), P["Ss_prime_1_m"][1])]
        self.S = [P["Sy"], P["S2"], P["S3"]]
        self.tc = [self.bq[k] ** 2 * self.Ss[k] / self.Kv[k] for k in range(2)]
        self.wells_ji = [g.nearest_cell(x, y) for x, y in EX["wells"]["xy_m"]]
        self.points_ji = [g.nearest_cell(x, y) for x, y in EX["points_xy_m"]]
        for (j, i), (x, y) in zip(self.points_ji, EX["points_xy_m"]):
            assert abs(g.xc[i] - x) < 1e-6 and abs(g.yc[j] - y) < 1e-6, "point not at a cell centre"

    def flat(self, j, i):
        return j * self.nx + i

    def kprime_ratio(self):
        return [float(self.Kv[k].max() / self.Kv[k].min()) for k in range(2)]

    def tc_stats(self):
        out = {}
        for k in range(2):
            t = self.tc[k]
            out[f"tc{k + 1}"] = {"inner_min_d": float(t[self.inner].min()), "inner_max_d": float(t[self.inner].max()),
                                 "inner_median_d": float(np.median(t[self.inner])), "grid_max_d": float(t.max())}
        return out

    def well_cell_values(self, w=0):
        j, i = self.wells_ji[w]
        return [float(v[j, i]) for v in (self.K1, self.T2, self.T3, self.bq[0], self.bq[1], self.Kv[0], self.Kv[1])]

    # -------------------------------------------------------------- multiaquifer models
    def model(self, M, linear, wells=(), W=None, Sy=None):
        """multiaquifer.Model: linear variant (T1 = 20 K1, aquifer 1 confined) or the unconfined example.
        wells: [(layer 0-based, j, i, Q)]; M: aquitard cell counts (GradedSolver sets them)."""
        a1 = EX["aquifer1"]
        S = list(self.S)
        if Sy is not None:
            S[0] = Sy
        Ss_on = any(M)
        kw = dict(N=3, K=[self.K1, self.T2, self.T3], b=[20.0, 1.0, 1.0], S=S, unconfined=not linear,
                  z_bottom=a1["bottom_z_m"], z_surface=a1["ground_z_m"], E0=a1["E0_m_d"], Delta=a1["Delta_m"], nE=a1["nE"],
                  W=a1["W_m_d"] if W is None else W, Kv=self.Kv, bq=self.bq,
                  Ss=self.Ss if Ss_on else [0.0, 0.0], M=list(M),
                  well_list=[m1.Well(k, j, i, Q) for (k, j, i, Q) in wells])
        if not linear:
            kw["b"] = [1.0, 1.0, 1.0]      # unconfined: T1 = K1 (h - 0); b of layer 0 unused
        return m1.Model(self.g, **kw)

    def H0(self):
        return [np.full(self.nc, EX["initial_head_all_m"]) for _ in range(3)]


# ================================================================== units (1.2)
def U_m(Q=None, T_pumped=None):
    Q = EX["wells"]["Q_m3_d"] if Q is None else Q
    Tm = CFG["units"]["T_m_m2_d"]
    Tj = Tm[1] if T_pumped is None else T_pumped
    return [Q / (4 * np.pi * math.sqrt(Tm[i] * Tj)) for i in range(3)]


def U_w(T2w, Q=None):
    Q = EX["wells"]["Q_m3_d"] if Q is None else Q
    Tm = CFG["units"]["T_m_m2_d"]
    return [Q / (4 * np.pi * math.sqrt(Tm[0] * T2w)), Q / (4 * np.pi * T2w), Q / (4 * np.pi * math.sqrt(Tm[2] * T2w))]


# ================================================================== columns (1.3)
def graded_fracs(bq, Kv, Ss, tol, t_min, fine=1.0):
    """Fractions of the graded rule (the bounds stage, b5 part 3) with the smallest delta1/b' over the plan;
    fine = 2.5: delta1/2.5 and growth exp(2.62 sqrt(tol)/2.5)."""
    d1c, rc = RC["delta1_coefficient"], RC["rho_coefficient"]
    d1 = d1c * math.sqrt(tol) * np.sqrt(np.asarray(Kv) * t_min / np.asarray(Ss)) / fine
    rmin = float(np.min(d1 / np.asarray(bq)))
    rho = math.exp(rc * math.sqrt(tol) / fine)
    m = 1
    while rmin * (rho ** m - 1) / (rho - 1) < 0.5:
        m += 1
    half = rmin * rho ** np.arange(m)
    half = half / half.sum() * 0.5
    return np.concatenate([half, half[::-1]])


def local_M(bq, Kv, Ss, tol, t_min, C=None):
    C = C_RULE if C is None else C
    return np.ceil(np.asarray(bq) * np.sqrt(C * np.asarray(Ss) / (np.asarray(Kv) * tol * t_min))).astype(int)


def rule_M_tcmax(tc, tol, t_min, C=None):
    C = C_RULE if C is None else C
    return int(math.ceil(math.sqrt(C * float(np.max(tc)) / (tol * t_min))))


# ================================================================== time steps (1.4)
def steps(t_min, t_end, n0, f, marks):
    return RF.steps(t_min, t_end, n0, f, marks, tau_max=None)


def mf_steps(t_end, n, f, marks):
    """First step t_end (f - 1)/(f^n - 1), growth f; output times split a step as extra nodes."""
    tau0 = t_end * (f - 1) / (f ** n - 1)
    nodes = list(np.cumsum(tau0 * f ** np.arange(n)))
    nodes[-1] = t_end
    allt = sorted(set([round(x, 12) for x in nodes] + [float(m) for m in marks if 0 < m <= t_end]))
    return np.diff(np.concatenate([[0.0], allt]))


def daily(t_end):
    return np.ones(int(round(t_end)))


def pair_steps(tol, t_min, t_end, marks):
    n0, f = CFG["steps"]["pairs_n0_f"][f"{tol:g}"]
    return steps(t_min, t_end, n0, f, marks)


def n_e_check(taus, marks, tol=None):
    tab = RF.n_e_table(np.asarray(taus, float), marks)
    if tol is not None:
        need = 1 / (2 * tol) + 1 / 6
        for r in tab:
            r["n_e_required"] = need
            r["passed"] = None if r["n_e"] is None else bool(r["n_e"] >= need * (1 - 1e-12))
    return tab


def at_steps(t_steps, values, marks):
    """Values (stacked along axis 0 at the step times) at the marks; marks must be step times."""
    t_steps = np.asarray(t_steps)
    idx = []
    for m in marks:
        k = int(np.argmin(np.abs(t_steps - m)))
        assert abs(t_steps[k] - m) < 1e-9 * max(1.0, m), f"{m} is not a step time"
        idx.append(k)
    return idx


def reach_day(t, s, level):
    """Day on which s reaches level, linear in ln t between steps (None if never)."""
    t, s = np.asarray(t, float), np.asarray(s, float)
    above = np.nonzero(s >= level)[0]
    if not above.size:
        return None
    k = int(above[0])
    if k == 0:
        return float(t[0])
    t0, t1, s0, s1 = t[k - 1], t[k], s[k - 1], s[k]
    if t0 <= 0:
        return float(t0 + (level - s0) / (s1 - s0) * (t1 - t0))
    w = (level - s0) / (s1 - s0)
    return float(math.exp(math.log(t0) + w * (math.log(t1) - math.log(t0))))
