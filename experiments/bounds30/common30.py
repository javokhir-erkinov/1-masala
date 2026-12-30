"""Shared definitions of work stage 30 (configs/bounds30.json).

* run metadata written to results/bounds30/<name>[suffix].json: the config (copy and SHA-256), git, SHA-256 of the
  script and of the common modules at start and end, versions, start time, wall time, seeds, workers, and the
  comparison of the second run (functions of experiments/example/common.py and experiments/final/fcommon.py are called);
* cached runs in results/bounds30/cache (not in git; a repro run never uses the cache);
* the right-hand side of (25): Lambda_{k,n} by bisection, the bound for every k and the best k;
* the unconfined runner of the example stage (c2_example.job) with two additions made in memory only: the drawdown in the
  well cells of aquifer 2 is stored after every step (refresh_common.march gets the extra observation cells) and the
  columns 'graded0.01_x2', 'ref_x2', 'ref_x4' (every sublayer of the column divided into two or four equal parts).
Every process runs with OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = 1.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import json  # noqa: E402
import math  # noqa: E402
import pickle  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIND = ROOT / "experiments" / "final"
if str(FIND) not in sys.path:
    sys.path.insert(0, str(FIND))

import numpy as np  # noqa: E402
import fcommon as F  # noqa: E402  (the extrapolation stage; puts experiments/example and experiments/numbers on the path)
import b_blind_fields as B  # noqa: E402  (the extrapolation stage; adds the step spec 's800' to c2_example.step_seq)
import c2_example as C2  # noqa: E402

if str(HERE) in sys.path:
    sys.path.remove(str(HERE))
sys.path.insert(0, str(HERE))

X, N = F.X, F.N
CFG_PATH = ROOT / "configs" / "bounds30.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CFG["outputs"]["dir"]
CACHE_DIR = ROOT / CFG["outputs"]["cache_dir"].split(" ")[0]
FIG = ROOT / CFG["outputs"]["fig_dir"]
LOG = ROOT / CFG["outputs"]["log_dir"]
SKIP = tuple(CFG["reproducibility"]["skip_keys"])
TH = CFG["thresholds"]
COMMON_FILES = [HERE / "common30.py", CFG_PATH] + list(F.COMMON_FILES) + [Path(B.__file__), Path(C2.__file__)]


def compare_obj(a, b):
    return X.AP.compare_obj(a, b, skip=SKIP)


class Run:
    """Metadata of one run; save() writes results/bounds30/<name>[suffix].json (+ csv)."""

    def __init__(self, script, name, extra=(), repro=False, seeds=None):
        self.script, self.name, self.repro, self.seeds = Path(script).resolve(), name, repro, seeds
        self.files = [self.script] + COMMON_FILES + [Path(e).resolve() for e in extra]
        self.h0 = {X.rel(f): X.sha256(f) for f in self.files}
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.t0 = time.time()
        for d in (OUT, CACHE_DIR, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.log(f"start {'repro' if repro else 'main'} run")

    def log(self, msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(LOG / f"bounds30_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, suffix=None, workers_used=None, csv_name=None, extra_csv=None):
        h1 = {X.rel(f): X.sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": X.rel(self.script), "name": self.name, "work_stage": 30,
                "config_file": X.rel(CFG_PATH), "config_sha256": X.sha256(CFG_PATH), "config": CFG,
                "git": X.RF.git_commit(), "hashes_start": self.h0, "hashes_end": h1, "hashes_equal": self.h0 == h1,
                "versions": X.RF.versions(), "started": self.started, "wall_time_s": round(time.time() - self.t0, 2),
                "seeds": self.seeds, "workers": workers_used, "results": results}
        path = OUT / f"{self.name}{sfx}.json"
        main = OUT / f"{self.name}.json"
        if self.repro and main.exists():
            a = json.loads(main.read_text(encoding="utf-8"))["results"]
            b = json.loads(json.dumps(X.jsonable(results)))
            cmp = compare_obj(X.restrict(a, b), b)
            cmp["keys_compared"] = sorted(b) if isinstance(b, dict) else None
            cmp["passed"] = bool(cmp["max_rel_difference"] < 1e-12)
            data["comparison_with_main_run"] = cmp
            self.log(f"repro comparison: {cmp['max_rel_difference']} over {cmp.get('n_numbers')} numbers, where "
                     f"{cmp.get('where')}")
        path.write_text(json.dumps(X.jsonable(data), indent=1, ensure_ascii=True), encoding="utf-8")
        if rows:
            X.RF.write_csv(OUT / (csv_name or f"{self.name}{sfx}.csv"), rows)
        for nm, rr in (extra_csv or {}).items():
            if rr:
                X.RF.write_csv(OUT / nm, rr)
        if not data["hashes_equal"]:
            self.log("WARNING: hashes changed during the run -> run invalid")
        self.log(f"saved {X.rel(path)}; hashes equal: {data['hashes_equal']}; wall {data['wall_time_s']} s")
        return data


def cached(group, key, fn, arg, use_cache):
    """fn(arg); with use_cache the result is kept in results/bounds30/cache/<group>/<key>.pkl."""
    if not use_cache:
        return fn(arg)
    d = CACHE_DIR / group
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{key}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    r = fn(arg)
    tmp = f.with_suffix(".tmp")
    tmp.write_bytes(pickle.dumps(r))
    tmp.replace(f)
    return r


def workers(mem_per_process_mb):
    return F.workers_all(mem_per_process_mb=mem_per_process_mb)


def parallel(fn, jobs, nw, on_done=None):
    return F.parallel_unordered(fn, jobs, nw, on_done=on_done)


def pct(v, U):
    return 100.0 * float(v) / float(U)


# ------------------------------------------------------------------ bound (25)
def lambda_factor(taus, k, n, rel=1e-14):
    """Lambda_{k,n} = sup_{lambda>0} lambda prod_{l=k+1..n} 1/(1 + lambda tau_l), 1 <= k < n (steps 1-based).
    q = n - k >= 2: maximum at the only root of sum_{l>k} lambda tau_l/(1 + lambda tau_l) = 1 (bisection to relative
    rel); q = 1: 1/tau_n. Returns (Lambda, lambda*)."""
    tl = np.asarray(taus, float)[k:n]
    q = n - k
    if q < 1:
        raise ValueError("k must be < n")
    if q == 1:
        return 1.0 / float(tl[0]), math.inf
    lo = 1.0 / float(tl.sum())                     # g(lo) <= 0 since lambda tau/(1 + lambda tau) <= lambda tau
    hi = 1.0 / ((q - 1) * float(tl.min()))          # g(hi) >= 0
    while hi - lo > rel * hi:
        mid = 0.5 * (lo + hi)
        g = float(np.sum(mid * tl / (1.0 + mid * tl))) - 1.0
        if g > 0:
            hi = mid
        else:
            lo = mid
    lam = 0.5 * (lo + hi)
    return float(lam * math.exp(-float(np.sum(np.log1p(lam * tl))))), lam


def lambda_table(taus, n, rel=1e-14):
    """Lambda_{k,n} for k = 1..n-1 (index k-1); vectorised bisection."""
    tau = np.asarray(taus, float)[:n]
    out = np.empty(n - 1)
    out[-1] = 1.0 / tau[n - 1]                     # q = 1
    if n >= 3:
        ks = np.arange(1, n - 1)                    # q >= 2
        mask = np.arange(n)[None, :] >= ks[:, None]  # l > k  (0-based l >= k)
        T = np.where(mask, tau[None, :], 0.0)
        S = T.sum(1)
        tmin = np.where(mask, tau[None, :], np.inf).min(1)
        q = n - ks
        lo = 1.0 / S
        hi = 1.0 / ((q - 1) * tmin)
        for _ in range(200):
            if np.all(hi - lo <= rel * hi):
                break
            mid = 0.5 * (lo + hi)
            g = (mid[:, None] * T / (1.0 + mid[:, None] * T)).sum(1) - 1.0
            hi = np.where(g > 0, mid, hi)
            lo = np.where(g > 0, lo, mid)
        lam = 0.5 * (lo + hi)
        out[:-1] = lam * np.exp(-np.log1p(lam[:, None] * T).sum(1))
    return out


def n_e_at(taus, n):
    tau = np.asarray(taus, float)[:n]
    t = float(tau.sum())
    return t * t / float(np.sum(tau * tau))


def rhs25(s_steps, taus, n, Lam=None, use_n=False):
    """Right-hand side of (25) for every k = 1..n-1. s_steps[0] = s^0 = 0, s_steps[k] = s^k.
    use_n: n in place of n_e (deliberately broken bound (a)). Returns dict with the array, best k, t_k/t_n and the
    value at the k with t_k closest to t_n/2."""
    tau = np.asarray(taus, float)
    s = np.asarray(s_steps, float)
    tn = float(tau[:n].sum())
    ne = float(n) if use_n else n_e_at(tau, n)
    L = lambda_table(tau, n) if Lam is None else Lam
    k = np.arange(1, n)
    rate = (s[k] - s[k - 1]) / tau[k - 1]
    R = tn * tn / (2.0 * ne) * L * rate
    tk = np.cumsum(tau)[k - 1]
    ib = int(np.argmin(R))
    ih = int(np.argmin(np.abs(tk - tn / 2)))
    return {"R": R, "best": float(R[ib]), "best_k": int(k[ib]), "best_tk_over_tn": float(tk[ib] / tn),
            "half": float(R[ih]), "half_k": int(k[ih]), "half_tk_over_tn": float(tk[ih] / tn), "n_e": ne, "t_n": tn,
            "rate_min": float(rate.min())}


def step_index(taus, t):
    """Number of steps n whose end is the time t (must be a step end)."""
    te = np.cumsum(np.asarray(taus, float))
    n = int(np.argmin(np.abs(te - t))) + 1
    assert abs(te[n - 1] - t) < 1e-9 * max(1.0, t), f"{t} is not a step end"
    return n


# ------------------------------------------------------------------ unconfined runner of the example stage, additions in memory
_orig_march = X.RF.march
_orig_column = C2.column


def _march(y, H0, taus, obs=None, **kw):
    """refresh_common.march with the cells of aquifer 2 under the wells added to the observation list of the
    c2_example runner (names w<n>_l2); every other call unchanged."""
    if obs and any(nm.startswith("w") and nm.endswith("_l1") for nm in obs):
        obs = dict(obs)
        for nm, cells in list(obs.items()):
            if nm.startswith("w") and nm.endswith("_l1"):
                obs[nm[:-1] + "2"] = [(1, c) for (_, c) in cells]
    return _orig_march(y, H0, taus, obs=obs, **kw)


def _column(ex, spec):
    """c2_example.column with '<spec>_x2' / '<spec>_x4': every sublayer of <spec> divided into 2 / 4 equal parts."""
    if spec.endswith("_x2") or spec.endswith("_x4"):
        m = int(spec[-1])
        return [None if f is None else np.repeat(np.asarray(f, float) / m, m) for f in _orig_column(ex, spec[:-3])]
    return _orig_column(ex, spec)


X.RF.march = _march
C2.column = _column

RUNS_C2 = {"g51": ("graded0.01", "0.01"), "g101": ("graded0.01", "0.005"), "g2M51": ("graded0.01_x2", "0.01"),
           "r51": ("ref", "0.01"), "r101": ("ref", "0.005"), "r2R101": ("ref_x2", "0.005"), "r4R101": ("ref_x4", "0.005"),
           "s200": ("ref", "ref2"), "s400": ("ref", "ref"), "s800": ("ref", "s800")}
KEEP = ("t", "fields", "s_obs", "aq_cum", "q_cum", "n_steps", "cells", "balance_max", "picard_all", "iter_max",
        "dry_cells", "thickness_wells_m", "stopped_km2", "wall_s")


def c2_job(spec):
    """Group 2 of the extrapolation stage (four wells of 2500 m3/d in aquifer 2, every setting of C2): c2_example.job."""
    col, st = RUNS_C2[spec["run"]]
    r = C2.job(dict(seed=spec["seed"], variant=spec["run"], column=col, steps=st))
    return {k: r[k] for k in KEEP if k in r}


def c2_key(spec):
    return f"g2_s{spec['seed']}_{spec['run']}"


def c2_run(arg):
    """(spec, use_cache) -> run with timing and peak memory; cache results/bounds30/cache/c2."""
    spec, use_cache = arg
    t0 = time.time()
    r = dict(cached("c2", c2_key(spec), c2_job, spec, use_cache))
    r["spec"] = spec
    r["peak_mb"] = F.peak_mb()
    r["elapsed_here_s"] = round(time.time() - t0, 1)
    return r


def c2_cost(spec):
    col, st = RUNS_C2[spec["run"]]
    n = len(C2.step_seq(st))
    m = {"graded0.01": 1.0, "graded0.01_x2": 1.6, "ref": 2.0, "ref_x2": 3.4, "ref_x4": 6.0}[col]
    return n * m


def old_c2_cache(seed, run):
    """Array of the extrapolation stage (results/final/cache/b, group 2) if present, else None."""
    f = F.CACHE_DIR / "b" / f"g2_s{seed}_{run}.pkl"
    return pickle.loads(f.read_bytes()) if f.exists() else None
