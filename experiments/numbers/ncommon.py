"""Shared definitions of the reference stage (configs/numbers.json).

* run metadata written to results/numbers/<name>[suffix].json: the numbers config and the example config of
  the example stage (copy and SHA-256), git, SHA-256 of the script and of the common modules at start and end, versions,
  start time, wall time, seeds, workers, and the second-run comparison (functions of experiments/example/common.py
  are called);
* cached runs in results/numbers/cache (not in git; the repro run never uses the cache);
* the extrapolated reference E = 2 s400 - s200, n_e at the output times, kappa, the alternative step count.
Every process runs with OMP_NUM_THREADS = 1.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import json  # noqa: E402
import pickle  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXD = ROOT / "experiments" / "example"
for _p in (str(EXD), str(HERE)):
    if _p in sys.path:
        sys.path.remove(_p)
sys.path.insert(0, str(EXD))
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import common as X  # noqa: E402  (the example stage)

NCFG_PATH = ROOT / "configs" / "numbers.json"
NCFG = json.loads(NCFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / NCFG["outputs"]["dir"]
CACHE_DIR = ROOT / NCFG["outputs"]["cache_dir"].split(" ")[0]
FIG = ROOT / NCFG["outputs"]["fig_dir"]
LOG = ROOT / NCFG["outputs"]["log_dir"]
SKIP = tuple(NCFG["reproducibility"]["skip_keys"])
TH = NCFG["thresholds"]
SEQ = NCFG["reference"]["sequences"]
COMMON_FILES = [HERE / "ncommon.py", NCFG_PATH] + list(X.COMMON_FILES)


def compare_obj(a, b):
    return X.AP.compare_obj(a, b, skip=SKIP)


class Run:
    """Metadata of one run; save() writes results/numbers/<name>[suffix].json (+ csv)."""

    def __init__(self, script, name, extra=(), repro=False, seeds=None):
        self.script, self.name, self.repro, self.seeds = Path(script).resolve(), name, repro, seeds
        self.files = [self.script] + COMMON_FILES + [Path(e).resolve() for e in extra]
        self.h0 = {X.rel(f): X.sha256(f) for f in self.files}
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.t0 = time.time()
        for d in (OUT, CACHE_DIR, FIG, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.log(f"start {'repro' if repro else 'main'} run")

    def log(self, msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(LOG / f"numbers_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, suffix=None, workers_used=None, balance=None, compare_with=None):
        h1 = {X.rel(f): X.sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": X.rel(self.script), "name": self.name, "work_stage": 19,
                "added_after_example_stage": NCFG["added_after_example_stage"],
                "config_file": X.rel(NCFG_PATH), "config_sha256": X.sha256(NCFG_PATH), "config": NCFG,
                "base_config_file": X.rel(X.CFG_PATH), "base_config_sha256": X.sha256(X.CFG_PATH),
                "git": X.RF.git_commit(), "hashes_start": self.h0, "hashes_end": h1, "hashes_equal": self.h0 == h1,
                "versions": X.RF.versions(), "started": self.started, "wall_time_s": round(time.time() - self.t0, 2),
                "seeds": self.seeds, "workers": workers_used, "rule_constants": X.RC, "balance": balance,
                "results": results}
        path = OUT / f"{self.name}{sfx}.json"
        main = OUT / f"{compare_with or self.name}.json"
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
            X.RF.write_csv(OUT / f"{self.name}{sfx}.csv", rows)
        if not data["hashes_equal"]:
            self.log("WARNING: hashes changed during the run -> run invalid")
        self.log(f"saved {X.rel(path)}; hashes equal: {data['hashes_equal']}; wall {data['wall_time_s']} s")
        return data


def workers(mem_per_process_mb=None):
    """Free logical cores minus one; limited so that workers x memory of one process <= 70 % of free memory."""
    nw, info = X.workers()
    if mem_per_process_mb:
        import psutil
        free = psutil.virtual_memory().available / 2 ** 20
        cap = max(1, int(0.7 * free // mem_per_process_mb))
        info = dict(info, free_memory_mb=round(free), memory_per_process_mb=mem_per_process_mb, memory_cap=cap)
        nw = min(nw, cap)
    return nw, info


def peak_mb():
    import psutil
    mi = psutil.Process().memory_info()
    return round(getattr(mi, "peak_wset", mi.rss) / 2 ** 20, 1)


# ------------------------------------------------------------------ cache
def cached(group, key, fn, arg, use_cache):
    """Run fn(arg); with use_cache the result is kept in results/numbers/cache/<group>/<key>.pkl."""
    if not use_cache:
        return fn(arg)
    d = CACHE_DIR / group
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{key}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    r = fn(arg)
    f.write_bytes(pickle.dumps(r))
    return r


# ------------------------------------------------------------------ steps
def seq_steps(name, t_min, t_end, marks):
    n0, f = SEQ[name]
    return X.steps(t_min, t_end, n0, f, marks)


def steps_growth_after_mark(t_min, t_end, n0, f, marks):
    """Counting only: the step rule of experiments/refresh/common.steps with the growth factor applied also to the
    first step after an output time (h = h f after a shortened step) - the variant of the other code."""
    marks = sorted(set([float(m) for m in marks if 0 < m <= t_end] + [float(t_end)]))
    taus = [t_min / n0] * n0
    t = float(t_min)
    h = t_min / n0 * f
    mi = 0
    while t < t_end * (1 - 1e-12):
        while marks[mi] <= t + 1e-9 * max(1.0, t):
            mi += 1
        R = marks[mi] - t
        if h >= R * (1 - 1e-12):
            tau = R
        elif h * (1 + f) > R:
            tau = R / 2
        else:
            tau = h
        taus.append(tau)
        t += tau
        if abs(t - marks[mi]) < 1e-9 * max(1.0, marks[mi]):
            t = marks[mi]
        h = h * f
    return np.array(taus)


def n_e_at(taus, marks):
    """n_e = t^2/sum tau^2 at the marks (marks are step ends)."""
    t = np.cumsum(taus)
    out = []
    for m in marks:
        k = int(np.argmin(np.abs(t - m)))
        assert abs(t[k] - m) < 1e-9 * max(1.0, m), f"{m} is not a step end"
        out.append(float(t[k] ** 2 / np.sum(np.asarray(taus[:k + 1]) ** 2)))
    return out


# ------------------------------------------------------------------ errors
def extrapolate(a200, a400):
    return 2.0 * np.asarray(a400) - np.asarray(a200)


def largest(e, marks, U, use=None, nx=None, xc=None, yc=None):
    """e: (nt, 3, nc). Largest |e| per aquifer over the used marks and all cells: signed % U, cm, time, cell."""
    use = list(range(len(marks))) if use is None else use
    out = []
    for k in range(3):
        ek = e[use, k, :]
        it, ic = np.unravel_index(int(np.argmax(np.abs(ek))), ek.shape)
        v = float(ek[it, ic])
        rec = {"signed_pct_U": 100 * v / U[k], "pct_U": 100 * abs(v) / U[k], "cm": 100 * v, "t_d": marks[use[it]],
               "cell": int(ic)}
        if nx is not None:
            rec["cell_j_i"] = [int(ic // nx), int(ic % nx)]
        if xc is not None:
            rec["x_m"], rec["y_m"] = float(xc[ic % nx]), float(yc[ic // nx])
        out.append(rec)
    return out


def kappa(f200, f400, n200, n400, U, use, cells=None):
    """kappa(t) = |s200 - s400|/[U (1/(2 n200) - 1/(2 n400))] at the marks in use; cells: list of (aquifer, cell)
    or None for all cells and aquifers. Returns the largest, its time, aquifer and cell, and the per-time values."""
    best = (-1.0, None, None, None)
    per_t = []
    for it in use:
        den = 1 / (2 * n200[it]) - 1 / (2 * n400[it])
        d = np.abs(f200[it] - f400[it])                   # (3, nc)
        if cells is None:
            q = d / (np.asarray(U)[:, None] * den)
            k, c = np.unravel_index(int(np.argmax(q)), q.shape)
            v = float(q[k, c])
        else:
            vals = [(float(d[k, c] / (U[k] * den)), k, c) for (k, c) in cells]
            v, k, c = max(vals)
        per_t.append(v)
        if v > best[0]:
            best = (v, it, int(k), int(c))
    return {"largest": best[0], "t_index": best[1], "aquifer": best[2] + 1, "cell": best[3], "per_time": per_t}
