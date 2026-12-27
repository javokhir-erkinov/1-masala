"""Shared definitions of the extrapolation stage (configs/final.json).

* run metadata written to results/final/<name>[suffix].json: the final config and the configs of the example and reference stages
  (copy and SHA-256), git, SHA-256 of the script and of the common modules at start and end, versions, start time,
  wall time, seeds, workers, and the second-run comparison (functions of experiments/example/common.py are called);
* workers_all(): all free logical cores (not minus one), limited by 70 % of the free memory;
* cached runs in results/final/cache (not in git; the repro run never uses the cache);
* n_e at output times and inside a step, the two-run estimate e and the extrapolation s* = s'' - e.
Every process runs with OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = 1.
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
NUMD = ROOT / "experiments" / "numbers"
EXD = ROOT / "experiments" / "example"
for _p in (str(EXD), str(NUMD), str(HERE)):
    if _p in sys.path:
        sys.path.remove(_p)
sys.path.insert(0, str(EXD))
sys.path.insert(0, str(NUMD))
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import ncommon as N  # noqa: E402  (the reference stage)

X = N.X                                   # experiments/example/common.py (the example stage)
FCFG_PATH = ROOT / "configs" / "final.json"
FCFG = json.loads(FCFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / FCFG["outputs"]["dir"]
CACHE_DIR = ROOT / FCFG["outputs"]["cache_dir"].split(" ")[0]
FIG = ROOT / FCFG["outputs"]["fig_dir"]
LOG = ROOT / FCFG["outputs"]["log_dir"]
SKIP = tuple(FCFG["reproducibility"]["skip_keys"])
TH = FCFG["thresholds"]
COMMON_FILES = [HERE / "fcommon.py", FCFG_PATH] + list(N.COMMON_FILES)


def compare_obj(a, b):
    return X.AP.compare_obj(a, b, skip=SKIP)


class Run:
    """Metadata of one run; save() writes results/final/<name>[suffix].json (+ csv)."""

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
        with open(LOG / f"final_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, suffix=None, workers_used=None, balance=None, compare_with=None, csv_name=None):
        h1 = {X.rel(f): X.sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": X.rel(self.script), "name": self.name, "work_stage": 20,
                "added_after_reference_stage": FCFG["added_after_reference_stage"],
                "config_file": X.rel(FCFG_PATH), "config_sha256": X.sha256(FCFG_PATH), "config": FCFG,
                "base_config_files": {X.rel(X.CFG_PATH): X.sha256(X.CFG_PATH), X.rel(N.NCFG_PATH): X.sha256(N.NCFG_PATH)},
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
            X.RF.write_csv(OUT / (csv_name or f"{self.name}{sfx}.csv"), rows)
        if not data["hashes_equal"]:
            self.log("WARNING: hashes changed during the run -> run invalid")
        self.log(f"saved {X.rel(path)}; hashes equal: {data['hashes_equal']}; wall {data['wall_time_s']} s")
        return data


def workers_all(mem_per_process_mb=None):
    """All free logical cores (logical - busy over 2 s; NOT minus one); limited so that workers x memory of one
    process <= 70 % of the free memory."""
    import psutil
    n = psutil.cpu_count() or os.cpu_count()
    busy = int(round(n * psutil.cpu_percent(interval=2) / 100))
    nw = max(1, n - busy)
    info = dict(logical=n, busy=busy, rule="logical - busy (not minus one)")
    if mem_per_process_mb:
        free = psutil.virtual_memory().available / 2 ** 20
        cap = max(1, int(0.7 * free // mem_per_process_mb))
        info.update(free_memory_mb=round(free), memory_per_process_mb=mem_per_process_mb, memory_cap=cap)
        nw = min(nw, cap)
    return nw, info


def peak_mb():
    return N.peak_mb()


def parallel_unordered(fn, jobs, nw, on_done=None):
    """ProcessPoolExecutor; jobs are submitted in the given order (longest first), the next job goes to the first
    free worker; results returned in the order of the jobs."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    if nw <= 1 or len(jobs) <= 1:
        out = []
        for j in jobs:
            out.append(fn(j))
            if on_done:
                on_done(out[-1])
        return out
    res = [None] * len(jobs)
    with ProcessPoolExecutor(max_workers=nw) as ex:
        fut = {ex.submit(fn, j): k for k, j in enumerate(jobs)}
        for f in as_completed(fut):
            res[fut[f]] = f.result()
            if on_done:
                on_done(res[fut[f]])
    return res


# ------------------------------------------------------------------ cache
def cached(group, key, fn, arg, use_cache):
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


# ------------------------------------------------------------------ n_e and extrapolation
def n_e_marks(taus, marks):
    return N.n_e_at(taus, marks)


def n_e_time(taus, t):
    """n_e at a time t inside the steps: steps ending before t plus the partial step (t - t_k)."""
    taus = np.asarray(taus, float)
    te = np.cumsum(taus)
    k = int(np.searchsorted(te, t - 1e-12 * max(1.0, t)))      # steps 0..k-1 end before t
    s2 = float(np.sum(taus[:k] ** 2))
    tk = float(te[k - 1]) if k > 0 else 0.0
    s2 += (t - tk) ** 2
    return float(t * t / s2)


def ratio_fine_coarse(taus_c, taus_f, marks):
    """r = n_e''/n_e' at the marks (fine over coarse)."""
    return np.array(n_e_marks(taus_f, marks)) / np.array(n_e_marks(taus_c, marks))


def estimate(s_c, s_f, r):
    """e = (s' - s'')/(r - 1) along axis 0 (time); s_c, s_f: (nt, ...)."""
    r = np.asarray(r, float).reshape((-1,) + (1,) * (np.ndim(s_c) - 1))
    return (np.asarray(s_c) - np.asarray(s_f)) / (r - 1.0)


def extrapolate(s_c, s_f, r):
    """s* = s'' - e."""
    return np.asarray(s_f) - estimate(s_c, s_f, r)


def largest(e, marks, U, use=None, label=None):
    """Largest |e| per aquifer: signed % U, cm, time, cell (+ label(cell))."""
    use = list(range(len(marks))) if use is None else use
    out = []
    for k in range(3):
        ek = e[use, k, :]
        it, ic = np.unravel_index(int(np.argmax(np.abs(ek))), ek.shape)
        v = float(ek[it, ic])
        rec = {"aquifer": k + 1, "signed_pct_U": 100 * v / U[k], "pct_U": 100 * abs(v) / U[k], "cm": 100 * v,
               "t_d": marks[use[it]], "cell": int(ic)}
        if label is not None:
            rec.update(label(int(ic)))
        out.append(rec)
    best = max(out, key=lambda r: r["pct_U"])
    return {"per_aquifer": out, "largest_pct_U": best["pct_U"], "largest_signed_pct_U": best["signed_pct_U"],
            "largest_at": {k: best[k] for k in best if k not in ("pct_U",)}}


def ratios(s_c, s_f, E, r, U, marks, use=None, label=None):
    """Old ratio |s' - s''|/|s'' - E| and new ratio e/(s'' - E) at the place of the largest |s'' - E|/U_k (over the
    three aquifers); smallest and largest new ratio over the places with |s'' - E| > 0.1 % U_k."""
    use = list(range(len(marks))) if use is None else use
    err = (s_f - E)[use]
    e = estimate(s_c, s_f, r)[use]
    d = np.abs(s_c - s_f)[use]
    Ua = np.asarray(U, float)[None, :, None]
    q = np.abs(err) / Ua
    it, k, ic = np.unravel_index(int(np.argmax(q)), q.shape)
    mask = q > 1e-3
    new = e[mask] / err[mask]
    out = {"old_ratio": float(d[it, k, ic] / abs(err[it, k, ic])), "new_ratio": float(e[it, k, ic] / err[it, k, ic]),
           "place": {"aquifer": int(k) + 1, "t_d": marks[use[it]], "cell": int(ic),
                     "error_pct_U": float(100 * err[it, k, ic] / U[k])},
           "n_places_above_0.1pct": int(mask.sum()),
           "new_ratio_min": float(new.min()) if new.size else None, "new_ratio_max": float(new.max()) if new.size else None}
    if label is not None:
        out["place"].update(label(int(ic)))
    if new.size:
        kk = np.nonzero(mask)
        imin, imax = int(np.argmin(new)), int(np.argmax(new))
        out["new_ratio_min_at"] = {"aquifer": int(kk[1][imin]) + 1, "t_d": marks[use[int(kk[0][imin])]], "cell": int(kk[2][imin])}
        out["new_ratio_max_at"] = {"aquifer": int(kk[1][imax]) + 1, "t_d": marks[use[int(kk[0][imax])]], "cell": int(kk[2][imax])}
    return out
