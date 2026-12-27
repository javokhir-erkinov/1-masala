"""Shared definitions of the closing stage (configs/closing.json).

* run metadata written to results/closing/<name>[suffix].json: the closing config (copy and SHA-256), the configs
  of the example, reference and extrapolation stages, git (commit, tracked_code_clean), SHA-256 of the script and of the common modules at start and
  end, versions, start time, wall time, seeds, workers, the second-run comparison;
* the cache results/closing/cache/<group>/<key>.pkl (not in git); repro runs are computed without reading it and
  stored under cache/repro_<group>;
* functions of the extrapolation stage (experiments/final/fcommon.py: n_e, e, s*, largest, ratios) are called.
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
FIND = ROOT / "experiments" / "final"
for _p in (str(FIND),):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import fcommon as F  # noqa: E402  (the extrapolation stage; puts example/ and numbers/ on the path)

if str(HERE) in sys.path:
    sys.path.remove(str(HERE))
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402

X, N = F.X, F.N
CCFG_PATH = ROOT / "configs" / "closing.json"
CCFG = json.loads(CCFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CCFG["outputs"]["dir"]
CACHE_DIR = ROOT / CCFG["outputs"]["cache_dir"].split(" ")[0]
FIG = ROOT / CCFG["outputs"]["fig_dir"]
LOG = ROOT / CCFG["outputs"]["log_dir"]
SKIP = tuple(CCFG["reproducibility"]["skip_keys"])
TH = CCFG["thresholds"]
COMMON_FILES = [HERE / "ccommon.py", CCFG_PATH] + list(F.COMMON_FILES)


def compare_obj(a, b):
    return X.AP.compare_obj(a, b, skip=SKIP)


class Run:
    """Metadata of one run; save() writes results/closing/<name>[suffix].json (+ csv)."""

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
        with open(LOG / f"closing_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, suffix=None, workers_used=None, balance=None, compare_with=None, csv_name=None,
             extra_csv=None):
        h1 = {X.rel(f): X.sha256(f) for f in self.files}
        sfx = suffix if suffix is not None else ("_repro" if self.repro else "")
        data = {"script": X.rel(self.script), "name": self.name, "work_stage": 21,
                "config_file": X.rel(CCFG_PATH), "config_sha256": X.sha256(CCFG_PATH), "config": CCFG,
                "base_config_files": {X.rel(p): X.sha256(p) for p in (X.CFG_PATH, N.NCFG_PATH, F.FCFG_PATH)},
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
        for nm, rr in (extra_csv or {}).items():
            if rr:
                X.RF.write_csv(OUT / nm, rr)
        if not data["hashes_equal"]:
            self.log("WARNING: hashes changed during the run -> run invalid")
        self.log(f"saved {path.name}; hashes equal: {data['hashes_equal']}; git {data['git']}; "
                 f"wall {data['wall_time_s']} s")
        return data


# ------------------------------------------------------------------ cache
def cache_path(group, key):
    return CACHE_DIR / group / f"{key}.pkl"


def load(group, key):
    return pickle.loads(cache_path(group, key).read_bytes())


def store_or_run(group, key, fn, arg, read=True):
    """read=True: load the cached result if it exists, otherwise compute and store; read=False: always compute
    (repro) and store."""
    f = cache_path(group, key)
    if read and f.exists():
        return pickle.loads(f.read_bytes()), True
    r = fn(arg)
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".tmp")
    tmp.write_bytes(pickle.dumps(r))
    tmp.replace(f)
    return r, False


# ------------------------------------------------------------------ helpers
def judge(value, threshold, has_s800, group_EpE):
    """'passed' / "failed" / 'not decided at the reference accuracy' (configs/closing.json judgement)."""
    if value is None:
        return "failed"
    if (not has_s800) and group_EpE is not None and abs(value - threshold) < group_EpE:
        return "not decided at the reference accuracy"
    return "passed" if value <= threshold else "failed"


def accel_day(t, s, t_from=10.0, t_end=365.0):
    """Acceleration (configs/closing.json): rate from consecutive steps; the maximal final interval (t >= t_from, up
    to t_end) where the rate keeps growing; returns its first day or None ('none')."""
    t, s = np.asarray(t, float), np.asarray(s, float)
    v = np.diff(s) / np.diff(t)              # rate on step k (t[k-1], t[k])
    tv = t[1:]                               # step end
    dv = np.diff(v)                          # growth between steps k and k+1, at time tv[k]
    tg = tv[:-1]
    use = (tg >= t_from - 1e-9) & (tg <= t_end + 1e-9)
    dv, tg = dv[use], tg[use]
    if dv.size == 0 or dv[-1] <= 0:
        return None
    k = dv.size - 1
    while k > 0 and dv[k - 1] > 0:
        k -= 1
    return float(tg[k])


def well_cells(ex):
    return [int(ex.flat(j, i)) for (j, i) in ex.wells_ji]


def pct(v, U):
    return 100.0 * float(v) / float(U)
