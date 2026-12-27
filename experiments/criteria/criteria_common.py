"""Common helpers of the criteria stage (model without aquitard storage, layer counts of published examples, bounded
domain). Parameters come from configs/criteria.json; the rule constants (0.0613, 2.48, 2.62) are read from
configs/bounds.json. The bounds-stage module experiments/bounds/core.py is imported and called, not rewritten.

Every worker process runs with OMP_NUM_THREADS = 1 (set here before numpy is imported).
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import csv  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BOUNDS_DIR = ROOT / "experiments" / "bounds"
for _p in (ROOT, BOUNDS_DIR, ROOT / "experiments" / "aplus", ROOT / "experiments" / "revision", HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import numpy as np  # noqa: E402

import core as C15  # noqa: E402  (the bounds stage, configs/bounds.json)

AP = C15.AP
CFG_PATH = ROOT / "configs" / "criteria.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / CFG["outputs"]["dir"]
FIG = ROOT / CFG["outputs"]["fig_dir"]
CSVF = ROOT / CFG["outputs"]["csv_dir_figures"]
LOG = ROOT / CFG["outputs"]["log_dir"]


def rule_constants():
    """Rule constants of the bounds stage read from configs/bounds.json: C of M = ceil(sqrt(C t_c/(tol t_min)))
    (b5.part2.C_values.computed) and the two coefficients of the graded rule (b5.part3.delta1, b5.part3.rho)."""
    b5 = C15.CFG["b5"]
    c = float(b5["part2"]["C_values"]["computed"])
    d1 = float(re.match(r"\s*([0-9]+\.[0-9]+)", b5["part3"]["delta1"]).group(1))
    rho = float(re.search(r"exp\(\s*([0-9]+\.[0-9]+)", b5["part3"]["rho"]).group(1))
    return dict(C_computed=c, delta1_coefficient=d1, rho_coefficient=rho,
                source="configs/bounds.json: b5.part2.C_values.computed, b5.part3.delta1, b5.part3.rho")


def workers():
    """Free logical cores minus one (config rule), at least 1."""
    n, info = AP.free_workers(lo=2, hi=os.cpu_count() or 2)
    return max(1, n - 1), info


def compare(f1, f2):
    """Largest relative difference of all numbers of two result files, time/date/worker keys skipped."""
    return C15.compare_json(f1, f2)


def rel(path):
    return str(Path(path).resolve().relative_to(ROOT)).replace("\\", "/")


class Run:
    """Run metadata: config copy, git, SHA-256 of the script and the common modules at start and end, versions,
    start time, wall time, seeds, workers."""

    def __init__(self, script, name, extra=()):
        self.script, self.name = Path(script).resolve(), name
        self.extra = [Path(__file__).resolve(), CFG_PATH, C15.CFG_PATH, BOUNDS_DIR / "core.py",
                      ROOT / "experiments" / "aplus" / "columns.py"] + [Path(e).resolve() for e in extra]
        self.t0 = time.time()
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.h_start = self.hashes()
        for d in (OUT, FIG, CSVF, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.logf = open(LOG / f"{name}.log", "a", encoding="utf-8")

    def hashes(self):
        return {rel(f): AP.sha256(f) for f in [self.script] + self.extra}

    def log(self, s):
        line = f"[{time.strftime('%H:%M:%S')}] {s}"
        print(line, flush=True)
        self.logf.write(line + "\n")
        self.logf.flush()

    def save(self, results, rows=None, seeds=None, suffix="", workers=None):
        h_end = self.hashes()
        data = dict(script=self.name, config=CFG, config_file=rel(CFG_PATH), config_sha256=AP.sha256(CFG_PATH),
                    bounds_config_file=rel(C15.CFG_PATH), bounds_config_sha256=AP.sha256(C15.CFG_PATH),
                    git=AP.git_info(), hashes_start=self.h_start, hashes_end=h_end,
                    hashes_equal=self.h_start == h_end, run_valid=self.h_start == h_end,
                    versions=AP.versions(), started=self.started, wall_time_s=round(time.time() - self.t0, 2),
                    workers=workers, seeds=seeds or {}, results=results)
        fn = OUT / f"{self.name}{suffix}.json"
        fn.write_text(json.dumps(AP.jsonable(data), indent=1), encoding="utf-8")
        if rows:
            keys = []
            for r in rows:
                keys += [k for k in r if k not in keys]
            with open(OUT / f"{self.name}{suffix}.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                for r in rows:
                    w.writerow({k: AP.jsonable(r.get(k)) for k in keys})
        self.log(f"saved {fn.name}; hashes equal: {self.h_start == h_end}; wall {time.time() - self.t0:.1f} s")
        return fn


def golden_max(f, a, b, iters):
    """Golden-section search of the largest f on [a, b] (f unimodal near its maximum); returns (x, f(x))."""
    g = (np.sqrt(5.0) - 1) / 2
    x1, x2 = b - g * (b - a), a + g * (b - a)
    f1, f2 = f(x1), f(x2)
    for _ in range(iters):
        if f1 >= f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = f(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = f(x2)
    return (x1, f1) if f1 >= f2 else (x2, f2)
