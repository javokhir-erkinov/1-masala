"""Shared definitions of the check stage (configs/check.json).

Run metadata written to results/check/<name>[suffix].json: the check config (copy and SHA-256), git (commit,
tracked_code_clean), SHA-256 of the script and of the common modules at start and end, versions, start time, wall
time, the second-run comparison. The functions of the extrapolation and closing stages (fcommon, ccommon) are imported and called.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CLOSING = ROOT / "experiments" / "closing"
if str(CLOSING) not in sys.path:
    sys.path.insert(0, str(CLOSING))
import ccommon as C  # noqa: E402  (the closing stage; puts final/, example/, numbers/ on the path)

if str(HERE) in sys.path:
    sys.path.remove(str(HERE))
sys.path.insert(0, str(HERE))

X, N, F = C.X, C.N, C.F
KCFG_PATH = ROOT / "configs" / "check.json"
KCFG = json.loads(KCFG_PATH.read_text(encoding="utf-8"))
OUT = ROOT / KCFG["outputs"]["dir"]
FIG = ROOT / KCFG["outputs"]["fig_dir"]
LOG = ROOT / KCFG["outputs"]["log_dir"]
TH = KCFG["thresholds"]
COMMON_FILES = [HERE / "kcommon.py", KCFG_PATH] + list(C.COMMON_FILES)


class Run:
    """Metadata of one run; save() writes results/check/<name>[suffix].json."""

    def __init__(self, script, name, extra=(), repro=False):
        self.script, self.name, self.repro = Path(script).resolve(), name, repro
        self.files = [self.script] + COMMON_FILES + [Path(e).resolve() for e in extra]
        self.h0 = {X.rel(f): X.sha256(f) for f in self.files}
        self.started = time.strftime("%Y-%m-%d %H:%M:%S")
        self.t0 = time.time()
        for d in (OUT, FIG, LOG):
            d.mkdir(parents=True, exist_ok=True)
        self.log(f"start {'repro' if repro else 'main'} run")

    def log(self, msg):
        line = f"[{time.strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(LOG / f"check_{self.name}.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def save(self, results, rows=None, csv_name=None, extra_csv=None):
        h1 = {X.rel(f): X.sha256(f) for f in self.files}
        sfx = "_repro" if self.repro else ""
        data = {"script": X.rel(self.script), "name": self.name, "work_stage": 22,
                "config_file": X.rel(KCFG_PATH), "config_sha256": X.sha256(KCFG_PATH), "config": KCFG,
                "git": X.RF.git_commit(), "hashes_start": self.h0, "hashes_end": h1, "hashes_equal": self.h0 == h1,
                "versions": X.RF.versions(), "started": self.started, "wall_time_s": round(time.time() - self.t0, 2),
                "results": results}
        path = OUT / f"{self.name}{sfx}.json"
        main = OUT / f"{self.name}.json"
        if self.repro and main.exists():
            a = json.loads(main.read_text(encoding="utf-8"))["results"]
            b = json.loads(json.dumps(X.jsonable(results)))
            cmp = C.compare_obj(X.restrict(a, b), b)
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
