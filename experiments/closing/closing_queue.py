"""One common queue of the closing stage (configs/closing.json workers.queue).

8 worker processes (all logical cores), NORMAL priority, OMP/MKL/OPENBLAS = 1; workers_all() is not used. Order:
s800 of g1_s20 and the two controls of L38 first, then the rate selection of 3.2 (ten fields, each sequential in one
worker), free cores take section 4 longest first; when the ten rates are ready they are written to
results/closing/rates_group3.json and committed ('21 rates'), then the runs of 3.2 join the queue. s800 of 3.2 and
of section 4 join when the s200 and s400 of their problems are done. Repro runs (3.2: field 21 with the rate
selection; section 4: fields 12 and 17) are in the same queue, computed without reading the cache. L37 is checked
before the queue starts; L37 or L38 not passed: STOP. CPU load of the worker processes logged every 5 minutes; after
10 minutes the load and the remaining time are written.
Usage: python experiments/closing/closing_queue.py
"""
import sys
import json
import time
import subprocess
import threading
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ccommon as C  # noqa: E402
import numpy as np  # noqa: E402
import psutil  # noqa: E402
import closing_jobs as J  # noqa: E402
import a_third_run as A  # noqa: E402

X, N, F, B, C4 = C.X, C.N, C.F, J.B, J.C4
CF3, CF4 = C.CCFG["A_third_blind"], C.CCFG["B_stop"]
RUNS6 = ("g51", "g101", "r51", "r101", "s200", "s400")
NW = int(C.CCFG["workers"]["n"])


def nsteps(kind, run):
    st = J.RUNS[run][1]
    return len(B.step_seq(st)) if kind == "g1" else len(C4.step_plan(st, True))


def run_cost(kind, run):
    ref = J.RUNS[run][0] == "ref"
    return nsteps(kind, run) * (3.0 if ref else 1.6) * (1.6 if kind == "g1" else 0.5)


class Queue:
    def __init__(self):
        self.run = C.Run(__file__, "closing_queue", extra=[Path(J.__file__), Path(B.__file__), Path(C4.__file__), Path(A.__file__)])
        self.rates_run = C.Run(__file__, "rates_group3", extra=[Path(J.__file__), Path(B.__file__)])
        self.rates_repro_run = C.Run(__file__, "rates_group3", extra=[Path(J.__file__), Path(B.__file__)], repro=True)
        self.pending, self.running, self.records = [], {}, []
        self.nid = 0
        self.stop = False
        self.rates, self.rates_repro, self.rates_saved = {}, None, False
        self.added = set()
        self.done_keys = set()
        self.t0 = time.time()
        self.loads = []
        self.cpu_prev = None

    def add(self, job, prio):
        self.nid += 1
        job = dict(job, id=self.nid, prio=prio)
        if job["type"] == "run":
            job.setdefault("cost", run_cost(job["spec"]["kind"], job["spec"]["run"]))
        self.pending.append(job)
        return job

    def pick(self):
        self.pending.sort(key=lambda j: (j["prio"], -j.get("cost", 0.0), j["id"]))
        return self.pending.pop(0)

    # ---------------------------------------------------------------- load
    def our_cpu(self):
        me = psutil.Process()
        tot = 0.0
        for p in me.children(recursive=True):
            try:
                ct = p.cpu_times()
                tot += ct.user + ct.system
            except psutil.Error:
                pass
        return tot

    def sample(self, force=False):
        now = time.time()
        if self.cpu_prev is None:
            self.cpu_prev = (now, self.our_cpu())
            return
        if not force and now - self.cpu_prev[0] < 60:
            return
        c = self.our_cpu()
        dt = now - self.cpu_prev[0]
        load = max(0.0, (c - self.cpu_prev[1]) / (dt * NW))
        self.cpu_prev = (now, c)
        rec = {"t_min": round((now - self.t0) / 60, 2), "workers_load_pct": round(100 * load, 1),
               "system_pct": psutil.cpu_percent(interval=None), "running": len(self.running), "pending": len(self.pending),
               "free_memory_mb": round(psutil.virtual_memory().available / 2 ** 20)}
        self.loads.append(rec)
        if int(rec["t_min"]) % 5 == 0 or (9.5 <= rec["t_min"] < 11.5):
            self.run.log(f"load: {rec}; remaining about {self.remaining_min():.0f} min")

    def remaining_min(self):
        dn = [r for r in self.records if r.get("cost") and r.get("worker_s")]
        if not dn:
            return float("nan")
        k = sum(r["worker_s"] for r in dn) / sum(r["cost"] for r in dn)
        left = sum(j.get("cost", 0.0) for j in self.pending) + sum(j.get("cost", 0.0) for j in self.running.values())
        return k * left / NW / 60

    # ---------------------------------------------------------------- events
    def on_done(self, job, out, err):
        rec = {"job_id": job["id"], "type": job["type"], "prio": job["prio"], "cost": job.get("cost"),
               "label": job.get("label"), "finished_min": round((time.time() - self.t0) / 60, 2)}
        if err is not None:
            rec["error"] = repr(err)
            self.records.append(rec)
            self.run.log(f"ERROR job {job['id']} {job.get('label')}: {err!r}")
            return
        rec.update({k: out.get(k) for k in ("worker_s", "peak_mb", "wall_s", "from_cache", "key", "group", "n_steps",
                                             "dry_cells", "picard_all", "h_min_m")})
        self.records.append(rec)
        self.run.log(f"done {job.get('label')}: {out.get('worker_s')} s, peak {out.get('peak_mb')} MB"
                     + (f", from cache" if out.get("from_cache") else ""))
        if job["type"] == "control":
            rec["control"] = out
            self.run.log(f"L38 {out['control']}: {out}")
            if not out["passed"]:
                self.stop = True
                self.run.log("STOP: L38 not passed (configs/closing.json stop_rules)")
        elif job["type"] == "rates":
            rec["rates"] = {k: out.get(k) for k in ("seed", "Q_m3_d", "marked_well", "in_interval", "n_runs", "h_min_m")}
            if job["group"] == "b3":
                self.rates[out["seed"]] = out
                if len(self.rates) == len(CF3["seeds"]):
                    self.save_rates()
            else:
                self.rates_repro = out
            if self.rates_saved and self.rates_repro is not None and "repro_rates" not in self.added:
                self.added.add("repro_rates")
                self.rates_repro_run.save({"rates": {"21": self.rates_repro}, "errors_computed": False},
                                          workers_used=1)
                for r in RUNS6:
                    self.add({"type": "run", "group": "repro_b3", "read": False, "label": f"repro g3_s21 {r}",
                              "spec": dict(kind="g1", seed=21, run=r, Q=self.rates_repro["Q_m3_d"], label="g3")}, 2)
        elif job["type"] == "run":
            sp = out["spec"]
            self.done_keys.add((job["group"], sp["seed"], sp["run"]))
            self.maybe_s800()

    def save_rates(self):
        res = {"rule": CF3["rates"], "rates": {str(s): self.rates[s] for s in CF3["seeds"]}, "errors_computed": False}
        self.rates_run.save(res, workers_used=NW)
        f = "results/closing/rates_group3.json"
        a = subprocess.run(["git", "add", f], cwd=C.ROOT, capture_output=True, text=True)
        c = subprocess.run(["git", "commit", "-m", "21 rates", "--", f], cwd=C.ROOT, capture_output=True, text=True)
        h = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=C.ROOT, capture_output=True, text=True).stdout.strip()
        self.run.log(f"rates committed '21 rates' {h}: {a.returncode} {c.returncode} {c.stdout.strip()} {c.stderr.strip()}")
        self.rates_commit = h
        self.rates_saved = True
        for s in CF3["seeds"]:
            Q = self.rates[s].get("Q_m3_d")
            if Q is None:
                self.run.log(f"seed {s}: no rate found, problem not computed")
                continue
            for r in RUNS6:
                self.add({"type": "run", "group": "b3", "label": f"g3_s{s} {r}",
                          "spec": dict(kind="g1", seed=s, run=r, Q=Q, label="g3")}, 2)

    def maybe_s800(self):
        if "b3_s800" not in self.added and self.rates_saved:
            seeds = [s for s in CF3["seeds"] if self.rates[s].get("Q_m3_d") is not None]
            if all(("b3", s, r) in self.done_keys for s in seeds for r in ("s200", "s400")):
                self.added.add("b3_s800")
                best, val = None, -1.0
                U = B.U_of(1)
                for s in seeds:
                    Q = self.rates[s]["Q_m3_d"]
                    a = C.load("b3", J.key_of(dict(kind="g1", seed=s, run="s200", Q=Q, label="g3")))
                    b = C.load("b3", J.key_of(dict(kind="g1", seed=s, run="s400", Q=Q, label="g3")))
                    if a["dry_cells"] > 0 or b["dry_cells"] > 0:
                        continue
                    v = max(100 * np.abs(a["fields"][:, k] - b["fields"][:, k]).max() / U[k] for k in range(3))
                    if v > val:
                        best, val = s, v
                self.run.log(f"3.2 s800: seed {best} (max|s200 - s400| {val:.4f} % U^m)")
                if best is not None:
                    self.add({"type": "run", "group": "b3", "label": f"g3_s{best} s800",
                              "spec": dict(kind="g1", seed=best, run="s800", Q=self.rates[best]["Q_m3_d"], label="g3")}, 2)
        if "stop_s800" not in self.added:
            if all(("stop", s, r) in self.done_keys for s in CF4["seeds"] for r in ("s200", "s400")):
                self.added.add("stop_s800")
                U = X.U_m()
                vals = {}
                for s in CF4["seeds"]:
                    a = C.load("stop", J.key_of(dict(kind="c4", seed=s, run="s200")))
                    b = C.load("stop", J.key_of(dict(kind="c4", seed=s, run="s400")))
                    vals[s] = max(100 * np.abs(a["fields"][:, k] - b["fields"][:, k]).max() / U[k] for k in range(3))
                best = max(vals, key=vals.get)
                self.run.log(f"stop s800: seed {best} (max|s200 - s400| {vals[best]:.4f} % U^m)")
                self.add({"type": "run", "group": "stop", "label": f"stop_s{best} s800",
                          "spec": dict(kind="c4", seed=best, run="s800")}, 2)

    # ---------------------------------------------------------------- main
    def start_jobs(self):
        Qs = B.rates()
        self.add({"type": "run", "group": "g1s20", "label": "g1_s20 s800",
                  "spec": dict(kind="g1", seed=20, run="s800", Q=Qs[20], label="g1")}, 0)
        for nm in CF4["controls_L38"]:
            self.add({"type": "control", "name": nm.split(" ")[0], "label": f"L38 {nm}",
                      "cost": run_cost("c4", "s200" if "s200" in nm else "g51")}, 0)
        for s in CF3["seeds"]:
            self.add({"type": "rates", "seed": s, "group": "b3", "label": f"rates g3_s{s}",
                      "cost": 8 * run_cost("g1", "g51")}, 1)
        self.add({"type": "rates", "seed": 21, "group": "repro_b3", "read": False, "label": "repro rates g3_s21",
                  "cost": 8 * run_cost("g1", "g51") - 1e-6}, 1)
        for s in CF4["seeds"]:
            for r in RUNS6:
                self.add({"type": "run", "group": "stop", "label": f"stop_s{s} {r}", "spec": dict(kind="c4", seed=s, run=r)}, 2)
        for s in (12, 17):
            for r in RUNS6:
                self.add({"type": "run", "group": "repro_stop", "read": False, "label": f"repro stop_s{s} {r}",
                          "spec": dict(kind="c4", seed=s, run=r)}, 2)

    def go(self):
        L37 = A.l37()
        self.run.log(f"L37: max rel {L37['max_rel']:.3e} over {L37['items_n']} items, passed {L37['passed']}")
        free = psutil.virtual_memory().available / 2 ** 20
        cap = int(0.7 * free // 200.0)
        self.run.log(f"workers {NW} (NORMAL priority), free memory {free:.0f} MB, cap at 200 MB/process {cap}; "
                     f"priority {psutil.Process().nice()}")
        nw = min(NW, max(1, cap))
        if not L37["passed"]:
            self.run.log("STOP: L37 not passed")
            self.finish(L37, nw)
            return
        self.start_jobs()
        self.run.log(f"{len(self.pending)} jobs at the start; workers {nw}")
        self.sample()
        with ProcessPoolExecutor(max_workers=nw) as ex:
            while (self.pending and not self.stop) or self.running:
                while not self.stop and len(self.running) < nw and self.pending:
                    j = self.pick()
                    self.running[ex.submit(J.work, j)] = j
                done, _ = wait(list(self.running), timeout=30, return_when=FIRST_COMPLETED)
                for fu in done:
                    j = self.running.pop(fu)
                    try:
                        out, err = fu.result(), None
                    except Exception as e:  # noqa: BLE001
                        out, err = None, e
                    try:
                        self.on_done(j, out, err)
                    except Exception as e:  # noqa: BLE001
                        self.run.log(f"ERROR in on_done of job {j['id']} {j.get('label')}: {e!r}")
                        self.records.append({"job_id": j["id"], "label": j.get("label"), "error_on_done": repr(e)})
                self.sample()
        self.sample(force=True)
        self.finish(L37, nw)

    def finish(self, L37, nw):
        loads = [r["workers_load_pct"] for r in self.loads]
        first10 = [r for r in self.loads if r["t_min"] <= 11.0]
        res = {"L37": {k: v for k, v in L37.items() if k != "items"}, "stopped": self.stop,
               "controls_L38": [r["control"] for r in self.records if "control" in r],
               "jobs": self.records, "n_jobs": len(self.records), "errors": [r for r in self.records if "error" in r],
               "rates_commit": getattr(self, "rates_commit", None), "workers_n": nw,
               "load": {"samples": self.loads, "mean_pct": float(np.mean(loads)) if loads else None,
                        "at_10_min": first10[-1] if first10 else None},
               "queue_wall_min": round((time.time() - self.t0) / 60, 2)}
        res["L38"] = {"items": res["controls_L38"], "passed": bool(res["controls_L38"]) and all(c["passed"] for c in res["controls_L38"])}
        self.run.save(res, workers_used=nw)


if __name__ == "__main__":
    Queue().go()
