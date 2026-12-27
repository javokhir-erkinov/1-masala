"""Jobs of the closing stage (one common queue, closing_queue.py).

kind "g1": four wells in the unconfined aquifer 1 (c2b_water_table_wells.job through b_blind_fields._job of the extrapolation
           stage; the rates replace c2b_water_table_wells.P["Q_m3_d"] in memory only);
kind "c4": the four wells of group 2 (aquifer 2, 2500 m3/d) stop at 180 d, steps restarted at the stop
           (c4_seasonal.job with restarted=True; step_seq of c2_example gets "s800" from b_blind_fields);
rates of 3.2: select_field() (configs/closing.json A_third_blind.rates), every run (51; 1.04), graded 1 % column.
Results are stored in results/closing/cache/<group>/<key>.pkl; the worker returns only a small summary.
"""
import pickle
import time

import ccommon as C
import numpy as np
import b_blind_fields as B          # patches c2_example.step_seq with "s800"
import c4_seasonal as C4

X, N, F = C.X, C.N, C.F
RUNS = B.RUNS
KEEP = ("t", "fields", "s_obs", "aq_cum", "q_cum", "n_steps", "cells", "balance_max", "picard_all", "iter_max",
        "dry_cells", "thickness_wells_m", "stopped_km2", "wall_s")


def key_of(spec):
    if spec["kind"] == "g1":
        q = "_Q" + "-".join(str(int(v)) for v in spec["Q"])
        return f"{spec.get('label', 'g3')}_s{spec['seed']}_{spec['run']}{q}"
    if spec["kind"] == "c4":
        return f"stop_s{spec['seed']}_{spec['run']}"
    raise ValueError(spec)


def _job(spec):
    if spec["kind"] == "g1":
        return B._job(dict(group=1, seed=spec["seed"], run=spec["run"], Q=list(spec["Q"])))
    col, st = RUNS[spec["run"]]
    r = C4.job(dict(seed=spec["seed"], variant=spec["run"], column=col, steps=st, restarted=True))
    return {k: r[k] for k in KEEP if k in r}


def summary(r, spec, group, key, cached, t0):
    th = r.get("thickness_wells_m") or {}
    return {"spec": spec, "group": group, "key": key, "from_cache": cached, "n_steps": r["n_steps"],
            "dry_cells": r["dry_cells"], "picard_all": r["picard_all"], "balance_max": r["balance_max"],
            "h_min_m": [float(np.min(th[f"w{w + 1}"])) for w in range(4)] if th else None,
            "wall_s": r.get("wall_s"), "elapsed_here_s": round(time.time() - t0, 1), "peak_mb": F.peak_mb()}


def run_spec(spec, group, read=True):
    t0 = time.time()
    key = key_of(spec)
    r, cached = C.store_or_run(group, key, _job, spec, read)
    return summary(r, spec, group, key, cached, t0)


def control(name):
    """L38: C4_s200 and C4_rule_1_1_restarted of the reference stage (seed 4) through this module."""
    t0 = time.time()
    col, st = {"C4_s200": ("ref", "ref2"), "C4_rule_1_1_restarted": ("graded0.01", "0.01")}[name]
    r = C4.job(dict(seed=4, variant=name, column=col, steps=st, restarted=True))
    old = pickle.loads((N.CACHE_DIR / "c" / f"{name}.pkl").read_bytes())
    d = float(np.max(np.abs(np.asarray(r["fields"]) - np.asarray(old["fields"]))))
    dobs = max(float(np.max(np.abs(np.asarray(r["s_obs"][k]) - np.asarray(old["s_obs"][k])))) for k in old["s_obs"])
    return {"control": name, "max_abs_difference_fields_m": d, "max_abs_difference_obs_m": dobs,
            "passed": max(d, dobs) < C.TH["L38"]["abs_m"], "wall_s": r.get("wall_s"),
            "elapsed_here_s": round(time.time() - t0, 1), "peak_mb": F.peak_mb()}


# ------------------------------------------------------------------ rates of 3.2
def _rate_run(seed, q, T1, group, read):
    Q = B.Q_of(q, T1)
    spec = dict(kind="g1", seed=seed, run="g51", Q=Q, label="g3")
    key = key_of(spec)
    r, cached = C.store_or_run(group, key, _job, spec, read)
    th = {w: np.asarray(v) for w, v in r["thickness_wells_m"].items()}
    hmin = [float(th[f"w{w + 1}"].min()) for w in range(4)]
    hlast = [float(th[f"w{w + 1}"][-1]) for w in range(4)]
    bad = (r["dry_cells"] > 0) or (not r["picard_all"])
    return Q, key, hmin, hlast, bad, r, cached


def select_field(seed, group="b3", read=True):
    """configs/closing.json A_third_blind.rates, steps 1-3; at most 15 runs; no error is computed."""
    t0 = time.time()
    R = C.CCFG["A_third_blind"]["rates"]
    ex = X.Example(seed)
    T1 = B.T1w_of(ex)
    q = [20.0] * 4
    hist, ok_runs = [], []
    n = 0
    nmax = 15

    def record(stage, Q, key, hmin, hlast, bad, r, cached, note):
        hist.append({"run": n, "stage": stage, "q_w_m": list(q), "Q_m3_d": Q, "h_min_m": hmin, "h_last_m": hlast,
                     "dry_cells": r["dry_cells"], "picard_all": r["picard_all"], "note": note, "cache_key": key,
                     "from_cache": cached, "wall_s": r.get("wall_s")})
        if (not bad) and min(hmin) > 6.0:
            ok_runs.append({"run": n, "q_w_m": list(q), "Q_m3_d": Q, "h_min_m": hmin, "cache_key": key})

    # step 1: rule of the extrapolation stage
    last = None
    while n < nmax:
        n += 1
        Q, key, hmin, hlast, bad, r, cached = _rate_run(seed, q, T1, group, read)
        below = [w for w in range(4) if hmin[w] < 6.0]
        if below:
            red, note = below, "step 1: thickness below 6 m"
        elif bad:
            red = [w for w in range(4) if hlast[w] < 6.0] or [0, 1, 2, 3]
            note = "step 1: dry cell" if r["dry_cells"] > 0 else "step 1: Picard not converged"
        else:
            red, note = [], "step 1: all four above 6 m"
        record(1, Q, key, hmin, hlast, bad, r, cached, note)
        last = (Q, key, hmin, hlast, bad)
        if not red:
            break
        for w in red:
            q[w] -= 2.0
            if q[w] <= 0:
                raise RuntimeError(f"seed {seed} well {w + 1}: q_w reached 0")
    marked = int(np.argmin(last[2])) if last and not last[4] and min(last[2]) > 6.0 else None
    in_interval = False
    step, prev_side = 0.5, None
    lo, hi = 6.0, 6.5
    if marked is not None:
        while True:
            Q, key, hmin, hlast, bad = last
            others_low = [w for w in range(4) if w != marked and hmin[w] < 6.0]
            hm = hmin[marked]
            if (not bad) and lo <= hm <= hi and not others_low:
                in_interval = True
                break
            if n >= nmax:
                break
            if bad or hm < lo:
                side = "down"
            elif hm > hi:
                side = "up"
            else:
                side = None                           # marked in the interval, another well below 6 m
            if side is not None:
                if prev_side is not None and side != prev_side:
                    step /= 2.0
                prev_side = side
                q[marked] += step if side == "up" else -step
            for w in others_low:
                q[w] -= 0.5
            n += 1
            Q, key, hmin, hlast, bad, r, cached = _rate_run(seed, q, T1, group, read)
            record(2, Q, key, hmin, hlast, bad, r, cached,
                   f"step 2: marked well {marked + 1} {side or 'kept'} (step {step:g} m)" +
                   (f", wells {[w + 1 for w in others_low]} down 0.5 m" if others_low else ""))
            last = (Q, key, hmin, hlast, bad)
    if in_interval:
        ch = ok_runs[-1]
        how = "smallest thickness of the marked well in 6.0-6.5 m"
    elif ok_runs and marked is not None:
        ch = min(ok_runs, key=lambda o: o["h_min_m"][marked])
        how = "15 runs without reaching 6.0-6.5 m: run with all four wells above 6 m and the smallest thickness of the marked well"
    elif ok_runs:
        ch = ok_runs[-1]
        how = "step 1 did not finish within 15 runs: last run with all four wells above 6 m"
    else:
        ch = None
        how = "no run with all four wells above 6 m"
    out = {"seed": seed, "T1w_m2_d": T1, "marked_well": None if marked is None else marked + 1, "in_interval": in_interval,
           "how": how, "n_runs": n, "history": hist, "rule": R, "errors_computed": False,
           "elapsed_here_s": round(time.time() - t0, 1), "peak_mb": F.peak_mb()}
    if ch:
        out.update(q_w_m=ch["q_w_m"], Q_m3_d=ch["Q_m3_d"], h_min_m=ch["h_min_m"], h_min_overall_m=min(ch["h_min_m"]),
                   chosen_run=ch["run"], cache_key=ch["cache_key"])
    return out


def work(job):
    """Entry point of a queue worker."""
    t0 = time.time()
    if job["type"] == "run":
        out = run_spec(job["spec"], job["group"], job.get("read", True))
    elif job["type"] == "rates":
        out = select_field(job["seed"], job["group"], job.get("read", True))
    elif job["type"] == "control":
        out = control(job["name"])
    else:
        raise ValueError(job)
    out["job_id"] = job["id"]
    out["worker_s"] = round(time.time() - t0, 1)
    return out
