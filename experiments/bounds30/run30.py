"""Runs of work stage 30 in one common queue, longest first (configs/bounds30.json workers).

Phase 1: every run of A (a_step_bound) and of B (b_sublayer_extrapolation, first phase) is put into one queue and
computed by one pool; each result goes into its cache results/bounds30/cache (nothing is returned but the time).
Phase 2: a_step_bound.main() and b_sublayer_extrapolation.main() read the cache (B computes its second S4 phase
itself if the worst new field is not seed 31). Then c_worked_example.main().
Repro (separate calls, no cache): python a_step_bound.py --repro, b_sublayer_extrapolation.py --repro,
c_worked_example.py --repro.
Usage: python experiments/bounds30/run30.py [--workers N]
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common30 as K  # noqa: E402
import a_step_bound as A  # noqa: E402
import b_sublayer_extrapolation as BS  # noqa: E402
import c_worked_example as CW  # noqa: E402

SEC_PER_C2_UNIT = 0.37      # seconds per unit of common30.c2_cost (the extrapolation stage: g51 about 80 s for 219 steps)


def job_list():
    jobs = []
    fields = A.PS["fields"]
    for k in [("exact", s) for s in fields] + [("single", s, w, q) for s in fields for w in range(4) for q in A.SEQS] + \
            [("multi", s) for s in A.PM["fields"]] + [("unit", s, oi) for s in A.PM["fields"] for oi in range(len(A.OBS_O))]:
        jobs.append(("A", k, A.cost(k)))
    specs = []
    for s in BS.NEW + BS.OLD:
        specs += BS.get_runs(s, True)
    specs += [dict(seed=31, run="r4R101"), dict(seed=31, run="s800")]
    specs += [dict(seed=s, run="r51") for s in K.B.P["group2"]["seeds"]]          # A 3.6 group B
    seen = set()
    for sp in specs:
        key = K.c2_key(sp)
        if key not in seen:
            seen.add(key)
            jobs.append(("C2", sp, K.c2_cost(sp) * SEC_PER_C2_UNIT))
    jobs.sort(key=lambda j: -j[2])
    return jobs


def do_job(arg):
    tag, key = arg
    t0 = time.time()
    if tag == "A":
        A.run_job((key, True))
    else:
        K.c2_run((key, True))
    return tag, key, round(time.time() - t0, 1), K.F.peak_mb()


def main():
    run = K.Run(__file__, "run30")
    jobs = job_list()
    nw, info = K.workers(mem_per_process_mb=400)
    if "--workers" in sys.argv:
        nw = min(nw, int(sys.argv[sys.argv.index("--workers") + 1]))
    run.log(f"phase 1: {len(jobs)} runs in one queue (A {sum(j[0] == 'A' for j in jobs)}, C2 "
            f"{sum(j[0] == 'C2' for j in jobs)}), estimated {sum(j[2] for j in jobs) / 3600:.1f} core-hours, workers {nw} {info}")
    cnt = [0]

    def done(r):
        cnt[0] += 1
        run.log(f"done {r[0]} {r[1]} in {r[2]} s, peak {r[3]} MB ({cnt[0]}/{len(jobs)})")
    recs = K.parallel(do_job, [(j[0], j[1]) for j in jobs], nw, on_done=done)
    run.save({"phase1": [{"tag": r[0], "key": str(r[1]), "wall_s": r[2], "peak_mb": r[3]} for r in recs],
              "workers": nw, "workers_info": info}, workers_used=nw)
    run.log("phase 2: A, B, C from the cache")
    A.main()
    BS.main()
    CW.main()


if __name__ == "__main__":
    main()
