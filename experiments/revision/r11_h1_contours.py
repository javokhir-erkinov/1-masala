"""R11 (supplement to H1): storage criterion in S'/S2 and beta with a general leakage factor.

All parameters are read from configs/r11_h1_contours.json. Laplace reference only (no finite-volume run).
Quantity: max over the time window of |s - s0| / s in the pumped aquifer 2 (s: model with the elastic
yield of the aquitards, s0: model without it), drawdown limits 1 mm and 1 cm separately.

Inversion: grid scan with Stehfest 12 (multiaquifer.analytical). At every Talbot point (mpmath, dps 30) the time
maximum is refined between the neighbours of the largest window node (golden-section search in ln t;
if the largest node is the first node with s >= limit, the left end is the time where s = limit).
Contours: bisection in ln S' from the bracketing grid nodes until |max_rel - level| <= 1e-4.
de Hoog is compared at >= 4 points per part.

Usage: python experiments/revision/r11_h1_contours.py [--plot-only] [--repro] [--workers N]
"""
import argparse
import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rcommon as C  # noqa: E402
import r1_classical_criterion as R1  # noqa: E402
from multiaquifer import analytical  # noqa: E402

NAME = "r11_h1_contours"
ROOT = C.ROOT
CFG_PATH = ROOT / "configs" / "r11_h1_contours.json"
CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))
M_ = CFG["model"]
T_BASE, S_BASE, Q = M_["T_m2_d"], M_["S"], M_["Q_m3_d"]
CASES = {k: dict(T=T_BASE, S=S_BASE, Kv=v["Kv_m_d"], bq=v["bq_m"], ss2=v["Ss2_over_Ss1"])
         for k, v in M_["cases"].items()}
G_ = CFG["grid"]
LIMITS = G_["drawdown_limits_m"]
LEVELS = tuple(G_["levels"])
PPD_T = G_["time_points_per_decade"]
N_DEC = round(np.log10(G_["S1_over_S2_max"] / G_["S1_over_S2_min"]))
RATIOS = np.logspace(np.log10(G_["S1_over_S2_min"]), np.log10(G_["S1_over_S2_max"]),
                     N_DEC * G_["points_per_decade"] + 1)
CA = CFG["contour_accuracy"]
TOL = CA["contour_tolerance_abs"]
GOLD_IT = CA["golden_iterations"]
LIM_IT = CA["limit_bisection_iterations"]
BIS_MAX = CA["bisection_max_iterations"]
CACHE = ROOT / CFG["runtime"]["cache_dir"]
LOG = ROOT / CFG["runtime"]["log_dir"]
CSVDIR = ROOT / "results_csv"
HASHED = [Path(__file__).resolve(), Path(C.__file__).resolve(), Path(R1.__file__).resolve(),
          Path(analytical.__file__).resolve(), CFG_PATH]


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def hashes():
    return {str(p.relative_to(ROOT)).replace("\\", "/"): sha256(p) for p in HASHED}


def git_commit():
    try:
        h = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        d = subprocess.run(["git", "status", "--porcelain", "--", "experiments", "configs", "multiaquifer"], cwd=ROOT,
                           capture_output=True, text=True).stdout.strip()
        return {"commit": h or None, "tracked_code_clean": d == ""}
    except OSError:
        return {"commit": None, "tracked_code_clean": None}


SCRIPT_HASH = sha256(Path(__file__).resolve())
CFG_HASH = sha256(CFG_PATH)


# ------------------------------------------------------------------ model set-up
def setup(case, ratio, rb, kind="general"):
    v = CASES[case]
    S2, T2 = v["S"][1], v["T"][1]
    Ss1 = ratio * S2 / v["bq"][0]
    Ss = [Ss1, Ss1 * v["ss2"]]
    tc = [v["bq"][k] ** 2 * Ss[k] / v["Kv"][k] for k in range(2)]
    Bj = [float(np.sqrt(T2 * v["bq"][k] / v["Kv"][k])) for k in range(2)]
    Bg = float(1.0 / np.sqrt(sum(1.0 / b ** 2 for b in Bj)))
    r = rb * (Bg if kind == "general" else Bj[0])
    Sp = [Ss[k] * v["bq"][k] for k in range(2)]
    beta = float(sum(r / (4 * Bj[k]) * np.sqrt(Sp[k] / S2) for k in range(2)))
    return dict(Ss=Ss, tc=tc, B_j=Bj, B_general=Bg, r=r, beta=beta, r_over_B_general=r / Bg,
                r_over_B1=r / Bj[0], S1p_over_S2=Sp[0] / S2, S2p_over_S2=Sp[1] / S2)


def times(tc):
    lo = np.log10(min(tc)) - G_["window_decades_below_min_tc"]
    hi = np.log10(max(tc)) + G_["window_decades_above_max_tc"]
    return np.logspace(lo, hi, int(round((hi - lo) * PPD_T)) + 1)


def stehfest(case, Ss, r, t):
    v = CASES[case]
    s = analytical.multi_aquifer(r, t, v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0])[:, 1]
    s0 = analytical.multi_aquifer(r, t, v["T"], v["S"], v["Kv"], v["bq"], [0.0, 0.0], [0, Q, 0])[:, 1]
    return s, s0


def mp_s(case, Ss, r, t, method, with_s0=True):
    v = CASES[case]
    s = C.invert_mp(v["T"], v["S"], v["Kv"], v["bq"], Ss, [0, Q, 0], r, [t], 1, method)[0]
    if not with_s0:
        return s, None
    s0 = C.invert_mp(v["T"], v["S"], v["Kv"], v["bq"], [0.0, 0.0], [0, Q, 0], r, [t], 1, method)[0]
    return s, s0


def rel(s, s0):
    return (s - s0) / s


def discrete_max(s, s0, lim):
    m = np.ones_like(s, bool) if lim is None else s >= lim
    if not m.any():
        return None
    e = np.abs(s - s0) / np.abs(s)
    ki = np.flatnonzero(m)
    return int(ki[np.argmax(e[m])])


# ------------------------------------------------------------------ refined time maximum (Talbot)
class Series:
    """Talbot values of one parameter point, memoised by time."""

    def __init__(self, case, Ss, r, method="talbot"):
        self.case, self.Ss, self.r, self.method = case, Ss, r, method
        self.mem, self.mem_s = {}, {}
        self.n_inv = 0

    def both(self, t):
        if t not in self.mem:
            s, s0 = mp_s(self.case, self.Ss, self.r, t, self.method)
            self.mem[t] = (s, s0)
            self.mem_s[t] = s
            self.n_inv += 2
        return self.mem[t]

    def s_only(self, t):
        if t not in self.mem_s:
            self.mem_s[t] = mp_s(self.case, self.Ss, self.r, t, self.method, with_s0=False)[0]
            self.n_inv += 1
        return self.mem_s[t]


def refine_max(ser, t, k, lim):
    """Refined max of |e| over t in the window, around node k (Stehfest argmax), Talbot values."""
    n = len(t)

    def ev(i):
        s, s0 = ser.both(float(t[i]))
        ok = lim is None or s >= lim
        return (abs(rel(s, s0)) if ok else -1.0), s

    # move along the nodes until the Talbot node maximum is interior or at a window/limit end
    j = k
    for _ in range(n):
        ej = ev(j)[0]
        el = ev(j - 1)[0] if j > 0 else -1.0
        er = ev(j + 1)[0] if j < n - 1 else -1.0
        if el > ej:
            j -= 1
        elif er > ej:
            j += 1
        else:
            break
    ej, sj = ev(j)
    if ej < 0:
        return None
    a = np.log(t[j - 1]) if j > 0 else np.log(t[j])
    b = np.log(t[j + 1]) if j < n - 1 else np.log(t[j])
    left_is_limit = False
    if j > 0 and lim is not None and ev(j - 1)[1] < lim:
        # left end: time where s = limit (bisection in ln t)
        lo, hi = np.log(t[j - 1]), np.log(t[j])
        for _ in range(LIM_IT):
            mid = 0.5 * (lo + hi)
            if ser.s_only(float(np.exp(mid))) >= lim:
                hi = mid
            else:
                lo = mid
        a, left_is_limit = hi, True
    best_t, best_e = float(t[j]), ej
    cand = [(float(t[j]), ej)]
    if left_is_limit:
        s, s0 = ser.both(float(np.exp(a)))
        cand.append((float(np.exp(a)), abs(rel(s, s0))))
    if b > a:
        g = (np.sqrt(5) - 1) / 2
        x1, x2 = b - g * (b - a), a + g * (b - a)

        def f(x):
            s, s0 = ser.both(float(np.exp(x)))
            return abs(rel(s, s0)) if (lim is None or s >= lim) else -1.0
        f1, f2 = f(x1), f(x2)
        lo_, hi_ = a, b
        for _ in range(GOLD_IT):
            if f1 >= f2:
                hi_, x2, f2 = x2, x1, f1
                x1 = hi_ - g * (hi_ - lo_)
                f1 = f(x1)
            else:
                lo_, x1, f1 = x1, x2, f2
                x2 = lo_ + g * (hi_ - lo_)
                f2 = f(x2)
            cand += [(float(np.exp(x1)), f1), (float(np.exp(x2)), f2)]
    for tt, ee in cand:
        if ee > best_e:
            best_t, best_e = tt, ee
    s, s0 = ser.both(best_t)
    return dict(max_rel=float(best_e), signed=float(rel(s, s0)), t_at_max=best_t, node=j,
                left_end_is_limit_time=left_is_limit, s_at_max=float(s), s0_at_max=float(s0))


def cache_key(task):
    txt = json.dumps([SCRIPT_HASH, CFG_HASH, list(task)], sort_keys=True, default=float)
    return hashlib.sha256(txt.encode()).hexdigest()[:32]


def eval_point(task, use_cache=True):
    """task = (case, kind, rb, ratio, methods, part3). Stehfest on the window; for each method a
    refined maximum per drawdown limit; part 3: refined last crossing times."""
    case, kind, rb, ratio, methods, part3 = task
    fn = CACHE / f"{cache_key(task)}.json"
    if use_cache and fn.exists():
        return json.loads(fn.read_text())
    t0 = time.time()
    st = setup(case, ratio, rb, kind)
    t = times(st["tc"])
    tcr = max(st["tc"])
    s, s0 = stehfest(case, st["Ss"], st["r"], t)
    out = dict(task=list(task), case=case, kind=kind, rb=rb, ratio=float(ratio), setup=st, n_window=len(t))
    out["stehfest"] = {}
    for key, lim in LIMITS.items():
        k = discrete_max(s, s0, lim)
        out["stehfest"][key] = None if k is None else dict(
            max_rel=float(abs(rel(s[k], s0[k]))), signed=float(rel(s[k], s0[k])), node=k,
            t_over_tc_at_max=float(t[k] / tcr))
    for meth in methods:
        ser = Series(case, st["Ss"], st["r"], meth)
        res = {}
        for key, lim in LIMITS.items():
            sf = out["stehfest"][key]
            if sf is None:
                res[key] = None
                continue
            rm = refine_max(ser, t, sf["node"], lim)
            if rm is not None:
                rm["t_over_tc_at_max"] = rm["t_at_max"] / tcr
                # Stehfest at the same time, for the inversion difference
                sst, s0st = stehfest(case, st["Ss"], st["r"], np.array([rm["t_at_max"]]))
                rm["stehfest_at_same_time"] = dict(s=float(sst[0]), s0=float(s0st[0]),
                                                   max_rel=float(abs(rel(sst[0], s0st[0]))))
                rm["rel_diff_s_stehfest_vs_method"] = float((sst[0] - rm["s_at_max"]) / rm["s_at_max"])
            res[key] = rm
        if part3:
            res["crossings"] = part3_crossings(ser, t, tcr, s, s0)
        res["n_inversions"] = ser.n_inv
        out[meth] = res
    out["elapsed_s"] = time.time() - t0
    if use_cache:
        CACHE.mkdir(parents=True, exist_ok=True)
        fn.write_text(json.dumps(C.jsonable(out)))
    return out


def part3_crossings(ser, t, tcr, s, s0):
    """Last time above each threshold (1 mm limit): Stehfest nodes, Talbot check of the last passing and
    first violating node, bisection in ln t (GOLD_IT steps) on the Talbot values."""
    lim = LIMITS[CFG["part3"]["drawdown_limit"]]
    e = np.abs(s - s0) / np.abs(s)
    m = s >= lim
    out = {}
    for th in CFG["part3"]["thresholds"]:
        key = f"{int(round(th * 100))}pct"
        idx = np.flatnonzero(m & (e > th))
        if not idx.size:
            out[key] = dict(last_node=None, beyond_window=False, t_over_tc=None)
            continue
        j = int(idx[-1])
        if j == len(t) - 1:
            sT, s0T = ser.both(float(t[j]))
            out[key] = dict(last_node=j, beyond_window=True, t_over_tc=None,
                            last_above_t_over_tc=float(t[j] / tcr),
                            talbot_rel_at_last_node=float(abs(rel(sT, s0T))))
            continue
        sa, s0a = ser.both(float(t[j]))
        sb, s0b = ser.both(float(t[j + 1]))
        ea, eb = abs(rel(sa, s0a)), abs(rel(sb, s0b))
        lo, hi = np.log(t[j]), np.log(t[j + 1])
        ok = ea > th >= eb
        if ok:
            for _ in range(GOLD_IT):
                mid = 0.5 * (lo + hi)
                sm, s0m = ser.both(float(np.exp(mid)))
                if abs(rel(sm, s0m)) > th:
                    lo = mid
                else:
                    hi = mid
        out[key] = dict(last_node=j, beyond_window=False,
                        last_above_t_over_tc=float(t[j] / tcr), first_below_t_over_tc=float(t[j + 1] / tcr),
                        talbot_rel_last_above=float(ea), talbot_rel_first_below=float(eb),
                        talbot_bracket_ok=bool(ok), t_over_tc=float(np.exp(0.5 * (lo + hi)) / tcr))
    return out


# ------------------------------------------------------------------ contour search (bisection in ln S')
def bracket_grid(xs, ys, level):
    for i in range(1, len(xs)):
        y0, y1 = ys[i - 1], ys[i]
        if y0 is not None and y1 is not None and y0 < level <= y1:
            f = (np.log(level) - np.log(y0)) / (np.log(y1) - np.log(y0))
            return float(np.exp(np.log(xs[i - 1]) + f * (np.log(xs[i]) - np.log(xs[i - 1])))), i
    return None, None


class Contour:
    def __init__(self, part, case, kind, rb, limit, level, grid):
        self.part, self.case, self.kind, self.rb, self.limit, self.level = part, case, kind, rb, limit, level
        self.xs = [g["ratio"] for g in grid]
        self.ys = [g["stehfest"][limit]["max_rel"] if g["stehfest"][limit] else None for g in grid]
        self.x_st, self.i = bracket_grid(self.xs, self.ys, level)
        self.pts = {}
        self.lo = self.hi = None
        self.final = None
        self.iters = 0
        if self.x_st is not None:
            self.status = "found"
        elif self.ys[0] is not None and self.ys[0] >= level:
            self.status = "below_grid"
        elif any(y is not None for y in self.ys):
            self.status = "above_grid"
        else:
            self.status = "no_times_above_limit"

    def task(self, x):
        return (self.case, self.kind, self.rb, float(x), ("talbot",), False)

    def initial(self):
        if self.status == "found":
            return [self.xs[self.i - 1], self.xs[self.i]]
        if self.status == "below_grid":
            return [self.xs[0]]
        if self.status == "above_grid":
            return [self.xs[-1]]
        return []

    def update(self):
        """Set lo/hi from the Talbot points; return the next point or None when done."""
        if self.status != "found" or self.final is not None:
            return None
        P = sorted((x, y) for x, y in self.pts.items() if y is not None)
        below = [p for p in P if p[1] < self.level]
        above = [p for p in P if p[1] >= self.level]
        if not above:
            cand = [x for x in self.xs if x > max(self.pts) * (1 + 1e-12)]
            if not cand:
                self.status = "above_grid_talbot"
                return None
            return cand[0]
        if not below:
            cand = [x for x in self.xs if x < min(self.pts) * (1 - 1e-12)]
            if not cand:
                self.status = "below_grid_talbot"
                return None
            return cand[-1]
        self.lo = max([p for p in below if p[0] < min(a[0] for a in above)] or below, key=lambda p: p[0])
        self.hi = min([p for p in above if p[0] > self.lo[0]] or above, key=lambda p: p[0])
        for p in P:
            if abs(p[1] - self.level) <= TOL:
                self.final = p[0]
                return None
        if self.iters >= BIS_MAX:
            self.status = "tolerance_not_reached"
            self.final = float(np.exp(0.5 * (np.log(self.lo[0]) + np.log(self.hi[0]))))
            return None
        self.iters += 1
        return float(np.exp(0.5 * (np.log(self.lo[0]) + np.log(self.hi[0]))))


def run_tasks(pool, tasks, use_cache=True):
    uniq = list(dict.fromkeys(tasks))
    res = dict(zip(uniq, pool.map(eval_point, uniq, [use_cache] * len(uniq))))
    return [res[t] for t in tasks]


def locate(pool, contours, log, use_cache=True):
    pend = {id(c): c.initial() for c in contours}
    rnd = 0
    while any(pend.values()):
        rnd += 1
        tasks = [c.task(x) for c in contours for x in pend[id(c)]]
        t0 = time.time()
        res = run_tasks(pool, tasks, use_cache)
        j = 0
        for c in contours:
            for x in pend[id(c)]:
                r = res[j]["talbot"][c.limit]
                c.pts[float(x)] = r["max_rel"] if r else None
                j += 1
        for c in contours:
            nx = c.update()
            pend[id(c)] = [nx] if nx is not None else []
        log(f"  round {rnd}: {len(set(tasks))} Talbot points in {time.time() - t0:.0f} s, "
            f"open contours {sum(1 for v in pend.values() if v)}")


def contour_record(c, pool_cache):
    rec = dict(part=c.part, case=c.case, rb_kind=c.kind, rb_value=c.rb, limit=c.limit, level=c.level,
               status=c.status, bisection_iterations=c.iters, stehfest_grid_S1_over_S2=c.x_st,
               talbot_points=[dict(S1_over_S2=x, max_rel=y) for x, y in sorted(c.pts.items())])
    if c.x_st is not None:
        rec["stehfest_grid_beta"] = setup(c.case, c.x_st, c.rb, c.kind)["beta"]
    if c.final is not None:
        st = setup(c.case, c.final, c.rb, c.kind)
        p = pool_cache(c.task(c.final))["talbot"][c.limit]
        rec.update(S1_over_S2=st["S1p_over_S2"], S2_over_S2=st["S2p_over_S2"], beta=st["beta"],
                   r_over_B_general=st["r_over_B_general"], r_over_B1=st["r_over_B1"], r_m=st["r"],
                   talbot_max_rel=p["max_rel"], talbot_signed=p["signed"],
                   talbot_t_over_tc_at_max=p["t_over_tc_at_max"],
                   deviation_from_level_abs=p["max_rel"] - c.level,
                   stehfest_max_rel_same_time=p["stehfest_at_same_time"]["max_rel"],
                   rel_diff_s_stehfest_vs_talbot=p["rel_diff_s_stehfest_vs_method"],
                   last_passing=dict(S1_over_S2=c.lo[0], max_rel=c.lo[1]) if c.lo else None,
                   first_violating=dict(S1_over_S2=c.hi[0], max_rel=c.hi[1]) if c.hi else None)
        if c.x_st is not None:
            rec["contour_shift_stehfest_grid_vs_talbot"] = (c.x_st - c.final) / c.final
    else:
        if c.status.startswith("below"):
            x = c.xs[0]
        elif c.status.startswith("above") or c.status == "no_times_above_limit":
            x = c.xs[-1]
        else:
            x = None
        if x is not None:
            st = setup(c.case, x, c.rb, c.kind)
            p = pool_cache(c.task(x))
            pt = p["talbot"][c.limit] if p and p.get("talbot") else None
            rec.update(grid_end_S1_over_S2=x, grid_end_beta=st["beta"], r_over_B_general=st["r_over_B_general"],
                       r_over_B1=st["r_over_B1"], grid_end_max_rel_talbot=pt["max_rel"] if pt else None,
                       grid_end_max_rel_stehfest=(p["stehfest"][c.limit] or {}).get("max_rel"))
    return rec


def free_workers():
    import psutil
    busy = psutil.cpu_percent(interval=3.0) / 100 * psutil.cpu_count()
    n = int(psutil.cpu_count() - round(busy))
    return max(2, min(6, n)), float(busy)


def specs():
    p1, p2 = CFG["part1"], CFG["part2"]
    out = [("part1", p1["case"], "general", rb) for rb in p1["r_over_B_general"]]
    out += [("part1_check", p1["case"], "B1", rb) for rb in p1["r_over_B1_check"]]
    out += [("part2", cs, "general", rb) for cs in p2["cases"] for rb in p2["r_over_B_general"]]
    out += [("part2_check", "e1", "B1", rb) for rb in p2["r_over_B1_check_case_e1"]]
    return out


def make_contours(pool, log):
    scans = {}
    for part, cs, kind, rb in specs():
        if (cs, kind, rb) not in scans:
            scans[(cs, kind, rb)] = list(pool.map(eval_point, [(cs, kind, rb, float(x), (), False) for x in RATIOS]))
    log("stage A (Stehfest scans) done")
    cons = [Contour(part, cs, kind, rb, lim, lev, scans[(cs, kind, rb)])
            for part, cs, kind, rb in specs() for lim in LIMITS for lev in LEVELS]
    return scans, cons


# ------------------------------------------------------------------ main computation
def compute(workers):
    t_start = time.time()
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    h_start = hashes()
    LOG.mkdir(parents=True, exist_ok=True)
    logf = open(LOG / f"{NAME}_progress.txt", "a", encoding="utf-8")

    def log(s):
        line = f"[{time.strftime('%H:%M:%S')}] {s}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    busy = None
    if workers is None:
        workers, busy = free_workers()
    log(f"start {started}, workers {workers} (busy cores at start {busy})")
    # first-chunk timing: one Talbot point near the part 1 r/B = 0.1 contour
    t0 = time.time()
    probe = eval_point(("a", "general", 0.1, float(RATIOS[np.argmin(abs(RATIOS - 0.3))]), ("talbot",), False))
    dt = time.time() - t0
    est_pts = 60 * 10 + 14 + 12
    log(f"first chunk: one Talbot point {dt:.0f} s ({probe['talbot']['n_inversions']} inversions); "
        f"estimate ~{est_pts} points -> {dt * est_pts / workers / 3600:.1f} h with {workers} workers")

    res = {"definitions": CFG["definitions"]}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        scans, contours = make_contours(pool, log)
        locate(pool, contours, log)
        log("stage B (Talbot contours) done")
        res["contours"] = [contour_record(c, eval_point) for c in contours]
        res["scans"] = {f"{cs}|{kind}|{rb}": [dict(S1_over_S2=g["setup"]["S1p_over_S2"],
                                                   S2_over_S2=g["setup"]["S2p_over_S2"], beta=g["setup"]["beta"],
                                                   r_over_B_general=g["setup"]["r_over_B_general"],
                                                   r_over_B1=g["setup"]["r_over_B1"],
                                                   **{f"stehfest_max_rel_{k}": (g["stehfest"][k] or {}).get("max_rel")
                                                      for k in LIMITS})
                                              for g in v] for (cs, kind, rb), v in scans.items()}
        # part 3
        p3c = CFG["part3"]
        tasks3 = [(p3c["case"], "general", rb, float(x), ("talbot",), True)
                  for rb in p3c["r_over_B_general"] for x in p3c["S1_over_S2"]]
        p3 = list(pool.map(eval_point, tasks3))
        log("part 3 done")
        # de Hoog at 4 points per part
        dh_sel = {}
        for part in ("part1", "part2"):
            cand, seen = [], set()
            for r in res["contours"]:
                key = (r["case"], r["rb_value"], round(r.get("S1_over_S2") or 0, 12))
                if r["part"] == part and r.get("S1_over_S2") is not None and key not in seen:
                    seen.add(key)
                    cand.append(r)
            pick = [cand[int(round(i))] for i in np.linspace(0, len(cand) - 1, min(4, len(cand)))]
            dh_sel[part] = [(r["case"], r["rb_kind"], r["rb_value"], r["S1_over_S2"], r["limit"]) for r in pick]
        dh_sel["part3"] = [(p3c["case"], "general", rb, x, p3c["drawdown_limit"])
                           for rb in p3c["r_over_B_general"] for x in (p3c["S1_over_S2"][2], p3c["S1_over_S2"][5])]
        dh_tasks = [(cs, kind, rb, float(x), ("dehoog",), False) for lst in dh_sel.values()
                    for cs, kind, rb, x, _ in lst]
        dh = list(pool.map(eval_point, dh_tasks))
        ta = [eval_point((cs, kind, rb, float(x), ("talbot",), part == "part3"))
              for part, lst in dh_sel.items() for cs, kind, rb, x, _ in lst]
        log("de Hoog done")

    # part 3 records
    rows3 = []
    for d in p3:
        st, T3, sf = d["setup"], d["talbot"]["1mm"], d["stehfest"]["1mm"]
        cr = d["talbot"]["crossings"]
        rows3.append(dict(r_over_B_general=d["rb"], S1_over_S2=st["S1p_over_S2"], S2_over_S2=st["S2p_over_S2"],
                          beta=st["beta"], r_over_B1=st["r_over_B1"], t_c_d=st["tc"][0],
                          max_rel=T3["max_rel"], signed=T3["signed"], t_over_tc_at_max=T3["t_over_tc_at_max"],
                          stehfest_node_max_rel=sf["max_rel"], stehfest_node_t_over_tc=sf["t_over_tc_at_max"],
                          last_5pct=cr["5pct"], last_1pct=cr["1pct"],
                          rel_diff_s_stehfest_vs_talbot=T3["rel_diff_s_stehfest_vs_method"]))
    res["part3_t_over_tc"] = {"limit": p3c["drawdown_limit"], "case": p3c["case"], "rb_kind": "general",
                              "rows": rows3}
    # de Hoog vs Talbot (same refined procedure; compared at the Talbot time of the maximum)
    dhr = []
    k = 0
    for part, lst in dh_sel.items():
        for cs, kind, rb, x, lim in lst:
            a, b = ta[k]["talbot"][lim], dh[k]["dehoog"][lim]
            st = ta[k]["setup"]
            sd, s0d = mp_s(cs, st["Ss"], st["r"], a["t_at_max"], "dehoog")
            dhr.append(dict(part=part, case=cs, rb_kind=kind, rb_value=rb, S1_over_S2=st["S1p_over_S2"], limit=lim,
                            talbot_max_rel=a["max_rel"], dehoog_max_rel=b["max_rel"],
                            max_rel_diff_dehoog_minus_talbot=b["max_rel"] - a["max_rel"],
                            rel_diff_s_dehoog_vs_talbot_same_time=(sd - a["s_at_max"]) / a["s_at_max"],
                            rel_diff_s0_dehoog_vs_talbot_same_time=(s0d - a["s0_at_max"]) / a["s0_at_max"],
                            stehfest_max_rel_same_time=a["stehfest_at_same_time"]["max_rel"]))
            k += 1
    res["dehoog_check"] = dhr

    # epsilon = 0.083 check (t2 parameters exactly, no drawdown limit as in t2 / r10)
    ec = CFG["epsilon_check"]["parameters"]
    CASES["eps"] = dict(T=ec["T_m2_d"], S=ec["S"], Kv=ec["Kv_m_d"], bq=ec["bq_m"], ss2=1.0)
    tc_e = ec["bq_m"][0] ** 2 * ec["Ss_1_m"][0] / ec["Kv_m_d"][0]
    t_e = tc_e * np.logspace(-3, 3, 61)
    s, s0 = stehfest("eps", ec["Ss_1_m"], ec["r_m"], t_e)
    del CASES["eps"]
    e = np.abs(s - s0) / np.abs(s)
    kmax = int(np.argmax(e))
    last = {}
    for th in (0.05, 0.01):
        i = np.flatnonzero(e > th)
        last[f"{int(th * 100)}pct"] = float(t_e[i[-1]] / tc_e) if i.size else None
    mine = dict(max_rel=float(e[kmax]), t_over_tc_at_max=float(t_e[kmax] / tc_e),
                last_t_over_tc_above_5pct=last["5pct"], last_t_over_tc_above_1pct=last["1pct"])
    ref_all = json.loads((ROOT / CFG["epsilon_check"]["reference_file"]).read_text())
    ref = [c["summary"] for c in ref_all["results"]["t2_tc_criterion"]["cases"] if c["summary"]["S_multiplier"] == 10.0][0]
    pairs = dict(max_rel="aquifer2_pumped_max_rel_diff", t_over_tc_at_max="aquifer2_pumped_t_over_tc_at_max",
                 last_t_over_tc_above_5pct="aquifer2_pumped_last_t_over_tc_above_5pct",
                 last_t_over_tc_above_1pct="aquifer2_pumped_last_t_over_tc_above_1pct")
    Bj = float(np.sqrt(ec["T_m2_d"][1] * ec["bq_m"][0] / ec["Kv_m_d"][0]))
    Sp = ec["Ss_1_m"][0] * ec["bq_m"][0]
    res["epsilon_check"] = dict(
        epsilon=Sp / sum(ec["S"]), S1_over_S2=Sp / ec["S"][1], r_over_B_general=ec["r_m"] / (Bj / np.sqrt(2)),
        r_over_B1=ec["r_m"] / Bj, beta=2 * ec["r_m"] / (4 * Bj) * np.sqrt(Sp / ec["S"][1]),
        recomputed=mine, reference={k: ref[v] for k, v in pairs.items()},
        max_rel_difference=max(abs(mine[k] / ref[v] - 1) for k, v in pairs.items()),
        identical_within_tolerance=bool(max(abs(mine[k] / ref[v] - 1) for k, v in pairs.items())
                                        <= CFG["epsilon_check"]["tolerance_rel"]))

    # R1 comparison (by r/B1) against the configured expected values
    ex = CFG["expected_values"]
    cmp_r1 = []
    for c in res["contours"]:
        if c["part"] == "part1_check" and c["limit"] == "1mm":
            tab = ex["r1_case_a_5pct_by_r_over_B1"] if c["level"] == 0.05 else ex["r1_case_a_1pct_by_r_over_B1"]
            refv = tab.get(f"{c['rb_value']:g}")
            mine_v = c.get("S1_over_S2")
            cmp_r1.append(dict(case="a", r_over_B1=c["rb_value"], level=c["level"], r11_S1_over_S2=mine_v,
                               r11_beta=c.get("beta"), expected=refv, status=c["status"],
                               grid_end_max_rel_talbot=c.get("grid_end_max_rel_talbot"),
                               rel_diff=((mine_v - refv) / refv) if isinstance(refv, float) and mine_v else None))
        if c["part"] == "part2_check" and c["limit"] == "1mm" and c["level"] == 0.05:
            refe = ex["r1_case_e_5pct_r_over_B1_0.1"]
            cmp_r1.append(dict(case="e1", r_over_B1=c["rb_value"], level=0.05, r11_S1_over_S2=c.get("S1_over_S2"),
                               r11_beta=c.get("beta"), expected=refe["S_prime_over_S2"], expected_beta=refe["beta"],
                               status=c["status"],
                               rel_diff=(c["S1_over_S2"] - refe["S_prime_over_S2"]) / refe["S_prime_over_S2"]
                               if c.get("S1_over_S2") else None))
    res["r1_comparison"] = cmp_r1

    # part 2 table and rejection test
    p2 = []
    rbs2 = CFG["part2"]["r_over_B_general"]
    for lim in LIMITS:
        for lev in LEVELS:
            for rb in rbs2:
                row = dict(limit=lim, level=lev, r_over_B_general=rb)
                for cs in ["a"] + CFG["part2"]["cases"]:
                    part = "part1" if cs == "a" else "part2"
                    m = [c for c in res["contours"] if c["part"] == part and c["case"] == cs and c["rb_value"] == rb
                         and c["limit"] == lim and c["level"] == lev]
                    c = m[0] if m else {}
                    for kk in ("beta", "S1_over_S2", "S2_over_S2", "r_over_B1", "status"):
                        row[f"{cs}_{kk}"] = c.get(kk)
                for cs in CFG["part2"]["cases"]:
                    row[f"{cs}_vs_a_beta_rel"] = ((row[f"{cs}_beta"] - row["a_beta"]) / row["a_beta"]
                                                  if row[f"{cs}_beta"] and row["a_beta"] else None)
                p2.append(row)
    res["part2_table"] = p2
    rt = CFG["part2"]["rejection_test"]
    fail = [r for r in p2 if r["level"] == rt["level"] and any(
        r[f"{cs}_vs_a_beta_rel"] is not None and abs(r[f"{cs}_vs_a_beta_rel"]) > rt["max_abs_rel_beta_difference"]
        for cs in CFG["part2"]["cases"])]
    vals = [abs(r[f"{cs}_vs_a_beta_rel"]) for r in p2 if r["level"] == rt["level"] for cs in CFG["part2"]["cases"]
            if r[f"{cs}_vs_a_beta_rel"] is not None]
    res["part2_rejection_test"] = dict(
        criterion=f"|beta(e) - beta(a)| / beta(a) > {rt['max_abs_rel_beta_difference']} for the 5% contour",
        max_abs_rel_beta_difference=max(vals) if vals else None, failing_rows=fail,
        verdict_by_limit={lim: (rt["statement_if_failed"] if any(r["limit"] == lim for r in fail) else "not rejected")
                          for lim in LIMITS})
    # inversion summary
    sh = [abs(c["contour_shift_stehfest_grid_vs_talbot"]) for c in res["contours"]
          if c.get("contour_shift_stehfest_grid_vs_talbot") is not None]
    dev = [abs(c["deviation_from_level_abs"]) for c in res["contours"] if c.get("deviation_from_level_abs") is not None]
    dss = [abs(c["rel_diff_s_stehfest_vs_talbot"]) for c in res["contours"] if c.get("rel_diff_s_stehfest_vs_talbot") is not None]
    res["inversion_summary"] = dict(
        n_contours=len(res["contours"]),
        n_contours_talbot_confirmed=sum(1 for c in res["contours"] if c.get("talbot_max_rel") is not None),
        max_deviation_from_level_abs=max(dev) if dev else None,
        max_contour_shift_stehfest_grid_vs_talbot=max(sh) if sh else None,
        max_rel_diff_s_stehfest_vs_talbot_at_contours=max(dss) if dss else None,
        max_abs_max_rel_diff_dehoog_minus_talbot=max(abs(d["max_rel_diff_dehoog_minus_talbot"]) for d in dhr),
        max_abs_rel_diff_s_dehoog_vs_talbot=max(abs(d["rel_diff_s_dehoog_vs_talbot_same_time"]) for d in dhr))

    h_end = hashes()
    rows = [dict(table="contour", **{k: v for k, v in c.items() if k not in ("talbot_points",)}) for c in res["contours"]]
    rows += [dict(table="part3_t_over_tc", **{k: (json.dumps(v) if isinstance(v, dict) else v) for k, v in r.items()})
             for r in rows3]
    meta = dict(config=CFG, config_file="configs/r11_h1_contours.json", git=git_commit(), started=started,
                hashes_start=h_start, hashes_end=h_end, hashes_equal=h_start == h_end,
                run_valid=h_start == h_end, workers=workers, busy_cores_at_start=busy,
                seed=CFG["reproducibility"]["seed"], first_chunk_seconds=dt)
    C.save(NAME, res, meta, t_start, rows=rows)
    log(f"saved, hashes equal: {h_start == h_end}")


# ------------------------------------------------------------------ reproducibility on a seed-selected subset
def repro(workers):
    t_start = time.time()
    h_start = hashes()
    main = C.load(NAME)
    rng = np.random.default_rng(CFG["reproducibility"]["seed"])
    cand = [i for i, c in enumerate(main["results"]["contours"]) if c.get("S1_over_S2") is not None]
    pick = sorted(rng.choice(cand, size=min(CFG["reproducibility"]["subset_size"], len(cand)), replace=False).tolist())
    with ProcessPoolExecutor(max_workers=workers or 4) as pool:
        scans, contours = make_contours(pool, print)
        sel = []
        for i in pick:
            c0 = main["results"]["contours"][i]
            m = [c for c in contours if (c.part, c.case, c.kind, c.rb, c.limit, c.level) ==
                 (c0["part"], c0["case"], c0["rb_kind"], c0["rb_value"], c0["limit"], c0["level"])]
            sel.append(m[0])
        locate(pool, sel, print, use_cache=False)
    out = []
    for i, c in zip(pick, sel):
        c0 = main["results"]["contours"][i]
        r = contour_record(c, lambda tk: eval_point(tk, use_cache=False))
        d = {k: abs(r[k] - c0[k]) / max(abs(c0[k]), 1e-300) for k in ("S1_over_S2", "beta", "talbot_max_rel")}
        out.append(dict(index=i, part=c0["part"], case=c0["case"], rb_value=c0["rb_value"], limit=c0["limit"],
                        level=c0["level"], first=c0["S1_over_S2"], second=r["S1_over_S2"], rel_differences=d))
    mx = max(max(o["rel_differences"].values()) for o in out)
    C.save(NAME + "_repro", dict(subset=out, max_rel_difference=mx, passed=mx < 1e-12),
           dict(config=CFG, git=git_commit(), hashes_start=h_start, hashes_end=hashes(),
                hashes_equal=h_start == hashes(), seed=CFG["reproducibility"]["seed"], cache_used=False),
           t_start)
    print("repro max rel difference", mx)


# ------------------------------------------------------------------ figure (from the JSON only)
def plot():
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mt
    sys.path.insert(0, str(ROOT / "tools"))
    import q1_style as U
    import rstyle as Rs
    jf = C.OUT / f"{NAME}.json"
    d = json.loads(jf.read_text())["results"]
    U.apply_style()
    fig, axs = plt.subplots(2, 2, figsize=(U.W2, 4.9))
    cont = d["contours"]
    csv_rows = []

    def logaxes(ax):
        ax.set_xscale("log"); ax.set_yscale("log")
        for a in (ax.xaxis, ax.yaxis):
            a.set_major_locator(mt.LogLocator(base=10, numticks=12))
            a.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
            a.set_minor_formatter(mt.NullFormatter())

    def get(part, case, lim, lev):
        return sorted([c for c in cont if c["part"] == part and c["case"] == case and c["limit"] == lim
                       and c["level"] == lev and c.get("S1_over_S2") is not None], key=lambda c: c["rb_value"])

    ax = axs[0, 0]
    for i, (lim, lev, lab) in enumerate((("1mm", 0.05, "5%, limit 1 mm"), ("1mm", 0.01, "1%, limit 1 mm"),
                                         ("1cm", 0.05, "5%, limit 1 cm"))):
        p = get("part1", "a", lim, lev)
        x, y = [c["S1_over_S2"] for c in p], [c["rb_value"] for c in p]
        ax.plot(x, y, label=lab, **Rs.series(i))
        csv_rows += [dict(panel="a", series=lab, x_S1_over_S2=a, y_r_over_B_general=b) for a, b in zip(x, y)]
    logaxes(ax); ax.set_xlim(1e-3, 1e2)
    ax.set_xlabel(r"$S'_1/S_2$ $(=S'_2/S_2)$"); ax.set_ylabel(r"general $r/B$")
    ax.set_title("Equal aquitards (case a): contours", loc="left")
    ax.legend(loc="upper right")
    U.panel_letter(ax, "(a)")

    ax = axs[0, 1]
    for i, (part, cs, lab) in zip((0, 3, 4), (("part1", "a", "a, equal"), ("part2", "e1", "e1, R1 variant e"),
                                              ("part2", "e2", "e2, reversed"))):
        p = [c for c in get(part, cs, "1mm", 0.05) if c["rb_value"] <= 0.3]
        x, y = [c["rb_value"] for c in p], [c["beta"] for c in p]
        ax.plot(x, y, label=lab, **Rs.series(i))
        csv_rows += [dict(panel="b", series=lab, x_r_over_B_general=a, y_beta=b) for a, b in zip(x, y)]
    logaxes(ax)
    ax.set_xlabel(r"general $r/B$"); ax.set_ylabel(r"$\beta$ at the 5% contour")
    ax.set_title("Unequal aquitards, limit 1 mm", loc="left")
    ax.legend(loc="upper left")
    U.panel_letter(ax, "(b)")

    rows = d["part3_t_over_tc"]["rows"]
    rbs = sorted(set(r["r_over_B_general"] for r in rows))
    for j, ax in enumerate((axs[1, 0], axs[1, 1])):
        for i, rb in zip((5, 7), rbs):
            p = [r for r in rows if r["r_over_B_general"] == rb]
            x = [r["S1_over_S2"] for r in p]
            if j == 0:
                y = [100 * r["max_rel"] for r in p]
            else:
                y = [(1e3 if r["last_5pct"].get("beyond_window") else (r["last_5pct"].get("t_over_tc") or np.nan))
                     for r in p]
            ax.plot(x, y, label=f"general $r/B$ = {rb:g}", **Rs.series(i))
            csv_rows += [dict(panel="cd"[j], series=f"r/B={rb:g}", x_S1_over_S2=a, y=b) for a, b in zip(x, y)]
        logaxes(ax); ax.set_xlim(7e-3, 14)
        ax.set_xlabel(r"$S'_1/S_2$ $(=S'_2/S_2)$")
        if j == 0:
            ax.set_ylabel(r"max $|s-s_0|/s$, %")
            ax.set_title("Maximum difference, limit 1 mm", loc="left")
            for lvl in (5, 1):
                ax.axhline(lvl, color=U.GREY_COLOUR, lw=0.7, ls=":", zorder=0)
                ax.text(0.02, lvl * 1.08, f"{lvl}%", fontsize=7.5, color=U.TEXT2_COLOUR, transform=ax.get_yaxis_transform())
            ax.legend(loc="lower right")
        else:
            ax.set_ylabel(r"last $t/t_c$ with difference > 5%")
            ax.set_title("End of the 5% period, limit 1 mm", loc="left")
            ax.axhline(1e3, color=U.GREY_COLOUR, lw=0.7, ls=":", zorder=0)
            ax.text(0.98, 1e3 * 0.62, "window end (> 1000 shown at 1000)", fontsize=7.5, color=U.TEXT2_COLOUR,
                    ha="right", transform=ax.get_yaxis_transform())
            ax.legend(loc="upper left")
        U.panel_letter(ax, "(c)" if j == 0 else "(d)")
    png = C.FIG / "r11_contours.png"
    U.save_figure(fig, str(png))
    csvf = CSVDIR / "r11_contours.csv"
    keys = []
    for r in csv_rows:
        keys += [k for k in r if k not in keys]
    with open(csvf, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(csv_rows)
    (C.FIG / "r11_contours_sources.json").write_text(json.dumps(dict(
        figure="results/revision/fig/r11_contours.png", source_json=f"results/revision/{NAME}.json",
        source_sha256=sha256(jf), data_csv="results_csv/r11_contours.csv", git=git_commit()), indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot-only", action="store_true")
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--workers", type=int, default=None)
    a = ap.parse_args()
    if a.repro:
        repro(a.workers)
    elif not a.plot_only:
        compute(a.workers)
        plot()
    else:
        plot()
