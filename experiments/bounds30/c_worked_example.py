"""C: the worked example of Section 4.4 computed completely (configs/bounds30.json C).

Q = 2000 m3/d, T = 400 m2/d, S = 5e-4; aquitard above the aquifer b' = 10 m, K' = 1e-4 m/d, S'_s = 1e-4 1/m
(t_c = 100 d); outer face of the aquitard at constant head or closed. U = Q/(4 pi T).
Sublayers: 25 and 60 equal sublayers and the column of 16 refined ones (delta1 = 0.25 m, rho = 1.30 by (29)),
error s_M - s exact in time (experiments/bounds/core.py: Laplace, fixed Talbot 28 nodes, check 24).
Steps: (51; 1.04) up to 365 d (refresh steps) and 51 equal steps, then tau_k = 0.04 t_{k-1} (last step shortened);
error s^tau(t_n) - s(t_n) with the exact aquitard, s^tau(t_n) = E[s(X)], X = sum tau_k Z_k (Z_k exponential):
s^tau(t_n) = (1/pi) int_0^inf Re[R_n(p) s_bar(p)] d omega on Re p = 1/t_n, R_n(p) = prod 1/(1 - p tau_k),
Gauss-Legendre in u = omega t_n; checked with twice the nodes and against psi(n) - ln n for the kernel -ln(p)/p.
r: 61 points from 0.1 to 10 000 m (log) and r -> 0 (core r0: -ln(lambda) in place of 2 K0, differences only).
t: 61 points from 1 to 365 d (log) and every step end of both sequences in [1, 365].
Usage: python experiments/bounds30/c_worked_example.py [--repro]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common30 as K  # noqa: E402
import numpy as np  # noqa: E402
import scipy.special as sps  # noqa: E402

BOUNDS = K.ROOT / "experiments" / "bounds"
sys.path.insert(0, str(BOUNDS))
import core  # noqa: E402

assert Path(core.__file__).resolve().parent == BOUNDS, core.__file__
X = K.X
NAME = "c_worked_example"
P = K.CFG["C"]
PR = P["problem"]
Q, T, S = PR["Q_m3_d"], PR["T_m2_d"], PR["S"]
AQ = PR["aquitard"]
BP, KP, SS = AQ["b_m"], AQ["K_m_d"], AQ["Ss_1_m"]
G = KP / BP
TC = BP * BP * SS / KP
U = Q / (4 * math.pi * T)
TOL = 0.01
TMIN, TEND = PR["t_min_d"], PR["t_end_d"]
N_MAIN, N_CHECK = P["inversion"]["talbot_nodes"], P["inversion"]["check_nodes"]
C_COMPUTED, C_PROVED = 0.0613, 0.352       # constants of rule (27) given in the text (Table 1), for the counts only
D1, RHO = 0.25, 1.30                        # rounded values of rule (30) given in the worked example
GL_PANELS, GL_NODES, U_MAX = 100, 16, 400.0


# ------------------------------------------------------------------ steps and columns
def steps_219():
    return X.steps(TMIN, TEND, 51, 1.04, [TEND])


def steps_202():
    taus = [TMIN / 51] * 51
    t = TMIN
    while t < TEND * (1 - 1e-12):
        tau = min(0.04 * t, TEND - t)
        taus.append(tau)
        t += tau
        if abs(t - TEND) < 1e-9 * TEND:
            t = TEND
    return np.array(taus)


def refined_column():
    """(29): first sublayer D1 at each face, ratio RHO up to the middle, all reduced by a common factor to b'."""
    m_half = math.ceil(math.log(1 + (RHO - 1) * BP / (2 * D1)) / math.log(RHO))
    half = D1 * RHO ** np.arange(m_half)
    half = half / half.sum() * (BP / 2)
    d = np.concatenate([half, half[::-1]])
    return d, 2 * m_half


def counts():
    d, m = refined_column()
    m30 = len(X.graded_fracs([BP], [KP], [SS], TOL, TMIN))
    return {"M_equal_computed_C": int(math.ceil(math.sqrt(C_COMPUTED * TC / (TOL * TMIN)))),
            "M_equal_proved_C": int(math.ceil(math.sqrt(C_PROVED * TC / (TOL * TMIN)))),
            "M_refined": m, "M_refined_unrounded_factors_graded_fracs": m30,
            "refined_thicknesses_m": d.tolist(), "refined_first_m": float(d[0]),
            "steps_219": int(len(steps_219())), "steps_202": int(len(steps_202()))}


def system(face, r, t, column=None):
    """One aquifer, aquitard on top; one point per (r, t)."""
    n = len(r)
    if column is None:
        sp = dict(kind="uniform", G=np.full(n, G), tc=np.full(n, TC))
    else:
        d = np.asarray(column, float)
        C = len(d)
        sp = dict(kind="cells", k=np.tile(KP / d, (n, 1)), eps=np.tile(d * d * SS / KP, (n, 1)), n=np.full(n, C),
                  mk=np.full((n, 1), G), meps=np.full((n, 1), TC), nm=np.ones(n, int), tc=TC)
    sy = core.System(np.full((n, 1), T), np.full((n, 1), S), np.zeros(n, int), np.asarray(r, float), [(("top", face), sp)])
    sy.t = np.asarray(t, float)
    return sy


def hbar(sy, p, r0):
    """s_bar(p)/U for the points of sy (one aquifer): (npts, nn)."""
    ex = [core.ports_of(s, p, "exact") for _, s in sy.aq]
    B, _ = core.assemble(sy, p, ex)
    ed = core.eig_data(sy, B, r0)
    return core.H_of(sy, ed)[..., 0] / p


def talbot_s(sy, n, r0):
    """s(t)/U by fixed Talbot (r0: -ln(lambda) kernel, defined up to a time-independent constant)."""
    return core.invert(lambda p: hbar(sy, p, r0), sy.t, n)


# ------------------------------------------------------------------ s^tau(t_n) = E[s(X)]
def gl_nodes(panels=GL_PANELS, nodes=GL_NODES, umax=U_MAX):
    x, w = np.polynomial.legendre.leggauss(nodes)
    e = np.linspace(0.0, umax, panels + 1)
    a, b = e[:-1, None], e[1:, None]
    return ((b - a) / 2 * x[None, :] + (a + b) / 2).ravel(), ((b - a) / 2 * w[None, :]).ravel()


def euler_value(taus, n, F, nodes):
    """(1/pi) int_0^inf Re[R_n(p) F(p)] d omega, p = (1 + i u)/t_n, omega = u/t_n; F(p) -> (npts, nn)."""
    tau = np.asarray(taus, float)[:n]
    tn = float(tau.sum())
    u, w = nodes
    p = (1.0 + 1j * u) / tn
    logR = -np.sum(np.log1p(-p[None, :] * tau[:, None]), axis=0)
    Fp = F(p[None, :])
    return np.real(np.exp(logR)[None, :] * Fp) @ w / (math.pi * tn)


def theis_check(nodes):
    """Kernel -ln(p)/p (s = ln t + gamma), equal steps: s^tau(t_n) - s(t_n) = psi(n) - ln n."""
    out = []
    for n in (5, 10, 51, 101, 219):            # n <= 2: R_n decays too slowly for u_max = 400 (not used below)
        taus = np.full(n, 1.0 / n)
        v = euler_value(taus, n, lambda p: -np.log(p) / p, nodes)[0]
        exact = math.log(1.0 / n) + float(sps.digamma(n)) + np.euler_gamma
        out.append({"n": n, "computed": float(v - np.euler_gamma), "psi_n_minus_ln_n": exact - np.euler_gamma,
                    "difference": float(v - exact)})
    return {"rows": out, "largest_abs_difference": max(abs(o["difference"]) for o in out)}


def step_errors(face, r, taus, nodes_list):
    """e_tau(r, t_n)/U at every step end t_n >= t_min; r0 = True row (r -> 0) included as index 0."""
    te = np.cumsum(taus)
    ns = [i + 1 for i in range(len(taus)) if te[i] >= TMIN * (1 - 1e-12)]
    rr = np.asarray(r, float)
    res = {}
    for tag, r0, rv in (("r0", True, np.ones(1)), ("r", False, rr)):
        sy_t = system(face, np.repeat(rv, len(ns)), np.tile(te[np.array(ns) - 1], len(rv)))
        s_ex = {nn: talbot_s(sy_t, nn, r0).reshape(len(rv), len(ns)) for nn in (N_MAIN, N_CHECK)}
        ev = []
        for nodes in nodes_list:
            sy1 = system(face, rv, np.ones(len(rv)))
            vals = np.array([euler_value(taus, n, lambda p: hbar(sy1, np.broadcast_to(p, (len(rv), p.shape[1])), r0), nodes)
                             for n in ns]).T            # (nr, nt)
            ev.append(vals)
        res[tag] = {"e": ev[0] - s_ex[N_MAIN], "e_check_nodes": ev[1] - s_ex[N_MAIN], "e_check_talbot": ev[0] - s_ex[N_CHECK]}
    t_out = te[np.array(ns) - 1]
    e = np.vstack([res["r0"]["e"], res["r"]["e"]])
    dq = float(np.max(np.abs(np.vstack([res["r0"]["e_check_nodes"], res["r"]["e_check_nodes"]]) - e)))
    dt = float(np.max(np.abs(np.vstack([res["r0"]["e_check_talbot"], res["r"]["e_check_talbot"]]) - e)))
    return e, t_out, {"max_abs_diff_twice_nodes_over_U": dq, "max_abs_diff_talbot_24_over_U": dt}


def sublayer_errors(face, r, t):
    """e_M(r, t)/U for M25, M60, G16; rows: r0 then r; returns dict name -> (nr+1, nt) and check differences."""
    rr = np.asarray(r, float)
    out, chk = {}, {}
    d, _ = refined_column()
    for n in (N_MAIN, N_CHECK):
        for tag, r0, rv in (("r0", True, np.ones(1)), ("r", False, rr)):
            sy = system(face, np.repeat(rv, len(t)), np.tile(t, len(rv)))
            ev = core.evaluate(sy, n, Ms=[25, 60], t=sy.t, r0=r0)["e"]     # (2, npts, 1)
            syc = system(face, np.repeat(rv, len(t)), np.tile(t, len(rv)), column=d)
            eg = core.evaluate(syc, n, discrete=True, t=syc.t, r0=r0)["e"]  # (1, npts, 1)
            for nm, arr in (("M25", ev[0, :, 0]), ("M60", ev[1, :, 0]), ("G16", eg[0, :, 0])):
                out.setdefault(n, {}).setdefault(nm, []).append(arr.reshape(len(rv), len(t)))
    res = {nm: np.vstack(out[N_MAIN][nm]) for nm in ("M25", "M60", "G16")}
    for nm in res:
        chk[nm] = float(np.max(np.abs(res[nm] - np.vstack(out[N_CHECK][nm]))))
    return res, chk


def largest(e, r_lab, t, mask=None):
    a = np.abs(e) if mask is None else np.where(mask, np.abs(e), -1.0)
    i, j = np.unravel_index(int(np.argmax(a)), a.shape)
    v = float(e[i, j])
    return {"mm": 1000 * U * v, "abs_mm": 1000 * U * abs(v), "pct_U": 100 * v, "r_m": r_lab[i], "t_d": float(t[j])}


def main(repro=False):
    run = K.Run(__file__, NAME, extra=[Path(core.__file__)], repro=repro)
    rc = P["r_m"]
    r = np.logspace(math.log10(rc["from"]), math.log10(rc["to"]), rc["n_log"])
    r_lab = ["r->0"] + [float(v) for v in r]
    tc_ = P["t_d"]
    t_log = np.logspace(math.log10(tc_["from"]), math.log10(tc_["to"]), tc_["n_log"])
    seqs = {"S219": steps_219(), "S202": steps_202()}
    ends = np.concatenate([np.cumsum(v) for v in seqs.values()])
    t_all = np.unique(np.round(np.concatenate([t_log, ends[ends >= TMIN * (1 - 1e-12)]]), 12))
    nodes = gl_nodes()
    nodes2 = gl_nodes(panels=2 * GL_PANELS)
    cnt = counts()
    res = {"U_m": U, "t_c_d": TC, "G_1_d": G, "counts": cnt, "expected_counts": P["expected_counts"],
           "counts_equal_expected": {k: cnt[k] == v for k, v in P["expected_counts"].items()},
           "quadrature": {"panels": GL_PANELS, "nodes_per_panel": GL_NODES, "u_max": U_MAX},
           "theis_check": theis_check(nodes), "theis_check_twice_nodes": theis_check(nodes2),
           "faces": {}}
    run.log(f"counts {cnt['M_equal_computed_C']}, {cnt['M_equal_proved_C']}, {cnt['M_refined']}, steps "
            f"{cnt['steps_219']}, {cnt['steps_202']}; Theis check {res['theis_check']['largest_abs_difference']:.2e}")
    lim6, lim7 = K.TH["S6"]["limit_mm"], K.TH["S7"]["limit_mm"]
    rows = []
    for face in P["outer_face"]:
        fk = "const" if face == "constant head" else "closed"
        es, chk = sublayer_errors(fk, r, t_all)
        out = {"sublayers": {}, "steps": {}, "sums": {}, "checks": {"sublayers_talbot_24_over_U": chk}}
        for nm, e in es.items():
            out["sublayers"][nm] = largest(e, r_lab, t_all)
        for sn, taus in seqs.items():
            e, t_out, c = step_errors(fk, r, taus, [nodes, nodes2])
            out["steps"][sn] = largest(e, r_lab, t_out)
            out["steps"][sn]["n_steps"] = int(len(taus))
            out["checks"][f"steps_{sn}"] = c
            idx = np.array([int(np.argmin(np.abs(t_all - x))) for x in t_out])   # t_all is rounded to 12 decimals
            assert np.allclose(t_all[idx], t_out, rtol=1e-10, atol=0)
            for nm, em in es.items():
                tot = np.abs(em[:, idx]) + np.abs(e)
                i, j = np.unravel_index(int(np.argmax(tot)), tot.shape)
                out["sums"][f"{nm}+{sn}"] = {"mm": 1000 * U * float(tot[i, j]), "pct_U": 100 * float(tot[i, j]),
                                             "r_m": r_lab[i], "t_d": float(t_out[j]),
                                             "sublayer_mm": 1000 * U * float(em[i, idx[j]]), "steps_mm": 1000 * U * float(e[i, j])}
        each = [v["abs_mm"] for v in out["sublayers"].values()] + [v["abs_mm"] for v in out["steps"].values()]
        sums = [v["mm"] for v in out["sums"].values()]
        out["S6"] = {"largest_mm": max(each), "limit_mm": lim6, "passed": max(each) <= lim6}
        out["S7"] = {"largest_mm": max(sums), "limit_mm": lim7, "passed": max(sums) <= lim7}
        res["faces"][fk] = out
        for nm, v in list(out["sublayers"].items()) + list(out["steps"].items()):
            rows.append({"outer_face": fk, "item": nm, "error_mm": v["mm"], "error_pct_U": v["pct_U"], "r_m": v["r_m"],
                         "t_d": v["t_d"], "expected_mm": P["expected_mm"].get(nm if nm in ("M25", "M60") else "steps")})
        for nm, v in out["sums"].items():
            rows.append({"outer_face": fk, "item": f"sum {nm}", "error_mm": v["mm"], "error_pct_U": v["pct_U"],
                         "r_m": v["r_m"], "t_d": v["t_d"], "expected_mm": None})
        run.log(f"{fk}: sublayers {[round(v['mm'], 3) for v in out['sublayers'].values()]} mm, steps "
                f"{[round(v['mm'], 3) for v in out['steps'].values()]} mm, largest sum {max(sums):.3f} mm; checks {out['checks']}")
    res["S6"] = {"largest_mm": max(v["S6"]["largest_mm"] for v in res["faces"].values()), "limit_mm": lim6}
    res["S6"]["passed"] = res["S6"]["largest_mm"] <= lim6
    res["S7"] = {"largest_mm": max(v["S7"]["largest_mm"] for v in res["faces"].values()), "limit_mm": lim7}
    res["S7"]["passed"] = res["S7"]["largest_mm"] <= lim7
    res["expected_mm"] = P["expected_mm"]
    run.save(res, rows=rows, workers_used=1, csv_name="worked_example_repro.csv" if repro else "worked_example.csv")


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
