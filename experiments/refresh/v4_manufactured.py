"""v4 (new) and v4b: the full problem (water table, evaporation, two aquitards with storage) against a chosen exact
solution (method of manufactured solutions), configs/refresh.json runs.v4_manufactured and runs.v4b_dirichlet.

h_k = H + g_k(x, y) a(t), a = exp(-lambda t); inside aquitard j (between aquifers j and j+1, zeta downward)
u_j = H + a [g_j sin th_j (b'_j - zeta) + g_{j+1} sin th_j zeta] / sin th_j b'_j, th_j = sqrt(lambda S's_j / K'_j).
Sources (derivatives written analytically below, checked with mpmath at 20 random points):
  W     = Sy dh1/dt - div(K1 h1 grad h1) + E(h1) + q+_1
  Q2/A  = div(T2 grad h2) + q-_1 - q+_2 - S2 dh2/dt
  Q3/A  = div(T3 grad h3) + q-_2 - S3 dh3/dt
v4: all boundaries closed. v4b: g_k + l_k (2x/L - 1), the two edge columns of all three aquifers are fixed-head cells
whose value before every step is the exact solution at the column CENTRE at the end of the step (y.hfix).
Error measures (defined before the runs): head = rms over all cells of the three aquifers (v4b: over the free cells;
the fixed columns carry no error by construction; all-cell value stored too), aquitard head = rms over all sublayer
nodes of both aquitards, flux = downward flux at the bottom face of aquitard 1, q = 2K'/delta (u_M - h_2).
R (P2b) per aquifer = rms of (4 ebar_fine - e_coarse)/3, ebar = 2 x 2 mean of the signed fine-grid error.
Usage: python experiments/refresh/v4_manufactured.py [--repro]
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402
import multiaquifer as m1  # noqa: E402
from multiaquifer import fv_solver as Ymod  # noqa: E402

NAME = "v4_manufactured"
P = C.CFG["runs"]["v4_manufactured"]
PB = C.CFG["runs"]["v4b_dirichlet"]
L, H, LAM = P["L_m"], P["H_m"], P["lambda_1_d"]
KK = np.pi / L
TRUE = dict(Sy=P["Sy"], S2=P["S2"], S3=P["S3"], T3=P["T3"], zg=P["z_ground_m"], Delta=P["Delta_m"], E0=P["E0"],
            nE=P["nE"], b1=P["bq_m"][0], b2=P["bq_m"][1], Ss1=P["Ss"][0], Ss2=P["Ss"][1])
LIN_B = [0.6, 0.5, 0.4]          # runs.v4b_dirichlet.g_added: l_k (2x/L - 1)
STAGES = [tuple(s) for s in P["stages_n_M_tau"]]
T_END = P["t_end_d"]
SEED = 20261224


# ----------------------------------------------------------------- coefficient fields (true values)
def K1f(x, y):
    return 10.0 * np.exp(0.5 * np.sin(2 * KK * x) * np.cos(KK * y))


def T2f(x, y):
    return 50.0 * np.exp(0.4 * np.cos(2 * KK * x) * np.sin(KK * y))


def Kv1f(x, y):
    return 2e-3 * (1 + 0.5 * np.sin(KK * x))


def Kv2f(x, y):
    return 3e-3 * (1 + 0.5 * np.cos(KK * y))


def g_parts(x, y, lin):
    """g_k, dg_k/dx, dg_k/dy, laplacian g_k (analytic)."""
    X, Y = KK * x, KK * y
    sX, cX, sY, cY = np.sin(X), np.cos(X), np.sin(Y), np.cos(Y)
    s2X, c2X, s2Y, c2Y = np.sin(2 * X), np.cos(2 * X), np.sin(2 * Y), np.cos(2 * Y)
    c1 = 1.5 * cX * cY
    c2 = c2X * cY
    c3 = 0.8 * cX * c2Y
    lx = [l * (2 * x / L - 1) for l in lin]
    g = [c1 + lx[0], c2 + lx[1], c3 + lx[2]]
    gx = [-1.5 * KK * sX * cY + 2 * lin[0] / L, -2 * KK * s2X * cY + 2 * lin[1] / L,
          -0.8 * KK * sX * c2Y + 2 * lin[2] / L]
    gy = [-1.5 * KK * cX * sY, -KK * c2X * sY, -1.6 * KK * cX * s2Y]
    lap = [-2 * KK ** 2 * c1, -5 * KK ** 2 * c2, -5 * KK ** 2 * c3]
    return g, gx, gy, lap


def aquitard(j, g, x, y, a, Kv=None):
    """theta, sin, cos, q_top, q_bot of aquitard j (0, 1) at (x, y)."""
    Ss = TRUE["Ss1"] if j == 0 else TRUE["Ss2"]
    b = TRUE["b1"] if j == 0 else TRUE["b2"]
    Kv = (Kv1f(x, y) if j == 0 else Kv2f(x, y)) if Kv is None else Kv
    th = np.sqrt(LAM * Ss / Kv)
    sb, cb = np.sin(th * b), np.cos(th * b)
    qt = Kv * th * a * (g[j] * cb - g[j + 1]) / sb
    qb = Kv * th * a * (g[j] - g[j + 1] * cb) / sb
    return th, sb, b, qt, qb


def u_exact(j, zeta, g, x, y, a):
    th, sb, b, _, _ = aquitard(j, g, x, y, a)
    return H + a * (g[j] * np.sin(th * (b - zeta)) + g[j + 1] * np.sin(th * zeta)) / sb


def evap(h1, E0, zg, Delta, nE):
    xx = np.clip(1.0 - (zg - h1) / Delta, 0.0, 1.0)
    return E0 * xx ** nE


def sources(x, y, t, lin, parts=False):
    """W, Q2/A, Q3/A (true coefficients)."""
    a = np.exp(-LAM * t)
    g, gx, gy, lap = g_parts(x, y, lin)
    X, Y = KK * x, KK * y
    K1 = K1f(x, y)
    phx = KK * np.cos(2 * X) * np.cos(Y)                 # d/dx of 0.5 sin(2X) cos(Y)
    phy = -0.5 * KK * np.sin(2 * X) * np.sin(Y)
    T2 = T2f(x, y)
    psx = -0.8 * KK * np.sin(2 * X) * np.sin(Y)          # d/dx of 0.4 cos(2X) sin(Y)
    psy = 0.4 * KK * np.cos(2 * X) * np.cos(Y)
    h1 = H + a * g[0]
    div1 = a * h1 * K1 * (phx * gx[0] + phy * gy[0]) + K1 * a ** 2 * (gx[0] ** 2 + gy[0] ** 2) + K1 * h1 * a * lap[0]
    div2 = a * T2 * (psx * gx[1] + psy * gy[1] + lap[1])
    div3 = a * TRUE["T3"] * lap[2]
    E = evap(h1, TRUE["E0"], TRUE["zg"], TRUE["Delta"], TRUE["nE"])
    _, _, _, qt1, qb1 = aquitard(0, g, x, y, a)
    _, _, _, qt2, qb2 = aquitard(1, g, x, y, a)
    W = TRUE["Sy"] * (-LAM * a * g[0]) - div1 + E + qt1
    Q2A = div2 + qb1 - qt2 + TRUE["S2"] * LAM * a * g[1]
    Q3A = div3 + qb2 + TRUE["S3"] * LAM * a * g[2]
    if parts:
        return dict(W=W, Q2A=Q2A, Q3A=Q3A, qt1=qt1, qb1=qb1, qt2=qt2, qb2=qb2,
                    terms_W=[TRUE["Sy"] * LAM * a * g[0], div1, E, qt1], terms_Q2=[div2, qb1, qt2,
                                                                          TRUE["S2"] * LAM * a * g[1]],
                    terms_Q3=[div3, qb2, TRUE["S3"] * LAM * a * g[2]])
    return W, Q2A, Q3A


def heads(x, y, t, lin):
    a = np.exp(-LAM * t)
    g = g_parts(x, y, lin)[0]
    return [H + gk * a for gk in g]


# ----------------------------------------------------------------- mpmath check of the derivatives
def mp_check(lin, n=20, seed=SEED):
    import mpmath as mp
    mp.mp.dps = 40
    rng = np.random.default_rng(seed)
    pts = np.column_stack([rng.uniform(0, L, n), rng.uniform(0, L, n), rng.uniform(0, T_END, n),
                           rng.uniform(0, 1, n)])
    k = mp.pi / L

    def g(kk, x, y):
        c = [1.5 * mp.cos(k * x) * mp.cos(k * y), mp.cos(2 * k * x) * mp.cos(k * y),
             mp.mpf("0.8") * mp.cos(k * x) * mp.cos(2 * k * y)][kk]
        return c + mp.mpf(lin[kk]) * (2 * x / L - 1)

    def h(kk, x, y, t):
        return H + g(kk, x, y) * mp.exp(-LAM * t)

    K1 = lambda x, y: 10 * mp.exp(mp.mpf("0.5") * mp.sin(2 * k * x) * mp.cos(k * y))
    T2 = lambda x, y: 50 * mp.exp(mp.mpf("0.4") * mp.cos(2 * k * x) * mp.sin(k * y))
    Kv = [lambda x, y: mp.mpf("2e-3") * (1 + mp.mpf("0.5") * mp.sin(k * x)),
          lambda x, y: mp.mpf("3e-3") * (1 + mp.mpf("0.5") * mp.cos(k * y))]
    Ss = [mp.mpf(TRUE["Ss1"]), mp.mpf(TRUE["Ss2"])]
    bq = [mp.mpf(TRUE["b1"]), mp.mpf(TRUE["b2"])]

    def u(j, z, x, y, t):
        th = mp.sqrt(LAM * Ss[j] / Kv[j](x, y))
        a = mp.exp(-LAM * t)
        return H + a * (g(j, x, y) * mp.sin(th * (bq[j] - z)) + g(j + 1, x, y) * mp.sin(th * z)) / mp.sin(th * bq[j])

    rows, worst = [], 0.0
    for (x, y, t, zf) in pts:
        x, y, t = mp.mpf(x), mp.mpf(y), mp.mpf(t)
        dh = [mp.diff(lambda tt: h(kk, x, y, tt), t) for kk in range(3)]
        half_sq = lambda xx, yy: h(0, xx, yy, t) ** 2 / 2          # K1 h1 grad h1 = K1 grad(h1^2/2)
        div1 = (mp.diff(K1, (x, y), (1, 0)) * mp.diff(half_sq, (x, y), (1, 0)) + K1(x, y) * mp.diff(half_sq, (x, y), (2, 0))
                + mp.diff(K1, (x, y), (0, 1)) * mp.diff(half_sq, (x, y), (0, 1)) + K1(x, y) * mp.diff(half_sq, (x, y), (0, 2)))
        h2 = lambda xx, yy: h(1, xx, yy, t)
        div2 = (mp.diff(T2, (x, y), (1, 0)) * mp.diff(h2, (x, y), (1, 0)) + T2(x, y) * mp.diff(h2, (x, y), (2, 0))
                + mp.diff(T2, (x, y), (0, 1)) * mp.diff(h2, (x, y), (0, 1)) + T2(x, y) * mp.diff(h2, (x, y), (0, 2)))
        h3 = lambda xx, yy: h(2, xx, yy, t)
        div3 = TRUE["T3"] * (mp.diff(h3, (x, y), (2, 0)) + mp.diff(h3, (x, y), (0, 2)))
        q = []
        res_pde = []
        for j in range(2):
            qt = -Kv[j](x, y) * mp.diff(lambda z: u(j, z, x, y, t), 0)
            qb = -Kv[j](x, y) * mp.diff(lambda z: u(j, z, x, y, t), bq[j])
            q.append((qt, qb))
            z = mp.mpf(zf) * bq[j]
            dut = mp.diff(lambda tt: u(j, z, x, y, tt), t)
            uzz = mp.diff(lambda zz: u(j, zz, x, y, t), z, 2)
            res_pde.append(float(abs(Ss[j] * dut - Kv[j](x, y) * uzz) / (abs(Ss[j] * dut) + 1e-300)))
        h1v = h(0, x, y, t)
        xx = 1 - (TRUE["zg"] - h1v) / TRUE["Delta"]
        E = TRUE["E0"] * xx ** TRUE["nE"]
        W = TRUE["Sy"] * dh[0] - div1 + E + q[0][0]
        Q2A = div2 + q[0][1] - q[1][0] - TRUE["S2"] * dh[1]
        Q3A = div3 + q[1][1] - TRUE["S3"] * dh[2]
        an = sources(float(x), float(y), float(t), lin, parts=True)
        r = {}
        for key, num, scale in (("W", W, max(abs(v) for v in an["terms_W"])),
                                ("Q2A", Q2A, max(abs(v) for v in an["terms_Q2"])),
                                ("Q3A", Q3A, max(abs(v) for v in an["terms_Q3"])),
                                ("qt1", q[0][0], None), ("qb1", q[0][1], None),
                                ("qt2", q[1][0], None), ("qb2", q[1][1], None)):
            d = abs(float(num) - float(an[key]))
            s = scale if scale is not None else abs(float(num))
            r[key] = d / s
        r["aquitard_pde_residual"] = max(res_pde)
        worst = max(worst, max(r.values()))
        rows.append({"x": float(x), "y": float(y), "t": float(t), **r})
    lim = 1e-8
    return {"n_points": n, "seed": seed, "rows": rows, "max_rel": worst, "limit": lim, "passed": bool(worst <= lim),
            "note": "relative to the largest term of each source sum; fluxes relative to themselves; aquitard PDE "
                    "residual S's du/dt - K' u_zz relative to S's du/dt at a random zeta"}


# ----------------------------------------------------------------- solver with the edge term halved (deliberate)
class HalfEdge(m1.Solver):
    """Deliberate error 15: edge conductance K'/delta instead of 2K'/delta (copy of Solver._aquitard_condense with
    that one change; used only for the deliberate-error test)."""

    def _aquitard_condense(s, k, tau):
        m = s.m
        M = m.M[k]
        Kv, bq, Ss = m.Kv[k].ravel(), m.bq[k].ravel(), m.Ss[k].ravel()
        msk = s.qmask[k]
        dl = bq / M
        ci = Kv / dl
        ce = Kv / dl                          # <- deliberate: 2 Kv / dl in multiaquifer
        st = Ss * dl / tau
        dia = np.empty((M, s.nc))
        dia[:] = st + 2 * ci
        if M == 1:
            dia[0] = st + 2 * ce
        else:
            dia[0] = st + ce + ci
            dia[-1] = st + ce + ci
        off = np.broadcast_to(-ci, (M - 1, s.nc)).copy()
        rhs = np.zeros((M, s.nc, 3))
        rhs[:, :, 0] = st * s.u[k]
        rhs[0, :, 1] = ce
        rhs[-1, :, 2] = ce
        X = Ymod.thomas_solve(dia, off, rhs)
        a, al, be = X[:, :, 0], X[:, :, 1], X[:, :, 2]
        w = msk.astype(float)
        return dict(tt=w * ce * (1 - al[0]), tb=-w * ce * be[0], bt=-w * ce * al[-1], bb=w * ce * (1 - be[-1]),
                    rt=w * ce * a[0], rb=w * ce * a[-1], a=a, alpha=al, beta=be, st=st, dl=dl)


# ----------------------------------------------------------------- one run
FACT = {}
for nm in P["deliberate_errors"]["x1.01"]:
    FACT[nm] = 1.01
for nm in P["deliberate_errors"]["x1.05"]:
    FACT[nm] = 1.05
for nm in P["deliberate_errors"]["x1.1"]:
    FACT[nm] = 1.1


def job(spec):
    kind, si, err = spec                           # kind 'v4' / 'v4b'; err None, a coefficient name, 'edge', 'bvalue'
    n, M, tau = STAGES[si]
    lin = LIN_B if kind == "v4b" else [0.0, 0.0, 0.0]
    dx = L / n
    g = m1.Grid(np.full(n, dx), np.full(n, dx))
    X, Y = np.meshgrid(g.xc, g.yc)                 # (ny, nx)
    xf, yf = X.ravel(), Y.ravel()
    A = g.A.ravel()
    f = lambda key: FACT[key] if err == key else 1.0
    K1c, T2c = K1f(X, Y), T2f(X, Y)
    Kv1c, Kv2c = Kv1f(X, Y), Kv2f(X, Y)
    hD = None
    if kind == "v4b":
        h0 = heads(X, Y, 0.0, lin)
        edge = np.zeros((n, n), bool)
        edge[:, 0] = edge[:, -1] = True
        hD = [np.where(edge, hk, np.nan) for hk in h0]
    Wf = lambda t: sources(X, Y, t, lin)[0]
    Q2f = lambda t: sources(xf, yf, t, lin)[1] * A
    Q3f = lambda t: sources(xf, yf, t, lin)[2] * A
    mo = m1.Model(g, N=3, K=[K1c * f("K1"), T2c * f("T2"), np.full((n, n), TRUE["T3"] * f("T3"))], b=[1.0, 1.0, 1.0],
                  S=[TRUE["Sy"] * f("Sy"), TRUE["S2"] * f("S2"), TRUE["S3"] * f("S3")], unconfined=True, z_bottom=0.0,
                  z_surface=TRUE["zg"], E0=TRUE["E0"] * f("E0"), Delta=TRUE["Delta"] * f("Delta"), nE=TRUE["nE"] * f("nE"),
                  W=Wf, Kv=[Kv1c * f("Kv1"), Kv2c * f("Kv2")], bq=[TRUE["b1"] * f("bq1"), TRUE["b2"]],
                  Ss=[TRUE["Ss1"] * f("Ss1"), TRUE["Ss2"] * f("Ss2")], M=[M, M], hD=hD,
                  well_list=[m1.Well(1, 0, np.arange(g.nc), Q2f), m1.Well(2, 0, np.arange(g.nc), Q3f)])
    y = (HalfEdge if err == "edge" else m1.Solver)(mo)
    # initial heads: exact solution at cell centres; aquitard nodes: exact at the sublayer centres (true geometry)
    Hs = [hk.ravel() for hk in heads(X, Y, 0.0, lin)]
    g0 = g_parts(xf, yf, lin)[0]
    y.u = []
    for j in range(2):
        b = TRUE["b1"] if j == 0 else TRUE["b2"]
        zeta = (np.arange(M) + 0.5) * b / M
        y.u.append(np.array([u_exact(j, z, g0, xf, yf, 1.0) for z in zeta]))
    if kind == "v4b":
        kb, cb = y.fixed_idx // g.nc, y.fixed_idx % g.nc
        xb = xf[cb].copy()
        if err == "bvalue":                         # deliberate: value at x = 0 and x = L instead of the centre
            xb = np.where(xb < L / 2, 0.0, L)
        yb = yf[cb]
    nst = int(round(T_END / tau))
    t = 0.0
    rel, ok, its = [], [], []
    maxit, tol = C.GEN["picard"]["maxit"], C.GEN["picard"]["tol_m"]
    for _ in range(nst):
        if kind == "v4b":
            hb = heads(xb, yb, t + tau, lin)
            y.hfix = np.array([hb[k][i] for i, k in enumerate(kb)])
        Hs, bal = y.advance(Hs, t, tau, maxit, tol)
        rel.append(abs(y.balance_error(bal)[1]))
        ok.append(bool(bal["picard_converged"]))
        its.append(int(bal["iter"]))
        t += tau
    he = heads(X, Y, t, lin)
    e = [Hs[k].reshape(n, n) - he[k] for k in range(3)]
    free = np.ones((n, n), bool)
    if kind == "v4b":
        free[:, 0] = free[:, -1] = False
    a = np.exp(-LAM * t)
    gt = g_parts(xf, yf, lin)[0]
    eu = []
    for j in range(2):
        b = TRUE["b1"] if j == 0 else TRUE["b2"]
        zeta = (np.arange(M) + 0.5) * b / M
        ue = np.array([u_exact(j, z, gt, xf, yf, a) for z in zeta])
        eu.append(y.u[j] - ue)
    ce = (1.0 if err == "edge" else 2.0) * mo.Kv[0].ravel() / (mo.bq[0].ravel() / M)
    qn = ce * (y.u[0][-1] - Hs[1])
    qe = aquitard(0, gt, xf, yf, a)[4]
    eq = qn - qe
    allc = np.concatenate([x.ravel() for x in e])
    frc = np.concatenate([x[free] for x in e])
    eua = np.concatenate([x.ravel() for x in eu])
    out = {"kind": kind, "stage": si, "n": n, "M": M, "tau_d": tau, "err": err, "n_steps": nst, "t_end": t,
           "head_rms_m": float(np.sqrt(np.mean((frc if kind == "v4b" else allc) ** 2))),
           "head_rms_all_cells_m": float(np.sqrt(np.mean(allc ** 2))),
           "head_max_m": float(np.max(np.abs(frc))),
           "head_rms_per_aquifer_m": [float(np.sqrt(np.mean(x[free] ** 2))) for x in e],
           "head_max_per_aquifer_m": [float(np.max(np.abs(x[free]))) for x in e],
           "aquitard_rms_m": float(np.sqrt(np.mean(eua ** 2))), "aquitard_max_m": float(np.max(np.abs(eua))),
           "flux_bottom_aquitard1_rms_m_d": float(np.sqrt(np.mean(eq ** 2))),
           "flux_bottom_aquitard1_max_m_d": float(np.max(np.abs(eq))),
           "flux_scale_rms_m_d": float(np.sqrt(np.mean(qe ** 2))),
           "balance_max": float(max(rel)), "picard_all": all(ok), "iter_max": max(its)}
    return out, [x.copy() for x in e]


def R_pair(ec, ef):
    out = []
    for k in range(3):
        n = ec[k].shape[0]
        eb = ef[k].reshape(n, 2, n, 2).mean(axis=(1, 3))
        R = (4 * eb - ec[k]) / 3
        out.append(float(np.sqrt(np.mean(R ** 2))))
    return out


def order(a, b):
    return float(np.log2(a / b)) if a > 0 and b > 0 else None


def series(runs, keys):
    out = {}
    for k in keys:
        v = [r[k] for r in runs]
        out[k] = v
        out[k + "_orders"] = [order(v[i], v[i + 1]) for i in range(len(v) - 1)]
    return out


def main(repro=False):
    run = C.Run(__file__, NAME, seed=SEED, repro=repro)
    names = P["deliberate_errors"]["x1.01"] + P["deliberate_errors"]["x1.05"] + P["deliberate_errors"]["x1.1"]
    jobs = [("v4", s, None) for s in range(4)] + [("v4b", s, None) for s in range(4)]
    jobs += [("v4", s, nm) for nm in names + ["edge"] for s in range(3)]
    jobs += [("v4b", s, "bvalue") for s in range(4)]
    jobs.sort(key=lambda j: -j[1])                 # largest first
    nw, info = C.workers()
    C.log(NAME, f"{len(jobs)} runs, workers {nw} {info}")
    raw = C.parallel(job, jobs, nw)
    got = {(r["kind"], r["stage"], r["err"]): (r, e) for r, e in raw}
    res = {"seed": SEED, "derivative_check": {"v4": mp_check([0.0, 0.0, 0.0]), "v4b": mp_check(LIN_B)}}
    keys = ["head_rms_m", "head_rms_all_cells_m", "head_max_m", "aquitard_rms_m", "aquitard_max_m",
            "flux_bottom_aquitard1_rms_m_d", "flux_bottom_aquitard1_max_m_d"]
    bal_rows = []
    for kind in ("v4", "v4b"):
        runs = [got[(kind, s, None)][0] for s in range(4)]
        d = {"stages": runs, **series(runs, keys)}
        d["per_aquifer_head_rms_orders"] = [[order(runs[i]["head_rms_per_aquifer_m"][k],
                                                   runs[i + 1]["head_rms_per_aquifer_m"][k]) for k in range(3)]
                                            for i in range(3)]
        if kind == "v4":
            d["R"] = {f"({STAGES[i][0]}; {STAGES[i + 1][0]})": R_pair(got[(kind, i, None)][1], got[(kind, i + 1, None)][1])
                      for i in range(3)}
        res[kind] = d
    # deliberate errors (v4, stages 1-3)
    lim = C.CFG["thresholds"]["P2b"]["max_at_20_40_m"]
    dl = {}
    for nm in names + ["edge"]:
        rr = [got[("v4", s, nm)][0] for s in range(3)]
        R2040 = R_pair(got[("v4", 1, nm)][1], got[("v4", 2, nm)][1])
        R1020 = R_pair(got[("v4", 0, nm)][1], got[("v4", 1, nm)][1])
        pert = (FACT.get(nm, 1.0) - 1) * 100
        dl[nm] = {"factor": FACT.get(nm), "head_rms_m": [r["head_rms_m"] for r in rr],
                  "head_orders": [order(rr[i]["head_rms_m"], rr[i + 1]["head_rms_m"]) for i in range(2)],
                  "flux_rms_m_d": [r["flux_bottom_aquitard1_rms_m_d"] for r in rr],
                  "flux_orders": [order(rr[i]["flux_bottom_aquitard1_rms_m_d"], rr[i + 1]["flux_bottom_aquitard1_rms_m_d"])
                                  for i in range(2)],
                  "R_10_20_m": R1020, "R_20_40_m": R2040, "R_20_40_max_m": max(R2040),
                  "fails_P2b": bool(max(R2040) > lim),
                  "detectable_pct_linear_estimate": (pert * lim / max(R2040)) if nm != "edge" else None,
                  "balance_max": max(r["balance_max"] for r in rr), "picard_all": all(r["picard_all"] for r in rr)}
    res["deliberate_v4"] = dl
    rb = [got[("v4b", s, "bvalue")][0] for s in range(4)]
    res["deliberate_v4b_boundary_value"] = {"stages": rb, **series(rb, ["head_rms_m", "head_rms_all_cells_m"])}
    # thresholds
    lo, hi = C.CFG["thresholds"]["P2"]["order_range"]
    v4o, v4bo = res["v4"]["head_rms_m_orders"][-1], res["v4b"]["head_rms_m_orders"][-1]
    res["P2_v4"] = {"v4_last_order": v4o, "v4b_last_order": v4bo,
                    "v4_aquitard_last_order": res["v4"]["aquitard_rms_m_orders"][-1],
                    "v4_flux_last_order": res["v4"]["flux_bottom_aquitard1_rms_m_d_orders"][-1],
                    "passed": bool(lo <= v4o <= hi and lo <= v4bo <= hi)}
    R = res["v4"]["R"]
    kR = list(R)
    dec = [[R[kR[i]][k] / R[kR[i + 1]][k] for k in range(3)] for i in range(2)]
    res["P2b"] = {"R_m": R, "decrease_factors": dec, "R_20_40_m": R["(20; 40)"],
                  "passed": bool(all(x >= C.CFG["thresholds"]["P2b"]["min_decrease_per_stage"] for row in dec for x in row)
                                 and max(R["(20; 40)"]) <= lim)}
    edge = dl["edge"]
    bv = res["deliberate_v4b_boundary_value"]
    det = {nm: dl[nm]["fails_P2b"] for nm in names}
    det["edge"] = bool(edge["fails_P2b"] or (edge["head_orders"][-1] is not None and edge["head_orders"][-1] < lo))
    det["v4b_boundary_value"] = bool(bv["head_rms_m_orders"][1] < lo or bv["head_rms_m_orders"][-1] < lo)
    res["P9_v4"] = {"detected": det, "all_detected": all(det.values())}
    for kind in ("v4", "v4b"):
        for r in res[kind]["stages"]:
            bal_rows.append({"run": f"{kind}_n{r['n']}", "balance_max": r["balance_max"], "picard_all": r["picard_all"],
                             "iter_max": r["iter_max"]})
    for nm, v in dl.items():
        bal_rows.append({"run": f"v4_deliberate_{nm}", "balance_max": v["balance_max"], "picard_all": v["picard_all"]})
    bal_rows.append({"run": "v4b_deliberate_boundary_value", "balance_max": max(r["balance_max"] for r in rb),
                     "picard_all": all(r["picard_all"] for r in rb)})
    res["balance_table"] = bal_rows
    rows = []
    for kind in ("v4", "v4b"):
        for r in res[kind]["stages"]:
            rows.append({"case": kind, **{k: v for k, v in r.items() if not isinstance(v, list)}})
    for nm, v in dl.items():
        rows.append({"case": f"deliberate_{nm}", "R_20_40_max_m": v["R_20_40_max_m"], "fails_P2b": v["fails_P2b"],
                     "head_order_20_40": v["head_orders"][-1]})
    run.save(res, rows=rows, balance={"max_relative": max(b["balance_max"] for b in bal_rows),
                                      "picard_all": all(b["picard_all"] for b in bal_rows)})
    C.log(NAME, f"v4 head {res['v4']['head_rms_m']} orders {res['v4']['head_rms_m_orders']}")
    C.log(NAME, f"v4b head {res['v4b']['head_rms_m']} orders {res['v4b']['head_rms_m_orders']}")
    C.log(NAME, f"P2b {res['P2b']}  P9 {res['P9_v4']}")


if __name__ == "__main__":
    main("--repro" in sys.argv)
