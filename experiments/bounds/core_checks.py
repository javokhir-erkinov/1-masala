"""Self-checks of core.py (configs/bounds.json -> core.self_checks). Called by b3 before the computation;
the results are stored in b3.json under 'self_checks'."""
import numpy as np
import scipy.special as sps

import core as C

SC = C.CORE["self_checks"]


def rel(a, b, floor=1e-300):
    a, b = np.asarray(a), np.asarray(b)
    return np.abs(a - b) / np.maximum(np.abs(b), floor)


def _cells(d):
    d = np.asarray(d, float)
    return 1.0 / d, d * d


def check_stacking_vs_columns():
    """Reference: columns.Y_discrete_mp (40 digits). The double columns.Y_discrete is compared as information:
    its Thomas sweep loses up to ~1e-10 on strongly graded grids at small P (found when this check was first
    run; the reference was then switched to the 40-digit version of the same function)."""
    import mpmath as mp
    cfg = C.AP.load_config()
    grids = C.AP.grid_list(cfg)
    P = np.concatenate([np.logspace(-2, 6, 33) * np.exp(1j * ph) for ph in (0.0, 1.0, 2.5)])
    worst, worst_thomas = 0.0, 0.0
    for g in grids:
        k, e = _cells(g["d"])
        kk = np.broadcast_to(k, (P.size, k.size))
        xx = P[:, None] * e[None, :]
        u, v, c = C.stack_cells("cell", kk, xx, np.full(P.size, k.size))
        y11, y12 = C.AP.Y_discrete(P, g["d"])
        r11, r12 = np.empty(P.size, complex), np.empty(P.size, complex)
        for m, pv in enumerate(P):
            a, b = C.AP.Y_discrete_mp(complex(pv), list(g["d"]), dps=40)
            r11[m], r12[m] = complex(a), complex(b)
        ok = np.abs(r12) > 1e-250
        worst = max(worst, float(rel(c + u, r11).max()), float(rel(c, r12)[ok].max()), float(rel(c + v, r11).max()))
        worst_thomas = max(worst_thomas, float(rel(y11, r11).max()), float(rel(y12, r12)[ok].max()))
    tol = SC["stacking_vs_columns_Y_discrete"]["tolerance_rel"]
    return dict(max_rel=worst, tolerance=tol, passed=worst <= tol, n_grids=len(grids), reference="Y_discrete_mp dps 40",
                double_thomas_vs_reference_max_rel=worst_thomas)


def check_closed_form():
    P = np.concatenate([np.logspace(-3, 6, 37) * np.exp(1j * ph) for ph in (0.0, 1.0, 2.5, 3.0)])
    worst = 0.0
    for M in SC["closed_form_uniform_vs_stacking"]["M"]:
        u, v, c = C.cell_uniform(1.0, P, M)
        k = np.full((P.size, M), float(M))
        x = np.repeat((P / M ** 2)[:, None], M, axis=1)
        us, vs, cs = C.stack_cells("cell", k, x, np.full(P.size, M))
        ok = np.abs(cs) > 1e-250
        worst = max(worst, float(rel(u + c, us + cs).max()), float(rel(c, cs)[ok].max()))
    tol = SC["closed_form_uniform_vs_stacking"]["tolerance_rel"]
    return dict(max_rel=worst, tolerance=tol, passed=worst <= tol)


def check_stable_vs_literal():
    cf = SC["stable_vs_literal_stacking_double"]
    rng = np.random.default_rng(cf["seed"])
    worst = 0.0
    for _ in range(cf["columns"]):
        n = int(rng.integers(2, 25))
        d = 10 ** rng.uniform(0, 1.5, n)
        d /= d.sum()
        kap = 10 ** rng.uniform(0, 1, n)
        sig = 10 ** rng.uniform(0, 1, n)
        P = np.logspace(-2, 2, 9) * np.exp(1j * 1.0)
        k = kap / d
        x = P[:, None] * (d * d * sig / kap)[None, :]
        u, v, c = C.stack_cells("cell", np.broadcast_to(k, x.shape), x, np.full(P.size, n))
        ports = [tuple(np.asarray(t) for t in (cu + cc, cv + cc, cc))
                 for cu, cv, cc in (C.cell_port("cell", k[i], x[:, i]) for i in range(n))]
        a, b, cl = C.stack_literal(ports)
        worst = max(worst, float(rel(c + u, a).max()), float(rel(c + v, b).max()), float(rel(c, cl).max()))
    return dict(max_rel=worst, tolerance=cf["tolerance_rel"], passed=worst <= cf["tolerance_rel"])


def check_exact():
    P = np.concatenate([np.logspace(-8, 6, 57) * np.exp(1j * ph) for ph in (0.0, 1.0, 2.5, 3.0)])
    u, v, c = C.exact_port(1.0, P)
    y11, y12 = C.AP.Y_exact(P)
    ok = np.abs(y12) > 1e-250
    worst = max(float(rel(u + c, y11).max()), float(rel(c, y12)[ok].max()))
    tol = SC["exact_vs_columns_Y_exact"]["tolerance_rel"]
    return dict(max_rel=worst, tolerance=tol, passed=worst <= tol)


def check_analytical():
    from multiaquifer import analytical
    cf = SC["analytical_multi_aquifer_laplace"]
    a2 = C.CFG["b2"]["aquifers"]
    T, S = np.array(a2["T_m2_d"]), np.array(a2["S"])
    aqs = [(5.0, 1e-3, 4e-5), (8.0, 5e-4, 6e-5)]
    upper_aquitard = (2e-4, 3.0, 1e-4)
    r = 50.0
    tcs = [b * b * Ss / K for b, K, Ss in aqs] + [upper_aquitard[1] ** 2 * upper_aquitard[2] / upper_aquitard[0]]
    ps = np.logspace(np.log10(cf["p_range_over_1_tc"][0] / max(tcs)), np.log10(cf["p_range_over_1_tc"][1] / min(tcs)),
                     cf["n_real_p"])
    worst = 0.0
    for jw in range(3):
        n = ps.size
        specs = [("between", 0), ("between", 1), ("top", "const")]
        sp = [dict(kind="uniform", G=np.full(n, K / b), tc=np.full(n, b * b * Ss / K)) for b, K, Ss in aqs]
        sp.append(dict(kind="uniform", G=np.full(n, upper_aquitard[0] / upper_aquitard[1]), tc=np.full(n, tcs[2])))
        sy = C.System(np.tile(T, (n, 1)), np.tile(S, (n, 1)), np.full(n, jw), np.full(n, r), list(zip(specs, sp)))
        p = ps[:, None].astype(complex)
        ports = [C.ports_of(s, p, "exact") for _, s in sy.aq]
        B, _ = C.assemble(sy, p, ports)
        H = C.H_of(sy, C.eig_data(sy, B))[:, 0, :]
        Q = 1.0
        mine = (Q / (4 * np.pi * np.sqrt(T[:, None].T * T[jw]))) * H / ps[:, None]
        qv = np.zeros(3)
        qv[jw] = Q
        for m, pv in enumerate(ps):
            ref = analytical.multi_aquifer_laplace(r, pv, T, S, [a[1] for a in aqs], [a[0] for a in aqs], [a[2] for a in aqs],
                                           qv, upper_aquitard=upper_aquitard)
            # components below 1e-6 of the largest one carry the eigen-decomposition rounding of both codes:
            # there the difference is normalised by 1e-6 x the largest component
            den = np.maximum(np.abs(ref), 1e-6 * np.abs(ref).max())
            worst = max(worst, float((np.abs(mine[m].real - ref) / den).max()),
                        float(np.abs(mine[m].imag).max() / np.abs(ref).max()))
    return dict(max_rel=worst, tolerance=cf["tolerance_rel"], passed=worst <= cf["tolerance_rel"],
                normalisation="|mine - ref| / max(|ref_i|, 1e-6 max|ref|)")


def check_theis():
    cf = SC["theis"]
    tv = np.array(cf["t_over_r2S_4T"], float)
    n = tv.size
    X = np.stack([np.ones(n), np.full(n, 1e-14), np.full(n, 1e-14)], 1)
    sy = C.build_case("a", X)
    t = tv * 0.25                       # r = S = T = 1: r^2 S/(4 T) = 1/4
    sy.t = t

    def F(p):
        ports = [C.ports_of(s, p, "exact") for _, s in sy.aq]
        B, _ = C.assemble(sy, p, ports)
        return C.H_of(sy, C.eig_data(sy, B))[..., 0] / p
    s = C.invert(F, t, C.N_MAIN)
    ref = sps.exp1(1.0 / tv)
    worst = float(rel(s, ref).max())
    return dict(max_rel=worst, tolerance=cf["tolerance_rel"], passed=worst <= cf["tolerance_rel"],
                values=s, reference=ref)


def run_all(log=print, with_mp=True, mp_points=None):
    out = {}
    for name, f in (("stacking_vs_columns_Y_discrete", check_stacking_vs_columns),
                    ("closed_form_uniform_vs_stacking", check_closed_form),
                    ("stable_vs_literal_stacking_double", check_stable_vs_literal),
                    ("exact_vs_columns_Y_exact", check_exact),
                    ("analytical_multi_aquifer_laplace", check_analytical),
                    ("theis", check_theis)):
        out[name] = f()
        log(f"self-check {name}: max {out[name]['max_rel']:.3e} (tol {out[name]['tolerance']:g}) "
            f"passed={out[name]['passed']}")
    if with_mp and mp_points is not None:
        out.update(mp_points())
    return out
