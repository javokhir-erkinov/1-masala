import csv
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import masala1 as m1
from masala1.model import qiymat

os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)

src = open(os.path.join(os.path.dirname(__file__), "t5_geterogen.py")).read().split("\nnat, R = {}, {}")[0]
t5 = {}
exec(compile(src, "t5", "exec"), t5)
g, maydonlar, hd, quduq_joy, nx, ny = t5["g"], t5["maydonlar"], t5["hd"], t5["quduq_joy"], t5["nx"], t5["ny"]

Kv0 = [1e-4, 5e-5]
bq = [15.0, 20.0]
Ss = [4e-4, 4e-4]


class PikarYechuvchi(m1.Yechuvchi):
    def qadam(s, H0, t, tau, maxit=50, tol=1e-8, relax=1.0):
        relax = getattr(s, "_relax", relax)
        m, nc, N, A = s.m, s.nc, s.N, s.A
        AN = np.tile(A, N)
        if s.u[0] is None and any(Mk > 0 for Mk in m.M):
            s._ajratuvchi_boshlang(H0)
        aj = [s._ajratuvchi(k, tau) for k in range(N - 1)]
        h0 = np.concatenate(H0)
        Sv = np.concatenate([m.S[k].ravel() for k in range(N)])
        W = m.infiltratsiya(t + tau).ravel()
        Qv = np.zeros(N * nc)
        for w in m.quduqlar:
            Qv[w.qatlam * nc + w.j * s.g.nx + w.i] += qiymat(w.Q, t + tau)
        h = h0.copy()
        h[s.berk] = s.hfix
        free, fx = s.erkin, s.berk
        dmax = 0.0
        residual_norm = 0.0
        for it in range(maxit):
            Hk_lin = [h[k * nc:(k + 1) * nc].copy() for k in range(N)]
            L, r = s._operator(Hk_lin, aj)
            E, dE = m.buglanish(Hk_lin[0].reshape(s.g.ny, s.g.nx))
            E, dE = E.ravel(), dE.ravel()
            diag = Sv * AN / tau
            diag[:nc] += dE * A
            rhs = Sv * AN / tau * h0 + r - Qv
            rhs[:nc] += (W - E + dE * Hk_lin[0]) * A
            Mtx = (L + sp.diags(diag)).tocsr()
            Aff = Mtx[free][:, free]
            b = rhs[free] - Mtx[free][:, fx] @ s.hfix
            candidate = h.copy()
            candidate[free] = spla.spsolve(Aff.tocsc(), b)
            dmax = float(np.max(np.abs(candidate - h))) if free.size else 0.0
            h[free] = h[free] + relax * (candidate[free] - h[free])
            residual = Mtx[free] @ h - rhs[free]
            residual_norm = float(np.linalg.norm(residual))
            if dmax < tol:
                break

        Hk = [h[k * nc:(k + 1) * nc] for k in range(N)]
        L, r = s._operator(Hk, aj)
        E, dE = m.buglanish(Hk[0].reshape(s.g.ny, s.g.nx))
        E, dE = E.ravel(), dE.ravel()
        Elin = (E + dE * (h[:nc] - Hk[0])) * A
        dV_aqt = 0.0
        for k in range(N - 1):
            d = aj[k]
            if d.get("alpha") is None:
                continue
            ht, hb = Hk[k], Hk[k + 1]
            un = d["a"] + d["alpha"] * ht[None, :] + d["beta"] * hb[None, :]
            msk = s.qmask[k]
            dV_aqt += np.sum((m.Ss[k].ravel() * d["dl"] * A * (un - s.u[k]).sum(0))[msk])
            s.u[k] = np.where(msk[None, :], un, s.u[k])
        bal = dict(
            t=t + tau,
            dV_qatlam=float(np.sum((Sv * AN * (h - h0))[free])),
            dV_ajratuvchi=float(dV_aqt),
            W=float(tau * np.sum((W * A)[free[free < nc]])),
            E=float(tau * np.sum(Elin[free[free < nc]])),
            Q=float(tau * np.sum(Qv[free])),
            chegara=0.0,
            iter=it + 1,
            dmax=float(dmax),
            residual_norm=float(residual_norm),
        )
        if s.berk.size:
            bal["chegara"] = float(tau * np.sum((L @ h - r)[s.berk]))
        satmin = float(np.min(Hk[0].reshape(s.g.ny, s.g.nx) - m.z_tub))
        bal["sat_min"] = satmin
        bal["b_min_worked"] = bool(satmin <= m.b_min * (1.0 + 1e-8))
        return Hk, bal


def variant_hisob(nom, E0, tau_max, z_yer, K1_factor=None, quduq_factor=1.0, relax=1.0):
    K, Kv = maydonlar(True)
    if K1_factor is not None:
        X, Y = np.meshgrid(g.xc, g.yc)
        lx, ly, ax, ay = 800.0, 600.0, 300.0, 150.0
        ell = ((X-lx)/ax)**2 + ((Y-ly)/ay)**2 < 1
        K[0] = 8.0 * np.where(ell, K1_factor, 1.0)
        line = abs(Y - (350.0 + 100.0 * np.sin(2*np.pi*X/2000.0))) < 60
        K[0] = np.where(line, 8.0*2.5, K[0])
    Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]
    wells = [m1.Quduq(k, j, i, quduq_factor * Q) for k, j, i, Q in quduq_joy]
    base = dict(N=3, K=K, b=[0.0,15.0,25.0], S=[0.10,3e-4,4e-4],
                bosimsiz=True, z_tub=0.0, z_yer=z_yer,
                E0=E0, Delta=3.0, nE=1.5, W=6e-4,
                Kv=Kv, bq=bq, Ss=Ss, M=[16,16], hD=hd, quduqlar=wells)
    # As in T6: steady state without wells, then the transient run with wells.
    base_no_wells = dict(base)
    base_no_wells["quduqlar"] = []
    initial_model = m1.Model(g, **base_no_wells)
    H0 = m1.Yechuvchi(initial_model).statsionar(
        [np.full(g.nc,17.0), np.full(g.nc,16.5), np.full(g.nc,16.0)])
    y = PikarYechuvchi(m1.Model(g, **base))
    y._relax = relax
    expected_kv = [Kv0[0] * maydonlar(True)[1][0] / 1e-3,
                   Kv0[1] * maydonlar(True)[1][1] / 5e-4]
    t6_match = {
        "bosimsiz": bool(y.m.bosimsiz is True),
        "E0_variantga_mos": bool(y.m.E0 == E0),
        "Delta": bool(y.m.Delta == 3.0),
        "nE": bool(y.m.nE == 1.5),
        "z_yer_variantga_mos": bool(np.all(y.m.z_yer == z_yer)),
        "W": bool(np.all(y.m.infiltratsiya(0.0) == 6e-4)),
        "Kv": bool(all(np.allclose(a,b,rtol=1e-15,atol=0.0) for a,b in zip(y.m.Kv,expected_kv))),
        "bq": bool(np.array_equal(np.array([a[0,0] for a in y.m.bq]),np.array([15.0,20.0]))),
        "Ss": bool(all(np.all(a == b) for a,b in zip(y.m.Ss,Ss))),
        "M": bool(y.m.M == [16,16]),
        "boshlangich_statsionar_quduqsiz": bool(initial_model.quduqlar == []),
    }
    if not all(t6_match.values()):
        raise AssertionError(f"T16 modelining t6 asos parametrlariga mosligi tekshiruvdan o‘tmadi: {t6_match}")
    y._ajratuvchi_boshlang(H0)
    H, tl, obs, bals = y.hisob(H0, 365.0, 0.02, 1.12, tau_max=tau_max,
                               kuzat=[(1,20,30),(1,20,40),(0,20,40),(2,28,40)],
                               maxit=50, tol=1e-8)
    step_sizes = np.diff(tl)
    actual = {
        "E0_m_sut": float(E0),
        "z_yer_m": float(z_yer),
        "tau0_sut": 0.02,
        "tau_osish": 1.12,
        "tau_max_sut": float(tau_max),
        "vaqt_oxiri_sut": 365.0,
        "K1_linza_nisbat": float(K1_factor if K1_factor is not None else 0.25),
        "quduqlar_Q_m3_sut": [
            {"qatlam": int(k), "j": int(j), "i": int(i), "Q": float(quduq_factor*Q)}
            for k,j,i,Q in quduq_joy
        ],
        "quduq_sarfi_jami_m3_sut": float(sum(quduq_factor*q[3] for q in quduq_joy)),
        "qadamlar_soni": int(len(step_sizes)),
        "eng_katta_qadam_sut": float(np.max(step_sizes)),
        "boshlangich_h_quduqsiz_statsionar": True,
        "t6_asos_parametrlariga_moslik": t6_match,
    }
    return y, H, tl, bals, actual


variants = [
    ("asos", 1.5e-3, 2.0, 20.0, None, 1.0),
    ("buglanish_0.0075", 7.5e-3, 2.0, 20.0, None, 1.0),
    ("buglanish_0.015", 1.5e-2, 2.0, 20.0, None, 1.0),
    ("yer_sathi_18.5m_delta_3", 1.5e-3, 2.0, 18.5, None, 1.0),
    ("tau_10", 1.5e-3, 10.0, 20.0, None, 1.0),
    ("tau_30", 1.5e-3, 30.0, 20.0, None, 1.0),
    ("K1_linza_0.025", 1.5e-3, 2.0, 20.0, 0.025, 1.0),
    ("quduqlar_2x", 1.5e-3, 2.0, 20.0, None, 2.0),
]

nat = {"variantlar": {}, "asos_solishtirish": {}}
table_rows = []
haqiqiy_parametrlar = {}
for args in variants:
    nom = args[0]
    y, H, tl, bals, actual = variant_hisob(*args)
    iters = np.array([b["iter"] for b in bals])
    dmaxs = np.array([b["dmax"] for b in bals])
    residuals = np.array([b["residual_norm"] for b in bals])
    satmins = np.array([b["sat_min"] for b in bals])
    nc = y.nc
    failed = iters >= 50
    relax_row = None
    if failed.any():
        relax_args = list(args)
        relax_args[0] = nom + "_relaks_0.7"
        yr, Hr, tlr, br, _actualr = variant_hisob(*relax_args, relax=0.7)
        ir = np.array([b["iter"] for b in br])
        relax_row = {"variant": relax_args[0],
                     "max_iteratsiya": int(ir.max()),
                     "ortacha_iteratsiya": float(ir.mean()),
                     "yaqinlashmagan_qadamlar": int(np.sum(ir >= 50)),
                     "eng_katta_balans_qoldigi": float(max(abs(yr.balans_xatosi(b)[1]) for b in br)),
                     "min_qalinlik": float(np.min([b["sat_min"] for b in br]))}
    relmax = max(abs(y.balans_xatosi(b)[1]) for b in bals)
    row = {
        "variant": nom,
        "parametrlar_va_qadamlar": actual,
        "max_iteratsiya": int(iters.max()),
        "ortacha_iteratsiya": float(iters.mean()),
        "yaqinlashmagan_qadamlar": int(failed.sum()),
        "eng_katta_balans_qoldigi": float(relmax),
        "bir_qadam_eng_katta_abs_h_farqi": float(dmaxs.max()),
        "eng_katta_chiziqlashtirilgan_qoldiq_normasi": float(residuals.max()),
        "1_qatlam_min_qalinlik": float(satmins.min()),
        "b_min_ishlagan": bool(np.any(satmins <= y.m.b_min*(1+1e-8))),
        "relaksatsiya_0.7_natijasi": relax_row,
    }
    nat["variantlar"][nom] = row
    haqiqiy_parametrlar[nom] = actual
    table_rows.append(row)
    print(json.dumps(row, ensure_ascii=False, indent=1))

asos_param = haqiqiy_parametrlar["asos"]
assert haqiqiy_parametrlar["tau_10"]["qadamlar_soni"] != asos_param["qadamlar_soni"]
assert not np.isclose(haqiqiy_parametrlar["tau_10"]["eng_katta_qadam_sut"],
                      asos_param["eng_katta_qadam_sut"])
assert not np.isclose(haqiqiy_parametrlar["tau_30"]["eng_katta_qadam_sut"],
                      haqiqiy_parametrlar["tau_10"]["eng_katta_qadam_sut"])
assert np.isclose(haqiqiy_parametrlar["tau_10"]["eng_katta_qadam_sut"],10.0)
assert haqiqiy_parametrlar["tau_30"]["eng_katta_qadam_sut"] == 30.0
assert haqiqiy_parametrlar["buglanish_0.0075"]["E0_m_sut"] != asos_param["E0_m_sut"]
assert haqiqiy_parametrlar["buglanish_0.015"]["E0_m_sut"] != asos_param["E0_m_sut"]
assert haqiqiy_parametrlar["yer_sathi_18.5m_delta_3"]["z_yer_m"] != asos_param["z_yer_m"]
assert haqiqiy_parametrlar["K1_linza_0.025"]["K1_linza_nisbat"] != asos_param["K1_linza_nisbat"]
assert haqiqiy_parametrlar["quduqlar_2x"]["quduq_sarfi_jami_m3_sut"] == 2*asos_param["quduq_sarfi_jami_m3_sut"]
nat["asos_solishtirish"] = {
    "t6_bosimsiz_Delta_nE_W_bq_Ss_M_bilan_mos": True,
    "variantlar_parametrlari_va_haqiqiy_qadamlar_tekshirildi": True,
    "tau_10_qadamlar_soni_va_eng_katta_qadam_asosdan_farqli": True,
    "tau_30_haqiqiy_eng_katta_qadam_30_sut": True,
    "har_variant_qadamlar_soni": {
        nom: parametr["qadamlar_soni"]
        for nom, parametr in haqiqiy_parametrlar.items()
    },
    "har_variant_eng_katta_qadam_sut": {
        nom: parametr["eng_katta_qadam_sut"]
        for nom, parametr in haqiqiy_parametrlar.items()
    },
}

with open("natijalar/json/t16_pikar_sinov.json", "w", encoding="utf-8") as f:
    json.dump(nat, f, ensure_ascii=False, indent=1)

with open("natijalar/csv/t16_pikar_sinov.csv", "w", newline="", encoding="utf-8-sig") as f:
    fields = ["variant","max_iteratsiya","ortacha_iteratsiya","qadamlar_soni","eng_katta_qadam_sut","yaqinlashmagan_qadamlar",
              "eng_katta_balans_qoldigi","bir_qadam_eng_katta_abs_h_farqi",
              "eng_katta_chiziqlashtirilgan_qoldiq_normasi","1_qatlam_min_qalinlik","b_min_ishlagan"]
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for row in table_rows:
        w.writerow({**{k: row[k] for k in fields if k in row},
                    "qadamlar_soni": row["parametrlar_va_qadamlar"]["qadamlar_soni"],
                    "eng_katta_qadam_sut": row["parametrlar_va_qadamlar"]["eng_katta_qadam_sut"]})
