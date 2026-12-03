"""T20: Roache GCI estimate and the order of convergence for a discontinuous K' field."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tajribalar"))
from t8_yaqinlashish import oqir, yechim as yechim_silliq
import masala1 as m1


L = 1000.0
T_END = 5.0
BOSQICHLAR = [(20, 4, 1 / 2), (40, 8, 1 / 8), (80, 16, 1 / 32)]
ETALON = (160, 32, 1 / 128)
NUQTALAR = [(475.0, 575.0), (275.0, 275.0), (725.0, 725.0)]


def _yechim_uzilishli(n, tau, M):
    """Equations of T8, but in the first aquitard Kv is discontinuous on a square."""
    g = m1.Tor(np.full(n, L / n), np.full(n, L / n))
    X, Y = np.meshgrid(g.xc, g.yc)
    K = [
        5 * np.exp(0.5 * np.sin(2 * np.pi * X / L) * np.cos(np.pi * Y / L)),
        3 * np.exp(0.4 * np.cos(2 * np.pi * Y / L)),
        8.0 + 0 * X,
    ]
    kv1 = 5e-3 * (1 + 0.5 * np.sin(np.pi * X / L))
    kv1 = kv1.copy()
    kv1[(X >= 400.0) & (X <= 600.0) & (Y >= 400.0) & (Y <= 600.0)] *= 20.0
    mo = m1.Model(
        g,
        N=3,
        K=K,
        b=[10.0] * 3,
        S=[1e-3, 5e-4, 5e-4],
        bosimsiz=False,
        Kv=[kv1, 2e-3 + 0 * X],
        bq=[4.0, 4.0],
        Ss=[2e-3, 2e-3],
        M=[M, M],
    )
    h1 = np.exp(
        -((X - 0.45 * L) ** 2 + (Y - 0.55 * L) ** 2) / (0.12 * L) ** 2
    )
    y = m1.Yechuvchi(mo)
    H0 = [h1.ravel(), np.zeros(g.nc), np.zeros(g.nc)]
    y._ajratuvchi_boshlang(H0)
    H = H0
    t = 0.0
    while t < T_END - 1e-12:
        H, _ = y.qadam(H, t, tau)
        t += tau
    return np.array([h.reshape(n, n) for h in H])


def _qiymat_nuqtada(A, n, x, y):
    g = m1.Tor(np.full(n, L / n), np.full(n, L / n))
    interp = RegularGridInterpolator(
        (g.yc, g.xc), A, method="linear", bounds_error=True
    )
    return float(interp([[y, x]])[0])


def _gci(f1, f2, f3):
    """f1 - fine, f2 - medium, f3 - coarse grid."""
    d12 = f2 - f1
    d23 = f3 - f2
    if d12 == 0.0 or d23 == 0.0 or d12 * d23 <= 0.0:
        return {
            "p": None,
            "gci_fine": None,
            "gci_coarse": None,
            "asimptotik_nisbat": None,
            "tebranuvchi": bool(d12 * d23 <= 0.0),
        }
    p = float(np.log(abs(d23 / d12)) / np.log(2.0))
    den = 2.0**p - 1.0
    if abs(den) < 1e-14 or abs(f1) < 1e-30 or abs(f2) < 1e-30:
        return {
            "p": p,
            "gci_fine": None,
            "gci_coarse": None,
            "asimptotik_nisbat": None,
            "tebranuvchi": False,
        }
    gci12 = float(1.25 * abs(d12) / den / abs(f1))
    gci23 = float(1.25 * abs(d23) / den / abs(f2))
    ratio = float(gci23 / (2.0**p * gci12))
    return {
        "p": p,
        "gci_fine": gci12,
        "gci_coarse": gci23,
        "asimptotik_nisbat": ratio,
        "tebranuvchi": False,
    }


def _daraja(fine, medium, coarse):
    if fine <= 0 or medium <= 0 or coarse <= 0:
        return [None, None]
    return [
        float(np.log2(coarse / medium)),
        float(np.log2(medium / fine)),
    ]


def _xato_qatori(solutions, ref):
    rmse, maxerr = [], []
    for (n, _M, _tau), A in zip(BOSQICHLAR, solutions):
        diff = A - oqir(ref, n)
        rmse.append(float(np.sqrt(np.mean(diff**2))))
        maxerr.append(float(np.max(np.abs(diff))))
    return rmse, maxerr


def _maydon_gci(solutions):
    fields = [
        oqir(solutions[2], 20),
        oqir(solutions[1], 20),
        solutions[0],
    ]
    # Overall RMS head of all three aquifers - the Roache quantity.
    qo = [float(np.sqrt(np.mean(A**2))) for A in fields]
    return _gci(*qo)


def _qatorlar_gci(solutions):
    f20 = solutions[0]
    f40 = oqir(solutions[1], 20)
    f80 = oqir(solutions[2], 20)
    records = []
    for k in range(3):
        for j in range(20):
            for i in range(20):
                gci = _gci(f80[k, j, i], f40[k, j, i], f20[k, j, i])
                records.append(
                    {
                        "qatlam": k + 1,
                        "j": j,
                        "i": i,
                        "f20_m": float(f20[k, j, i]),
                        "f40_20_ortacha_m": float(f40[k, j, i]),
                        "f80_20_ortacha_m": float(f80[k, j, i]),
                        **gci,
                    }
                )
    return records


def _nuqta_gci(solutions):
    levels = [(20, solutions[0]), (40, solutions[1]), (80, solutions[2])]
    rows = []
    for n_point, (x, y) in enumerate(NUQTALAR, start=1):
        for k in range(3):
            vals = [
                _qiymat_nuqtada(A[k], n, x, y)
                for n, A in levels
            ]
            gci = _gci(vals[2], vals[1], vals[0])
            rows.append(
                {
                    "nuqta": n_point,
                    "x_m": x,
                    "y_m": y,
                    "qatlam": k + 1,
                    "f20_m": vals[0],
                    "f40_m": vals[1],
                    "f80_m": vals[2],
                    **gci,
                }
            )
    return rows


def _valid_summary(records, key):
    values = [r[key] for r in records if r[key] is not None]
    if not values:
        return {"mediana": None, "minimum": None, "maksimum": None}
    return {
        "mediana": float(np.median(values)),
        "minimum": float(np.min(values)),
        "maksimum": float(np.max(values)),
    }


def _bajarish(uzilishli=False):
    solution = []
    for n, M, tau in BOSQICHLAR:
        A = (
            _yechim_uzilishli(n, tau, M)
            if uzilishli
            else yechim_silliq(n, tau, M)[0]
        )
        solution.append(A)
        print(
            "uzilishli" if uzilishli else "silliq",
            "n, M, tau =", n, M, tau,
            flush=True,
        )
    n, M, tau = ETALON
    ref = (
        _yechim_uzilishli(n, tau, M)
        if uzilishli
        else yechim_silliq(n, tau, M)[0]
    )
    return solution, ref


def _holat_hisobla(uzilishli=False):
    solutions, ref = _bajarish(uzilishli)
    rmse, maxerr = _xato_qatori(solutions, ref)
    p_rmse = _daraja(rmse[2], rmse[1], rmse[0])
    p_max = _daraja(maxerr[2], maxerr[1], maxerr[0])
    cell_gci = _qatorlar_gci(solutions)
    point_gci = _nuqta_gci(solutions)
    field_gci = _maydon_gci(solutions)
    return {
        "holat": "uzilishli" if uzilishli else "silliq",
        "n": [x[0] for x in BOSQICHLAR],
        "M": [x[1] for x in BOSQICHLAR],
        "tau_sut": [x[2] for x in BOSQICHLAR],
        "etalon": {
            "n": ETALON[0],
            "M": ETALON[1],
            "tau_sut": ETALON[2],
        },
        "rmse_etalon_m": rmse,
        "max_xato_etalon_m": maxerr,
        "p_rmse_20_40_80": p_rmse,
        "p_max_20_40_80": p_max,
        "gci_umumiy_maydon": field_gci,
        "gci_fine_foiz": (
            None if field_gci["gci_fine"] is None
            else 100.0 * field_gci["gci_fine"]
        ),
        "asimptotik_nisbat": field_gci["asimptotik_nisbat"],
        "yacheykalar_gci": cell_gci,
        "yacheyka_gci_tebranuvchi_soni": sum(
            1 for x in cell_gci if x["tebranuvchi"]
        ),
        "yacheyka_gci_valid_p_soni": sum(
            1 for x in cell_gci if x["p"] is not None
        ),
        "nuqtalar_gci": point_gci,
        "nuqtalar": [
            {"x_m": x, "y_m": y} for x, y in NUQTALAR
        ],
    }


def _csv_yoz(result):
    out = ROOT / "natijalar" / "csv"
    out.mkdir(parents=True, exist_ok=True)
    detail = []
    points = []
    for state in result["holatlar"]:
        for row in state["yacheykalar_gci"]:
            detail.append({"holat": state["holat"], **row})
        for row in state["nuqtalar_gci"]:
            points.append({"holat": state["holat"], **row})
    for filename, rows in (
        ("t20_gci_yacheykalar.csv", detail),
        ("t20_gci_nuqtalar.csv", points),
    ):
        with (out / filename).open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    summary = []
    for state in result["holatlar"]:
        summary.append(
            {
                "holat": state["holat"],
                "rmse_m": state["rmse_etalon_m"],
                "max_xato_m": state["max_xato_etalon_m"],
                "p_rmse_20_40_80": state["p_rmse_20_40_80"],
                "p_max_20_40_80": state["p_max_20_40_80"],
                "gci_fine_foiz": state["gci_fine_foiz"],
                "asimptotik_nisbat": state["asimptotik_nisbat"],
                "yacheyka_gci_tebranuvchi_soni": state[
                    "yacheyka_gci_tebranuvchi_soni"
                ],
            }
        )
    with (out / "t20_gci_jamlanma.csv").open(
        "w", newline="", encoding="utf-8-sig"
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)


def main():
    states = [_holat_hisobla(False), _holat_hisobla(True)]
    expected_rmse = [9.139237130378028e-4, 2.1597375586862472e-4,
                     4.309546202397916e-5]
    expected_p = [2.081217732377618, 2.3252481475761053]
    smooth = states[0]
    comparison = {
        "t14_bilan_rmse_m_mos": all(
            abs(a - b) <= 5e-12
            for a, b in zip(smooth["rmse_etalon_m"], expected_rmse)
        ),
        "t14_bilan_tartib_mos": all(
            abs(a - b) <= 5e-7
            for a, b in zip(smooth["p_rmse_20_40_80"], expected_p)
        ),
        "kutilgan_rmse_m": expected_rmse,
        "kutilgan_rmse_tartibi": expected_p,
        "silliq_rmse_20_40_80_m": smooth["rmse_etalon_m"],
        "silliq_tartib_rmse_20_40_80": smooth["p_rmse_20_40_80"],
    }
    if not comparison["t14_bilan_rmse_m_mos"]:
        raise RuntimeError("T20 silliq holati T14 RMSE qiymatlarini takrorlamadi.")
    if not comparison["t14_bilan_tartib_mos"]:
        raise RuntimeError("T20 silliq holati T14 tartiblarini takrorlamadi.")
    result = {
        "usul": {
            "gci_tartib": "p=ln((f3-f2)/(f2-f1))/ln(2), f1=80, f2=40, f3=20",
            "gci_fine": "1.25*abs(f2-f1)/(2**p-1)/abs(f1)",
            "asimptotik": "GCI_23/(2**p*GCI_12)",
            "gci_fine_qiymati": "uch qatlamdagi 20x20 maydon naporlarining umumiy RMS ko‘rsatkichi",
            "nuqtalar_m": NUQTALAR,
        },
        "t14_qayta_tasdiq": comparison,
        "holatlar": states,
    }
    outjson = ROOT / "natijalar" / "json" / "t20_gci.json"
    outjson.parent.mkdir(parents=True, exist_ok=True)
    outjson.write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    _csv_yoz(result)
    for state in states:
        print(
            state["holat"],
            "RMSE=", state["rmse_etalon_m"],
            "maksimal xato=", state["max_xato_etalon_m"],
            "p(RMSE)=", state["p_rmse_20_40_80"],
            "p(max)=", state["p_max_20_40_80"],
            "GCI fine (%)=", state["gci_fine_foiz"],
            "asimptotik nisbat=", state["asimptotik_nisbat"],
            "tebranuvchi yacheykalar=", state["yacheyka_gci_tebranuvchi_soni"],
        )
    print("T14 bilan moslik:", comparison)


if __name__ == "__main__":
    main()
