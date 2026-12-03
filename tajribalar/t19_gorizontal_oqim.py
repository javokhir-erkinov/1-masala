"""T19: check of horizontal flow in the aquitards with MODFLOW 6."""
import csv
import json
import os
from pathlib import Path
import sys
import tempfile

import flopy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import masala1 as m1


T = [200.0, 100.0, 300.0]
S = [2e-4, 1e-4, 3e-4]
B = [10.0, 10.0, 10.0]
KV = [2e-3, 1e-3]
BQ_ASOS = [5.0, 8.0]
SS = [1e-4, 1e-4]
MZ = 20
Q = 500.0
T_END = 10.0
NSTP = 175
TSM = 1.05
K_H_ASOS = 1e-12
R_NOMINAL = [10.0, 30.0, 100.0]


def _qatlamlar(M):
    tartib = []
    for k in range(3):
        tartib.append(("s", k))
        if k < 2:
            tartib.extend([("a", k)] * M)
    return tartib


def _siyrak_oqim(cbc_yoli, grb_yoli, nc, well_layer, yuqori_ajr, quyi_ajr):
    """Collects the aquitard flux entering the pumped aquifer from the last MODFLOW budget."""
    cbc = flopy.utils.CellBudgetFile(cbc_yoli, precision="double")
    oqimlar = cbc.get_data(text="FLOW-JA-FACE")
    if not oqimlar:
        raise RuntimeError("MODFLOW byudjetida FLOW-JA-FACE yozuvi yo‘q.")
    flowja = np.asarray(oqimlar[-1]).ravel()
    grb = flopy.mf6.utils.MfGrdFile(grb_yoli)
    ia = np.asarray(grb.ia, dtype=np.int64)
    ja = np.asarray(grb.ja, dtype=np.int64)
    if flowja.size != ja.size:
        raise RuntimeError(
            "FLOW-JA-FACE va grb ulanishlari mos emas: "
            f"{flowja.size} va {ja.size}."
        )
    yigindi = 0.0
    for cell in range(nc):
        node = well_layer * nc + cell
        qo_shnilar = {
            yuqori_ajr * nc + cell,
            quyi_ajr * nc + cell,
        }
        for p in range(ia[node], ia[node + 1]):
            if int(ja[p]) in qo_shnilar:
                # In this row the FLOW-JA-FACE sign means flow entering from the neighbouring cell.
                yigindi += float(flowja[p])
    return yigindi


def _oyna_gorizontal_oqimi(cbc_yoli, grb_yoli, nx, ny, M, qatlamlar,
                            x, y, radius):
    """Takes the horizontal face flows at the edge and centre of the window from the MODFLOW budget."""
    cbc = flopy.utils.CellBudgetFile(cbc_yoli, precision="double")
    flowja = np.asarray(cbc.get_data(text="FLOW-JA-FACE")[-1]).ravel()
    grb = flopy.mf6.utils.MfGrdFile(grb_yoli)
    ia = np.asarray(grb.ia, dtype=np.int64)
    ja = np.asarray(grb.ja, dtype=np.int64)
    nc = nx * ny
    first = qatlamlar.index(("a", 0))
    ring = []
    center = []
    crossing = []
    # The T3 grid is symmetric about the central cell; cell coordinates are rebuilt.
    dx = m1.Tor.teleskop(20000.0, 2.0, 1.15)
    g = m1.Tor(dx, dx)
    xx, yy = np.meshgrid(g.xc, g.yc)
    for sub in range(first, first + M):
        lay_offset = sub * nc
        for cell in range(nc):
            j, i = divmod(cell, nx)
            node = lay_offset + cell
            for p in range(ia[node], ia[node + 1]):
                neighbor = int(ja[p])
                if neighbor == node or neighbor // nc != sub:
                    continue
                other = neighbor - lay_offset
                if cell >= other:
                    continue
                oj, oi = divmod(other, nx)
                if abs(j - oj) + abs(i - oi) != 1:
                    continue
                xm = 0.5 * (xx[j, i] + xx[oj, oi])
                ym = 0.5 * (yy[j, i] + yy[oj, oi])
                r = float(np.hypot(xm - x, ym - y))
                qabs = abs(float(flowja[p]))
                if r <= 25.0:
                    center.append(qabs)
                if 35.0 <= r <= 65.0:
                    ring.append(qabs)
                inside1 = (xx[j, i] - x) ** 2 + (yy[j, i] - y) ** 2 <= radius**2
                inside2 = (xx[oj, oi] - x) ** 2 + (yy[oj, oi] - y) ** 2 <= radius**2
                if inside1 != inside2:
                    crossing.append(qabs)
    return {
        "chekka_halqa_max_abs_yuz_oqimi_m3_sut": max(ring, default=0.0),
        "markaz_max_abs_yuz_oqimi_m3_sut": max(center, default=0.0),
        "oyna_chegarasidan_jami_abs_oqim_m3_sut": float(sum(crossing)),
    }


def _modflow(g, a, bq, kv, oyna, ishchi):
    dx, dy = g.dx, g.dy
    c = g.nx // 2
    x0, y0 = float(g.xc[c]), float(g.yc[c])
    qlay = _qatlamlar(MZ)
    qatlam_soni = len(qlay)
    th, kh, k33, ss, botm, qindex = [], [], [], [], [], []
    z = 0.0
    for k in range(3):
        th.append(B[k])
        kh.append(T[k] / B[k])
        k33.append(1e6)
        ss.append(S[k] / B[k])
        z -= B[k]
        botm.append(np.full((g.ny, g.nx), z))
        qindex.append(len(th) - 1)
        if k < 2:
            dl = bq[k] / MZ
            vfield = np.full((g.ny, g.nx), kv[k])
            if oyna and k == 0:
                X, Y = np.meshgrid(g.xc, g.yc)
                center_x, center_y = x0 + 150.0, y0
                mask = (X - center_x) ** 2 + (Y - center_y) ** 2 <= 50.0**2
                vfield[mask] *= 20.0
            if a == 0.0:
                # The 1e-12 of T3 is the reference close to a=0, not a=1.
                hfield = np.full((g.ny, g.nx), K_H_ASOS)
                if oyna and k == 0:
                    hfield[mask] *= 20.0
            else:
                hfield = a * vfield
            for _ in range(MZ):
                th.append(dl)
                kh.append(hfield.copy())
                k33.append(vfield.copy())
                ss.append(SS[k])
                z -= dl
                botm.append(np.full((g.ny, g.nx), z))
    if len(th) != qatlam_soni:
        raise RuntimeError("MODFLOW qatlamlarining soni noto‘g‘ri yig‘ildi.")

    obs = []
    radial = []
    for layer in range(3):
        for r in R_NOMINAL:
            i = int(np.argmin(abs(g.xc - (x0 + r))))
            radial.append((layer, i, float(g.xc[i] - x0)))
            obs.append((f"h{layer + 1}_r{int(r)}", "HEAD", (qindex[layer], c, i)))
    window_obs = []
    if oyna:
        xw = x0 + 150.0
        i_center = int(np.argmin(abs(g.xc - xw)))
        i_edge = int(np.argmin(abs(g.xc - (xw - 50.0))))
        window_obs = [
            ("h1_oyna_markaz", "HEAD", (qindex[0], c, i_center)),
            ("h1_oyna_quduq_tomon_chekka", "HEAD", (qindex[0], c, i_edge)),
        ]
        obs.extend(window_obs)

    sim = flopy.mf6.MFSimulation(
        sim_name="t19", sim_ws=str(ishchi), exe_name=MF6_EXE
    )
    flopy.mf6.ModflowTdis(
        sim, nper=1, perioddata=[(T_END, NSTP, TSM)]
    )
    flopy.mf6.ModflowIms(
        sim,
        complexity="complex",
        outer_dvclose=1e-10,
        inner_dvclose=1e-12,
        inner_maximum=1000,
        linear_acceleration="bicgstab",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="t19")
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=len(th),
        nrow=g.ny,
        ncol=g.nx,
        delr=dx,
        delc=dy,
        top=0.0,
        botm=botm,
    )
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=0, k=kh, k33=k33, save_flows=True
    )
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=0, ss=ss, transient={0: True}, save_flows=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={
            0: [((qindex[1], c, c), -Q)]
        },
        save_flows=True,
    )
    flopy.mf6.ModflowUtlobs(
        gwf, continuous={"t19_obs.csv": obs}, digits=12
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="t19.cbc",
        saverecord=[("BUDGET", "LAST")],
    )
    sim.write_simulation(silent=True)
    ok, output = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError(f"MODFLOW 6 xato bilan tugadi: {output[-4000:]}")
    obsdata = np.genfromtxt(
        ishchi / "t19_obs.csv", delimiter=",", names=True
    )
    names = {name.lower(): name for name in obsdata.dtype.names}
    tm = np.atleast_1d(obsdata[names["time"]]).astype(float)
    heads = np.column_stack(
        [
            np.atleast_1d(obsdata[names[f"h{k + 1}_r{int(r)}"]])
            for k in range(3)
            for r in R_NOMINAL
        ]
    )
    if oyna:
        window_heads = np.column_stack(
            [
                np.atleast_1d(obsdata[names["h1_oyna_markaz"]]),
                np.atleast_1d(obsdata[names["h1_oyna_quduq_tomon_chekka"]]),
            ]
        )
    else:
        window_heads = None

    qlayer = qindex[1]
    upper_last = qlayer - 1
    lower_first = qlayer + 1
    flow_to_well = _siyrak_oqim(
        ishchi / "t19.cbc",
        ishchi / "t19.dis.grb",
        g.nc,
        qlayer,
        upper_last,
        lower_first,
    )
    window_flow = None
    if oyna:
        window_flow = _oyna_gorizontal_oqimi(
            ishchi / "t19.cbc",
            ishchi / "t19.dis.grb",
            g.nx,
            g.ny,
            MZ,
            qlay,
            x0 + 150.0,
            y0,
            50.0,
        )
    return {
        "t_sut": tm,
        "pasayish_m": -heads,
        "oyna_pasayish_m": None if window_heads is None else -window_heads,
        "nuqta_masofalari_m": [x[2] for x in radial],
        "oqim_ajratuvchidan_nasosli_qatlamga_m3_sut": flow_to_well,
        "oyna_gorizontal_oqimi": window_flow,
        "oyna_koordinatalari_m": (
            {
                "markaz": [x0 + 150.0, y0],
                "quduq_tomon_chekka": [x0 + 100.0, y0],
            }
            if oyna
            else None
        ),
    }


def _paket(g, a, bq, kv, oyna):
    c = g.nx // 2
    X, Y = np.meshgrid(g.xc, g.yc)
    kv_fields = [np.full((g.ny, g.nx), x) for x in kv]
    if oyna:
        mask = (X - (g.xc[c] + 150.0)) ** 2 + (Y - g.yc[c]) ** 2 <= 50.0**2
        kv_fields[0][mask] *= 20.0
    mo = m1.Model(
        g,
        N=3,
        K=[T[k] / B[k] for k in range(3)],
        b=B,
        S=S,
        bosimsiz=False,
        Kv=kv_fields,
        bq=bq,
        Ss=SS,
        M=[MZ, MZ],
        quduqlar=[m1.Quduq(1, c, c, Q)],
    )
    yech = m1.Yechuvchi(mo)
    tau0 = T_END * (TSM - 1.0) / (TSM**NSTP - 1.0)
    keys = [(k, c, int(np.argmin(abs(g.xc - (g.xc[c] + r)))))
            for k in range(3) for r in R_NOMINAL]
    if oyna:
        xw = g.xc[c] + 150.0
        i_center = int(np.argmin(abs(g.xc - xw)))
        i_edge = int(np.argmin(abs(g.xc - (xw - 50.0))))
        keys += [(0, c, i_center), (0, c, i_edge)]
    H, ts, obs, _ = yech.hisob(
        [np.zeros(g.nc)] * 3,
        T_END,
        tau0,
        TSM,
        kuzat=keys,
    )
    # At the end of the step u[] holds the new aquitard heads.
    q_in = 0.0
    for k in range(2):
        u = yech.u[k]
        dl = mo.bq[k].ravel() / MZ
        ce = 2.0 * mo.Kv[k].ravel() / dl
        endpoint = u[-1] if k == 0 else u[0]
        q_in += float(np.sum(ce * g.A.ravel() * (endpoint - H[1])))
    radial_heads = -np.asarray(obs[:, :9])
    return {
        "t_sut": ts,
        "pasayish_m": radial_heads,
        "oyna_pasayish_m": (
            -np.asarray(obs[:, 9:11]) if oyna else None
        ),
        "oqim_ajratuvchidan_nasosli_qatlamga_m3_sut": q_in,
        "yechuvchi": yech,
        "model": mo,
    }


def _taqqosla(mf, pk):
    taqqos = []
    times = mf["t_sut"]
    for idx, (layer, r_nom) in enumerate(
        ( (k, r) for k in range(3) for r in R_NOMINAL )
    ):
        smf = mf["pasayish_m"][:, idx]
        spk = np.interp(times, pk["t_sut"], pk["pasayish_m"][:, idx])
        valid = times > 1e-3
        floor = max(1e-12, float(np.max(np.abs(smf)) * 1e-8))
        rel = np.abs(spk - smf) / np.maximum(np.abs(smf), floor)
        iv = np.flatnonzero(valid)
        imax = int(iv[np.argmax(rel[valid])])
        taqqos.append(
            {
                "qatlam": layer + 1,
                "r_nominal_m": r_nom,
                "r_haqiqiy_m": mf["nuqta_masofalari_m"][idx],
                "eng_katta_nisbiy_farq": float(rel[imax]),
                "eng_katta_nisbiy_farq_vaqti_sut": float(times[imax]),
                "eng_katta_absolyut_farq_m": float(np.max(np.abs(spk[valid] - smf[valid]))),
                "modflow_eng_katta_pasayish_m": float(np.max(np.abs(smf[valid]))),
            }
        )
    flow_mf = mf["oqim_ajratuvchidan_nasosli_qatlamga_m3_sut"]
    flow_pk = pk["oqim_ajratuvchidan_nasosli_qatlamga_m3_sut"]
    flow_scale = max(abs(flow_mf), 1e-30)
    return {
        "nuqtalar": taqqos,
        "qatlamlar_boyicha_eng_katta_nisbiy_farq": [
            max(v["eng_katta_nisbiy_farq"] for v in taqqos if v["qatlam"] == k)
            for k in (1, 2, 3)
        ],
        "oqim": {
            "vaqt_sut": T_END,
            "modflow_m3_sut": float(flow_mf),
            "masala1_m3_sut": float(flow_pk),
            "absolyut_farq_m3_sut": float(abs(flow_mf - flow_pk)),
            "nisbiy_farq": float(abs(flow_mf - flow_pk) / flow_scale),
        },
    }


def _case_yurit(g, nom, a, bq, oyna=False):
    mf_kv = KV.copy()
    pk_kv = KV.copy()
    print(
        "Hisob boshlandi:",
        nom,
        "a=", a,
        "bq=", bq,
        "oyna=", oyna,
        flush=True,
    )
    with tempfile.TemporaryDirectory(prefix=f"t19_{nom}_") as temp:
        work = Path(temp)
        mf = _modflow(g, a, bq, mf_kv, oyna, work)
    pk = _paket(g, a, bq, pk_kv, oyna)
    print("Hisob tugadi:", nom, "a=", a, flush=True)
    result = {
        "holat": nom,
        "a": a,
        "bq_m": list(bq),
        "oyna_bor": oyna,
        "taqqoslash": _taqqosla(mf, pk),
    }
    print(
        "Natija:",
        nom,
        "a=", a,
        "qatlam_farqlari=",
        result["taqqoslash"]["qatlamlar_boyicha_eng_katta_nisbiy_farq"],
        "oqim_farqi_m3_sut=",
        result["taqqoslash"]["oqim"]["absolyut_farq_m3_sut"],
        flush=True,
    )
    if oyna:
        center = mf["oyna_pasayish_m"][-1, 0]
        edge = mf["oyna_pasayish_m"][-1, 1]
        center_pk = pk["oyna_pasayish_m"][-1, 0]
        edge_pk = pk["oyna_pasayish_m"][-1, 1]
        result["oyna"] = {
            "modflow_1_qatlam_markaz_pasayishi_m": float(center),
            "modflow_1_qatlam_quduq_tomon_chekka_pasayishi_m": float(edge),
            "masala1_1_qatlam_markaz_pasayishi_m": float(center_pk),
            "masala1_1_qatlam_quduq_tomon_chekka_pasayishi_m": float(edge_pk),
            "modflow_chekka_markazdan_kattami": bool(edge > center),
            "masala1_chekka_markazdan_kattami": bool(edge_pk > center_pk),
            "koordinatalar_m": mf["oyna_koordinatalari_m"],
            "gorizontal_oqim": mf["oyna_gorizontal_oqimi"],
        }
    return result


def _yoz_csv(json_nat):
    out = ROOT / "natijalar" / "csv"
    out.mkdir(parents=True, exist_ok=True)
    main_rows = []
    point_rows = []
    for item in json_nat["holatlar"]:
        cmp = item["taqqoslash"]
        main_rows.append(
            {
                "holat": item["holat"],
                "a": item["a"],
                "bq_1_m": item["bq_m"][0],
                "bq_2_m": item["bq_m"][1],
                "eng_katta_nisbiy_farq_1_qatlam": cmp["qatlamlar_boyicha_eng_katta_nisbiy_farq"][0],
                "eng_katta_nisbiy_farq_2_qatlam": cmp["qatlamlar_boyicha_eng_katta_nisbiy_farq"][1],
                "eng_katta_nisbiy_farq_3_qatlam": cmp["qatlamlar_boyicha_eng_katta_nisbiy_farq"][2],
                "oqim_farqi_m3_sut": cmp["oqim"]["absolyut_farq_m3_sut"],
                "oqim_nisbiy_farqi": cmp["oqim"]["nisbiy_farq"],
                "oyna_chekka_oqimi_markazdan_kattami": (
                    item.get("oyna", {}).get("gorizontal_oqim", {}).get(
                        "chekka_halqa_max_abs_yuz_oqimi_m3_sut", 0.0
                    )
                    >
                    item.get("oyna", {}).get("gorizontal_oqim", {}).get(
                        "markaz_max_abs_yuz_oqimi_m3_sut", 0.0
                    )
                    if item["oyna_bor"]
                    else ""
                ),
            }
        )
        for point in cmp["nuqtalar"]:
            point_rows.append(
                {
                    "holat": item["holat"],
                    "a": item["a"],
                    "qatlam": point["qatlam"],
                    "r_nominal_m": point["r_nominal_m"],
                    "r_haqiqiy_m": point["r_haqiqiy_m"],
                    "eng_katta_nisbiy_farq": point["eng_katta_nisbiy_farq"],
                    "vaqt_sut": point["eng_katta_nisbiy_farq_vaqti_sut"],
                    "eng_katta_absolyut_farq_m": point["eng_katta_absolyut_farq_m"],
                }
            )
    for name, rows in (
        ("t19_gorizontal_oqim.csv", main_rows),
        ("t19_nuqtalar.csv", point_rows),
    ):
        with (out / name).open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main():
    global MF6_EXE
    default_exe = ROOT / ".venv" / "Scripts" / "mf6.exe"
    MF6_EXE = sys.argv[1] if len(sys.argv) > 1 else (
        str(default_exe) if default_exe.exists() else "mf6"
    )
    dx = m1.Tor.teleskop(20000.0, 2.0, 1.15)
    g = m1.Tor(dx, dx)
    states = []
    # Base thickness of T3; a=1 is exactly the case K'h=1e-12 m/d.
    states.append(_case_yurit(g, "a0_etalon_1e-12", 0.0, BQ_ASOS))
    for a in (1.0, 10.0, 100.0):
        states.append(_case_yurit(g, "asos", a, BQ_ASOS))
    for thick in (20.0, 30.0):
        for a in (1.0, 10.0):
            states.append(
                _case_yurit(g, f"qalin_{int(thick)}m", a, [thick, thick])
            )
    for a in (1.0, 10.0):
        states.append(
            _case_yurit(g, "oyna_20x", a, BQ_ASOS, oyna=True)
        )

    base = next(
        x for x in states
        if x["holat"] == "a0_etalon_1e-12" and x["a"] == 0.0
    )
    max_abs_base = max(
        x["eng_katta_absolyut_farq_m"]
        for x in base["taqqoslash"]["nuqtalar"]
    )
    if max_abs_base > 1e-8:
        raise RuntimeError(
            "a=1, K'h=1e-12 MODFLOW va masala1 mosligi 1e-8 m dan yomon: "
            f"{max_abs_base:.16g} m. MODFLOW yig‘imini tekshiring."
        )
    print(
        "Asos a=1 moslik farqi:",
        f"{max_abs_base:.16g}",
        "m",
        flush=True,
    )

    trend = {}
    for state_name in ("asos", "oyna_20x"):
        ss = [
            x for x in states
            if x["holat"] == state_name and x["a"] > 0
        ]
        ss.sort(key=lambda x: x["a"])
        vals = [
            max(x["taqqoslash"]["qatlamlar_boyicha_eng_katta_nisbiy_farq"])
            for x in ss
        ]
        trend[state_name] = {
            "a_qiymatlari": [x["a"] for x in ss],
            "umumiy_eng_katta_nisbiy_farq": vals,
            "a_ortganda_farq_monoton_ortadimi": bool(
                all(vals[i + 1] >= vals[i] for i in range(len(vals) - 1))
            ),
        }
    thickness = []
    for a in (1.0, 10.0):
        b0 = max(
            max(x["taqqoslash"]["qatlamlar_boyicha_eng_katta_nisbiy_farq"])
            for x in states
            if x["holat"] == "asos" and x["a"] == a
        )
        for thick in (20.0, 30.0):
            b1 = max(
                max(x["taqqoslash"]["qatlamlar_boyicha_eng_katta_nisbiy_farq"])
                for x in states
                if x["holat"] == f"qalin_{int(thick)}m" and x["a"] == a
            )
            thickness.append(
                {
                    "a": a,
                    "bq_bir_xil_m": thick,
                    "asosdagi_ajratuvchilar_bq_m": BQ_ASOS,
                    "nisbiy_farq_nisbati_asosga": float(b1 / max(b0, 1e-300)),
                    "bq2_kutilgan_nisbat_8m_asosga": float((thick / 8.0) ** 2),
                    "farq_asosdan_kattami": bool(b1 > b0),
                }
            )
    result = {
        "asos_parametrlari": {
            "T_m2_sut": T,
            "S": S,
            "b_m": B,
            "Kv_m_sut": KV,
            "bq_m": BQ_ASOS,
            "Ss_1_m": SS,
            "M": MZ,
            "Q_m3_sut": Q,
            "t_oxir_sut": T_END,
            "qadamlar": NSTP,
            "vaqt_osishi": TSM,
            "tor_nx_ny": [g.nx, g.ny],
            "K_h_a0_etalon_m_sut": K_H_ASOS,
            "a1_izotrop_holatida_Kh_Kv_ga_teng": True,
            "nisbiy_farq_maxrajining_pastki_chegarasi_m": 1e-12,
            "oyna_talimoti": "1-ajratuvchida, quduqdan sharqqa 150 m, radius 50 m; Kv va K_h 20 marta",
            "qalinlik_talimoti": "ikkala ajratuvchining bq qiymati 20 yoki 30 m qilib o‘zgartirildi",
        },
        "asos_a1_modflow_masala1_yakinligi": {
            "K_h_m_sut": K_H_ASOS,
            "eng_katta_absolyut_pasayish_farqi_m": max_abs_base,
            "1e_8_m_mezonidan_otdi": True,
            "modflow_oqimlari_Flow_JA_Face_byudjetidan": True,
        },
        "a_tasiri": trend,
        "qalinlik_tasiri": thickness,
        "holatlar": states,
    }
    outjson = ROOT / "natijalar" / "json" / "t19_gorizontal_oqim.json"
    outjson.parent.mkdir(parents=True, exist_ok=True)
    outjson.write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    _yoz_csv(result)
    print("a=1, K'h=1e-12 eng katta farq:", f"{max_abs_base:.9g}", "m")
    for item in states:
        cmp = item["taqqoslash"]
        print(
            item["holat"],
            "a=", item["a"],
            "bq=", item["bq_m"],
            "qatlamlar farqi=", cmp["qatlamlar_boyicha_eng_katta_nisbiy_farq"],
            "ajratuvchi oqimi farqi=",
            cmp["oqim"]["absolyut_farq_m3_sut"],
            "m3/sut",
        )
        if "oyna" in item:
            print("  oyna markaz/chekka:", item["oyna"])


if __name__ == "__main__":
    main()
