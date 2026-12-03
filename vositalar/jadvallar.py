"""Builds the article tables from the computed results (natijalar/json).
Run: python vositalar/jadvallar.py
Output: natijalar/jadvallar/jadval_<N>.csv and natijalar/jadvallar/jadvallar.md (all tables in one file).
If a JSON file is missing, that table is skipped and this is reported on screen."""
import csv, json, os

J = os.path.join("natijalar", "json")
P = os.path.join("natijalar", "jadvallar")
os.makedirs(P, exist_ok=True)
md = ["# 1-masala: maqola jadvallari (hisob natijalaridan)", ""]


def yukla(nom):
    yol = os.path.join(J, nom + ".json")
    if not os.path.exists(yol):
        print(f"YO'Q: {yol} (avval tegishli skriptni ishga tushiring)")
        return None
    return json.load(open(yol, encoding="utf-8"))


def e(v, n=2):
    return "" if v is None or v == "" else f"{v:.{n}e}"


def yoz(raqam, sarlavha, ustunlar, qatorlar, manba):
    with open(os.path.join(P, f"jadval_{raqam}.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f); w.writerow(ustunlar); w.writerows(qatorlar)
    md.extend([f"## {raqam}-jadval. {sarlavha}", "", f"Manba: `{manba}`", "",
               "| " + " | ".join(ustunlar) + " |", "|" + "---|" * len(ustunlar)])
    md.extend("| " + " | ".join(str(c) for c in q) + " |" for q in qatorlar)
    md.append("")
    print(f"{raqam}-jadval: {os.path.join(P, f'jadval_{raqam}.csv')}")


d = yukla("t0_ajratuvchi_ustun")
if d:
    q = [[M, e(x), "" if i == 0 else f"{d['tartib'][i - 1]:.2f}"] for i, (M, x) in enumerate(zip(d["M"], d["nisbiy_xato"]))]
    yoz(2, "Ajratuvchi ustuni: t = 0,5 sut da q+ ning nisbiy xatosi", ["M", "q+ nisbiy xatosi", "kuzatilgan tartib"], q,
        "tajribalar/t0_ajratuvchi_ustun.py")

d = yukla("t9_alohida_yaqinlashish")
if d:
    a, b, c = d["dx"], d["delta"], d["tau"]
    n = max(len(a["n"]), len(b["M"]), len(c["tau"]))
    q = []
    for i in range(n):
        r = []
        for blok, kal in ((a, "n"), (b, "M"), (c, "tau")):
            if i < len(blok[kal]):
                v = blok[kal][i]
                r += [f"{v} x {v}" if kal == "n" else v, e(blok["rmse_m"][i]), "" if i == 0 else f"{blok['tartib'][i - 1]:.2f}"]
            else:
                r += ["", "", ""]
        q.append(r)
    yoz(3, "Bog'langan sxemaning har bir parametr bo'yicha alohida yaqinlashishi, t = 5 sut",
        ["n x n", "xato (m)", "tartib", "M", "xato (m)", "tartib", "tau (sut)", "xato (m)", "tartib"], q,
        "tajribalar/t9_alohida_yaqinlashish.py")

d = yukla("t4_dalem")
if d:
    kw, s0, s1 = d["kruseman_walton"]["parametrlar"], d["sigimsiz"]["parametrlar"], d["sigimli"]["parametrlar"]
    q = [["Walton tip egri chizig'i", f"{kw['KD']:.0f}", e(kw["S"]), f"{kw['c']:.0f}", "", f"{d['kruseman_walton']['RMSE_m'] * 1e3:.2f}"],
         ["elastik suv berishi hisobga olinmagan, eng kichik kvadratlar", f"{s0['KD']:.0f}", e(s0["S"]), f"{s0['c']:.0f}", "",
          f"{d['sigimsiz']['RMSE_m'] * 1e3:.2f}"],
         ["elastik suv berishi hisobga olingan, eng kichik kvadratlar", f"{s1['KD']:.0f}", e(s1["S"]), f"{s1['c']:.0f}", e(s1["Sp"], 1),
          f"{d['sigimli']['RMSE_m'] * 1e3:.2f}"]]
    yoz(4, "Dalem tajribasi: parametrlar va o'rtacha kvadratik farq", ["Talqin", "T (m2/sut)", "S", "c (sut)", "S'", "RMSE (mm)"], q,
        "tajribalar/t4_dalem.py")

d = yukla("t12_sath_kechikishi")
if d:
    nomlar = {"oyna": "oyna", "quduq_1262": "quduq ustida", "quduq_762": "quduq ustida", "chekka": "g'arb"}
    q = []
    for k in ("oyna", "quduq_1262", "quduq_762", "chekka"):
        p = d["nuqtalar"][k]
        q.append([f"{nomlar[k]} ({p['x']}, {p['y']})", f"{p['t_c1_sut']:.0f}",
                  f"{p['t_1sm_sigimli']:.1f} / {p['t_1sm_sigimsiz']:.1f}", f"{p['t_1sm_sigimli'] / p['t_1sm_sigimsiz']:.1f}",
                  f"{p['s_365_sigimli_m'] * 100:.2f} / {p['s_365_sigimsiz_m'] * 100:.2f}", f"{p['kamayish_365_nisbiy'] * 100:.1f}%"])
    yoz(6, "Qalin ajratuvchilar: to'rt nuqtada bosimsiz qatlam sathining javobi",
        ["Nuqta (x, y), m", "t_c,1 (sut)", "1 sm ga yetish (sut): bilan / siz", "nisbat", "365 sut dagi pasayish (sm): bilan / siz",
         "elastik suv berishi tufayli kamayish"], q, "tajribalar/t12_sath_kechikishi.py")

# Verification results (quoted as numbers in the article text)
q = []
d = yukla("t1_etalon")
if d:
    for k in (1, 2, 3):
        x = max(p["nisbiy"] for p in d["nuqtalar"] if p["qatlam"] == k)
        q.append([f"sonli yechim va Laplas etaloni, {k}-qatlam (vaqt qadami o'sishi {d.get('osish', '')})",
                  "eng katta nisbiy farq", f"{x * 100:.2f}%", "tajribalar/t1_etalon.py"])
d = yukla("t3_modflow")
if d:
    for k in (1, 2, 3):
        pp = [p for p in d["nuqtalar"] if p["qatlam"] == k]
        q.append([f"sonli yechim va MODFLOW 6, {k}-qatlam", "eng katta farq (m)",
                  e(max(p["masala1_vs_modflow_max"] for p in pp)), "tajribalar/t3_modflow.py"])
        q.append([f"sonli yechim va Laplas etaloni, {k}-qatlam (vaqt qadami o'sishi 1.05)", "eng katta nisbiy farq",
                  f"{max(p['masala1_vs_laplas_nisbiy'] for p in pp) * 100:.2f}%", "tajribalar/t3_modflow.py"])
d = yukla("t11_ttim")
if d:
    pp = d["nuqtalar"]
    q.append([f"TTim {d.get('ttim_versiya', '')} va Laplas etaloni", "eng katta nisbiy farq (s_max ga)",
              e(max(p["ttim_vs_etalon_nisbiy"] for p in pp)), "tajribalar/t11_ttim.py"])
    q.append(["TTim va sonli yechim", "nisbiy farq (eng kichik / eng katta)",
              f"{min(p['ttim_vs_sonli_nisbiy'] for p in pp) * 100:.1f}% / {max(p['ttim_vs_sonli_nisbiy'] for p in pp) * 100:.1f}%",
              "tajribalar/t11_ttim.py"])
d = yukla("t7_maas_mlu")
if d:
    q.append(["Maas/Olsthoorn misoli", "etalondan eng katta farq", f"{d['maas']['max_farq_etalon']:.4f}", "tajribalar/t7_maas_mlu.py"])
    for r, v in d["mlu"]["nuqtalar"].items():
        q.append([f"MLU misoli, r = {r} m", "sonli / etalon / manba",
                  f"{v['sonli']:.5f} / {v['etalon_r_tor']:.5f} / {d['mlu']['manba'][r]}", "tajribalar/t7_maas_mlu.py"])
holat = {"sigimli": "elastik suv berishi hisobga olingan", "sigimsiz": "elastik suv berishi hisobga olinmagan",
         "geterogen": "K(x,y)", "birjinsli": "bir jinsli K"}
for nom, sarl in (("t6_qalin_ajratuvchi", "qalin ajratuvchilar"), ("t5_geterogen", "yupqa ajratuvchilar")):
    d = yukla(nom)
    if d:
        for k, v in d.items():
            if isinstance(v, dict) and "balans_nisbiy_max" in v:
                t = ", ".join(holat.get(x, x) for x in k.split("_"))
                q.append([f"{sarl}, {t}", "nisbiy balans xatosi (eng katta)", e(v["balans_nisbiy_max"]), f"tajribalar/{nom}.py"])
if q:
    yoz("tekshiruv", "Tekshiruv natijalari", ["Tekshiruv", "Ko'rsatkich", "Qiymat", "Skript"], q, "bir nechta")

md += ["## 5-jadval", "", "5-jadval (geterogen misol parametrlari) hisob natijasi emas: u `tajribalar/t5_geterogen.py` va "
       "`tajribalar/t6_qalin_ajratuvchi.py` dagi kirish qiymatlaridan olinadi.", ""]
open(os.path.join(P, "jadvallar.md"), "w", encoding="utf-8").write("\n".join(md))
print("Hammasi:", os.path.join(P, "jadvallar.md"))
