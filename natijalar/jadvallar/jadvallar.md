# 1-masala: maqola jadvallari (hisob natijalaridan)

## 2-jadval. Ajratuvchi ustuni: t = 0,5 sut da q+ ning nisbiy xatosi

Manba: `tajribalar/t0_ajratuvchi_ustun.py`

| M | q+ nisbiy xatosi | kuzatilgan tartib |
|---|---|---|
| 4 | 3.90e-02 |  |
| 8 | 8.47e-03 | 2.20 |
| 16 | 2.12e-03 | 2.00 |
| 32 | 5.85e-04 | 1.86 |

## 3-jadval. Bog'langan sxemaning har bir parametr bo'yicha alohida yaqinlashishi, t = 5 sut

Manba: `tajribalar/t9_alohida_yaqinlashish.py`

| n x n | xato (m) | tartib | M | xato (m) | tartib | tau (sut) | xato (m) | tartib |
|---|---|---|---|---|---|---|---|---|
| 20 x 20 | 1.09e-04 |  | 2 | 3.65e-04 |  | 0.5 | 8.01e-04 |  |
| 40 x 40 | 2.58e-05 | 2.08 | 4 | 9.00e-05 | 2.02 | 0.25 | 3.96e-04 | 1.02 |
| 80 x 80 | 5.16e-06 | 2.32 | 8 | 2.23e-05 | 2.01 | 0.125 | 1.94e-04 | 1.03 |
|  |  |  | 16 | 5.51e-06 | 2.02 | 0.0625 | 9.40e-05 | 1.05 |

## 4-jadval. Dalem tajribasi: parametrlar va o'rtacha kvadratik farq

Manba: `tajribalar/t4_dalem.py`

| Talqin | T (m2/sut) | S | c (sut) | S' | RMSE (mm) |
|---|---|---|---|---|---|
| Walton tip egri chizig'i | 1731 | 1.90e-03 | 468 |  | 6.90 |
| elastik suv berishi hisobga olinmagan, eng kichik kvadratlar | 1679 | 1.76e-03 | 333 |  | 5.87 |
| elastik suv berishi hisobga olingan, eng kichik kvadratlar | 1670 | 1.51e-03 | 377 | 1.1e-03 | 5.80 |

## 6-jadval. Qalin ajratuvchilar: to'rt nuqtada bosimsiz qatlam sathining javobi

Manba: `tajribalar/t12_sath_kechikishi.py`

| Nuqta (x, y), m | t_c,1 (sut) | 1 sm ga yetish (sut): bilan / siz | nisbat | 365 sut dagi pasayish (sm): bilan / siz | elastik suv berishi tufayli kamayish |
|---|---|---|---|---|---|
| oyna (1412.5, 662.5) | 45 | 11.7 / 3.3 | 3.6 | 9.17 / 9.90 | 7.4% |
| quduq ustida (1262.5, 512.5) | 900 | 34.5 / 13.4 | 2.6 | 6.67 / 7.46 | 10.6% |
| quduq ustida (762.5, 512.5) | 900 | 135.7 / 34.8 | 3.9 | 3.75 / 4.46 | 15.9% |
| g'arb (262.5, 812.5) | 900 | 288.5 / 148.5 | 1.9 | 1.24 / 1.51 | 18.0% |

## tekshiruv-jadval. Tekshiruv natijalari

Manba: `bir nechta`

| Tekshiruv | Ko'rsatkich | Qiymat | Skript |
|---|---|---|---|
| sonli yechim va Laplas etaloni, 1-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.22% | tajribalar/t1_etalon.py |
| sonli yechim va Laplas etaloni, 2-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.73% | tajribalar/t1_etalon.py |
| sonli yechim va Laplas etaloni, 3-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.33% | tajribalar/t1_etalon.py |
| sonli yechim va MODFLOW 6, 1-qatlam | eng katta farq (m) | 4.52e-10 | tajribalar/t3_modflow.py |
| sonli yechim va Laplas etaloni, 1-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.22% | tajribalar/t3_modflow.py |
| sonli yechim va MODFLOW 6, 2-qatlam | eng katta farq (m) | 3.61e-09 | tajribalar/t3_modflow.py |
| sonli yechim va Laplas etaloni, 2-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.74% | tajribalar/t3_modflow.py |
| sonli yechim va MODFLOW 6, 3-qatlam | eng katta farq (m) | 2.76e-10 | tajribalar/t3_modflow.py |
| sonli yechim va Laplas etaloni, 3-qatlam (vaqt qadami o'sishi 1.05) | eng katta nisbiy farq | 0.33% | tajribalar/t3_modflow.py |
| TTim 0.8.0 va Laplas etaloni | eng katta nisbiy farq (s_max ga) | 8.40e-05 | tajribalar/t11_ttim.py |
| TTim va sonli yechim | nisbiy farq (eng kichik / eng katta) | 0.2% / 0.9% | tajribalar/t11_ttim.py |
| Maas/Olsthoorn misoli | etalondan eng katta farq | 0.0926 | tajribalar/t7_maas_mlu.py |
| MLU misoli, r = 5.01 m | sonli / etalon / manba | 0.31480 / 0.31493 / 0.29826 | tajribalar/t7_maas_mlu.py |
| MLU misoli, r = 15.85 m | sonli / etalon / manba | 0.05173 / 0.05188 / 0.05 | tajribalar/t7_maas_mlu.py |
| qalin ajratuvchilar, elastik suv berishi hisobga olingan | nisbiy balans xatosi (eng katta) | 1.84e-12 | tajribalar/t6_qalin_ajratuvchi.py |
| qalin ajratuvchilar, elastik suv berishi hisobga olinmagan | nisbiy balans xatosi (eng katta) | 4.15e-12 | tajribalar/t6_qalin_ajratuvchi.py |
| yupqa ajratuvchilar, elastik suv berishi hisobga olingan, K(x,y) | nisbiy balans xatosi (eng katta) | 2.20e-12 | tajribalar/t5_geterogen.py |
| yupqa ajratuvchilar, elastik suv berishi hisobga olingan, bir jinsli K | nisbiy balans xatosi (eng katta) | 2.94e-12 | tajribalar/t5_geterogen.py |
| yupqa ajratuvchilar, elastik suv berishi hisobga olinmagan, K(x,y) | nisbiy balans xatosi (eng katta) | 8.83e-13 | tajribalar/t5_geterogen.py |
| yupqa ajratuvchilar, elastik suv berishi hisobga olinmagan, bir jinsli K | nisbiy balans xatosi (eng katta) | 1.17e-12 | tajribalar/t5_geterogen.py |

## 5-jadval

5-jadval (geterogen misol parametrlari) hisob natijasi emas: u `tajribalar/t5_geterogen.py` va `tajribalar/t6_qalin_ajratuvchi.py` dagi kirish qiymatlaridan olinadi.
