# 1-masala

Code, data and results for the article "A conservative finite-volume model of groundwater flow in a three-aquifer system with elastic storage in both aquitards, spatially variable conductivity and an unconfined upper aquifer" (N. Ravshanov, J. Erkinov).

## Article

N. Ravshanov, J. Erkinov. *A conservative finite-volume model of groundwater flow in a three-aquifer system with elastic storage in both aquitards, spatially variable conductivity and an unconfined upper aquifer.*
Link to the published article: will be added on publication.

## Repository layout

Identifiers, file names and figure labels follow the Uzbek naming used during the work
(`tajribalar` = experiments, `natijalar` = results, `malumotlar` = data, `vositalar` = tools,
`testlar` = tests, `jadval` = table, `rasm` = figure). Comments and docstrings are in English.

```
masala1/                 the solver package
  model.py               problem data (Model, Quduq = well)
  tor.py                 rectangular grid (Tor)
  yechuvchi.py           conservative finite-volume solver (Yechuvchi): aquitard condensation,
                         sparse aquifer system, Picard iteration for the unconfined aquifer, water balance
  etalon.py              reference solutions: Theis, Hantush-Jacob, multi-layer Laplace-domain solution (Stehfest)
testlar/test_masala1.py  unit and verification tests (pytest)
malumotlar/dalem.csv     Dalem pumping-test data (Kruseman and de Ridder 1990, Table 4.2)
tajribalar/              one script per experiment (t0 ... t20), run from the repository root
vositalar/               figure style, table builder, collection of article figures, CSV export
natijalar/
  json/                  numerical results written by the experiment scripts
  csv/                   tabular results of t16-t20
  jadvallar/             article tables (CSV and jadvallar.md)
  maqola_uchun/          article figures with their article numbers (Rasm_1.png ... Rasm_7.png) and tables
  grafiklar/, 2D/, 3D/, sxemalar/   figures as 600 dpi PNG and vector PDF
natijalar_csv/           the data plotted in every figure, and the JSON results as CSV tables
lean/                    Lean 4 / Mathlib proofs of the discrete properties of the scheme (see below)
```

## Installation

Tested with Python 3.13.17 on Windows 11 (CPython 3.12 or newer is expected to work).

```
python -m venv .venv
.venv\Scripts\activate            # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt   # exact versions used for the results
pip install --no-deps -e .
```

Main versions: numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, flopy 3.12.0, TTim 0.8.0, pytest 9.2.0.

MODFLOW 6 (needed only for `t3_modflow.py` and `t19_gorizontal_oqim.py`; the results were obtained with MODFLOW 6.8.2):

```
get-modflow :python
```

This places `mf6` next to the Python executable of the active environment. `t3_modflow.py` also accepts the path to `mf6` as its first argument.

## Running

All commands are run from the repository root.

Tests:

```
python -m pytest testlar/test_masala1.py
```

Experiments (each script writes its own files under `natijalar/`):

```
python tajribalar/t1_etalon.py
python tajribalar/t12_sath_kechikishi.py        # add "en" for English figure labels
python vositalar/jadvallar.py                   # tables from natijalar/json
python vositalar/maqolaga_yigish.py             # collect article figures and tables
```

`t10`, `t12`, `t15`, `t16` and `t18` reuse the domain of `t5_geterogen.py`; `t14` and `t20` reuse `t8_yaqinlashish.py`; `t13` needs `natijalar/json/t10_maydonlar_365.npz` from `t10`.

## Article figures and tables

| Article item | Script | Output |
|---|---|---|
| Figure 1 (system sketch) | `tajribalar/t0_sxema.py` | `natijalar/sxemalar/rasm1_sxema_uz.png`, `natijalar/maqola_uchun/Rasm_1.png` |
| Figure 2 (Dalem pumping test) | `tajribalar/t4_dalem.py` | `natijalar/grafiklar/t4_dalem.png/.pdf`, `Rasm_2.png` |
| Figure 3 (conductivity fields) | `tajribalar/t10_maydonlar_profil.py` | `natijalar/2D/t10_K_maydonlar.png/.pdf`, `Rasm_3.png` |
| Figure 4 (thick clay aquitards: drawdown and sources of pumped water) | `tajribalar/t6_qalin_ajratuvchi.py` | `natijalar/grafiklar/t6_qalin_ajratuvchi.png/.pdf`, `Rasm_4.png` |
| Figure 5 (drawdown maps after one year) | `tajribalar/t10_maydonlar_profil.py` | `natijalar/2D/t10_pasayish_xarita.png/.pdf`, `Rasm_5.png` |
| Figure 6 (profile and fluxes inside aquitard 1) | `tajribalar/t10_maydonlar_profil.py` | `natijalar/grafiklar/t10_ajratuvchi_profil.png/.pdf`, `Rasm_6.png` |
| Figure 7 (delay of the water-table response) | `tajribalar/t12_sath_kechikishi.py` (computation); the article figure is drawn from the stored data with `python tajribalar/t12_sath_kechikishi.py --plot-csv` (reads `natijalar_csv/t12_sath_kechikishi.csv`) | `natijalar/grafiklar/t12_sath_kechikishi.png/.pdf`, `Rasm_7.png` |
| Table 2 (aquitard subdivision, single column) | `tajribalar/t0_ajratuvchi_ustun.py` | `natijalar/json/t0_ajratuvchi_ustun.json`, `natijalar/jadvallar/jadval_2.csv` |
| Table 3 (convergence in each parameter) | `tajribalar/t9_alohida_yaqinlashish.py` | `natijalar/json/t9_alohida_yaqinlashish.json`, `jadval_3.csv` |
| Table 4 (Dalem parameters) | `tajribalar/t4_dalem.py` | `natijalar/json/t4_dalem.json`, `jadval_4.csv` |
| Table 6 (water-table response at four points) | `tajribalar/t12_sath_kechikishi.py` | `natijalar/json/t12_sath_kechikishi.json`, `jadval_6.csv` |
| Verification numbers quoted in the text | `t1_etalon.py`, `t3_modflow.py`, `t5_geterogen.py`, `t6_qalin_ajratuvchi.py`, `t7_maas_mlu.py`, `t11_ttim.py` | `natijalar/json/`, `natijalar/jadvallar/jadval_tekshiruv.csv` |

Further experiments:

| Script | Content | Output |
|---|---|---|
| `t2_tc_mezoni.py` | difference between models with and without aquitard storage versus `t/t_c` | `natijalar/json/t2_tc_mezoni.json`, `natijalar/grafiklar/t2_tc_mezoni.png` |
| `t3_modflow.py` | comparison with MODFLOW 6 | `natijalar/json/t3_modflow.json` |
| `t5_geterogen.py` | heterogeneous domain, four model variants | `natijalar/json/t5_geterogen.json` |
| `t7_maas_mlu.py` | Maas/Olsthoorn 2003 and MLU "Two-aquifers" examples | `natijalar/json/t7_maas_mlu.json` |
| `t8_yaqinlashish.py` | order of convergence in space and time | `natijalar/json/t8_yaqinlashish.json` |
| `t11_ttim.py` | comparison with TTim | `natijalar/json/t11_ttim.json` |
| `t13_3d_korinish.py` | supplementary 3D view | `natijalar/3D/` |
| `t14_birgalikda_yaqinlashish.py` | joint refinement of grid, sublayer and time step | `natijalar/json/t14_birgalikda_yaqinlashish.json` |
| `t15_chegara_sezgirlik.py` | sensitivity to the prescribed-head boundaries | `natijalar/json/t15_chegara_sezgirlik.json` |
| `t16_pikar_sinov.py` | Picard iteration check | `natijalar/json/t16_pikar_sinov.json`, `natijalar/csv/t16_pikar_sinov.csv` |
| `t17_tola_tizim.py` | condensed system versus the full coupled system | `natijalar/json/t17_tola_tizim.json`, `natijalar/csv/t17_tola_tizim.csv` |
| `t18_balans.py` | water balance per time step | `natijalar/json/t18_balans.json`, `natijalar/csv/t18_balans_*.csv` |
| `t19_gorizontal_oqim.py` | horizontal flow inside the aquitards, checked with MODFLOW 6 | `natijalar/json/t19_gorizontal_oqim.json`, `natijalar/csv/t19_*.csv` |
| `t20_gci.py` | Roache GCI and the order for a discontinuous `K'` field | `natijalar/json/t20_gci.json`, `natijalar/csv/t20_gci_*.csv` |

The outputs of `t2` and `t8` are not stored in `natijalar/`; running the scripts creates them.

`vositalar/rasm_csv.py <figure script>` re-runs a figure script and writes the plotted data to `natijalar_csv/`; `vositalar/json_csv.py` converts `natijalar/json` to CSV.

## Lean proofs

The folder `lean/` contains a Lean 4 project (Lean 4.36.0, Mathlib `v4.36.0`, revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`) with machine-checked proofs of the discrete statements of the article: the energy identity and positive semi-definiteness of the discrete operator (A0), the discrete mass balance (Lemma 1), unconditional stability (Theorem 1), monotonicity of the system matrix (M0), the properties of the condensed exchange matrix (Lemma 2), the discrete maximum and comparison principles (Theorem 2) and the decomposition and bounds of the aquitard head (Lemma 3).

```
cd lean
lake exe cache get
lake build
```

[`lean/VERIFICATION.md`](lean/VERIFICATION.md) maps every article statement to its Lean name, file and full statement, lists the differences from the article, and gives the build result. [`lean/axioms_output.txt`](lean/axioms_output.txt) is the `#print axioms` output: every theorem depends only on `propext`, `Classical.choice` and `Quot.sound`.
