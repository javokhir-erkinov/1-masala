# Explicit bounds for the discretization error of drawdown in multi-aquifer flow with aquitard storage

Code, parameter files, results and formal proofs for the article by N. Ravshanov, J.D. Erkinov.

## What the program does

The package `multiaquifer` computes transient groundwater flow in systems of aquifers separated by aquitards with storage. The aquifers are discretised by conservative finite volumes in plan; every aquitard is divided into sublayers, which are eliminated in each implicit time step, and an unconfined upper aquifer with evaporation is solved by Picard iteration. The scripts in `experiments/` compute the error bounds, the rules for the number of sublayers and the time steps, and every test and example of the article; `scripts/` draws the figures and forms the values of Tables 5 and D.6 from the stored results. `experiments/bounds30/` computes the bound for the time steps from the run itself, the repetition with twice the number of sublayers and the worked example of Section 4.4.

## Installation and tests

Tested with Python 3.13 on Windows 11.

```
python -m venv .venv
.venv\Scripts\activate            # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
pip install --no-deps -e .
python -m pytest -q tests
```

The MODFLOW 6 and TTim comparisons of Table D.1 (`experiments/refresh/v5_codes.py`) also need `pip install flopy==3.12.0 ttim==0.8.0` and the MODFLOW 6 program at `.venv/Scripts/mf6.exe` (version 6.8.2 was used; for example `get-modflow .venv/Scripts`, installed with flopy). Item (e) of `experiments/numbers/n3_settings.py` reads `docs/mf6io.pdf` of the same MODFLOW 6.8.2 distribution from `results/numbers/cache/mf6io.pdf` (not included); without it this item reports `"found": false` and the other items are unchanged.

## Paper to code

All commands are run from this folder. Several commands in one cell are run in the given order: a later script reads the arrays that an earlier one writes under `results/<group>/cache/`. These arrays are not included, except the four arrays that Figure D.2 reads (`results/numbers/cache/c/`). The run time is the `wall_time_s` stored in the result JSON (8 logical cores) or, for the figures, in `results/figures/figures_v7.json`; it is left empty where none is stored. A stored run that found its arrays already written is shorter than the first computation (for example `r1_reference_c`). Appendices B to E with Tables C.1 to D.14 and Figures D.1 to D.3 form the supplementary material of the article; they are listed here with the same numbers.

| Item | Content | Command | Result file | Run time |
|---|---|---|---|---|
| Section 3.5, Eq. (25), Theorem E.3 | bound for the time steps from the run itself: tests of $\Lambda_{k,n}$, every well alone in twenty linear fields, deliberately broken bounds, four wells together in fields 11 to 20; the 29 problems of Table 5 as a description | `python experiments/bounds30/run30.py` (A, B and C, one queue); `python experiments/bounds30/a_step_bound.py` | `results/bounds30/a_step_bound.json`, `results/bounds30/step_bound.csv` | run30 2.4 h, a_step_bound 11 s |
| Table 1 | constant C in the rules (26) and (27) for plan domains | `python experiments/bounds/b3_suprema.py`; `python experiments/criteria/a4_bounded.py`; `python experiments/final/c1_derived.py` | `results/bounds/b3.json`, `results/criteria/a4_bounded.json`, `results/final/derived.json` | b3 42 min, a4_bounded 50 min, derived 0.3 s |
| Table 2 | sublayers per aquitard, unbounded plane | `python experiments/bounds/b5_rules.py` | `results/bounds/b5.json` | b5 14 min |
| Table 3 | time steps | `python experiments/bounds/b4_time.py`; `python experiments/criteria/a4_bounded.py` | `results/bounds/b4.json`, `results/criteria/a4_bounded.json` | b4 8 min, a4_bounded 50 min |
| Table 4 | order of work | no computation | no computation |  |
| Section 4.4, Table 4 (row 8) | repetition with $2M$ sublayers: ten new fields (seeds 31 to 40, computed once) and fields 12 to 20 (after the result) | `python experiments/bounds30/run30.py`; `python experiments/bounds30/b_sublayer_extrapolation.py` | `results/bounds30/b_sublayer_extrapolation.json`, `results/bounds30/sublayer_extrapolation.csv` | run30 2.4 h, b_sublayer_extrapolation 8 min |
| Section 4.4 | worked example: 25, 60 and 16 sublayers, 219 and 202 steps, both conditions at the outer face of the aquitard | `python experiments/bounds30/c_worked_example.py` | `results/bounds30/c_worked_example.json`, `results/bounds30/worked_example.csv` | c_worked_example 9 min |
| Table 5 | extrapolation from 51 and 101 steps in twenty-nine problems (Section 6.2), unit of the sum of the discharges | `python experiments/final/b_blind_fields.py`; `python experiments/closing/closing_queue.py`; `python experiments/closing/a_third_blind.py`; `python experiments/check/group_reference.py`; `python scripts/sum_of_discharges.py` | `results/check/sum_of_discharges.json`, `results/check/group_reference.json` | b_blind_fields 97 min, closing_queue 2.8 h, a_third_blind 5 s, group_reference 25 s |
| Section 7, Appendices C.3 and D.9 | storage neglected; the 600 000 combinations | `python experiments/criteria/a1_no_storage.py`; `python experiments/numbers/n1_unevaluated_points.py`; `python experiments/final/d_remaining_points.py --resume`; `python experiments/final/d_remaining_points.py --collect`; `python experiments/criteria/a4_b9_confirm40.py`; `python experiments/numbers/n3_settings.py` | `results/criteria/a1_no_storage.json`, `results/numbers/n1_unevaluated_points.json`, `results/final/d_remaining_points.json`, `results/final/d_remaining_points_table.md`, `results/criteria/a4_b9_confirm40.json`, `results/numbers/n3_settings.json` | a1_no_storage 107 min, n1_unevaluated_points 88 min, a4_b9_confirm40 83 s, n3_settings 0.3 s |
| Table C.1 | largest errors found and proved constants | `python experiments/bounds/b3_suprema.py`; `python experiments/bounds/b3_confirm40.py`; `python experiments/bounds/b4_time.py`; `python experiments/bounds/b5_rules.py`; `python experiments/check/derived_constants.py` | `results/bounds/b3.json`, `results/bounds/b3_confirm40.json`, `results/bounds/b4.json`, `results/bounds/b5.json`, `results/check_final/derived_constants.json` | b3 42 min, b3_confirm40 56 min, b4 8 min, b5 14 min |
| Table C.2 | ranges of the parameters of the searches | no computation | no computation (configs/bounds.json) |  |
| Table C.3 | layers of the two aquitards of the test of the error law | `python experiments/bounds/b2_law.py` | `results/bounds/b2.json` | b2 7 min |
| Table C.4 | sublayers and sums of exponentials | `python experiments/bounds/b7_kernels.py` | `results/bounds/b7.json` | b7 3 min |
| Table D.1 | tests of the code | `python experiments/refresh/v1_analytic.py`; `python experiments/refresh/v2_column.py`; `python experiments/refresh/v3_convergence.py`; `python experiments/refresh/v4_manufactured.py`; `python experiments/refresh/v5_codes.py`; `python experiments/refresh/v8_solver.py` | `results/refresh/v1_analytic.json`, `results/refresh/v2_column.json`, `results/refresh/v3_convergence.json`, `results/refresh/v4_manufactured.json`, `results/refresh/v5_codes.json`, `results/refresh/v8_solver.json` | v1_analytic 61 min, v2_column 12 min, v3_convergence 54 min, v4_manufactured 9 min, v5_codes 9 min, v8_solver 10 min |
| Table D.2 | unconfined aquifer with evaporation (Appendix D.3) | `python experiments/example/b1_water_table.py`; `python experiments/numbers/r1_reference_b.py` | `results/example/b1_water_table.json`, `results/numbers/r1_reference_b.json` | b1_water_table 10 min, r1_reference_b 12 min |
| Table D.3 | four wells, water table (Appendix D.4) | `python experiments/example/c2_example.py`; `python experiments/numbers/r1_reference_c.py` | `results/example/c2_example.json`, `results/numbers/r1_reference_c.json` | c2_example 16 min, r1_reference_c 4 s |
| Table D.4 | parameters of the random fields | no computation | no computation (configs/example.json) |  |
| Table D.5 | extrapolation with 51, 101 and 200 steps | `python experiments/final/b_blind_fields.py`; `python experiments/closing/closing_queue.py`; `python experiments/closing/a_third_blind.py`; `python experiments/check/group_reference.py` | `results/check/group_reference.json` | b_blind_fields 97 min, closing_queue 2.8 h, a_third_blind 5 s, group_reference 25 s |
| Table D.6 | limits that were exceeded | `python experiments/example/c1_ten_fields.py --set trial`; `python experiments/example/c1_ten_fields.py --set blind`; `python experiments/final/b_blind_fields.py`; `python experiments/numbers/r1_reference_b.py`; `python experiments/numbers/r1_reference_c.py`; `python experiments/check/group_reference.py`; `python scripts/sum_of_discharges.py` | `results/check/sum_of_discharges.json`, `results/check/group_reference.json`, `results/example/c1_ten_fields_trial.json`, `results/example/c1_ten_fields_blind.json`, `results/final/b_blind_fields.json`, `results/numbers/r1_reference_b.json`, `results/numbers/r1_reference_c.json` | c1_ten_fields_trial 6 s, c1_ten_fields_blind 29 min, b_blind_fields 97 min, r1_reference_b 12 min, r1_reference_c 4 s, group_reference 25 s |
| Table D.7 | time until the water table falls by 1 cm, wide domain (Appendix D.5) | `python experiments/refresh/e2_domains.py`; `python experiments/example/d3_wide_storage.py` | `results/refresh/e2_domains.json`, `results/example/d3_wide_storage.json` | e2_domains 2.1 h, d3_wide_storage 29 min |
| Table D.8 | parameters of the example with thick aquitards | no computation | no computation (configs/refresh.json) |  |
| Table D.9 | thick aquitards: base domain | `python experiments/example/d1_thick_storage.py`; `python experiments/refresh/e1_thick.py` | `results/example/d1_thick_storage.json`, `results/refresh/e1_thick.json` | d1_thick_storage 17 min, e1_thick 29 min |
| Table D.10 | one aquifer with S'/S = 86 | `python experiments/criteria/a3b_face_nodes.py` | `results/criteria/a3b_face_nodes.json` | a3b_face_nodes 18 s |
| Table D.11 | published numbers of sublayers | `python experiments/criteria/a3_published.py` | `results/criteria/a3_published.json` | a3_published 25 min |
| Table D.12 | published criteria for neglecting the storage | `python experiments/criteria/a2_criterion.py` | `results/criteria/a2_criterion.json` | a2_criterion 16 min |
| Table D.13 | bounds of Section 3 and the conditions under which they are proved (Theorem E.3: row Section 3.5) | no computation | no computation (proved bounds; constants: see the last row) |  |
| Table D.14 | symbols | no computation | no computation |  |
| Constants of the text | Tables 1, C.1, D.13 and Appendix E, 40 digits | `python experiments/check/derived_constants.py` | `results/check_final/derived_constants.json` |  |
| Figure 1 | system and discretisation | `python scripts/figures_v7.py` | `results/figures/Figure_1.png`, `.pdf` | 2 s |
| Figure 2 | largest error of the sublayers | `python scripts/figures_v7.py` (data: `experiments/bounds/b3_suprema.py`, `experiments/bounds/b3_confirm40.py`) | `results/figures/Figure_2.png`, `.pdf` | 2 s |
| Figure 3 | bound of the time steps | `python scripts/figures_v7.py` (data: `experiments/bounds/b4_time.py`) | `results/figures/Figure_3.png`, `.pdf` | 2 s |
| Figure 4 | rules for the sublayers | `python scripts/figures_v7.py` (data: `experiments/bounds/b5_rules.py`) | `results/figures/Figure_4.png`, `.pdf` | 2 s |
| Figure 5 | ten random fields | `python scripts/figures_v7.py` (data: `experiments/example/c1_ten_fields.py`) | `results/figures/Figure_5.png`, `.pdf` | 4 s |
| Figure 6 | storage neglected | `python scripts/figures_v7.py` (data: `experiments/criteria/a1_no_storage.py`) | `results/figures/Figure_6.png`, `.pdf` | 0.9 s |
| Figure 7 | time until the water table falls | `python scripts/figures_v7.py` (data: `experiments/example/d3_wide_storage.py`) | `results/figures/Figure_7.png`, `.pdf` | 2 s |
| Figure D.1 | verification of the complete code | `python scripts/figures_v7.py` (data: `experiments/refresh/v1_analytic.py`) | `results/figures/Figure_D1.png`, `.pdf` | 2 s |
| Figure D.2 | example with four wells | `python scripts/figures_v7.py` (data: `experiments/example/c2_example.py`, `experiments/numbers/r1_reference_c.py`) | `results/figures/Figure_D2.png`, `.pdf` | 2 s |
| Figure D.3 | sources of the withdrawn water | `python scripts/figures_v7.py` (data: `experiments/refresh/e2_domains.py`) | `results/figures/Figure_D3.png`, `.pdf` | 4 s |

All ten figures: `python scripts/figures_v7.py` (23 s; PNG 1000 dpi and PDF). `python scripts/figures.py` (25 s) draws the same figures with 600 dpi under the names of the first version of the article (`fig01_system` to `fig10_threshold`).

## Parameters and seeds

Every script reads its parameters from one file in `configs/` (`bounds.json`, `criteria.json`, `example.json`, `final.json`, `closing.json`, `check.json`, `numbers.json`, `refresh.json`, `bounds30.json`), written before the computations; the result JSON names it under `config_file`. The seeds are stored there as well: the random fields of Section 6 and Appendix D.4 use the seeds 1 to 30 (`example.json` `example.seeds`, `final.json` `B`, `closing.json` `A_third_blind`), the ten new fields of the repetition with $2M$ sublayers the seeds 31 to 40 (`bounds30.json` `B.new_fields`), the searches of Appendix C the seeds of `bounds.json` (`b3.seeds`) and the random systems of Section 7 those of `criteria.json` (`a1_no_storage.sampling.seed`). Each result JSON repeats the configuration it was computed with and its SHA-256.

## Work stages named in the results

The computations were done in stages; the notes in the result JSON and in the scripts name the stage in which a value was computed or a rule was fixed (for example "the limits of the extrapolation stage"), and the key `work_stage` holds its number or its name. Each stage has its own parameter file:

| `work_stage` | name in the notes | parameter file |
|---|---|---|
| 13 | pilot | `configs/aplus_pilot.json`, `configs/r11_h1_contours.json` |
| 14 | fast contour | `configs/r11_fast.json` |
| 15 | bounds | `configs/bounds.json` |
| 16 | recomputation | `configs/refresh.json` |
| 17 | criteria | `configs/criteria.json` |
| 18 | example | `configs/example.json` |
| 19 | reference | `configs/numbers.json` |
| 20 | extrapolation | `configs/final.json` |
| 21 | closing | `configs/closing.json` |
| 22 | check | `configs/check.json` |
| 23 | final check | `configs/check_final.json` |
| 30 | step bound | `configs/bounds30.json` |

## Formal proofs (`lean/`)

`lean/` is a Lean 4 project (Lean 4.36.0, Mathlib `v4.36.0`, revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`). It proves the properties of the scheme named at the end of Appendix B for any symmetric conductances: the implication (B.2), the balance (B.5) and the maximum principle, and for equal sublayers (B.9) and (B.10). These proofs concern one implicit time step of the scheme (balance, monotonicity, maximum principle, elimination of the sublayers, fluxes through the faces, stability); they do not prove the error bounds, the theorems and the constants of Sections 3 to 7 and Appendices A and E, the rules for the sublayers and the time steps, or the convergence of the Picard iteration.

```
cd lean
lake exe cache get
lake build
```

| Appendix B | Lean theorem | file |
|---|---|---|
| (B.2) | `m0_nonneg`, `theorem2_picard` | `Problem1/Monotonicity.lean`, `Problem1/Theorem2.lean` |
| (B.5) | `lemma1_with_BD` | `Problem1/Lemma1.lean` |
| maximum principle | `theorem2_maxprinciple`, `theorem2_lower`, `theorem2_upper` | `Problem1/Theorem2.lean` |
| (B.9) with $\alpha_m+\beta_m\le1$, equal sublayers | `lemma2_article` | `Problem1/Lemma2.lean` |
| (B.10) with $\bar u^\pm$ between the smallest and the largest old head, equal sublayers | `lemma3_flux`, `lemma3_decomposition`, `lemma3_maximum_principle` | `Problem1/Lemma3.lean` |

`#print axioms` of every main theorem gives `propext`, `Classical.choice` and `Quot.sound` only (`Problem1/Axioms.lean`).

| Lean file | content |
|---|---|
| `Problem1/Basics.lean` | basic facts: graph Laplacian, energy identity, positive semidefinite |
| `Problem1/Monotonicity.lean` | monotone matrices: $A x\ge0 \Rightarrow x\ge0$, inverse non-negative |
| `Problem1/Lemma1.lean` | balance of a time step (B.5) |
| `Problem1/Theorem1.lean` | stability of a time step in the norm weighted by the storage (a property of the scheme, not one of the numbered theorems of the article) |
| `Problem1/Theorem2.lean` | maximum principle, comparison, Picard step |
| `Problem1/Lemma2.lean` | elimination of the sublayers (B.9) |
| `Problem1/Lemma3.lean` | fluxes through the faces (B.10) |
| `Problem1/Axioms.lean` | `#print axioms` of every main theorem |

## Folders

| folder | content |
|---|---|
| `multiaquifer/` | solver package (`model`, `mesh`, `fv_solver`, `analytical` = reference solutions) |
| `experiments/<group>/` | one script per computation |
| `scripts/` | figures and Tables 5 and D.6 from the stored results |
| `configs/` | parameters and seeds |
| `results/<group>/` | JSON and CSV written by the scripts |
| `results/figures/` | Figure_1 to Figure_7 and Figure_D1 to Figure_D3 (PNG 1000 dpi, PDF, data CSV, list of sources); the same drawings under the names of the first version (600 dpi) |
| `tools/` | rules for sublayers and steps (`rule.py`), figure style |
| `tests/` | pytest tests |
| `CITATION.cff` | how to cite the code |
| `data/` | Dalem pumping-test data (Kruseman and de Ridder 1990) |
| `lean/` | formal proofs |

## License

MIT License, see `LICENSE`.
