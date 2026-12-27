# D: numbers on the 600 000 combinations (Section 7 and C.3)

Status: blocks 17/17, points computed in D 83236 / 83236 (complete). Source: `results/check_final/d_remaining_points_table.json` [computed].

| id | place | printed before | new value | key or formula | note |
|---|---|---|---|---|---|
| 7-004 | 7 / proof we drew | 20 000 | 20 000 | `A1 sample: systems` | input, not changed by D |
| 7-006 | 7 / curred at the | 509 409 | 509 409 | `accepted + flagged_40_A1 + ill_40_A1` | after D in total 600000 |
| 7-007 | 7 / he 509 409 of | 600 000 | 600 000 | `a1.counts.n_points` |  |
| C.3-083 | C.3 / rem 7 we drew | 20 000 | 20 000 | `A1 sample: systems` | input, not changed by D |
| C.3-087 | C.3 / , which gives | 600 000 | 600 000 | `a1.counts.n_points` |  |
| C.3-088 | C.3 / binations. At | 502 885 | 502 885 | `a1.counts.n_accepted` |  |
| C.3-091 | C.3 / eforehand. Of | 86 907 | 86 907 | `a1.counts.n_flagged` |  |
| C.3-092 | C.3 / 07 others the | 524 | 524 | `a1.counts.n_flagged_40` |  |
| C.3-094 | C.3 / es of the other | 86 383 | 86 383 | `n_flagged - n_flagged_40` | of them computed in D: 83236 |
| C.3-095 | C.3 / ed. A further | 10 208 | 10 208 | `a1.counts.n_ill` |  |
| C.3-096 | C.3 / very widely; | 6000 | 6000 | `a1.counts.n_ill_40` |  |
| C.3-098 | C.3 / its. In total | 509 409 | 509 409 | `accepted + flagged_40_A1 + ill_40_A1` | after D in total 600000 |
| C.3-099 | C.3 / binations, or | 85 | 84.9 | `100 x evaluated / n_points` | after D 100.0000 % |
| C.3-101 | C.3 / the remaining | 4208 | 4208 | `n1.combined_table.ill_conditioned.n1_40_digits` |  |
| C.3-102 | C.3 / ied sample of | 3147 | 3147 | `n1.combined_table.flagged_well_conditioned.n1_40_digits_sample` |  |
| C.3-103 | C.3 / f 3147 of the | 86 383 | 86 383 | `n_flagged - n_flagged_40` |  |
| C.3-104 | C.3 / ence level of | 95 | 95 | `confidence level of the sample estimate` | after a complete D no estimate is needed |
| C.3-105 | C.3 / ons among the | 86 383 | 86 383 | `n_flagged - n_flagged_40` |  |
| C.3-106 | C.3 / erefore below | 0.1 | 0 | `100 x points of D breaking 1e-12 / 86 383` | share counted over the computed points of D |
| C.3-107 | C.3 / e below 0.1%; | 83 236 | 0 | `points of the list not computed in D` | 0 when D is complete |

Points that break the bound by more than 1e-12 (D): 0 (0 expected) [computed] (`counts.n_points_breaking_1e-12`); per item `{"S1": 0, "S2": 0, "S3": 0, "S4": 0}`.
