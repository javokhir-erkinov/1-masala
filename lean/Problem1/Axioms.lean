import Problem1.Basics
import Problem1.Lemma1
import Problem1.Theorem1
import Problem1.Monotonicity
import Problem1.Lemma2
import Problem1.Theorem2
import Problem1.Lemma3

/-! Axiom check for every main theorem (output appears in the `lake build` log). -/

-- A0
#print axioms Problem1.lap_energy_identity
#print axioms Problem1.lap_nonneg
#print axioms Problem1.lapMatrix_psd
#print axioms Problem1.lapMatrix_isSymm
-- A1 / Lemma 1
#print axioms Problem1.sum_sym_diff_eq_zero
#print axioms Problem1.sum_lap_eq_boundary
#print axioms Problem1.exchange_cancels
#print axioms Problem1.balance_general
#print axioms Problem1.lemma1_balance
#print axioms Problem1.lemma1_with_BD
-- T1
#print axioms Problem1.theorem1
#print axioms Problem1.theorem1_lap
-- M0
#print axioms Problem1.m0_nonneg
#print axioms Problem1.m0_isUnit
#print axioms Problem1.m0_inv_nonneg
#print axioms Problem1.m0_existsUnique
#print axioms Problem1.m0_monotone
-- L2
#print axioms Problem1.exists_alpha_beta
#print axioms Problem1.lemma2
#print axioms Problem1.lemma2_article
-- T2
#print axioms Problem1.theorem2_lower
#print axioms Problem1.theorem2_upper
#print axioms Problem1.theorem2_maxprinciple
#print axioms Problem1.theorem2_comparison
#print axioms Problem1.theorem2_picard
-- L3
#print axioms Problem1.lemma3_fin_univ_nonempty
#print axioms Problem1.lemma3_decomposition
#print axioms Problem1.lemma3_weight_identity
#print axioms Problem1.lemma3_remainder_lower
#print axioms Problem1.lemma3_remainder_upper
#print axioms Problem1.lemma3_flux
#print axioms Problem1.lemma3_maximum_principle
