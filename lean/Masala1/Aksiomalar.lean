import Masala1.Asoslar
import Masala1.Lemma1
import Masala1.Teorema1
import Masala1.Monotonlik
import Masala1.Lemma2
import Masala1.Teorema2
import Masala1.Lemma3

/-! Axiom check for every main theorem (output appears in the `lake build` log). -/

-- A0
#print axioms Masala1.lap_energy_identity
#print axioms Masala1.lap_nonneg
#print axioms Masala1.lapMatrix_psd
#print axioms Masala1.lapMatrix_isSymm
-- A1 / Lemma 1
#print axioms Masala1.sum_sym_diff_eq_zero
#print axioms Masala1.sum_lap_eq_boundary
#print axioms Masala1.exchange_cancels
#print axioms Masala1.balance_general
#print axioms Masala1.lemma1_balance
#print axioms Masala1.lemma1_with_BD
-- T1
#print axioms Masala1.theorem1
#print axioms Masala1.theorem1_lap
-- M0
#print axioms Masala1.m0_nonneg
#print axioms Masala1.m0_isUnit
#print axioms Masala1.m0_inv_nonneg
#print axioms Masala1.m0_existsUnique
#print axioms Masala1.m0_monotone
-- L2
#print axioms Masala1.exists_alpha_beta
#print axioms Masala1.lemma2
#print axioms Masala1.lemma2_article
-- T2
#print axioms Masala1.theorem2_lower
#print axioms Masala1.theorem2_upper
#print axioms Masala1.theorem2_maxprinciple
#print axioms Masala1.theorem2_comparison
#print axioms Masala1.theorem2_picard
-- L3
#print axioms Masala1.lemma3_fin_univ_nonempty
#print axioms Masala1.lemma3_decomposition
#print axioms Masala1.lemma3_weight_identity
#print axioms Masala1.lemma3_remainder_lower
#print axioms Masala1.lemma3_remainder_upper
#print axioms Masala1.lemma3_flux
#print axioms Masala1.lemma3_maximum_principle
