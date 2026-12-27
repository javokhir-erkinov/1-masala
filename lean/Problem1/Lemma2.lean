import Problem1.Monotonicity

/-!
# Lemma 2 (condensed exchange), general `M = n + 1 ≥ 1`

`𝔗` is the `M × M` tridiagonal aquitard matrix:
diagonal `σ + c_e + c` at the first and last node (interior `σ + 2c`; for `M = 1`
`σ + 2 c_e`), off-diagonal `-c`. `α`, `β` solve `𝔗 α = c_e e₁`, `𝔗 β = c_e e_M`.
`Λ = c_e [[1 - α₁, -β₁], [-α_M, 1 - β_M]]`.

Indexing: `Fin (n + 1)`, node `1` ↦ `0`, node `M` ↦ `Fin.last n`.
-/

open Finset Matrix

namespace Problem1

/-- Tridiagonal aquitard matrix `𝔗` of size `(n+1) × (n+1)`. -/
def tri (n : ℕ) (σ c ce : ℝ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ := fun i j =>
  if (i : ℕ) = j then σ + (if (i : ℕ) = 0 then ce else c) + (if (i : ℕ) = n then ce else c)
  else if (i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i then -c else 0

/-- First and last unit vectors. -/
def e1 (n : ℕ) : Fin (n + 1) → ℝ := Pi.single 0 1
def eM (n : ℕ) : Fin (n + 1) → ℝ := Pi.single (Fin.last n) 1

theorem e1_apply (n : ℕ) (i : Fin (n + 1)) : e1 n i = if (i : ℕ) = 0 then 1 else 0 := by
  simp only [e1, Pi.single_apply, Fin.ext_iff, Fin.val_zero]

theorem eM_apply (n : ℕ) (i : Fin (n + 1)) : eM n i = if (i : ℕ) = n then 1 else 0 := by
  simp only [eM, Pi.single_apply, Fin.ext_iff, Fin.val_last]

theorem sum_fin_ite_val (n k : ℕ) (a : ℝ) :
    ∑ j : Fin (n + 1), (if (j : ℕ) = k then a else 0) = if k < n + 1 then a else 0 := by
  split_ifs with h
  · rw [Finset.sum_eq_single ⟨k, h⟩]
    · simp
    · intro b _ hb
      rw [if_neg]
      intro hc; exact hb (Fin.ext hc)
    · intro hn; exact absurd (Finset.mem_univ _) hn
  · apply Finset.sum_eq_zero
    intro j _
    rw [if_neg]
    have := j.isLt; omega

theorem sum_fin_ite_succ (n k : ℕ) (a : ℝ) (hk : k ≤ n) :
    ∑ j : Fin (n + 1), (if (j : ℕ) + 1 = k then a else 0) = if 0 < k then a else 0 := by
  have h : ∀ j : Fin (n + 1),
      (if (j : ℕ) + 1 = k then a else 0) = if (0 < k ∧ (j : ℕ) = k - 1) then a else 0 := by
    intro j
    by_cases h : (j : ℕ) + 1 = k
    · rw [if_pos h, if_pos (by omega)]
    · rw [if_neg h, if_neg (by omega)]
  rw [Finset.sum_congr rfl fun j _ => h j]
  by_cases hk0 : 0 < k
  · simp only [hk0, true_and]
    rw [sum_fin_ite_val]
    simp [show k - 1 < n + 1 by omega]
  · simp [hk0]

/-- Row sums of `𝔗`: `σ` plus `c_e` at the first and at the last node. -/
theorem tri_row (n : ℕ) (σ c ce : ℝ) (i : Fin (n + 1)) :
    ∑ j, tri n σ c ce i j =
      σ + (if (i : ℕ) = 0 then ce else 0) + (if (i : ℕ) = n then ce else 0) := by
  have hi := i.isLt
  have hdec : ∀ j : Fin (n + 1), tri n σ c ce i j =
      (if (j : ℕ) = i then
          σ + (if (i : ℕ) = 0 then ce else c) + (if (i : ℕ) = n then ce else c) else 0) +
        (if (j : ℕ) = i + 1 then -c else 0) + (if (j : ℕ) + 1 = i then -c else 0) := by
    intro j
    unfold tri
    split_ifs <;> first | (exfalso; omega) | ring1
  rw [Finset.sum_congr rfl fun j _ => hdec j, Finset.sum_add_distrib, Finset.sum_add_distrib,
    sum_fin_ite_val, sum_fin_ite_val, sum_fin_ite_succ n i _ (by omega)]
  split_ifs <;> first | (exfalso; omega) | ring1

theorem tri_mulVec_one (n : ℕ) (σ c ce : ℝ) (i : Fin (n + 1)) :
    (tri n σ c ce *ᵥ fun _ => (1 : ℝ)) i = σ + ce * e1 n i + ce * eM n i := by
  simp only [mulVec, dotProduct, mul_one]
  rw [tri_row, e1_apply, eM_apply]
  split_ifs <;> ring

theorem tri_transpose (n : ℕ) (σ c ce : ℝ) : (tri n σ c ce)ᵀ = tri n σ c ce := by
  ext i j
  simp only [transpose_apply, tri]
  by_cases h : i = j
  · subst j
    simp
  · have hval : (i : ℕ) ≠ j := fun h' => h (Fin.ext h')
    have hval' : (j : ℕ) ≠ i := fun h' => h (Fin.ext h'.symm)
    rw [if_neg hval', if_neg hval]
    by_cases h2 : (i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i
    · rw [if_pos h2.symm, if_pos h2]
    · have h2' : ¬((j : ℕ) + 1 = i ∨ (i : ℕ) + 1 = j) := fun h' => h2 h'.symm
      rw [if_neg h2', if_neg h2]

theorem tri_off (n : ℕ) (σ c ce : ℝ) (hc : 0 ≤ c) :
    ∀ i j, i ≠ j → tri n σ c ce i j ≤ 0 := by
  intro i j hij
  unfold tri
  rw [if_neg (fun h => hij (Fin.ext h))]
  split_ifs <;> linarith

theorem tri_rowpos (n : ℕ) (σ c ce : ℝ) (hσ : 0 < σ) (hce : 0 ≤ ce) :
    ∀ i, 0 < ∑ j, tri n σ c ce i j := by
  intro i
  rw [tri_row]
  split_ifs <;> linarith

/-- `α` and `β` exist and are unique. -/
theorem exists_alpha_beta (n : ℕ) (σ c ce : ℝ) (hσ : 0 < σ) (hc : 0 ≤ c) (hce : 0 ≤ ce) :
    (∃! α : Fin (n + 1) → ℝ, tri n σ c ce *ᵥ α = ce • e1 n) ∧
      (∃! β : Fin (n + 1) → ℝ, tri n σ c ce *ᵥ β = ce • eM n) :=
  ⟨m0_existsUnique _ (tri_off n σ c ce hc) (tri_rowpos n σ c ce hσ hce) _,
    m0_existsUnique _ (tri_off n σ c ce hc) (tri_rowpos n σ c ce hσ hce) _⟩

/-- Condensed exchange matrix `Λ`. -/
def Lam (n : ℕ) (ce : ℝ) (α β : Fin (n + 1) → ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  ce • !![1 - α 0, -β 0; -α (Fin.last n), 1 - β (Fin.last n)]

/-- **Lemma 2**, parts (a)–(d), for every `M = n + 1 ≥ 1`. -/
theorem lemma2 (n : ℕ) (σ c ce : ℝ) (hσ : 0 < σ) (hc : 0 ≤ c) (hce : 0 < ce)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c ce *ᵥ α = ce • e1 n) (hβ : tri n σ c ce *ᵥ β = ce • eM n) :
    -- (a)
    (∀ m, 0 ≤ α m) ∧ (∀ m, 0 ≤ β m) ∧
    -- (b)
    α (Fin.last n) = β 0 ∧
    -- (c)
    (∀ m, 0 ≤ 1 - α m - β m) ∧
    -- (d)
    (Lam n ce α β).IsSymm ∧
    (∀ i j, i ≠ j → Lam n ce α β i j ≤ 0) ∧
    (∀ i, 0 ≤ ∑ j, Lam n ce α β i j) ∧
    (∀ v : Fin 2 → ℝ, 0 ≤ v ⬝ᵥ (Lam n ce α β *ᵥ v)) := by
  have hoff := tri_off n σ c ce hc
  have hrow := tri_rowpos n σ c ce hσ hce.le
  -- (a)
  have ha : ∀ m, 0 ≤ α m := m0_nonneg _ hoff hrow α fun i => by
    rw [hα, Pi.smul_apply, smul_eq_mul, e1_apply]
    split_ifs <;> nlinarith
  have hb : ∀ m, 0 ≤ β m := m0_nonneg _ hoff hrow β fun i => by
    rw [hβ, Pi.smul_apply, smul_eq_mul, eM_apply]
    split_ifs <;> nlinarith
  -- (b): symmetry of 𝔗, no inverse used
  have hab : α (Fin.last n) = β 0 := by
    have h1 : α ⬝ᵥ (tri n σ c ce *ᵥ β) = β ⬝ᵥ (tri n σ c ce *ᵥ α) := by
      rw [dotProduct_mulVec, ← mulVec_transpose, tri_transpose, dotProduct_comm]
    rw [hα, hβ] at h1
    simp only [eM, e1, dotProduct, Pi.smul_apply, smul_eq_mul, Pi.single_apply,
      mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, if_true] at h1
    have h2 : (α (Fin.last n) - β 0) * ce = 0 := by linarith
    rcases mul_eq_zero.mp h2 with h | h
    · linarith
    · exact absurd h (ne_of_gt hce)
  -- (c): 𝔗 (𝟙 - α - β) = σ 𝟙
  have hc1 : ∀ m, 0 ≤ 1 - α m - β m := by
    have := m0_nonneg _ hoff hrow ((fun _ => (1 : ℝ)) - α - β) fun i => by
      rw [mulVec_sub, mulVec_sub, Pi.sub_apply, Pi.sub_apply, hα, hβ, tri_mulVec_one,
        Pi.smul_apply, Pi.smul_apply, smul_eq_mul, smul_eq_mul]
      linarith
    intro m
    simpa using this m
  refine ⟨ha, hb, hab, hc1, ?_, ?_, ?_, ?_⟩
  · -- symmetric
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Lam, hab]
  · intro i j hij
    fin_cases i <;> fin_cases j
    · exact absurd rfl hij
    · simp [Lam]; nlinarith [hb 0]
    · simp [Lam]; nlinarith [ha (Fin.last n)]
    · exact absurd rfl hij
  · intro i
    fin_cases i
    · simp [Lam, Fin.sum_univ_two]; nlinarith [hc1 0]
    · simp [Lam, Fin.sum_univ_two, hab]; nlinarith [hc1 (Fin.last n)]
  · intro v
    have r1 := hc1 0
    have r2 := hc1 (Fin.last n)
    have hb0 := hb 0
    have hid : v ⬝ᵥ (Lam n ce α β *ᵥ v) =
        ce * ((1 - α 0 - β 0) * v 0 ^ 2 + (1 - α (Fin.last n) - β (Fin.last n)) * v 1 ^ 2
          + β 0 * (v 0 - v 1) ^ 2) := by
      simp [Lam, dotProduct, mulVec, Fin.sum_univ_two, hab]
      ring
    rw [hid]
    apply mul_nonneg hce.le
    have := mul_nonneg r1 (sq_nonneg (v 0))
    have := mul_nonneg r2 (sq_nonneg (v 1))
    have := mul_nonneg hb0 (sq_nonneg (v 0 - v 1))
    linarith

/-- **Lemma 2** with the paper's parameters: `c > 0`, `c_e = 2c`. -/
theorem lemma2_article (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) :
    (∀ m, 0 ≤ α m) ∧ (∀ m, 0 ≤ β m) ∧ α (Fin.last n) = β 0 ∧
    (∀ m, 0 ≤ 1 - α m - β m) ∧ (Lam n (2 * c) α β).IsSymm ∧
    (∀ i j, i ≠ j → Lam n (2 * c) α β i j ≤ 0) ∧
    (∀ i, 0 ≤ ∑ j, Lam n (2 * c) α β i j) ∧
    (∀ v : Fin 2 → ℝ, 0 ≤ v ⬝ᵥ (Lam n (2 * c) α β *ᵥ v)) :=
  lemma2 n σ c (2 * c) hσ hc.le (by linarith) α β hα hβ

end Problem1
