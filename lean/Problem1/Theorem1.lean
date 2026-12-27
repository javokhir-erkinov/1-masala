import Problem1.Basics

/-!
# Theorem 1 (unconditional stability)

If `d i > 0`, `τ > 0`, `0 ≤ v ⬝ᵥ (L *ᵥ v)` for all `v`, and
`d i / τ * h₁ i + (L h₁) i = d i / τ * h₀ i + F i`, then
`‖h₁‖_D ≤ ‖h₀‖_D + τ ‖D⁻¹F‖_D`.
-/

open Finset Matrix

namespace Problem1

variable {ι : Type*} [Fintype ι]

theorem normD_nonneg (d v : ι → ℝ) : 0 ≤ normD d v := Real.sqrt_nonneg _

theorem sumD_nonneg (d : ι → ℝ) (hd : ∀ i, 0 < d i) (v : ι → ℝ) :
    0 ≤ ∑ i, d i * v i ^ 2 :=
  Finset.sum_nonneg fun i _ => mul_nonneg (hd i).le (sq_nonneg _)

theorem normD_sq (d : ι → ℝ) (hd : ∀ i, 0 < d i) (v : ι → ℝ) :
    normD d v ^ 2 = ∑ i, d i * v i ^ 2 :=
  Real.sq_sqrt (sumD_nonneg d hd v)

/-- Weighted Cauchy–Schwarz: `∑ dᵢ aᵢ bᵢ ≤ ‖a‖_D ‖b‖_D`. -/
theorem cauchy_schwarz_D (d : ι → ℝ) (hd : ∀ i, 0 < d i) (a b : ι → ℝ) :
    ∑ i, d i * a i * b i ≤ normD d a * normD d b := by
  have hs : ∀ i, Real.sqrt (d i) ^ 2 = d i := fun i => Real.sq_sqrt (hd i).le
  have hs_mul : ∀ i, Real.sqrt (d i) * Real.sqrt (d i) = d i := by
    intro i
    nlinarith [hs i]
  have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun i => Real.sqrt (d i) * a i) (fun i => Real.sqrt (d i) * b i)
  have e1 : ∑ i, Real.sqrt (d i) * a i * (Real.sqrt (d i) * b i) = ∑ i, d i * a i * b i :=
    Finset.sum_congr rfl fun i _ => by
      calc
        Real.sqrt (d i) * a i * (Real.sqrt (d i) * b i) =
            (Real.sqrt (d i) * Real.sqrt (d i)) * (a i * b i) := by ring
        _ = d i * a i * b i := by rw [hs_mul i]; ring
  have e2 : ∑ i, (Real.sqrt (d i) * a i) ^ 2 = ∑ i, d i * a i ^ 2 :=
    Finset.sum_congr rfl fun i _ => by
      calc
        (Real.sqrt (d i) * a i) ^ 2 =
            (Real.sqrt (d i) * Real.sqrt (d i)) * a i ^ 2 := by ring
        _ = d i * a i ^ 2 := by rw [hs_mul i]
  have e3 : ∑ i, (Real.sqrt (d i) * b i) ^ 2 = ∑ i, d i * b i ^ 2 :=
    Finset.sum_congr rfl fun i _ => by
      calc
        (Real.sqrt (d i) * b i) ^ 2 =
            (Real.sqrt (d i) * Real.sqrt (d i)) * b i ^ 2 := by ring
        _ = d i * b i ^ 2 := by rw [hs_mul i]
  rw [e1, e2, e3, ← normD_sq d hd a, ← normD_sq d hd b, ← mul_pow] at cs
  have hab : 0 ≤ normD d a * normD d b := mul_nonneg (normD_nonneg _ _) (normD_nonneg _ _)
  exact abs_le_of_sq_le_sq' cs hab |>.2

/-- Triangle inequality for `‖·‖_D`. -/
theorem normD_add_le (d : ι → ℝ) (hd : ∀ i, 0 < d i) (a b : ι → ℝ) :
    normD d (a + b) ≤ normD d a + normD d b := by
  have hcs := cauchy_schwarz_D d hd a b
  have hsq : normD d (a + b) ^ 2 ≤ (normD d a + normD d b) ^ 2 := by
    rw [normD_sq d hd, add_sq, normD_sq d hd, normD_sq d hd]
    have : ∑ i, d i * (a + b) i ^ 2 =
        ∑ i, d i * a i ^ 2 + 2 * ∑ i, d i * a i * b i + ∑ i, d i * b i ^ 2 := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by simp only [Pi.add_apply]; ring
    rw [this]; nlinarith
  exact le_of_sq_le_sq hsq (add_nonneg (normD_nonneg _ _) (normD_nonneg _ _))

/-- Homogeneity: `‖t v‖_D = t ‖v‖_D` for `t ≥ 0`. -/
theorem normD_smul (d : ι → ℝ) (t : ℝ) (ht : 0 ≤ t) (v : ι → ℝ) :
    normD d (fun i => t * v i) = t * normD d v := by
  unfold normD
  have : ∑ i, d i * (t * v i) ^ 2 = t ^ 2 * ∑ i, d i * v i ^ 2 := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  rw [this, Real.sqrt_mul (sq_nonneg t), Real.sqrt_sq ht]

/-- **Theorem 1** (unconditional stability). Symmetry of `L` is not needed; only
`0 ≤ v ⬝ᵥ (L *ᵥ v)` is used. -/
theorem theorem1 (d : ι → ℝ) (hd : ∀ i, 0 < d i) (L : Matrix ι ι ℝ)
    (hL : ∀ v, 0 ≤ v ⬝ᵥ (L *ᵥ v)) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ)
    (heq : ∀ i, d i / τ * h₁ i + (L *ᵥ h₁) i = d i / τ * h₀ i + F i) :
    normD d h₁ ≤ normD d h₀ + τ * normD d (fun i => F i / d i) := by
  have hτ' : τ ≠ 0 := ne_of_gt hτ
  set p : ι → ℝ := h₀ + fun i => τ * (F i / d i) with hp
  -- pointwise: d h₁² + τ h₁ (L h₁) = d p h₁
  have key : ∀ i, d i * h₁ i ^ 2 + τ * (h₁ i * (L *ᵥ h₁) i) = d i * p i * h₁ i := by
    intro i
    have hdi : d i ≠ 0 := ne_of_gt (hd i)
    have e := heq i
    have e2 : d i * h₁ i + τ * (L *ᵥ h₁) i = d i * h₀ i + τ * F i := by
      have : τ * (d i / τ * h₁ i + (L *ᵥ h₁) i) = τ * (d i / τ * h₀ i + F i) := by rw [e]
      field_simp at this
      linarith
    have e3 : d i * p i = d i * h₀ i + τ * F i := by
      simp only [hp, Pi.add_apply]; field_simp
    rw [e3, ← e2]; ring
  have hsum := Finset.sum_congr rfl fun i (_ : i ∈ Finset.univ) => key i
  rw [Finset.sum_add_distrib, ← Finset.mul_sum] at hsum
  have hdot : h₁ ⬝ᵥ (L *ᵥ h₁) = ∑ i, h₁ i * (L *ᵥ h₁) i := rfl
  have hLh := hL h₁
  rw [hdot] at hLh
  have hle : normD d h₁ ^ 2 ≤ normD d p * normD d h₁ := by
    rw [normD_sq d hd]
    have := cauchy_schwarz_D d hd p h₁
    nlinarith [mul_nonneg hτ.le hLh]
  have hp1 : normD d h₁ ≤ normD d p := by
    have h0 := normD_nonneg d h₁
    have h1 := normD_nonneg d p
    nlinarith
  calc normD d h₁ ≤ normD d p := hp1
    _ ≤ normD d h₀ + normD d (fun i => τ * (F i / d i)) := normD_add_le d hd _ _
    _ = normD d h₀ + τ * normD d (fun i => F i / d i) := by rw [normD_smul d τ hτ.le]

/-- **Theorem 1** with `L = lapMatrix w g` (symmetric `w ≥ 0`, `g ≥ 0`), via A0. -/
theorem theorem1_lap [DecidableEq ι] (d : ι → ℝ) (hd : ∀ i, 0 < d i) (w : ι → ι → ℝ)
    (hw : ∀ i j, w i j = w j i) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ)
    (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i = d i / τ * h₀ i + F i) :
    normD d h₁ ≤ normD d h₀ + τ * normD d (fun i => F i / d i) :=
  theorem1 d hd _ (lapMatrix_psd w hw hw0 g hg) τ hτ h₀ h₁ F heq

end Problem1
