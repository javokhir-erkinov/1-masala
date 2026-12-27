import Problem1.Basics

/-!
# Lemma 1 (discrete mass balance) — core (A1)

* `sum_lap_eq_boundary`: for symmetric `w`, `∑ i, lap w g h i = ∑ i, g i * h i`
  (interior fluxes cancel in pairs; only the Dirichlet coupling remains).
* `exchange_cancels`: a flux `q` entering the aquifer balance with `-q` and the
  aquitard balance with `+q` contributes nothing to the total.
* `balance_general`, `lemma1_balance`: summed balance of `(D/τ + L) h₁ = D h₀/τ + F`.
-/

open Finset Matrix

namespace Problem1

variable {ι : Type*} [Fintype ι]

/-- Interior (symmetric) fluxes cancel: the row sums of `L h` reduce to the boundary terms. -/
theorem sum_lap_eq_boundary (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g h : ι → ℝ) :
    ∑ i, lap w g h i = ∑ i, g i * h i := by
  simp only [lap, Finset.sum_add_distrib, sum_sym_diff_eq_zero w hw h, zero_add]

/-- Same statement for the matrix form. -/
theorem sum_lapMatrix_mulVec [DecidableEq ι] (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i)
    (g h : ι → ℝ) : ∑ i, (lapMatrix w g *ᵥ h) i = ∑ i, g i * h i := by
  rw [lapMatrix_mulVec]; exact sum_lap_eq_boundary w hw g h

/-- Exchange flux (21): `-q` in the aquifer balance, `+q` in the aquitard balance. -/
theorem exchange_cancels {κ : Type*} [Fintype κ] (a t q : κ → ℝ) :
    ∑ k, (a k - q k) + ∑ k, (t k + q k) = ∑ k, a k + ∑ k, t k := by
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib]; ring

/-- Summed balance for an arbitrary matrix `L`:
`∑ dᵢ (h₁ᵢ - h₀ᵢ) = τ (∑ Fᵢ - ∑ (L h₁)ᵢ)`. -/
theorem balance_general (d : ι → ℝ) (L : Matrix ι ι ℝ) (τ : ℝ) (hτ : 0 < τ)
    (h₀ h₁ F : ι → ℝ)
    (heq : ∀ i, d i / τ * h₁ i + (L *ᵥ h₁) i = d i / τ * h₀ i + F i) :
    ∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, F i - ∑ i, (L *ᵥ h₁) i) := by
  have hτ' : τ ≠ 0 := ne_of_gt hτ
  have key : ∀ i, d i * (h₁ i - h₀ i) = τ * (F i - (L *ᵥ h₁) i) := by
    intro i
    have e := heq i
    have e2 : d i * (h₁ i - h₀ i) = τ * (d i / τ * h₁ i - d i / τ * h₀ i) := by
      field_simp
    rw [e2]; congr 1; linarith
  rw [Finset.sum_congr rfl fun i _ => key i, ← Finset.mul_sum, Finset.sum_sub_distrib]

/-- **Lemma 1 (core)**: with `L = lapMatrix w g` and symmetric `w`,
`∑ dᵢ (h₁ᵢ - h₀ᵢ) = τ (∑ Fᵢ - ∑ gᵢ h₁ᵢ)`; the `L`-part of the sum
consists only of boundary (Dirichlet) terms. -/
theorem lemma1_balance [DecidableEq ι] (d : ι → ℝ) (w : ι → ι → ℝ)
    (hw : ∀ i j, w i j = w j i) (g : ι → ℝ) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ)
    (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i = d i / τ * h₀ i + F i) :
    ∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, F i - ∑ i, (lapMatrix w g *ᵥ h₁) i) ∧
      ∑ i, (lapMatrix w g *ᵥ h₁) i = ∑ i, g i * h₁ i :=
  ⟨balance_general d _ τ hτ h₀ h₁ F heq, sum_lapMatrix_mulVec w hw g h₁⟩

/-- Lemma 1 in the paper's form: `F = s + g b` (sources plus prescribed heads `b`).
Then `ΔV = τ (∑ s + B_D)` with `B_D = ∑ gᵢ (bᵢ - h₁ᵢ)` the inflow from prescribed-head cells. -/
theorem lemma1_with_BD [DecidableEq ι] (d : ι → ℝ) (w : ι → ι → ℝ)
    (hw : ∀ i j, w i j = w j i) (g : ι → ℝ) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ s b : ι → ℝ)
    (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i =
      d i / τ * h₀ i + (s i + g i * b i)) :
    ∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, s i + ∑ i, g i * (b i - h₁ i)) := by
  obtain ⟨h1, h2⟩ := lemma1_balance d w hw g τ hτ h₀ h₁ _ heq
  rw [h1, h2]
  congr 1
  simp only [Finset.sum_add_distrib, mul_sub, Finset.sum_sub_distrib]
  ring

end Problem1
