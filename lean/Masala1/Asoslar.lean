import Mathlib

/-!
# Basic objects (Asoslar)

* `lap w g v i = ∑ j, w i j * (v i - v j) + g i * v i` — discrete Laplacian with
  Dirichlet coupling `g` (paper: matrix `𝕃`).
* `lapMatrix w g` — the same operator as a `Matrix`.
* `normD d v = √(∑ i, d i * v i ^ 2)` — the `D`-norm.
* A0: `∑ i, v i * lap w g v i ≥ 0`.
-/

open Finset Matrix

namespace Masala1

variable {ι : Type*} [Fintype ι]

/-- Discrete Laplacian with Dirichlet coupling. -/
def lap (w : ι → ι → ℝ) (g : ι → ℝ) (v : ι → ℝ) (i : ι) : ℝ :=
  ∑ j, w i j * (v i - v j) + g i * v i

/-- Matrix of `lap`: diagonal `∑ k, w i k + g i`, off-diagonal `-w i j`. -/
def lapMatrix [DecidableEq ι] (w : ι → ι → ℝ) (g : ι → ℝ) : Matrix ι ι ℝ :=
  fun i j => (if i = j then ∑ k, w i k + g i else 0) - w i j

theorem lapMatrix_mulVec [DecidableEq ι] (w : ι → ι → ℝ) (g v : ι → ℝ) :
    lapMatrix w g *ᵥ v = lap w g v := by
  funext i
  simp only [mulVec, dotProduct, lapMatrix, lap, sub_mul, ite_mul, zero_mul,
    Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true, mul_sub,
    add_mul, Finset.sum_mul]
  ring

/-- `D`-norm: `‖v‖_D = √(∑ i, d i * v i ^ 2)`. -/
noncomputable def normD (d v : ι → ℝ) : ℝ := Real.sqrt (∑ i, d i * v i ^ 2)

/-- Symmetric weights: the double sum of differences vanishes. -/
theorem sum_sym_diff_eq_zero (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (h : ι → ℝ) :
    ∑ i, ∑ j, w i j * (h i - h j) = 0 := by
  have h1 : ∑ i, ∑ j, w i j * (h i - h j) = ∑ i, ∑ j, w j i * (h j - h i) :=
    Finset.sum_comm
  have h2 : ∑ i, ∑ j, w j i * (h j - h i) = -∑ i, ∑ j, w i j * (h i - h j) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hw j i]; ring
  linarith

/-- A0 (identity): `∑ vᵢ (L v)ᵢ = ½ ∑ wᵢⱼ (vᵢ - vⱼ)² + ∑ gᵢ vᵢ²`. -/
theorem lap_energy_identity (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g v : ι → ℝ) :
    ∑ i, v i * lap w g v i =
      (1 / 2) * ∑ i, ∑ j, w i j * (v i - v j) ^ 2 + ∑ i, g i * v i ^ 2 := by
  have hS : ∑ i, ∑ j, w i j * (v i * (v i - v j)) =
      ∑ i, ∑ j, w i j * (v j * (v j - v i)) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hw]
  have h2 : ∑ i, ∑ j, w i j * (v i - v j) ^ 2 =
      ∑ i, ∑ j, w i j * (v i * (v i - v j)) + ∑ i, ∑ j, w i j * (v j * (v j - v i)) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    ring
  have h3 : ∑ i, v i * lap w g v i =
      ∑ i, ∑ j, w i j * (v i * (v i - v j)) + ∑ i, g i * v i ^ 2 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [lap]
    rw [mul_add, Finset.mul_sum]
    congr 1
    · exact Finset.sum_congr rfl fun j _ => by ring
    · ring
  linarith

/-- **A0**: the Laplacian with Dirichlet coupling is positive semi-definite. -/
theorem lap_nonneg (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (hw0 : ∀ i j, 0 ≤ w i j)
    (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (v : ι → ℝ) :
    0 ≤ ∑ i, v i * lap w g v i := by
  rw [lap_energy_identity w hw g v]
  have h1 : 0 ≤ ∑ i, ∑ j, w i j * (v i - v j) ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
      mul_nonneg (hw0 i j) (sq_nonneg _)
  have h2 : 0 ≤ ∑ i, g i * v i ^ 2 :=
    Finset.sum_nonneg fun i _ => mul_nonneg (hg i) (sq_nonneg _)
  linarith

/-- **A0** in matrix form: `0 ≤ v ⬝ᵥ (lapMatrix w g *ᵥ v)`. -/
theorem lapMatrix_psd [DecidableEq ι] (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i)
    (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (v : ι → ℝ) :
    0 ≤ v ⬝ᵥ (lapMatrix w g *ᵥ v) := by
  rw [lapMatrix_mulVec]
  exact lap_nonneg w hw hw0 g hg v

/-- `lapMatrix` is symmetric when `w` is. -/
theorem lapMatrix_isSymm [DecidableEq ι] (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i)
    (g : ι → ℝ) : (lapMatrix w g).IsSymm := by
  ext i j
  simp only [transpose_apply, lapMatrix]
  by_cases h : i = j
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h), hw]

end Masala1
