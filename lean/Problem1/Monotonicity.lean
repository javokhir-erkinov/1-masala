import Mathlib

/-!
# Monotonicity (M0)

`A` with non-positive off-diagonal entries and strictly positive row sums:
`A x ≥ 0 → x ≥ 0`. Consequently `A` is invertible, `A⁻¹ ≥ 0`, every system
`A x = r` has exactly one solution, and the solution is monotone in `r`.
-/

open Finset Matrix

namespace Problem1

variable {ι : Type*} [Fintype ι]

/-- **M0**: `A x ≥ 0` implies `x ≥ 0`. -/
theorem m0_nonneg (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) (x : ι → ℝ) (hx : ∀ i, 0 ≤ (A *ᵥ x) i) :
    ∀ i, 0 ≤ x i := by
  by_contra hcon
  simp only [not_forall, not_le] at hcon
  obtain ⟨k, hk⟩ := hcon
  obtain ⟨i, -, hi⟩ := Finset.exists_min_image Finset.univ x ⟨k, Finset.mem_univ k⟩
  have hxi : x i < 0 := lt_of_le_of_lt (hi k (Finset.mem_univ _)) hk
  have h1 : (A *ᵥ x) i ≤ (∑ j, A i j) * x i := by
    rw [mulVec, dotProduct, Finset.sum_mul]
    refine Finset.sum_le_sum fun j _ => ?_
    by_cases hij : i = j
    · subst hij; exact le_refl _
    · exact mul_le_mul_of_nonpos_left (hi j (Finset.mem_univ _)) (hoff i j hij)
  have h2 : (∑ j, A i j) * x i < 0 := mul_neg_of_pos_of_neg (hrow i) hxi
  linarith [hx i]

/-- Monotone dependence on the right-hand side. -/
theorem m0_monotone (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) (x y : ι → ℝ) (h : ∀ i, (A *ᵥ x) i ≤ (A *ᵥ y) i) :
    ∀ i, x i ≤ y i := by
  intro i
  have := m0_nonneg A hoff hrow (y - x) (fun k => by
    rw [mulVec_sub, Pi.sub_apply]; linarith [h k]) i
  simp only [Pi.sub_apply] at this
  linarith

/-- `A` is injective as a linear map. -/
theorem m0_injective (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) : Function.Injective A.mulVec := by
  intro x y hxy
  funext i
  have a := m0_monotone A hoff hrow x y (fun k => by rw [hxy]) i
  have b := m0_monotone A hoff hrow y x (fun k => by rw [hxy]) i
  linarith

/-- `A` is invertible. -/
theorem m0_isUnit [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) : IsUnit A :=
  Matrix.mulVec_injective_iff_isUnit.mp (m0_injective A hoff hrow)

/-- All entries of `A⁻¹` are non-negative. -/
theorem m0_inv_nonneg [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) : ∀ i j, 0 ≤ A⁻¹ i j := by
  intro i j
  have hd : IsUnit A.det := (Matrix.isUnit_iff_isUnit_det A).mp (m0_isUnit A hoff hrow)
  have hcol : A *ᵥ (A⁻¹ *ᵥ Pi.single j 1) = Pi.single j 1 := by
    rw [mulVec_mulVec, Matrix.mul_nonsing_inv A hd, one_mulVec]
  have h := m0_nonneg A hoff hrow _ (fun k => by
    rw [hcol]
    by_cases hk : k = j
    · subst hk; simp
    · simp [hk]) i
  simpa [mulVec, dotProduct, Pi.single_apply] using h

/-- Every system `A x = r` has exactly one solution. -/
theorem m0_existsUnique [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0)
    (hrow : ∀ i, 0 < ∑ j, A i j) (r : ι → ℝ) : ∃! x, A *ᵥ x = r := by
  have hd : IsUnit A.det := (Matrix.isUnit_iff_isUnit_det A).mp (m0_isUnit A hoff hrow)
  refine ⟨A⁻¹ *ᵥ r, ?_, fun y hy => ?_⟩
  · show A *ᵥ (A⁻¹ *ᵥ r) = r
    rw [mulVec_mulVec, Matrix.mul_nonsing_inv A hd, one_mulVec]
  · apply m0_injective A hoff hrow
    rw [hy, mulVec_mulVec, Matrix.mul_nonsing_inv A hd, one_mulVec]

end Problem1
