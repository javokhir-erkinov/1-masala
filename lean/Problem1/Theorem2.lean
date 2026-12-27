import Problem1.Monotonicity

/-!
# Theorem 2 (discrete maximum principle)

System: `dᵢ/τ xᵢ + ∑ⱼ wᵢⱼ (xᵢ - xⱼ) + gᵢ (xᵢ - bᵢ) = dᵢ/τ x0ᵢ + sᵢ`.
`sysMatrix d τ w g e` is `𝔸 = D/τ + 𝕃` with an extra non-negative diagonal `e`
(Picard: linearised evaporation `E'·A`); `e = 0` gives `𝔸` itself.
-/

open Finset Matrix

namespace Problem1

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `𝔸 + diag e`. -/
noncomputable def sysMatrix (d : ι → ℝ) (τ : ℝ) (w : ι → ι → ℝ) (g e : ι → ℝ) :
    Matrix ι ι ℝ :=
  fun i j => (if i = j then d i / τ + ∑ k, w i k + g i + e i else 0) - w i j

theorem sysMatrix_mulVec (d : ι → ℝ) (τ : ℝ) (w : ι → ι → ℝ) (g e x : ι → ℝ) (i : ι) :
    (sysMatrix d τ w g e *ᵥ x) i =
      d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * x i + e i * x i := by
  simp only [mulVec, dotProduct, sysMatrix, sub_mul, ite_mul, zero_mul,
    Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, if_true, mul_sub,
    Finset.sum_mul]
  rw [← Finset.sum_mul]
  ring

theorem sysMatrix_row (d : ι → ℝ) (τ : ℝ) (w : ι → ι → ℝ) (g e : ι → ℝ) (i : ι) :
    ∑ j, sysMatrix d τ w g e i j = d i / τ + g i + e i := by
  simp only [sysMatrix, Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, if_true]
  ring

theorem sysMatrix_off (d : ι → ℝ) (τ : ℝ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j)
    (g e : ι → ℝ) : ∀ i j, i ≠ j → sysMatrix d τ w g e i j ≤ 0 := by
  intro i j hij
  simp only [sysMatrix, if_neg hij]
  linarith [hw0 i j]

theorem sysMatrix_rowpos (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ)
    (w : ι → ι → ℝ) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (e : ι → ℝ) (he : ∀ i, 0 ≤ e i) :
    ∀ i, 0 < ∑ j, sysMatrix d τ w g e i j := by
  intro i
  rw [sysMatrix_row]
  have := div_pos (hd i) hτ
  linarith [hg i, he i]

/-- **Theorem 2 (a)**, lower bound: if `m ≤ x0` and `m ≤ b` and `s = 0`, then `m ≤ x`. -/
theorem theorem2_lower (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ)
    (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (x x0 b s : ι → ℝ)
    (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) =
      d i / τ * x0 i + s i)
    (hs : ∀ i, s i = 0) (m : ℝ) (hm0 : ∀ i, m ≤ x0 i) (hmb : ∀ i, m ≤ b i) :
    ∀ i, m ≤ x i := by
  have h := m0_nonneg (sysMatrix d τ w g 0) (sysMatrix_off d τ w hw0 g 0)
    (sysMatrix_rowpos d hd τ hτ w g hg 0 fun _ => le_refl 0) (fun i => x i - m) (fun i => by
      rw [sysMatrix_mulVec]
      have hsum : ∑ j, w i j * ((x i - m) - (x j - m)) = ∑ j, w i j * (x i - x j) :=
        Finset.sum_congr rfl fun j _ => by ring
      rw [hsum]
      have e := hx i
      have p1 := mul_nonneg (div_pos (hd i) hτ).le (sub_nonneg.mpr (hm0 i))
      have p2 := mul_nonneg (hg i) (sub_nonneg.mpr (hmb i))
      simp only [Pi.zero_apply, zero_mul, add_zero]
      rw [hs i] at e
      nlinarith)
  intro i
  linarith [h i]

/-- **Theorem 2 (a)**, upper bound: if `x0 ≤ M` and `b ≤ M` and `s = 0`, then `x ≤ M`. -/
theorem theorem2_upper (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ)
    (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (x x0 b s : ι → ℝ)
    (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) =
      d i / τ * x0 i + s i)
    (hs : ∀ i, s i = 0) (M : ℝ) (hM0 : ∀ i, x0 i ≤ M) (hMb : ∀ i, b i ≤ M) :
    ∀ i, x i ≤ M := by
  have h := m0_nonneg (sysMatrix d τ w g 0) (sysMatrix_off d τ w hw0 g 0)
    (sysMatrix_rowpos d hd τ hτ w g hg 0 fun _ => le_refl 0) (fun i => M - x i) (fun i => by
      rw [sysMatrix_mulVec]
      have hsum : ∑ j, w i j * ((M - x i) - (M - x j)) = -∑ j, w i j * (x i - x j) := by
        rw [← Finset.sum_neg_distrib]
        exact Finset.sum_congr rfl fun j _ => by ring
      rw [hsum]
      have e := hx i
      have p1 := mul_nonneg (div_pos (hd i) hτ).le (sub_nonneg.mpr (hM0 i))
      have p2 := mul_nonneg (hg i) (sub_nonneg.mpr (hMb i))
      simp only [Pi.zero_apply, zero_mul, add_zero]
      rw [hs i] at e
      nlinarith)
  intro i
  linarith [h i]

/-- **Theorem 2 (a)**: `min(min x0, min b) ≤ xᵢ ≤ max(max x0, max b)` when `s = 0`. -/
theorem theorem2_maxprinciple [Nonempty ι] (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ)
    (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (x x0 b s : ι → ℝ)
    (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) =
      d i / τ * x0 i + s i)
    (hs : ∀ i, s i = 0) :
    ∀ i, min (univ.inf' univ_nonempty x0) (univ.inf' univ_nonempty b) ≤ x i ∧
      x i ≤ max (univ.sup' univ_nonempty x0) (univ.sup' univ_nonempty b) := by
  intro i
  constructor
  · exact theorem2_lower d hd τ hτ w hw0 g hg x x0 b s hx hs _
      (fun k => (min_le_left _ _).trans (Finset.inf'_le _ (Finset.mem_univ k)))
      (fun k => (min_le_right _ _).trans (Finset.inf'_le _ (Finset.mem_univ k))) i
  · exact theorem2_upper d hd τ hτ w hw0 g hg x x0 b s hx hs _
      (fun k => (Finset.le_sup' _ (Finset.mem_univ k)).trans (le_max_left _ _))
      (fun k => (Finset.le_sup' _ (Finset.mem_univ k)).trans (le_max_right _ _)) i

/-- **Theorem 2 (b)**: comparison principle. -/
theorem theorem2_comparison (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ)
    (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (x x0 b s x' x0' b' s' : ι → ℝ)
    (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) =
      d i / τ * x0 i + s i)
    (hx' : ∀ i, d i / τ * x' i + ∑ j, w i j * (x' i - x' j) + g i * (x' i - b' i) =
      d i / τ * x0' i + s' i)
    (h0 : ∀ i, x0 i ≤ x0' i) (hb : ∀ i, b i ≤ b' i) (hs : ∀ i, s i ≤ s' i) :
    ∀ i, x i ≤ x' i := by
  have h := m0_nonneg (sysMatrix d τ w g 0) (sysMatrix_off d τ w hw0 g 0)
    (sysMatrix_rowpos d hd τ hτ w g hg 0 fun _ => le_refl 0) (fun i => x' i - x i)
    (fun i => by
      rw [sysMatrix_mulVec]
      have hsum : ∑ j, w i j * ((x' i - x i) - (x' j - x j)) =
          ∑ j, w i j * (x' i - x' j) - ∑ j, w i j * (x i - x j) := by
        rw [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun j _ => by ring
      rw [hsum]
      have e := hx i
      have e' := hx' i
      have p1 := mul_nonneg (div_pos (hd i) hτ).le (sub_nonneg.mpr (h0 i))
      have p2 := mul_nonneg (hg i) (sub_nonneg.mpr (hb i))
      simp only [Pi.zero_apply, zero_mul, add_zero]
      nlinarith [hs i])
  intro i
  linarith [h i]

/-- **Theorem 2 (c)** and the M-matrix statement: with any extra diagonal `e ≥ 0`
(`e = 0`: the matrix `𝔸`; `e = E'·A`: a Picard matrix), the matrix has non-positive
off-diagonal entries, positive row sums, is invertible with `A⁻¹ ≥ 0`, every
system has exactly one solution, and the solution is monotone in the right-hand side. -/
theorem theorem2_picard (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ)
    (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i)
    (e : ι → ℝ) (he : ∀ i, 0 ≤ e i) :
    let A := sysMatrix d τ w g e
    (∀ i j, i ≠ j → A i j ≤ 0) ∧ (∀ i, 0 < ∑ j, A i j) ∧ IsUnit A ∧
      (∀ i j, 0 ≤ A⁻¹ i j) ∧ (∀ r, ∃! x, A *ᵥ x = r) ∧
      (∀ x y, (∀ i, (A *ᵥ x) i ≤ (A *ᵥ y) i) → ∀ i, x i ≤ y i) := by
  intro A
  have hoff := sysMatrix_off d τ w hw0 g e
  have hrow := sysMatrix_rowpos d hd τ hτ w g hg e he
  exact ⟨hoff, hrow, m0_isUnit A hoff hrow, m0_inv_nonneg A hoff hrow,
    m0_existsUnique A hoff hrow, m0_monotone A hoff hrow⟩

end Problem1
