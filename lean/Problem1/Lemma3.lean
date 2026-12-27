import Problem1.Lemma2

open Finset Matrix

namespace Problem1

def lemma3Remainder (n : ℕ) (α β u : Fin (n + 1) → ℝ) (ht hb : ℝ) :
    Fin (n + 1) → ℝ :=
  fun i => u i - ht * α i - hb * β i

def lemma3Weight (n : ℕ) (α β : Fin (n + 1) → ℝ) : Fin (n + 1) → ℝ :=
  fun i => 1 - α i - β i

example (σ c ce : ℝ) : tri 0 σ c ce = !![σ + 2 * ce] := by
  ext i j
  fin_cases i
  fin_cases j
  simp [tri]
  ring

example (σ c ce : ℝ) :
    tri 1 σ c ce = !![σ + c + ce, -c; -c, σ + c + ce] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [tri] <;> ring

theorem lemma3_fin_univ_nonempty (n : ℕ) :
    (Finset.univ : Finset (Fin (n + 1))).Nonempty :=
  ⟨⟨0, Nat.zero_lt_succ n⟩, Finset.mem_univ _⟩

noncomputable def lemma3_minU (n : ℕ) (u0 : Fin (n + 1) → ℝ) : ℝ :=
  Finset.univ.inf' (lemma3_fin_univ_nonempty n) u0

noncomputable def lemma3_maxU (n : ℕ) (u0 : Fin (n + 1) → ℝ) : ℝ :=
  Finset.univ.sup' (lemma3_fin_univ_nonempty n) u0

theorem lemma3_decomposition (n : ℕ) (σ c : ℝ) (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n)
    (u u0 : Fin (n + 1) → ℝ) (ht hb : ℝ)
    (hu : tri n σ c (2 * c) *ᵥ u =
      σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) :
    u = ht • α + hb • β + lemma3Remainder n α β u ht hb ∧
      tri n σ c (2 * c) *ᵥ lemma3Remainder n α β u ht hb = σ • u0 := by
  have hzdef : lemma3Remainder n α β u ht hb = u - ht • α - hb • β := by
    ext i
    simp [lemma3Remainder, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  constructor
  · ext i
    simp [lemma3Remainder, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  · rw [hzdef, mulVec_sub, mulVec_sub, mulVec_smul, mulVec_smul, hu, hα, hβ]
    ext i
    simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    ring

theorem lemma3_weight_identity (n : ℕ) (σ c : ℝ) (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) :
    tri n σ c (2 * c) *ᵥ lemma3Weight n α β = σ • (fun _ => (1 : ℝ)) := by
  have hones :
      tri n σ c (2 * c) *ᵥ (fun _ => (1 : ℝ)) =
        σ • (fun _ => (1 : ℝ)) + (2 * c) • e1 n + (2 * c) • eM n := by
    ext i
    rw [tri_mulVec_one]
    simp [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  have hwdef :
      lemma3Weight n α β = (fun _ => (1 : ℝ)) - α - β := by
    ext i
    simp [lemma3Weight, Pi.sub_apply]
  rw [hwdef, mulVec_sub, mulVec_sub, hones, hα, hβ]
  ext i
  simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  ring

theorem lemma3_remainder_lower (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n)
    (u u0 : Fin (n + 1) → ℝ) (ht hb m : ℝ)
    (hu : tri n σ c (2 * c) *ᵥ u =
      σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n)
    (hm : ∀ i, m ≤ u0 i) :
    ∀ i, m * lemma3Weight n α β i ≤ lemma3Remainder n α β u ht hb i := by
  let T := tri n σ c (2 * c)
  let z := lemma3Remainder n α β u ht hb
  let w := lemma3Weight n α β
  have hz := (lemma3_decomposition n σ c α β hα hβ u u0 ht hb hu).2
  have hw := lemma3_weight_identity n σ c α β hα hβ
  have hsys : T *ᵥ (z - m • w) = fun i => σ * (u0 i - m) := by
    rw [mulVec_sub, hz, mulVec_smul, hw]
    ext i
    simp [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    ring
  have hoff := tri_off n σ c (2 * c) hc.le
  have hrow := tri_rowpos n σ c (2 * c) hσ (by positivity)
  have hx : ∀ i, 0 ≤ (T *ᵥ (z - m • w)) i := by
    intro i
    rw [hsys]
    exact mul_nonneg hσ.le (sub_nonneg.mpr (hm i))
  have hnonneg := m0_nonneg T hoff hrow (z - m • w) hx
  intro i
  have hi := hnonneg i
  have hi' : 0 ≤ z i - m * w i := by
    simpa [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, z, w] using hi
  exact (sub_nonneg.mp hi')

theorem lemma3_remainder_upper (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n)
    (u u0 : Fin (n + 1) → ℝ) (ht hb M : ℝ)
    (hu : tri n σ c (2 * c) *ᵥ u =
      σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n)
    (hM : ∀ i, u0 i ≤ M) :
    ∀ i, lemma3Remainder n α β u ht hb i ≤ M * lemma3Weight n α β i := by
  let T := tri n σ c (2 * c)
  let z := lemma3Remainder n α β u ht hb
  let w := lemma3Weight n α β
  have hz := (lemma3_decomposition n σ c α β hα hβ u u0 ht hb hu).2
  have hw := lemma3_weight_identity n σ c α β hα hβ
  have hsys : T *ᵥ (M • w - z) = fun i => σ * (M - u0 i) := by
    rw [mulVec_sub, mulVec_smul, hw, hz]
    ext i
    simp [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    ring
  have hoff := tri_off n σ c (2 * c) hc.le
  have hrow := tri_rowpos n σ c (2 * c) hσ (by positivity)
  have hx : ∀ i, 0 ≤ (T *ᵥ (M • w - z)) i := by
    intro i
    rw [hsys]
    exact mul_nonneg hσ.le (sub_nonneg.mpr (hM i))
  have hnonneg := m0_nonneg T hoff hrow (M • w - z) hx
  intro i
  have hi := hnonneg i
  have hi' : 0 ≤ M * w i - z i := by
    simpa [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, z, w] using hi
  exact (sub_nonneg.mp hi')

theorem lemma3_flux (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n)
    (u u0 : Fin (n + 1) → ℝ) (ht hb m M : ℝ)
    (hu : tri n σ c (2 * c) *ᵥ u =
      σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n)
    (hm : ∀ i, m ≤ u0 i) (hM : ∀ i, u0 i ≤ M) :
    let Gt := 2 * c * lemma3Remainder n α β u ht hb 0
    let Gb := 2 * c * lemma3Remainder n α β u ht hb (Fin.last n)
    2 * c * (u 0 - ht) =
        -2 * c * (1 - α 0) * ht + 2 * c * β 0 * hb + Gt ∧
      2 * c * m * lemma3Weight n α β 0 ≤ Gt ∧
      Gt ≤ 2 * c * M * lemma3Weight n α β 0 ∧
      2 * c * (u (Fin.last n) - hb) =
        2 * c * α (Fin.last n) * ht -
          2 * c * (1 - β (Fin.last n)) * hb + Gb ∧
      2 * c * m * lemma3Weight n α β (Fin.last n) ≤ Gb ∧
      Gb ≤ 2 * c * M * lemma3Weight n α β (Fin.last n) := by
  let z := lemma3Remainder n α β u ht hb
  let w := lemma3Weight n α β
  have hdecomp := (lemma3_decomposition n σ c α β hα hβ u u0 ht hb hu).1
  have htop := congrFun hdecomp (0 : Fin (n + 1))
  have hbottom := congrFun hdecomp (Fin.last n)
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at htop hbottom
  have hzlo := lemma3_remainder_lower n σ c hσ hc α β hα hβ u u0 ht hb m hu hm
  have hzup := lemma3_remainder_upper n σ c hσ hc α β hα hβ u u0 ht hb M hu hM
  have h2c : 0 ≤ 2 * c := by positivity
  dsimp [z, w]
  constructor
  ·
    rw [htop]
    ring
  constructor
  · calc
      2 * c * m * lemma3Weight n α β 0 =
          (2 * c) * (m * lemma3Weight n α β 0) := by ring
      _ ≤ (2 * c) * lemma3Remainder n α β u ht hb 0 :=
        mul_le_mul_of_nonneg_left (hzlo 0) h2c
      _ = 2 * c * lemma3Remainder n α β u ht hb 0 := by ring
  constructor
  · calc
      2 * c * lemma3Remainder n α β u ht hb 0 ≤
          (2 * c) * (M * lemma3Weight n α β 0) :=
        mul_le_mul_of_nonneg_left (hzup 0) h2c
      _ = 2 * c * M * lemma3Weight n α β 0 := by ring
  constructor
  ·
    rw [hbottom]
    ring
  constructor
  · calc
      2 * c * m * lemma3Weight n α β (Fin.last n) =
          (2 * c) * (m * lemma3Weight n α β (Fin.last n)) := by ring
      _ ≤ (2 * c) * lemma3Remainder n α β u ht hb (Fin.last n) :=
        mul_le_mul_of_nonneg_left (hzlo (Fin.last n)) h2c
      _ = 2 * c * lemma3Remainder n α β u ht hb (Fin.last n) := by ring
  · calc
      2 * c * lemma3Remainder n α β u ht hb (Fin.last n) ≤
          (2 * c) * (M * lemma3Weight n α β (Fin.last n)) :=
        mul_le_mul_of_nonneg_left (hzup (Fin.last n)) h2c
      _ = 2 * c * M * lemma3Weight n α β (Fin.last n) := by ring

theorem lemma3_maximum_principle (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c)
    (α β : Fin (n + 1) → ℝ)
    (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n)
    (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n)
    (u u0 : Fin (n + 1) → ℝ) (ht hb : ℝ)
    (hu : tri n σ c (2 * c) *ᵥ u =
      σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) :
    ∀ i, min ht (min hb (lemma3_minU n u0)) ≤ u i ∧
      u i ≤ max ht (max hb (lemma3_maxU n u0)) := by
  let m := min ht (min hb (lemma3_minU n u0))
  let M := max ht (max hb (lemma3_maxU n u0))
  have hminU : ∀ i, lemma3_minU n u0 ≤ u0 i := by
    intro i
    change (Finset.univ.inf' (lemma3_fin_univ_nonempty n) u0) ≤ u0 i
    exact Finset.inf'_le _ (Finset.mem_univ i)
  have hmaxU : ∀ i, u0 i ≤ lemma3_maxU n u0 := by
    intro i
    change u0 i ≤ Finset.univ.sup' (lemma3_fin_univ_nonempty n) u0
    exact Finset.le_sup' _ (Finset.mem_univ i)
  have hmht : m ≤ ht := by
    dsimp [m]
    exact min_le_left _ _
  have hmhb : m ≤ hb := by
    dsimp [m]
    exact (min_le_right _ _).trans (min_le_left _ _)
  have hmin : ∀ i, m ≤ u0 i := by
    intro i
    exact (show m ≤ lemma3_minU n u0 from by
      dsimp [m]
      exact (min_le_right _ _).trans (min_le_right _ _)).trans (hminU i)
  have hMht : ht ≤ M := by
    dsimp [M]
    exact le_max_left _ _
  have hMhb : hb ≤ M := by
    dsimp [M]
    exact (le_max_left _ _).trans (le_max_right _ _)
  have hmax : ∀ i, u0 i ≤ M := by
    intro i
    exact (hmaxU i).trans (show lemma3_maxU n u0 ≤ M from by
      dsimp [M]
      exact (le_max_right _ _).trans (le_max_right _ _))
  have hdecomp := (lemma3_decomposition n σ c α β hα hβ u u0 ht hb hu).1
  rcases lemma2_article n σ c hσ hc α β hα hβ with
    ⟨hαnonneg, hβnonneg, _, hweightnonneg, _, _, _, _⟩
  have hzlo := lemma3_remainder_lower n σ c hσ hc α β hα hβ u u0 ht hb m hu hmin
  have hzup := lemma3_remainder_upper n σ c hσ hc α β hα hβ u u0 ht hb M hu hmax
  intro i
  have hi := congrFun hdecomp i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hi
  have hsum : α i + β i + lemma3Weight n α β i = 1 := by
    simp [lemma3Weight]
  constructor
  · have hαterm : m * α i ≤ α i * ht := by
      nlinarith [mul_nonneg (hαnonneg i) (sub_nonneg.mpr hmht)]
    have hβterm : m * β i ≤ β i * hb := by
      nlinarith [mul_nonneg (hβnonneg i) (sub_nonneg.mpr hmhb)]
    calc
      m = m * (α i + β i + lemma3Weight n α β i) := by rw [hsum]; ring
      _ ≤ α i * ht + β i * hb + lemma3Remainder n α β u ht hb i :=
        by nlinarith [hαterm, hβterm, hzlo i]
      _ = u i := by rw [hi]; ring
  · have hαterm : α i * ht ≤ M * α i := by
      nlinarith [mul_nonneg (hαnonneg i) (sub_nonneg.mpr hMht)]
    have hβterm : β i * hb ≤ M * β i := by
      nlinarith [mul_nonneg (hβnonneg i) (sub_nonneg.mpr hMhb)]
    calc
      u i = α i * ht + β i * hb + lemma3Remainder n α β u ht hb i :=
        by rw [hi]; ring
      _ ≤ M * α i + M * β i + M * lemma3Weight n α β i :=
        by nlinarith [hαterm, hβterm, hzup i]
      _ = M * (α i + β i + lemma3Weight n α β i) := by ring
      _ = M := by rw [hsum]; ring

end Problem1
