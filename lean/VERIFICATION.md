# Correspondence between the article statements and the Lean proofs

## Environment

- Lean: `leanprover/lean4:v4.36.0` (`4.36.0`, commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`).
- Lake: `5.0.0-src+611c117`.
- Mathlib: `v4.36.0`, pinned in `lake-manifest.json` at revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`.

Build:

```
lake exe cache get
lake build
```

In every statement below `ι` is bound by the file context `variable {ι : Type*} [Fintype ι]`;
where needed, `DecidableEq ι` and `Nonempty ι` are stated in the theorem itself.
No file contains `sorry`, `admit` or a user-declared `axiom`.

## Full text of the main definitions

`Masala1/Asoslar.lean`:

```lean
def lap (w : ι → ι → ℝ) (g : ι → ℝ) (v : ι → ℝ) (i : ι) : ℝ :=
  ∑ j, w i j * (v i - v j) + g i * v i

def lapMatrix [DecidableEq ι] (w : ι → ι → ℝ) (g : ι → ℝ) : Matrix ι ι ℝ :=
  fun i j => (if i = j then ∑ k, w i k + g i else 0) - w i j

noncomputable def normD (d v : ι → ℝ) : ℝ :=
  Real.sqrt (∑ i, d i * v i ^ 2)
```

`Masala1/Lemma2.lean`:

```lean
def tri (n : ℕ) (σ c ce : ℝ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ := fun i j =>
  if (i : ℕ) = j then σ + (if (i : ℕ) = 0 then ce else c) + (if (i : ℕ) = n then ce else c)
  else if (i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i then -c else 0

def e1 (n : ℕ) : Fin (n + 1) → ℝ := Pi.single 0 1
def eM (n : ℕ) : Fin (n + 1) → ℝ := Pi.single (Fin.last n) 1

def Lam (n : ℕ) (ce : ℝ) (α β : Fin (n + 1) → ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  ce • !![1 - α 0, -β 0; -α (Fin.last n), 1 - β (Fin.last n)]
```

`Masala1/Teorema2.lean`:

```lean
noncomputable def sysMatrix (d : ι → ℝ) (τ : ℝ) (w : ι → ι → ℝ) (g e : ι → ℝ) :
    Matrix ι ι ℝ :=
  fun i j => (if i = j then d i / τ + ∑ k, w i k + g i + e i else 0) - w i j
```

The definition of `tri` is checked on two small cases (`Masala1/Lemma3.lean`):

```lean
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
```

## Correspondence table

| Article statement | Lean name | File | Full Lean statement | Proved |
|---|---|---|---|---|
| A0: energy identity for the discrete Laplacian | `lap_energy_identity` | [Asoslar.lean](./Masala1/Asoslar.lean) | `theorem lap_energy_identity (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g v : ι → ℝ) : ∑ i, v i * lap w g v i = (1 / 2) * ∑ i, ∑ j, w i j * (v i - v j) ^ 2 + ∑ i, g i * v i ^ 2` | Yes |
| A0: the Laplacian is positive semi-definite | `lap_nonneg` | [Asoslar.lean](./Masala1/Asoslar.lean) | `theorem lap_nonneg (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (v : ι → ℝ) : 0 ≤ ∑ i, v i * lap w g v i` | Yes |
| A0: positive semi-definiteness and symmetry in matrix form | `lapMatrix_psd`, `lapMatrix_isSymm` | [Asoslar.lean](./Masala1/Asoslar.lean) | `theorem lapMatrix_psd [DecidableEq ι] (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (v : ι → ℝ) : 0 ≤ v ⬝ᵥ (lapMatrix w g *ᵥ v)`<br><br>`theorem lapMatrix_isSymm [DecidableEq ι] (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g : ι → ℝ) : (lapMatrix w g).IsSymm` | Yes |
| A1: conservation, pairwise cancellation of interior fluxes, boundary flux | `sum_sym_diff_eq_zero`, `sum_lap_eq_boundary`, `exchange_cancels` | [Asoslar.lean](./Masala1/Asoslar.lean), [Lemma1.lean](./Masala1/Lemma1.lean) | `theorem sum_sym_diff_eq_zero (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (h : ι → ℝ) : ∑ i, ∑ j, w i j * (h i - h j) = 0`<br><br>`theorem sum_lap_eq_boundary (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g h : ι → ℝ) : ∑ i, lap w g h i = ∑ i, g i * h i`<br><br>`theorem exchange_cancels {κ : Type*} [Fintype κ] (a t q : κ → ℝ) : ∑ k, (a k - q k) + ∑ k, (t k + q k) = ∑ k, a k + ∑ k, t k` | Yes |
| A1: general balance equation | `balance_general`, `lemma1_balance` | [Lemma1.lean](./Masala1/Lemma1.lean) | `theorem balance_general (d : ι → ℝ) (L : Matrix ι ι ℝ) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ) (heq : ∀ i, d i / τ * h₁ i + (L *ᵥ h₁) i = d i / τ * h₀ i + F i) : ∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, F i - ∑ i, (L *ᵥ h₁) i)`<br><br>`theorem lemma1_balance [DecidableEq ι] (d : ι → ℝ) (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g : ι → ℝ) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ) (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i = d i / τ * h₀ i + F i) : (∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, F i - ∑ i, (lapMatrix w g *ᵥ h₁) i)) ∧ (∑ i, (lapMatrix w g *ᵥ h₁) i = ∑ i, g i * h₁ i)` | Yes |
| A1: balance with a prescribed-head boundary | `lemma1_with_BD` | [Lemma1.lean](./Masala1/Lemma1.lean) | `theorem lemma1_with_BD [DecidableEq ι] (d : ι → ℝ) (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (g : ι → ℝ) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ s b : ι → ℝ) (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i = d i / τ * h₀ i + (s i + g i * b i)) : ∑ i, d i * (h₁ i - h₀ i) = τ * (∑ i, s i + ∑ i, g i * (b i - h₁ i))` | Yes |
| Theorem 1: unconditional stability for a positive semi-definite operator | `theorem1`, `theorem1_lap` | [Teorema1.lean](./Masala1/Teorema1.lean) | `theorem theorem1 (d : ι → ℝ) (hd : ∀ i, 0 < d i) (L : Matrix ι ι ℝ) (hL : ∀ v, 0 ≤ v ⬝ᵥ (L *ᵥ v)) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ) (heq : ∀ i, d i / τ * h₁ i + (L *ᵥ h₁) i = d i / τ * h₀ i + F i) : normD d h₁ ≤ normD d h₀ + τ * normD d (fun i => F i / d i)`<br><br>`theorem theorem1_lap [DecidableEq ι] (d : ι → ℝ) (hd : ∀ i, 0 < d i) (w : ι → ι → ℝ) (hw : ∀ i j, w i j = w j i) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (τ : ℝ) (hτ : 0 < τ) (h₀ h₁ F : ι → ℝ) (heq : ∀ i, d i / τ * h₁ i + (lapMatrix w g *ᵥ h₁) i = d i / τ * h₀ i + F i) : normD d h₁ ≤ normD d h₀ + τ * normD d (fun i => F i / d i)` | Yes |
| M0: monotonicity of a matrix with positive row sums and non-positive off-diagonal entries | `m0_nonneg`, `m0_monotone` | [Monotonlik.lean](./Masala1/Monotonlik.lean) | `theorem m0_nonneg (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0) (hrow : ∀ i, 0 < ∑ j, A i j) (x : ι → ℝ) (hx : ∀ i, 0 ≤ (A *ᵥ x) i) : ∀ i, 0 ≤ x i`<br><br>`theorem m0_monotone (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0) (hrow : ∀ i, 0 < ∑ j, A i j) (x y : ι → ℝ) (h : ∀ i, (A *ᵥ x) i ≤ (A *ᵥ y) i) : ∀ i, x i ≤ y i` | Yes |
| M0: inverse, uniqueness and existence of the solution | `m0_isUnit`, `m0_inv_nonneg`, `m0_existsUnique` | [Monotonlik.lean](./Masala1/Monotonlik.lean) | `theorem m0_isUnit [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0) (hrow : ∀ i, 0 < ∑ j, A i j) : IsUnit A`<br><br>`theorem m0_inv_nonneg [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0) (hrow : ∀ i, 0 < ∑ j, A i j) : ∀ i j, 0 ≤ A⁻¹ i j`<br><br>`theorem m0_existsUnique [DecidableEq ι] (A : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → A i j ≤ 0) (hrow : ∀ i, 0 < ∑ j, A i j) (r : ι → ℝ) : ∃! x, A *ᵥ x = r` | Yes |
| Lemma 2: properties of the condensed exchange matrix in the article case `cₑ = 2c` | `lemma2_article` | [Lemma2.lean](./Masala1/Lemma2.lean) | `theorem lemma2_article (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) : (∀ m, 0 ≤ α m) ∧ (∀ m, 0 ≤ β m) ∧ α (Fin.last n) = β 0 ∧ (∀ m, 0 ≤ 1 - α m - β m) ∧ (Lam n (2 * c) α β).IsSymm ∧ (∀ i j, i ≠ j → Lam n (2 * c) α β i j ≤ 0) ∧ (∀ i, 0 ≤ ∑ j, Lam n (2 * c) α β i j) ∧ (∀ v : Fin 2 → ℝ, 0 ≤ v ⬝ᵥ (Lam n (2 * c) α β *ᵥ v))` | Yes |
| Theorem 2: lower/upper bound and maximum principle without wells | `theorem2_lower`, `theorem2_upper`, `theorem2_maxprinciple` | [Teorema2.lean](./Masala1/Teorema2.lean) | `theorem theorem2_lower (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (x x0 b s : ι → ℝ) (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) = d i / τ * x0 i + s i) (hs : ∀ i, s i = 0) (m : ℝ) (hm0 : ∀ i, m ≤ x0 i) (hmb : ∀ i, m ≤ b i) : ∀ i, m ≤ x i`<br><br>`theorem theorem2_upper (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (x x0 b s : ι → ℝ) (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) = d i / τ * x0 i + s i) (hs : ∀ i, s i = 0) (M : ℝ) (hM0 : ∀ i, x0 i ≤ M) (hMb : ∀ i, b i ≤ M) : ∀ i, x i ≤ M`<br><br>`theorem theorem2_maxprinciple [Nonempty ι] (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (x x0 b s : ι → ℝ) (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) = d i / τ * x0 i + s i) (hs : ∀ i, s i = 0) : ∀ i, min (univ.inf' univ_nonempty x0) (univ.inf' univ_nonempty b) ≤ x i ∧ x i ≤ max (univ.sup' univ_nonempty x0) (univ.sup' univ_nonempty b)` | Yes |
| Theorem 2: comparison principle | `theorem2_comparison` | [Teorema2.lean](./Masala1/Teorema2.lean) | `theorem theorem2_comparison (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (x x0 b s x' x0' b' s' : ι → ℝ) (hx : ∀ i, d i / τ * x i + ∑ j, w i j * (x i - x j) + g i * (x i - b i) = d i / τ * x0 i + s i) (hx' : ∀ i, d i / τ * x' i + ∑ j, w i j * (x' i - x' j) + g i * (x' i - b' i) = d i / τ * x0' i + s' i) (h0 : ∀ i, x0 i ≤ x0' i) (hb : ∀ i, b i ≤ b' i) (hs : ∀ i, s i ≤ s' i) : ∀ i, x i ≤ x' i` | Yes |
| Theorem 2: M-matrix, uniqueness and the Picard linearisation step | `theorem2_picard` | [Teorema2.lean](./Masala1/Teorema2.lean) | `theorem theorem2_picard (d : ι → ℝ) (hd : ∀ i, 0 < d i) (τ : ℝ) (hτ : 0 < τ) (w : ι → ι → ℝ) (hw0 : ∀ i j, 0 ≤ w i j) (g : ι → ℝ) (hg : ∀ i, 0 ≤ g i) (e : ι → ℝ) (he : ∀ i, 0 ≤ e i) : let A := sysMatrix d τ w g e; (∀ i j, i ≠ j → A i j ≤ 0) ∧ (∀ i, 0 < ∑ j, A i j) ∧ IsUnit A ∧ (∀ i j, 0 ≤ A⁻¹ i j) ∧ (∀ r, ∃! x, A *ᵥ x = r) ∧ (∀ x y, (∀ i, (A *ᵥ x) i ≤ (A *ᵥ y) i) → ∀ i, x i ≤ y i)` | Yes |
| L3(a): splitting the aquitard head into two boundary responses and an interior remainder | `lemma3_decomposition` | [Lemma3.lean](./Masala1/Lemma3.lean) | `theorem lemma3_decomposition (n : ℕ) (σ c : ℝ) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) (u u0 : Fin (n + 1) → ℝ) (ht hb : ℝ) (hu : tri n σ c (2 * c) *ᵥ u = σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) : u = ht • α + hb • β + lemma3Remainder n α β u ht hb ∧ tri n σ c (2 * c) *ᵥ lemma3Remainder n α β u ht hb = σ • u0` | Yes |
| L3 auxiliary: equation for the weight `1−α−β` | `lemma3_weight_identity` | [Lemma3.lean](./Masala1/Lemma3.lean) | `theorem lemma3_weight_identity (n : ℕ) (σ c : ℝ) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) : tri n σ c (2 * c) *ᵥ lemma3Weight n α β = σ • (fun _ => (1 : ℝ))` | Yes |
| L3(b): lower and upper bounds of the remainder | `lemma3_remainder_lower`, `lemma3_remainder_upper` | [Lemma3.lean](./Masala1/Lemma3.lean) | `theorem lemma3_remainder_lower (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) (u u0 : Fin (n + 1) → ℝ) (ht hb m : ℝ) (hu : tri n σ c (2 * c) *ᵥ u = σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) (hm : ∀ i, m ≤ u0 i) : ∀ i, m * lemma3Weight n α β i ≤ lemma3Remainder n α β u ht hb i`<br><br>`theorem lemma3_remainder_upper (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) (u u0 : Fin (n + 1) → ℝ) (ht hb M : ℝ) (hu : tri n σ c (2 * c) *ᵥ u = σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) (hM : ∀ i, u0 i ≤ M) : ∀ i, lemma3Remainder n α β u ht hb i ≤ M * lemma3Weight n α β i` | Yes |
| L3(c): fluxes to the upper and lower aquifer, the remainders `G` and their bounds | `lemma3_flux` | [Lemma3.lean](./Masala1/Lemma3.lean) | `theorem lemma3_flux (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) (u u0 : Fin (n + 1) → ℝ) (ht hb m M : ℝ) (hu : tri n σ c (2 * c) *ᵥ u = σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) (hm : ∀ i, m ≤ u0 i) (hM : ∀ i, u0 i ≤ M) : let Gt := 2 * c * lemma3Remainder n α β u ht hb 0; let Gb := 2 * c * lemma3Remainder n α β u ht hb (Fin.last n); 2 * c * (u 0 - ht) = -2 * c * (1 - α 0) * ht + 2 * c * β 0 * hb + Gt ∧ 2 * c * m * lemma3Weight n α β 0 ≤ Gt ∧ Gt ≤ 2 * c * M * lemma3Weight n α β 0 ∧ 2 * c * (u (Fin.last n) - hb) = 2 * c * α (Fin.last n) * ht - 2 * c * (1 - β (Fin.last n)) * hb + Gb ∧ 2 * c * m * lemma3Weight n α β (Fin.last n) ≤ Gb ∧ Gb ≤ 2 * c * M * lemma3Weight n α β (Fin.last n)` | Yes |
| L3(d): maximum principle for the aquitard nodes | `lemma3_maximum_principle` | [Lemma3.lean](./Masala1/Lemma3.lean) | `theorem lemma3_maximum_principle (n : ℕ) (σ c : ℝ) (hσ : 0 < σ) (hc : 0 < c) (α β : Fin (n + 1) → ℝ) (hα : tri n σ c (2 * c) *ᵥ α = (2 * c) • e1 n) (hβ : tri n σ c (2 * c) *ᵥ β = (2 * c) • eM n) (u u0 : Fin (n + 1) → ℝ) (ht hb : ℝ) (hu : tri n σ c (2 * c) *ᵥ u = σ • u0 + (2 * c * ht) • e1 n + (2 * c * hb) • eM n) : ∀ i, min ht (min hb (lemma3_minU n u0)) ≤ u i ∧ u i ≤ max ht (max hb (lemma3_maxU n u0))` | Yes |

## Differences from the article and limits

- `theorem1` applies to any positive semi-definite matrix `L`; `theorem1_lap` is the special case of the discrete Laplacian with symmetric non-negative weights.
- `lemma2` takes the exchange conductance `cₑ` as a free parameter; the article condition `cₑ = 2c` is stated separately in `lemma2_article`.
- `theorem2_picard` also covers an additional diagonal `e ≥ 0`; `e = 0` is the plain linear system, `e = E'·A` corresponds to the Picard step.
- In Theorem 2 the terms `b` and `g` for an aquitard are supplied through `G` of L3(c).
- The proofs are about abstract real matrices and sums over a finite index set. They do not by themselves prove anything about particular geological parameters, an error estimate of the numerical algorithm, or the calibration of the physical model.
- The text of the article is not part of this Lean project; the correspondence is recorded through the comments in the Lean files and the named statements such as `theorem1_lap` and `lemma2_article`.
- The build prints style warnings (the `Mathlib` import style and the deprecated names `if_pos`/`if_neg`). They do not stop the build and do not affect the theorems.

## `#print axioms`

All 32 `#print axioms` commands in [Aksiomalar.lean](./Masala1/Aksiomalar.lean) are executed during `lake build`.
For every name the output is exactly `depends on axioms: [propext, Classical.choice, Quot.sound]`,
i.e. only the standard axioms of Lean/Mathlib. The output is saved in [axioms_output.txt](./axioms_output.txt).

Checked names:

`lap_energy_identity`, `lap_nonneg`, `lapMatrix_psd`, `lapMatrix_isSymm`,
`sum_sym_diff_eq_zero`, `sum_lap_eq_boundary`, `exchange_cancels`,
`balance_general`, `lemma1_balance`, `lemma1_with_BD`, `theorem1`,
`theorem1_lap`, `m0_nonneg`, `m0_isUnit`, `m0_inv_nonneg`,
`m0_existsUnique`, `m0_monotone`, `exists_alpha_beta`, `lemma2`,
`lemma2_article`, `theorem2_lower`, `theorem2_upper`,
`theorem2_maxprinciple`, `theorem2_comparison`, `theorem2_picard`,
`lemma3_fin_univ_nonempty`, `lemma3_decomposition`, `lemma3_weight_identity`,
`lemma3_remainder_lower`, `lemma3_remainder_upper`, `lemma3_flux`,
`lemma3_maximum_principle`.

## Worked example, M = 2

For `M = 2`, `σ = 1`, `c = 1`, `cₑ = 2c`, recomputed in exact rational arithmetic (Python `fractions`):

- `𝔗 = [[4, -1], [-1, 4]]`.
- `α = [8/15, 2/15]`, `β = [2/15, 8/15]`.
- `Λ = [[14/15, -4/15], [-4/15, 14/15]]`.
- `1 - α - β = [1/3, 1/3]`.

## Build result

`lake exe cache get` (Mathlib cache, 9117 files) and `lake build` on Windows 11 with Lean 4.36.0, 2026-12-04:

```text
✔ [18266/18268] Built Masala1 (15s)
Build completed successfully (18268 jobs).
```

All eight modules (`Asoslar`, `Lemma1`, `Teorema1`, `Monotonlik`, `Lemma2`, `Teorema2`, `Lemma3`, `Aksiomalar`)
were compiled from source; no errors and no `sorry`. The 32 `#print axioms` lines of the build log are
identical to [axioms_output.txt](./axioms_output.txt).
