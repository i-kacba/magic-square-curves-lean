import MagicSquareCurves.SquareClass
import MagicSquareCurves.Example

/-!
# Two quartics of genus at most one

* `Phi`, the bicuspidal quartic of `search/low-degree/REPORT.md`, Theorem Q (§5), the only
  plane quartic with a genus-one lift of type `B = 0` for seven cells (that classification is
  computer algebra, not formalised). Lean checks its three representations, which make the pair
  products of the cells `2`, `3` and `6` times squares, and the resulting obstruction.
* `Gamma`, the quartic of `surfaces/quotients/REPORT.md`, Theorem 7, carrying rational curves of the
  seven-square surface of configuration A2 of that report (all cells except `m + S - D`,
  `m + S + D`; canonical name `7d`) over `ℚ(i)`. Lean checks the `κ`-identity
  `m (m - S)(m - D)(m + D) = -((m² + D²)/2)²` along it, hence no non-degenerate rational board, and
  the explicit Gaussian board with magic sum `367500`.
-/

namespace MagicSquareCurves

/-! ## The quartic `Phi` -/

/-- The bicuspidal quartic `Phi` of Theorem Q. -/
def Phi (m S D : ℚ) : ℚ :=
  (m ^ 2 + 4 * m * S - 3 * S ^ 2 - D ^ 2) ^ 2 - 8 * S ^ 2 * ((m - S) ^ 2 - D ^ 2)

/-- The three representations of `Phi`: the products of the cells at grid points `(-1, ±1)`,
`(0, ±1)` and `(1, ±1)` are `2`, `3` and `6` times squares along `Phi = 0` (away from `S = 0`). -/
theorem Phi_repr (m S D : ℚ) :
    Phi m S D = (m ^ 2 + 4 * m * S - 3 * S ^ 2 - D ^ 2) ^ 2
        - 8 * S ^ 2 * ((m - S - D) * (m - S + D)) ∧
      Phi m S D = (m ^ 2 + 4 * m * S - S ^ 2 - D ^ 2) ^ 2 - 12 * S ^ 2 * ((m - D) * (m + D)) ∧
      Phi m S D = (m ^ 2 + 4 * m * S + 5 * S ^ 2 - D ^ 2) ^ 2
        - 24 * S ^ 2 * ((m + S - D) * (m + S + D)) := by
  unfold Phi
  refine ⟨by ring, by ring, by ring⟩

/-- The seven cells of Theorem Q: all but the grid points `(0, 0)` and `(1, 0)` (board cells
`(1, 1)` and `(0, 0)`); canonical name `7g`. -/
def phiCells : Finset Cell := Finset.univ \ {(1, 1), (0, 0)}

/-- **No non-degenerate rational board on `Phi`.** A rational board on `Phi = 0` whose seven cells
of Theorem Q are rational squares is degenerate. -/
theorem Phi_obstruction {m S D : ℚ} (h : Phi m S D = 0)
    (hsq : ∀ c ∈ phiCells, IsSquare (square m S D c)) : IsDegenerate (square m S D) := by
  by_cases hS : S = 0
  · right
    exact ⟨(2, 2), (1, 1), by decide, by simp [hS]⟩
  · refine product_obstruction [(0, 1), (1, 0)] (by decide) (κ := 2) (by decide)
      (H := (m ^ 2 + 4 * m * S - 3 * S ^ 2 - D ^ 2) / (4 * S)) ?_ hsq
    simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, square_01, square_10]
    unfold Phi at h
    field_simp
    linear_combination (-2 : ℚ) * h

/-! ## The quartic `Gamma` and the Gaussian board -/

/-- The quartic `Γ_A2` of Theorem 7. -/
def Gamma (m S D : ℚ) : ℚ := D ^ 4 + 4 * D ^ 2 * S * m - 2 * D ^ 2 * m ^ 2 - 4 * S * m ^ 3 + 5 * m ^ 4

theorem Gamma_eq (m S D : ℚ) :
    Gamma m S D = (m ^ 2 + D ^ 2) ^ 2 + 4 * (m * (m - S) * ((m - D) * (m + D))) := by
  unfold Gamma; ring

/-- The seven cells of configuration A2: all but `m + S - D` and `m + S + D` (board cells `(1, 2)`
and `(2, 1)`). -/
def gammaCells : Finset Cell := Finset.univ \ {(1, 2), (2, 1)}

/-- **No non-degenerate rational board on `Γ_A2`.** Along `Γ_A2` the product of the cells `m`,
`m - S`, `m - D`, `m + D` is `-1` times a square, so a rational board on `Γ_A2` whose cells in A2
are rational squares is degenerate. -/
theorem Gamma_obstruction {m S D : ℚ} (h : Gamma m S D = 0)
    (hsq : ∀ c ∈ gammaCells, IsSquare (square m S D c)) : IsDegenerate (square m S D) := by
  refine product_obstruction [(1, 1), (2, 2), (2, 0), (0, 2)] (by decide) (κ := -1) (by decide)
    (H := (m ^ 2 + D ^ 2) / 2) ?_ hsq
  simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, square_11, square_22,
    square_20, square_02]
  rw [Gamma_eq] at h
  push_cast
  linear_combination (1 / 4 : ℚ) * h

/-- The Gaussian board of Theorem 7 at `u = 2`: `(m, S, D) = (122500, 1564901, 117600)`,
entries `1299², -1249², 490² / -1151², 350², 1569801 / 70², 1805001, -1201²`. -/
def gaussianBoard : Board ℤ := square 122500 1564901 117600

theorem gaussianBoard_on_Gamma : Gamma 122500 1564901 117600 = 0 := by
  unfold Gamma; norm_num

theorem gaussianBoard_isMagic : IsMagic gaussianBoard 367500 := by
  unfold gaussianBoard
  simpa using square_isMagic (122500 : ℤ) 1564901 117600

theorem gaussianBoard_injective : Function.Injective gaussianBoard := by
  unfold gaussianBoard
  decide +kernel

/-- An integer is a square in `ℤ[i]` iff it is plus or minus a perfect square. -/
theorem isSquare_intCast_gaussianInt_iff (n : ℤ) :
    IsSquare (n : GaussianInt) ↔ ∃ r : ℤ, n = r ^ 2 ∨ n = -r ^ 2 := by
  constructor
  · rintro ⟨z, hz⟩
    have hre := congrArg Zsqrtd.re hz
    have him := congrArg Zsqrtd.im hz
    simp only [Zsqrtd.re_intCast, Zsqrtd.im_intCast, Zsqrtd.re_mul, Zsqrtd.im_mul] at hre him
    have : z.re = 0 ∨ z.im = 0 := by
      have h2 : 2 * (z.re * z.im) = 0 := by linear_combination -him
      exact mul_eq_zero.mp ((mul_eq_zero.mp h2).resolve_left two_ne_zero)
    rcases this with h0 | h0
    · exact ⟨z.im, Or.inr (by rw [hre, h0]; ring)⟩
    · exact ⟨z.re, Or.inl (by rw [hre, h0]; ring)⟩
  · rintro ⟨r, rfl | rfl⟩
    · exact ⟨r, by push_cast; ring⟩
    · refine ⟨⟨0, r⟩, ?_⟩
      ext <;> simp [sq]

/-- **Seven Gaussian squares.** An entry of the Gaussian board is plus or minus a perfect square,
equivalently a square in `ℤ[i]`, exactly in the seven cells of A2. -/
theorem gaussianBoard_isSquare_iff (c : Cell) :
    IsSquare (gaussianBoard c : GaussianInt) ↔ c ∈ gammaCells := by
  rw [isSquare_intCast_gaussianInt_iff]
  have hns : ∀ (x : ℤ) (n : ℕ), (n : ℤ) ^ 2 < x → x < ((n : ℤ) + 1) ^ 2 →
      ¬ ∃ r : ℤ, x = r ^ 2 ∨ x = -r ^ 2 := by
    rintro x n h1 h2 ⟨r, hr | hr⟩
    · exact not_isSquare_of_between n h1 h2 ⟨r, by rw [hr]; ring⟩
    · nlinarith [sq_nonneg r, sq_nonneg (n : ℤ)]
  fin_cases c
  · exact iff_of_true ⟨1299, Or.inl (by decide)⟩ (by decide)
  · exact iff_of_true ⟨1249, Or.inr (by decide)⟩ (by decide)
  · exact iff_of_true ⟨490, Or.inl (by decide)⟩ (by decide)
  · exact iff_of_true ⟨1151, Or.inr (by decide)⟩ (by decide)
  · exact iff_of_true ⟨350, Or.inl (by decide)⟩ (by decide)
  · exact iff_of_false (hns _ 1252 (by decide) (by decide)) (by decide)
  · exact iff_of_true ⟨70, Or.inl (by decide)⟩ (by decide)
  · exact iff_of_false (hns _ 1343 (by decide) (by decide)) (by decide)
  · exact iff_of_true ⟨1201, Or.inr (by decide)⟩ (by decide)

end MagicSquareCurves
