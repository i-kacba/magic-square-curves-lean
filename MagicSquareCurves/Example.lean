import MagicSquareCurves.Symmetry

/-!
# The known seven-square example

The magic square of Bremner and Sallows, with all eight lines summing to `541875`:

    373²     289²    565²
    360721   425²    23²
    205²     527²    222121
-/

open Pointwise

namespace MagicSquareCurves

/-- The Bremner–Sallows magic square. -/
def bremnerSallows : Board ℤ
  | (0, 0) => 373 ^ 2
  | (0, 1) => 289 ^ 2
  | (0, 2) => 565 ^ 2
  | (1, 0) => 360721
  | (1, 1) => 425 ^ 2
  | (1, 2) => 23 ^ 2
  | (2, 0) => 205 ^ 2
  | (2, 1) => 527 ^ 2
  | (2, 2) => 222121

/-- Its centre and steps: `m = 425² = 180625`, `S = -41496`, `D = 138600`. -/
theorem bremnerSallows_eq_square : bremnerSallows = square 180625 (-41496) 138600 := by
  funext c
  fin_cases c <;> simp [bremnerSallows, square, coeff]

/-- The Bremner–Sallows square is magic with line sum `541875`. -/
theorem bremnerSallows_isMagic : IsMagic bremnerSallows 541875 := by
  rw [bremnerSallows_eq_square]
  simpa using square_isMagic (180625 : ℤ) (-41496) 138600

/-- An integer strictly between consecutive squares is not a square. -/
theorem not_isSquare_of_between {x : ℤ} (n : ℕ) (h₁ : (n : ℤ) ^ 2 < x) (h₂ : x < ((n : ℤ) + 1) ^ 2) :
    ¬ IsSquare x := by
  rintro ⟨r, rfl⟩
  have h₁' : (n : ℤ) < |r| := by nlinarith [sq_abs r, abs_nonneg r]
  have h₂' : |r| < (n : ℤ) + 1 := by nlinarith [sq_abs r, abs_nonneg r]
  omega

/-- Exactly the two cells `(1, 0)` (entry `360721`) and `(2, 2)` (entry `222121`)
are not perfect squares. -/
theorem bremnerSallows_isSquare_iff (c : Cell) :
    IsSquare (bremnerSallows c) ↔ c ≠ (1, 0) ∧ c ≠ (2, 2) := by
  fin_cases c
  · exact iff_of_true ⟨373, by decide⟩ (by decide)
  · exact iff_of_true ⟨289, by decide⟩ (by decide)
  · exact iff_of_true ⟨565, by decide⟩ (by decide)
  · exact iff_of_false (not_isSquare_of_between 600 (by decide) (by decide)) (by decide)
  · exact iff_of_true ⟨425, by decide⟩ (by decide)
  · exact iff_of_true ⟨23, by decide⟩ (by decide)
  · exact iff_of_true ⟨205, by decide⟩ (by decide)
  · exact iff_of_true ⟨527, by decide⟩ (by decide)
  · exact iff_of_false (not_isSquare_of_between 471 (by decide) (by decide)) (by decide)

/-- Exactly seven of the nine entries are perfect squares. -/
theorem bremnerSallows_card_squares :
    (Finset.univ.filter fun c => IsSquare (bremnerSallows c)).card = 7 := by
  simp only [bremnerSallows_isSquare_iff]
  decide

/-- The nine entries are distinct. -/
theorem bremnerSallows_injective : Function.Injective bremnerSallows := by
  decide

/-- **Bremner's square is on `7b`.** Its square cells are a symmetric image of the configuration
`7b = sevenSquareRep 1`: the released cells `(1, 0)` and `(2, 2)` (grid points `(-1, 1)`,
`(-1, 0)`) are the image of `{(0, 1), (2, 2)}` (grid points `(-1, -1)`, `(-1, 0)`). -/
theorem bremnerSallows_configuration :
    ∃ g : Sym, g • sevenSquareRep 1 = Finset.univ.filter fun c => IsSquare (bremnerSallows c) := by
  simp only [bremnerSallows_isSquare_iff]
  decide +kernel

end MagicSquareCurves
