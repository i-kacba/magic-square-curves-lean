import Mathlib

/-!
# The magic layout

A cell of the 3×3 board is a pair `(row, column)` in `Fin 3 × Fin 3`, read from the top left.
Every 3×3 magic square is `m + i S + j D` in the layout

    m+S     m-S-D   m+D
    m-S+D   m       m+S-D
    m-D     m+S+D   m-S

where `(i, j) = coeff c` is the coefficient pair of cell `c`.
-/

namespace MagicSquareCurves

/-- A cell `(row, column)` of the 3×3 board. -/
abbrev Cell := Fin 3 × Fin 3

/-- A 3×3 board with entries in `R`. -/
abbrev Board (R : Type*) := Cell → R

/-- The coefficient pair `(i, j)` of a cell: its entry is `m + i S + j D`. -/
def coeff : Cell → ℤ × ℤ
  | (0, 0) => (1, 0)
  | (0, 1) => (-1, -1)
  | (0, 2) => (0, 1)
  | (1, 0) => (-1, 1)
  | (1, 1) => (0, 0)
  | (1, 2) => (1, -1)
  | (2, 0) => (0, -1)
  | (2, 1) => (1, 1)
  | (2, 2) => (-1, 0)

/-- The board with centre `m` and steps `S`, `D`. -/
def square {R : Type*} [CommRing R] (m S D : R) : Board R :=
  fun c => m + ((coeff c).1 : R) * S + ((coeff c).2 : R) * D

/-- The eight lines of the board. -/
inductive Line
  | row (r : Fin 3)
  | col (c : Fin 3)
  | diag
  | antidiag
  deriving DecidableEq, Fintype

/-- The three cells of a line. -/
def Line.cells : Line → Fin 3 → Cell
  | .row r => fun k => (r, k)
  | .col c => fun k => (k, c)
  | .diag => fun k => (k, k)
  | .antidiag => fun k => (k, 2 - k)

/-- The sum of a board along a line. -/
def lineSum {R : Type*} [AddCommMonoid R] (B : Board R) (l : Line) : R :=
  ∑ k, B (l.cells k)

/-- All eight lines of `B` sum to `s`. -/
def IsMagic {R : Type*} [AddCommMonoid R] (B : Board R) (s : R) : Prop :=
  ∀ l, lineSum B l = s

theorem card_line : Fintype.card Line = 8 := by decide

section Ring

variable {R : Type*} [CommRing R]

/-- **Magic layout.** Over any commutative ring, all eight lines of `square m S D` sum to `3m`. -/
theorem square_isMagic (m S D : R) : IsMagic (square m S D) (3 * m) := by
  intro l
  cases l with
  | row r => fin_cases r <;> simp [lineSum, Line.cells, square, coeff, Fin.sum_univ_three] <;> ring
  | col c => fin_cases c <;> simp [lineSum, Line.cells, square, coeff, Fin.sum_univ_three] <;> ring
  | diag => simp [lineSum, Line.cells, square, coeff, Fin.sum_univ_three]; ring
  | antidiag => simp [lineSum, Line.cells, square, coeff, Fin.sum_univ_three]; ring

@[simp] theorem square_center (m S D : R) : square m S D (1, 1) = m := by simp [square, coeff]

/-- Over any commutative ring the centre and steps are determined by the board. -/
theorem square_injective {m S D m' S' D' : R} (h : square m S D = square m' S' D') :
    m = m' ∧ S = S' ∧ D = D' := by
  have h11 := congrFun h (1, 1)
  have h00 := congrFun h (0, 0)
  have h02 := congrFun h (0, 2)
  simp only [square, coeff] at h11 h00 h02
  push_cast at h11 h00 h02
  refine ⟨by linear_combination h11, by linear_combination h00 - h11,
    by linear_combination h02 - h11⟩

/-- **Converse of the magic layout.** Over any commutative ring, a board whose eight lines
share a common sum `s` is `square m S D` for a unique triple `(m, S, D)`, and `s = 3m`
with `m` the centre. No hypothesis on the characteristic is needed. -/
theorem eq_square_of_isMagic {B : Board R} {s : R} (hB : IsMagic B s) :
    s = 3 * B (1, 1) ∧ ∃! p : R × R × R, B = square p.1 p.2.1 p.2.2 := by
  have line (l : Line) := hB l
  have r0 := line (.row 0); have r1 := line (.row 1); have r2 := line (.row 2)
  have c0 := line (.col 0); have c1 := line (.col 1)
  have d := line .diag; have a := line .antidiag
  simp only [lineSum, Line.cells, Fin.sum_univ_three] at r0 r1 r2 c0 c1 d a
  simp only [Fin.isValue, Fin.reduceSub] at a
  have hs : s = 3 * B (1, 1) := by linear_combination r0 + r2 - c1 - d - a
  have hB' : B = square (B (1, 1)) (B (0, 0) - B (1, 1)) (B (0, 2) - B (1, 1)) := by
    funext c
    fin_cases c <;> simp [square, coeff]
    · linear_combination r0 + hs
    · linear_combination c0 - a
    · linear_combination r1 - c0 + a + hs
    · linear_combination a + hs
    · linear_combination c1 - r0
    · linear_combination d + hs
  refine ⟨hs, ⟨(B (1, 1), B (0, 0) - B (1, 1), B (0, 2) - B (1, 1)), hB', ?_⟩⟩
  rintro ⟨m, S, D⟩ h
  obtain ⟨hm, hS, hD⟩ := square_injective (h.symm.trans hB')
  exact Prod.ext hm (Prod.ext hS hD)

end Ring

end MagicSquareCurves
