/-
Proposed Lean statements from the `quotients` track (REPORT.md, Section 8).
NOT built by this track (the Lean track owns the Lake project); proofs are the
intended tactic calls and must be checked there.
-/
import Mathlib

namespace MagicSquareCurves.Quotients

/-- The magic square with centre `m` and steps `S`, `D`, in the layout of the README. -/
def board (m S D : ℤ) : Fin 3 → Fin 3 → ℤ :=
  ![![m + S, m - S - D, m + D],
    ![m - S + D, m, m + S - D],
    ![m - D, m + S + D, m - S]]

/-- Theorem 7, specialised at u = 2: a magic square (all eight sums 367500) whose seven
cells outside `m + S - D`, `m + S + D` are plus or minus rational squares, hence squares
of Gaussian integers. Here (m, S, D) = (122500, 1564901, 117600). -/
theorem gaussian_seven_square_example :
    let m : ℤ := 122500; let S : ℤ := 1564901; let D : ℤ := 117600
    m + S = 1299 ^ 2 ∧ m - S - D = -(1249 ^ 2) ∧ m + D = 490 ^ 2 ∧
    m - S + D = -(1151 ^ 2) ∧ m = 350 ^ 2 ∧ m - D = 70 ^ 2 ∧ m - S = -(1201 ^ 2) ∧
    m + S - D = 1569801 ∧ m + S + D = 1805001 := by
  norm_num

/-- Duplication on y^2 = x^3 - x: x(2Q) - e = h_e(Q)^2 with
h_e = (x^2 - 2 e x + 1 - 2 e^2) / (2 y), as a polynomial identity after clearing
denominators (Proposition 4). -/
theorem duplication_square (x e : ℚ) (he : e = 0 ∨ e = 1 ∨ e = -1) :
    (x ^ 2 + 1) ^ 2 - 4 * e * (x ^ 3 - x) = (x ^ 2 - 2 * e * x + 1 - 2 * e ^ 2) ^ 2 := by
  rcases he with rfl | rfl | rfl <;> ring

/-- The tangent identity behind Theorem 7: 2x + x(2P) = λ^2 on y^2 = x^3 - x. -/
theorem tangent_identity (x : ℚ) :
    2 * x * (4 * x * (x ^ 2 - 1)) + (x ^ 2 + 1) ^ 2 = (3 * x ^ 2 - 1) ^ 2 := by
  ring

/-- Opposite-pair identities on Carlson's conic 3m^2 = 4(S^2 + SD + D^2). -/
theorem carlson_conic_pairs (m S D : ℚ) (h : 3 * m ^ 2 = 4 * (S ^ 2 + S * D + D ^ 2)) :
    3 * (m ^ 2 - S ^ 2) = (S + 2 * D) ^ 2 ∧ 3 * (m ^ 2 - D ^ 2) = (2 * S + D) ^ 2 ∧
    3 * (m ^ 2 - (S + D) ^ 2) = (S - D) ^ 2 := by
  exact ⟨by linear_combination h, by linear_combination h, by linear_combination h⟩

/-- Bremner's square in the Kummer model (Proposition 8): the progression points
(m, 425·205·565), (m + S, 373·23·527) and the two generators lie on E_D : y^2 = x^3 - D^2 x,
D = 138600, and the seventh condition 2m - (m + S) - D is 289^2. (That the progression
points are the doubles of -G1 and of -G2 + (0,0) is the PARI computation of
`bremner_kummer.gp`, not part of this statement.) -/
theorem bremner_kummer_data :
    let m : ℤ := 180625; let S : ℤ := -41496; let D : ℤ := 138600
    (425 * 205 * 565 : ℤ) ^ 2 = m ^ 3 - D ^ 2 * m ∧
    (373 * 23 * 527 : ℤ) ^ 2 = (m + S) ^ 3 - D ^ 2 * (m + S) ∧
    (31752000 : ℤ) ^ 2 = (-88200) ^ 3 - D ^ 2 * (-88200) ∧
    (158760000 : ℤ) ^ 2 = 315000 ^ 3 - D ^ 2 * 315000 ∧
    2 * m - (m + S) - D = 289 ^ 2 := by
  norm_num

end MagicSquareCurves.Quotients
