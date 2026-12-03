import Mathlib

/-!
# The two conics `4(a² ∓ ab + b²) = 3m²`

On these conics the products `m² - x²` for the offsets `x = a, b, a ∓ b` are three times a
square. If `m ± x` are the entries of an opposite pair of cells (offsets `x` from the centre
`m`) and both are rational squares, then `m² - x²` is a rational square; since `3` is not a
rational square this forces `m² = x²`, so one of the two entries is `0`.
-/

namespace MagicSquareCurves

/-- Identities on the conic `4(a² - ab + b²) = 3m²`, over any commutative ring. -/
theorem minusConic_identities {R : Type*} [CommRing R] {m a b : R}
    (h : 4 * (a ^ 2 - a * b + b ^ 2) = 3 * m ^ 2) :
    3 * (m ^ 2 - a ^ 2) = (a - 2 * b) ^ 2 ∧
      3 * (m ^ 2 - b ^ 2) = (2 * a - b) ^ 2 ∧
      3 * (m ^ 2 - (a - b) ^ 2) = (a + b) ^ 2 :=
  ⟨by linear_combination -h, by linear_combination -h, by linear_combination -h⟩

/-- Identities on the conic `4(a² + ab + b²) = 3m²`, over any commutative ring. -/
theorem plusConic_identities {R : Type*} [CommRing R] {m a b : R}
    (h : 4 * (a ^ 2 + a * b + b ^ 2) = 3 * m ^ 2) :
    3 * (m ^ 2 - a ^ 2) = (a + 2 * b) ^ 2 ∧
      3 * (m ^ 2 - b ^ 2) = (2 * a + b) ^ 2 ∧
      3 * (m ^ 2 - (a + b) ^ 2) = (a - b) ^ 2 :=
  ⟨by linear_combination -h, by linear_combination -h, by linear_combination -h⟩

/-- `3` is not the square of a rational number: `3 u² = v²` forces `u = 0`. -/
theorem eq_zero_of_three_mul_sq_eq_sq {u v : ℚ} (h : 3 * u ^ 2 = v ^ 2) : u = 0 := by
  by_contra hu
  have h3 : IsSquare (3 : ℚ) := ⟨v / u, by field_simp; linear_combination h⟩
  rw [Rat.isSquare_ofNat_iff] at h3
  obtain ⟨r, hr⟩ := h3
  have : r ≤ 1 := by nlinarith
  interval_cases r <;> omega

private theorem eq_of_three_mul_eq_sq {x y z : ℚ} (h : 3 * (x - y) = z ^ 2)
    (hs : IsSquare (x - y)) : x = y := by
  obtain ⟨u, hu⟩ := hs
  have : u = 0 := eq_zero_of_three_mul_sq_eq_sq (v := z) (by rw [← h, hu]; ring)
  subst this
  linear_combination hu

/-- On the rational conic `4(a² - ab + b²) = 3m²`, if `m² - x²` is a square for an offset
`x ∈ {a, b, a - b}` (for instance because `m + x` and `m - x` are both squares), then
`m² = x²`. -/
theorem minusConic_isSquare {m a b : ℚ} (h : 4 * (a ^ 2 - a * b + b ^ 2) = 3 * m ^ 2) :
    (IsSquare (m ^ 2 - a ^ 2) → m ^ 2 = a ^ 2) ∧
      (IsSquare (m ^ 2 - b ^ 2) → m ^ 2 = b ^ 2) ∧
      (IsSquare (m ^ 2 - (a - b) ^ 2) → m ^ 2 = (a - b) ^ 2) := by
  obtain ⟨h1, h2, h3⟩ := minusConic_identities h
  exact ⟨eq_of_three_mul_eq_sq h1, eq_of_three_mul_eq_sq h2, eq_of_three_mul_eq_sq h3⟩

/-- On the rational conic `4(a² + ab + b²) = 3m²`, if `m² - x²` is a square for an offset
`x ∈ {a, b, a + b}`, then `m² = x²`. -/
theorem plusConic_isSquare {m a b : ℚ} (h : 4 * (a ^ 2 + a * b + b ^ 2) = 3 * m ^ 2) :
    (IsSquare (m ^ 2 - a ^ 2) → m ^ 2 = a ^ 2) ∧
      (IsSquare (m ^ 2 - b ^ 2) → m ^ 2 = b ^ 2) ∧
      (IsSquare (m ^ 2 - (a + b) ^ 2) → m ^ 2 = (a + b) ^ 2) := by
  obtain ⟨h1, h2, h3⟩ := plusConic_identities h
  exact ⟨eq_of_three_mul_eq_sq h1, eq_of_three_mul_eq_sq h2, eq_of_three_mul_eq_sq h3⟩

end MagicSquareCurves
