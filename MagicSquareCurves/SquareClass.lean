import MagicSquareCurves.Layout

/-!
# Square-class obstructions

A board is degenerate if an entry is zero or two entries coincide (the 17 degeneracy lines of
`surfaces/invariants/NAMES.md`: the nine cell lines and the eight equal-entries lines). The
obstructions of the line and conic theorems all have one shape: along a curve, a product of cells
is a non-square rational constant `κ` times a square, so at a rational point where those cells are
rational squares one of them is zero (`product_obstruction`).
-/

namespace MagicSquareCurves

/-- A board is degenerate if an entry is zero or two entries coincide. -/
def IsDegenerate {R : Type*} [Zero R] (B : Board R) : Prop :=
  (∃ c, B c = 0) ∨ ∃ c d, c ≠ d ∧ B c = B d

section Entries

variable {R : Type*} [CommRing R] (m S D : R)

@[simp] theorem square_00 : square m S D (0, 0) = m + S := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_01 : square m S D (0, 1) = m - S - D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_02 : square m S D (0, 2) = m + D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_10 : square m S D (1, 0) = m - S + D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_11 : square m S D (1, 1) = m := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_12 : square m S D (1, 2) = m + S - D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_20 : square m S D (2, 0) = m - D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_21 : square m S D (2, 1) = m + S + D := by
  rw [square]; simp only [coeff]; push_cast; ring
@[simp] theorem square_22 : square m S D (2, 2) = m - S := by
  rw [square]; simp only [coeff]; push_cast; ring

end Entries

/-- Integers that are not squares of rationals: `-1`, `±2`, `±3`, `±6`. -/
def nonSquares : Finset ℤ := {-1, -2, -3, -6, 2, 3, 6}

theorem not_isSquare_of_mem_nonSquares {t : ℤ} (ht : t ∈ nonSquares) : ¬ IsSquare (t : ℚ) := by
  have key : ∀ n : ℕ, n ∈ ({2, 3, 6} : Finset ℕ) → ¬ IsSquare (n : ℚ) := by
    intro n hn hsq
    rw [Rat.isSquare_natCast_iff] at hsq
    obtain ⟨r, hr⟩ := hsq
    simp only [Finset.mem_insert, Finset.mem_singleton] at hn
    have hn6 : n ≤ 6 := by omega
    have : r ≤ 2 := by nlinarith
    interval_cases r <;> omega
  simp only [nonSquares, Finset.mem_insert, Finset.mem_singleton] at ht
  rcases ht with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · rintro ⟨r, hr⟩; push_cast at hr; nlinarith [mul_self_nonneg r]
  · rintro ⟨r, hr⟩; push_cast at hr; nlinarith [mul_self_nonneg r]
  · rintro ⟨r, hr⟩; push_cast at hr; nlinarith [mul_self_nonneg r]
  · rintro ⟨r, hr⟩; push_cast at hr; nlinarith [mul_self_nonneg r]
  · exact_mod_cast key 2 (by decide)
  · exact_mod_cast key 3 (by decide)
  · exact_mod_cast key 6 (by decide)

/-- `b x = a y` with `x`, `y` rational squares and `a b` not a square forces `y = 0`. -/
theorem eq_zero_of_ratio {x y : ℚ} {a b : ℤ} (hab : ¬ IsSquare ((a * b : ℤ) : ℚ))
    (h : (b : ℚ) * x = a * y) (hx : IsSquare x) (hy : IsSquare y) : y = 0 := by
  obtain ⟨u, rfl⟩ := hx
  obtain ⟨v, rfl⟩ := hy
  by_contra hv
  have hv' : v ≠ 0 := fun h0 => hv (by simp [h0])
  apply hab
  refine ⟨b * u / v, ?_⟩
  field_simp
  push_cast
  linear_combination (-(b : ℚ)) * h

/-- **Product obstruction.** If a product of cells of `A` equals `κ H²` with `κ` not a rational
square, and the cells of `A` are rational squares, then one of those cells is zero. -/
theorem product_obstruction {B : Board ℚ} {A : Finset Cell} (cs : List Cell)
    (hcs : ∀ c ∈ cs, c ∈ A) {κ : ℤ} (hκ : κ ∈ nonSquares) {H : ℚ}
    (hid : (cs.map B).prod = κ * H ^ 2) (hsq : ∀ c ∈ A, IsSquare (B c)) : IsDegenerate B := by
  left
  have hprod : IsSquare (cs.map B).prod := by
    clear hid
    induction cs with
    | nil => simp
    | cons c cs ih =>
      rw [List.map_cons, List.prod_cons]
      exact (hsq c (hcs c (by simp))).mul (ih fun d hd => hcs d (by simp [hd]))
  by_cases hH : H = 0
  · rw [hH] at hid
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero] at hid
    obtain ⟨x, hx, hx0⟩ := List.mem_map.mp (List.prod_eq_zero_iff.mp hid)
    exact ⟨x, hx0⟩
  · exfalso
    obtain ⟨r, hr⟩ := hprod
    apply not_isSquare_of_mem_nonSquares hκ
    refine ⟨r / H, ?_⟩
    field_simp
    linear_combination hid.symm.trans hr

end MagicSquareCurves
