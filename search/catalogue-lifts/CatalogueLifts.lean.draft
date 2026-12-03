/-
Proposed Lean statements of the catalogue-lifts track (search/catalogue-lifts/REPORT.md, section 6).
NOT compiled here (only the Lean track runs `lake`); every `ring` goal below is a polynomial identity
checked exactly by `check_identities.py`.

The two even families of quartics with eight square cell restrictions (centre free) are
F_p = p^2 Q2 + p Q1 + Q0.  Their discriminants in p are constant multiples of the product of the
eight non-centre cell forms, and the products of the four side cells and of the four corner cells
are constants times squares on every member.
-/
import Mathlib

namespace CatalogueLifts

/-- Product of the eight non-centre cell forms `m + iS + jD`, `(i, j) ≠ (0, 0)`. -/
def prod8 (m S D : ℤ) : ℤ :=
  (m - S - D) * (m - S) * (m - S + D) * (m - D) * (m + D) * (m + S - D) * (m + S) * (m + S + D)

/-- First family (earlier attack's template 113276). -/
def Q2a (m S D : ℤ) : ℤ := D^4 - 2*D^2*S^2 + 6*D^2*m^2 + S^4 + 6*S^2*m^2 - 3*m^4
def Q1a (m S D : ℤ) : ℤ := 2*(m^2 - D^2 - 3*S^2)*(3*m^2 + S^2 - D^2)
def Q0a (m S D : ℤ) : ℤ := (m^2 + 3*S^2 - D^2)^2

/-- Second family (template 119883). -/
def Q2b (m S D : ℤ) : ℤ := 9*D^4 - 2*D^2*S^2 - 10*D^2*m^2 + 9*S^4 - 10*S^2*m^2 + 5*m^4
def Q1b (m S D : ℤ) : ℤ := -2*(3*D^4 + 2*D^2*S^2 - 4*D^2*m^2 + 3*S^4 - 4*S^2*m^2 + m^4)
def Q0b (m S D : ℤ) : ℤ := (m^2 - S^2 - D^2)^2

/-- The anomalous quartic `J0` of the earlier attack is the member `p = ∞` of the first family. -/
def J0 (m S D : ℤ) : ℤ := -D^4 + 2*D^2*S^2 - 6*D^2*m^2 - S^4 - 6*S^2*m^2 + 3*m^4

theorem disc_a (m S D : ℤ) :
    Q1a m S D ^ 2 - 4 * Q0a m S D * Q2a m S D = 48 * prod8 m S D := by
  unfold Q1a Q0a Q2a prod8; ring

theorem disc_b (m S D : ℤ) :
    Q1b m S D ^ 2 - 4 * Q0b m S D * Q2b m S D = -16 * prod8 m S D := by
  unfold Q1b Q0b Q2b prod8; ring

theorem J0_eq (m S D : ℤ) : J0 m S D = -Q2a m S D := by
  unfold J0 Q2a; ring

/-- Side and corner identities (homogeneous parameter `p = a/b` would clear denominators; with `p`
a variable they are identities in `ℤ[p, m, S, D]`).  `Fa p = p^2 Q2a + p Q1a + Q0a`. -/
theorem side_a (p m S D : ℤ) :
    4*p*(p-2)*((m^2 - S^2)*(m^2 - D^2))
      = -(p^2 * Q2a m S D + p * Q1a m S D + Q0a m S D)
        + ((p-1)*m^2 + (p-3)*S^2 + (p+1)*D^2)^2 := by
  unfold Q2a Q1a Q0a; ring

theorem corner_a (p m S D : ℤ) :
    3*p*(p-2)*((m+S+D)*(m+S-D)*(m-S+D)*(m-S-D))
      = -(p^2 * Q2a m S D + p * Q1a m S D + Q0a m S D)
        + (m^2 + (3-2*p)*S^2 + (2*p-1)*D^2)^2 := by
  unfold Q2a Q1a Q0a; ring

theorem side_b (p m S D : ℤ) :
    4*p*(5*p-2)*((m^2 - S^2)*(m^2 - D^2))
      = -(p^2 * Q2b m S D + p * Q1b m S D + Q0b m S D)
        + ((5*p-1)*m^2 + (1-3*p)*(S^2 + D^2))^2 := by
  unfold Q2b Q1b Q0b; ring

theorem corner_b (p m S D : ℤ) :
    p*(5*p-2)*((m+S+D)*(m+S-D)*(m-S+D)*(m-S-D))
      = (p^2 * Q2b m S D + p * Q1b m S D + Q0b m S D)
        - (m^2 + (2*p-1)*(S^2 + D^2))^2 := by
  unfold Q2b Q1b Q0b; ring

/-- On `J0 = 0`, `48 * prod8 = Q1a^2`. -/
theorem J0_prod8 (m S D : ℤ) (h : J0 m S D = 0) : 48 * prod8 m S D = Q1a m S D ^ 2 := by
  have h2 : Q2a m S D = 0 := by linarith [J0_eq m S D]
  linear_combination (-1 : ℤ) * disc_a m S D - 4 * Q0a m S D * h2

/-- `3 * x^2 = y^2` forces `x = 0` over the integers (3-adic valuation; proof sketch, the exact
Mathlib lemma names may differ). -/
theorem three_sq_eq_sq {x y : ℤ} (h : 3 * x ^ 2 = y ^ 2) : x = 0 := by
  by_contra hx
  haveI : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  have hy : y ≠ 0 := by
    rintro rfl
    have : x ^ 2 = 0 := by linarith
    exact hx (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)
  have hv := congrArg (padicValInt 3) h
  rw [padicValInt.mul (by norm_num) (pow_ne_zero 2 hx), padicValInt.pow 2 hx,
    padicValInt.pow 2 hy, padicValInt.self (by norm_num : 1 < 3)] at hv
  omega

/-- No point of `J0` has its eight non-centre cells equal to non-zero integer squares (a common
square factor cancels). -/
theorem J0_not_eight_squares (m S D : ℤ) (a : Fin 8 → ℤ) (h : J0 m S D = 0)
    (hsq : prod8 m S D = (∏ k, a k) ^ 2) (hne : ∏ k, a k ≠ 0) : False := by
  have h1 := J0_prod8 m S D h
  rw [hsq] at h1
  have h3 : 3 * (4 * ∏ k, a k) ^ 2 = Q1a m S D ^ 2 := by linear_combination h1
  have := three_sq_eq_sq h3
  exact hne (by linarith [this])

/-- Homogenised member equation `a^2 Q2 + a b Q1 + b^2 Q0 = 0` (parameter `p = a/b`). -/
theorem member_disc (a b q2 q1 q0 : ℤ) (h : a^2 * q2 + a*b*q1 + b^2 * q0 = 0) :
    (2*a*q2 + b*q1)^2 = b^2 * (q1^2 - 4*q0*q2) := by
  linear_combination 4 * q2 * h

/-- Every point of a member of the second family with rational parameter (including `p = ∞`)
has `prod8 ≤ 0`; so its eight non-centre cells are never all non-zero squares. -/
theorem famb_prod8_nonpos (m S D a b : ℤ) (hab : a ≠ 0 ∨ b ≠ 0)
    (h : a^2 * Q2b m S D + a*b*Q1b m S D + b^2 * Q0b m S D = 0) : prod8 m S D ≤ 0 := by
  have key := member_disc a b _ _ _ h
  rw [disc_b] at key
  rcases eq_or_ne b 0 with hb | hb
  · -- p = ∞: then Q2b = 0 and Q1b^2 = -16 prod8
    have ha : a ≠ 0 := by tauto
    subst hb
    have h2 : Q2b m S D = 0 := by
      have : a^2 * Q2b m S D = 0 := by simpa using h
      rcases mul_eq_zero.mp this with h' | h'
      · exact absurd (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h') ha
      · exact h'
    have := disc_b m S D
    rw [h2] at this
    nlinarith [sq_nonneg (Q1b m S D)]
  · have hb2 : 0 < b^2 := by positivity
    nlinarith [sq_nonneg (2*a*Q2b m S D + b*Q1b m S D)]

/-- Every point of a member of the first family with rational parameter (including `p = ∞`) has
`48 b^2 prod8 = (2 a Q2a + b Q1a)^2` (with `p = a/b`). -/
theorem fama_member (m S D a b : ℤ)
    (h : a^2 * Q2a m S D + a*b*Q1a m S D + b^2 * Q0a m S D = 0) :
    (2*a*Q2a m S D + b*Q1a m S D)^2 = 48 * b^2 * prod8 m S D := by
  have key := member_disc a b _ _ _ h
  rw [disc_a] at key
  linear_combination key

end CatalogueLifts
