import MagicSquareCurves.Configurations

/-!
# Picard numbers: the bookkeeping

Sources: `surfaces/picard/REPORT.md` (Proposition E2, Theorem E3, Theorem K2, Corollary P1),
`surfaces/picard/NINE.md` (Theorem N), referee reports `reviews/picard-k3/` and
`reviews/nine-picard/`.

For a set `A` of at least seven cells, `H²` of the minimal resolution of `X_A` splits over the even
subsets `T ⊆ A`. Every piece with `|T| ≤ 4` is algebraic; the piece of a six-set `T` has
transcendental rank `22 - ρ(K3_T)`, where `K3_T` is the six-line K3 surface of the type of `T`; the
piece of an eight-set has the transcendental rank `t(Oct_T)` of the eight-line double plane. Hence

  `ρ(X̃_A) = b₂(A) - Σ_{|T| = 6} (22 - ρ(K3_T)) - Σ_{|T| = 8} t(Oct_T)`.

This file proves the finite combinatorics (types of the six- and eight-subsets of every named
configuration, `b₂ = 78, 254, 766` from the closed form of Proposition E2) and derives the Picard
numbers from the geometric inputs, which enter as the named hypotheses of `PicardHypotheses`.
No algebraic geometry is formalised: `ρ`, `ρ(K3_T)` and `t(Oct_T)` are opaque numbers constrained
only by those hypotheses.
-/

open Pointwise

namespace MagicSquareCurves

/-! ## Types of six- and eight-sets -/

/-- The type `6a`, ..., `6p` (index `0`, ..., `15`) of a six-set of cells: the index of the named
configuration of which it is a symmetric image (`0` for sets of another size). -/
def sixType (T : Finset Cell) : Fin 16 :=
  ((List.finRange 16).find? fun i => decide (∃ g : Sym, g • sixSquareRep i = T)).getD 0

/-- The type `8a`, `8b`, `8c` (index `0`, `1`, `2`) of an eight-set of cells. -/
def eightType (T : Finset Cell) : Fin 3 :=
  ((List.finRange 3).find? fun i => decide (∃ g : Sym, g • eightSquareRep i = T)).getD 0

/-- `sixType` is correct: every six-set is a symmetric image of the configuration it names. -/
theorem sixType_spec :
    ∀ T ∈ (Finset.univ : Finset Cell).powersetCard 6, ∃ g : Sym, g • sixSquareRep (sixType T) = T := by
  decide +kernel

/-- `eightType` is correct. -/
theorem eightType_spec :
    ∀ T ∈ (Finset.univ : Finset Cell).powersetCard 8,
      ∃ g : Sym, g • eightSquareRep (eightType T) = T := by
  decide +kernel

/-- The number of six-subsets of `A` of type `6(a + i)`. -/
def sixTypeCount (A : Finset Cell) (i : Fin 16) : ℕ :=
  ((A.powersetCard 6).filter fun T => sixType T = i).card

/-- The number of eight-subsets of `A` of type `8(a + i)`. -/
def eightTypeCount (A : Finset Cell) (i : Fin 3) : ℕ :=
  ((A.powersetCard 8).filter fun T => eightType T = i).card

/-- **Six-line pieces of `7a`..`7h`** (rows), counted by type `6a`..`6p` (columns); for example
`7a` has `6b⁴ 6c² 6k`. This is the table of Corollary P1. -/
theorem sixTypeCount_seven :
    List.ofFn (fun j => List.ofFn (sixTypeCount (sevenSquareRep j))) =
      [[0, 4, 2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
       [1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
       [1, 0, 2, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0],
       [0, 0, 0, 1, 0, 0, 2, 0, 2, 0, 0, 1, 1, 0, 0, 0],
       [0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 0],
       [0, 0, 0, 0, 0, 0, 0, 4, 2, 0, 0, 0, 0, 0, 0, 1],
       [0, 0, 0, 0, 2, 0, 0, 0, 0, 2, 1, 0, 0, 2, 0, 0],
       [0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 2, 0, 1]] := by
  decide +kernel

/-- **Six- and eight-line pieces of `8a`, `8b`, `8c`.** Each has 28 six-subsets with these types
and one eight-subset, of its own type. -/
theorem typeCount_eight :
    List.ofFn (fun j => List.ofFn (sixTypeCount (eightSquareRep j))) =
      [[2, 4, 3, 1, 2, 4, 2, 2, 0, 2, 1, 0, 1, 2, 2, 0],
       [1, 2, 0, 2, 2, 2, 4, 4, 3, 0, 0, 2, 2, 2, 1, 1],
       [0, 0, 0, 0, 8, 0, 0, 0, 0, 4, 2, 4, 0, 8, 0, 2]] ∧
    List.ofFn (fun j => List.ofFn (eightTypeCount (eightSquareRep j))) =
      [[1, 0, 0], [0, 1, 0], [0, 0, 1]] := by
  constructor <;> decide +kernel

/-- **The nine cells.** Their 84 six-subsets have the types `6a`..`6p` with multiplicities
4, 8, 4, 4, 8, 8, 8, 8, 4, 4, 2, 4, 4, 8, 4, 2 (the orbit sizes), and their 9 eight-subsets the types
`8a`, `8b`, `8c` with multiplicities 4, 4, 1. -/
theorem typeCount_nine :
    ((Finset.univ : Finset Cell).powersetCard 6).card = 84 ∧
      List.ofFn (sixTypeCount (nineSquareRep 0)) = [4, 8, 4, 4, 8, 8, 8, 8, 4, 4, 2, 4, 4, 8, 4, 2] ∧
      ((Finset.univ : Finset Cell).powersetCard 8).card = 9 ∧
      List.ofFn (eightTypeCount (nineSquareRep 0)) = [4, 4, 1] := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> decide +kernel

/-! ## The second Betti number -/

/-- The concurrent triples (triple points) of the sub-arrangement of `A`. -/
def triplesOf (A : Finset Cell) : Finset (Finset Cell) := concurrentTriples.filter (· ⊆ A)

/-- The dimension of the `T`-piece of `H²`, by the closed form of Proposition E2:
`1 + t` for `T = ∅`, otherwise `3 - 2|T| + C(|T|, 2) + #₀(T) - #₃(T)`, where `#ₖ(T)` counts the triple
points `p` of `A` with `|T ∩ T_p| = k`. -/
def pieceDim (A T : Finset Cell) : ℤ :=
  if T = ∅ then 1 + (triplesOf A).card
  else 3 - 2 * T.card + (T.card.choose 2 : ℕ) + ((triplesOf A).filter fun t => Disjoint t T).card
    - ((triplesOf A).filter (· ⊆ T)).card

/-- `b₂` of the resolution of `X_A`: the sum of `pieceDim` over the even subsets of `A`. -/
def b2 (A : Finset Cell) : ℤ :=
  ∑ T ∈ A.powerset.filter (fun T => T.card % 2 = 0), pieceDim A T

/-- **`b₂ = 78, 254, 766`** for seven, eight and nine cells (every named configuration). -/
theorem b2_values :
    List.ofFn (fun i => b2 (sevenSquareRep i)) = [78, 78, 78, 78, 78, 78, 78, 78] ∧
      List.ofFn (fun i => b2 (eightSquareRep i)) = [254, 254, 254] ∧
      b2 (nineSquareRep 0) = 766 := by
  refine ⟨?_, ?_, ?_⟩ <;> decide +kernel

/-! ## The geometric inputs -/

/-- Picard numbers `ρ(K3_T)` of the sixteen six-line K3 surfaces `6a`..`6p` (Theorem K2). -/
def k3Rho : Fin 16 → ℤ := ![20, 19, 20, 20, 18, 19, 18, 19, 19, 19, 20, 19, 19, 18, 20, 20]

/-- Transcendental ranks `t(Oct_T)` of the eight-line double planes `8a`, `8b`, `8c` (Theorem N). -/
def octTrans : Fin 3 → ℤ := ![9, 10, 8]

/-- **Named hypotheses: the geometric inputs of the Picard computation**, as stated in
`surfaces/picard/REPORT.md` and `NINE.md`. Nothing here is proved in Lean.

* `rho A` is the Picard number of the minimal resolution of `X_A`, `rhoK3 i` that of the six-line
  K3 surface of type `6(a + i)`, `transOct i` the transcendental rank of the eight-line double plane
  of type `8(a + i)`.
* `decomposition`: Proposition E2 and Theorem E3 (written proof; dimension accounting independently
  refereed in `reviews/picard-k3/`).
* `rhoK3_eq`: Theorem K2 (independently refereed in `reviews/picard-k3/`).
* `transOct_eq`: Theorem N of `NINE.md` (written proof with computer algebra, independently
  refereed in `reviews/nine-picard/`). -/
structure PicardHypotheses where
  rho : Finset Cell → ℤ
  rhoK3 : Fin 16 → ℤ
  transOct : Fin 3 → ℤ
  decomposition : ∀ A : Finset Cell, 7 ≤ A.card →
    rho A = b2 A - (∑ T ∈ A.powersetCard 6, (22 - rhoK3 (sixType T)))
      - ∑ T ∈ A.powersetCard 8, transOct (eightType T)
  rhoK3_eq : rhoK3 = k3Rho
  transOct_eq : transOct = octTrans

/-- The Picard number given by the decomposition with the values of Theorems K2 and N. -/
def picardFormula (A : Finset Cell) : ℤ :=
  b2 A - (∑ T ∈ A.powersetCard 6, (22 - k3Rho (sixType T)))
    - ∑ T ∈ A.powersetCard 8, octTrans (eightType T)

theorem PicardHypotheses.rho_eq (H : PicardHypotheses) {A : Finset Cell} (hA : 7 ≤ A.card) :
    H.rho A = picardFormula A := by
  rw [H.decomposition A hA, H.rhoK3_eq, H.transOct_eq, picardFormula]

private theorem picardFormula_values :
    List.ofFn (fun i => picardFormula (sevenSquareRep i)) = [60, 57, 61, 56, 56, 58, 54, 54] ∧
      List.ofFn (fun i => picardFormula (eightSquareRep i)) = [164, 157, 150] ∧
      picardFormula (nineSquareRep 0) = 426 := by
  refine ⟨?_, ?_, ?_⟩ <;> decide +kernel

private theorem card_reps :
    (∀ i, 7 ≤ (sevenSquareRep i).card) ∧ (∀ i, 7 ≤ (eightSquareRep i).card) ∧
      7 ≤ (nineSquareRep 0).card := by
  refine ⟨?_, ?_, ?_⟩ <;> decide

/-- **Picard numbers of the seven-, eight- and nine-square surfaces**, modulo the named hypotheses:
`60, 57, 61, 56, 56, 58, 54, 54` for `7a`..`7h`; `164, 157, 150` for `8a`..`8c`; `426` for `9a`. -/
theorem picard_numbers (H : PicardHypotheses) :
    List.ofFn (fun i => H.rho (sevenSquareRep i)) = [60, 57, 61, 56, 56, 58, 54, 54] ∧
      List.ofFn (fun i => H.rho (eightSquareRep i)) = [164, 157, 150] ∧
      H.rho (nineSquareRep 0) = 426 := by
  obtain ⟨h7, h8, h9⟩ := card_reps
  obtain ⟨v7, v8, v9⟩ := picardFormula_values
  have e7 : (fun i => H.rho (sevenSquareRep i)) = fun i => picardFormula (sevenSquareRep i) :=
    funext fun i => H.rho_eq (h7 i)
  have e8 : (fun i => H.rho (eightSquareRep i)) = fun i => picardFormula (eightSquareRep i) :=
    funext fun i => H.rho_eq (h8 i)
  rw [e7, e8, H.rho_eq h9]
  exact ⟨v7, v8, v9⟩

/-- **The nine-square defect.** `766 - 426 = 340 = 256 + 84`: the six-line pieces contribute
`Σ (22 - ρ(K3_T)) = 256` and the eight-line pieces `4 · 9 + 4 · 10 + 8 = 84`. -/
theorem nine_defect :
    (∑ T ∈ (nineSquareRep 0).powersetCard 6, (22 - k3Rho (sixType T))) = 256 ∧
      (∑ T ∈ (nineSquareRep 0).powersetCard 8, octTrans (eightType T)) = 4 * 9 + 4 * 10 + 8 := by
  constructor <;> decide +kernel

end MagicSquareCurves
