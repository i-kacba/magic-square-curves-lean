import MagicSquareCurves.Layout

/-!
# The arrangement of the nine cell lines

In the projective plane of magic squares, with coordinates `(m : S : D)`, cell `c` gives the
line `m + i S + j D = 0`, where `(i, j) = coeff c`. Its coefficient vector is `(1, i, j)`, so
three cell lines are concurrent exactly when the three grid points `(i, j)` are collinear.

Over a field in which `2 ≠ 0` and `3 ≠ 0`:
* three cell lines are concurrent exactly for the 8 triples in `concurrentTriples`, the
  collinear triples of the grid `{-1, 0, 1}²` (`concurrent_iff_mem_concurrentTriples`);
* two distinct cell lines meet in exactly one point, the cross product of their coefficient
  vectors (`pair_lines_meet`), which lies on a third cell line exactly when the three cells
  form one of those 8 triples (`cross_on_line_iff`);
* two of the 8 triples share at most one cell, so each triple point lies on exactly three
  lines, and the 12 pairs of cells in `doublePairs` lie in no triple: their lines meet in
  12 double points (`card_doublePairs`).
-/

namespace MagicSquareCurves

open Matrix

/-- The coefficient vector `(1, i, j)` of the cell form `m + i S + j D`. -/
def cellVec (K : Type*) [Ring K] (c : Cell) : Fin 3 → K :=
  ![1, ((coeff c).1 : K), ((coeff c).2 : K)]

/-- The cell form evaluated at `(m, S, D)` is the entry of `square m S D` in that cell. -/
theorem cellVec_dotProduct {K : Type*} [CommRing K] (c : Cell) (m S D : K) :
    cellVec K c ⬝ᵥ ![m, S, D] = square m S D c := by
  simp [cellVec, square]
  ring

/-- Twice the signed area of the grid triangle with vertices `coeff a`, `coeff b`, `coeff c`. -/
def cellDet (a b c : Cell) : ℤ :=
  ((coeff b).1 - (coeff a).1) * ((coeff c).2 - (coeff a).2)
    - ((coeff b).2 - (coeff a).2) * ((coeff c).1 - (coeff a).1)

theorem det_cellVec {K : Type*} [CommRing K] (a b c : Cell) :
    Matrix.det (Matrix.of ![cellVec K a, cellVec K b, cellVec K c]) = (cellDet a b c : K) := by
  rw [Matrix.det_fin_three]
  simp [cellVec, cellDet]
  ring

/-- The 8 triples of cells whose lines are concurrent: the collinear triples of the grid of
coefficients `(i, j)`, namely (in order) `j = 0`, `i = 1`, `i = -1`, `i = j`, `j = -1`, `j = 1`,
`i = 0` and `i = -j`. -/
def concurrentTriples : Finset (Finset Cell) :=
  {{(0, 0), (1, 1), (2, 2)},
   {(0, 0), (1, 2), (2, 1)},
   {(0, 1), (1, 0), (2, 2)},
   {(0, 1), (1, 1), (2, 1)},
   {(0, 1), (1, 2), (2, 0)},
   {(0, 2), (1, 0), (2, 1)},
   {(0, 2), (1, 1), (2, 0)},
   {(1, 0), (1, 1), (1, 2)}}

theorem card_concurrentTriples : concurrentTriples.card = 8 := by decide +kernel

/-- Two different concurrent triples share at most one cell. -/
theorem concurrentTriples_inter :
    ∀ s ∈ concurrentTriples, ∀ t ∈ concurrentTriples, s ≠ t → (s ∩ t).card ≤ 1 := by
  decide +kernel

/-- The pairs of cells contained in no concurrent triple. -/
def doublePairs : Finset (Finset Cell) :=
  ((Finset.univ : Finset Cell).powersetCard 2).filter fun p => ∀ t ∈ concurrentTriples, ¬ p ⊆ t

/-- **12 double points.** Of the 36 pairs of cells, 12 lie in no concurrent triple. -/
theorem card_doublePairs : doublePairs.card = 12 := by decide +kernel

private theorem cellDet_eq_zero_iff : ∀ a b c : Cell, a ≠ b → a ≠ c → b ≠ c →
    (cellDet a b c = 0 ↔ ({a, b, c} : Finset Cell) ∈ concurrentTriples) := by
  decide +kernel

private theorem cellDet_mem : ∀ a b c : Cell,
    cellDet a b c ∈ ({-4, -3, -2, -1, 0, 1, 2, 3, 4} : Finset ℤ) := by
  decide +kernel

private theorem cellDet_cast_eq_zero_iff {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (h3 : (3 : K) ≠ 0) (a b c : Cell) : (cellDet a b c : K) = 0 ↔ cellDet a b c = 0 := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 * 2 := by norm_num
    rw [this]; exact mul_ne_zero h2 h2
  have := cellDet_mem a b c
  simp only [Finset.mem_insert, Finset.mem_singleton] at this
  rcases this with h | h | h | h | h | h | h | h | h <;> rw [h] <;> norm_num [h2, h3, h4]

private theorem exists_eq_smul_of_cross_eq_zero {K : Type*} [Field K] {w p : Fin 3 → K}
    (hw : w ≠ 0) (h : w ⨯₃ p = 0) : ∃ t : K, p = t • w := by
  obtain ⟨k, hk⟩ := Function.ne_iff.mp hw
  have e0 := congrFun h 0
  have e1 := congrFun h 1
  have e2 := congrFun h 2
  simp [cross_apply] at e0 e1 e2
  refine ⟨p k / w k, funext fun i => ?_⟩
  simp only [Pi.smul_apply, smul_eq_mul]
  rw [div_mul_eq_mul_div, eq_div_iff hk]
  fin_cases k <;> fin_cases i <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Fin.isValue] at hk ⊢ <;>
    first
      | ring1
      | linear_combination e0 | linear_combination -e0
      | linear_combination e1 | linear_combination -e1
      | linear_combination e2 | linear_combination -e2

private theorem exists_cellDet_ne_zero : ∀ a b : Cell, a ≠ b → ∃ c, cellDet c a b ≠ 0 := by
  decide +kernel

private theorem dot_cross_cellVec {K : Type*} [CommRing K] (a b c : Cell) :
    cellVec K c ⬝ᵥ (cellVec K a ⨯₃ cellVec K b) = (cellDet c a b : K) := by
  rw [triple_product_eq_det]
  exact det_cellVec c a b

/-- The lines of the cells in `s` pass through a common point of the plane. -/
def Concurrent (K : Type*) [Field K] (s : Finset Cell) : Prop :=
  ∃ p : Fin 3 → K, p ≠ 0 ∧ ∀ c ∈ s, cellVec K c ⬝ᵥ p = 0

/-- **Concurrent cell lines.** Over a field with `2 ≠ 0` and `3 ≠ 0`, the lines of three distinct
cells pass through a common point of the plane exactly when the cells form one of the 8
`concurrentTriples`. -/
theorem concurrent_iff_mem_concurrentTriples {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (h3 : (3 : K) ≠ 0) {s : Finset Cell} (hs : s.card = 3) :
    Concurrent K s ↔ s ∈ concurrentTriples := by
  obtain ⟨a, b, c, hab, hac, hbc, rfl⟩ := Finset.card_eq_three.mp hs
  rw [← cellDet_eq_zero_iff a b c hab hac hbc, ← cellDet_cast_eq_zero_iff h2 h3, ← det_cellVec,
    ← Matrix.exists_mulVec_eq_zero_iff]
  simp only [Concurrent, Finset.mem_insert, Finset.mem_singleton, forall_eq_or_imp, forall_eq]
  refine exists_congr fun p => and_congr_right fun _ => ?_
  constructor
  · rintro ⟨h0, h1, h2⟩
    funext i
    fin_cases i
    exacts [h0, h1, h2]
  · intro h
    exact ⟨congrFun h 0, congrFun h 1, congrFun h 2⟩

/-- **Pairs of cell lines.** Over a field with `2 ≠ 0` and `3 ≠ 0`, the lines of two distinct
cells meet in exactly one point of the plane: the common zeros of the two cell forms are the
multiples of the (nonzero) cross product of their coefficient vectors. -/
theorem pair_lines_meet {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    {a b : Cell} (hab : a ≠ b) :
    cellVec K a ⨯₃ cellVec K b ≠ 0 ∧
      ∀ p : Fin 3 → K, (cellVec K a ⬝ᵥ p = 0 ∧ cellVec K b ⬝ᵥ p = 0) ↔
        ∃ t : K, p = t • (cellVec K a ⨯₃ cellVec K b) := by
  have hw : cellVec K a ⨯₃ cellVec K b ≠ 0 := by
    intro h
    obtain ⟨c, hc⟩ := exists_cellDet_ne_zero a b hab
    apply hc
    rw [← cellDet_cast_eq_zero_iff h2 h3, ← dot_cross_cellVec, h, dotProduct_zero]
  refine ⟨hw, fun p => ⟨fun ⟨ha, hb⟩ => exists_eq_smul_of_cross_eq_zero hw ?_, ?_⟩⟩
  · rw [cross_cross_eq_smul_sub_smul, ha, hb]
    simp
  · rintro ⟨t, rfl⟩
    simp [dotProduct_smul, dot_self_cross, dot_cross_self]

/-- **Double and triple points.** Over a field with `2 ≠ 0` and `3 ≠ 0`, the meeting point of the
lines of two distinct cells `a`, `b` lies on the line of a third cell `c` exactly when
`{a, b, c}` is one of the 8 `concurrentTriples`. -/
theorem cross_on_line_iff {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    {a b c : Cell} (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c) :
    cellVec K c ⬝ᵥ (cellVec K a ⨯₃ cellVec K b) = 0 ↔
      ({a, b, c} : Finset Cell) ∈ concurrentTriples := by
  have hs : ({c, a, b} : Finset Cell) = {a, b, c} := by
    ext x
    simp only [Finset.mem_insert, Finset.mem_singleton]
    tauto
  rw [dot_cross_cellVec, cellDet_cast_eq_zero_iff h2 h3,
    cellDet_eq_zero_iff c a b (Ne.symm hac) (Ne.symm hbc) hab, hs]

end MagicSquareCurves
