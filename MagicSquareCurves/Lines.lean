import MagicSquareCurves.Arrangement
import MagicSquareCurves.SquareClass

/-!
# Lines: the finite part of the line theorem

Sources: `surfaces/invariants/REPORT.md` §7 (`lines.json`) and `search/low-degree/REPORT.md`,
Theorem L (`census_lines.json`).

A line `L` of the plane of magic squares is a nonzero vector `(p, q, r)`, up to scaling, standing
for `p m + q S + r D = 0`. For a set `A` of cells, `meetCount L A` is the number `n` of distinct
points in which `L` meets the lines of the cells of `A`, other than `L` itself. The geometry reports
show that a component of the preimage of `L` on the surface of `A` has genus `1 + 2^(n-3)(n-4)`, so
genus at most one exactly when `n ≤ 4`. **That geometric input is not formalised here.** What is
proved, over any field of characteristic zero (the rational statements over `ℚ`):

* `onTwoMultiplePoints_of_meetCount_le`: if `|A| ≥ 7` and `n ≤ 4`, then `L` passes through two
  distinct multiple points of the arrangement of the nine cell lines;
* `exists_specialLine`: such a line is (a multiple of) one of the 69 integer lines `specialLines`;
* `meetCount_smul_toVec`: on those lines `n` is computed by the integer function `meetCountZ`;
* `card_lowLines`: for `|A| = 7, 8, 9` exactly 41, 17, 3 of the 69 lines have `n ≤ 4` for some
  `A`, in 494, 55, 3 pairs `(L, A)`;
* `line_obstruction`: for every line `L` (not only the special ones) and every `A` with `|A| ≥ 7`
  and `n ≤ 4`, a rational board on `L` whose cells in `A` are rational squares is degenerate: an
  entry is zero or two entries coincide. Each pair `(L, A)` gets a certificate (`LineCert`): a cell
  line, an equal-entries line, or two cells of `A` whose entries have a constant non-square ratio
  along `L` (`-1`, `±2`, `±3` or `6` up to squares); `exists_lineCert` checks that every one of the
  552 pairs has one.
-/

open Matrix

namespace MagicSquareCurves

/-! ## Integer vectors -/

/-- An integer vector `(x, y, z)`. -/
abbrev Vec3 := ℤ × ℤ × ℤ

/-- An integer vector as a vector over `K`. -/
def Vec3.toVec (K : Type*) [Ring K] (x : Vec3) : Fin 3 → K :=
  ![(x.1 : K), (x.2.1 : K), (x.2.2 : K)]

/-- Cross product of integer vectors. -/
def crossZ (a b : Vec3) : Vec3 :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1, a.2.2 * b.1 - a.1 * b.2.2, a.1 * b.2.1 - a.2.1 * b.1)

/-- Dot product of integer vectors. -/
def dotZ (a b : Vec3) : ℤ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2

/-- The coefficient vector `(1, i, j)` of a cell, over `ℤ`. -/
def cellVecZ (c : Cell) : Vec3 := (1, (coeff c).1, (coeff c).2)

/-- A numbering of the cells, used to pick one cell per meeting point. -/
def cellIdx (c : Cell) : ℕ := 3 * c.1.val + c.2.val

theorem cellIdx_injective : Function.Injective cellIdx := by
  intro a b h
  revert a b
  decide

section Cast

variable {K : Type*} [CommRing K]

theorem toVec_crossZ (a b : Vec3) : (crossZ a b).toVec K = a.toVec K ⨯₃ b.toVec K := by
  ext i; fin_cases i <;> simp [Vec3.toVec, crossZ, cross_apply]

theorem toVec_dotZ (a b : Vec3) : a.toVec K ⬝ᵥ b.toVec K = (dotZ a b : K) := by
  simp [Vec3.toVec, dotZ]; ring

theorem toVec_cellVecZ (c : Cell) : (cellVecZ c).toVec K = cellVec K c := by
  ext i; fin_cases i <;> simp [Vec3.toVec, cellVecZ, cellVec]

theorem toVec_sub (a b : Vec3) : (a - b).toVec K = a.toVec K - b.toVec K := by
  ext i; fin_cases i <;> simp [Vec3.toVec]

theorem toVec_zsmul (t : ℤ) (a : Vec3) : (t • a).toVec K = (t : K) • a.toVec K := by
  ext i; fin_cases i <;> simp [Vec3.toVec]

end Cast

theorem toVec_eq_zero_iff {K : Type*} [Field K] [CharZero K] {a : Vec3} :
    a.toVec K = 0 ↔ a = 0 := by
  constructor
  · intro h
    have h0 := congrFun h 0
    have h1 := congrFun h 1
    have h2 := congrFun h 2
    simp [Vec3.toVec] at h0 h1 h2
    exact Prod.ext h0 (Prod.ext h1 h2)
  · rintro rfl
    ext i; fin_cases i <;> simp [Vec3.toVec]

theorem cellVec_ne_zero {K : Type*} [Field K] (c : Cell) : cellVec K c ≠ 0 := fun h => by
  simpa [cellVec] using congrFun h 0

/-! ## Counting meeting points -/

/-- `(L × u) × (L × w) = (L · (u × w)) L`. -/
theorem cross_cross_cross {K : Type*} [CommRing K] (L u w : Fin 3 → K) :
    (L ⨯₃ u) ⨯₃ (L ⨯₃ w) = (L ⬝ᵥ (u ⨯₃ w)) • L := by
  ext i; fin_cases i <;> simp [cross_apply, Matrix.vecHead, Matrix.vecTail] <;> ring

section Field

variable {K : Type*} [Field K]

open Classical in
/-- The point where `L` meets the line of cell `c` (a junk value if `L` is that line). -/
noncomputable def meetPoint (L : Fin 3 → K) (c : Cell) : Projectivization K (Fin 3 → K) :=
  if h : L ⨯₃ cellVec K c = 0 then Projectivization.mk K (cellVec K c) (cellVec_ne_zero c)
  else Projectivization.mk K _ h

/-- **The number `n`**: the number of distinct points in which `L` meets the lines of the cells of
`A`, other than `L` itself. -/
noncomputable def meetCount (L : Fin 3 → K) (A : Finset Cell) : ℕ := by
  classical
  exact ((A.filter fun c => L ⨯₃ cellVec K c ≠ 0).image (meetPoint L)).card

theorem meetPoint_eq_iff {L : Fin 3 → K} {c d : Cell} (hc : L ⨯₃ cellVec K c ≠ 0)
    (hd : L ⨯₃ cellVec K d ≠ 0) :
    meetPoint L c = meetPoint L d ↔ L ⬝ᵥ (cellVec K c ⨯₃ cellVec K d) = 0 := by
  have hL : L ≠ 0 := by rintro rfl; simp at hc
  rw [meetPoint, meetPoint, dif_neg hc, dif_neg hd, Projectivization.mk_eq_mk_iff']
  constructor
  · rintro ⟨a, ha⟩
    have := cross_cross_cross L (cellVec K c) (cellVec K d)
    rw [← ha, map_smul, LinearMap.smul_apply, cross_self, smul_zero] at this
    exact (smul_eq_zero.mp this.symm).resolve_right hL
  · intro h
    have h0 : (L ⨯₃ cellVec K d) ⨯₃ (L ⨯₃ cellVec K c) = 0 := by
      rw [cross_cross_cross, ← neg_neg (cellVec K d ⨯₃ cellVec K c), cross_anticomm, dotProduct_neg,
        h, neg_zero, zero_smul]
    obtain ⟨t, ht⟩ := exists_eq_smul_of_cross_eq_zero hd h0
    exact ⟨t, ht.symm⟩

/-- The number of elements of an image is the number of elements that are first in their fibre. -/
theorem card_image_eq_card_filter_min {α β : Type*} [DecidableEq β] (s : Finset α) (f : α → β)
    (r : α → ℕ) (hr : Function.Injective r) [DecidablePred fun c => ∀ d ∈ s, f d = f c → r c ≤ r d] :
    (s.image f).card = (s.filter fun c => ∀ d ∈ s, f d = f c → r c ≤ r d).card := by
  classical
  set t := s.filter fun c => ∀ d ∈ s, f d = f c → r c ≤ r d
  have himg : s.image f = t.image f := by
    apply Finset.Subset.antisymm
    · intro y hy
      obtain ⟨c, hc, rfl⟩ := Finset.mem_image.mp hy
      obtain ⟨d, hd, hmin⟩ :=
        Finset.exists_min_image (s.filter fun d => f d = f c) r ⟨c, by simp [hc]⟩
      simp only [Finset.mem_filter] at hd
      refine Finset.mem_image.mpr ⟨d, Finset.mem_filter.mpr ⟨hd.1, fun e he hfe => ?_⟩, hd.2⟩
      exact hmin e (Finset.mem_filter.mpr ⟨he, hfe.trans hd.2⟩)
    · exact Finset.image_subset_image (Finset.filter_subset _ _)
  rw [himg, Finset.card_image_of_injOn]
  intro c hc c' hc' hcc
  simp only [t, Finset.mem_coe, Finset.mem_filter] at hc hc'
  exact hr (le_antisymm (hc.2 c' hc'.1 hcc.symm) (hc'.2 c hc.1 hcc))

end Field

/-- The integer version of `meetCount`: the cells of `A` whose line is not `ℓ` and that come first
among the cells of `A` meeting `ℓ` in the same point. -/
def meetCountZ (ℓ : Vec3) (A : Finset Cell) : ℕ :=
  ((A.filter fun c => crossZ ℓ (cellVecZ c) ≠ 0).filter fun c =>
    ∀ d ∈ A.filter (fun c => crossZ ℓ (cellVecZ c) ≠ 0),
      dotZ ℓ (crossZ (cellVecZ d) (cellVecZ c)) = 0 → cellIdx c ≤ cellIdx d).card

section CharZero

variable {K : Type*} [Field K] [CharZero K]

private theorem smul_cross_ne_zero_iff {t : K} (ht : t ≠ 0) (ℓ : Vec3) (c : Cell) :
    (t • ℓ.toVec K) ⨯₃ cellVec K c ≠ 0 ↔ crossZ ℓ (cellVecZ c) ≠ 0 := by
  rw [map_smul, LinearMap.smul_apply, ← toVec_cellVecZ, ← toVec_crossZ, Ne, smul_eq_zero,
    toVec_eq_zero_iff]
  simp [ht]

private theorem smul_dot_eq_zero_iff {t : K} (ht : t ≠ 0) (ℓ : Vec3) (c d : Cell) :
    (t • ℓ.toVec K) ⬝ᵥ (cellVec K c ⨯₃ cellVec K d) = 0 ↔
      dotZ ℓ (crossZ (cellVecZ c) (cellVecZ d)) = 0 := by
  rw [smul_dotProduct, ← toVec_cellVecZ, ← toVec_cellVecZ, ← toVec_crossZ, toVec_dotZ,
    smul_eq_mul, mul_eq_zero]
  simp [ht]

/-- On a nonzero multiple of an integer line, `meetCount` is the integer count `meetCountZ`. -/
theorem meetCount_smul_toVec {t : K} (ht : t ≠ 0) (ℓ : Vec3) (A : Finset Cell) :
    meetCount (t • ℓ.toVec K) A = meetCountZ ℓ A := by
  classical
  unfold meetCount meetCountZ
  rw [card_image_eq_card_filter_min _ _ cellIdx cellIdx_injective]
  have hA : (A.filter fun c => (t • ℓ.toVec K) ⨯₃ cellVec K c ≠ 0) =
      A.filter fun c => crossZ ℓ (cellVecZ c) ≠ 0 :=
    Finset.filter_congr fun c _ => smul_cross_ne_zero_iff ht ℓ c
  rw [hA]
  congr 1
  refine Finset.filter_congr fun c hc => forall₂_congr fun d hd => ?_
  have hc' := (Finset.mem_filter.mp hc).2
  have hd' := (Finset.mem_filter.mp hd).2
  rw [meetPoint_eq_iff ((smul_cross_ne_zero_iff ht ℓ d).mpr hd')
    ((smul_cross_ne_zero_iff ht ℓ c).mpr hc'), smul_dot_eq_zero_iff ht]

/-! ## Lines with `n ≤ 4` pass through two multiple points -/

/-- `L` passes through two distinct multiple points of the arrangement of the nine cell lines
(points where two cell lines meet). -/
def OnTwoMultiplePoints (L : Fin 3 → K) : Prop :=
  ∃ a b c d : Cell, a ≠ b ∧ c ≠ d ∧ L ⬝ᵥ (cellVec K a ⨯₃ cellVec K b) = 0 ∧
    L ⬝ᵥ (cellVec K c ⨯₃ cellVec K d) = 0 ∧
    (cellVec K a ⨯₃ cellVec K b) ⨯₃ (cellVec K c ⨯₃ cellVec K d) ≠ 0

private theorem cellLine_two_points : ∀ e : Cell, ∃ a b c d : Cell, a ≠ b ∧ c ≠ d ∧
    cellDet e a b = 0 ∧ cellDet e c d = 0 ∧
    crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d)) ≠ 0 := by
  decide +kernel

private theorem card_through_le : ∀ c d : Cell, c ≠ d →
    (Finset.univ.filter fun x => x ≠ c ∧ cellDet x c d = 0).card ≤ 2 := by
  decide +kernel

private theorem two_ne : (2 : K) ≠ 0 := two_ne_zero
private theorem three_ne : (3 : K) ≠ 0 := three_ne_zero

/-- A cell line passes through two distinct multiple points. -/
theorem onTwoMultiplePoints_of_cross_eq_zero {L : Fin 3 → K} (hL : L ≠ 0) {e : Cell}
    (he : L ⨯₃ cellVec K e = 0) : OnTwoMultiplePoints L := by
  have he' : cellVec K e ⨯₃ L = 0 := by
    have := cross_anticomm' L (cellVec K e)
    rwa [he, zero_add] at this
  obtain ⟨t, rfl⟩ := exists_eq_smul_of_cross_eq_zero (cellVec_ne_zero e) he'
  obtain ⟨a, b, c, d, hab, hcd, h1, h2, h3⟩ := cellLine_two_points e
  refine ⟨a, b, c, d, hab, hcd, ?_, ?_, ?_⟩
  · rw [smul_dotProduct, dot_cross_cellVec, h1, Int.cast_zero, smul_zero]
  · rw [smul_dotProduct, dot_cross_cellVec, h2, Int.cast_zero, smul_zero]
  · rw [← toVec_cellVecZ, ← toVec_cellVecZ, ← toVec_cellVecZ, ← toVec_cellVecZ, ← toVec_crossZ,
      ← toVec_crossZ, ← toVec_crossZ, Ne, toVec_eq_zero_iff]
    exact h3

/-- **Criterion.** Over a field of characteristic zero, if `|A| ≥ 7` and `L` meets the lines of `A`
in at most four points, then `L` passes through two distinct multiple points of the arrangement. -/
theorem onTwoMultiplePoints_of_meetCount_le {L : Fin 3 → K} (hL : L ≠ 0) {A : Finset Cell}
    (hA : 7 ≤ A.card) (hn : meetCount L A ≤ 4) : OnTwoMultiplePoints L := by
  classical
  by_contra hT
  -- `L` is not a cell line, so every cell of `A` counts.
  have hcell : ∀ c, L ⨯₃ cellVec K c ≠ 0 := fun c h =>
    hT (onTwoMultiplePoints_of_cross_eq_zero hL h)
  have hfilter : (A.filter fun c => L ⨯₃ cellVec K c ≠ 0) = A :=
    Finset.filter_true_of_mem fun c _ => hcell c
  have hcount : meetCount L A = (A.image (meetPoint L)).card := by
    unfold meetCount; rw [hfilter]
  -- Two cells meeting `L` in the same point.
  by_cases hinj : Set.InjOn (meetPoint L) A
  · rw [hcount, Finset.card_image_of_injOn hinj] at hn
    omega
  obtain ⟨c, hc, d, hd, hcd, hcd'⟩ : ∃ c ∈ A, ∃ d ∈ A, meetPoint L c = meetPoint L d ∧ c ≠ d := by
    simp only [Set.InjOn, not_forall, Finset.mem_coe] at hinj
    obtain ⟨c, hc, d, hd, h, hne⟩ := hinj
    exact ⟨c, hc, d, hd, h, hne⟩
  have hLcd := (meetPoint_eq_iff (hcell c) (hcell d)).mp hcd
  -- Away from the cells through that point, `meetPoint L` is injective.
  set A'' := A.filter fun x => x = c ∨ cellDet x c d ≠ 0
  have hthrough : ∀ x y, x ≠ y → L ⬝ᵥ (cellVec K x ⨯₃ cellVec K y) = 0 →
      cellDet x c d = 0 := by
    intro x y hxy hLxy
    have hpar : (cellVec K x ⨯₃ cellVec K y) ⨯₃ (cellVec K c ⨯₃ cellVec K d) = 0 := by
      by_contra h
      exact hT ⟨x, y, c, d, hxy, hcd', hLxy, hLcd, h⟩
    have hxy0 := (pair_lines_meet (K := K) two_ne three_ne hxy).1
    obtain ⟨s, hs⟩ := exists_eq_smul_of_cross_eq_zero hxy0 hpar
    have := dot_cross_cellVec (K := K) c d x
    rw [hs, dotProduct_smul, dot_self_cross, smul_zero] at this
    exact (cellDet_cast_eq_zero_iff two_ne three_ne x c d).mp this.symm
  have hinj'' : Set.InjOn (meetPoint L) A'' := by
    intro x hx y hy hxy
    by_contra hne
    simp only [A'', Finset.mem_coe, Finset.mem_filter] at hx hy
    have hLxy := (meetPoint_eq_iff (hcell x) (hcell y)).mp hxy
    have hx0 := hthrough x y hne hLxy
    have hLyx : L ⬝ᵥ (cellVec K y ⨯₃ cellVec K x) = 0 := by
      rw [← neg_neg (cellVec K y ⨯₃ cellVec K x), cross_anticomm, dotProduct_neg, hLxy, neg_zero]
    have hy0 := hthrough y x (Ne.symm hne) hLyx
    have hxc : x = c := hx.2.resolve_right (not_not.mpr hx0)
    have hyc : y = c := hy.2.resolve_right (not_not.mpr hy0)
    exact hne (hxc.trans hyc.symm)
  have hcard : A.card ≤ A''.card + 2 := by
    have hsplit := Finset.card_filter_add_card_filter_not
      (s := A) (fun x => x = c ∨ cellDet x c d ≠ 0)
    have hsub : (A.filter fun x => ¬ (x = c ∨ cellDet x c d ≠ 0)) ⊆
        Finset.univ.filter fun x => x ≠ c ∧ cellDet x c d = 0 := by
      intro x hx
      simp only [Finset.mem_filter, not_or, not_not] at hx
      simpa using hx.2
    have := (Finset.card_le_card hsub).trans (card_through_le c d hcd')
    show A.card ≤ (A.filter fun x => x = c ∨ cellDet x c d ≠ 0).card + 2
    omega
  have hle : A''.card ≤ meetCount L A := by
    rw [hcount, ← Finset.card_image_of_injOn hinj'']
    exact Finset.card_le_card (Finset.image_subset_image (Finset.filter_subset _ _))
  omega

end CharZero

/-! ## The 69 special lines -/

/-- The 69 lines through two distinct multiple points of the arrangement, normalised (coprime
entries, first nonzero entry positive); `(p, q, r)` stands for `p m + q S + r D = 0`. They agree
with `surfaces/invariants/lines.json`. -/
def specialLines : List Vec3 :=
  [(0, 0, 1), (0, 1, -2), (0, 1, -1), (0, 1, 0), (0, 1, 1), (0, 1, 2), (0, 2, -1), (0, 2, 1),
   (1, -3, -2), (1, -3, -1), (1, -3, 1), (1, -3, 2), (1, -2, -3), (1, -2, -1), (1, -2, 1),
   (1, -2, 3), (1, -1, -3), (1, -1, -2), (1, -1, -1), (1, -1, 0), (1, -1, 1), (1, -1, 2),
   (1, -1, 3), (1, 0, -1), (1, 0, 0), (1, 0, 1), (1, 1, -3), (1, 1, -2), (1, 1, -1), (1, 1, 0),
   (1, 1, 1), (1, 1, 2), (1, 1, 3), (1, 2, -3), (1, 2, -1), (1, 2, 1), (1, 2, 3), (1, 3, -2),
   (1, 3, -1), (1, 3, 1), (1, 3, 2), (2, -1, -1), (2, -1, 0), (2, -1, 1), (2, 0, -1), (2, 0, 1),
   (2, 1, -1), (2, 1, 0), (2, 1, 1), (3, -2, -1), (3, -2, 1), (3, -1, -2), (3, -1, -1),
   (3, -1, 1), (3, -1, 2), (3, 1, -2), (3, 1, -1), (3, 1, 1), (3, 1, 2), (3, 2, -1), (3, 2, 1),
   (5, -3, -1), (5, -3, 1), (5, -1, -3), (5, -1, 3), (5, 1, -3), (5, 1, 3), (5, 3, -1), (5, 3, 1)]

theorem specialLines_length : specialLines.length = 69 ∧ specialLines.Nodup := by
  decide +kernel

private theorem specialLines_ne_zero : ∀ ℓ ∈ specialLines, ℓ ≠ 0 := by decide +kernel

private theorem specialLines_complete_bool : ∀ a b c d : Cell,
    (crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d)) == 0 ||
      specialLines.any fun ℓ =>
        crossZ (crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d))) ℓ
          == 0) = true := by
  decide +kernel

private theorem specialLines_complete (a b c d : Cell)
    (h : crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d)) ≠ 0) :
    ∃ ℓ ∈ specialLines,
      crossZ (crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d))) ℓ = 0 := by
  have := specialLines_complete_bool a b c d
  simp only [Bool.or_eq_true, beq_iff_eq, List.any_eq_true] at this
  exact this.resolve_left h

/-- **Finite list.** Over a field of characteristic zero, a line through two distinct multiple
points of the arrangement is a nonzero multiple of one of the 69 `specialLines`. -/
theorem exists_specialLine {K : Type*} [Field K] [CharZero K] {L : Fin 3 → K} (hL : L ≠ 0)
    (h : OnTwoMultiplePoints L) :
    ∃ ℓ ∈ specialLines, ∃ t : K, t ≠ 0 ∧ L = t • ℓ.toVec K := by
  obtain ⟨a, b, c, d, hab, hcd, h1, h2, h3⟩ := h
  set P := cellVec K a ⨯₃ cellVec K b
  set Q := cellVec K c ⨯₃ cellVec K d
  have hPQ : P ⨯₃ Q = (crossZ (crossZ (cellVecZ a) (cellVecZ b))
      (crossZ (cellVecZ c) (cellVecZ d))).toVec K := by
    simp only [P, Q, toVec_crossZ, toVec_cellVecZ]
  have hint : crossZ (crossZ (cellVecZ a) (cellVecZ b)) (crossZ (cellVecZ c) (cellVecZ d)) ≠ 0 := by
    rw [Ne, ← toVec_eq_zero_iff (K := K), ← hPQ]; exact h3
  obtain ⟨ℓ, hℓ, hℓ0⟩ := specialLines_complete a b c d hint
  -- `L` is a multiple of `P × Q`, and `P × Q` of `ℓ`.
  have hL1 : (P ⨯₃ Q) ⨯₃ L = 0 := by
    rw [cross_cross_eq_smul_sub_smul, dotProduct_comm, h1, dotProduct_comm, h2]; simp
  obtain ⟨s, hs⟩ := exists_eq_smul_of_cross_eq_zero h3 hL1
  have hℓv : ℓ.toVec K ≠ 0 := by
    rw [Ne, toVec_eq_zero_iff]; exact specialLines_ne_zero ℓ hℓ
  have hℓ1 : ℓ.toVec K ⨯₃ (P ⨯₃ Q) = 0 := by
    have h0 : (P ⨯₃ Q) ⨯₃ ℓ.toVec K = 0 := by
      rw [hPQ, ← toVec_crossZ, hℓ0]; ext i; fin_cases i <;> simp [Vec3.toVec]
    have := cross_anticomm' (P ⨯₃ Q) (ℓ.toVec K)
    rwa [h0, zero_add] at this
  obtain ⟨u, hu⟩ := exists_eq_smul_of_cross_eq_zero hℓv hℓ1
  refine ⟨ℓ, hℓ, s * u, ?_, by rw [hs, hu, smul_smul]⟩
  rintro h0
  apply hL
  rw [hs, hu, smul_smul, h0, zero_smul]

/-! ## Which special lines have `n ≤ 4` -/

set_option maxHeartbeats 0 in
/-- **41, 17, 3.** Of the 69 special lines, 41, 17 and 3 have `n ≤ 4` for some set of 7, 8 and 9
cells respectively, in 494, 55 and 3 pairs (line, cell set). -/
theorem card_lowLines :
    (specialLines.filter fun ℓ =>
        decide (∃ A ∈ (Finset.univ : Finset Cell).powersetCard 7, meetCountZ ℓ A ≤ 4)).length = 41 ∧
      (specialLines.filter fun ℓ =>
        decide (∃ A ∈ (Finset.univ : Finset Cell).powersetCard 8, meetCountZ ℓ A ≤ 4)).length = 17 ∧
      (specialLines.filter fun ℓ =>
        decide (∃ A ∈ (Finset.univ : Finset Cell).powersetCard 9, meetCountZ ℓ A ≤ 4)).length = 3 ∧
      (specialLines.map fun ℓ =>
        (((Finset.univ : Finset Cell).powersetCard 7).filter fun A => meetCountZ ℓ A ≤ 4).card).sum
        = 494 ∧
      (specialLines.map fun ℓ =>
        (((Finset.univ : Finset Cell).powersetCard 8).filter fun A => meetCountZ ℓ A ≤ 4).card).sum
        = 55 ∧
      (specialLines.map fun ℓ =>
        (((Finset.univ : Finset Cell).powersetCard 9).filter fun A => meetCountZ ℓ A ≤ 4).card).sum
        = 3 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> decide +kernel

/-! ## Certificates and the rational obstruction -/

/-- A certificate that a rational board on a line `ℓ` with the cells of `A` square is degenerate. -/
inductive LineCert
  /-- `ℓ` is the line of cell `e`: that entry is zero. -/
  | zero (e : Cell)
  /-- On `ℓ` the entries of cells `c` and `d` are equal. -/
  | equal (c d : Cell)
  /-- On `ℓ`, `b x_c = a x_d` for two cells `c, d ∈ A`, and `a b` is not a rational square. -/
  | ratio (c d : Cell) (a b : ℤ)
  deriving DecidableEq

/-- Whether a certificate is valid for the line `ℓ` and the cell set `A` (an integer check). -/
def LineCert.valid (ℓ : Vec3) (A : Finset Cell) : LineCert → Bool
  | .zero e => crossZ (cellVecZ e) ℓ == 0
  | .equal c d => c != d && crossZ (cellVecZ c - cellVecZ d) ℓ == 0
  | .ratio c d a b => decide (c ∈ A) && decide (d ∈ A) &&
      crossZ (b • cellVecZ c - a • cellVecZ d) ℓ == 0 && decide (a * b ∈ nonSquares)

/-- The candidate ratio certificate for two cells meeting `ℓ` in one point. -/
def ratioCert (ℓ : Vec3) (c d : Cell) : LineCert :=
  let xc := crossZ (cellVecZ c) ℓ
  let xd := crossZ (cellVecZ d) ℓ
  let p := if xc.1 ≠ 0 then (xc.1, xd.1) else if xc.2.1 ≠ 0 then (xc.2.1, xd.2.1)
    else (xc.2.2, xd.2.2)
  let a := -p.1
  let b := -p.2
  let g : ℤ := Int.gcd a b
  let s : ℤ := if b < 0 then -1 else 1
  .ratio c d (s * a / g) (s * b / g)

/-- All cells, as a list. -/
def allCells : List Cell :=
  [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)]

/-- The certificates tried for a line. -/
def lineCandidates (ℓ : Vec3) : List LineCert :=
  allCells.map .zero ++ (allCells.flatMap fun c => allCells.map (.equal c)) ++
    (allCells.flatMap fun c => allCells.map (ratioCert ℓ c))

set_option maxHeartbeats 0 in
/-- **Every pair (special line, cell set) with `|A| ≥ 7` and `n ≤ 4` has a valid certificate.**
(494 + 55 + 3 = 552 pairs.) -/
theorem exists_lineCert : ∀ ℓ ∈ specialLines, ∀ k ∈ [7, 8, 9],
    ∀ A ∈ (Finset.univ : Finset Cell).powersetCard k, meetCountZ ℓ A ≤ 4 →
      ∃ cert ∈ lineCandidates ℓ, cert.valid ℓ A = true := by
  decide +kernel

private theorem dot_eq_zero_of_crossZ {ℓ w : Vec3} (hℓ : ℓ ≠ 0) (h : crossZ w ℓ = 0)
    {X : Fin 3 → ℚ} (hX : ℓ.toVec ℚ ⬝ᵥ X = 0) : w.toVec ℚ ⬝ᵥ X = 0 := by
  have h' : ℓ.toVec ℚ ⨯₃ w.toVec ℚ = 0 := by
    have h0 : w.toVec ℚ ⨯₃ ℓ.toVec ℚ = 0 := by
      rw [← toVec_crossZ, h]; ext i; fin_cases i <;> simp [Vec3.toVec]
    have := cross_anticomm' (w.toVec ℚ) (ℓ.toVec ℚ)
    rwa [h0, zero_add] at this
  obtain ⟨t, ht⟩ := exists_eq_smul_of_cross_eq_zero
    (by rw [Ne, toVec_eq_zero_iff]; exact hℓ) h'
  rw [ht, smul_dotProduct, hX, smul_zero]

private theorem cellVecZ_dot (c : Cell) (m S D : ℚ) :
    (cellVecZ c).toVec ℚ ⬝ᵥ ![m, S, D] = square m S D c := by
  rw [toVec_cellVecZ, cellVec_dotProduct]

/-- **Soundness of a certificate.** If `cert` is valid for `ℓ` and `A`, every rational board on
`ℓ` whose cells in `A` are rational squares is degenerate. -/
theorem LineCert.sound {ℓ : Vec3} (hℓ : ℓ ≠ 0) {A : Finset Cell} {cert : LineCert}
    (hv : cert.valid ℓ A = true) {m S D : ℚ} (hX : ℓ.toVec ℚ ⬝ᵥ ![m, S, D] = 0)
    (hsq : ∀ c ∈ A, IsSquare (square m S D c)) : IsDegenerate (square m S D) := by
  cases cert with
  | zero e =>
    simp only [LineCert.valid, beq_iff_eq] at hv
    left
    exact ⟨e, by rw [← cellVecZ_dot]; exact dot_eq_zero_of_crossZ hℓ hv hX⟩
  | equal c d =>
    simp only [LineCert.valid, Bool.and_eq_true, bne_iff_ne, ne_eq, beq_iff_eq] at hv
    right
    refine ⟨c, d, hv.1, ?_⟩
    have := dot_eq_zero_of_crossZ hℓ hv.2 hX
    rw [toVec_sub, sub_dotProduct, cellVecZ_dot, cellVecZ_dot] at this
    exact sub_eq_zero.mp this
  | ratio c d a b =>
    simp only [LineCert.valid, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hv
    obtain ⟨⟨⟨hc, hd⟩, hw⟩, hab⟩ := hv
    have := dot_eq_zero_of_crossZ hℓ hw hX
    rw [toVec_sub, toVec_zsmul, toVec_zsmul, sub_dotProduct, smul_dotProduct, smul_dotProduct,
      cellVecZ_dot, cellVecZ_dot, smul_eq_mul, smul_eq_mul, sub_eq_zero] at this
    left
    exact ⟨d, eq_zero_of_ratio (not_isSquare_of_mem_nonSquares hab) this (hsq c hc)
      (hsq d hd)⟩

/-- **The line theorem, finite part.** Let `L` be any rational line and `A` a set of at least seven
cells such that `L` meets the lines of `A` in at most four points (the condition for a lift of
genus at most one, which is not formalised). Then every rational board on `L` whose cells in `A`
are rational squares is degenerate: an entry is zero or two entries coincide. -/
theorem line_obstruction {L : Fin 3 → ℚ} (hL : L ≠ 0) {A : Finset Cell} (hA : 7 ≤ A.card)
    (hn : meetCount L A ≤ 4) {m S D : ℚ} (hX : L ⬝ᵥ ![m, S, D] = 0)
    (hsq : ∀ c ∈ A, IsSquare (square m S D c)) : IsDegenerate (square m S D) := by
  obtain ⟨ℓ, hℓ, t, ht, rfl⟩ := exists_specialLine hL (onTwoMultiplePoints_of_meetCount_le hL hA hn)
  rw [meetCount_smul_toVec ht] at hn
  have hk : A.card ∈ [7, 8, 9] := by
    have := A.card_le_univ; simp only [Fintype.card_prod, Fintype.card_fin] at this
    simp only [List.mem_cons, List.not_mem_nil, or_false]; omega
  obtain ⟨cert, -, hv⟩ := exists_lineCert ℓ hℓ A.card hk A
    (Finset.mem_powersetCard.mpr ⟨Finset.subset_univ _, rfl⟩) hn
  refine LineCert.sound (specialLines_ne_zero ℓ hℓ) hv ?_ hsq
  rw [smul_dotProduct, smul_eq_zero] at hX
  exact hX.resolve_left ht

end MagicSquareCurves
