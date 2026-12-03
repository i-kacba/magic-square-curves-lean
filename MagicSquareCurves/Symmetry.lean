import MagicSquareCurves.Layout

/-!
# Symmetries of the board

The dihedral group of order 8 acts on the cells by rotations and reflections of the board,
on boards by moving entries, and on magic squares by a linear action on the steps `(S, D)`
that fixes the centre `m`.

For `k = 6, 7, 8, 9` we give explicit representatives of the orbits of the group on the
`k`-element sets of cells (the sets of cells required to be squares), and prove that there are
16, 8, 3 and 1 orbits. The representatives are stated through their complements, the
`9 - k` released cells. They are the named configurations of
`surfaces/invariants/configurations.json`, in its order: index `i` of `sixSquareRep` is `6a`, `6b`,
..., `6p`; of `sevenSquareRep` `7a`, ..., `7h`; of `eightSquareRep` `8a`, `8b`, `8c`; and
`nineSquareRep 0` is `9a`. So the dictionary between the two namings is the identity.
-/

open Pointwise

namespace MagicSquareCurves

/-- The symmetry group of the board: the dihedral group of order 8. -/
abbrev Sym := DihedralGroup 4

/-- Quarter turn of the board, clockwise. -/
def rot (c : Cell) : Cell := (c.2, 2 - c.1)

/-- Reflection of the board in its middle column. -/
def flip (c : Cell) : Cell := (c.1, 2 - c.2)

/-- `r i` is the `i`-th power of the quarter turn, `sr i` is the reflection after it. -/
def symAct : Sym → Cell → Cell
  | .r i => rot^[i.val]
  | .sr i => flip ∘ rot^[i.val]

instance : MulAction Sym Cell where
  smul := symAct
  one_smul := by decide
  mul_smul := by decide

theorem card_sym : Fintype.card Sym = 8 := DihedralGroup.card

/-- The action on cells is faithful. -/
theorem sym_faithful : Function.Injective fun (g : Sym) (c : Cell) => g • c := by
  decide

/-- Every symmetry maps each of the eight lines of the board onto a line. -/
theorem sym_maps_lines (g : Sym) (l : Line) :
    ∃ l' : Line, Finset.univ.image (fun k => g • l.cells k) = Finset.univ.image l'.cells := by
  revert g l
  decide

/-! ## Action on boards and on `(m, S, D)` -/

/-- A symmetry moves the entry of cell `c` to cell `g • c`. -/
def transform {R : Type*} (g : Sym) (B : Board R) : Board R := fun c => B (g⁻¹ • c)

/-- The steps of the transformed square: `S'`, `D'` are the steps read off cells `(0,0)` and
`(0,2)` of the moved board. -/
def stepAct {R : Type*} [CommRing R] (g : Sym) (S D : R) : R × R :=
  ((coeff (g⁻¹ • ((0, 0) : Cell))).1 * S + (coeff (g⁻¹ • ((0, 0) : Cell))).2 * D,
   (coeff (g⁻¹ • ((0, 2) : Cell))).1 * S + (coeff (g⁻¹ • ((0, 2) : Cell))).2 * D)

private theorem coeff_inv_smul : ∀ (g : Sym) (c : Cell),
    coeff (g⁻¹ • c) =
      ((coeff c).1 * (coeff (g⁻¹ • ((0, 0) : Cell))).1
        + (coeff c).2 * (coeff (g⁻¹ • ((0, 2) : Cell))).1,
       (coeff c).1 * (coeff (g⁻¹ • ((0, 0) : Cell))).2
        + (coeff c).2 * (coeff (g⁻¹ • ((0, 2) : Cell))).2) := by
  decide

/-- **Action on `(m, S, D)`.** A symmetry maps the magic square `square m S D` to
`square m S' D'` with `(S', D') = stepAct g S D`, a linear function of `(S, D)`;
the centre `m` is fixed. -/
theorem transform_square {R : Type*} [CommRing R] (g : Sym) (m S D : R) :
    transform g (square m S D) = square m (stepAct g S D).1 (stepAct g S D).2 := by
  funext c
  simp only [transform, square, stepAct]
  rw [coeff_inv_smul g c]
  push_cast
  ring

/-- The quarter turn acts on the steps by `(S, D) ↦ (-D, S)`. -/
theorem stepAct_rot {R : Type*} [CommRing R] (S D : R) :
    stepAct (DihedralGroup.r 1) S D = (-D, S) := by
  simp [stepAct, coeff, HSMul.hSMul, SMul.smul, symAct, rot]

/-- The reflection in the middle column acts on the steps by `(S, D) ↦ (D, S)`. -/
theorem stepAct_flip {R : Type*} [CommRing R] (S D : R) :
    stepAct (DihedralGroup.sr 0) S D = (D, S) := by
  simp [stepAct, coeff, HSMul.hSMul, SMul.smul, symAct, flip]

/-! ## Orbits on sets of cells -/

/-- The `k`-element sets of cells. -/
abbrev CellSet (k : ℕ) := {s : Finset Cell // s.card = k}

instance (k : ℕ) : MulAction Sym (CellSet k) where
  smul g s := ⟨g • s.1, by rw [Finset.card_smul_finset]; exact s.2⟩
  one_smul s := Subtype.ext (one_smul Sym s.1)
  mul_smul g h s := Subtype.ext (mul_smul g h s.1)

/-- `rep` lists one `k`-element set of cells from each orbit, each orbit exactly once. -/
structure IsOrbitTransversal (k : ℕ) {n : ℕ} (rep : Fin n → Finset Cell) : Prop where
  card : ∀ i, (rep i).card = k
  complete : ∀ s ∈ (Finset.univ : Finset Cell).powersetCard k, ∃ i, ∃ g : Sym, g • rep i = s
  distinct : ∀ i j, ∀ g : Sym, g • rep i = rep j → i = j

namespace IsOrbitTransversal

variable {k n : ℕ} {rep : Fin n → Finset Cell}

/-- Every `k`-element set of cells is a symmetric image of exactly one representative. -/
theorem existsUnique (h : IsOrbitTransversal k rep) (s : Finset Cell) (hs : s.card = k) :
    ∃! i, ∃ g : Sym, g • rep i = s := by
  obtain ⟨i, g, hg⟩ := h.complete s (by simpa using hs)
  refine ⟨i, ⟨g, hg⟩, fun j ⟨g', hg'⟩ => h.distinct j i (g⁻¹ * g') ?_⟩
  rw [mul_smul, hg', ← hg, inv_smul_smul]

/-- The number of orbits of the symmetry group on `k`-element sets of cells is `n`. -/
theorem card_orbits (h : IsOrbitTransversal k rep) :
    Nat.card (MulAction.orbitRel.Quotient Sym (CellSet k)) = n := by
  let f : Fin n → MulAction.orbitRel.Quotient Sym (CellSet k) :=
    fun i => Quotient.mk'' ⟨rep i, h.card i⟩
  have hf : Function.Bijective f := by
    constructor
    · intro i j hij
      obtain ⟨g, hg⟩ := Quotient.exact' hij
      exact (h.distinct j i g (congrArg Subtype.val hg)).symm
    · intro q
      induction q using Quotient.inductionOn' with
      | h s =>
        obtain ⟨i, g, hg⟩ := h.complete s.1 (by simpa using s.2)
        exact ⟨i, Quotient.sound' ⟨g⁻¹, Subtype.ext (show g⁻¹ • s.1 = rep i by rw [← hg, inv_smul_smul])⟩⟩
  rw [← Nat.card_eq_of_bijective f hf, Nat.card_eq_fintype_card, Fintype.card_fin]

end IsOrbitTransversal

/-- Released cells of the 16 six-square configurations `6a`, ..., `6p`, in the order and with the
representatives of `surfaces/invariants/configurations.json`. -/
def releasedSix : Fin 16 → Finset Cell :=
  ![{(0, 1), (2, 0), (2, 2)},  -- 6a: released (i, j) = (-1,-1) (-1,0) (0,-1); board `S.S/SSS/.S.`
    {(0, 0), (0, 1), (2, 2)},  -- 6b: released (i, j) = (-1,-1) (-1,0) (1,0); board `..S/SSS/SS.`
    {(0, 2), (2, 0), (2, 2)},  -- 6c: released (i, j) = (-1,0) (0,-1) (0,1); board `SS./SSS/.S.`
    {(0, 1), (1, 0), (2, 2)},  -- 6d: released (i, j) = (-1,-1) (-1,0) (-1,1); board `S.S/.SS/SS.`
    {(0, 1), (1, 1), (2, 2)},  -- 6e: released (i, j) = (-1,-1) (-1,0) (0,0); board `S.S/S.S/SS.`
    {(0, 1), (0, 2), (2, 2)},  -- 6f: released (i, j) = (-1,-1) (-1,0) (0,1); board `S../SSS/SS.`
    {(0, 1), (1, 2), (2, 2)},  -- 6g: released (i, j) = (-1,-1) (-1,0) (1,-1); board `S.S/SS./SS.`
    {(0, 1), (2, 1), (2, 2)},  -- 6h: released (i, j) = (-1,-1) (-1,0) (1,1); board `S.S/SSS/S..`
    {(0, 1), (1, 0), (1, 2)},  -- 6i: released (i, j) = (-1,-1) (-1,1) (1,-1); board `S.S/.S./SSS`
    {(1, 1), (2, 0), (2, 2)},  -- 6j: released (i, j) = (-1,0) (0,-1) (0,0); board `SSS/S.S/.S.`
    {(0, 0), (1, 1), (2, 2)},  -- 6k: released (i, j) = (-1,0) (0,0) (1,0); board `.SS/S.S/SS.`
    {(0, 1), (1, 0), (1, 1)},  -- 6l: released (i, j) = (-1,-1) (-1,1) (0,0); board `S.S/..S/SSS`
    {(0, 0), (0, 1), (1, 0)},  -- 6m: released (i, j) = (-1,-1) (-1,1) (1,0); board `..S/.SS/SSS`
    {(0, 1), (0, 2), (1, 1)},  -- 6n: released (i, j) = (-1,-1) (0,0) (0,1); board `S../S.S/SSS`
    {(0, 0), (0, 1), (0, 2)},  -- 6o: released (i, j) = (-1,-1) (0,1) (1,0); board `.../SSS/SSS`
    {(0, 1), (1, 1), (2, 1)}]  -- 6p: released (i, j) = (-1,-1) (0,0) (1,1); board `S.S/S.S/S.S`

/-- Released cells of the 8 seven-square configurations `7a`, ..., `7h`. -/
def releasedSeven : Fin 8 → Finset Cell :=
  ![{(0, 0), (2, 2)},  -- 7a: released (i, j) = (-1,0) (1,0); board `.SS/SSS/SS.`
    {(0, 1), (2, 2)},  -- 7b: released (i, j) = (-1,-1) (-1,0); board `S.S/SSS/SS.`
    {(2, 0), (2, 2)},  -- 7c: released (i, j) = (-1,0) (0,-1); board `SSS/SSS/.S.`
    {(0, 1), (1, 0)},  -- 7d: released (i, j) = (-1,-1) (-1,1); board `S.S/.SS/SSS`
    {(0, 1), (0, 2)},  -- 7e: released (i, j) = (-1,-1) (0,1); board `S../SSS/SSS`
    {(0, 1), (2, 1)},  -- 7f: released (i, j) = (-1,-1) (1,1); board `S.S/SSS/S.S`
    {(1, 1), (2, 2)},  -- 7g: released (i, j) = (-1,0) (0,0); board `SSS/S.S/SS.`
    {(0, 1), (1, 1)}]  -- 7h: released (i, j) = (-1,-1) (0,0); board `S.S/S.S/SSS`

/-- Released cells of the 3 eight-square configurations `8a`, `8b`, `8c`. -/
def releasedEight : Fin 3 → Finset Cell :=
  ![{(2, 2)},  -- 8a: released (i, j) = (-1,0); board `SSS/SSS/SS.`
    {(0, 1)},  -- 8b: released (i, j) = (-1,-1); board `S.S/SSS/SSS`
    {(1, 1)}]  -- 8c: released (i, j) = (0,0); board `SSS/S.S/SSS`

/-- The six-square configuration `6(a + i)`: its square cells. -/
def sixSquareRep (i : Fin 16) : Finset Cell := Finset.univ \ releasedSix i

/-- The seven-square configuration `7(a + i)`: its square cells. -/
def sevenSquareRep (i : Fin 8) : Finset Cell := Finset.univ \ releasedSeven i

/-- The eight-square configuration `8(a + i)`: its square cells. -/
def eightSquareRep (i : Fin 3) : Finset Cell := Finset.univ \ releasedEight i

/-- The single nine-square configuration `9a`. -/
def nineSquareRep (_ : Fin 1) : Finset Cell := Finset.univ

theorem sixSquareRep_transversal : IsOrbitTransversal 6 sixSquareRep :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

theorem sevenSquareRep_transversal : IsOrbitTransversal 7 sevenSquareRep :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

theorem eightSquareRep_transversal : IsOrbitTransversal 8 eightSquareRep :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

theorem nineSquareRep_transversal : IsOrbitTransversal 9 nineSquareRep :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

/-- **Configuration counts.** The symmetry group has 16, 8, 3 and 1 orbits on the sets of
6, 7, 8 and 9 cells. -/
theorem card_orbits_cellSets :
    Nat.card (MulAction.orbitRel.Quotient Sym (CellSet 6)) = 16 ∧
    Nat.card (MulAction.orbitRel.Quotient Sym (CellSet 7)) = 8 ∧
    Nat.card (MulAction.orbitRel.Quotient Sym (CellSet 8)) = 3 ∧
    Nat.card (MulAction.orbitRel.Quotient Sym (CellSet 9)) = 1 :=
  ⟨sixSquareRep_transversal.card_orbits, sevenSquareRep_transversal.card_orbits,
    eightSquareRep_transversal.card_orbits, nineSquareRep_transversal.card_orbits⟩

end MagicSquareCurves
