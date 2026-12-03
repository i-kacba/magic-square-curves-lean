import MagicSquareCurves.Symmetry
import MagicSquareCurves.Arrangement

/-!
# Triple points of the named configurations

For a set `s` of cells, the triple points of its sub-arrangement are the concurrent triples of
cell lines contained in `s`. Their number is invariant under the board symmetries, so it is an
invariant of the named configurations `6a`, ..., `9a` (`sixSquareRep` etc., see `Symmetry`).

The geometry report (`surfaces/invariants/REPORT.md`, section 4) shows that the surface of a
`k`-cell configuration has exactly `2^(k-4)` nodes over each triple point; that geometric input is
not formalised here, only the resulting arithmetic.
-/

open Pointwise

namespace MagicSquareCurves

/-- The number of concurrent triples of cell lines contained in `s`. -/
def tripleCount (s : Finset Cell) : ℕ := (concurrentTriples.filter (· ⊆ s)).card

private theorem smul_mem_concurrentTriples :
    ∀ (g : Sym), ∀ t ∈ concurrentTriples, g • t ∈ concurrentTriples := by
  decide +kernel

/-- The number of triple points is invariant under the board symmetries. -/
theorem tripleCount_smul (g : Sym) (s : Finset Cell) : tripleCount (g • s) = tripleCount s := by
  unfold tripleCount
  have : concurrentTriples.filter (· ⊆ g • s) =
      (concurrentTriples.filter (· ⊆ s)).image (g • ·) := by
    ext t
    simp only [Finset.mem_filter, Finset.mem_image]
    constructor
    · rintro ⟨ht, hts⟩
      refine ⟨g⁻¹ • t, ⟨by simpa using smul_mem_concurrentTriples g⁻¹ t ht, ?_⟩, by simp⟩
      rwa [← Finset.smul_finset_subset_smul_finset_iff (a := g), smul_inv_smul]
    · rintro ⟨u, ⟨hu, hus⟩, rfl⟩
      exact ⟨smul_mem_concurrentTriples g u hu, Finset.smul_finset_subset_smul_finset hus⟩
  rw [this, Finset.card_image_of_injective _ (MulAction.injective g)]

/-- Triple points of `6a`, ..., `6p`. -/
theorem tripleCount_six :
    List.ofFn (fun i => tripleCount (sixSquareRep i)) =
      [3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 0] := by
  decide +kernel

/-- Triple points of `7a`, ..., `7h`. -/
theorem tripleCount_seven :
    List.ofFn (fun i => tripleCount (sevenSquareRep i)) = [5, 4, 4, 3, 3, 3, 3, 2] := by
  decide +kernel

/-- Triple points of `8a`, `8b`, `8c` and `9a`. -/
theorem tripleCount_eight_nine :
    List.ofFn (fun i => tripleCount (eightSquareRep i)) = [6, 5, 4] ∧
      tripleCount (nineSquareRep 0) = 8 := by
  constructor <;> decide +kernel

/-- `2^(k-4)` nodes over each triple point (geometric input, see the module docstring) give these
node counts for `6a`..`6p`, `7a`..`7h`, `8a`..`8c` and `9a`. -/
theorem nodeCounts :
    List.ofFn (fun i => 2 ^ (6 - 4) * tripleCount (sixSquareRep i)) =
        [12, 12, 12, 8, 8, 8, 8, 8, 8, 8, 8, 4, 4, 4, 4, 0] ∧
      List.ofFn (fun i => 2 ^ (7 - 4) * tripleCount (sevenSquareRep i)) =
        [40, 32, 32, 24, 24, 24, 24, 16] ∧
      List.ofFn (fun i => 2 ^ (8 - 4) * tripleCount (eightSquareRep i)) = [96, 80, 64] ∧
      2 ^ (9 - 4) * tripleCount (nineSquareRep 0) = 256 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> decide +kernel

end MagicSquareCurves
