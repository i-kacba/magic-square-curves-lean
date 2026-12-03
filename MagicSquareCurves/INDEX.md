# Formal results

Run `lake exe cache get` to fetch the pinned Mathlib cache, then run `scripts/check.sh`.
Run `scripts/check.sh --update` after changing the list or its axiom dependencies.

Cells are `(row, column)` in `Fin 3 × Fin 3` from the top left; `square m S D` is the board
`m + i S + j D` in the layout of the README, with `(i, j) = coeff c`. Deep inputs enter future
results as explicit hypotheses (a `Prop` argument or a structure), never as axioms; the last
column names them.

| Lean declaration | Statement | Level | Named hypotheses |
| --- | --- | --- | --- |
| `MagicSquareCurves.square_isMagic` | Over any commutative ring all eight lines of `square m S D` sum to `3m`. | Lean-verified | — |
| `MagicSquareCurves.eq_square_of_isMagic` | Over any commutative ring a board whose eight line sums equal `s` is `square m S D` for a unique `(m, S, D)`, and `s = 3m`. | Lean-verified | — |
| `MagicSquareCurves.square_injective` | `square m S D` determines `m`, `S`, `D`. | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_eq_square` | The Bremner–Sallows square is `square 180625 (-41496) 138600`. | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_isMagic` | It is magic with line sum `541875`. | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_isSquare_iff` | Its entry in cell `c` is a perfect square iff `c ∉ {(1,0), (2,2)}` (entries `360721`, `222121`). | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_card_squares` | Exactly seven entries are perfect squares. | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_injective` | The nine entries are distinct. | Lean-verified | — |
| `MagicSquareCurves.bremnerSallows_configuration` | Its square cells are a symmetric image of `sevenSquareRep 3`. | Lean-verified | — |
| `MagicSquareCurves.card_sym` | The symmetry group `Sym = DihedralGroup 4` has order 8. | Lean-verified | — |
| `MagicSquareCurves.sym_faithful` | `Sym` acts faithfully on the cells. | Lean-verified | — |
| `MagicSquareCurves.sym_maps_lines` | Every symmetry maps each of the eight lines of the board onto a line. | Lean-verified | — |
| `MagicSquareCurves.transform_square` | A symmetry maps `square m S D` to `square m S' D'`, `(S', D') = stepAct g S D` linear in `(S, D)`. | Lean-verified | — |
| `MagicSquareCurves.stepAct_rot` | The quarter turn acts by `(S, D) ↦ (-D, S)`. | Lean-verified | — |
| `MagicSquareCurves.stepAct_flip` | The reflection in the middle column acts by `(S, D) ↦ (D, S)`. | Lean-verified | — |
| `MagicSquareCurves.IsOrbitTransversal.existsUnique` | For a transversal, every `k`-set of cells is a symmetric image of exactly one representative. | Lean-verified | — |
| `MagicSquareCurves.IsOrbitTransversal.card_orbits` | For a transversal of length `n`, the symmetry group has `n` orbits on `k`-sets of cells. | Lean-verified | — |
| `MagicSquareCurves.sixSquareRep_transversal` | `sixSquareRep` (16 sets) is an orbit transversal for 6-sets. | Lean-verified | — |
| `MagicSquareCurves.sevenSquareRep_transversal` | `sevenSquareRep` (8 sets) is an orbit transversal for 7-sets. | Lean-verified | — |
| `MagicSquareCurves.eightSquareRep_transversal` | `eightSquareRep` (3 sets) is an orbit transversal for 8-sets. | Lean-verified | — |
| `MagicSquareCurves.card_orbits_cellSets` | The symmetry group has 16, 8, 3, 1 orbits on sets of 6, 7, 8, 9 cells. | Lean-verified | — |
| `MagicSquareCurves.cellVec_dotProduct` | The cell form `(1, i, j) · (m, S, D)` is the entry of `square m S D`. | Lean-verified | — |
| `MagicSquareCurves.concurrent_iff_mem_concurrentTriples` | Over a field with `2 ≠ 0`, `3 ≠ 0`, three distinct cell lines are concurrent iff the cells form one of the 8 `concurrentTriples` (collinear in the `(i, j)` grid). | Lean-verified | — |
| `MagicSquareCurves.card_concurrentTriples` | There are 8 concurrent triples. | Lean-verified | — |
| `MagicSquareCurves.concurrentTriples_inter` | Two different concurrent triples share at most one cell. | Lean-verified | — |
| `MagicSquareCurves.card_doublePairs` | Exactly 12 pairs of cells lie in no concurrent triple. | Lean-verified | — |
| `MagicSquareCurves.pair_lines_meet` | Over a field with `2 ≠ 0`, `3 ≠ 0`, two distinct cell lines meet exactly in the multiples of the nonzero cross product of their coefficient vectors. | Lean-verified | — |
| `MagicSquareCurves.cross_on_line_iff` | That meeting point lies on a third cell line iff the three cells form a concurrent triple. | Lean-verified | — |
| `MagicSquareCurves.minusConic_identities` | On `4(a² - ab + b²) = 3m²`: `3(m² - a²) = (a - 2b)²`, `3(m² - b²) = (2a - b)²`, `3(m² - (a - b)²) = (a + b)²`. | Lean-verified | — |
| `MagicSquareCurves.plusConic_identities` | On `4(a² + ab + b²) = 3m²`: `3(m² - a²) = (a + 2b)²`, `3(m² - b²) = (2a + b)²`, `3(m² - (a + b)²) = (a - b)²`. | Lean-verified | — |
| `MagicSquareCurves.eq_zero_of_three_mul_sq_eq_sq` | Over `ℚ`, `3u² = v²` forces `u = 0`. | Lean-verified | — |
| `MagicSquareCurves.minusConic_isSquare` | On the rational conic with the minus sign, if `m² - x²` is a square for `x ∈ {a, b, a - b}` then `m² = x²`. | Lean-verified | — |
| `MagicSquareCurves.plusConic_isSquare` | On the rational conic with the plus sign, if `m² - x²` is a square for `x ∈ {a, b, a + b}` then `m² = x²`. | Lean-verified | — |
