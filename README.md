# magic-square-curves-lean

**Curves of genus 0 and 1 on the surfaces of 3×3 magic squares with seven, eight or nine square
entries: classification, search for new seven-square examples, conditional finiteness.** Developed with
Lean 4 verification from the first day.

Started 3 Dec 2026. This is a live attack log, not a finished paper: the status table below is the
authoritative summary and is updated as work lands.

Credit: [@i-kacba](https://github.com/i-kacba) (owner); work done by AI agents under his direction.
License: Apache-2.0.

## Goal

Earlier work on this problem proved how rare 3×3 magic squares of squares must be. This project changes
the stance: **look for algebraic constructions, and classify the curves on which constructions could
live.**

Setting. A 3×3 magic square is determined by its centre `m` and two steps `S`, `D`; its entries are the
values `m + iS + jD` with `i, j ∈ {−1, 0, 1}`, in the layout

```
m+S     m−S−D   m+D
m−S+D   m       m+S−D
m−D     m+S+D   m−S
```

so magic squares form a projective plane with nine *cell lines*. Requiring a chosen set of `k` cells to be
squares defines a `(Z/2)^(k−1)`-cover of that plane branched along `k` lines, an intersection of `k − 3`
quadrics in `P^(k−1)`.

- **Primary goal (constructive).** A new 3×3 magic square with at least seven distinct square entries,
  different from the one known example (Bremner; Sallows) and its symmetries and scalings. The realistic
  route is a curve of genus 0, or of genus 1 with positive rank, on one of the seven-square surfaces,
  carrying an admissible rational point.
- **Second goal (classification).** Determine all curves of geometric genus 0 and 1 on the seven-, eight-
  and nine-square surfaces, and state exactly the conditional finiteness theorem that follows for squares
  of nine distinct squares.

The known example, all eight lines summing to 541,875:

```
373²     289²     565²
360721   425²     23²
205²     527²     222121
```

Stages:

| Stage | Goal |
|---|---|
| I | Independent verification of Carlson's classification of rational curves on the nine-square surface |
| II | Geometry of the eight seven-square and three eight-square surfaces: invariants, singularities, quotients, fibrations |
| III | Curves of genus 0 and genus 1 of positive rank on those surfaces; new seven-square examples |
| IV | Curves of genus 1 on the nine-square surface |
| V | A general method for classifying low-genus curves on such covers |

### Scope, stated plainly

Nothing here proves that a magic square of nine distinct squares does not exist, and a conditional
finiteness theorem would give neither non-existence nor a height bound. A statement is called proven only
after an independent referee has read it; computations are labelled as computations.

## Status

Levels: **Lean** (Lean-verified, axioms audited) · **Lean mod H** (Lean-verified modulo named hypotheses) ·
**refereed** (written proof, independently refereed) · **unrefereed** (written proof) · **computed**
(computer algebra or numerics only) · **conditional** · **open**.

### Main line: seven-square constructions and the classification

| Item | Status | Where |
|---|---|---|
| A new magic square with seven distinct square entries | open | — |
| Curves of genus ≤ 1 on the eight seven-square surfaces | open (in progress) | `search/`, `surfaces/` |
| Curves of genus ≤ 1 on the three eight-square surfaces | open (in progress) | `search/`, `surfaces/` |
| Rational curves on the nine-square surface (Carlson's theorem) | under independent verification | `carlson/` |
| Curves of genus 1 on the nine-square surface | open (in progress) | `nine/genus-one/` |
| Conditional finiteness of squares of nine distinct squares | open (statement being fixed) | `literature/` |

### Side results

| Item | Status | Where |
|---|---|---|
| Lean project, CI, the magic layout, the known example, configuration counts | in progress | `MagicSquareCurves/` |
| Literature review with exact statements | in progress | `literature/` |
| Digest of the low-genus census of [effective-heights-lean](https://github.com/i-kacba/effective-heights-lean) | in progress | `prior/heights/` |
| Unconventional approaches | in progress | `exotic/` |

## Layout

| Path | Content |
|---|---|
| `MagicSquareCurves/` | Lean 4 library (Lake project at the repository root) |
| `literature/` | literature review, bibliography, what others have exhausted |
| `carlson/` | verification of Carlson's paper on rational curves on the nine-square surface |
| `prior/` | digests of earlier attacks |
| `surfaces/` | geometry of the surfaces: invariants, singularities, quotients, fibrations |
| `search/` | constructive search for curves of genus ≤ 1 and for new examples |
| `nine/` | the nine-square surface beyond genus 0 |
| `exotic/` | unconventional approaches |
| `reviews/` | referee reports |
| `tools/` | how to reproduce the computer algebra environment |
