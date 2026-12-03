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
| Curves of genus ≤ 1 on the eight seven-square surfaces | open (in progress); no finiteness theorem in the literature applies to these surfaces, and no node-count criterion can ([`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §8, unrefereed) | `search/`, `surfaces/` |
| Lines: complete list of the plane lines whose lifts have genus ≤ 1 (69 special lines); every seven-square surface carries non-degenerate genus-1 curves over lines, but each has finitely many rational points (two square cells keep a fixed non-square ratio), so no line carries infinitely many seven-square boards | unrefereed (cross-check by a second track pending) | [`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §7 |
| Quotients of the seven-square surfaces: full catalogue (2,825 quotients per configuration classified); K3 and Enriques quotients branched along all seven lines (the surface covers some with degree 4); each seven-square surface is the étale universal cover of a nodal numerical Campedelli surface; four configurations (Bremner's among them) are double covers of Km(E×E), E: y² = x³ − x | unrefereed | [`surfaces/quotients/`](surfaces/quotients/REPORT.md) |
| A plane quartic whose lifts to a seven-square surface are rational curves over Q(i), with an explicit board of seven distinct Gaussian squares and non-zero centre (sum 367500); over Q every curve found (lines, conics, this quartic, a quintic with genus-1 lifts) is blocked by an exact square-class obstruction (−1, 2 or −2) | computed (exact), unrefereed | [`surfaces/quotients/REPORT.md`](surfaces/quotients/REPORT.md) §4 |
| Bremner's point lies on no rational curve of the Kummer family and on no section of the line fibrations of its configuration (its fibre points have infinite order) | computed (PARI), unrefereed | [`surfaces/quotients/REPORT.md`](surfaces/quotients/REPORT.md) §5 |
| Rational curves through the non-degenerate locus of a seven-square surface exist over Q(√3): 32 conics on the "magic hourglass" surface (Michaud-Rodgers 2019) | literature (unrefereed dissertation), one family re-verified exactly here | [`literature/REPORT.md`](literature/REPORT.md) §E |
| Curves of genus ≤ 1 on the three eight-square surfaces | open (in progress) | `search/`, `surfaces/` |
| Finitely many curves of genus ≤ 1 on the nine-square surface | known: Bruin–Thomas–Várilly-Alvarado, Algebra Number Theory 16 (2022), Thm 1.5 (non-explicit) | [`literature/REPORT.md`](literature/REPORT.md) §A.3 |
| Rational curves on the nine-square surface (Carlson's theorem: 256 exceptional curves and 128 conics) | under independent verification | `carlson/` |
| Every curve of geometric genus 1 on the nine-square surface lies over a plane curve of degree ≤ 152 (≤ 4 if it misses the nodes). Argument from the public repository [drew2apps/magic-square-of-squares-lean](https://github.com/drew2apps/magic-square-of-squares-lean) (node-branched double cover + Miyaoka 2008), checked here at the primary text | **refereed** (independent referee, different model family: confirmed with stated caveats) | [`reviews/genus-one-degree-bound/`](reviews/genus-one-degree-bound/REPORT.md), [`literature/MIYAOKA.md`](literature/MIYAOKA.md) |
| The list of curves of genus 1 on the nine-square surface (16 known, above the centre line; Auel–Singer): now a finite problem | open (in progress) | `nine/genus-one/` |
| Conditional finiteness of squares of nine distinct squares (weak Bombieri–Lang + Faltings + "all curves of genus ≤ 1 are degenerate") | conditional; statement drafted; **not new** (prior art recorded) | [`literature/REPORT.md`](literature/REPORT.md) §C.2 |

### Side results

| Item | Status | Where |
|---|---|---|
| Lean project, CI, the magic layout, the known example, configuration counts | in progress | `MagicSquareCurves/` |
| Literature review with exact statements; what others have exhausted | done (first pass); primary texts still missing are listed there | [`literature/`](literature/) |
| The 28 surfaces: named configurations (`6a`…`9a`), the projective symmetries of the arrangement are exactly the 8 board symmetries, nodes (7 squares: 16/24/32/40; 8 squares: 64/80/96; 9 squares: 256) and invariants by three methods (k = 7: K² = 16, c₂ = 80, p_g = 7; k = 8: 128, 256, 31; k = 9: 576, 768, 111; q = 0) | unrefereed | [`surfaces/invariants/`](surfaces/invariants/REPORT.md) |
| Picard numbers: ρ ≤ 60 for five of the seven-square surfaces (Bremner's among them); for the nine-square surface our decomposition gives ρ ≤ 496, **in conflict with the published bound ρ ≥ 518** (Auel–Singer, Thm 3) | unrefereed; referee assigned; rely on neither number | [`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §6 |
| Results imported from the owner's earlier squares and cube attacks (previously unpublished) | unrefereed imports | [`prior/squares/`](prior/squares/REPORT.md), [`prior/cubes/`](prior/cubes/REPORT.md) |
| Digest of the low-genus census of [effective-heights-lean](https://github.com/i-kacba/effective-heights-lean): inventory, 115 plane curves, what needs a referee | done; the imported census is refereed there only up to plane degree 2 | [`prior/heights/`](prior/heights/) |
| On a seven-square board no axis keeps three elliptic marks; the three rational relation quartics carry six-square families and cost genus 7 for a seventh square | computed, unrefereed | [`prior/heights/REPORT.md`](prior/heights/REPORT.md) §4 |
| Reproducible computer algebra environment (Sage, Singular, PARI/GP) | done | [`tools/`](tools/) |
| Unconventional approaches | in progress | `exotic/` |

## Layout

| Path | Content |
|---|---|
| `MagicSquareCurves/` | Lean 4 library (Lake project at the repository root) |
| `literature/` | literature review, bibliography, what others have exhausted |
| `carlson/` | verification of Carlson's paper on rational curves on the nine-square surface |
| `prior/` | digests of earlier attacks |
| `seven/` | the seven-square surfaces: elliptic marks model |
| `surfaces/` | geometry of the surfaces: invariants, singularities, quotients, fibrations |
| `search/` | constructive search for curves of genus ≤ 1 and for new examples |
| `nine/` | the nine-square surface beyond genus 0 |
| `exotic/` | unconventional approaches |
| `reviews/` | referee reports |
| `tools/` | how to reproduce the computer algebra environment |
