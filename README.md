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
| Curves of genus ≤ 1 on the eight seven-square surfaces | open (in progress); none of the published global finiteness criteria decides any seven- or eight-square surface ([`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §8, refereed) | `search/`, `surfaces/` |
| **No line carries infinitely many non-degenerate seven-square boards.** A line has lifts of genus ≤ 1 only if it passes through two multiple points of the arrangement (69 candidate lines; 41, 17, 3 of them qualify for 7, 8, 9 cells); in all 57 non-degenerate low-genus cases two square cells keep a fixed non-square ratio along the line, so there are no admissible rational points at all | **refereed** (independent referee, different model family: confirmed; found independently by two tracks) | [`reviews/surfaces-invariants/`](reviews/surfaces-invariants/REPORT.md), [`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §7, [`search/low-degree/REPORT.md`](search/low-degree/REPORT.md) |
| Smooth conics are settled for 7 and 8 cells: 89 conics over Q (17 orbits) and 118 over quadratic fields have a lift of genus ≤ 1 for some cell set; none has trivial square class, so **no smooth conic carries infinitely many seven- or eight-square boards over Q**; the 32 hourglass conics over Q(√3) are reproduced | unrefereed | [`search/low-degree/REPORT.md`](search/low-degree/REPORT.md), [`SQUARE-CLASSES.md`](search/low-degree/SQUARE-CLASSES.md) |
| Plane quartics of genus one with unramified lifts (7 and 8 cells): exactly one, with two cusps; it is blocked by the square classes 2, 3, 6 | unrefereed | [`search/low-degree/REPORT.md`](search/low-degree/REPORT.md) |
| **The hourglass seven-square surface (`7f`) is a product-quotient surface**: birational to (H₁ × H₂)/G with H₁, H₂ of genus 9 built from the two j = 0 curves v² = u³ − 1 and v² = u(u³ − 1), |G| = 16, by an explicit map of degree 16; every curve of genus ≤ 1 on it meets the branch locus; the known special curves (the rational curves over m = 0, the hourglass conics over Q(√3)) are recovered from the structure. Not found in the literature | identities computed exactly; quotient structure unrefereed (referee assigned) | [`exotic/REPORT.md`](exotic/REPORT.md) |
| On the two conics 3m² = 4(S² ± SD + D²) three antipodal cell pairs multiply to one third of a square, and every set of ≥ 7 cells contains one of them: no twist, conjugate or symmetry of the hourglass conics has non-degenerate rational points | unrefereed (elementary) | [`exotic/REPORT.md`](exotic/REPORT.md) §5 |
| Quotients of the seven-square surfaces: full catalogue (2,825 quotients per configuration classified); K3 and Enriques quotients branched along all seven lines (the surface covers some with degree 4); each seven-square surface is the étale universal cover of a nodal numerical Campedelli surface; four configurations (Bremner's among them) are double covers of Km(E×E), E: y² = x³ − x | **refereed** (invariants of all 7,727 classes and the free action confirmed; the exported catalogue files are being regenerated with consistent representatives) | [`surfaces/quotients/`](surfaces/quotients/REPORT.md) |
| A plane quartic whose lifts to a seven-square surface are rational curves over Q(i) (16 components; explicit board of seven distinct Gaussian squares with non-zero centre, sum 367500) and a plane quintic with 8 genus-one lifts; in the Kummer family up to norm 10 there are 112 cases of genus ≤ 1 (72 non-degenerate), every one blocked over Q by an exact square-class obstruction | **refereed** (confirmed after the referee recomputed the branch counts on the normalisation; explicit restriction to norm ≤ 10) | [`reviews/quotients/`](reviews/quotients/REPORT.md), [`surfaces/quotients/REPORT.md`](surfaces/quotients/REPORT.md) §4 |
| Bremner's point lies on no rational curve of the Kummer family and on no section of the line fibrations of its configuration (its fibre points have infinite order) | **refereed** (rank 2 and the full basis confirmed by PARI and eclib independently; infinite order on all 16 fibres; the exclusion of sections on seven pencils uses the Picard numbers of `surfaces/picard/`) | [`surfaces/quotients/REPORT.md`](surfaces/quotients/REPORT.md) §5 |
| Rational curves through the non-degenerate locus of a seven-square surface exist over Q(√3): 32 conics on the "magic hourglass" surface (Michaud-Rodgers 2019) | literature (unrefereed dissertation), one family re-verified exactly here | [`literature/REPORT.md`](literature/REPORT.md) §E |
| Curves of genus ≤ 1 on the three eight-square surfaces | open (in progress) | `search/`, `surfaces/` |
| Finitely many curves of genus ≤ 1 on the nine-square surface | known: Bruin–Thomas–Várilly-Alvarado, Algebra Number Theory 16 (2022), Thm 1.5 (non-explicit) | [`literature/REPORT.md`](literature/REPORT.md) §A.3 |
| **Rational curves on the nine-square surface** (Carlson's theorem, aiXiv:2612.00004): over any algebraically closed field of characteristic 0 the curves of geometric genus 0 on the minimal resolution are exactly the 256 exceptional curves and the strict transforms of 128 conics (64 over S = 0, 64 over D = 0) | **refereed** twice here: a line-by-line verification with independent recomputation of every finite step, and a second, slower referee of a different model family (confirmed) | [`carlson/`](carlson/REPORT.md), [`reviews/carlson-second/`](reviews/carlson-second/REPORT.md) |
| Every curve of geometric genus 1 on the nine-square surface lies over a plane curve of degree ≤ 152 (≤ 4 if it misses the nodes). Argument from the public repository [drew2apps/magic-square-of-squares-lean](https://github.com/drew2apps/magic-square-of-squares-lean) (node-branched double cover + Miyaoka 2008), checked here at the primary text | **refereed** (independent referee, different model family: confirmed with stated caveats) | [`reviews/genus-one-degree-bound/`](reviews/genus-one-degree-bound/REPORT.md), [`literature/MIYAOKA.md`](literature/MIYAOKA.md) |
| The list of curves of genus 1 on the nine-square surface (16 known, above the centre line; Auel–Singer): now a finite problem | open (in progress) | `nine/genus-one/` |
| Conditional finiteness of squares of nine distinct squares (weak Bombieri–Lang + Faltings + "all curves of genus ≤ 1 are degenerate") | conditional; statement drafted; **not new** (prior art recorded) | [`literature/REPORT.md`](literature/REPORT.md) §C.2 |

### Side results

| Item | Status | Where |
|---|---|---|
| Lean library: the magic layout and its converse over any commutative ring; the Bremner–Sallows example (exactly seven squares, distinct entries); the 8 board symmetries and the orbit counts 16, 8, 3, 1 on cell sets; the arrangement (8 concurrent triples, 12 double points); the identities on the two conics 4(a² ± ab + b²) = 3m² and the resulting obstruction over Q | **Lean** (no `sorry`, no `native_decide`; axioms `propext`, `Classical.choice`, `Quot.sound`) | [`MagicSquareCurves/INDEX.md`](MagicSquareCurves/INDEX.md), [`AXIOMS.md`](MagicSquareCurves/AXIOMS.md) |
| Literature review with exact statements; what others have exhausted | done (first pass); primary texts still missing are listed there | [`literature/`](literature/) |
| The 28 surfaces: named configurations (`6a`…`9a`), the projective symmetries of the arrangement are exactly the 8 board symmetries, nodes (7 squares: 16/24/32/40; 8 squares: 64/80/96; 9 squares: 256) and invariants by three methods (k = 7: K² = 16, c₂ = 80, p_g = 7; k = 8: 128, 256, 31; k = 9: 576, 768, 111; q = 0) | **refereed** (confirmed; wording corrections listed by the referee are being applied) | [`surfaces/invariants/`](surfaces/invariants/REPORT.md) |
| Picard number of the nine-square surface: **ρ ≤ 496**, by the eigen-decomposition of H² into 84 six-line K3 pieces and 9 eight-line pieces and the exact Picard number 18 of three K3 types. The lower bound ρ ≥ 518 of Auel–Singer (arXiv:2609.09351v1, Thm 3) does not hold: the posted intersection matrix has incorrect entries at pairs of curves through a common node; with the local corrections its rank is 424 (a lower bound still conditional on the remaining intersection data) | **refereed** (independent referee, different model family: upper bound confirmed, the error located in a specific matrix entry) | [`reviews/picard-conflict/`](reviews/picard-conflict/REPORT.md), [`surfaces/invariants/REPORT.md`](surfaces/invariants/REPORT.md) §6 |
| Exact Picard numbers of the sixteen six-line K3 pieces (20, 19 or 18) and of the eight seven-square surfaces (60, 57, 61, 56, 56, 58, 54, 54 for `7a`…`7h`); nine-square surface: 423 ≤ ρ ≤ 456 | unrefereed (in progress) | `surfaces/picard/` |
| Results imported from the owner's earlier squares and cube attacks (previously unpublished) | unrefereed imports | [`prior/squares/`](prior/squares/REPORT.md), [`prior/cubes/`](prior/cubes/REPORT.md) |
| Digest of the low-genus census of [effective-heights-lean](https://github.com/i-kacba/effective-heights-lean): inventory, 115 plane curves | done | [`prior/heights/`](prior/heights/) |
| The last, previously unrefereed part of that census (nine-square surface): exactly 128 conics; no curve of genus ≤ 1 through the distinct non-zero chart with plane image of degree ≤ 3; no rational curve with plane image of degree ≤ 5 or 7 (genus-one lifts with four branch places not excluded); the quartic lists | **refereed** here (independent referee, different model family: all six claims confirmed, one count corrected) | [`reviews/heights-part6/`](reviews/heights-part6/REPORT.md) |
| On a seven-square board no axis keeps three elliptic marks; the three rational relation quartics carry six-square families and cost genus 7 for a seventh square | computed, unrefereed | [`prior/heights/REPORT.md`](prior/heights/REPORT.md) §4 |
| The elliptic marks model for seven squares: on a primitive seven-square board 24 divides S and D and all nine entries are ≡ 1 mod 24; four configurations are double covers of the Kummer surface of E×E with the twist class of an axis as a coordinate; the Bremner–Sallows board (its two marks are twice the generators of a rank-2 curve) lies on no curve of genus ≤ 1 over Q along which that class stays fixed; a pair Gram identity and the inequality a dependent pair must satisfy | unrefereed | [`seven/marks/REPORT.md`](seven/marks/REPORT.md) |
| Reproducible computer algebra environment (Sage, Singular, PARI/GP) | done | [`tools/`](tools/) |
| Unconventional approaches (ranking of ideas, dead ends in one line each); the claimed link of the arrangement with B3 and a ball quotient is refuted | in progress | [`exotic/IDEAS.md`](exotic/IDEAS.md) |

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
