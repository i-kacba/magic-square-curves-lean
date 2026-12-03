# Curves of genus one on the nine-square surface: third chunk

Track `nine-genus1`, 3 December 2026. Written by an AI agent; nothing here has been read by a person. Notation
and numbering of earlier results as in `REPORT.md` (Part 1) and `PART2.md` (Part 2). Triple points:
`A1 = (0:1:0)`, `A2 = (0:0:1)`, `B1 = (0:1:−1)`, `B2 = (0:1:1)`, `O1 = (1:1:0)`, `O2 = (1:−1:0)`, `O3 = (1:0:1)`,
`O4 = (1:0:−1)`; `m_A, m_B, m_O` the sums of the multiplicities of the plane image `Γ` (degree `d`) over a type.

**Refereed** (`reviews/nine-genus-one-part3/REPORT.md`): Theorems 1.1 and 1.2, the lifts of 2.1 with
Corollary 2.1 and the relation of 2.2 are `written proof, independently refereed`. The referee's corrections are
applied below and marked "corrected": the multiplicity column of 2.1, the range of validity of `e ≤ 2n₇d` in 2.2,
the counts of 1.3 (2138 pairs; classes under the true symmetry group), the wording of 3.3, and the claim of 2.3
about a contact bound (see `PART4.md`, section 1).

## 0. Outcome

1. **Pair resultants (task 1): five regions of the multiplicity space are now excluded outright**
   (Theorems 1.1 and 1.2; `written proof, independently refereed`, the resultants exact computer algebra). For a curve of
   geometric genus 1 on the resolution, not over a line:
   - if `m_A + m_B + 2m_O < d` then `m_{B1} ≤ m_A + m_O`, `m_{B2} ≤ m_A + m_O`,
     `m_{O1} + m_{O2} ≤ m_B + m_{O3} + m_{O4}` and `m_{O3} + m_{O4} ≤ m_B + m_{O1} + m_{O2}`;
   - `m_{B1} > m_A + m_O` and `m_{B2} > m_A + m_O` do not both hold;
   - **no curve of genus 1 passes through the triple points of one hourglass only with room to spare:** if
     `m_O = 0` and `m_{B2} = 0` then `m_A + m_{B1} ≥ d` (and the same with `B1`, `B2` exchanged).
   In each case the common leaves of two webs, or the leaves of the web of `τ` along which a second ratio is
   constant, lie in an explicit resultant curve of the dual plane, all of whose non-linear factors (degrees 2 to
   50) fail the leaf test.
2. **The table of survivors does not shrink.** Of the 2167 pairs `(d, S1)`, `d ≥ 6`, that survive Miyaoka's
   inequalities, **2138** (corrected) have an integer multiplicity vector satisfying *every* unconditional
   condition now known (Miyaoka with the true `S2`, Bezout, Theorems 7.7, 3.1, 1.1, 1.2); the other 29 have none
   (decided exactly by the referee and, independently, in `PART4.md`, section 3). All 147 degrees remain. The
   reason is unchanged: the surviving vectors are nearly equidistributed, and every exclusion so far concerns
   vectors concentrated on few triple points. What the exclusions do is thin the *small* pairs: for
   `(d, S1) = (6, 2)` exactly one class of vectors is left (one point of type B and one of type O; corrected),
   which would be a leaf of the web of `τ`; for `(7, 3)` six classes are left (corrected), all leaves of that web
   (section 1.3).
3. **The hourglass classification lifts to nothing new (task 2a).** Over the plane images of all curves of genus
   ≤ 1 on the hourglass surface that are fibres or sections (refereed list), the components on the nine-square
   surface have genus 0 (`S = 0`, `D = 0`: the 128 conics), 1 (`m = 0`: the 16 known curves), 5 (`S + D = 0`, the
   conic `4(S² + SD + D²) = 3m²`) and **33** (the six conics over `ℚ(√3)`; this covers the 24 further genus-one
   components found by the referee, since all components over one plane curve are conjugate). The same for the
   mirror hourglass. Exact, over `ℚ(√3)` (`scripts/lift_graphs.py`).
4. **Dictionary between the plane and the hourglass base (task 2b)**, and its limit: plane degree, bidegree and
   passages through the quarter points are tied by one linear relation (2.2), verified on a known curve; my
   multiplicity inequalities speak about the 24 nodes of each hourglass, the Riemann–Hurwitz bound of the
   hourglass track about the quarter points and the grid, and neither bounds the other: **no region of
   bidegrees `(a, b)`, `a, b ≥ 2`, is excluded.**
5. **Poles along the two conics (task 3): this ansatz is a positive twist and cannot kill curves.** A pole of
   order `k` along the lifts of a conic is the same as a twist by `+4k·h`. On the hourglass surface there are 344
   quadratic differentials off the nodes with a simple pole along the lifts of `4(S² + SD + D²) = 3m²` and none
   without (344 is exact: `reviews/nine-genus-one-part3/REPORT.md`, section 5); the seven predicted by the
   product structure are among the 344 as non-eigen combinations. The degree estimate with the full pole
   allowance does not force vanishing on a curve of genus ≤ 1 (section 3; corrected wording).
6. **Lattice enumeration (task 4): specification written** (section 4), with the data it needs and an estimate
   of why it is only feasible after reduction by the stabiliser and by the exceptional classes.
7. **Corrections applied.** Lemma 3.0 of Part 2 (projection from a point of the cubic) is corrected in `PART2.md`
   as the referee asked: at least three of the four ramification points differ from the centre of projection,
   which is all the proof uses. Theorem 3.1 of Part 2 is now refereed (`reviews/hourglass-curves/REPORT.md`, part B).

## 1. Pair resultants and their consequences (task 1)

Chart `x₀ = 1`; `(a, p, u)` is the point `(a, b = ap − u)` with tangent line `b = pa − u`; the dual curve of `Γ` is
traced by `(p, u)`, and on the lift `a = du/dp`. For a form `η` write `f_η(a, p, u)` for the moving part of its
numerator on a tangent line (cell-line factors removed): `f_τ = G` (degree 5 in `a`), `f_{β₁}` (degree 10),
`f_{β₂}(a, p, u) = f_{β₁}(−a, −p, u)`, `f_{ο₁₂}` (degree 6), `f_{γ₁} = C₄` (degree 4).

**Theorem 1.1** (`written proof, independently refereed`; resultants and factorisations exact: `scripts/pair_resultants.py`,
45 s in all). Let `C` be a curve of geometric genus 1 on `W` whose plane image `Γ` is not a line. Then none of
the following holds:

    (a)  m_A + m_B + 2m_O < d   and   m_{B1} > m_A + m_O            (also with B2)
    (b)  m_A + m_B + 2m_O < d   and   m_{O1} + m_{O2} > m_B + m_{O3} + m_{O4}     (also with 12 ↔ 34)
    (c)  m_{B1} > m_A + m_O     and   m_{B2} > m_A + m_O

*Proof.* In each case two forms vanish on `C` (Theorem 7.2 of Part 1 for `τ`, Theorem 4.2 of Part 2 for
`β₁, β₂, ο₁₂`), so the dual curve of `Γ` lies in `Res_a(f, g) = 0`:

| pair | degree of the resultant | factors over `ℚ` | non-linear factors: dual of a leaf of either web? |
|---|---|---|---|
| `τ, β₁` | 107 | 15 linear, one of degree 40 | no |
| `τ, ο₁₂` | 70 | 15 linear, degrees 4 and 8 | no, no |
| `β₁, β₂` | 168 | 19 linear, one of degree 40 | no |

A linear factor is a line of the dual plane (a pencil of lines through a point), not the dual of a curve. For a
non-linear factor `r` the point of tangency on its dual would be `a = −r_p/r_u`, and neither `f` nor `g` vanishes
there modulo `r`. The cases with `B2` and with `34` follow by the reflection `x₁ ↦ −x₁` and the exchange
`x₁ ↔ x₂`, which preserve `τ`. ∎

(The pairs `β_i, ο_{jk}` and `ο₁₂, ο₃₄` need no computation: their regions are empty, e.g.
`m_O > m_B ≥ m_{B1} > m_A + m_O`. The inequalities `(α₁), (α₂)` of Part 2 follow from Theorem 7.7.)

**The form `γ₁`.** `γ₁` is the quartic differential off the nodes in the character `{(−1,−1), (1,1)}` (Part 1,
section 6; exact numerator in `data/more_forms.json`). Its orders along the exceptional curves are 0 over
`A1, A2, B1`, `−2` over `B2`, `−1` over the four type O points (Part 2, 4.3): it is regular exactly over the
three triple points of the hourglass that releases `(1,−1), (−1,1)`. Its mirror image `γ₂` is regular over
`A1, A2, B2`.

**Theorem 1.2** (`written proof, independently refereed`; `scripts/support_resultants.py`, exact, 200 s). Let `C` be a
curve of geometric genus 1 on `W` whose plane image passes through no triple point other than `A1, A2, B1`
(that is, `m_O = 0` and `m_{B2} = 0`). Then `m_A + m_{B1} ≥ d`; with Bezout on the centre line,
`m_A + m_{B1} = d`: `Γ` meets the centre line only at `A1, A2, B1`. The same with `B1` and `B2` exchanged.

*Proof.* Suppose `m_A + m_{B1} < d`. `Γ` is not a line (line census; the centre line has `m_{B2} = 1`). `τ`
vanishes on `C` (Theorem 7.2): `G = 0` on the lift. `γ₁` and `ω₄` are regular along `C`, so they restrict to
`c·dz⁴` and `c₄·dz⁴`, `c₄ ≠ 0` (Lemma 3.0 of Part 2). If `c = 0`, `Γ` is a common leaf of the webs of `τ` and `γ₁`:
its dual lies in `R₂ = Res_a(G, C₄)`, of degree 55, with 15 linear factors and one of degree 16, which is the dual
of a leaf of neither. If `c ≠ 0`,

    Φ = γ₁²/ω₄² = C₄² / ( F₄² · (1 − (a+b)²) · (1 − (a−b)²)² )

is a non-zero constant on the lift, and as in Theorem 3.1 of Part 2 the dual of `Γ` lies in
`R₁ = Res_a(G, X(log Φ)·`denominators`)`, of degree 178, with 16 linear factors and factors of degrees 2 and 50,
neither the dual of a leaf of the web of `τ`. ∎

**1.3 What remains** (`scripts/survivors3.py`, exact integer arithmetic). Unconditional conditions on
`(d; m)` for a curve of genus 1 not over a line:

    (M)   Miyaoka's three inequalities with S1 = Σ m_P, S2 = Σ m_P²
    (B)   Σ_{P ∈ L} m_P ≤ d   for the nine cell lines and for x₁ = 0, x₂ = 0
    (T7)  m_A ≤ m_B
    (T3)  m_B ≥ 1  or  2 m_O ≥ d
    (P)   the negations of (a), (b), (c) of Theorem 1.1
    (H)   not [ m_O = 0, m_{B2} = 0, m_A + m_{B1} < d ],  not [ m_O = 0, m_{B1} = 0, m_A + m_{B2} < d ]

This is the exact region that remains; it is not convex ((T3), (P), (H) are disjunctions). Counts:

| | pairs `(d, S1)` with `d ≥ 6` |
|---|---|
| Miyaoka with `S2 = S1²/8` | 2167 |
| with an integer vector satisfying (M), (B), (T7), (T3), (P), (H) | **2138** (2136 found by `survivors3.py`, plus `(7, 17)` and `(15, 32)`) |
| without such a vector (upper edge of the `S1`-range) | 29 |
| excluded among pairs with `S1 ≤ 10` (exhaustive over all integer vectors) | none with `d ≥ 6` |

(Corrected: the first version left 31 pairs undecided. They are decided exactly in
`reviews/nine-genus-one-part3/REPORT.md`, section 4, and by `scripts/undecided.py`, `PART4.md`, section 3: six are
excluded by `2S1 ≤ 5d`, three more by the continuous Bezout relaxation of Part 2, twenty by integrality.)

All 147 degrees keep survivors. For the smallest pairs the search is exhaustive, and the exclusions do bite.
(Corrected: the first version grouped the vectors by a permutation that is not a symmetry of the configuration.
The classes below are orbits of the dihedral group of the grid, generated by `x₁ ↦ −x₁` (`B1 ↔ B2`, `O1 ↔ O2`)
and `x₁ ↔ x₂` (`A1 ↔ A2`, `O1 ↔ O3`, `O2 ↔ O4`); `scripts/survivors4.py`.)

- `(6, 2)`: one class of vectors remains, `m_{B2} = m_{O4} = 1` (every type O point is collinear with `B2` on a
  cell line). It satisfies the hypothesis of Theorem 7.2, so such a curve would be a leaf of the web of `τ`.
- `(6, 3)`: 10 classes; four consist of type O points only and would be leaves of the web of `ο₃₄`, six would be
  leaves of the web of `τ`.
- `(7, 3)`: 6 classes, all in the region of `τ`.
- `(6, 4)`: 32 classes: 6 in the region of `τ`, 11 in that of `ο₁₂` or `ο₃₄`, and 15 in none of the regions of
  `τ, β_i, ο_{jk}`; `(7, 4)`: 28 classes, 6 in none. From `S1 = 4` on these forms say nothing about a large part
  of the vectors. The complete lists for degrees 6 and 7 (2137 and 4965 classes) are in `PART4.md`, section 2.

(The conditional table of Part 2, in which every inequality `Σ p_P m_P ≥ j d` is imposed, still has 2155 pairs.)

## 2. The hourglass classification (task 2)

Input: `seven/hourglass/REPORT.md` and its referee report `reviews/hourglass-curves/REPORT.md`: the hourglass
surface `X_hg` (cells `(1,−1), (−1,1)` released) is a `G`-cover (`|G| = 16`) of `ℙ¹ × ℙ¹` branched along a 4 × 4 grid;
its curves of genus ≤ 1 whose image in `ℙ¹ × ℙ¹` is a fibre or a section are classified.

**2.1 Lifts to nine squares** (`scripts/lift_graphs.py`, exact over `ℚ(√3)`; `computer algebra / numerics only`,
by Carlson's Lemma 6.1). `b` = number of branch points, `r` = rank, genus `1 + 2^{r−2}(b − 4)`:

| plane curve | on `X_hg`: `(b, r)`, genus | on `V`: `(b, r)`, genus | triple points on the plane curve (multiplicity 1) |
|---|---|---|---|
| `m = 0` (multiple fibres) | rational | 16 curves of genus 1 (Carlson) | `A1, A2, B1, B2` |
| `S = 0` | (3, 2), 0 | (3, 2), 0: 64 of the 128 conics | `A2, O3, O4` |
| `D = 0` | (3, 2), 0 | (3, 2), 0: the other 64 conics | `A1, O1, O2` |
| `S + D = 0` | (3, 2), 0 | (5, 4), 5 | `B1` |
| `4(S² + SD + D²) = 3m²` | (2, 1), 0 | (6, 3), 5 | none |
| `C_A^±: 2m² − 2SD = ±√3 m(S − D)` | (4, 3), 1 | (8, 5), **33** | `A1, A2` |
| `C_B^±: 2m² + 2S(S+D) = ±√3 m(2S + D)` | (4, 3), 1 | (8, 5), 33 | `A2, B1` |
| `C_C^±: 2m² + 2D(S+D) = ±√3 m(S + 2D)` | (4, 3), 1 | (8, 5), 33 | `A1, B1` |

(Last column corrected after the referee report: the helper `mults` of `lift_graphs.py` uses two proportional
linear forms at the type B points and prints the intersection number with the centre line there; the script's
output in that column is to be disregarded at `B1, B2`. Genera and `(b, r)` do not use it.)

The same numbers hold for the mirror images under `D ↦ −D` (the second hourglass). The hourglass column
reproduces the refereed classification. All components of the preimage of a plane curve in `V` are conjugate
under the sign changes, so the table covers every curve of `X_hg` over these plane curves, in particular the 24
genus-one components with both projection degrees `≥ 2` found by the referee over the six conics.

**Corollary 2.1** (`written proof, independently refereed`). A curve of geometric genus
≤ 1 on `V` (the canonical model; the 256 exceptional curves of the resolution are outside the statement) other
than the 128 conics and the 16 curves over the centre line has, on each of the two hourglass
surfaces, an image whose image in `ℙ¹ × ℙ¹` has bidegree `(a, b)` with `a, b ≥ 2`.

**2.2 Dictionary** (`written proof, independently refereed`; from the relation `K = μ^*(F₁ + F₂) − ½ΣE_i` of the hourglass
report and `K = ½π^*H`). Let `Y` be a curve on the resolution of `X_hg` over `Γ`, `n₇ = deg(Y → Γ)`, `(a, b)` the
bidegree of its image in `ℙ¹ × ℙ¹`, `g_Y` the degree of `Y` over that image, and `e = Y·ΣE_i` the number of passages
(with multiplicity) through the 16 curves contracted to the quarter points; these lie over the conic
`Γ₋: 4(S² + SD + D²) = 3m²`. Then

    n₇ · d = 2 g_Y (a + b) − e ,        and   0 ≤ e ≤ 2 n₇ d   if Γ ≠ Γ₋ .

(Corrected after the referee report: the bound on `e` is Bezout with `Γ₋`, `e ≤ Y·π^*Γ₋ = 2n₇d`, and needs that `Y`
is not a component of `π^*Γ₋`; the example below has `e = 12 > 8`. The eight multiple fibres are the components
over `m = 0`; with the node curves included, `π^*(m = 0) = 2ΣΦ̃ + 2N` and `μ^*F_i = 4Φ̃ + E_b + 2N_b` over each
branch value, `N` the sum of the 24 node curves.) Check of the equality on a known curve: a non-exceptional conic
over `Γ₋` has `d = 2`, `n₇ = 2`, `(a, b) = (1, 1)`, `g_Y = 4` and passes through 3 matching crossings; the relation
gives `e = 2·4·2 − 4 = 12`, i.e. one transversal passage through each of the 4 quarter points over each of the 3
crossings, as it should. Further:

- the 12 non-matching crossings carry the 24 nodes of `X_hg`, which lie over `A1, A2, B1`:
  `Y·Σ(node curves) = (n₇/2)(m_{A1} + m_{A2} + m_{B1})`; for the second hourglass `B2` replaces `B1`;
- the grid is the centre line: contacts of the image with the grid off the crossings are the intersections of
  `Γ` with `m = 0` away from `A1, A2, B1` and from `Γ₋`;
- the triple points `B2, O1, .., O4` are invisible on the first hourglass: smooth points, `O1, .., O4` off the
  grid and `B2` on it (`m = 0` there; corrected).

**2.3 What the two sides say about each other.** The Riemann–Hurwitz count of the hourglass track (weight 2 for
a rational base curve) allows any bidegree as long as almost all contacts with the grid cancel, and the cheap
cancelling contacts are smooth branches through the four matching crossings, i.e. passages through the quarter
points: large `(a, b)` forces large `e`, hence many intersections of `Γ` with `Γ₋` on the 16 special components.
My inequalities concern only triple points: (T7) reads `N₁ + N₂ ≤ 3 m_B` for the node passages
`N_i = m_A + m_{Bi}` of the two hourglasses; Theorem 1.2 says that a curve whose only triple points are the nodes
of one hourglass has `N_i = d`, i.e. all its intersections with the centre line are node passages and it has no
other contact with the grid; (T3) says that a curve through no node of either hourglass has `2m_O ≥ d`. None of
them involves `e`, and the relation of 2.2 leaves `a + b` free between `n₇d/(2g_Y)` and `3n₇d/(2g_Y)`. **So no region
of bidegrees with `a, b ≥ 2` is excluded by the deductions made here** (the relation of 2.2 is only one part of
the local contact data). (Corrected: the first version went on to say that a bound `e ≤ c·n₇d` with `c < 2` would
finish both classifications. That is wrong. Such a bound limits the bidegree in terms of the degree, which the
bound with `c = 2` already does; in the normalisation of the hourglass report, `e ≤ c(δ₁ + δ₂)`, Bezout gives
`c = 4/3 < 2`. What is missing on the hourglass is a degree bound for curves with `Y² ≥ 0`. See `PART4.md`,
section 1, which also gives the sharp two-sided bound for `e`.)

## 3. Poles along the lifts of the two conics (task 3)

**3.1 Reduction.** The conics `Γ_∓: 4(S² ± SD + D²) = 3m²` pass through no triple point and are not branch curves.
So for a conic form `c` (weight `4h`) and any `k`, `ω/c^k` satisfies (L) and (N) iff `ω` does: *forms on `V` off the
nodes with poles of order `≤ k` along the lifts of a conic are exactly the sections of twist `+4k·h`, divided by
`c^k`.* All of them were already within reach of the engine as positively twisted sections; e.g. the 2064
sections of `S²Ω(4h)` of Part 1 (section 4) are the quadratic differentials with a simple pole along the lifts of
one conic.

**3.2 The hourglass count** (`scripts/conic_poles.py`, modulo `p`). Quadratic differentials on `X_hg` off the
nodes (weight 0 on the two released cells), in all 64 characters:

| | total dimension |
|---|---|
| twist 0, no pole on the conic | 0 |
| twist 0, simple pole along the lifts of `Γ₋` | 344 (11 in the trivial character) |
| twist `−h`, simple pole along the lifts of `Γ₋` | 155 |

(The referee's Euler-characteristic count makes 344 exact in characteristic zero and gives `152 ≤ h⁰ ≤ 155` for
the last row, where 155 is the modular upper bound.)

The product structure predicts at least seven quadratic differentials regular off the 24 nodes and the 16
contracted curves (products of 1-forms of the two factors; `p_g = 7`). They have simple poles along those 16
curves only, while an eigenform of the sign changes has the same pole order along all 32 components over `Γ₋`;
so the seven are non-eigen combinations inside the 344, and the count is consistent with the prediction but
does not isolate them.

**3.3 Why the degree estimate does not help for curves of genus ≤ 1** (wording corrected after the referee
report). A quadratic differential with twist `−jh`, pole allowance `k` along the full pullback of a conic and pole
allowances `p_P` along the exceptional curves restricts, on the normalisation of a curve `Y` of genus `g` outside
the polar components, to a section of a line bundle of degree `4g − 4 + (4k − j)(n/2)d + Σ_P p_P·(Y·E_P)`. For
`k = j = 1` and non-negative `p_P` this is `≥ 3(n/2)d` in genus 1, so this estimate cannot force vanishing. For
poles on the 16 contracted conics only, `(4k)(n/2)d` is replaced by the actual intersection number `k·(Y·E)`,
which ranges over the interval of `PART4.md`, 1.2, and is not half of the full number in general. A form with
smaller individual orders, or with zeros along some exceptional curves, could still vanish on specific curves:
that depends on the orders of the individual forms, which were not computed. With that reservation, the use of
these forms is the one the hourglass report
proposes (linear spans in the canonical space), which is a statement about `X_hg`, not about `V`. To the question
of that report (do `G`-invariant differentials of the product extend over the 16 curves with a twist by `−H`):
in degrees `m ≤ 8` there is no differential on `X_hg` regular off the nodes at all
(`surfaces/differentials/REPORT.md`), so in particular none with a negative twist.

## 4. Specification of a lattice enumeration (task 4)

**Aim.** Decide, for a small pair such as `(d, S1) = (6, 2)` or `(6, 3)` and each remaining multiplicity vector of
1.3, whether a curve of genus 1 with that vector exists, by enumerating the possible classes in `NS(W)`
(rank 426).

**Unknown.** The class `y` of the curve `E`, with `n = deg(E → Γ)` (`n = 2^r`, `r ≤ 3` if `Γ` is rational with
four branch points, `r ≤ 2` if `Γ` has genus 1), stabiliser `H ⊂ (ℤ/2)⁸` of order `n`, delta invariant `δ ≥ 0`.

**Conditions on `y`.**
1. `y·h = nd/2`, `y·K = 3nd/2`, `y² = 2δ − 3nd/2`.
2. `y·E_x = e_x ≥ 0` with `Σ_{x over P} e_x = n·m_P/2`; by Part 1 (section 8) every passage is transversal, so
   `e_x` is the number of branches through `E_x`. The `E_x` not over the support of `m` have `e_x = 0`.
3. `y·R ≥ 0` for the 64 components `R` of the ramification curves, with
   `Σ_{R over L_c} y·R = (n/2)(d − Σ_{P ∈ L_c} m_P)`; `y·C ≥ 0` for the 128 conics and every other known curve.
4. `y` is fixed by `H`; the sum of its `256/n` conjugates is `d·π^*H − Σ_x (4m_{P(x)}/2)·E_x` (Part 1, 5.5).
5. For each character `T` with `|T| = 6` the image on the K3 double plane has self-intersection `≥ −2`.

**Reduction.** Write `y = Σ_x (−e_x/2) E_x + y'` with `y'` orthogonal to all `E_x`; then
`y'² = 2δ − 3nd/2 + ½Σe_x²` and `y'` lies in the orthogonal complement of the 256 exceptional classes (rank 170,
signature `(1, 169)`), in its `H`-invariant part, in the coset fixed by the half-integers `e_x/2`. Projecting off
`h`, the unknown is a vector of norm `N = n²d²/256 + 3nd/2 − 2δ − ½Σe_x²` in a negative definite lattice of rank
`rk(NS(W)^H ∩ E^⊥) − 1`.

**Size.** For `(6, 2)`, `n = 8`, `e_x ∈ {0, 1}` on eight nodes: `N = 77 − 2δ`. The rank after reduction by `H`
(order 8) should be a few dozen; a plain Fincke–Pohst enumeration of all vectors of norm 77 in such a lattice
is out of reach (the number of vectors grows like `N^{rank/2}`). It becomes feasible only if condition 3 is
used as 64 further linear equations with prescribed small right-hand sides (the tangency pattern of `Γ` with
the nine lines, enumerated as in the branch-mask census), which should leave rank at most 10 to 20, and
condition 5 as a pruning bound piece by piece.

**Data needed from the Picard tracks.** (i) A basis of `NS(W)`, or of a sublattice of known finite index with
its glue, with Gram matrix: the classes `h`, the 256 `E_x`, the 64 ramification components, the 128 conics, the
classes coming from the eight-line double planes, and the two classes still missing on nine cells. (ii) The
action of the sign changes and of `D₄` on that basis. (iii) For each of the 28 characters with `|T| = 6` the
projection to the K3 piece. (iv) For the search itself: the list of conjugacy classes of possible stabilisers
`H` (generated by the inertia elements of the four branch points, which by Part 1, section 8 sit at double or
triple points).

**Output.** For each vector of 1.3 with `S1 ≤ 3` and `d = 6, 7`: the list of classes `y` satisfying 1 to 5, or
its emptiness; an empty list excludes the vector unconditionally.

## 5. Statements for Lean

1. The identities behind the tables of 1.1 and 1.2 are finite: for each non-linear factor `r` of each resultant,
   `Σ_k f_k(p,u)(−r_p)^k r_u^{n−k} ≢ 0 mod r` (polynomial non-membership, checkable by one explicit remainder).
2. Emptiness of the regions of the pairs not computed: `m_O > m_B ≥ m_{B1} > m_A + m_O` is impossible (linear
   arithmetic); `(α₁)` from `m_A ≤ m_B`.
3. The table of 2.1: for each curve the nine binary forms over `ℚ(√3)`, their factorisations, the parity
   vectors, `b`, `r` (finite linear algebra over `𝔽₂`).
4. The relation `n₇d = 2g_Y(a + b) − e` on the example of 2.2 (`4 = 16 − 12`).
5. Section 1.3 for `S1 ≤ 10`: a finite enumeration of integer vectors (`decide`-style after bounding).

Nothing is formalised in this chunk.

## 6. Reproduction

    sage-python nine/genus-one/scripts/pair_resultants.py          # Theorem 1.1; 45 s
    sage-python nine/genus-one/scripts/support_resultants.py       # Theorem 1.2; 200 s
    python3     nine/genus-one/scripts/survivors3.py               # section 1.3; 2 minutes
    sage-python nine/genus-one/scripts/lift_graphs.py              # section 2.1; seconds
    sage-python nine/genus-one/scripts/conic_poles.py              # section 3.2; 1 minute

Data: `data/pair_resultants.json`, `data/support_resultants.json`. All jobs ran locally through the shared
limiter; no remote job was needed.

## 7. Next

(This list is superseded by `PART4.md`, section 5, "State for resumption"; items 1 to 3 as first written are
kept below with their outcome.)

1. **Referee Theorems 1.1 and 1.2.** Done: `reviews/nine-genus-one-part3/REPORT.md`, confirmed.
2. **Systematic support analysis.** Theorem 1.2 is one instance of a general scheme: for every set `Σ` of triple
   points, the forms with order 0 over `Σ` give constants on curves with support in `Σ`, and each further
   vanishing form gives a resultant. Not run (wind-down). The bookkeeping of `PART4.md`, section 2 shows that the
   supports are too coarse a unit and that most classes of vectors carry no second constraint; the one class of
   `(6, 2)` has exactly one such form, of degree 6.
3. **A bound on the contact with `Γ₋`** (2.3). Done on paper in `PART4.md`, section 1: a sharp two-sided bound
   exists, but, contrary to the first version of this item, it does not finish either classification.
4. **Lattice enumeration** as specified in section 4, when the basis of `NS(W)` is available.
5. Orders by triple point in degree 10 and the remaining scans of Part 2 (low priority: the pole sums grow).
