# Curves of genus one on the nine-square surface: fourth chunk (wind-down)

Track `nine-genus1`, 2026-12-03. Continues `REPORT.md` (Part 1), `PART2.md`, `PART3.md`; notation as there.
This round was cut to three things by the wind-down: the cross-check of the undecided pairs (section 3), the
contact-bound analysis on paper (section 1), and the state for resumption (section 5). The systematic support
batches were **not** run; only bookkeeping (exhaustive enumerations of integer vectors, a few minutes) was done.

Status labels: `written proof, independently refereed`; `written proof, unrefereed`;
`computer algebra / numerics only`; `conditional`; `open`.

## 0. Outcome

1. **The classification is not complete in any degree `d ≥ 6`; the first undecided degree is 6** (`open`). Degrees
   `≤ 5` rest on work outside this track that I did not recheck (section 5.1). In degree 6 the problem is much
   larger than the tables of pairs `(d, S1)` suggested: **2137 classes of multiplicity vectors** (14130 vectors)
   satisfy every unconditional condition of Parts 1 to 3, 1745 of them also the parity condition (at most four
   odd multiplicities, refereed) and the genus bound; on 1126 of these no known form other than `ω₄` gives any
   constraint (section 2). In degree 7: 4965, 3955 and 2618.
2. **Cross-check of the undecided pairs** (`computer algebra / numerics only`, exhaustive integer search):
   of the 31 pairs with `d ≥ 6` left undecided in Part 3, **29 have no admissible integer vector and 2 have one**
   (`(7, 17)` and `(15, 32)`). Nine of the 29 are exactly the pairs excluded by the relaxed Bezout step of Part 2;
   the other 20 die by integrality of `S2` or by Bezout on integer vectors. So 2138 of the 2167 pairs carry an
   admissible vector; every degree from 6 to 152 still does (section 3).
3. **Contact bound** (`written proof, unrefereed`, on top of the refereed inequality `K·C ≤ 4g − 4 + N₁`).
   For a curve `Y` of genus `g` on the hourglass resolution, not exceptional and not over the conic `Γ₋`, with
   `k = K·Y = n₇d/2`, `N_n` the number of its places on the 24 node curves, and `e`, `e'` its intersection numbers
   with the two colour classes of the 32 conics over `Γ₋` (`e` = the 16 contracted ones):

       e + e' = 4k ,        k − N_n + 4 − 4g  ≤  e, e'  ≤  3k + N_n − 4 + 4g .

   Both bounds are attained by the 48 conics over the coincidence lines. In the normalisation of Part 3 this is
   `e ≤ c·n₇d` with `c = 3/2 + (m_A + m_{B1})/(2d) ≤ 2`, strictly below 2 as soon as `Γ` meets the centre line
   outside `A1, A2, B1`. In the normalisation of the hourglass report (`e ≤ c(δ₁ + δ₂)`) plain Bezout with `Γ₋`
   already gives `c = 4/3 < 2`: **that report's "missing input 1" is available**, and the bidegree of every
   curve is bounded by its degree, `δ₁ + δ₂ ≤ 3K·Y`.
4. **But a contact bound does not finish either classification; my sentence in Part 3 (2.3 and Next 3) claiming
   so was wrong.** It bounds the bidegree by the degree, not the degree. On the hourglass the degree is bounded
   only for negative curves (`K·Y ≤ 447`, hence `δ₁ + δ₂ ≤ 1341`: an explicit finite range, far too large for the
   graph census); on nine squares the degree is bounded anyway (`d ≤ 152`). No Miyaoka-type inequality, with or
   without boundary, improves the upper bound: each bounds the contacts from **below** (section 1.4).
5. **Part 3 is refereed** (`reviews/nine-genus-one-part3/REPORT.md`: Theorems 1.1, 1.2, the lifts, Corollary 2.1
   and the degree relation confirmed) **and corrected in place** (section 4): the grouping of vectors into
   classes had used a permutation that is not a symmetry of the configuration (the counts of classes change; no
   theorem is affected); the multiplicity column of the table in 2.1 was wrong at the type B points; the bound
   `e ≤ 2n₇d` holds only off `Γ₋`; the count of pairs is 2138. The referee and I found the first, second and fourth
   independently, with the same numbers.

No new magic square was found. No job is running.

## 1. Contacts with the conics over `Γ₋` on the hourglass (task 1, on paper)

Notation. `S` = minimal resolution of the hourglass surface `X_hg ⊂ ℙ⁶` (cells `(1,−1), (−1,1)` released),
`K = K_S` = hyperplane class, `π : S → ℙ²`, `π^*(line) = 2K`. `X' = (H₁ × H₂)/G` is the product-quotient model,
`f : S → X'` contracts the 24 node curves (over `A1, A2, B1`) and the 16 curves `F = ΣF_i` of square `−4`;
`K = f^*K_{X'} − F/2`. Over the conic `Γ₋ : 4(S² + SD + D²) = 3m²` lie 32 smooth conics, forming a connected
bipartite graph with colour classes `F` and `F'` (16 each); the sign change of any of the six cells tangent to
`Γ₋` exchanges the classes (`reviews/surfaces-invariants-part3/REPORT.md`, section 3). For an integral curve
`Y ⊂ S`, not exceptional, of geometric genus `g`, with plane image `Γ` of degree `d`:

    k = K·Y = n₇d/2,   e = F·Y,   e' = F'·Y,   δ_i = ν^*F_i·Y  (degrees of the two projections, counted on Y),
    N_n = number of places of the normalisation on the node curves,   N_q, N_q' = places on F, on F'.

Part 3, 2.2: `δ₁ + δ₂ = k + e/2`, and `N_n ≤ Y·(node curves) = (n₇/2)(m_{A1} + m_{A2} + m_{B1}) =: ν ≤ k`.

**1.1 Lemma (Bezout with `Γ₋`).** If `Y` does not lie over `Γ₋`, then `e + e' = 4k`.
*Proof.* `Γ₋` is not a branch curve and passes through none of `A1, A2, B1`, so `π^*Γ₋ = F + F'` as divisors, and
`π^*Γ₋ ∼ 4K`. (Check: `(F + F')·K = 32·2 = 4K²`. On one of the 32 conics the formula `π^*Γ₋·Y = 8 = −4 + 12` holds
with the self-intersection included, which is the example of Part 3, 2.2.) ∎ `written proof, unrefereed`.

**Corollary 1.1.** `e ≤ 4k`, so `δ₁ + δ₂ = k + e/2 ≤ 3k`, and `e ≤ (4/3)(δ₁ + δ₂)`: the constant asked for in
`seven/hourglass/REPORT.md`, 2.4, route 1, is `c = 4/3`. With `K·Y ≤ 447` (genus 1), `≤ 441` (genus 0) for negative
curves (`exotic/second/PART2.md`, Theorem N): **every curve of genus ≤ 1 with `Y² < 0` on the hourglass resolution
has `δ₁ + δ₂ ≤ 1341`.** (`written proof, unrefereed`; the census of that report covers only curves whose image in
`ℙ¹ × ℙ¹` is a fibre or a graph, so this is a finite statement, not a classification.)

**1.2 Proposition (the refereed inequality read backwards).** For `Y` as above, not over `Γ₋`:

    k − N_n + 4 − 4g  ≤  e  ≤  3k + N_n − 4 + 4g ,      and the same for e'.

*Proof.* The refereed form of the inequality is `k ≤ 4g − 4 + Σ_Q 2(1 − 1/e_Q) − e/2`, the sum over the places `Q`
over the 40 singular points of `X'`, with `e_Q ∈ {1, 2}` at nodes and `e_Q ∈ {1, 2, 4}` at quarter points, and
every place over a quarter point contributes at least 1 to `e`. So `k ≤ 4g − 4 + N_n + (3/2)N_q − e/2` and
`N_q ≤ e`, which gives the lower bound for `e`. Let `σ` be the sign change of a cell tangent to `Γ₋`: an
automorphism of `S` preserving `K` and the set of node curves and exchanging `F` and `F'`. The lower bound for
`σ(Y)` is the lower bound for `e' = F·σ(Y)`. With 1.1, `e = 4k − e'` gives the upper bounds. ∎
`written proof, unrefereed` (inputs refereed).

In plane terms (`k = n₇d/2`, `N_n ≤ ν`):

    (n₇/2)(d − m_A − m_{B1}) + 4 − 4g  ≤  e  ≤  (n₇/2)(3d + m_A + m_{B1}) − 4 + 4g ,
    (3k − ν)/2 + 2 − 2g  ≤  δ₁ + δ₂  ≤  (5k + ν)/2 − 2 + 2g .

`d − m_A − m_{B1}` is the intersection number of `Γ` with the centre line outside the three points that carry the
nodes. Checks: a conic over `S = 0` (genus 0, `k = 2`, `ν = N_n = 2`) gives `4 ≤ e ≤ 4`, and indeed `e = e' = 4`
(the line meets `Γ₋` in two points, four places over each, two of each colour): **both bounds are sharp**, so no
inequality linear in `(k, N_n, g)` improves them. A component over the centre line (`k = 2`, `N_n = 6`, `e = 4`)
satisfies `0 ≤ 4 ≤ 8`.

Remark (finer local form, `written proof, unrefereed`, not needed above). A place over a quarter point lifts to
a branch of multiplicity `μ_Q` at the fixed point of `ℂ²`; its contribution to `e` is `4μ_Q/e_Q`, so its net
contribution to the right-hand side is `2 − 2(1 + μ_Q)/e_Q`: 1 for a transversal invariant branch
(`e_Q = 4, μ_Q = 1`), `1/2` for `(4, 2)`, and `≤ 0` otherwise. Hence `k ≤ 4g − 4 + N_n^{ram} + N^{(4,1)} + ½N^{(4,2)}`:
only ramified node places and transversal passages through the contracted curves pay for degree.

**1.3 The surviving region of `(δ₁, δ₂, e)`.** With the same proof applied to one projection at a time
(`16 d_i ≤ 2g(B) − 2` for the lift `B`; `written proof, unrefereed`): `δ_i ≤ 2g − 2 + w`, `w = Σ_Q (1 − 1/e_Q) ≤
N_n/2 + 3e/4`. Together:

    δ₁ + δ₂ = k + e/2 ,     k − N_n + 4 − 4g ≤ e ≤ 3k + N_n − 4 + 4g ,
    k − N_n/2 − e/4 + 2 − 2g  ≤  δ_i  ≤  2g − 2 + N_n/2 + 3e/4      (i = 1, 2).

For `g = 1`: `k − N_n ≤ e ≤ 3k + N_n`, `|δ₁ − δ₂| ≤ e − k + N_n`. For `g = 0` the interval for `e` is shorter by 4 at
each end. For given `(k, N_n)` this is a finite list, of size about `(k + N_n)²`: e.g. for the image of a curve of
`V` over a sextic with `n₇ = 8`: `k = 24`, `24 − N_n ≤ e ≤ 72 + N_n`. It is a bounded region, not a short list, and
it contains the point `e = 2k`, `δ₁ + δ₂ = 2k` in every degree: that is where a curve lands whenever its
stabiliser contains a sign change `σ` exchanging the colours (then `e = F·Y = F·σ(Y) = e'`, so `e = e' = 2k`). So the inequalities have content only for curves whose stabiliser
preserves the colours: for those, both colours occur among the points of `Γ ∩ Γ₋`, each with total multiplicity at
least `(d − m_A − m_{B1})/2 + (4 − 4g)/n₇`.

**1.4 Which Miyaoka-type statement would do more.** None that I can find, for a structural reason.

- *Orbifold Miyaoka–Yau for `(X', αΓ')`* equals Miyaoka's Theorem 1.3 (i) with Remark G applied on the smooth
  surface `H₁ × H₂` (`K² = 512`, `c₂ = 256`) to the full preimage of the image `Γ'` of `Y`, divided by 16. With
  `κ = K_{X'}·Γ' = k + e/2`, `t = 2g − 2 + w` and `Γ'² = Y² + ¼Σ(F_i·Y)² + ½Σ(E_j·Y)²` it reads

      (α²/2)(Γ'² + 3κ − 3t) − 2α(κ − 3t/2) + 16 ≥ 0      (0 ≤ α ≤ 1).

  (`written proof, unrefereed`; hypotheses of Theorem 1.3 (i) and Remark G as in `literature/MIYAOKA.md`.)
  The product structure already gives `κ ≤ 2t`; in the remaining range `3t/2 < κ ≤ 2t` the inequality is a lower
  bound for `Γ'²`, i.e. for the singularities of the curve. Contacts enter through `t` and through `Γ'²`, both
  with the sign that makes the inequality easier. Theorem 1.1 on `H₁ × H₂` gives `K·B ≤ 6(g(B) − 1) + 512`, weaker
  than the product bound `K·B ≤ 4(g(B) − 1)`.
- *Logarithmic versions with the contracted curves in the boundary*: the log canonical model of `(S, F + nodes)`
  is `X'` with its orbifold structure (`K + ½F = f^*K_{X'}`), so this is the previous item. Putting `F'` in the
  boundary instead is the twin structure used in 1.2. Putting `F + F' = π^*Γ₋` in the boundary would bound the
  number of distinct places over `Γ₋` from below (heuristically by about `3k`, out of `4k`), without separating
  the colours; I have not found a published statement with a curve of genus `g` and a normal-crossing boundary
  in the form needed, so this is `conditional` and in any case not an upper bound.
- All of these are inequalities `(positive class)·Y ≤ const·(orbifold Euler characteristic of Y)`: every contact
  raises the right-hand side. An upper bound for `e` can only come, as in 1.2, from a lower bound for the
  complementary contact `e'`, and that one is sharp.

**1.5 The mirror hourglass, and jointly.** For a curve `E` of genus 1 on `W` with stabiliser `H` (`|H| = n`), the
images `Y₁, Y₂` on the two hourglass resolutions have genus `≤ 1`, `n_i = n/|H ∩ ⟨signs of the released cells⟩|`,
and 1.2 holds on both, with `(Γ₋, B1)` on the first and `(Γ₊ : 4(S² − SD + D²) = 3m², B2)` on the second. The two
statements involve different conics and different node sets and do not interact; with (T7) `m_A ≤ m_B` and the
other conditions of Part 3 they exclude no multiplicity vector, because for every vector the choice
`e_i = e_i' = n_i d` is allowed. **So the explicit finite list asked for exists (the region of 1.3 for each of the
admissible `(d, m)` with `d ≤ 152`), and the obstruction to shortening it is explicit: sharpness of 1.2 on known
curves, and the colour-mixing cone.** What would finish the hourglass classification is not a contact bound but
a degree bound for curves with `Y² ≥ 0` (`open`; `exotic/second/PART2.md`).

## 2. The size of the problem by classes of vectors (bookkeeping for task 2)

`scripts/survivors4.py D` lists **all** integer vectors `m = (A1, A2, B1, B2, O1, O2, O3, O4)` satisfying the
unconditional conditions of Part 3, 1.3 in degree `D`, up to the dihedral group of the grid (order 8, generated by
`x₁ ↦ −x₁`: `B1 ↔ B2, O1 ↔ O2`, and `x₁ ↔ x₂`: `A1 ↔ A2, O1 ↔ O3, O2 ↔ O4`). Two further necessary conditions
hold: **at most four `m_P` are odd** (`written proof, independently refereed`:
`reviews/differentials/REPORT.md`, section 5; also Part 1, section 8: every branch of `Γ` at a triple point has
multiplicity 1, ramified, or 2, and there are at most four ramified branches), and
`Σ m_P(m_P − 1)/2 ≤ (d − 1)(d − 2)/2`. ("local" below. Not imposed: if the normalisation of `Γ` has genus 1, then
`d` and all `m_P` are even, same reference.) The counts are `computer algebra / numerics only` (exhaustive).

| `d` | classes (vectors) | with the local conditions | range of `S1` |
|---|---|---|---|
| 6 | 2137 (14130) | 1745 | 2 to 14 |
| 7 | 4965 (34105) | 3955 | 3 to 17 |

Smallest classes: `(6, 2)`: one class, `{B2, O4}`. `(6, 3)`: 10 classes. `(6, 4)`: 32. `(7, 3)`: 6 classes
(`{B2,O2,O4}`, `{B2,O2,O3}`, `{B1,B2,O4}`, `{A2,B2,O4}`, `{A2,B2,O2}`, `{A2,B1,B2}`; the same six occur in degree 6).
`(7, 4)`: 28.

`scripts/formtable.py` collects the 1648 known order vectors (degrees 3 to 9, all characters, from
`data/polevec_*.json`, `ω₃`, `τ`) and decides for a pair `(d, m)` and a form with twist `−jh` and orders `o_P`,
with `s = jd + Σ o_P m_P`: **V** (`s > 0`: the form vanishes on the curve), **K** (`j = 0` and `o_P = 0` wherever
`m_P > 0`: constant multiple of `dz^m`), **D** (`s = 0` otherwise: a rational function with prescribed divisor on
the exceptional curves, not a constant). Classes with the local conditions, by available constraints
(`ω₄` not counted; twisted forms of degree `≥ 7` not counted as independent of `τ`):

| `d` | two V | one V and a K | one V | K only | only `ω₄` |
|---|---|---|---|---|---|
| 6 | 131 | 34 | 422 | 32 | 1126 |
| 7 | 252 | 53 | 992 | 40 | 2618 |

A class can be attacked by one resultant only in the first two columns (two vanishing forms: common leaves, as
in Part 3, Theorem 1.1; one vanishing form and one constant: as in Theorem 3.1 of Part 2 and Theorem 1.2 of
Part 3). **About two thirds of the classes in degrees 6 and 7 are untouched by every form found so far**; the
tables of pairs `(d, S1)` of Parts 1 to 3 did not show this. For the 65 supports up to symmetry,
`python3 scripts/formtable.py` prints the forms regular on each: supports containing a type B point together
with other points have, with few exceptions, no vanishing form and only `ω₄` as constant.

The smallest classes, precisely (all with `τ` vanishing):
- `{B2, O4}`, `d = 6`, and `{B2, O2, O4}`, `d = 6, 7`: one K-form exists, the form of degree 6 in the trivial
  character with orders `0` over `B2, O2, O4` and `−2` over the other five points (one-dimensional space modulo
  `p`). Its exact numerator has not been computed. One resultant `Res_a(G, X(log(ρ²/ω₄³)))` would decide both.
- The other five classes with `S1 = 3` have no K-form. Their only route is a second vanishing form that is not a
  multiple of `τ`, among the twisted forms of degrees 8 and 9 (numerators not computed, primitivity unknown).

## 3. The undecided pairs of Part 3 (task 3)

The referee of Part 3 settled the same question independently, with the same answer
(`reviews/nine-genus-one-part3/REPORT.md`, section 4, `check_survivors.py`); cite that review. My computation:
`scripts/undecided.py` (exact; a few seconds). Miyaoka's forms decrease in `S2 = Σ m_P²`, so for each pair there
is a largest admissible integer `S2`; the script searches all integer vectors with that bound, sum `S1`, all
eleven line sums `≤ d` and the other unconditional conditions, by depth-first search with exact pruning.

| | pairs |
|---|---|
| undecided in Part 3 (`d ≥ 6`) | 31 |
| no admissible integer vector | 29 |
| ... of these, excluded already by the relaxed Bezout step of Part 2 (six of them by `2S1 ≤ 5d` alone) | 9: `(6,16), (6,17), (7,18), (7,19), (8,21), (9,23), (10,25), (12,28), (14,31)` |
| ... excluded only by integrality | 20: `(6,15), (9,22), (11,26), (19,38), (22,42), (26,47), (31,53), (37,60), (44,68), (45,69), (57,82), (58,83), (59,84), (97,122), (98,123), (99,124), (117,141), (118,142), (131,154), (143,165)` |
| with an admissible vector | 2: `(7,17)`: `3 0 2 2 2 2 3 3`; `(15,32)`: `4 3 4 4 5 4 4 4` |

"Integrality": in 17 of the 20 the smallest integer value of `Σ m_P²` for the given sum already exceeds the
Miyaoka bound (the real relaxation `S2 = S1²/8` is not attained by integers); in `(6,15)`, `(9,22)`, `(11,26)` the
bound on `S2` together with the line sums and the other conditions does it. The five undecided pairs with `d ≤ 5` have no vector either. The exhaustive
lists of section 2 agree for `d = 6, 7`. **Corrected count: 2138 of the 2167 pairs with `d ≥ 6` carry an
admissible vector; all 147 degrees keep one.**

## 4. Corrections to Part 3 (applied in `PART3.md`, each marked "corrected")

1. **1.3, classes of vectors.** `survivors3.py` grouped vectors by the permutation `B1 ↔ B2, O1 ↔ O2, O3 ↔ O4`,
   which is not a symmetry (it maps the line `{O2, O4, B1}` to `{O1, O3, B2}`, not a line). The survival of
   pairs is unaffected (it is decided vector by vector). The numbers of classes change: `(6,2)`: 1 (not 2);
   `(6,3)`: 10 (not 14); `(7,3)`: 6 (not 9); `(6,4)`: 32 (not 49); `(7,4)`: 28 (not 43); the referee's table agrees.
   The script `survivors3.py` is unchanged (its function `unconditional` is correct and is used by
   `survivors4.py`); its printed class lists are superseded by `survivors4.py`.
2. **1.3, pairs.** 2138 pairs carry a vector, 29 do not (section 3).
3. **2.1, last column.** `lift_graphs.py` computes the multiplicity at a type B point from two proportional
   linear forms, so it prints the intersection number with the centre line instead. Correct incidences
   (multiplicity 1): `S = 0`: `A2, O3, O4`; `D = 0`: `A1, O1, O2`; `S + D = 0`: `B1`; `Γ₋`: none; `C_A^±`: `A1, A2`;
   `C_B^±`: `A2, B1`; `C_C^±`: `A1, B1`. The script is unchanged (the genera and `(b, r)` do not use the helper);
   its last output column is to be disregarded at `B1, B2`.
4. **2.2.** `0 ≤ e ≤ 2n₇d` holds for `Γ ≠ Γ₋` only (Lemma 1.1 here); the pullbacks of the fibres include the node
   curves; `B2` is a smooth point on the grid.
5. **2.3 and Next 3.** "Any inequality `e ≤ c·n₇d` with `c < 2` … would finish both classifications" was wrong; see
   Outcome 4 and section 1.
6. **3.3.** The statement is about one degree estimate with full pole allowances, not about every form; reworded.
7. **Next 2.** A form with restricted degree 0 is a constant only when its orders are 0 on the support (K above).
   Theorems 3.1 (Part 2) and 1.2 (Part 3) use forms of that kind and are not affected.

## 5. State for resumption

**5.1 The open problem, exactly.** Classify the curves of geometric genus 1 on `W`; known: the 16 over the
centre line. Proven constraints on any other one (plane image `Γ`, degree `d`, multiplicities `m_P`):
- `d ≤ 152` (`written proof, independently refereed`, `reviews/genus-one-degree-bound`);
- `d ≥ 6`, on these grounds: lines by the refereed line census (only the centre line); degrees 2, 3 by the
  branch census of the earlier attack (`prior/heights/REPORT.md`, unrefereed); degrees 4, 5 by Carlson's
  repository (G1-Q4, G1-Q5; Gröbner bases in an online Magma calculator, not rechecked:
  `computer algebra / numerics only`, by a third party). **So "complete for `d ≤ 5`" has that mixed status, and
  `d₀ = 6` is the first undecided degree;**
- Miyaoka's three forms; Bezout on eleven lines; `m_A ≤ m_B`; `m_B ≥ 1` or `2m_O ≥ d`; Theorems 1.1, 1.2 of
  Part 3; at most four odd `m_P` (all refereed);
- surviving: 2138 pairs `(d, S1)`, every `d` from 6 to 152; in degree 6: 1745 classes, in degree 7: 3955
  (`data/survivors4_d6.json`, `data/survivors4_d7.json`: one record per class with its V- and K-forms).

**5.2 Tools that exist.**
- Engine for twisted symmetric differentials with orders along `E`: `scripts/symdiff.py` (`modular_kernel`,
  `exact_kernel` by CRT), `scan.py`, `polevec.py` (order vectors, degrees 4 to 9), `lowq.py`.
- Explicit numerators over `ℚ`: `ω₄`, `τ`, `ω₃` (`data/explicit_forms.json`); `σ₄`, `ρ₆` (`lowq_forms.json`);
  `β₁`, `α₁`, `ο₁₂` (`h4_forms.json`); seven forms of degrees 4, 5 in other characters, among them `γ₁`
  (`more_forms.json`).
- Resultant scripts: `g1e_resultant.py A` (V = `τ`, K = `ω₃`), `support_resultants.py` (V = `τ`, K = `γ₁`),
  `pair_resultants.py` (two V). Each run is 1 to 4 minutes.
- Bookkeeping: `formtable.py` (all order vectors, statuses V/K/D), `survivors4.py D` (classes), `undecided.py`.

**5.3 Half-done.** Nothing is running and no batch was started. Not done from this round's brief: the support
batches (task 2). The plan below replaces "255 supports": the supports are too coarse (most carry no vanishing
form); the unit of work is a class `(d, m)` with a pair of constraints. Left open by the referee of Part 3
(its section "On resumption"), and not done here either: the joint census of pairs with the parity and local
branch conditions imposed together (section 2 does it for `d = 6, 7` only; the referee quotes 2125 pairs for the
four-odd relaxation alone); the realisation of any surviving vector by a plane curve; the exact dimension in
characteristic zero of the conic-pole space with twist `−h` (between 152 and 155) and the orders of the
individual conic-pole forms along the exceptional curves; the lattice enumeration; the curves on the hourglass
with both projection degrees at least 2.

**5.4 Next steps, ranked.**
1. **The K-form of degree 6 with orders 0 over `B2, O2, O4`**: `exact_kernel(6, 0, [], mu_by_line=…)` with the
   order vector `(−2, −2, −2, 0, −2, 0, −2, 0)` (order `A1 A2 B1 B2 O1 O2 O3 O4`), then `Res_a(G, X(log Φ))` with
   `Φ = ρ²/ω₄³` in the pattern of `support_resultants.py`. Decides `(6, 2)` and one class of `(6, 3)` and `(7, 3)`,
   and every curve with `τ` vanishing and support in `{B2, O2, O4}` in all degrees. Expected: minutes for the
   kernel, minutes to an hour for the resultant (the moving part has higher degree than `γ₁`'s).
2. **Primitive twisted forms of degrees 8 and 9**: decide which of the order vectors of
   `data/polevec_m8_n-1.json`, `polevec_m9_n-1.json` are not multiples of `τ` (dimension count against
   `τ·H⁰(degree 4, 5)` per character, then exact numerators). They are the only source of a second vanishing form
   for the other five classes with `S1 = 3`. Remote batches of at most 30 minutes, one character orbit each.
3. **The 131 + 34 classes of degree 6 with two constraints**: for each pair of forms occurring
   (`data/survivors4_d6.json`), one resultant; the pairs repeat, so this is a few dozen resultants, resumable by
   pair. This cannot complete degree 6 (1126 classes have no constraint), but it measures how far forms of degree
   `≤ 9` reach.
4. **A different tool for the classes with only `ω₄`** is needed before any degree can be completed: either
   forms of higher degree with small poles (scan in degree 10 exists modulo `p`; pole sums grow), or the direct
   route in low degree: the local conditions of Part 1, section 8 turn a class `(d, m)` into a finite list of
   contact patterns on the nine lines, each a polynomial system for a rational (or elliptic) plane curve, as in
   Carlson's quintic lists. Degree 6 by that route is a large but finite job; I have not sized it.
5. **Lattice enumeration** (Part 3, section 4) for the smallest classes, when a basis of `NS(W)` is available.
6. **The joint census for all degrees** with the parity conditions (at most four odd `m_P`; all even and `d` even
   when the plane curve has genus 1): `survivors4.py` is exhaustive and feasible for `d ≤ 8` or so; beyond that
   it needs the minimal-`S2` argument of `undecided.py` extended by the parity pattern.
7. Orders along the exceptional curves of the 344 conic-pole forms on the hourglass (referee's item 3): the only
   place where a vanishing argument for the hourglass itself could still come from.
8. Have section 1 of this file refereed (it is short); Part 1, section 8 beyond the parity bound is still
   unrefereed.

**5.5 How to rerun** (from the repository root; a few minutes in all; pure Python, no Sage):

    python3 nine/genus-one/scripts/formtable.py              # order vectors, forms by support
    python3 nine/genus-one/scripts/survivors4.py 6 7         # classes of vectors, with constraints
    python3 nine/genus-one/scripts/undecided.py              # section 3

## 6. Statements for Lean

1. Section 3: for each of the 29 pairs, non-existence of an integer vector (finite, `decide`-style after the
   bound `m_P ≤ d`); for 17 of them the one-line reason `min Σ m_P² > S2max(d, S1)`.
2. Section 4.1: the permutation `(B1 B2)(O1 O2)(O3 O4)` does not preserve the set of eleven lines; the group
   generated by the two stated permutations does and has order 8.
3. Lemma 1.1 and Proposition 1.2 as arithmetic consequences of named inputs (`π^*Γ₋ = F + F' ∼ 4K`; the refereed
   inequality; the colour-exchanging automorphism): linear arithmetic only.
4. The counts of section 2 (enumeration; too large for `decide`, suitable for a verified checker).

Nothing is formalised in this chunk.
