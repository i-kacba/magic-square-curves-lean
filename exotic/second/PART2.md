# Second exotic track, part 2: the gap of Theorem F, curves over Q, and good reduction

Track `exotic2`, 2026-12-03, follow-up to [`REPORT.md`](REPORT.md) (Theorem F). New scripts are in
`exotic/second/scripts/`, outputs in `exotic/second/data/`. Notation as in `REPORT.md` §1:
- `X̃` is the minimal resolution of the surface `X_B` of a set `B` of 7, 8 or 9 cells, with `K` its
  canonical class (pull-back of `O(k − 6)`; `K = H` for `k = 7`);
- `δ(Y) = p_a(Y) − g(Y)` is the total δ-invariant of an irreducible curve `Y`;
- `K_A ⊆ Q(ζ₂₄)` is the field of Theorem F;
- `N(C)` is the relation group of a plane curve `C` and `κ_T` its obstruction constants
  (`search/low-degree`, Proposition C2).

## Outcome

1. **Theorem N: negative curves of genus ≤ 1 are finite in number.**
   - The bound: on the resolution of every seven-, eight- and nine-square surface, an irreducible curve
     of geometric genus `g` satisfies `δ(Y) ≥ K·Y − 4g + 4 − (3c₂ − K²)`. For seven squares this reads
     `δ(Y) ≥ K·Y − 4g − 220`.
   - Consequently a curve of genus ≤ 1 with `Y² < 0` has `K·Y < 448` (seven squares), `< 1280` (eight)
     or `< 3456` (nine). Miyaoka's Theorem 1.3 (ii) sharpens this (referee, `reviews/exotic-second-part2/`,
     and `surfaces/invariants/PART4.md`) to **`K·Y ≤ 331` in genus 0 and `≤ 335` in genus 1** on
     seven squares (955 / 959 on eight). Use these in every enumeration.
   - These curves are **finite in number** on every seven- and eight-square surface. For nine squares
     this is already known (Bruin–Thomas–Várilly-Alvarado).
   - Smooth curves of genus ≤ 1 on a seven-square surface have `K·Y ≤ 224`.
   - Status: written proof, **independently refereed** on all three resolutions, including the smooth
     bound (`reviews/ns-field/`, `reviews/exotic-second-part2/`, with `−2 − K·Y ≤ Y² ≤ −1`). The inputs
     are Miyaoka 2008, Theorem 1.3 (i), (ii) and Corollary 1.4, plus the Hodge index theorem.

   The possible infinitude of curves of genus ≤ 1 on a seven- or eight-square surface is thus confined
   to curves with `Y² ≥ 0`. These are singular, with `δ(Y) ≥ max(1 − g + K·Y/2, K·Y − 4g − 220)` on
   seven squares.
2. **Theorem F″: good reduction forces small fields, for 7, 8 and 9 squares.**
   - The resolved surfaces have smooth proper models over `Z[1/6]`, so Galois acts on their Néron–Severi
     groups through a finite extension of `Q` unramified outside 2 and 3.
   - Hence every curve `Y` with `h⁰(O(Y)) = 1` (in particular every curve with `Y² < 0`) on the
     resolution of any seven-, eight- or nine-square surface is defined over a number field unramified
     outside {2, 3}.
   - For a plane curve over `Q` whose lifts are such curves, every obstruction constant is `±2^a 3^b`.
   - For eight and nine squares this replaces the projection hypothesis of Corollary F3 of `REPORT.md`
     and needs no computation of the eight-line pieces.
   - Status: written proof, independently refereed (`reviews/exotic-second-part2/`).
3. **Test against the literature: no field ramified at 5.** Auel–Singer (arXiv:2609.09351v1, §4)
   describe divisor classes on the nine-square surface from lines on quartic del Pezzo projections as
   "defined over Q(i, √2, √3, √5)". Theorem F″ forbids √5 in the field of any negative component. I
   recomputed the line-preimages for **all 126 coordinate projections** (`as_lines_batch.sage`,
   `as_summary.py`; result in §1.4). This gives two corrections to their §4, both independently
   refereed by recomputation:
   - the line count is **1,144** geometric lines in 624 Galois orbits, not 1,148 (76 projections with
     one kept collinear triple and 22 with two, against their 77 and 21);
   - every component field is ramified only at 2 and 3, and the compositum is exactly `Q(ζ₂₄)`, so no
     component needs √5.
   This is a statement about the lines and the fields of the individual components. It says nothing
   about their 384 equivalence classes or about the field of the full nine-square `NS`, which stay
   separate questions.
4. **Theorems F′ and M: the gap of Theorem F.**
   - A curve with `h⁰(O(Y)) = 1` is defined over `K_A`. This includes some curves with `Y² ≥ 0`.
   - A curve of genus ≤ 1 not defined over `K_A` must move: `h⁰(O(Y)) ≥ 2`, `Y² ≥ 0`, and its
     conjugates over `K_A` are linearly equivalent to it.
   - If moreover `Y² = 0`, then `|Y|` is a base-point-free pencil defined over `K_A`, and `Y` is a fibre
     of the resulting fibration `X̃_A → P¹` over a point outside `P¹(K_A)`.
   - Status: written proof, independently refereed (`reviews/exotic-second-part2/`); (ii) with the distinct-conjugate clause of §1.2.
5. **Where the singularities of a curve with `Y² ≥ 0` sit (Proposition Δ).** Call a cell of `A` *free*
   for `C` when it occurs in no relation `T ∈ N(C)`.
   - A single-cell sign change lies in the stabiliser of `Y` iff the cell is free.
   - Over a smooth plane curve, the singular points of `Y` lie **only over** contacts of `C` with free
     cells. A contact with a free cell need not be singular: the local tests of §1.2b decide. In the
     `7h` pencil at `λ = 1/2` there is a smooth branch over a crossing with a free cell (referee's
     counterexample).
   - Over a singular plane curve, singular points of `C` contribute in addition.
   - Status: written proof, independently refereed with this wording.
6. **The census exception on `7h` is explained.**
   - The genus-one conic lift with `Y² = 0` is a **full, irreducible, four-nodal fibre** of one of the
     genus-5 fibrations of `surfaces/picard` (Proposition F1 there). That is the ruling fibration of the
     rank-4 quadric of the tangent cells `{(−1,0), (−1,1), (0,−1), (1,−1)}`, defined over `Q`.
   - It moves in a pencil: it spans a `P⁴`, so `h⁰(K − Y) = 2`, and Riemann–Roch gives
     `h⁰(O(Y)) ≥ 2`; the argument of Theorem M (iii), which needs only `Y² = 0` and irreducibility,
     gives exactly 2.
   - It is defined over `Q(i, √2) ⊂ K_{7h}`.
   - Every smooth full fibre has genus 5. The only other smooth plane member with lifted components of
     genus ≤ 1 is Carlson's conic (`λ = 2`). Above it the fibres are **reducible**: each fibre over a
     ruling line consists of four rational components over `Q(√3)` (32 in all over the two rulings).
   - No counterexample to "every curve of genus ≤ 1 is defined over `K_A`" exists among the special
     fibres of the 35–56 genus-5 fibrations of `surfaces/picard`: their components of genus ≤ 1 lie
     over lines and conics, which item 7 covers.
   - Status: computer algebra (exact) plus written proof; the last point relies on the census
     completeness used in item 7.
7. **Lines and smooth conics, without the negativity hypothesis.** Every curve of geometric genus ≤ 1
   on `X̃_A` whose plane image is a line or a smooth conic is defined over `K_A`.
   - This uses the completeness of the line census (refereed) and of the conic census (unrefereed).
   - It also uses the fields of all records:
     - the 13 census conics over quadratic fields (`conic_fields.sage`);
     - the census curves over `Q` (`REPORT.md` §2.4);
     - all 104 line lifts of genus ≤ 1 of `surfaces/invariants/lines.json`, cell lines included
       (`quadric_disc.py`).
   - Status: computer algebra on top of the census.
8. **The del Pezzo characters are quadric discriminants.** For all 78 four-sets `T` without a collinear
   triple, `c_T` equals the square class of `Π λ_c`, where `Σ λ_c l_c = 0` is the relation of the four
   cell forms. So `c_T` is exactly the field of the two rulings of the rank-4 quadric. This links the
   Galois structure of `REPORT.md` §2.1 with the fibration count of `surfaces/picard` (31, 32, 30, 31,
   29, 33, 33 and 32 fibrations over `Q`). Status: computer algebra (exact).
9. **The prize in lattice form (Proposition G).**
   - Let `C` be a plane curve over `Q` whose lift component `Y` has trivial obstruction. Then `e_T[Y]`
     is Galois-invariant for every even `T`, with or without `Y² < 0`.
   - On the "Galois-null" pieces (`NS_T ≠ 0` but no invariant vector; per configuration 7–13 pieces of
     size 2, 4–12 of size 4 and 0–2 K3 pieces), the two sheets of `C` must therefore be numerically
     equivalent.
   - **No configuration is excluded by the invariant lattice in every degree.** Every configuration has
     13–15 invariant del Pezzo pieces, and one of them alone can carry the whole negative part of the
     genus identity. The degenerate `Q`-curves of genus ≤ 1 satisfy every lattice condition. So lattice
     numerics alone cannot separate non-degenerate prize curves.
   - What remains is bounded enumeration over the band `−2 − K·Y ≤ Y² ≤ −1`. Theorem N gives the finite
     range for it: `K·Y ≤ 331` (genus 0) or `≤ 335` (genus 1), and
     `≤ 224` for smooth curves.
   - Status: written proof (Proposition G); the assessment is argued, not a theorem.
10. **New exotic idea (task 3).** I chose the good-reduction principle (item 2), because it is
    cheap, uniform in `k` and testable against a published claim. The first candidate, a
    theta-characteristic colouring for genus-one curves with `B = 0`, was killed: every configuration
    admits the colourings, so Lemma Θ excludes nothing by itself (`theta_colouring.py`).

**The refuted ratio lemma.** Nothing in `REPORT.md` or here uses the ratio lemma that was found false
on curves of positive genus. Lemma Θ works with the line bundles `L_c` and allows them to differ by
2-torsion. `negativity.py` treats rational normalisations only.

No new magic square was found.

## 1. Curves of genus ≤ 1 with `Y² ≥ 0`

### 1.1 Theorem N (bounds and finiteness for negative curves)

Write `c = 3c₂ − K²`:
- `c = 224` for 7 cells (`K² = 16`, `c₂ = 80`);
- `c = 640` for 8 cells (`128`, `256`);
- `c = 1728` for 9 cells (`576`, `768`).

**Theorem N.** Let `Y` be an irreducible curve of geometric genus `g` on `X̃`.
- (a) `Y² ≥ K·Y − 6g + 6 − 2c`, equivalently `δ(Y) ≥ K·Y − 4g + 4 − c`.
- (b) If `g ≤ 1` and `Y² < 0`, then `K·Y < 6g − 6 + 2c`: `K·Y < 448`, `1280`, `3456` for `k = 7, 8, 9`.
- (c) There are only finitely many irreducible curves of geometric genus ≤ 1 with `Y² < 0` on `X̃`.
- (d) For `k = 7`, a smooth curve of genus ≤ 1 has `K·Y ≤ 224`.

*Proof.*
- (a) `X̃` is smooth projective with `K` nef, so Theorem 1.3 (i) of Miyaoka (2008), quoted in
  `literature/MIYAOKA.md`, applies with `α = 1`:
  `½(Y² + 3K·Y − 6g + 6) − 2(K·Y − 3g + 3) + c ≥ 0`. Rearranging gives the first inequality.
  Substituting `Y² = 2g − 2 + 2δ − K·Y` gives the second.
- (b) Combine (a) with `Y² < 0`.
- (c) Write a class as `v = (e/K²)K + w` with `w ∈ K^⊥`. Since `K² > 0`, `K^⊥` is negative definite
  (Hodge index).
  - For `e = K·Y ∈ [1, 2c]` and `−2 − e ≤ v² < 0` (`p_a ≥ 0`), the norm `w² = v² − e²/K²` is bounded.
    So only finitely many classes occur.
  - Two distinct irreducible curves in the same class `v` would meet in `v² < 0`, which is impossible.
    So each such class contains at most one irreducible curve.
  - Curves with `K·Y = 0` are the finitely many node curves.
- (d) For `g = 1`, Corollary 1.4 of Miyaoka gives `K·Y ≤ 0 + √224·√224/2 + 112 = 224`. For `g = 0`,
  Remark A gives `K·Y = n − 2 ≤ c − 5 = 219` (`Y² = −n`). ∎

*Status: written proof, independently refereed (`reviews/exotic-second-part2/`) for seven, eight and nine
squares, including (d).*

Meaning for the classification:
- On seven and eight squares, the curves of genus ≤ 1 split into finitely many negative ones and
  possibly infinitely many with `Y² ≥ 0`.
- The latter are singular: `δ(Y) ≥ 1 − g + K·Y/2` by adjunction, and `δ(Y) ≥ K·Y − 4g − 220` by (a). For
  `K·Y > 448` the second bound is the stronger, so their singularities carry essentially the whole
  degree.
- The referee report on geometry part 2 lists the routes that do not give full finiteness. Theorem N
  adds a partial finiteness that none of those routes gives.

### 1.2 Theorems F′ and M

Let `K` be the field over which `NS(X̃ ⊗ Q̄)` is defined: `K_A` for seven cells (Theorem F), and a
field unramified outside {2, 3} in general (Theorem F″, §1.4).

**Theorem F′.** Every irreducible curve `Y` with `h⁰(O(Y)) = 1` is defined over `K`.

*Proof.* For `σ ∈ Gal(Q̄/K)`, `σY` is an effective divisor in the class of `Y`. `Pic = NS` because
`q = 0` and `NS` is torsion-free (`X̃` is simply connected). So `σY ∈ |Y| = {Y}`. ∎

A curve with `Y² < 0` has `h⁰ = 1`, so Theorem F is the special case.

**Theorem M.** Let `Y` be an irreducible curve of geometric genus ≤ 1 not defined over `K`.
- (i) `h⁰(O(Y)) ≥ 2`, `|Y|` has no fixed part, and `Y² ≥ 0`.
- (ii) Every conjugate `σY` (`σ ∈ Gal(Q̄/K)`) is linearly equivalent to `Y`, and some conjugate is
  distinct from `Y`. For a distinct conjugate `σY ≠ Y`, `Y·σY = Y² ≥ 0`: the curves are disjoint if
  `Y² = 0` and meet properly if `Y² > 0`; in the latter case `|Y|` moves with no fixed component but
  possibly with base points. The genus-≤1 members of `|Y|` form a finite Galois-stable set containing
  the orbit, so `[K(Y) : K]` is at most its size.
- (iii) If `Y² = 0`, then `h⁰(O(Y)) = 2` and `|Y|` is a base-point-free pencil defined over `K`. Its
  morphism `φ: X̃ → P¹` has connected fibres, and `Y = φ⁻¹(t)` with `t ∉ P¹(K)`. The general fibre has
  arithmetic genus `1 + K·Y/2 ≥ 2`.

*Proof.*
- (i) Theorem F′ gives `h⁰ ≥ 2`. A fixed part `F` would give `Y = M₀ + F` with `M₀` moving, which
  contradicts irreducibility. Two members of `|Y|` without a common component meet in `Y² ≥ 0` points.
- (ii) As in F′. The genus-≤1 members are finitely many: an infinite family would sweep out `X̃`,
  impossible on a surface of general type.
- (iii) With `Y² = 0` and no fixed part, `|Y|` is base-point free. Its image is a curve `Γ ⊂ Pⁿ`, and
  `Y` is the pull-back of a hyperplane, i.e. a sum of `deg Γ` fibres.
  - Since `Y` is irreducible and reduced, `deg Γ = 1` and `n = 1`.
  - Stein factorisation goes through a curve `B → P¹`; `q = 0` forces `B = P¹`, and irreducibility of
    `Y` forces degree 1.
  - `|Y|` descends to `K` because its class is Galois-invariant and `X̃(Q) ≠ ∅` (degenerate points). ∎

*Status: written proof, independently refereed (`reviews/exotic-second-part2/`), with the distinct-conjugate clause in (ii).*

**Consequence for the fibrations of `surfaces/picard`.** Every curve of genus ≤ 1 is a fibre component
or a multisection of each of the 35–56 genus-5 fibrations (Proposition F1 there). Fibre components of
genus ≤ 1 lie over lines (rank-3 pencils) and over conics tangent to four cell lines (rank-4 pencils).
By item 7 these are all defined over `K_A`. So a counterexample to "genus ≤ 1 ⇒ defined over `K_A`"
must be a moving curve that is a multisection of all of them.

### 1.2b Proposition Δ: where the singularities of a curve with `Y² ≥ 0` sit

Let `C` be a plane curve, `Y` a component of its lift to `X̃_A` with stabiliser `H_Y ⊂ G`, `r = rk H_Y`,
`d = deg C`. Call a cell `c ∈ A` **free** for `C` when `c` lies in no relation `T ∈ N(C)`, and let `f`
be the number of free cells.

**Proposition Δ.**
- (a) The sign change `e_c` lies in `H_Y` iff `c` is free.
- (b) Let `C` be smooth. At a kept triple point `C` meets at least two of the three lines
  transversally. Then every singular point of `Y` lies over a point where `C` meets a free cell. The
  converse fails: whether such a contact is singular on `Y` is decided by the local tests of
  `REPORT.md` §2.3, with "pairing element in `H_Y`" read as "the sign of the cell of higher order lies
  in `H_Y`". In the `7h` pencil at `λ = 1/2` the conic crosses `(1:1:−1)`, tangent to the non-free
  cell `(−1,0)` and transverse to the free cell `(0,1)`; the two local branches `(u, ±u²)` lie on
  different components, so each component is smooth there. Moreover `δ(Y) ≤ 2^{r−2} f d`.
- (c) For smooth `C` and genus ≤ 1, `Y² ≥ 0` forces `f ≥ 1` (`f ≥ 2` if `g = 0`) and `f ≤ r ≤ 3` (the
  relation space of dimension `6 − r` needs support at least `7 − r`). If `f = 1`, then `g = 1` and
  also `d ≤ 448/2^{r−1}`.

*Proof.*
- (a) `H_Y` is the annihilator of `N(C)` (Theorem C1 and Proposition C2 of `search/low-degree`), and
  `χ_T(e_c) = (−1)^{[c ∈ T]}`.
- (b) By (a) and the table of `REPORT.md` §2.3. In each row the contribution to `δ(Y)` is at most
  `2^{r−2}` times the local intersection number of `C` with the free cells, and those numbers add up to
  at most `f·d`.
- (c) `Y² ≥ 0` means `δ(Y) ≥ 1 − g + 2^{r−2} d`. Compare with (b) to get the lower bounds on `f`.
  - `dim N(C) = 6 − r`, and a space of even subsets of dimension `s` has support at least `s + 1`. So
    at least `7 − r` cells lie in some relation and at most `r` are free (`r ≤ 3` in genus ≤ 1).
  - If `f = 1`, Theorem N (a) gives `2^{r−1}d − 224 ≤ δ(Y) ≤ 2^{r−2}d`, so `d ≤ 448/2^{r−1}`. ∎

*Status: written proof, independently refereed with the corrected wording of (b).* So, over smooth plane
images, the singularities of a curve with `Y² ≥ 0` can only sit on the free cell lines, not on the
degenerate lines. The `7h` example has
`f = 3` free cells (`(−1,−1), (0,1), (1,0)`) and its four nodes lie over two crossing points of free
cells. For singular plane images, `δ(Y)` also gets contributions from singular points of `C` whose two
branches lift to the same component (an element `g_x ∈ G/H_Y` attached to each node `x` of `C` must be
trivial). That case is not bounded here.

### 1.3 The test case on `7h` (`case_7h.py`, exact)

The census curve is the conic `C₀: 49D² + 226DS − 450Dm + 49S² − 450Sm + 657m² = 0` on `7h`, with cells
`A = {(−1,−1), (−1,0), (−1,1), (0,−1), (0,1), (1,−1), (1,0)}`, `r = 3`, genus 1, and `Y² = 0` by
`negativity.py`.
- **The structure.**
  - Four cells are tangent: `T = {(−1,0), (−1,1), (0,−1), (1,−1)}`, with no collinear triple and
    quadric relation `2x² − y² − 2z² + w² = 0` (`λ = (2, −1, −2, 1)`).
  - `Πλ` is a square, so the two rulings, and the two genus-5 fibrations they define, are over `Q`. In
    agreement with item 8, `c_T = 1`.
  - `C₀` is the member `λ = 32/41` of the pencil of conics tangent to the lines of `T`. This is a
    dual-pencil parameter: above it lie four different fibres of each ruling fibration.
  - Its lift is irreducible over each ruling line, hence an **irreducible full fibre with four nodes**
    (two over each of the two crossing points). This confirms `Y² = 0` independently of
    `negativity.py`.
- **It moves.**
  - On `Y`, the four `T`-coordinates are multiples of linear forms in the parameter (rank 2). The three
    other coordinates are square roots of quadratics with three distinct odd parts, independent by
    Kummer theory.
  - So `Y` spans a `P⁴`, and `h⁰(K − Y) = 7 − 5 = 2`.
  - Riemann–Roch: `χ(O(Y)) = 8 + (0 − 8)/2 = 4`, so `h⁰(O(Y)) ≥ 2`. The proof of Theorem M (iii) uses
    only `Y² = 0` and irreducibility, so it gives `= 2`: `|Y|` is the fibration's pencil.
- **Its field.** `Q(i, √2) ⊂ K_{7h}`: the relation constants are 2, −2, −1 (census).
- **The other special fibres of that fibration.** The pencil has three degenerate members, at
  `λ = 0, 4/5, 1` (double lines, whose fibres lie over lines). Among the smooth members:
  - `λ = 2` is tangent to `(0,1)` and `(1,0)` as well, i.e. to six cell lines: Carlson's conic. Its
    lift has rank `r = 1`, so each fibre over a ruling line is **reducible**. It consists of four
    rational components over `Q(√3)`, which are Carlson's conics on `7h` (32 in all over the two
    rulings).
  - `λ = 32/41` is the census curve.
  - `λ = 9/5` (through the crossing point of `(0,1)` and `(1,0)`) has genus 3.

  No smooth member is tangent to `(−1,−1)`. Every smooth full fibre of the fibration has genus 5.
- **Conclusion.** The exception is a special fibre of a fibration defined over `Q`, of the kind
  Theorem M describes. It is defined over `K_{7h}`, so it is no counterexample.

### 1.4 Theorem F″ (good reduction) and the Auel–Singer test

**Lemma (smooth model).** For a set `B` of 7, 8 or 9 cells, `X̃_B` extends to a smooth proper scheme over
`Z[1/6]`.

*Proof.*
1. Every 3×3 minor of the grid vectors `(1, i, j)` lies in `{0, ±1, …, ±4}`. So for `p ≥ 5` the lines
   keep their incidences, and the triple and crossing points stay distinct.
2. Blow up `P²_{Z[1/6]}` along the triple-point sections. The divisor
   `D = Σ L̃_c + Σ E_p` is then a relative simple normal crossing divisor.
3. The normalisation in the function field is a `(Z/2)^{k−1}`-cover branched along `D` with independent
   inertia at every crossing (Lemma E1 of `surfaces/picard`, which holds verbatim in residue
   characteristic `≠ 2`). Locally it is `x² = u, y² = v`, so it is smooth over `Z[1/6]`. ∎

**Theorem F″.** The kernel of `Gal(Q̄/Q) → Aut NS(X̃_B ⊗ Q̄)` cuts out a finite extension `K_B/Q`
unramified outside {2, 3}. Every irreducible curve with `h⁰(O(Y)) = 1` on `X̃_B` is defined over
`K_B`. If a plane curve over `Q` has lift components of that kind, its obstruction constants lie in
`⟨−1, 2, 3⟩`.

*Proof.*
- By the lemma and smooth proper base change, the inertia at `p ≥ 5` acts trivially on
  `H²_ét(X̃_B ⊗ Q̄, Q_ℓ)` for `ℓ ≠ p`.
- `NS ⊗ Q_ℓ(−1)` embeds Galois-equivariantly in it, so inertia acts trivially on `NS`.
- Theorem F′ then gives the field of definition.
- The components of the lift are defined over `Q(√κ_n)` (Proposition C2). These fields are unramified
  outside {2, 3}, so `κ_n = ±2^a 3^b`. ∎

*Status: written proof, independently refereed (`reviews/exotic-second-part2/`).*
- For seven cells, Theorem F makes `K_B` explicit (`K_A`).
- For eight and nine cells the field is not computed. Only the ramification is controlled, which is
  all the obstruction statement needs.
- The statement holds for every degree and does not require the projections to be negative (compare
  Corollary F3 of `REPORT.md`).

**Test against Auel–Singer.** Their §4 projects `V` (nine squares) to 126 quartic del Pezzo surfaces
(five of the nine cells) and pulls back lines. They describe 384 new classes as "defined over
Q(i, √2, √3, √5)", with components of genus 5 (degree 8) or 17 (degree 16). Such components have
`Y² = 2g − 2 − 3·deg < 0` when smooth (`K_V = O(3)`), so Theorem F″ says no √5 can be needed.

`as_lines_test.sage` (orbit 1, `A² + B² + C² = 3M²`, `A² + D² − C² = M²`, over `Q̄`) and
`as_lines_batch.sage` (all 126 projections, Galois orbits of lines through the minimal associated
primes over `Q`) recompute every line and the ramification of every component field.
`as_lines_batch.sage` records, for each orbit:
- the primes ramified in the field `K` of the line;
- the primes at which some relation constant `κ` has odd valuation, i.e. where `K(√κ)/K` ramifies.

**Result** (`data/as_lines_summary.json`):
- All 126 projections were processed. In every one the number of lines found is the expected one:
  16 on a smooth quartic del Pezzo, 8 when two of the five cells' lines are concurrent with a third
  (one collinear triple, two nodes), and 4 with two collinear triples. There are 28, 76 and 22
  projections of the three kinds, which makes **1,144 lines in 624 Galois orbits**.
  - Nine projections needed a second random chart (seed 2) because the first chart missed lines meeting
    its excluded plane.
  - This corrects the count of Auel–Singer (Table 1, Proposition 4.3), 1,148, which comes from 77
    projections with two nodes and 21 with four instead of 76 and 22. The referee's independent census
    (`reviews/exotic-second-part2/check_del_pezzo.py`) reproduces 1,144 and the four-line discrepancy.
- The preimage components, with genus, degree in `P⁸` and self-intersection if smooth (`K_V = O(3)`):

  | lines | genus | degree | `Y²` if smooth |
  |---|---|---|---|
  | 288 | 0 | 2 | −8 |
  | 24 | 1 | 4 | −12 |
  | 400 | 5 | 8 | −16 |
  | 64 | 13 | 16 | −24 |
  | 368 | 17 | 16 | −16 |

- **The only primes involved are 2 and 3.** These are the primes ramified in the field of a line,
  together with the primes at which some relation constant has odd valuation, i.e. where the component
  field ramifies over the line field.
- So no component of any line-preimage needs `√5`, whether or not it is negative. The genus-5 and
  genus-17 components are exactly the types Auel–Singer describe.
- The compositum of all component fields is exactly `Q(ζ₂₄)`. Their "Q(i, √2, √3, √5)" is a sufficient
  field for the classes they discuss; for the components themselves √5 is not needed.
- Scope: this is a correction of the line count and a field computation for the components. Their 384
  distinct classes involve numerical equivalences, and the field of the full nine-square `NS` is a
  different question (it is `Q(ζ₂₄)` by `PART3.md` §3, a separate computation).

*Status: computer algebra (exact: minimal associated primes over `Q`, number-field factorisation).*

## 2. Curves over Q with trivial obstruction (the prize) in lattice form

**Proposition G.** Let `C` be a geometrically integral plane curve over `Q` and `Y` a component of its
lift to `X̃_A` that is defined over `Q`, i.e. every `κ_T`, `T ∈ N(C)`, is a square. Then:
- (a) `e_T[Y] ∈ (NS_T ⊗ Q)^{Gal_Q}` for every even `T ⊆ A`.
- (b) `e_T[Y] = 0` for `T ∉ N(C)`.
- (c) For non-empty `T ∈ N(C)`, `e_T[Y] = 2^{r−6} φ_T*δ_{C,T}`, where `δ_{C,T} = C⁺_T − C⁻_T` on the
  resolved double cover `W̃_T`. On a Galois-null piece this forces `δ_{C,T} = 0`: the two sheets of `C`
  in `W_T` are numerically equivalent.
  - The model: `W_T = X_A / ker χ_T` is the normal quotient. It is the double cover of the plane, blown
    up at the kept triple points, branched along the lines of `T` (and the exceptional curves over
    triple points carrying an odd number of them). It has `A₁` points over the branch crossings.
  - `W̃_T` is its minimal resolution, and `φ_T*` is the pull-back from the normal quotient.
  - The deck involution fixes the class of each exceptional curve. So `δ_{C,T}`, taken between the
    strict transforms of the sheets, is orthogonal to them.
- (d) In addition, with `μ_p` the multiplicity of `C` at the kept triple point `p`:

  `2^{7−2r} Y² = 2(d² − Σ_p μ_p²) + Σ_{T ∈ N(C), T ≠ ∅} δ_{C,T}²`.   (★★)

*Proof.*
- (a) `Y` is Galois-stable and Galois commutes with `G`, so each isotypic component is Galois-stable.
  This does not need `Y² < 0`; it refines Refinement F2 of `REPORT.md`, whose proof also works for any
  curve over `C`.
- (b) `e_T[Y] = 0` unless `χ_T` is trivial on the stabiliser of `Y`, which means `T ∈ N(C)`.
- (c) The formula is `e_T[Y] = (2^r/64) φ_T*δ_{C,T}` of `REPORT.md` §2.2.
- (d) The pieces are orthogonal, `(e_∅[Y])² = 2^{2r−6}(d² − Σ_p μ_p²)` (`REPORT.md` §3), and
  `(e_T[Y])² = 2^{2r−7} δ_{C,T}²` (pull-back multiplies the form by 32). ∎

*Status: written proof, independently refereed (`reviews/exotic-second-part2/`), with the finite quotient `W_T` and the nonempty relations as stated.*

The uniform identity, on the double cover `W̃_T` and its base with the branch crossings blown up, is
`δ_{C,T}² = 2C̄_T² − 4 (C⁺_T·C⁻_T)`. For smooth `C̄` the sheets meet only over the branch locus, with
`C⁺_T·C⁻_T = C̄_T·B_T/2`, which gives `δ_{C,T}² = 2C̄_T² − 2C̄_T·B_T` (Lemma L1 of `surfaces/picard`).

For singular `C̄`, the sheets can meet in additional points at singular points of `C̄`, **both off and on
the branch locus**. The referee's example: with `u² = x` and branch `x = 0`, the curve
`(x − y²)² = xy⁶` splits into `u² − y² ± uy³ = 0`, whose sheets meet to order 8 at the origin, while the
branch intersection downstairs is 4. So `C⁺_T·C⁻_T` must be computed locally. On a Galois-null piece the vanishing of `δ_{C,T}` is therefore a numerical condition on
the plane curve and its singularities relative to the lines of `T`.

**Galois-null pieces** (`galois_null.py`): even subsets `T` with `NS_T ≠ 0` and no invariant vector.

| configuration | `|T| = 2` null / all | `|T| = 4` null / all | K3 null / all |
|---|---|---|---|
| `7a` | 13 / 21 | 4 / 17 | 0 / 3 |
| `7b` | 10 / 19 | 7 / 21 | 1 / 4 |
| `7c` | 13 / 18 | 6 / 19 | 2 / 7 |
| `7d` | 8 / 16 | 11 / 25 | 0 / 5 |
| `7e` | 10 / 15 | 10 / 23 | 0 / 5 |
| `7f` | 9 / 15 | 8 / 23 | 0 / 7 |
| `7g` | 8 / 16 | 10 / 25 | 2 / 5 |
| `7h` | 7 / 11 | 12 / 27 | 0 / 5 |

**Why the lattice alone excludes no configuration in every degree.**
1. The degenerate curves of genus ≤ 1 defined over `Q` (lifts of `S = 0`, `D = 0`, `S ± D = 0`) satisfy
   every condition of Proposition G. So any lattice exclusion must separate non-degenerate classes from
   these, which only a degree-by-degree enumeration can do.
2. The invariant del Pezzo pieces are many: 13–15 per configuration, with `δ_L² = −2`.
   - Since `|δ_C·δ_L| ≤ 2·C̄·L̄ ≤ 2d`, a single invariant piece in `N(C)` can absorb up to `2d²` in (★★).
     That is the whole of `2(d² − Σμ²)`.
   - The signs at `C ∩ L` are Galois-invariant for `C` and `L` over `Q`, so nothing forces cancellation.
   - Of the 150 diagonals of the invariant four-sets, 60 are non-degenerate lines, so these pieces are
     not even spanned by degenerate curves.
3. Curves with `Y² ≥ 0` can satisfy (★★) with every non-trivial piece zero, by putting the deficit into
   `δ(Y)`. The lattice does not see `δ(Y)`.

I found no parity or discriminant-form argument that survives these three points. The integral
saturation of `NS` (in progress in `surfaces/picard`) could add congruences, which should be tested
there.

**What enumeration needs and what is missing.** `surfaces/picard/enumerate_invariant.py` (section G
there, not yet run at the time of writing; its input `inv_<name>.json` does not exist yet) enumerates
invariant classes of small degree with **smooth** numerics (`D² = −2 − d` or `−d`), which misses
singular curves. Theorem N makes the search finite for every negative curve, with:
- `K·Y ≤ 331` (genus 0) or `≤ 335` (genus 1), by Miyaoka 1.3 (ii), and the band
  `−2 − K·Y ≤ Y² ≤ −1`, for negative curves of geometric genus ≤ 1, singular ones included;
- `K·Y ≤ 224` and `Y² = 2g − 2 − K·Y` for smooth ones.

Proposition G adds, for the prize, `δ_{C,T} = 0` on the Galois-null pieces. Missing:
- the saturated integral lattice;
- the invariant Gram matrices.

Both are the Picard track's work and are not duplicated here.

## 3. The new exotic idea (task 3)

Ranked after `IDEAS.md`:
- (a) **Good reduction ⇒ unramified fields, uniformly in `k`** (§1.4): chance 5, value 4, cost 1.
  **Executed**, with an independent test against a published claim.
- (b) Theta-characteristic colouring for genus-one curves with `B = 0` and `d ≡ 2 mod 4`: **killed**.
  `theta_colouring.py` finds, for every configuration and every set of avoided kept triple points, a
  colouring of the cells by the four square-root classes that is injective on each avoided grid line.
  So Lemma Θ alone excludes nothing.
- (c) Rational points on the 32 genus-5 fibres through Bremner's point (4 lines through triple points
  and 28 four-tangent conics; the earlier squares attack proved genus 5): **not pursued**. Determining
  their points through the elliptic quotients `E_ef, E_eg, E_fg` repeats the six-square-plus-seventh-cell
  strategy of the MagicNumbers project in a different family. It has low prior value: Faltings gives
  finiteness, and the heuristics predict nothing new.

## Reproduce

All from the repository root. `.venv` is the project's Python; `sage` is Sage 10.10.

| script | what | time |
|---|---|---|
| `.venv/bin/python exotic/second/scripts/case_7h.py` | §1.3: the fibration, the span, the special fibres → `data/case_7h.json` | 10 s |
| `sage exotic/second/scripts/conic_fields.sage` | item 7: component fields of the 13 census conics over quadratic fields → `data/conic_fields.json` | 5 s |
| `sage exotic/second/scripts/as_lines_test.sage` | §1.4, orbit 1 of Auel–Singer → `data/as_lines_test.json` | 5 s |
| `sage exotic/second/scripts/as_lines_batch.sage 0 1 exotic/second/data/as_lines_all.jsonl` | §1.4, all 126 projections, seed 1 → `data/as_lines_all.jsonl` | 2 min |
| `sage exotic/second/scripts/as_lines_batch.sage 0 1 exotic/second/data/as_lines_seed2.jsonl 2 15,17,24,54,58,62,102,123,124` | the nine projections where the seed-1 chart missed lines → `data/as_lines_seed2.jsonl` | 20 s |
| `.venv/bin/python exotic/second/scripts/as_summary.py` | merges the runs, checks the line counts, reports primes → `data/as_lines_summary.json` | < 1 s |
| `.venv/bin/python exotic/second/scripts/galois_null.py` | §2 table → `data/galois_null.json` | < 1 s |
| `.venv/bin/python exotic/second/scripts/theta_colouring.py` | §3 (b) → `data/theta_colouring.json` | < 1 s |
| `.venv/bin/python exotic/second/scripts/quadric_disc.py` | item 8 (`c_T` = discriminant, 78/78) and item 7 for lines (104 line lifts of genus ≤ 1, cell lines included, all `κ ∈ Γ_A`) → `data/quadric_disc.json` | 2 s |

## Statements for Lean

Drafted in `exotic/second/lean/Part2.lean.draft` (generated by `scripts/lean_part2.py`; not compiled
here):
1. `negative_degree_bound` (`omega`): the arithmetic step of Theorem N (b) for seven squares. The
   finiteness (c) needs the Hodge index theorem and is not ready.
2. `disc_eq_char_*` (78 statements, `norm_num`): `c_T · Πλ_c = w²` with explicit `w` (item 8).
3. `fixed_of_unique_member`: the abstract core of Theorem F′, the analogue of `fixed_of_negative` in
   `NSField.lean.draft`.

## Next

1. **Run the invariant enumeration with the range of Theorem N** (`surfaces/picard`): `K·Y ≤ 224` for
   smooth classes and `≤ 331` / `≤ 335` (genus 0 / 1) for negative ones, plus `δ_{C,T} = 0` on the Galois-null pieces for prize
   classes. This would turn "no negative `Q`-curve of genus ≤ 1 with trivial obstruction" into a finite
   check on each surface.
2. **Moving curves of genus ≤ 1:** study the fibrations of `X̃_A` with fibre class `F`, `F² = 0`,
   beyond the rank-3/4 ones. By Theorem M every non-`K_A` curve with `Y² = 0` is a fibre of one.
   Fibration classes with `K·F = e` are finite for each `e` (same Hodge-index argument), so they can be
   enumerated in the lattice.
3. **Eight- and nine-square fields:** compute `K_B` explicitly from the eight-line pieces
   (`surfaces/picard/NINE.md`). Theorem F″ predicts a field unramified outside 6; the 8c piece already
   shows characters 1 and −1 only.
