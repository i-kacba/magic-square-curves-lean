# Finite-field census of rational curves on the seven-, eight- and nine-square surfaces

Refereed: `reviews/ff-census/REPORT.md` (confirmed with stated caveats, applied below). Follow-up work:
`PART2.md`.

Track `ff-census` (Stage III). Status labels as in the repository README. Method credit: the census
with Hensel lifting follows the owner's earlier cube attack (paused, Dec 2026), previously
unpublished; see `prior/cubes/` for its public summary. The code and text here are new.

## Outcome

1. **Reduction lemma (Theorems R and R').** A non-degenerate rational curve on `X_A` over a number field
   with a degree-one prime above `p >= 5` that has a *good chart* at `p` reduces, after removing base
   points, to a member of the finite-field census of root degree at most its own. If it has *good
   reduction* at `p` (integral, non-degenerate special fibre), it reduces to a base-point-free,
   birational census member of the same root degree, of which it is a `p`-adic lift. Status: written proof, independently refereed (`reviews/ff-census/REPORT.md`).
2. **Census.** All base-point-free non-degenerate parametrisations of root degree `d <= 7` over `F_p`,
   `p = 5, 7, 11, 13`, on the twelve seven-, eight- and nine-square surfaces, up to reparametrisation,
   scaling, signs and board symmetries (Table 2); further `d <= 10` at `p = 5`, `d <= 9` at `p = 7`,
   `d = 8` at `p = 11, 13`, `d <= 7` at `p = 17, 19`, `d <= 6` at `p = 23` and `d <= 5` at `p = 73`
   (the first prime that splits completely in `Q(zeta_24)`). Status: computer algebra (exact
   finite-field arithmetic), validated in five ways (section 4).
3. **Survivors to `d = 7`.** Apart from multiple covers, the only classes that lift to characteristic
   zero are the root-degree-2 classes on the hourglass `7f` and on `7h` at `p = 11, 13`: conics over
   `Q(sqrt 3)` (32 on each surface), double covers of Bremner's lines on the six-square surface `6p`.
   Their plane image is Carlson's conic `4(S^2 - SD + D^2) = 3m^2` over `Q`, and on it the cells
   `(-1,0), (0,1), (1,-1)` are 3 times squares while `(-1,1), (0,-1), (1,0)` are squares: **no rational
   board** (Theorem S, two lines, proposed for Lean). The other 15 birational classes (root degrees 4
   to 6) are rigid and obstructed at the first or second `p`-adic step: they lift to no finite extension
   of `Q_p` (Table 3).
4. **Near misses over number fields, all with an explicit obstruction over `Q`** (each was found at the
   primes listed, where its field has a degree-one prime and the exact model has a good chart; at other
   primes a curve can be missed or can specialise differently, see the review):

   | configuration | root degree | field | primes seeing it | source / obstruction over `Q` |
   |---|---|---|---|---|
   | `7f` (hourglass), `7h` | 2 | `Q(sqrt 3)` | 11, 13, 23, 73 | Michaud-Rodgers (`7f`); square class 3 (Theorem S) |
   | `7g` | 4 | `Q(sqrt 2, sqrt 3)` | 23, 73 | `search/low-degree` Theorem K; classes 2, 3 |
   | `7d` | 8 | `Q(i)` | 5, 13 | `surfaces/quotients` Theorem 7; class -1 |

   Each was found blind by the census and lifted `p`-adically, and its field was recognised from the
   lift. None is defined over `Q`.
5. **Theorem G.** Every non-degenerate curve of geometric genus 0 on a seven-, eight- or nine-square
   surface that is defined over `Q` has **bad reduction at 5, 7, 11, 13, 17, 19, 23 and 73** as long as
   its degree is at most 10, 9, 8, 8, 7, 7, 6, 5 respectively. Over a number field, good reduction at a
   degree-one prime above one of these primes (in those degrees) forces the curve to be one of the
   near misses of item 4. Status: computer algebra (census, lifts) plus written proof (Theorem R'),
   independently refereed (`reviews/ff-census/REPORT.md`).
6. **Theorem N (conditional on Theorem F of `exotic/second/`, refereed in `reviews/ns-field/`).** Every curve `Y` with
   `Y^2 < 0` and geometric genus 0 (for example every smooth rational curve) of degree at most 5 on a
   seven-square surface that has good reduction at some prime above 73 is one of the `Q(sqrt 3)` conics
   on `7f`, `7h` or the `Q(sqrt 2, sqrt 3)` curve on `7g`: Theorem F puts `Y` over `Q(zeta_24)`, in which
   73 splits completely, so the census at 73 sees it. Status: conditional (on Theorem F; and computer
   algebra plus written proof as for Theorem G).
7. **Theorem E.** For every configuration there is a prime `p` at which no curve of root degree at
   most `D` has even a good chart, base points allowed: `D = 10` (at `p = 5`) for
   `7a, 7b, 7c, 7f, 8a, 8b, 8c, 9a`; `D = 8` for `7d` (`p = 11`), `7e` (`p = 7, 11, 13`), `7g` (`p = 7, 13`);
   `D = 7` for `7h` (`p = 17, 19`) (Table 4). Status: as Theorem G.

No new magic square with seven square entries was found.

## 1. Setting

Cells are `c = (i, j)` in `{-1,0,1}^2` with `l_c = m + iS + jD`, layout and configuration names as in
`surfaces/invariants/configurations.json` (`7b` is the configuration of the Bremner-Sallows square).
For a set `A` of `k` cells, `X_A` in `P^(k-1)` is `{x_c^2 = l_c(m, S, D), c in A}`; equivalently the `x_c^2`
satisfy the `k - 3` linear relations among the forms `l_c`, `c in A`. These relations have
coefficients in `Z[1/6]`: every 3x3 minor of the cell vectors `(1, i, j)` lies in `{0, +-1, ..., +-4}`.

**Parametrisations.** For a field `K` with `char K = 0` or `char K >= 5` and `d >= 1`, let `Par_{A,d}(K)` be
the set of tuples `x = (x_c)_{c in A}` of binary forms of degree `d` over `K` whose squares satisfy those
relations. Then `(m, S, D)` are binary forms of degree `2d` (the *value degree*) and the nine cell forms
are `L_c(x) = l_c(m, S, D)`. Call `x`
- *base-point free* if the `x_c` have no common zero over the algebraic closure;
- *non-degenerate* if the nine `L_c` are non-zero and pairwise linearly independent.

`d` is the *root degree*. A base-point-free `x` defines a morphism `P^1 -> X_A`; if it is birational
onto its image `C`, then `d = deg C` in `P^(k-1)`.

**Lemma D (degenerate locus).** For a non-constant `x`, `x` is degenerate iff its plane image lies in a
cell line or in a line through one of the 20 crossing points of the nine cell lines (8 triple, 12
double). For `p >= 5` the reduction mod `p` of the arrangement has the same crossing points with the same
incidences. *Proof.* `L_c = 0` iff the image lies in `l_c = 0`; `L_c = kappa L_c'` iff it lies in
`l_c - kappa l_c' = 0`, a line through `l_c = l_c' = 0`. Three cell lines are concurrent iff a 3x3 minor of
cell vectors vanishes, and these minors are at most 4 in absolute value. QED. *Status: written proof,
unrefereed.*

So "non-degenerate" is stronger than "nine distinct entries at a general point": a curve inside a line
through a crossing point can still carry boards with distinct entries. Such curves have line images
and are covered by Theorem L of `search/low-degree/REPORT.md`.

**The census.** `Census_{A,d}(F_p)` is the set of base-point-free non-degenerate `x` in `Par_{A,d}(F_p)`
modulo `GL_2(F_p)` acting on `(s, t)`, common scalars, sign changes `x_c -> -x_c` and the board symmetries
preserving `A`. A class is recorded by its canonical plane map `(m, S, D)`.

## 2. The reduction lemma

Let `p >= 5`, `K` a finite extension of `Q_p` with valuation ring `O`, uniformiser `pi` and residue field
`F_p` (that is, `K/Q_p` totally ramified). This covers the completion of any number field at a prime
of residue degree one.

**Definition (chart).** Let `phi: P^1_K -> X_A` be a non-constant morphism. A *chart* is a choice of
coordinates `g in GL_2(K)` on the source, together with the scaling that makes `phi o g = (x_c)` have
coefficients in `O`, not all in `pi O`. Its *reduction* is `x-bar` in `Par_{A,d}(F_p)`. The chart is
*good* if `x-bar` is non-degenerate.

**Theorem R (charts).** If `phi` has a good chart, let `h = gcd(x-bar_c)` (degree `e >= 0`). Then
`x-bar / h` is base-point free and non-degenerate of root degree `d - e >= 1`, so it defines a class of
`Census_{A,d-e}(F_p)`. Consequently, if `Census_{A,e}(F_p)` is empty for all `1 <= e <= d`, no morphism
`P^1_K -> X_A` of root degree at most `d` has a good chart.

*Proof.* The relations have coefficients in `Z[1/6]`, a subring of `O`, so `x-bar` is in `Par_{A,d}(F_p)`,
and `x-bar != 0`. Dividing by `h` keeps the relations (they are homogeneous quadratic) and replaces every
`L_c` by `L_c / h^2`, which keeps non-vanishing and pairwise independence. A tuple of degree 0 has
constant `L_c`, which are pairwise proportional; so `d - e >= 1`. QED. *Status: written proof, independently refereed (`reviews/ff-census/REPORT.md`).*

**Definition (good reduction).** An integral curve `C` in `X_{A,K}` has *good reduction* if the special
fibre of its closure `C-cal` in `P^(k-1)_O` is geometrically integral and non-degenerate.

**Theorem R' (good reduction).** Let `C` be a curve of geometric genus 0 in `X_{A,K}` whose normalisation
is `P^1_K`, of degree `d`, with good reduction. Then there is a chart of its normalisation whose reduction
is base-point free, birational onto `C-cal_s` and non-degenerate. So `C` is an `O`-lift of a class of
`Census_{A,d}(F_p)` with the same root degree.

*Proof.* Let `N -> C-cal` be the normalisation. It is finite and of generic degree one (it need not be
an isomorphism on generic fibres when `C` is singular; degree one is all the argument uses), so the
special fibre cycles satisfy `push-forward [N_s] = [C-cal_s]` (specialisation commutes with proper
push-forward, Fulton, *Intersection theory*, 20.3). As `C-cal_s` is integral, `N_s` has exactly one
component, of multiplicity one, mapping birationally onto `C-cal_s`. `N` is normal of dimension two, so its
special fibre (a Cartier divisor) has no embedded points; hence `N_s` is integral, and geometrically
integral because `C-cal_s` is and `F_p` is perfect. Flatness gives `p_a(N_s) = p_a(P^1) = 0`, so `N_s` is a
smooth conic, hence `P^1_{F_p}`. Then `N` is smooth and proper over `O` with a section (Hensel), so
`N = P^1_O` in some coordinates `g`. The composite `P^1_O -> C-cal` in `P^(k-1)_O` is a morphism, so it is
given by forms of degree `d` (the pull-back of `O(1)` is `O(d)` on `P^1_O`) with no common zero on the
special fibre, and on `P^1_{F_p}` it is the birational map `N_s -> C-cal_s`. Non-degeneracy is a property
of the image `C-cal_s`. QED. *Status: written proof, independently refereed (`reviews/ff-census/REPORT.md`).* (The hypothesis that the normalisation
is `P^1_K` is automatic under good reduction: `N_s` has `F_p`-points, which lift by Hensel.)

**Proposition G (almost all primes are good).** Let `C` be a non-degenerate curve of geometric genus 0
on `X_A` over a number field `F`. Then `C` has good reduction at all but finitely many primes of `F`.
For a parametrisation `x` with coefficients in `O_F` the standard chart is good at every prime `P` of
residue degree one that divides neither 6, nor the content of any `L_c` relative to the content of
`x`, nor, for any pair of cells, all 2x2 minors of the coefficient vectors of `L_c` and `L_c'`.
*Proof.* The first statement is spreading out: the closure of `C` over `O_F[1/N]` has geometrically
integral fibres for suitable `N` (EGA IV 9.7.7), and non-degeneracy is an open condition. The second is
the definition of a good chart. QED. *Status: written proof, unrefereed.*

**What can go wrong under reduction, and what the census sees.**

| phenomenon at `p` | effect | covered by |
|---|---|---|
| common factor `h` of the reduced forms (base points) | root degree drops to `d - deg h` | censuses of lower degree (Theorem R) |
| reduced map of a good chart a multiple cover | image of lower degree | censuses of lower degree (Theorem R: the census counts multiple covers) |
| embedded special fibre reducible or non-reduced | component degrees sum to `d` | **no general passage to a census class**: a component need not come with a usable `F_p`-chart |
| inseparable reduction (only if `p <= d`) | Frobenius composite | counted in the census; the normalisation of the image is separable |
| reduced plane image in a line through a crossing point | degenerate reduction | **not detected** |
| component defined only over `F_(p^f)`, `f > 1` | no `F_p`-chart | **not detected** (needs a census over `F_(p^f)`) |
| curve over a number field with no degree-one prime above `p` | no `F_p`-point | **not detected**; example: the `Q(sqrt 3)` conics at `p = 5, 7` |

**What a negative census proves.** If `Census_{A,e}(F_p)` is empty for `e <= d`, every curve of root
degree at most `d` on `X_A`, over any number field with a degree-one prime above `p`, is degenerate at
that prime in every chart over every totally ramified extension of `Q_p`. A class that is present but
does not lift (section 5) rules out curves of exactly that root degree whose reduction is base-point
free (in particular all curves with good reduction). It does **not** rule out curves of higher degree
whose reduction contains it as a component or with base points. The theorems in section 6 are stated
with exactly these hypotheses.

## 3. The algorithm and why it is exhaustive

Code: `census.cpp` (C++17, no dependencies). For a configuration `A`, a prime `p` and a root degree `d` it
prints every class of `Census_{A,d}(F_p)` with its canonical plane map `(m, S, D)`, its stabiliser and the
rank of the span of its root forms.

1. **Anchor.** A cell `w` of `A` lying on two collinear triples inside `A` (every seven-, eight- and
   nine-cell set has one; ten of the sixteen six-cell sets do). Since `L_w != 0`, after the gauge action
   `x_w` is one of the representatives of the `PGL_2(F_p)`-orbits of projective binary forms of degree `d`.
   These are found by a breadth-first search over all `(p^(d+1) - 1)/(p - 1)` projective forms with the
   generators `s -> s + t`, `s -> gs` (`g` a primitive root) and `(s, t) -> (t, s)`; the orbit sizes are
   checked to sum to the total.
2. **Conic steps.** A pair of new cells `X, Y` with a relation `alpha y_X + beta y_Y = G`, where `G` is a
   known combination of the squares already fixed (first: the two other cells of a triple through `w`).
   `G != 0`, otherwise `L_X` and `L_Y` are proportional. With `r^2 = -beta/alpha` in `F_p` or `F_(p^2)`,
   `(X - rY)(X + rY) = G / alpha`, so `U = X - rY` runs over the binary-form divisors of degree `d` of
   `G / alpha` over `F_p(r)`; when `r` is not in `F_p`, `X, Y` are in `F_p[s,t]` iff `X + rY` is the
   conjugate of `U`, which fixes the exponents of self-conjugate factors and the norm of the unit.
   Unique factorisation in `F_q[s,t]` (including the factor `t`) makes this list complete. Factorisation
   is square-free, distinct-degree and Cantor-Zassenhaus equal-degree, over `F_p` and `F_(p^2)`.
3. **Check steps.** A cell whose square is then a known linear combination: test squareness by the
   power-series square root (unique up to sign when it exists).
4. **Filters and classes.** Discard tuples with a common zero (they belong to a lower degree, Theorem R)
   and degenerate tuples. The canonical form of a class is the lexicographic minimum over `PGL_2(F_p)`,
   the board symmetries preserving `A` and square scalings of `(m, S, D)`; signs of the `x_c` are invisible
   in `(m, S, D)`.

**Lemma P (planar curves are conics).** An integral curve on `X_A` whose linear span is at most a plane
is a line or a conic. *Proof.* `X_A` is cut out by `k - 3 >= 3` quadrics and is an irreducible surface
spanning `P^(k-1)`. If the span `Pi` of the curve is a plane and the curve has degree at least 3, every
quadric restricted to `Pi` vanishes on a plane curve of degree at least 3, hence vanishes on `Pi`, so
`Pi` lies in `X_A`, which is impossible. QED. *Status: written proof, independently refereed (`reviews/ff-census/REPORT.md`).* So for `d > 2` a tuple
whose root forms span at most a plane is a multiple cover of a conic or line; with `--skip-planar`
these are counted (`planarRaw`) but not classified. They occur only above the conics of section 5.

**Correctness checks built in.** `--selftest` multiplies every factorisation back and certifies each
factor irreducible (`gcd(x^(q^k) - x, f) = 1` for `k < deg f`) on 2,000 random polynomials over `F_p` and
`F_(p^2)` with repeated and `p`-th power factors, and compares the conic solver with brute force on 60
random right sides in degree 2. Both pass for `p = 5, 7, 11, 13`. Two different enumeration plans for
`7b` at `p = 13`, `d = 6` gave identical raw counts (70,162 raw tuples, 53,334 with base points,
16,828 degenerate).

`lift.py` and `analyze.py` treat each class: the map degree onto the image (fibre size over a random
point of `P^1(F_(p^8))`, gcd of fibre polynomials in PARI), a Frobenius-composite test, the Zariski
tangent space modulo `p` against the 4-dimensional gauge orbit, and for rigid classes a Newton lift
modulo `p^30` on a gauge slice (4 coordinates fixed where the gauge vectors are independent; a square
subsystem with unit Jacobian minor). Since the slice system has a unique solution in the residue
ball over every complete DVR with residue field `F_p` (Hensel), a residual of valuation `v < 30` in the
remaining equations proves that **no lift exists over any finite extension of `Q_p`**; residual 0 to
`p^30` gives a lift, which is then recognised (`algdep`, LLL) and verified exactly.

**Second-order test** (`lift.second_order_test`, used once). If the tangent space exceeds the gauge orbit
by one direction `v`, let `e` be the class of `f(x0)/p` and `g` the class of `Q(v)` (the quadratic part of
the equations at `v`) in `coker(J mod p)`; both are independent of the integral lift `x0` and of gauge
changes of `v` (gauge orbits are solution curves, so `Q(gauge)` and the mixed terms lie in the image of
`J`). Eliminating a unit minor leaves equations `p e_w + u^2 g_w + (terms of order >= 2 involving p) +
O(3)` in the kernel coordinate `u`, one for each cokernel functional `w`. Comparing valuations: if
`2v(u) > v(p)` (this includes `v(u) >= v(p)` and `v(p)/2 < v(u) < v(p)`) the term `p e` dominates; if
`2v(u) < v(p)` the term `u^2 g` dominates; if `2v(u) = v(p)` the leading terms cancel only if `e` and `g`
are proportional. So if `e` and `g` are linearly independent,
no lift exists over any finite extension of `Q_p`. *Status: written proof, independently refereed (`reviews/ff-census/REPORT.md`).*

## 4. Validation

**(a) Nine squares, root degree 2.** With degenerate tuples kept (option `--all`; anchor = centre, so
tuples with centre 0 are not enumerated), the census of `9a` at `d = 2` has exactly **one class** at each
of `p = 5, 7, 11, 13`, with stabiliser of order 16: `(m, S, D) = (Z^2, 0, (X^2 - Y^2)/2)` with
`X^2 + Y^2 = 2Z^2`, the conic over the equal-entries line `S = 0`. Its sign orbit gives `2^8 / 2^2 = 64`
conics in `P^8` over each of the lines `S = 0` and `D = 0` (signs inside each class of equal cells are
free, flipping a whole class fixes the conic), so **128 conics, exactly Carlson's list**
(squares with at most three distinct entries). No non-degenerate class exists at `d <= 7` at any of the
four primes, nor at `d <= 10` at `p = 5` (Table 2). Output: `data/nine_d2_all.txt`; reproduce with
`census P 2 111111111 --all`. Status: computer algebra only.

**(b) Six squares.** See section 4.1 below (Bremner's lines on `6p`, Bremner's degree-8 family on
`6k`), and 4.2 for the other blind controls.

**(c) The hourglass conics.** Michaud-Rodgers (2019, unrefereed) found 32 conics over `Q(sqrt 3)` on
the hourglass surface (our `7f`). The census finds one class on `7f` at `p = 11, 13` and none at
`p = 5, 7`, exactly as predicted by `(3/p)`; it lifts, and its lift is defined over `Q(sqrt 3)` (section 5).
Its sign orbit has 32 members (the double cover of the plane conic has a stabiliser of order 2 in the
64 sign changes), matching the count.

**(d) Agreement with the low-degree track.** Theorem K of `search/low-degree/REPORT.md` lists, over
`Q`-bar, the pairs (smooth conic, seven-cell set) with a lift of genus 0: Carlson's conic with two of its
three transversal cells free (our `7f`, `7h`; field `Q(sqrt 3)`; root degree 2) and
`8m^2 - 8Sm - 16S^2 = 9D^2` with free cells `(-1,0), (0,0)` (our `7g`; `r = 2`, `B = 3`, so root degree 4;
field `Q(sqrt 2, sqrt 3)`). Root degree `d <= 4` covers every genus-0 lift of a line or conic
(`d = 2^(r-1) deg C` with `r <= 2`). The census agrees: the first pair appears exactly at the primes with
`(3/p) = 1` among the primes run; the second needs `(2/p) = (3/p) = 1`, i.e. `p = +-1 mod 24`, none of `5, 7, 11, 13`, and
indeed `7g` has no class at `d = 4` there. The run at `p = 23` (section 4.2) is the positive control.
Lines (Theorem L there) have degenerate lifts in our sense or genus at least 5, and the census at
`d = 1, 2` has no line-type class: agreement.

### 4.1 Six squares (the K3 surfaces)

Rational curves on the sixteen six-square K3 surfaces must appear in the census where they have a good
chart over a prime of residue field `F_p`; the table lists what was found.

| root degree | classes found (lifting, birational) | field of the lift (recognised from the linear span, `algdep`) |
|---|---|---|
| 1 | `6p` at `p = 11, 13` | `Q(sqrt 3)`: Bremner's 32 lines on his category-III surface (Bremner II, section 3) |
| 2 | `6e, 6h, 6i, 6l, 6n` at `p = 11, 13` | `Q(sqrt 3)` |
| 2 | `6j, 6n, 6o` at `p = 5` | `Q(sqrt 6)` (6 is a square mod 5 only, among the four primes) |
| 2 | `6p` at `p = 11, 13`: 71 and 104 classes | double covers of the `6p` lines (map degree 2) |

All birational classes at `d <= 2` are rigid and lift. None is defined over `Q`; Bremner's 24 rational
conics on his category-III surface lie in coordinate hyperplanes (a zero cell), so they are degenerate
in our sense. At `d = 3, 4` the sixteen K3 surfaces have 1 to 11 classes per surface and prime
(`data/census_6.jsonl`); about half of the birational ones lift, among them Bremner's family below, and
many are not rigid (tangent space larger than the gauge orbit), as expected on K3 surfaces in
characteristic `p`. On the seven-, eight- and nine-square surfaces every survivor is rigid.

**Bremner's degree-8 family.** Bremner II, equations (9)-(10), gives a one-parameter family of
magic squares of category II (our `6k`) with six entries squares of quartics: root degree 4.
`bremner_check.py` verifies exactly that it is magic, consistent with the layout, non-degenerate,
and that its standard chart is good at 5, 7, 11 and 13; it then canonicalises its reduction with an
implementation independent of `census.cpp` and looks it up in the census of `6k` at `d = 4`
(result in section 4.2).

### 4.2 Positive controls found blind

- **Bremner's family in the `6k` census.** At `d = 4` the census of `6k` has 4, 4, 1 and 4 classes at
  `p = 5, 7, 11, 13`; Bremner's family is among them at every prime (at `p = 11` it is the only class).
  The lookup uses a canonical form implemented independently of `census.cpp` (`bremner_check.py`).
- **The `Q(sqrt 2, sqrt 3)` curve on `7g` at `p = 23`.** At `p = 23` (where 2 and 3 are squares) the
  census of the seven-, eight- and nine-square surfaces at `d <= 4` finds exactly the `7f` and `7h`
  conics at `d = 2` and one class on `7g` at `d = 4`. The latter is birational, rigid, lifts to `23^60`,
  and the entries of its linear span are `sqrt 3 / 2`, `1/(2 sqrt 2)`, `3/(2 sqrt 2)`: the curve of
  Theorem K of `search/low-degree` over `Q(sqrt 2, sqrt 3)`.
- **The `Q(i)` curve on `7d` at `p = 5`, `d = 8`.** The census of `7d` at `p = 5`, `d = 8` has one class.
  It is birational, rigid, lifts to `5^40`, its span is defined over `Q(i)`, and its plane image lies on
  the quartic `D^4 - 4D^2 S m - 2D^2 m^2 + 4S m^3 + 5m^4 = 0`, the quartic `Gamma_A2` of Theorem 7 in
  `surfaces/quotients/REPORT.md` after `S -> -S` (their frame releases `(1,-1), (1,1)`, ours
  `(-1,-1), (-1,1)`). Root degree 8 = `2^(r-1) * 4` with `r = 2`, `B = 3`, as stated there.

So the census reproduces, without being told where to look, every rational curve on a seven-square
surface known to the project so far whose plane image is not a line, at each prime run where its field
has a degree-one prime and its exact model has a good chart (checked on the exact models in the
review, `reviews/ff-census/check_controls.py`). (The genus-0 curves over lines on `7c`, `7d` from `surfaces/invariants` have two
proportional cells, so they are degenerate in our sense; lines are settled there.)

## 5. Census results and survivors

Configuration names from `surfaces/invariants/configurations.json`; every record in the run files
is keyed by its explicit cell list. `none` means no base-point-free non-degenerate tuple at all; the
bracket gives the largest root degree run. "Planar covers" counts raw tuples whose root forms span at
most a plane (multiple covers of the conics below, Lemma P), not classes.

**Table 2.**

| config | p = 5 | p = 7 | p = 11 | p = 13 | p = 17 | p = 19 | p = 23 | p = 73 |
|---|---|---|---|---|---|---|---|---|
| 7a | d=10: 1 (v=1) [d<=10] | none [d<=9] | none [d<=8] | none [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 7b | none [d<=10] | d=6: 1 (v=1); d=8: 1 (v=2) [d<=9] | none [d<=8] | none [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 7c | none [d<=10] | d=4: 1 (v=1); d=8: 19 (cover) [d<=9] | d=6: 1 (v=1) [d<=8] | d=8: 1 (v=1) [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 7d | d=8: 1 (lifts) [d<=10] | d=4: 1 (v=1); d=6: 1 (v=2); d=8: 31 (cover) [d<=9] | none [d<=8] | d=8: 1 (lifts) [d<=8] | d=4: 1 (v=1) [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 7e | d=4: 1 (v=2); d=8: 15 (cover) [d<=10] | d=8: 1 (v=2) [d<=9] | none [d<=8] | none [d<=8] | d=4: 1 (v=1) [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 7f | none [d<=10] | d=6: 1 (v=1) [d<=9] | d=2: 1 (lifts); d=4: 204 planar raw tuples; d=6: 8904 planar raw tuples; d=8: 908772 planar raw tuples [d<=8] | d=2: 1 (lifts); d=4: 300 planar raw tuples; d=5: 1 (v=2); d=6: 16728 planar raw tuples; d=8: 2458344 planar raw tuples [d<=8] | d=4: 2 (v=2) [d<=7] | none [d<=7] | d=2: 1 (lifts); d=4: 840 planar raw tuples; d=6: 153168 planar raw tuples [d<=6] | d=2: 1 (lifts); d=4: 8280 planar raw tuples [d<=5] |
| 7g | d=6: 1 (v=1); d=10: 2 (v=1) [d<=10] | d=8: 1 (v=2) [d<=9] | d=6: 1 (v=1) [d<=8] | d=8: 2 (v=1, v=2nd-order) [d<=8] | none [d<=7] | none [d<=7] | d=4: 1 (lifts) [d<=6] | d=4: 1 (lifts) [d<=5] |
| 7h | d=6: 1 (v=1) [d<=10] | d=4: 1 (v=2); d=8: 20 (cover, v=1) [d<=9] | d=2: 1 (lifts); d=4: 204 planar raw tuples; d=6: 2 (v=1); d=6: 8904 planar raw tuples; d=8: 908772 planar raw tuples [d<=8] | d=2: 1 (lifts); d=4: 280 planar raw tuples; d=6: 16828 planar raw tuples; d=8: 2 (v=1); d=8: 2457504 planar raw tuples [d<=8] | none [d<=7] | none [d<=7] | d=2: 1 (lifts); d=4: 836 planar raw tuples; d=6: 152592 planar raw tuples [d<=6] | d=2: 1 (lifts); d=4: 8280 planar raw tuples [d<=5] |
| 8a | none [d<=10] | none [d<=9] | none [d<=8] | none [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 8b | none [d<=10] | none [d<=9] | none [d<=8] | none [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 8c | none [d<=10] | none [d<=9] | d=6: 1 (v=1) [d<=8] | d=8: 1 (v=1) [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |
| 9a | none [d<=10] | none [d<=9] | none [d<=8] | none [d<=8] | none [d<=7] | none [d<=7] | none [d<=6] | none [d<=5] |

"cover" = classes of map degree 2 onto a lower-degree class (double covers of the class at half the degree).

Birational survivors and their lifting status (`v` = valuation of the residual after the gauge-fixed
Newton lift; `v < 30` means no lift over any finite extension of `Q_p`):

**Table 3.**

| config | p | d | span rank | tangent dim | lift | residual valuation |
|---|---|---|---|---|---|---|
| 7a | 5 | 10 | 7 | 4 | no | 1 |
| 7b | 7 | 6 | 7 | 4 | no | 1 |
| 7b | 7 | 8 | 6 | 4 | no | 2 |
| 7c | 7 | 4 | 5 | 4 | no | 1 |
| 7c | 11 | 6 | 7 | 4 | no | 1 |
| 7c | 13 | 8 | 6 | 4 | no | 1 |
| 7d | 5 | 8 | 6 | 4 | yes | >= 30 |
| 7d | 7 | 4 | 5 | 4 | no | 1 |
| 7d | 7 | 6 | 6 | 4 | no | 2 |
| 7d | 13 | 8 | 6 | 4 | yes | >= 30 |
| 7d | 17 | 4 | 5 | 4 | no | 1 |
| 7e | 5 | 4 | 4 | 4 | no | 2 |
| 7e | 7 | 8 | 6 | 4 | no | 2 |
| 7e | 17 | 4 | 5 | 4 | no | 1 |
| 7f | 7 | 6 | 7 | 4 | no | 1 |
| 7f | 11 | 2 | 3 | 4 | yes | >= 30 |
| 7f | 13 | 2 | 3 | 4 | yes | >= 30 |
| 7f | 13 | 5 | 6 | 4 | no | 2 |
| 7f | 17 | 4 | 5 | 4 | no | 2 |
| 7f | 17 | 4 | 5 | 4 | no | 2 |
| 7f | 23 | 2 | 3 | 4 | yes | >= 30 |
| 7f | 73 | 2 | 3 | 4 | yes | >= 30 |
| 7g | 5 | 6 | 7 | 4 | no | 1 |
| 7g | 5 | 10 | 7 | 4 | no | 1 |
| 7g | 5 | 10 | 7 | 4 | no | 1 |
| 7g | 7 | 8 | 6 | 4 | no | 2 |
| 7g | 11 | 6 | 6 | 4 | no | 1 |
| 7g | 13 | 8 | 6 | 5 | no | 2nd-order |
| 7g | 13 | 8 | 7 | 4 | no | 1 |
| 7g | 23 | 4 | 4 | 4 | yes | >= 30 |
| 7g | 73 | 4 | 4 | 4 | yes | >= 30 |
| 7h | 5 | 6 | 7 | 4 | no | 1 |
| 7h | 7 | 4 | 5 | 4 | no | 2 |
| 7h | 7 | 8 | 7 | 4 | no | 1 |
| 7h | 11 | 2 | 3 | 4 | yes | >= 30 |
| 7h | 11 | 6 | 5 | 4 | no | 1 |
| 7h | 11 | 6 | 6 | 4 | no | 1 |
| 7h | 13 | 2 | 3 | 4 | yes | >= 30 |
| 7h | 13 | 8 | 7 | 4 | no | 1 |
| 7h | 13 | 8 | 7 | 4 | no | 1 |
| 7h | 23 | 2 | 3 | 4 | yes | >= 30 |
| 7h | 73 | 2 | 3 | 4 | yes | >= 30 |
| 8c | 11 | 6 | 6 | 4 | no | 1 |
| 8c | 13 | 8 | 7 | 4 | no | 1 |

Every survivor listed is birational (fibre size 1 over a random point of `P^1(F_(p^8))`), not a
Frobenius composite, and infinitesimally rigid (Zariski tangent space = the 4-dimensional gauge
orbit). The classes marked "cover" in Table 2 have map degree 2 onto the class of half the degree on
the same surface. One class is not rigid (`7g`, `p = 13`, `d = 8`: tangent dimension 5): its first-order
and quadratic obstruction classes are linearly independent in the 10-dimensional cokernel, so it
does not lift either (second-order test, section 3). The lifting survivors at `p = 23` (`7f`, `7h`, `7g`) and at `p = 5`, `d = 8` (`7d`) are the
controls of section 4.2.

**The lifting survivors.** At `p = 11, 13` the root-degree-2 classes on `7f` and `7h` lift to precision
`p^40`, and the reduced row echelon form of their linear relations is recognised over `Q(sqrt 3)`;
`verify_sqrt3_conics.py` then checks everything exactly (sympy, independent of the census):

- The six cells `(-1,0), (-1,1), (0,-1), (0,1), (1,-1), (1,0)` (the configuration `6p`) are the squares
  of the linear forms `u, v, -sqrt3 u + v, -u + sqrt3 v, 2u - sqrt3 v, sqrt3 u - 2v` for the plane map
  `(m, S, D) = (2u^2 - 2 sqrt3 uv + 2v^2, u^2 - 2 sqrt3 uv + 2v^2, v^2 - u^2)`: a line on `X_6p` over
  `Q(sqrt 3)` (one of Bremner's lines), mapping isomorphically onto Carlson's conic
  `Gamma: 4(S^2 - SD + D^2) = 3m^2`.
- `7f` adds the centre, `l_(0,0) = 2(u^2 - sqrt3 uv + v^2)`, and `7h` adds the corner,
  `l_(1,1) = 2u^2 - 4 sqrt3 uv + 5v^2`. Each is a binary quadratic with two simple zeros, so
  `x^2 = l` is a conic, a double cover of the line branched at two points. Both conics are
  non-degenerate (nine cell forms non-zero and pairwise non-proportional).
- Galois conjugation maps each conic to its image under a sign change of the cells
  `(-1,0), (0,1), (1,-1)`; the plane image `Gamma` is defined over `Q`. The orbit under the 64 sign
  changes has 32 members, the hourglass conics of Michaud-Rodgers for `7f`.

**Theorem S (no rational board on these conics).** On `Gamma`,
`12 (m - S)(m - S + D) = (4S - 3m - 2D)^2`. So at a rational point of `Gamma` the cells `(-1,0)` and
`(-1,1)` cannot both be non-zero rational squares, and no rational point of `X_7f`, `X_7h` (or `X_6p`)
over `Gamma` has all its `A`-entries non-zero. In the rational parametrisation
`(m, S, D) = (2s^2 - 2st + 2t^2, -s^2 - 2st + 2t^2, s^2 - 4st + t^2)` the six tangent cells are
`3s^2, 3(s - t)^2, 3t^2` and `(2s - t)^2, (s + t)^2, (s - 2t)^2`. *Status: computer algebra (exact) and a
two-line written proof; proposed for Lean (`FFCensus.lean.draft`).*

Fields of definition and visibility: among the primes run, the census finds these conics exactly
where `3` is a square mod `p` (`p = 11, 13, 23, 73`); the exact model has a good chart there. They are the only lifting survivors of the seven-, eight- and nine-square
census at `p <= 13`, `d <= 7`. The only further lifting survivor up to the degrees run is the
`Q(i)`-curve on `7d` at `p = 5`, `d = 8`.

## 6. Theorems

Status: the census and the lifting tests are computer algebra (exact finite-field and `p`-adic integer
arithmetic), independently reproduced in `reviews/ff-census/`; Theorems G, N and E, with the
deductions they use (Theorems R, R', Lemma P and the second-order test of section 3), are written
proofs, independently refereed (`reviews/ff-census/REPORT.md`, "confirmed with stated caveats": the
hypotheses below). Every statement is per (configuration, prime, degree range)
as listed; nothing is claimed outside the degree ranges of Table 2, and no statement is converse to
the census (an `F_p`-class need not come from any curve).

Degree ranges `D_G(p)` actually run for all twelve configurations: `p = 5`: 10; `7`: 9; `11`: 8;
`13`: 8; `17`: 7; `19`: 7; `23`: 6; `73`: 5.

**Theorem G (good reduction).** Let `A` be one of the twelve seven-, eight- and nine-cell
configurations, `F` a number field, `P` a prime of `F` over `p` with residue field `F_p`, and `C` in
`X_(A,F)` a non-degenerate curve of geometric genus 0 and degree `d <= D_G(p)` with good reduction at `P`
(the special fibre of its closure is geometrically integral and non-degenerate). Then `C` is one of the
near misses of the outcome (up to board symmetry and signs): a `Q(sqrt 3)`-conic on `7f` or `7h`
(`d = 2`, `p in {11, 13, 23, 73}`), the `Q(sqrt 2, sqrt 3)`-curve on `7g` (`d = 4`, `p in {23, 73}`) or the
`Q(i)`-curve on `7d` (`d = 8`, `p in {5, 13}`). In particular **every non-degenerate curve of geometric
genus 0 and degree at most `D_G(p)` on a seven-, eight- or nine-square surface that is defined over `Q`
has bad reduction at `p`, for each `p in {5, 7, 11, 13, 17, 19, 23, 73}`.** For curves over `Q` this is
only a statement about bad reduction at these eight places; it excludes nothing with bad reduction
at all of them.

*Proof.* By Theorem R', `C` has a chart over `O = O_(F,P)` whose reduction is a base-point-free,
birational class of `Census_{A,d}(F_p)`, and `C` is an `O`-lift of it. By Table 3 every such class
except the listed near-miss classes has no lift over any finite extension of `Q_p` in its residue ball
(residual valuation, or the second-order test for the one non-rigid class); the classes marked "cover"
or counted as planar are not birational (map degrees from the exact gcd of the generic fibre, as
recomputed in `reviews/ff-census/check_lifting.py`; `analyze.py` now uses the same exact gcd). The
near-miss classes are rigid and lift: existence comes from the exact characteristic-zero models
(`verify_sqrt3_conics.py` and the review's `check_controls.py`), not from the finite-precision Newton
lift, and rigidity makes the lift in the residue ball unique up to the gauge group, so `C` coincides
over `F_P` with a symmetry or sign image of the exact model. If `F = Q`, the linear span of `C` would be defined over `Q`, but the reduced row echelon
form of the span of each recognised curve (and of its sign and symmetry images) has an entry `+-sqrt 3`,
`1/(2 sqrt 2)` or `+-i`. QED.

**Theorem N (negative curves; conditional on Theorem F, `exotic/second/REPORT.md`, refereed in
`reviews/ns-field/REPORT.md`).** Let `A` be a seven-cell configuration and `Y` a curve on `X_A` with
`Y^2 < 0` on the minimal resolution, geometric genus 0 and degree at most 5, non-degenerate. If `Y` has
good reduction at some prime above 73, then `Y` is a `Q(sqrt 3)`-conic on `7f`, `7h` or the
`Q(sqrt 2, sqrt 3)`-curve on `7g`. *Proof.* By Theorem F, `Y` is defined over a subfield `F` of `Q(zeta_24)`,
where 73 splits completely, so every prime of `F` above 73 has residue field `F_73`; apply Theorem G at
`p = 73`. QED. Good reduction at a prime above 73 and degree at most 5 remain hypotheses: Theorem F
gives the splitting, the census gives completeness only for curves with good reduction at the prime
used and degree in the range run.

**Theorem E (good charts, base points allowed).** For every configuration `A` and the primes listed,
no morphism `P^1_K -> X_A` of root degree at most `D` has a good chart at `p`, for any totally ramified
finite extension `K` of `Q_p`:

**Table 4** (largest `D` per prime; the bracketed ranges of Table 2 bound it).

| config | p = 5 | p = 7 | p = 11 | p = 13 | p = 17 | p = 19 | p = 23 | p = 73 | best |
|---|---|---|---|---|---|---|---|---|---|
| 7a | 10 | 9 | 8 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 7b | 10 | 6 | 8 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 7c | 10 | 4 | 6 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 7d | 7 | 4 | 8 | 7 | 4 | 7 | 6 | 5 | 8 at p in {11} |
| 7e | 4 | 8 | 8 | 8 | 4 | 7 | 6 | 5 | 8 at p in {7, 11, 13} |
| 7f | 10 | 6 | 1 | 1 | 4 | 7 | 1 | 1 | 10 at p in {5} |
| 7g | 6 | 8 | 6 | 8 | 7 | 7 | 3 | 3 | 8 at p in {7, 13} |
| 7h | 6 | 4 | 1 | 1 | 7 | 7 | 1 | 1 | 7 at p in {17, 19} |
| 8a | 10 | 9 | 8 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 8b | 10 | 9 | 8 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 8c | 10 | 9 | 6 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |
| 9a | 10 | 9 | 8 | 8 | 7 | 7 | 6 | 5 | 10 at p in {5} |

*Proof.* Where the census is empty for `e <= D`, this is Theorem R. Where it has only non-lifting
classes in degree `D` and none below (for example `7h`, `p = 5`, `D = 6`), a curve of root degree `D` with a
good chart has a base-point-free reduction (a class of degree `D`, which would then lift, a
contradiction) or a reduction with base points (a class of lower degree: none). QED.

**What is not covered.**
- Curves with bad reduction at every prime used: degenerate special fibre (plane image of the
  reduction in a line through a crossing point), reducible or non-reduced special fibre whose good
  components are of higher degree, or a special fibre whose components are defined only over `F_(p^f)`.
- Curves over number fields with no degree-one prime above the primes used (for example a curve over a
  field in which all eight primes are inert or of higher residue degree).
- Root degrees beyond the ranges of Table 2 (in particular `d >= 9` at `p >= 11`, `d >= 6` at `p = 73`).
- With a good chart but not good reduction: a curve of root degree above the first non-lifting class at
  `p` may reduce to that class times a base-point factor (Theorem E stops there).
- Curves of geometric genus 1 and singular curves with `Y^2 >= 0` are outside the method except through
  their rational special-fibre components.

**Branch patterns (Theorem P of `search/low-degree/PART2.md`).** No curve over `Q` was found, so no census
result can contradict Theorem P. The four near misses are exactly curves already in that report's
validation set (Carlson's conic, the `7g` conic of Theorem K, the quotients quartic), with their
obstruction constants `3`, `2, 3` and `-1` (Lemma F there). Every other census class is a
finite-field artefact with no characteristic-zero curve behind it, so it has no pattern to report.

## 7. Reproduction

All commands from the repository root; `BIN` is any build directory outside the repository.

```sh
g++ -O2 -std=c++17 -o BIN/census search/ff-census/census.cpp
BIN/census 13 1 111111111 --selftest --quiet            # factorisation and solver self-tests (seconds)
BIN/census 11 2 011111110 --cache BIN                    # one run: p = 11, d = 2, configuration 7f
cd search/ff-census
python3 run_census.py --bin BIN/census --out runs.jsonl --k 7 8 9 --p 5 7 11 13 --d 1 2 3 4 5 6 7 \
    --cache BIN --skip-planar                            # Table 2; about 15 minutes in total
../../.venv/bin/python analyze.py runs.jsonl --out analysis.jsonl   # Table 3 (map degree, rigidity, lifting)
../../.venv/bin/python verify_sqrt3_conics.py            # section 5 and Theorem S, exact
../../.venv/bin/python bremner_check.py six.jsonl        # validation (b), after a run with --k 6 --d 4
python3 tables.py --runs runs.jsonl --analysis analysis.jsonl
```

Higher degrees and more primes: the same `run_census.py` call with `--p 5 7 --d 8 9`, `--p 5 --d 10`,
`--p 11 13 --d 8`, `--p 17 19 --d 1 2 3 4 5 6 7`, `--p 23 --d 1 2 3 4 5 6` and `--p 73 --d 1 2 3 4 5`
(each prime is an independent job; `p = 73`, `d = 5` needs a 270 MB bitset for the orbit search).
`census` accepts primes up to 251; for `p > 13` the self-test skips the brute-force solver check. Six squares: `--k 6 --d 1 2` (without `--skip-planar`) and `--k 6 --d 3 4
--skip-planar`. The run and analysis files used for the tables are in `data/` (one JSON object per
configuration, prime and degree; classes as canonical `(m, S, D)` coefficient lists, ascending powers of
`s` in `s^k t^(2d-k)`).

Cell strings for `census` list the cells `(i,j)` in the order `(-1,-1) (-1,0) (-1,1) (0,-1) (0,0) (0,1)
(1,-1) (1,0) (1,1)`. `--all` keeps degenerate tuples (validation (a)). The orbit representatives of
binary forms are cached per `(p, d)` in the `--cache` directory. Running times, measured single-threaded
under `nice -n 19` on a loaded machine: `d <= 6` at all four primes, all twelve configurations, 43 s;
`d = 7`: 0.1-1 s per configuration at `p = 5, 7`, 6-17 s at `p = 11`, 16-80 s at `p = 13`; `d = 8`:
1-2 s at `p = 5`, 10-15 s at `p = 7`, 90-130 s at `p = 11`; `d = 9` at `p = 7`: 60-120 s; `d = 10` at
`p = 5`: 30-65 s (load average about 40 on 16 cores during these runs).
Memory stays below 150 MB up to `d = 8`, `p = 13` (a bitset over the projective forms).

## Statements for Lean

Drafts in `FFCensus.lean.draft` (not compiled here).

1. **Theorem S**, `no_board_on_carlson_conic`: on `4(S^2 - SD + D^2) = 3m^2`, `m - S = a^2`,
   `m - S + D = b^2`, `a, b != 0` is impossible over `Q`. From the identity
   `12 (m - S)(m - S + D) = (4S - 3m - 2D)^2 - (4(S^2 - SD + D^2) - 3m^2)` and the irrationality of
   `sqrt 3`. Elementary; ready now.
2. **The `Q(sqrt 3)` line and its two double covers** (`sqrt3_line_cells`, `sqrt3_centre`,
   `sqrt3_corner`): polynomial identities over any ring with `r^2 = 3` (`linear_combination`).
3. **Rational parametrisation of Carlson's conic and its six tangent cells**
   (`carlson_param`, `carlson_tangent_cells`): `ring`.
4. **Lemma D, finite part** (`minors_small`): every 3x3 minor of cell vectors lies in `[-4, 4]`, so
   concurrency of cell lines is the same over `Q` and over `F_p`, `p >= 5`: `decide`.
5. **Bremner's degree-8 family** (validation (b)): magic, six entries squares, nine cells pairwise
   non-proportional: `ring` identities in `Q[mu]` plus finitely many non-vanishing checks.
6. Harder, for later: certificates for the census. Each non-lifting class is an explicit tuple over
   `F_p` (relations and non-degeneracy by `decide` over `ZMod p`); its obstruction is a unique solution
   of a square system modulo `p^2` or `p^3` with a non-zero residual. Formalising "no `Z_p`-lift" needs
   Hensel uniqueness for systems, which Mathlib has for one variable only. The census completeness
   itself (exhaustive search) is out of reach for kernel checking at these sizes.

## Next

Ordered by expected value.

1. **Seventh cell over six-square curves (new route to high degree).** The lifting survivors on the
   seven-square surfaces are double covers of rational curves on a six-square K3 (the `Q(sqrt 3)` lines
   of `6p`), branched where the seventh cell vanishes. The six-square census is cheap and K3 surfaces carry rational
   curves in every degree. Run `census` on the sixteen six-square configurations to root degree
   `e = 8-10`, keep the lifting classes, and test for each of the three free cells whether its form has
   at most two zeros of odd order (genus 0 on the seven-square surface, root degree `2e`) or four (genus 1).
   This reaches seven-square root degrees 16-20, far beyond the direct census, and lists genus-one
   candidates with explicit models for rank computations.
2. **Higher degree at the completely split prime.** At `p = 73` the orbit search over all projective
   forms (a bitset of `p^d` bits) stops at `d = 5`. Replacing it by canonical forms of the anchor
   from its factorisation pattern (move three rational roots or a rational root and a conjugate pair to
   `0, 1, infinity`) removes that limit, and the conic steps already scale with the number of orbits,
   not of forms (about `p^(d-3)` anchors). Then run `d = 6` (about `4*10^5` anchors at `p = 73`, minutes)
   and `d = 7` (about `3*10^7`, of the order of an hour, in resumable batches), also at `p = 97`. By
   Theorem N this covers every negative rational curve of those degrees with good reduction above 73.
   This is the most informative single run left; `d = 8` (about `2*10^9` anchors) needs a further idea.
3. **Census over `F_(p^2)`** (for example `F_25`, `F_49`). Catches curves whose reductions are defined only
   over `F_(p^2)`, and curves over number fields in which `p` is inert. Needs forms over `F_(p^2)` in the
   enumeration (the factorisation is already there).
4. **Base points.** Deformation analysis of `x-bar * h` for each non-lifting class `x-bar` (Table 3), to
   extend Theorem E from root degree `D` to all degrees covered by the census.
5. **Independent re-implementation** of the census at `d <= 4` (for example in Sage over
   `GF(p)['s','t']`, by brute force on one anchor and the relations) for referee-grade confirmation of
   Table 2.
